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
! *  Authors: Juha Ruokolainen
! *  Email:   Juha.Ruokolainen@csc.fi
! *  Web:     http://www.csc.fi/elmer
! *  Address: CSC - IT Center for Science Ltd.
! *           Keilaranta 14
! *           02101 Espoo, Finland
! *
! *  Original Date: 01 Oct 1996
! *
! ****************************************************************************/

#include "huti_fdefs.h"
#include "../config.h"

!> \ingroup ElmerLib
!> \{

!-----------------------------------------------------------------------------
!>  Module defining utility routines & matrix storage for sparse
!>  matrix in Compressed Row Storage (CRS) format.
!-----------------------------------------------------------------------------
MODULE CRSMatrix

  USE Lists

  IMPLICIT NONE

CONTAINS


!-----------------------------------------------------------------------------
!> Search CRS matrix for what?
!-----------------------------------------------------------------------------
  FUNCTION CRS_Search( N,Array,val ) RESULT ( Index )
!-----------------------------------------------------------------------------
    INTEGER :: N,val,Array(:)
!-----------------------------------------------------------------------------
    INTEGER :: Lower, Upper,Lou,Index
!-----------------------------------------------------------------------------
    Index = 0
    Upper = N
    Lower = 1

    ! Handle the special case

    IF ( Upper == 0 ) RETURN

    DO WHILE( .TRUE. )
      IF ( Array(Lower) == val ) THEN
        Index = Lower
        EXIT
      ELSE IF ( Array(Upper) == val ) THEN
        Index = Upper
        EXIT
      END IF

      IF ( (Upper-Lower)>1 ) THEN
        Lou = ISHFT((Upper+Lower), -1)
        IF ( Array(Lou) < val ) THEN
          Lower = Lou
        ELSE
          Upper = Lou
        END IF
      ELSE
        EXIT
      END IF
    END DO

    RETURN

  END FUNCTION CRS_Search
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
!> Zero a CRS format matrix
!------------------------------------------------------------------------------
  SUBROUTINE CRS_ZeroMatrix(A)
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A  !< Structure holding the matrix
!------------------------------------------------------------------------------
    INTEGER :: i, j
#ifdef _OPENMP
    ! First touch matrix values with similar access pattern as in sparse dgemv
    !$OMP PARALLEL DO SHARED(A) PRIVATE(j) DEFAULT(NONE)
    DO i=1,A % NumberOfRows
      DO j=A % Rows(i),A % Rows(i+1)-1
        A % Values(j) = REAL(0, dp)
      END DO
    END DO
    !$OMP END PARALLEL DO
#else
    A % Values = 0.0d0
#endif
  END SUBROUTINE CRS_ZeroMatrix
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
!> Zero given row from a CRS format matrix
!------------------------------------------------------------------------------
  SUBROUTINE CRS_ZeroRow( A,n )
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A !< Structure holding the matrix
    INTEGER :: n        !< Row number to be zeroed
!------------------------------------------------------------------------------

    INTEGER :: i

    LOGICAL :: isMass, isDamp, EigenAnalysis, DampedAnalysis, HarmonicAnalysis, Found

    EigenAnalysis=.FALSE.; HarmonicAnalysis=.FALSE.
    DampedAnalysis = .FALSE.
    IF(ASSOCIATED(A % Solver)) THEN
       EigenAnalysis = A % Solver % NOFEigenValues > 0 .AND. &
           ListGetLogical( A % Solver % Values, 'Eigen Analysis',Found)

       DampedAnalysis =  EigenAnalysis .AND. &
           ListGetLogical( A % Solver % Values, 'Eigen System Damped', Found )

       HarmonicAnalysis = A % Solver % NOFEigenValues>0 .AND. &
          ListGetLogical( A % Solver % Values, 'Harmonic Analysis',Found)

    END IF

    isMass = .NOT.DampedAnalysis .AND. &
            (EigenAnalysis.OR.HarmonicAnalysis).AND.ASSOCIATED(A % MassValues)
    IF ( isMass ) &
      isMass = isMass .AND. SIZE(A % MassValues) == SIZE(A % Values)

    isDamp = (EigenAnalysis.OR.HarmonicAnalysis).AND.ASSOCIATED(A % DampValues)
    IF ( isDamp ) &
      isDamp = isDamp .AND. SIZE(A % DampValues) == SIZE(A % Values)

    A % Values(A % Rows(n):A % Rows(n+1)-1) = 0.0_dp
    IF ( isMass ) A % MassValues(A % Rows(n):A % Rows(n+1)-1) = 0.0_dp
    IF ( isDamp )  A % DampValues(A % Rows(n):A % Rows(n+1)-1) = 0.0_dp

  END SUBROUTINE CRS_ZeroRow
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
!>    Sort columns to ascending order for rows of a CRS format matrix-
!>    Optionally also sort the corresponding values of the matrix.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_SortMatrix( A, ValuesToo )
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A   !< Structure holding the matrix
    LOGICAL, OPTIONAL, INTENT(IN) :: ValuesToo  !< Should the values be sorted as well?
!------------------------------------------------------------------------------

    INTEGER :: i,j,n
    LOGICAL :: SortValues
    REAL(KIND=dp), POINTER :: Values(:)
    INTEGER, POINTER :: Cols(:),Rows(:),Diag(:)

    SortValues = .FALSE.
    IF ( PRESENT(ValuesToo) ) SortValues=ValuesToo

    Diag   => A % Diag
    Rows   => A % Rows
    Cols   => A % Cols
    IF ( SortValues ) Values => A % Values
    n = A % NumberOfRows

    IF ( .NOT. A % Ordered ) THEN
      IF ( SortValues ) THEN
        !$OMP PARALLEL DO DEFAULT(NONE) &
        !$OMP SHARED(Rows, Cols, Values, N) &
        !$OMP PRIVATE(i)
        DO i=1,N
          CALL SortF( Rows(i+1)-Rows(i),Cols(Rows(i):Rows(i+1)-1),Values(Rows(i):Rows(i+1)-1) )
        END DO
        !$OMP END PARALLEL DO
      ELSE
        !$OMP PARALLEL DO DEFAULT(NONE) &
        !$OMP SHARED(Rows, Cols, N) &
        !$OMP PRIVATE(i)
        DO i=1,N
          CALL Sort( Rows(i+1)-Rows(i),Cols(Rows(i):Rows(i+1)-1) )
        END DO
        !$OMP END PARALLEL DO
      END IF

      IF ( ASSOCIATED(Diag) ) THEN
        !$OMP PARALLEL DO DEFAULT(NONE) &
        !$OMP SHARED(Diag, Rows, Cols, N) &
        !$OMP PRIVATE(i,j)
        DO i=1,n
          DO j=Rows(i),Rows(i+1)-1
            IF ( Cols(j) == i ) THEN
              Diag(i) = j
              EXIT
            END IF
          END DO
        END DO
        !$OMP END PARALLEL DO
      END IF

      A % Ordered = .TRUE.
    END IF

  END SUBROUTINE CRS_SortMatrix
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!>    Sort columns to ascending order for rows of a CRS format matrix-
!>    Optionally also sort the corresponding values of the matrix.
!>    This operates just on a basic matrix type.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_SortBasicMatrix( A, ValuesToo )
!------------------------------------------------------------------------------
    TYPE(BasicMatrix_t), TARGET :: A  !< Structure holding the matrix
    LOGICAL, OPTIONAL, INTENT(IN) :: ValuesToo    !< Should the values be sorted as well?
!------------------------------------------------------------------------------

    INTEGER :: i,j,n

    LOGICAL :: SortValues
    REAL(KIND=dp), POINTER :: Values(:)
    INTEGER, POINTER :: Cols(:),Rows(:),Diag(:)

    SortValues = .FALSE.
    IF ( PRESENT(ValuesToo) ) SortValues=ValuesToo

    Diag   => A % Diag
    Rows   => A % Rows
    Cols   => A % Cols
    IF ( SortValues ) Values => A % Values
    n = A % NumberOfRows

    IF ( SortValues ) THEN
      DO i=1,N
        CALL SortF( Rows(i+1)-Rows(i),Cols(Rows(i):Rows(i+1)-1),Values(Rows(i):Rows(i+1)-1) )
      END DO
    ELSE
      DO i=1,N
          CALL Sort( Rows(i+1)-Rows(i),Cols(Rows(i):Rows(i+1)-1) )
      END DO
    END IF

    IF ( ASSOCIATED(Diag) ) THEN
      DO i=1,N
        DO j=Rows(i),Rows(i+1)-1
          IF ( Cols(j) == i ) THEN
            Diag(i) = j
            EXIT
          END IF
        END DO
      END DO
    END IF
  END SUBROUTINE CRS_SortBasicMatrix
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
!>    Fill in the column number to a CRS format matrix (values are not
!>    affected in any way).
!------------------------------------------------------------------------------
  SUBROUTINE CRS_MakeMatrixIndex( A,i,j,prev )
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A  !< Structure holding matrix
    INTEGER, INTENT(IN) :: i         !< row number of the matrix element
    INTEGER, INTENT(IN) :: j         !< column number of the matrix element
    INTEGER, OPTIONAL :: prev
!------------------------------------------------------------------------------

    INTEGER :: k,l,n
    INTEGER, POINTER :: Cols(:),Rows(:)

    Rows   => A % Rows
    Cols   => A % Cols

    n = Rows(i)
    l = Rows(i)
    IF(PRESENT(prev)) l=prev+1
    DO k=l,Rows(i+1)-1
      IF ( Cols(k) == j ) THEN
        RETURN
      ELSE IF ( Cols(k) < 1 ) THEN
        n = k
        EXIT
      END IF
    END DO

    IF ( Cols(n) >= 1 ) THEN
      WRITE( Message, * ) 'Trying to access non-existent column:',n,Cols(n)
      CALL Error( 'MakeMatrixIndex', Message )
      RETURN
    END IF

    Cols(n) = j
    IF(PRESENT(prev)) prev=n
  END SUBROUTINE CRS_MakeMatrixIndex
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
!>    Add a given value to an element of a  CRS format matrix.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_AddToMatrixElement( A,i,j,val,previ )
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A     !< Structure holding the matrix
    INTEGER, INTENT(IN) :: i         !< row number of the matrix element
    INTEGER, INTENT(IN) :: j         !< column number of the matrix element
    INTEGER, INTENT(INOUT), OPTIONAL :: previ     !< speed sequential access
    REAL(KIND=dp), INTENT(IN) :: val   !< value to be added to the matrix element
 !------------------------------------------------------------------------------
    INTEGER :: k
    REAL(KIND=dp), POINTER :: Values(:)
    INTEGER, POINTER :: Cols(:),Rows(:),Diag(:)
!------------------------------------------------------------------------------
    IF(i>A % NumberOfRows) THEN
      WRITE(Message,'(A,ES12.3)') 'Nonexistent row index for matrix entry:',val
      CALL Warn('CRS_AddToMatrixElement',Message)
      CALL Warn('CRS_AddToMatrixElement','Row: '//i2s(i)//' Col: '//i2s(j))
      CALL Warn('CRS_AddToMatrixElement','Number of Matrix rows:'//i2s(A % NumberOfRows))
      CALL Warn('CRS_AddToMatrixElement','Converting CRS to list')
      A % FORMAT = MATRIX_LIST; RETURN
    END IF

    Rows   => A % Rows
    Cols   => A % Cols
    Diag   => A % Diag
    Values => A % Values

    ! A row may lack the diagonal entry (Diag(i)=0), then search for it as for others.
    k = 0
    IF ( ASSOCIATED(Diag) .AND. i == j .AND. A % Ordered ) k = Diag(i)

    IF ( k <= 0 ) THEN
      IF(PRESENT(Previ)) THEN
        k = previ+1
        DO WHILE(k<Rows(i+1)-1)
          IF(Cols(k)==j) EXIT
          k = k+1
        END DO
        previ = k
        IF(Cols(k)/=j) RETURN
      ELSE
        k = CRS_Search( Rows(i+1)-Rows(i),Cols(Rows(i):Rows(i+1)-1),j )
        IF ( k==0 .AND. val/=0 ) THEN
          WRITE(Message,'(A,ES12.3)') 'Nonexistent col index for matrix entry:',val
          CALL Warn('CRS_AddToMatrixElement',Message)
          CALL Warn('CRS_AddToMatrixElement','Row: '//i2s(i)//' Col: '//i2s(j))
          CALL Warn('CRS_AddToMatrixElement','Number of Matrix rows:'//i2s(A % NumberOfRows))
          CALL Warn('CRS_AddToMatrixElement','Converting CRS to list')
          A % FORMAT = MATRIX_LIST
        END IF
        IF ( k==0 ) RETURN
        k = k + Rows(i) - 1
      END IF
    END IF
!$omp atomic
    Values(k) = Values(k) + val
  END SUBROUTINE CRS_AddToMatrixElement
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Check existence of a matrix element.
!------------------------------------------------------------------------------
  FUNCTION CRS_CheckMatrixElement( A,i,j ) RESULT ( Found )
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A                !< Structure holding the matrix
    INTEGER, INTENT(IN) :: i           !< row number of the matrix element
    INTEGER, INTENT(IN) :: j           !< column number of the matrix element
    LOGICAL :: Found                   !< Does the matrix element exist!
 !------------------------------------------------------------------------------
    INTEGER, POINTER :: Cols(:),Rows(:)
!------------------------------------------------------------------------------

    Found = .FALSE.
    IF(i > A % NumberOfRows) RETURN

    Rows => A % Rows
    Cols => A % Cols

    Found = ANY( Cols(Rows(i):Rows(i+1)-1) == j )

  END FUNCTION CRS_CheckMatrixElement
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
!> Check whether matrix has a symmetric topology
!------------------------------------------------------------------------------
  SUBROUTINE CRS_CheckSymmetricTopo( A )
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A     !< Structure holding the matrix
!------------------------------------------------------------------------------
    INTEGER :: i,j,k,k2,ns
    INTEGER, POINTER :: Cols(:),Rows(:)
    LOGICAL :: Hit
!------------------------------------------------------------------------------
    Rows   => A % Rows
    Cols   => A % Cols

    ns = 0

    DO i=1,A % NumberOfRows
      DO k=Rows(i),Rows(i+1)-1
        j=Cols(k)
        Hit = .FALSE.
        DO k2=Rows(j),Rows(j+1)-1
          IF(Cols(k2)==i) THEN
            Hit = .TRUE.
            EXIT
          END IF
        END DO
        IF(.NOT. Hit) THEN
          ns = ns + 1
          !PRINT *,'Not symmetric: ',i,j
        END IF
      END DO
    END DO

    CALL Info('CSR_CheckSymmetricTopo','Number of symmetry misses:'//I2S(ns))

  END SUBROUTINE CRS_CheckSymmetricTopo
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Check whether matrix has a symmetric topology
!------------------------------------------------------------------------------
  SUBROUTINE CRS_CheckComplexTopo( A )
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A     !< Structure holding the matrix
!------------------------------------------------------------------------------
    INTEGER :: i,j,k,i2,j2,k2,nc,nr
    LOGICAL :: ImRow,ImCol
    INTEGER, POINTER :: Cols(:),Rows(:)
    LOGICAL :: Hit
!------------------------------------------------------------------------------
    Rows   => A % Rows
    Cols   => A % Cols

    nr = 0
    nc = 0

    DO i=1,A % NumberOfRows
      ImRow = (MODULO(i,2)==0)
      IF(ImRow) THEN
        i2=i-1
      ELSE
        i2=i+1
      END IF

      DO k=Rows(i),Rows(i+1)-1
        j=Cols(k)
        ImCol = (MODULO(j,2)==0)
        IF(ImCol) THEN
          j2=j-1
        ELSE
          j2=j+1
        END IF

        ! We should find complementary entry on each row
        Hit = .FALSE.
        DO k2=Rows(i),Rows(i+1)-1
          IF(Cols(k2)==j2) THEN
            Hit = .TRUE.
            EXIT
          END IF
        END DO
        IF(.NOT. Hit) THEN
          nr = nr + 1
          !PRINT *,'No complement on row: ',i,j,j2,ImRow,ImCol
        END IF

        ! We should find complementary entry on each column
        Hit = .FALSE.
        DO k2=Rows(i2),Rows(i2+1)-1
          IF(Cols(k2)==j) THEN
            Hit = .TRUE.
            EXIT
          END IF
        END DO
        IF(.NOT. Hit) THEN
          nc = nc + 1
          !PRINT *,'No complement on column: ',i,j,i2,ImRow,ImCol
        END IF

      END DO
    END DO

    CALL Info('CSR_CheckComplexTopo','Number of row misses:'//I2S(nr))
    CALL Info('CSR_CheckComplexTopo','Number of col misses:'//I2S(nc))

  END SUBROUTINE CRS_CheckComplexTopo
!------------------------------------------------------------------------------





!------------------------------------------------------------------------------
!>    Set a given value to an element of a CRS format matrix.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_SetMatrixElement( A,i,j,val )
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A     !< Structure holding the matrix
    INTEGER, INTENT(IN) :: i         !< row number of the matrix element
    INTEGER, INTENT(IN) :: j         !< column number of the matrix element
    REAL(KIND=dp), INTENT(IN) :: val   !< new value of the matrix element
!------------------------------------------------------------------------------
    INTEGER :: k
    REAL(KIND=dp), POINTER :: Values(:)
    INTEGER, POINTER :: Cols(:),Rows(:),Diag(:)
!------------------------------------------------------------------------------

    IF(i>A % NumberOfRows) THEN
      A % FORMAT=MATRIX_LIST; RETURN
    END IF

    Rows   => A % Rows
    Cols   => A % Cols
    Diag   => A % Diag
    Values => A % Values

    ! A row may lack the diagonal entry (Diag(i)=0), then search for it as for others.
    k = 0
    IF ( ASSOCIATED(Diag) .AND. i == j .AND. A % Ordered ) k = Diag(i)

    IF ( k <= 0 ) THEN
       k = CRS_Search( Rows(i+1)-Rows(i),Cols(Rows(i):Rows(i+1)-1),j )
      IF ( k==0 ) THEN
         A % FORMAT = MATRIX_LIST
         RETURN
       END IF
       k = k + Rows(i) - 1
    END IF
    Values(k) = val
  END SUBROUTINE CRS_SetMatrixElement
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!>    Get a given matrix entry from CRS format matrix.
!------------------------------------------------------------------------------
  FUNCTION CRS_GetMatrixElement( A,i,j ) RESULT ( val )
!------------------------------------------------------------------------------
    TYPE(Matrix_t), INTENT(IN):: A     !< Structure holding the matrix
    INTEGER, INTENT(IN) :: i         !< row number of the matrix element
    INTEGER, INTENT(IN) :: j         !< column number of the matrix element
    REAL(KIND=dp) :: val   !< obtained value of the matrix element
!------------------------------------------------------------------------------
    INTEGER :: k
    REAL(KIND=dp), POINTER :: Values(:)
    INTEGER, POINTER :: Cols(:),Rows(:),Diag(:)
!------------------------------------------------------------------------------
    Rows   => A % Rows
    Cols   => A % Cols
    Diag   => A % Diag
    Values => A % Values

    val = REAL(0,dp)
    IF ( .NOT.ASSOCIATED(Diag).OR.i /= j .OR. .NOT. A % Ordered ) THEN
       k = CRS_Search( Rows(i+1)-Rows(i),Cols(Rows(i):Rows(i+1)-1),j )
      IF ( k==0 ) THEN
         PRINT*,'Trying to get value to nonexistent matrix element: ', i,j
         RETURN
       END IF
       k = k + Rows(i) - 1
    ELSE
       k = Diag(i)
    END IF
    val = Values(k)

  END FUNCTION CRS_GetMatrixElement
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!>    Get a given matrix entry from CRS format matrix and replace it with a new value
!------------------------------------------------------------------------------
  FUNCTION CRS_ChangeMatrixElement( A,i,j, NewVal ) RESULT ( OldVal )
!------------------------------------------------------------------------------
    TYPE(Matrix_t), INTENT(IN):: A     !< Structure holding the matrix
    INTEGER, INTENT(IN) :: i         !< row number of the matrix element
    INTEGER, INTENT(IN) :: j         !< column number of the matrix element
    REAL(KIND=dp), INTENT(IN) :: NewVal  !< Value to be set
    REAL(KIND=dp) :: OldVal !< Value to be gotten
!------------------------------------------------------------------------------

    INTEGER :: k
    REAL(KIND=dp), POINTER :: Values(:)
    INTEGER, POINTER :: Cols(:),Rows(:),Diag(:)
!------------------------------------------------------------------------------

    Rows   => A % Rows
    Cols   => A % Cols
    Diag   => A % Diag
    Values => A % Values

    OldVal = REAL(0, dp)
    IF ( .NOT.ASSOCIATED(Diag).OR.i /= j .OR. .NOT. A % Ordered ) THEN
       k = CRS_Search( Rows(i+1)-Rows(i),Cols(Rows(i):Rows(i+1)-1),j )
      IF ( k==0 ) THEN
         PRINT*,'Trying to change value of a nonexistent matrix element: ', i,j,NewVal
         RETURN
       END IF
       k = k + Rows(i) - 1
    ELSE
       k = Diag(i)
    END IF
!$omp critical
    OldVal = Values(k)
    Values(k) = NewVal
!$omp end critical

  END FUNCTION CRS_ChangeMatrixElement
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!>    Add a row together with another row of a CRS matrix, and thereafter zero it.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_MoveRow( A,n1,n2,coeff,staycoeff,movecoeff )
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A    !< Structure holding the matrix
    INTEGER, INTENT(IN) :: n1         !< Row number to be copied and zerod
    INTEGER, INTENT(IN) :: n2         !< Row number to be added
    REAL(KIND=dp),OPTIONAL :: coeff   !< Optional coefficient to multiply the row to be copied with
    REAL(KIND=dp),OPTIONAL :: staycoeff   !< Optional coefficient to multiply the staying row
    REAL(KIND=dp),OPTIONAL :: movecoeff   !< Optional coefficient to multiply the row copied to other direction
!------------------------------------------------------------------------------
    REAL(KIND=dp) :: val, c, d
    INTEGER :: i,j,i2
    REAL(KIND=dp), ALLOCATABLE :: Row2(:)


    ! memorize the row that will be written over
    IF( PRESENT( movecoeff ) ) THEN
      i = A % Rows(n2+1)-A % Rows(n2)
      ALLOCATE( Row2(i) )
      DO i = A % Rows(n2), A % Rows(n2+1)-1
        i2 = i - A % Rows(n2) + 1
        j = A % Cols(i)
        val = A % Values(i)
        Row2(i2) = val
      END DO
    END IF


    IF( PRESENT(Coeff)) THEN
      c = coeff
    ELSE
      c = 1.0_dp
    END IF

    IF( PRESENT(StayCoeff)) THEN
      d = StayCoeff
    ELSE
      d = 0.0_dp
    END IF

    DO i=A % Rows(n1),A % Rows(n1+1)-1
      j = A % Cols(i)
      val = A % Values(i)
      IF( ABS( val ) > TINY( val ) ) THEN
        A % Values(i) = d * val
        CALL CRS_AddToMatrixElement( A,n2,j,c*val )
      END IF
    END DO

    IF( PRESENT( movecoeff ) ) THEN
      DO i = A % Rows(n2), A % Rows(n2+1)-1
        i2 = i - A % Rows(n2) + 1
        j = A % Cols(i)
        val = Row2(i2)
        IF( ABS( val ) > TINY( val ) ) THEN
          CALL CRS_AddToMatrixElement( A,n1,j,movecoeff*val )
        END IF
      END DO
    END IF


  END SUBROUTINE CRS_MoveRow
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
!>    Add a set of values (.i.e. element stiffness matrix) to a CRS format
!>    matrix.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_GlueLocalMatrix( A,N,Dofs,Indeces,LocalMatrix,GlobalValues )
!------------------------------------------------------------------------------
     TYPE(Matrix_t) :: A  !< Structure holding matrix
     REAL(KIND=dp), INTENT(IN) :: LocalMatrix(:,:)  !< A (N x Dofs) x ( N x Dofs) matrix holding the values to be added to the CRS format matrix
     INTEGER, INTENT(IN) :: N             !< Number of nodes in element
     INTEGER, INTENT(IN) :: Dofs          !< Number of degrees of freedom for one node
     INTEGER, INTENT(IN) :: Indeces(:)    !< Maps element node numbers to global (or partition) node numbers
                                          !! (to matrix rows and columns, if Dofs = 1)
     REAL(KIND=dp), OPTIONAL, TARGET :: GlobalValues(:)
!------------------------------------------------------------------------------
     INTEGER :: i,j,k,l,c,cp,Row,Col
     REAL(KIND=dp), POINTER :: Values(:)
     INTEGER, POINTER :: Cols(:),Rows(:),Diag(:)
!------------------------------------------------------------------------------

     Diag   => A % Diag
     Rows   => A % Rows
     Cols   => A % Cols
     IF(PRESENT(GlobalValues)) THEN
       Values => GlobalValues
     ELSE
       Values => A % Values
     END IF

     IF ( Dofs == 1 ) THEN
       DO i=1,n
         Row = Indeces(i)
         IF ( Row <=0 ) CYCLE
         IF ( Diag(Row) <= 0) CYCLE
         DO j=1,n
           Col = Indeces(j)
           IF ( Col <= 0 ) CYCLE
           IF (Col >= Row) THEN
             c = BinarySearch(Cols, Col, Diag(Row), Rows(Row+1)-1)
           ELSE
             c = BinarySearch(Cols, Col, Rows(Row), Diag(Row)-1)
           END IF
           IF (c > 0) THEN
!$omp atomic
             Values(c) = Values(c) + LocalMatrix(i,j)
           END IF
         END DO
       END DO
     ELSE
       DO i=1,N
          DO k=0,Dofs-1
             IF ( Indeces(i) <= 0 ) CYCLE
             Row  = Dofs * Indeces(i) - k
             IF ( Diag(Row) <= 0)  CYCLE
             DO j=1,N
                cp = 0
                DO l=0,Dofs-1
                   IF ( Indeces(j) <= 0 ) CYCLE
                   Col  = Dofs * Indeces(j) - l
                   ! A node's columns are adjacent in the row, so try the slot
                   ! next to the previous hit before searching.
                   c = 0
                   IF ( cp > Rows(Row) ) THEN
                     IF ( Cols(cp-1)==Col ) c = cp-1
                   END IF
                   IF ( c == 0 ) THEN
                     IF ( Col >= Row ) THEN
                       c = BinarySearch(Cols, Col, Diag(Row), Rows(Row+1)-1)
                     ELSE
                       c = BinarySearch(Cols, Col, Rows(Row), Diag(Row)-1)
                     END IF
                   END IF
                   IF (c > 0) THEN
                     cp = c
!$omp atomic
                     Values(c) = Values(c) + LocalMatrix(Dofs*i-k,Dofs*j-l)
                   END IF
                END DO
             END DO
          END DO
       END DO
     END IF

  CONTAINS

    PURE FUNCTION BinarySearch(arr, key, lind, tind) RESULT(keyloc)
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: arr(:)
      INTEGER, INTENT(IN) :: key, lind, tind
      INTEGER, PARAMETER :: LINSEARCHTHRESH = 8
      INTEGER :: keyloc
      INTEGER :: li, ti, mi
      li = lind
      ti = tind
      DO WHILE ((li+LINSEARCHTHRESH)<ti)
        mi = li + ((ti - li) / 2)
        IF (arr(mi)<key) THEN
          li = mi + 1
        ELSE
          ti = mi
        END IF
      END DO
      IF (li<ti) THEN
        keyloc = 0
        DO mi=li,ti
          IF (arr(mi)==key) keyloc = mi
        END DO
      ELSE IF (li == ti .AND. arr(li)==key) THEN
        keyloc = li
      ELSE
        keyloc = 0
      END IF
    END FUNCTION BinarySearch

  END SUBROUTINE CRS_GlueLocalMatrix
!------------------------------------------------------------------------------


  SUBROUTINE CRS_GlueLocalMatrixVec(Gmtr, N, NDOFs, Indices, Lmtr, MCAssembly, MaskedAssembly)
    TYPE(Matrix_t) :: Gmtr                   !< Global matrix
    INTEGER, INTENT(IN) :: N                 !< Number of nodes in element
    INTEGER, INTENT(IN) :: NDOFs             !< Number of degrees of freedom for one node
    INTEGER, INTENT(IN) CONTIG :: Indices(:) !< Maps element node numbers to global (or partition) node numbers
    REAL(KIND=dp), INTENT(IN) CONTIG :: Lmtr(:,:)   !< A (N x Dofs) x ( N x Dofs) matrix holding the values to be added
    LOGICAL :: MCAssembly                    !< Is the assembly multicolored or not (free of race conditions)
    LOGICAL :: MaskedAssembly                !< Does the assembly need masking for indices

    ! Local storage
    INTEGER :: Lind((N*NDOFs)*(N*NDOFs))
    REAL(KIND=dp) :: Lvals((N*NDOFs)*(N*NDOFs))
    INTEGER :: pind(N)

    INTEGER :: i,j, nzind
    INTEGER :: ci, ri, rli, rti, rdof, cdof, nidx, pnidx

    ! Entries the CRS structure has no room for; see NoteMissingEntry below.
    INTEGER :: nmiss, missrow, misscol
    REAL(KIND=dp) :: missmax
    CHARACTER(LEN=256) :: msg

    INTEGER, POINTER CONTIG :: gia(:), gja(:)
    REAL(KIND=dp), POINTER CONTIG :: gval(:)
!DIR$ ATTRIBUTES ALIGN:64::Lind
!DIR$ ATTRIBUTES ALIGN:64::Lvals

    gia  => Gmtr % Rows
    gja   => Gmtr % Cols
    gval => Gmtr % Values

    pnidx = -8

    nmiss = 0
    missrow = 0
    misscol = 0
    missmax = 0.0_dp

    ! Get permutation such that Indices(pind(1:N)) is sorted
!DIR$ INLINE
    CALL InsertionSort(N, Indices, pind)

    ! Check if vector masking is needed
    IF (MaskedAssembly) THEN
      ! Masking and counting needed in the assignment (slower)
      IF (NDOFs == 1) THEN
        ! Separate case for only 1 DOF per node

        ! Construct index array
        nzind = 0
        DO i=1,N
          IF (Indices(pind(i)) > 0) THEN
            ! Row index
            ri = Indices(pind(i))

            ! Get row pointers
            rli = gia(ri)
            rti = gia(ri+1)-1
            pnidx = rli - 9
            DO j=1,N
              ! Get global matrix index for entry (ri,Indices(j)).
              IF (Indices(pind(j)) > 0) THEN
                ! Get global matrix index for entry (ri,Indices(j)).
!DIR$ INLINE
                nidx = GetNextIndex(gja,Indices(pind(j)), rli, rti)
                IF (nidx == 0) THEN
                  CALL NoteMissingEntry(ri, Indices(pind(j)), Lmtr(pind(i),pind(j)))
                  CYCLE
                END IF
                nzind = nzind + 1
                Lind(nzind)=nidx
                Lvals(nzind)=Lmtr(pind(i),pind(j))
#ifdef __INTEL_COMPILER
                ! Issue prefetch for every new cache line of gval(nidx)
                IF (nidx > pnidx+8) THEN
                  CALL MM_PREFETCH(gval(nidx),2)
                  pnidx = nidx
                END IF
#endif
              END IF
            END DO
          END IF
        END DO
      ELSE
        ! More than 1 DOF per node
        ! Construct index array
        nzind = 0
        DO i=1,N
          IF (Indices(pind(i)) > 0) THEN
            DO rdof=1,NDOFs
              ! Row index
              ri = NDOFs*(Indices(pind(i))-1)+rdof

              ! Get row pointers
              rli = gia(ri)
              rti = gia(ri+1)-1
              pnidx = rli - 9
              DO j=1,N
                IF (Indices(pind(j)) > 0) THEN
                  DO cdof=1,NDOFs
                    ci = NDOFs*(Indices(pind(j))-1)+cdof
                    ! Get global matrix index for entry (ri,ci).
!DIR$ INLINE
                    nidx=GetNextIndex(gja, ci, rli, rti)
                    IF (nidx == 0) THEN
                      CALL NoteMissingEntry(ri, ci, &
                          Lmtr(NDOFs*(pind(i)-1)+rdof, NDOFs*(pind(j)-1)+cdof))
                      CYCLE
                    END IF
                    nzind = nzind + 1
                    Lind(nzind)=nidx
                    Lvals(nzind)=Lmtr(NDOFs*(pind(i)-1)+rdof,&
                                           NDOFs*(pind(j)-1)+cdof)
#ifdef __INTEL_COMPILER
                    ! Issue prefetch for every new cache line of gval(nidx)
                    IF (nidx > pnidx+8) THEN
                      CALL MM_PREFETCH(gval(nidx),2)
                      pnidx = nidx
                    END IF
#endif
                  END DO
                END IF
              END DO
            END DO
          END IF
        END DO
      END IF ! NDOFs==1 check

    ELSE
      ! No masking needed (faster)
      IF (NDOFs == 1) THEN
        ! Separate case for only 1 DOF per node

        ! Construct index array. A running nzind rather than the N*(i-1)+j layout
        ! this used to have, so that an entry the structure lacks can be left out
        ! the same way as in the masked branches above. Nothing outside the
        ! contribution loop below depends on the packing.
        nzind = 0
        DO i=1,N
          ! Row index
          ri = Indices(pind(i))

          ! Get row pointers
          rli = gia(ri)
          rti = gia(ri+1)-1
          pnidx = rli - 9
          DO j=1,N
            ! Get global matrix index for entry (ri,Indices(j)).
!DIR$ INLINE
            nidx=GetNextIndex(gja,Indices(pind(j)), rli, rti)
            IF (nidx == 0) THEN
              CALL NoteMissingEntry(ri, Indices(pind(j)), Lmtr(pind(i),pind(j)))
              CYCLE
            END IF
            nzind = nzind + 1
            Lind(nzind)=nidx
            Lvals(nzind)=Lmtr(pind(i),pind(j))
#ifdef __INTEL_COMPILER
            ! Issue prefetch for every new cache line of gval(nidx)
            IF (nidx > pnidx+8) THEN
              CALL MM_PREFETCH(gval(nidx),2)
              pnidx = nidx
            END IF
#endif
          END DO
        END DO
      ELSE
        ! More than 1 DOF per node

        ! Construct index array
        nzind = 0
        DO i=1,N
          DO rdof=1,NDOFs
            ! Row index
            ri = NDOFs*(Indices(pind(i))-1)+rdof

            ! Get row pointers
            rli = gia(ri)
            rti = gia(ri+1)-1
            pnidx = rli - 9
            DO j=1,N
              DO cdof=1,NDOFs
                ci = NDOFs*(Indices(pind(j))-1)+cdof
                ! Get global matrix index for entry (ri,ci).
!DIR$ INLINE
                nidx = GetNextIndex(gja, ci, rli, rti)
                IF (nidx == 0) THEN
                  CALL NoteMissingEntry(ri, ci, &
                      Lmtr(NDOFs*(pind(i)-1)+rdof, NDOFs*(pind(j)-1)+cdof))
                  CYCLE
                END IF
                nzind = nzind + 1
                Lind(nzind) = nidx
                Lvals(nzind) = Lmtr(NDOFs*(pind(i)-1)+rdof, NDOFs*(pind(j)-1)+cdof)
#ifdef __INTEL_COMPILER
                ! Issue prefetch for every new cache line of gval(nidx)
                IF (nidx > pnidx+8) THEN
                  CALL MM_PREFETCH(gval(nidx),2)
                  pnidx = nidx
                END IF
#endif
              END DO
            END DO
          END DO
        END DO
      END IF ! NDOFs==1 check
    END IF ! Masking check

    ! Entries the CRS structure does not have have been left out above. Report them
    ! on the same terms as the scalar path, CRS_AddToMatrixElement, which drops a
    ! zero valued one without a word and warns about a nonzero one:
    !
    !   IF ( k==0 .AND. val/=0 ) THEN ... Warn ... ; A % FORMAT = MATRIX_LIST ; END IF
    !   IF ( k==0 ) RETURN
    !
    ! The parallel radiation tests hit the silent case: the boundary local matrix
    ! carries zeroes for radiation couplings the matrix topology never reserved.
    ! Serially those went through the scalar path and were dropped as intended, and
    ! it was only the default "Vector Assembly = nthr > 1" that made anything appear
    ! to be thread dependent about it.
    !
    ! Deliberately not doing the scalar path's A % FORMAT = MATRIX_LIST here. That
    ! only helps subsequent additions -- the offending value is dropped either way --
    ! and it would be an unsynchronised write to the shared matrix from what may be
    ! a threaded assembly loop.
    IF (nmiss > 0 .AND. missmax > 0.0_dp) THEN
      WRITE(msg,'(A,I0,A,I0,A,I0,A,ES12.3)') 'Dropped ',nmiss, &
          ' entries absent from the matrix structure, largest at row ',missrow, &
          ' col ',misscol,' value ',missmax
      CALL Warn('CRS_GlueLocalMatrixVec',msg)
    END IF

    ! The actual contribution loop.
    !
    ! Neither branch is bitwise reproducible run to run under threading, and
    ! that is a property of the accumulation rather than of anything fixable
    ! here. The ATOMIC protects against a lost update but says nothing about
    ! the order two threads reach the same entry in, and floating point
    ! addition is not associative.
    !
    ! Measured with HeatSolveVec on a 4000 element mesh, 37076 nonzeroes, the
    ! assembled matrix dumped through "Linear System Save" and compared
    ! bitwise: identical across six runs at four and at eight threads, and
    ! different on every one of six runs at sixteen and at thirty-two. Where
    ! it differs, 33 to 315 entries move, by at most 4.4e-16 relative, with
    ! the nonzero count unchanged -- last-bit reordering, not a lost update.
    ! It takes oversubscription to show at all because !$OMP DO defaults to a
    ! static schedule: threads only contend where their chunks meet, and the
    ! thread opening a chunk almost always reaches those entries before the
    ! one closing the previous chunk does.
    !
    ! Making this branch deterministic in place would mean staging the
    ! contributions per thread and merging them in thread order, i.e. nnz *
    ! nthreads doubles, or accumulating in fixed point, which is exact and
    ! order free but changes every value relative to the serial sum. Neither
    ! is worth a last-bit effect.
    !
    ! The MCAssembly branch is not the answer either, although it looks like
    ! it should be: a colour is race free within itself, so the order is
    ! fixed once the colouring is. It is not. ElmerGraphColour is threaded and
    ! partitions differently from run to run -- 357/357/6 elements in the
    ! first three colours on one run of the case above, 356/356/8 on the next
    ! two -- so which colour an element lands in, and hence the order the
    ! colours deposit into a shared entry, varies. Deterministic threaded
    ! assembly needs a deterministic colouring; it does not need a change to
    ! the two loops below.
    IF (MCAssembly) THEN
      ELMER_OMP_SIMD
      DO i=1,nzind
        gval(Lind(i)) = gval(Lind(i)) + Lvals(i)
      END DO
    ELSE
      DO i=1,nzind
        !$OMP ATOMIC
        gval(Lind(i)) = gval(Lind(i)) + Lvals(i)
      END DO
    END IF

  CONTAINS

    PURE FUNCTION BinarySearch(arr, key, lind, tind) RESULT(keyloc)
      IMPLICIT NONE

      INTEGER, INTENT(IN) CONTIG :: arr(:)
      INTEGER, INTENT(IN) :: key, lind, tind

      INTEGER, PARAMETER :: LINSEARCHTHRESH = 8
      INTEGER :: keyloc
      INTEGER :: li, ti, mi

      li = lind
      ti = tind
      DO WHILE ((li+LINSEARCHTHRESH)<ti)
        ! Compute midpoint
        mi = li + ((ti - li) / 2)

        IF (arr(mi)<key) THEN
          li = mi + 1
        ELSE
          ti = mi
        END IF
      END DO

      IF (li<ti) THEN
        keyloc = 0
        DO mi=li,ti
          IF (arr(mi)==key) keyloc = mi
        END DO
      ELSE IF (li == ti .AND. arr(li)==key) THEN
        keyloc = li
      ELSE
        keyloc = 0
      END IF
    END FUNCTION BinarySearch

    ! Find index matching key from arr(lind:tind). lind is advanced to the location
    ! of arr(keyloc)=key, so that the next and larger key can carry on from there.
    !
    ! Returns 0 when the key is not in arr(lind:tind), leaving lind alone, and the
    ! caller must then not touch the matrix. This used to return tind+1 instead,
    ! with no not-found case at all, which aliases onto the first entry of the next
    ! row -- and on the last row is gval(nnz+1), one element past A % Values. That
    ! is the invalid 8 byte read and write valgrind reports from the parallel
    ! radiation tests. Leaving lind alone on a miss keeps the monotonic advance
    ! correct: a later, larger key still cannot sit before the current position.
    FUNCTION GetNextIndex(arr, key, lind, tind) RESULT(keyloc)
      IMPLICIT NONE

      INTEGER, INTENT(IN) CONTIG :: arr(:)
      INTEGER, INTENT(IN) :: key
      INTEGER, INTENT(INOUT) :: lind
      INTEGER, INTENT(IN) :: tind
      INTEGER :: keyloc

      INTEGER :: ci

!DIR$ NOVECTOR
      DO ci=lind,tind
         IF (arr(ci)==key) EXIT
      END DO
      IF (ci > tind) THEN
        keyloc = 0
      ELSE
        keyloc = ci
        lind = keyloc
      END IF
    END FUNCTION GetNextIndex

    ! Bookkeeping for entries the CRS structure does not have, so that one warning
    ! can be issued per call instead of one per entry.
    SUBROUTINE NoteMissingEntry( row, col, val )
      INTEGER, INTENT(IN) :: row, col
      REAL(KIND=dp), INTENT(IN) :: val

      nmiss = nmiss + 1
      IF ( ABS(val) > missmax ) THEN
        missmax = ABS(val)
        missrow = row
        misscol = col
      END IF
    END SUBROUTINE NoteMissingEntry

  END SUBROUTINE CRS_GlueLocalMatrixVec

  SUBROUTINE InsertionSort(N, val, ind)
    IMPLICIT NONE
    INTEGER, INTENT(in) :: N, val(N)
    INTEGER, INTENT(inout) :: ind(N)
    INTEGER :: tmp, i, j

    ind(1)=1
    DO i=2,N
      tmp=i
      ! Make room to move val(ind(i)) to its final place
      ! in the sorted sequence val(ind(1)) ... val(ind(i-1))
      DO j=i-1,1,-1
        IF (val(ind(j))<=val(tmp)) EXIT
        ind(j+1)=ind(j)
      END DO

      ind(j+1)=tmp
    END DO
  END SUBROUTINE InsertionSort

!------------------------------------------------------------------------------
!>    Add a set of values (.i.e. element stiffness matrix) to a CRS format
!>    matrix. For this matrix the entries are ordered so that first for one
!>    dof you got all nodes, and then for second etc. There may be an offset
!>    to the entries making the subroutine suitable for coupled monolithic
!>    matrix assembly.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_GlueLocalSubMatrix( A,row0,col0,Nrow,Ncol,RowInds,ColInds,&
                  RowDofs,ColDofs,LocalMatrix )
!------------------------------------------------------------------------------
     REAL(KIND=dp), INTENT(IN) :: LocalMatrix(:,:)  !< A (Nrow x RowDofs) x ( Ncol x ColDofs) matrix holding the values to be
                                                    !!            added to the CRS format matrix
     TYPE(Matrix_t) :: A           !< Structure holding matrix
     INTEGER, INTENT(IN) :: Nrow   !< Number of nodes for the row variable
     INTEGER, INTENT(IN) :: Ncol   !< Number of nodes for the column variable
     INTEGER, INTENT(IN) :: RowDofs  !< Number of dofs for row variable
     INTEGER, INTENT(IN) :: ColDofs  !< Number of dofs for column variable
     INTEGER, INTENT(IN) :: Col0     !< Offset for column variable
     INTEGER, INTENT(IN) :: Row0     !< Offset for row variable
     INTEGER, INTENT(IN) :: RowInds(:)  !< Permutation of the row dofs
     INTEGER, INTENT(IN) :: ColInds(:)  !< Permutation of the column dofs
!------------------------------------------------------------------------------
     INTEGER :: i,j,k,l,c,Row,Col
     INTEGER, POINTER :: Cols(:),Rows(:),Diag(:)
     REAL(KIND=dp), POINTER :: Values(:)
!------------------------------------------------------------------------------
     Diag   => A % Diag
     Rows   => A % Rows
     Cols   => A % Cols
     Values => A % Values

     DO i=1,Nrow
        DO k=0,RowDofs-1
           IF ( RowInds(i) <= 0 ) CYCLE
           Row  = Row0 + RowDofs * RowInds(i) - k
           DO j=1,Ncol
              DO l=0,ColDofs-1
                 IF ( ColInds(j) <= 0 ) CYCLE
                 Col  = Col0 + ColDofs * ColInds(j) - l
                 c = BinarySearch(Cols, Col, Rows(Row), Rows(Row+1)-1)
                 IF (c > 0) THEN
!$omp atomic
                   Values(c) = Values(c) + LocalMatrix(RowDofs*i-k,ColDofs*j-l)
                 ELSE
                   PRINT *, 'NO HIT', Row, Col
                 END IF
               END DO
            END DO
         END DO
      END DO

  CONTAINS

    PURE FUNCTION BinarySearch(arr, key, lind, tind) RESULT(keyloc)
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: arr(:)
      INTEGER, INTENT(IN) :: key, lind, tind
      INTEGER, PARAMETER :: LINSEARCHTHRESH = 8
      INTEGER :: keyloc
      INTEGER :: li, ti, mi
      li = lind
      ti = tind
      DO WHILE ((li+LINSEARCHTHRESH)<ti)
        mi = li + ((ti - li) / 2)
        IF (arr(mi)<key) THEN
          li = mi + 1
        ELSE
          ti = mi
        END IF
      END DO
      IF (li<ti) THEN
        keyloc = 0
        DO mi=li,ti
          IF (arr(mi)==key) keyloc = mi
        END DO
      ELSE IF (li == ti .AND. arr(li)==key) THEN
        keyloc = li
      ELSE
        keyloc = 0
      END IF
    END FUNCTION BinarySearch

    END SUBROUTINE CRS_GlueLocalSubMatrix
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> When Dirichlet conditions are set by zeroing the row except for setting
!> the diagonal entry to one, the matrix symmetry is broken. This routine
!> maintains the symmetric structure of the matrix equation.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_SetSymmDirichlet( A,b,n,val,s)
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A       !< Structure holding matrix
    INTEGER, INTENT(IN) :: n              !< Index of the dofs to be fixed
    REAL(KIND=dp) :: b(:)     !< right-hand-side of the matrix equation
    REAL(KIND=dp), INTENT(IN) :: val      !< Dirichlet value to be set
    REAL(KIND=dp), OPTIONAL :: s
!------------------------------------------------------------------------------
    INTEGER :: i,j,k,l,k1,k2
    REAL(KIND=dp) :: t,ss
    LOGICAL :: isMass, isDamp

    IF( PRESENT( s ) ) THEN
      ss = s
    ELSE
      ss = 1.0_dp
    END IF

    isMass = ASSOCIATED(A % MassValues)
    IF ( isMass ) &
      isMass = isMass .AND. SIZE(A % MassValues) == SIZE(A % Values)

    isDamp = ASSOCIATED(A % DampValues)
    IF ( isDamp ) &
      isDamp = isDamp .AND. SIZE(A % DampValues) == SIZE(A % Values)

!    IF(.NOT.A % NoDirichlet) THEN
    DO l=A % Rows(n),A % Rows(n+1)-1
      i = A % Cols(l)

      ! Cycle the diagonal entry that will be the last to set
      IF ( i == n ) CYCLE

      ! The range of indexes to scan over assuming they are sorted
      IF ( n > i ) THEN
        k1 = A % Diag(i)+1
        k2 = A % Rows(i+1)-1
      ELSE
        k1 = A % Rows(i)
        k2 = A % Diag(i)-1
      END IF

      k = k2 - k1 + 1
      IF ( k <= 30 ) THEN
        DO j = k1, k2
          IF ( A % Cols(j) == n ) THEN
            b(i) = b(i) - A % Values(j) * val
            A % Values(j) = 0.0_dp
            IF ( isMass ) A % MassValues(j) = 0._dp
            IF ( isDamp ) A % DampValues(j) = 0._dp
            EXIT
          ELSE IF ( A % Cols(j) > n ) THEN
            EXIT
          END IF
        END DO
      ELSE
        j = CRS_Search( k,A % Cols(k1:k2),n )
        IF ( j > 0 ) THEN
          j = j + k1 - 1
          b(i) = b(i) - A % Values(j) * val
          A % Values(j) = 0.0_dp
          IF ( isMass ) A % MassValues(j) = 0._dp
          IF ( isDamp ) A % DampValues(j) = 0._dp
        END IF
      END IF
    END DO

    CALL CRS_ZeroRow(A,n)
    A % Values(A % Diag(n)) = ss
    b(n) = ss * val
       !     END IF

    !IF(ALLOCATED(A % Dvalues)) THEN
      !A % DValues(n) = val
    !ELSE
    !  b(n) = s * val
    !END IF
      !IF(ALLOCATED(A % ConstrainedDOF))
      !A % ConstrainedDOF(n) = .TRUE.
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_SetSymmDirichlet
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> When Dirichlet conditions are set by zeroing the row except for setting
!> the diagonal entry to one, the matrix symmetry is broken. This routine
!> maintains the symmetric structure of the matrix equation.
!> This routine different from the one above in that only the matrix entries
!> NOT on the row of the dirichlet condition are set.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_ElimSymmDirichlet(A,b)
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A       !< Structure holding matrix
    REAL(KIND=dp) :: b(:)     !< right-hand-side of the matrix equation
!------------------------------------------------------------------------------
    INTEGER :: i,j,k,l,n
    REAL(KIND=dp) :: t,val
    LOGICAL :: isMass, isDamp

    isMass = ASSOCIATED(A % MassValues)
    IF ( isMass ) &
        isMass = isMass .AND. SIZE(A % MassValues) == SIZE(A % Values)

    isDamp = ASSOCIATED(A % DampValues)
    IF ( isDamp ) &
        isDamp = isDamp .AND. SIZE(A % DampValues) == SIZE(A % Values)


    DO n=1,A % NumberOfRows

      ! There is no point eliminating entries in a row that will be nullified in the end
      IF( A % ConstrainedDOF(n) ) CYCLE

      DO l=A % Rows(n),A % Rows(n+1)-1
        i = A % Cols(l)
        IF( A % ConstrainedDOF(i) ) THEN
          b(n) = b(n) - A % Values(l) * A % DValues(i)

          A % Values(l) = 0.0_dp
          IF ( isMass ) A % MassValues(l) = 0._dp
          IF ( isDamp ) A % DampValues(l) = 0._dp
        END IF
      END DO
    END DO

    !------------------------------------------------------------------------------
  END SUBROUTINE CRS_ElimSymmDirichlet
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Computes the rowsum of a given row in a CRS matrix.
!------------------------------------------------------------------------------
FUNCTION CRS_RowSum( A,k ) RESULT(rsum)
!------------------------------------------------------------------------------
   TYPE(Matrix_t), INTENT(IN) :: A       !< Structure holding matrix
   INTEGER, INTENT(IN) :: k              !< Row index
   REAL(KIND=dp) :: rsum                 !< Sum of the entries on the row
!------------------------------------------------------------------------------
   INTEGER :: i

   rsum = 0.0D0
   DO i=A % Rows(k), A % Rows(k+1)-1
     rsum  = rsum + A % Values( i )
   END DO
!------------------------------------------------------------------------------
END FUNCTION CRS_RowSum
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Computes the absolute rowsum of a given row in a CRS matrix.
!------------------------------------------------------------------------------
FUNCTION CRS_RowSumAbs( A,k ) RESULT(rsum)
!------------------------------------------------------------------------------
  TYPE(Matrix_t), INTENT(IN) :: A       !< Structure holding matrix
  INTEGER, INTENT(IN) :: k              !< Row index
  REAL(KIND=dp) :: rsum                 !< Sum of the entries on the row
!------------------------------------------------------------------------------
  INTEGER :: i

  rsum = 0.0D0
  DO i=A % Rows(k), A % Rows(k+1)-1
    rsum  = rsum + ABS( A % Values( i ) )
  END DO
!------------------------------------------------------------------------------
END FUNCTION CRS_RowSumAbs
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Computes information on the matrix rowsums.
!------------------------------------------------------------------------------
SUBROUTINE CRS_RowSumInfo( A, Values )
!------------------------------------------------------------------------------
   TYPE(Matrix_t), INTENT(IN) :: A
   REAL(KIND=dp), POINTER, OPTIONAL :: Values(:)
!------------------------------------------------------------------------------
   REAL(KIND=dp), POINTER :: PValues(:)
   INTEGER :: i,j,k
   REAL(KIND=dp) :: val,rsum,absrsum
   REAL(KIND=dp) :: minrsum,maxrsum,minabsrsum,maxabsrsum
!------------------------------------------------------------------------------

   minrsum = HUGE(minrsum)
   maxrsum = -HUGE(maxrsum)
   minabsrsum = HUGE(minabsrsum)
   maxabsrsum = 0.0_dp

   IF( PRESENT( Values ) ) THEN
     PValues => Values
   ELSE
     PValues => A % Values
   END IF

   DO i=1,A % NumberOfRows
     rsum = 0.0_dp
     absrsum = 0.0_dp

     DO j=A % Rows(i), A % Rows(i+1)-1
       val = PValues( j )
       rsum = rsum + val
       absrsum = absrsum + ABS( val )
     END DO

     minrsum = MIN( minrsum, rsum )
     maxrsum = MAX( maxrsum, rsum )
     minabsrsum = MIN( minabsrsum, absrsum )
     maxabsrsum = MAX( maxabsrsum, absrsum )
   END DO

   WRITE( Message,'(A,ES12.4)') 'Total sum:',SUM( PValues )
   CALL Info( 'CRS_RowSumInfo', Message )
   WRITE( Message,'(A,2ES12.4)') 'Rowsum range:',minrsum,maxrsum
   CALL Info( 'CRS_RowSumInfo', Message )
   WRITE( Message,'(A,2ES12.4)') 'Absolute rowsum range:',minabsrsum,maxabsrsum
   CALL Info( 'CRS_RowSumInfo', Message )

!------------------------------------------------------------------------------
 END SUBROUTINE CRS_RowSumInfo
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
!>    Create the structures required for a CRS format matrix.
!------------------------------------------------------------------------------
  FUNCTION CRS_CreateMatrix( N,Total,RowNonzeros,Ndeg,Reorder,AllocValues,SetRows ) RESULT(A)
!------------------------------------------------------------------------------
    INTEGER, INTENT(IN) :: N    !< Number of rows in the matrix
    INTEGER, INTENT(IN) :: Total  !< Total number of nonzero entries in the matrix
    INTEGER, INTENT(IN) :: Ndeg   !< Negrees of freedom
    INTEGER, INTENT(IN), OPTIONAL :: RowNonzeros(:)  !< Number of nonzero entries in rows of the matrix
    INTEGER, INTENT(IN) :: Reorder(:)      !< Permutation index for bandwidth reduction
    LOGICAL, INTENT(IN) :: AllocValues     !< Should the values arrays be allocated ?
    LOGICAL, INTENT(IN), OPTIONAL :: SetRows
    TYPE(Matrix_t), POINTER :: A  !>  Pointer to the created Matrix_t structure.
!------------------------------------------------------------------------------
    INTEGER :: i,j,k,istat
    INTEGER, POINTER CONTIG :: InvPerm(:)
    LOGICAL :: SetRowSizes
!------------------------------------------------------------------------------

    CALL Info('CRS_CreateMatrix','Creating CRS Matrix of size: '//I2S(n),Level=12)

    SetRowSizes = .TRUE.
    IF( PRESENT( SetRows ) ) SetRowSizes = SetRows

    A => AllocateMatrix()

    ALLOCATE( A % Rows(n+1),A % Diag(n),STAT=istat )
    IF ( istat /= 0 ) THEN
      CALL Fatal( 'CRS_CreateMatrix', 'Memory allocation error for matrix topology of size: '&
          //I2S(n))
    END IF

    k = Ndeg*Ndeg*Total
    CALL Info('CRS_CreateMatrix','Creating CRS Matrix with nofs: '//I2S(k),Level=14)
    ALLOCATE( A % Cols(k),STAT=istat )
    IF ( istat /= 0 ) THEN
      CALL Fatal( 'CRS_CreateMatrix', 'Memory allocation error for matrix cols of size: '&
          //I2S(k) )
    END IF

    IF ( AllocValues ) THEN
      ALLOCATE( A % Values(k), STAT=istat )
      IF ( istat /= 0 ) THEN
        CALL Fatal( 'CRS_CreateMatrix', 'Memory allocation error for matrix values of size: '&
            //I2S(k) )
      END IF
    END IF

    NULLIFY( A % ILUValues )
    NULLIFY( A % CILUValues )
    NULLIFY( A % BRows, A % BCols, A % BDiag, A % CValues, A % CPrecValues )

    A % ndeg = ndeg
    A % NumberOfRows = n
    A % Rows(1) = 1
    A % Ordered = .FALSE.

    ! We don't always want to set the rows as it is more easily done elsewhere
    ! but for backward compatibility the default way is maintained.
    IF(.NOT. SetRowSizes ) THEN
      A % Cols = 0
      A % Diag = 0
      RETURN
    END IF


    InvPerm => A % Diag ! just available memory space...
    j = 0
    DO i=1,SIZE(Reorder)
       IF ( Reorder(i) > 0 ) THEN
          j = j + 1
          InvPerm(Reorder(i)) = j
       END IF
    END DO

    !$OMP PARALLEL SHARED(A, k, N, Ndeg, RowNonzeros, InvPerm) &
    !$OMP PRIVATE(j) DEFAULT(NONE)

#ifdef _OPENMP
    IF (omp_get_num_threads() > 1) THEN
      ! First touch matrix values with similar access pattern as in sparse dgemv
      !$OMP DO
      DO i=1,N+1
        A % Rows(i) = 0
      END DO
      !$OMP END DO
    END IF
#endif

    !$OMP SINGLE
    A % Rows(1) = 1
    DO i=2,N
       j = InvPerm((i-2)/Ndeg+1)
       A % Rows(i) = A % Rows(i-1) + Ndeg*RowNonzeros(j)
    END DO
    j = InvPerm((n-1)/ndeg+1)
    A % Rows(n+1) = A % Rows(N)  +  Ndeg*RowNonzeros(j)
    !$OMP END SINGLE

#ifdef _OPENMP
    ! First touch matrix values with similar access pattern as in sparse dgemv
    !$OMP DO
    DO i=1,A % NumberOfRows
      DO j=A % Rows(i), A % Rows(i+1)-1
        A % Cols(j) = 0
      END DO
    END DO
    !$OMP END DO NOWAIT
    !$OMP DO
    DO i=1,n
      A % Diag(i) = 0
    END DO
    !$OMP END DO
#else
    A % Cols = 0
    A % Diag = 0
#endif
    !$OMP END PARALLEL


    CALL Info('CRS_CreateMatrix','Creating CRS Matrix finished',Level=14)

  END FUNCTION CRS_CreateMatrix
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!>    Matrix vector product (v = Au) for a matrix given in CRS format.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_MatrixVectorMultiply( A,u,v,UseValues )
!------------------------------------------------------------------------------
    REAL(KIND=dp), DIMENSION(*), INTENT(IN) :: u   !< Vector to be multiplied
    REAL(KIND=dp), DIMENSION(*), INTENT(OUT) :: v  !< Result vector
    TYPE(Matrix_t), INTENT(IN) :: A                !< Structure holding matrix
    !> Coefficients to use in place of A % Values, sharing A's structure. Lets a
    !> caller take the product against a sibling array -- the mass matrix, say --
    !> without repointing A % Values at it and putting it back afterwards.
    REAL(KIND=dp), DIMENSION(:), TARGET, OPTIONAL, INTENT(IN) :: UseValues
!------------------------------------------------------------------------------
     INTEGER, POINTER  CONTIG :: Cols(:),Rows(:)
     REAL(KIND=dp), POINTER  CONTIG :: Values(:)

     INTEGER :: i,j,n,k,l,m
     REAL(KIND=dp) :: r1,r2,r3,r4,r5
#ifdef HAVE_MKL
     INTERFACE
       SUBROUTINE mkl_dcsrgemv(transa, m, a, ia, ja, x, y)
         USE Types
         CHARACTER :: transa
         INTEGER :: m
         REAL(KIND=dp) :: a(*)
         INTEGER :: ia(*), ja(*)
         REAL(KIND=dp) :: x(*), y(*)
       END SUBROUTINE mkl_dcsrgemv
     END INTERFACE
#endif

!------------------------------------------------------------------------------

    n = A % NumberOfRows
    Rows   => A % Rows
    Cols   => A % Cols
    Values => A % Values
    IF( PRESENT( UseValues ) ) Values => UseValues

    IF  ( C_ASSOCIATED(A % MatvecSubr) ) THEN
      CALL MatVecSubrExt(A % MatVecSubr,A % SpMV, n,Rows,Cols,Values,u,v,0)
      RETURN
    END IF

    ! Use MKL to perform mvp if it is available
#ifdef HAVE_MKL
    CALL mkl_dcsrgemv('N', n, Values, Rows, Cols, u, v)
#else

    ! The unrolled loops below step through each row ndeg entries at a time and
    ! assume the columns of each step are consecutive, so every row has to hold a
    ! whole number of blocks. Code that edits a matrix in place can break that --
    ! dropping stored zeros, or appending columns to a row -- and the result is
    ! then a silently wrong product rather than a crash, which is expensive to
    ! track down. The scan is over rows, not entries, so it costs about a
    ! percent of the multiplication it guards. Whoever changes the structure
    ! should set ndeg to 1.
    IF ( A % ndeg > 1 ) THEN
      DO i=1,n
        IF ( MODULO(Rows(i+1)-Rows(i), A % ndeg) /= 0 ) THEN
          WRITE(Message,'(A,I0,A,I0,A,I0)') 'Row ',i,' holds ',Rows(i+1)-Rows(i), &
              ' entries, which is not a multiple of ndeg = ',A % ndeg
          CALL Fatal('CRS_MatrixVectorMultiply',Message)
        END IF
      END DO
    END IF

    ! There may be a small structured block in the CRS matrix that is due to the problem
    ! being initially vector valued. For example, in 3D elasticity we usually have dofs related
    ! to (x,y,z) displacements following each other. Using this small dense block we may reduce
    ! indirect memory addressing a little.
    !-------------------------------------------------------------------------------------------
    SELECT CASE( A % ndeg )

    CASE( 5, 10 )
      !$omp parallel do private(j,l,r1,r2,r3,r4,r5) schedule(guided)
      DO i=1,n
        r1 = 0.0_dp; r2 = 0.0_dp; r3 = 0.0_dp; r4 = 0.0_dp; r5 = 0.0_dp
        !DIR$ IVDEP
        DO j=Rows(i),Rows(i+1)-1,5
          l = Cols(j)
          r1 = r1 + u(l) * Values(j)
          r2 = r2 + u(l+1) * Values(j+1)
          r3 = r3 + u(l+2) * Values(j+2)
          r4 = r4 + u(l+3) * Values(j+3)
          r5 = r5 + u(l+4) * Values(j+4)
        END DO
        v(i) = r1 + r2 + r3 + r4 + r5
      END DO
      !$omp end parallel do

    CASE( 4, 8 )
      !$omp parallel do private(j,l,r1,r2,r3,r4) schedule(guided)
      DO i=1,n
        r1 = 0.0_dp; r2 = 0.0_dp; r3 = 0.0_dp; r4 = 0.0_dp
        !DIR$ IVDEP
        DO j=Rows(i),Rows(i+1)-1,4
          l = Cols(j)
          r1 = r1 + u(l) * Values(j)
          r2 = r2 + u(l+1) * Values(j+1)
          r3 = r3 + u(l+2) * Values(j+2)
          r4 = r4 + u(l+3) * Values(j+3)
        END DO
        v(i) = r1 + r2 + r3 + r4
      END DO
      !$omp end parallel do

    CASE( 3, 6 )
      !$omp parallel do private(j,l,r1,r2,r3) schedule(guided)
      DO i=1,n
        r1 = 0.0_dp; r2 = 0.0_dp; r3 = 0.0_dp
        !DIR$ IVDEP
        DO j=Rows(i),Rows(i+1)-1,3
          l = Cols(j)
          r1 = r1 + u(l) * Values(j)
          r2 = r2 + u(l+1) * Values(j+1)
          r3 = r3 + u(l+2) * Values(j+2)
        END DO
        v(i) = r1 + r2 + r3
      END DO
      !$omp end parallel do

    CASE( 2 )
      !$omp parallel do private(j,l,r1,r2) schedule(guided)
      DO i=1,n
        r1 = 0.0_dp; r2 = 0.0_dp
        !DIR$ IVDEP
        DO j=Rows(i),Rows(i+1)-1,2
          l = Cols(j)
          r1 = r1 + u(l) * Values(j)
          r2 = r2 + u(l+1) * Values(j+1)
        END DO
        v(i) = r1 + r2
      END DO
      !$omp end parallel do

    CASE DEFAULT
      !$omp parallel do private(j,k,r1,r2,r3,r4) schedule(guided)
      DO i=1,n
        r1 = 0.0_dp; r2 = 0.0_dp; r3 = 0.0_dp; r4 = 0.0_dp
        k = Rows(i+1) - Rows(i)
        !DIR$ IVDEP
        DO j=Rows(i),Rows(i)+4*(k/4)-1,4
          r1 = r1 + u(Cols(j))   * Values(j)
          r2 = r2 + u(Cols(j+1)) * Values(j+1)
          r3 = r3 + u(Cols(j+2)) * Values(j+2)
          r4 = r4 + u(Cols(j+3)) * Values(j+3)
        END DO
        DO j=Rows(i)+4*(k/4),Rows(i+1)-1
          r1 = r1 + u(Cols(j)) * Values(j)
        END DO
        v(i) = r1 + r2 + r3 + r4
      END DO
      !$omp end parallel do
    END SELECT
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_MatrixVectorMultiply
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!>    Matrix vector product (v = Au) for a matrix given in CRS format when the
!>    matrix values are in single precision, A % Values4. The vectors are in
!>    double precision. Otherwise as CRS_MatrixVectorMultiply.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_MatrixVectorMultiply4( A,u,v )
!------------------------------------------------------------------------------
    REAL(KIND=dp), DIMENSION(*), INTENT(IN) :: u   !< Vector to be multiplied
    REAL(KIND=dp), DIMENSION(*), INTENT(OUT) :: v  !< Result vector
    TYPE(Matrix_t), INTENT(IN) :: A                !< Structure holding matrix
!------------------------------------------------------------------------------
     INTEGER, POINTER  CONTIG :: Cols(:),Rows(:)
     REAL(KIND=4), POINTER  CONTIG :: Values4(:)

     INTEGER :: i,j,n,k,l
     REAL(KIND=dp) :: r1,r2,r3,r4,r5
!------------------------------------------------------------------------------

    IF( .NOT. ASSOCIATED( A % Values4 ) ) THEN
      CALL Fatal('CRS_MatrixVectorMultiply4','Single precision values A % Values4 not associated')
    END IF

    n = A % NumberOfRows
    Rows    => A % Rows
    Cols    => A % Cols
    Values4 => A % Values4

    ! The unrolled loops below step through each row ndeg entries at a time and
    ! assume the columns of each step are consecutive, see CRS_MatrixVectorMultiply.
    IF ( A % ndeg > 1 ) THEN
      DO i=1,n
        IF ( MODULO(Rows(i+1)-Rows(i), A % ndeg) /= 0 ) THEN
          WRITE(Message,'(A,I0,A,I0,A,I0)') 'Row ',i,' holds ',Rows(i+1)-Rows(i), &
              ' entries, which is not a multiple of ndeg = ',A % ndeg
          CALL Fatal('CRS_MatrixVectorMultiply4',Message)
        END IF
      END DO
    END IF

    ! The small structured block is used in the same way as in the double precision version
    ! to reduce indirect memory addressing.
    !-------------------------------------------------------------------------------------------
    SELECT CASE( A % ndeg )

    CASE( 5, 10 )
      !$omp parallel do private(j,l,r1,r2,r3,r4,r5) schedule(guided)
      DO i=1,n
        r1 = 0.0_dp; r2 = 0.0_dp; r3 = 0.0_dp; r4 = 0.0_dp; r5 = 0.0_dp
        !DIR$ IVDEP
        DO j=Rows(i),Rows(i+1)-1,5
          l = Cols(j)
          r1 = r1 + u(l)   * REAL(Values4(j),KIND=dp)
          r2 = r2 + u(l+1) * REAL(Values4(j+1),KIND=dp)
          r3 = r3 + u(l+2) * REAL(Values4(j+2),KIND=dp)
          r4 = r4 + u(l+3) * REAL(Values4(j+3),KIND=dp)
          r5 = r5 + u(l+4) * REAL(Values4(j+4),KIND=dp)
        END DO
        v(i) = r1 + r2 + r3 + r4 + r5
      END DO
      !$omp end parallel do

    CASE( 4, 8 )
      !$omp parallel do private(j,l,r1,r2,r3,r4) schedule(guided)
      DO i=1,n
        r1 = 0.0_dp; r2 = 0.0_dp; r3 = 0.0_dp; r4 = 0.0_dp
        !DIR$ IVDEP
        DO j=Rows(i),Rows(i+1)-1,4
          l = Cols(j)
          r1 = r1 + u(l)   * REAL(Values4(j),KIND=dp)
          r2 = r2 + u(l+1) * REAL(Values4(j+1),KIND=dp)
          r3 = r3 + u(l+2) * REAL(Values4(j+2),KIND=dp)
          r4 = r4 + u(l+3) * REAL(Values4(j+3),KIND=dp)
        END DO
        v(i) = r1 + r2 + r3 + r4
      END DO
      !$omp end parallel do

    CASE( 3, 6 )
      !$omp parallel do private(j,l,r1,r2,r3) schedule(guided)
      DO i=1,n
        r1 = 0.0_dp; r2 = 0.0_dp; r3 = 0.0_dp
        !DIR$ IVDEP
        DO j=Rows(i),Rows(i+1)-1,3
          l = Cols(j)
          r1 = r1 + u(l)   * REAL(Values4(j),KIND=dp)
          r2 = r2 + u(l+1) * REAL(Values4(j+1),KIND=dp)
          r3 = r3 + u(l+2) * REAL(Values4(j+2),KIND=dp)
        END DO
        v(i) = r1 + r2 + r3
      END DO
      !$omp end parallel do

    CASE( 2 )
      !$omp parallel do private(j,l,r1,r2) schedule(guided)
      DO i=1,n
        r1 = 0.0_dp; r2 = 0.0_dp
        !DIR$ IVDEP
        DO j=Rows(i),Rows(i+1)-1,2
          l = Cols(j)
          r1 = r1 + u(l)   * REAL(Values4(j),KIND=dp)
          r2 = r2 + u(l+1) * REAL(Values4(j+1),KIND=dp)
        END DO
        v(i) = r1 + r2
      END DO
      !$omp end parallel do

    CASE DEFAULT
      !$omp parallel do private(j,k,r1,r2,r3,r4) schedule(guided)
      DO i=1,n
        r1 = 0.0_dp; r2 = 0.0_dp; r3 = 0.0_dp; r4 = 0.0_dp
        k = Rows(i+1) - Rows(i)
        !DIR$ IVDEP
        DO j=Rows(i),Rows(i)+4*(k/4)-1,4
          r1 = r1 + u(Cols(j))   * REAL(Values4(j),KIND=dp)
          r2 = r2 + u(Cols(j+1)) * REAL(Values4(j+1),KIND=dp)
          r3 = r3 + u(Cols(j+2)) * REAL(Values4(j+2),KIND=dp)
          r4 = r4 + u(Cols(j+3)) * REAL(Values4(j+3),KIND=dp)
        END DO
        DO j=Rows(i)+4*(k/4),Rows(i+1)-1
          r1 = r1 + u(Cols(j)) * REAL(Values4(j),KIND=dp)
        END DO
        v(i) = r1 + r2 + r3 + r4
      END DO
      !$omp end parallel do
    END SELECT
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_MatrixVectorMultiply4
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!>    Matrix vector product (v = Au) for a complex valued matrix equation when the
!>    matrix values are in single precision, A % Values4. The storage is that of
!>    CRS_ComplexMatrixVectorMultiply: every complex entry takes two consecutive
!>    reals, the real part and the negated imaginary part, and complex row i is
!>    read off real row 2i-1. The vectors are in double precision.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_ComplexMatrixVectorMultiply4( A,u,v )
!------------------------------------------------------------------------------
    COMPLEX(KIND=dp), DIMENSION(*), INTENT(IN) :: u   !< Vector to be multiplied
    COMPLEX(KIND=dp), DIMENSION(*), INTENT(OUT) :: v  !< Result vector
    TYPE(Matrix_t), INTENT(IN) :: A                   !< Structure holding matrix
!------------------------------------------------------------------------------
    INTEGER, POINTER CONTIG :: Cols(:),Rows(:)
    REAL(KIND=4), POINTER CONTIG :: Values4(:)
    INTEGER :: i,j,n
    COMPLEX(KIND=dp) :: s
!------------------------------------------------------------------------------
    IF( .NOT. ASSOCIATED( A % Values4 ) ) THEN
      CALL Fatal('CRS_ComplexMatrixVectorMultiply4','Single precision values A % Values4 not associated')
    END IF

    n = A % NumberOfRows / 2
    Rows    => A % Rows
    Cols    => A % Cols
    Values4 => A % Values4

    !$OMP PARALLEL DO PRIVATE(j,s) SCHEDULE(STATIC)
    DO i=1,n
      s = CMPLX( 0.0_dp, 0.0_dp, KIND=dp )
      DO j=Rows(2*i-1),Rows(2*i)-1,2
        s = s + CMPLX( REAL(Values4(j),KIND=dp), -REAL(Values4(j+1),KIND=dp), KIND=dp ) &
            * u((Cols(j)+1)/2)
      END DO
      v(i) = s
    END DO
    !$OMP END PARALLEL DO
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_ComplexMatrixVectorMultiply4
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Matrix-vector multiply without initializing v to zero.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_AdditiveMatrixVectorMultiply( A,u,v,c )
!------------------------------------------------------------------------------
    REAL(KIND=dp), DIMENSION(*), INTENT(IN) :: u   !< Vector to be multiplied
    REAL(KIND=dp), DIMENSION(*), INTENT(OUT) :: v  !< Result vector
    TYPE(Matrix_t), INTENT(IN) :: A                !< Structure holding matrix
    REAL(KIND=dp), OPTIONAL :: c                   !< multiplier
    !------------------------------------------------------------------------------
     INTEGER, POINTER  CONTIG :: Cols(:),Rows(:)
     REAL(KIND=dp), POINTER  CONTIG :: Values(:)
     INTEGER :: i,j,k,n,l
     REAL(KIND=dp) :: r1,r2,r3,r4,r5,cval

!------------------------------------------------------------------------------

     n = A % NumberOfRows
     Rows   => A % Rows
     Cols   => A % Cols
     Values => A % Values

     IF( PRESENT(c) ) THEN
       cval = c
     ELSE
       cval = 1.0_dp
     END IF

     SELECT CASE( A % ndeg )

     CASE( 5, 10 )
       !$omp parallel do private(j,l,r1,r2,r3,r4,r5) schedule(guided)
       DO i=1,n
         r1 = 0.0_dp; r2 = 0.0_dp; r3 = 0.0_dp; r4 = 0.0_dp; r5 = 0.0_dp
         !DIR$ IVDEP
         DO j=Rows(i),Rows(i+1)-1,5
           l = Cols(j)
           r1 = r1 + u(l)   * Values(j)
           r2 = r2 + u(l+1) * Values(j+1)
           r3 = r3 + u(l+2) * Values(j+2)
           r4 = r4 + u(l+3) * Values(j+3)
           r5 = r5 + u(l+4) * Values(j+4)
         END DO
         v(i) = v(i) + cval * (r1 + r2 + r3 + r4 + r5)
       END DO
       !$omp end parallel do

     CASE( 4, 8 )
       !$omp parallel do private(j,l,r1,r2,r3,r4) schedule(guided)
       DO i=1,n
         r1 = 0.0_dp; r2 = 0.0_dp; r3 = 0.0_dp; r4 = 0.0_dp
         !DIR$ IVDEP
         DO j=Rows(i),Rows(i+1)-1,4
           l = Cols(j)
           r1 = r1 + u(l)   * Values(j)
           r2 = r2 + u(l+1) * Values(j+1)
           r3 = r3 + u(l+2) * Values(j+2)
           r4 = r4 + u(l+3) * Values(j+3)
         END DO
         v(i) = v(i) + cval * (r1 + r2 + r3 + r4)
       END DO
       !$omp end parallel do

     CASE( 3, 6 )
       !$omp parallel do private(j,l,r1,r2,r3) schedule(guided)
       DO i=1,n
         r1 = 0.0_dp; r2 = 0.0_dp; r3 = 0.0_dp
         !DIR$ IVDEP
         DO j=Rows(i),Rows(i+1)-1,3
           l = Cols(j)
           r1 = r1 + u(l)   * Values(j)
           r2 = r2 + u(l+1) * Values(j+1)
           r3 = r3 + u(l+2) * Values(j+2)
         END DO
         v(i) = v(i) + cval * (r1 + r2 + r3)
       END DO
       !$omp end parallel do

     CASE( 2 )
       !$omp parallel do private(j,l,r1,r2) schedule(guided)
       DO i=1,n
         r1 = 0.0_dp; r2 = 0.0_dp
         !DIR$ IVDEP
         DO j=Rows(i),Rows(i+1)-1,2
           l = Cols(j)
           r1 = r1 + u(l)   * Values(j)
           r2 = r2 + u(l+1) * Values(j+1)
         END DO
         v(i) = v(i) + cval * (r1 + r2)
       END DO
       !$omp end parallel do

     CASE DEFAULT
       !$omp parallel do private(j,k,r1,r2,r3,r4) schedule(guided)
       DO i=1,n
         r1 = 0.0_dp; r2 = 0.0_dp; r3 = 0.0_dp; r4 = 0.0_dp
         k = Rows(i+1) - Rows(i)
         !DIR$ IVDEP
         DO j=Rows(i),Rows(i)+4*(k/4)-1,4
           r1 = r1 + u(Cols(j))   * Values(j)
           r2 = r2 + u(Cols(j+1)) * Values(j+1)
           r3 = r3 + u(Cols(j+2)) * Values(j+2)
           r4 = r4 + u(Cols(j+3)) * Values(j+3)
         END DO
         DO j=Rows(i)+4*(k/4),Rows(i+1)-1
           r1 = r1 + u(Cols(j)) * Values(j)
         END DO
         v(i) = v(i) + cval * (r1 + r2 + r3 + r4)
       END DO
       !$omp end parallel do

     END SELECT
!------------------------------------------------------------------------------
   END SUBROUTINE CRS_AdditiveMatrixVectorMultiply
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Matrix vector product (v = Au) for a matrix given in CRS format
!> This one only applies to the active elements of u. The idea is that
!> we may look at the partial matrix norm, for example.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_MaskedMatrixVectorMultiply( A,u,v,ActiveRow, ActiveCol )
!------------------------------------------------------------------------------
    REAL(KIND=dp), DIMENSION(*), INTENT(IN) :: u   !< Vector to be multiplied
    REAL(KIND=dp), DIMENSION(*), INTENT(OUT) :: v  !< Result vector
    TYPE(Matrix_t), INTENT(IN) :: A                !< Structure holding matrix
    LOGICAL, DIMENSION(*), INTENT(IN) :: ActiveRow(:) !< Vector giving the active rows
    LOGICAL, DIMENSION(*), INTENT(IN) :: ActiveCol(:) !< Vector giving the active columns
    !------------------------------------------------------------------------------
    INTEGER, POINTER  CONTIG :: Cols(:),Rows(:)
    REAL(KIND=dp), POINTER  CONTIG :: Values(:)
    INTEGER :: i,j,k,n
    REAL(KIND=dp) :: rsum

    !------------------------------------------------------------------------------

    n = A % NumberOfRows
    Rows   => A % Rows
    Cols   => A % Cols
    Values => A % Values

    DO i=1,n
      IF( ActiveRow(i) ) THEN
        rsum = 0.0d0
        DO j=Rows(i),Rows(i+1)-1
          k = Cols(j)
          IF( ActiveCol(k) ) THEN
            rsum = rsum + u(k) * Values(j)
          END IF
        END DO
        v(i) = rsum
      ELSE
        v(i) = 0.0_dp
      END IF
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_MaskedMatrixVectorMultiply
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Matrix vector product (v = Au) for a matrix given in CRS format
!> This one only applies to the active elements of u. The idea is that
!> we may look at the partial matrix norm, for example.
!------------------------------------------------------------------------------
  FUNCTION CRS_MatrixRowVectorMultiply( A,u,i) RESULT ( rsum )
!------------------------------------------------------------------------------
    TYPE(Matrix_t), INTENT(IN) :: A                !< Structure holding matrix
    REAL(KIND=dp), DIMENSION(*), INTENT(IN) :: u   !< Vector to be multiplied
    INTEGER :: i                                   !< Row of matrix
    REAL(KIND=dp) :: rsum                          !< Matrix row x vector sum.
    !------------------------------------------------------------------------------
    INTEGER, POINTER  CONTIG :: Cols(:),Rows(:)
    REAL(KIND=dp), POINTER  CONTIG :: Values(:)
    INTEGER :: j,n
    !------------------------------------------------------------------------------

    IF(i<1 .OR. i>A % NumberOfRows) THEN
      CALL Fatal('CRS_MatrixRowVectorMultiply','Invalid row number '//I2S(i))
    END IF
    Rows   => A % Rows
    Cols   => A % Cols
    Values => A % Values

    rsum = 0.0_dp
    DO j=Rows(i),Rows(i+1)-1
      rsum = rsum + Values(j) * u(Cols(j))
    END DO
!------------------------------------------------------------------------------
  END FUNCTION CRS_MatrixRowVectorMultiply
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
!>  Matrix-vector product v = |A|u with A a matrix in the CRS format and
!>  |.| the matrix function giving the absolute values of the argument
!>  components. This special mv subroutine may be needed in connection with
!>  certain stopping criteria for iterative linear solvers.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_ABSMatrixVectorMultiply( A,u,v,UseValues )
!------------------------------------------------------------------------------
    REAL(KIND=dp), DIMENSION(*), INTENT(IN) :: u   !< The vector u
    REAL(KIND=dp), DIMENSION(*), INTENT(OUT) :: v  !< The result vector v
    TYPE(Matrix_t), INTENT(IN) :: A                !< The structure holding the matrix A
    !> Coefficients to use in place of A % Values; see CRS_MatrixVectorMultiply.
    REAL(KIND=dp), DIMENSION(:), TARGET, OPTIONAL, INTENT(IN) :: UseValues
!------------------------------------------------------------------------------
    INTEGER, POINTER  CONTIG :: Cols(:),Rows(:)
    REAL(KIND=dp), POINTER  CONTIG :: Values(:), Abs_Values(:)


    INTEGER :: i,j,k,n
    REAL(KIND=dp) :: r1,r2,r3,r4
!------------------------------------------------------------------------------

    n = A % NumberOfRows
    Rows   => A % Rows
    Cols   => A % Cols
    Values => A % Values
    IF( PRESENT( UseValues ) ) Values => UseValues

    IF  ( C_ASSOCIATED(A % MatvecSubr) ) THEN
      ALLOCATE(Abs_Values(SIZE(A % Values)))
      Abs_Values = ABS(Values)
      CALL MatVecSubrExt(A % MatVecSubr,A % SpMV, n,Rows,Cols,Abs_Values,u,v,0)
      DEALLOCATE(Abs_Values)
      RETURN
    END IF

!$omp parallel do private(j,k,r1,r2,r3,r4) schedule(guided)
    DO i=1,n
      r1=0.0_dp; r2=0.0_dp; r3=0.0_dp; r4=0.0_dp
      k = Rows(i+1) - Rows(i)
      DO j=Rows(i),Rows(i)+4*(k/4)-1,4
        r1=r1+u(Cols(j))*ABS(Values(j))
        r2=r2+u(Cols(j+1))*ABS(Values(j+1))
        r3=r3+u(Cols(j+2))*ABS(Values(j+2))
        r4=r4+u(Cols(j+3))*ABS(Values(j+3))
      END DO
      DO j=Rows(i)+4*(k/4),Rows(i+1)-1
        r1 = r1 + u(Cols(j)) * ABS(Values(j))
      END DO
      v(i) = r1 + r2 + r3 + r4
    END DO
!$omp end parallel do
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_ABSMatrixVectorMultiply
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!>  Calculate transpose of A in CRS format: B = A^T
!------------------------------------------------------------------------------
     FUNCTION CRS_Transpose( A ) RESULT(B)
!------------------------------------------------------------------------------
       IMPLICIT NONE

       TYPE(Matrix_t), POINTER :: A, B

       INTEGER, ALLOCATABLE :: Row(:)
       INTEGER :: NVals
       INTEGER :: i,j,k,istat,nb, na

       CALL Info('CRS_Transpose','Creating a transpose of matrix',Level=20)

       B => AllocateMatrix()

       IF(.NOT. ASSOCIATED(A) ) THEN
         CALL Fatal('CRS_Transpose','Matrix not associated!')
       END IF

       na = A % NumberOfRows
       IF( na == 0 ) THEN
         B % NumberOfRows = 0
         RETURN
       END IF

       NVals = SIZE( A % Values )
       nb = MAXVAL( A % Cols )
       B % NumberOfRows = nb

       ALLOCATE( B % Rows( nb +1 ), B % Cols( NVals ), &
           B % Values( Nvals ), Row( nb ), STAT=istat )
       IF ( istat /= 0 )  CALL Fatal( 'CRS_Transpose','Memory allocation error.' )

       IF( ASSOCIATED( A % Diag ) ) THEN
         ALLOCATE( B % Diag(nb) )
         B % Diag = 0
       END IF

       ! Count how many hits there are in A for each column
       Row = 0
       DO i = 1, NVals
         Row( A % Cols(i) ) = Row( A % Cols(i) ) + 1
       END DO

       ! For transpose the column hits are row hits
       B % Rows = 0
       B % Rows(1) = 1
       DO i = 1, nB
         B % Rows(i+1) = B % Rows(i) + Row(i)
       END DO
       B % Cols = 0

       ! Location of 1st entry in each row
       Row(1:nB) = B % Rows(1:nB)

       DO i = 1, nA

         DO j = A % Rows(i), A % Rows(i+1) - 1
           k = A % Cols(j)

           IF ( Row(k) < B % Rows(k+1) ) THEN
             B % Cols( Row(k) ) = i
             B % Values( Row(k) ) = A % Values(j)
             Row(k) = Row(k) + 1
           ELSE
             WRITE( Message, * ) 'Trying to access column beyond allocation: ', i,k,j
             CALL Error( 'CRS_Transpose', Message )
             RETURN
           END IF
         END DO
       END DO

       DEALLOCATE( Row )

!------------------------------------------------------------------------------
     END FUNCTION CRS_Transpose
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!>    Matrix vector product (v = A^T u) for a matrix given in CRS format.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_TransposeMatrixVectorMultiply( A,u,v )
!------------------------------------------------------------------------------
    REAL(KIND=dp), DIMENSION(*), INTENT(IN) :: u   !< Vector to be multiplied
    REAL(KIND=dp), DIMENSION(*), INTENT(OUT) :: v  !< Result vector
    TYPE(Matrix_t), INTENT(IN) :: A                !< Structure holding matrix
!------------------------------------------------------------------------------
     INTEGER, POINTER  CONTIG :: Cols(:),Rows(:)
     REAL(KIND=dp), POINTER  CONTIG :: Values(:)

     INTEGER :: i,j,k,n,m
     REAL(KIND=dp) :: rsum
#ifdef HAVE_MKL
     INTERFACE
       SUBROUTINE mkl_dcsrgemv(transa, m, a, ia, ja, x, y)
         USE Types
         CHARACTER :: transa
         INTEGER :: m
         REAL(KIND=dp) :: a(*)
         INTEGER :: ia(*), ja(*)
         REAL(KIND=dp) :: x(*), y(*)
       END SUBROUTINE mkl_dcsrgemv
     END INTERFACE
#endif
!------------------------------------------------------------------------------

     n = A % NumberOfRows
     Rows   => A % Rows
     Cols   => A % Cols
     Values => A % Values

     ! Use MKL to perform mvp if it is available
#ifdef HAVE_MKL
     CALL mkl_dcsrgemv('T', n, Values, Rows, Cols, u, v)
#else
     m = MAXVAL(Cols)
     v(1:m) = 0.0_dp
     DO i=1,n
!DIR$ IVDEP
       DO j=Rows(i),Rows(i+1)-1
         k = Cols(j)
         v(k) = v(k) + u(i) * Values(j)
       END DO
     END DO
#endif
!------------------------------------------------------------------------------
   END SUBROUTINE CRS_TransposeMatrixVectorMultiply
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Add another matrix B to matrix A, or created a combined matrix C.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_MergeMatrix( A,B,C,PermA,PermB,PermC)
!------------------------------------------------------------------------------
    TYPE(Matrix_t), POINTER :: A             !< Structure holding the master matrix
    TYPE(Matrix_t), POINTER :: B             !< Structure holding the slave matrix
    TYPE(Matrix_t), OPTIONAL :: C   !< Structure holding the sum matrix
    INTEGER, OPTIONAL :: PermA(:)   !< Permutation of the master dofs
    INTEGER, OPTIONAL :: PermB(:)   !< Permutation of the slave dofs
    INTEGER, POINTER, OPTIONAL :: PermC(:)   !< Permutation of the combined dofs
!------------------------------------------------------------------------------
    INTEGER, POINTER  CONTIG :: ColsA(:),RowsA(:),ColsB(:),RowsB(:),&
        Rows(:),Cols(:),invPermA(:),invPermB(:),invPermC(:),Perm(:)
    REAL(KIND=dp), POINTER  CONTIG :: ValuesA(:),ValuesB(:),Values(:),rhs(:)
    INTEGER :: i,j,k,n,m,nA,nB,nC,kb,kb0,iA,iB,iC,colj
    LOGICAL :: Set,UsePerm
    INTEGER, ALLOCATABLE :: ColUsed(:)
!------------------------------------------------------------------------------

     CALL Info('CRS_MergeMatrix','Merging two matrices',Level=9)

     IF(.NOT. ASSOCIATED(A)) THEN
       CALL Fatal('CRS_MergeMatrix','A not associated')
     ELSE IF(.NOT. ASSOCIATED(B)) THEN
       CALL Fatal('CRS_MergeMatrix','B not associated')
     END IF

     UsePerm = PRESENT( PermA )

     IF( UsePerm ) THEN
       IF(.NOT. PRESENT( PermB ) ) THEN
         CALL Fatal('CRS_MergeMatrix','Either both PermA and PermB or neither')
       END IF
       n = SIZE(PermA)
       IF( SIZE(PermB) /= n ) THEN
         CALL Fatal('CRS_MergeMatrix','Mismatch in perm size')
       END IF
     ELSE
       n = MAX( A % NumberOfRows, B % NumberOfRows )
     END IF

     RowsA   => A % Rows
     ColsA   => A % Cols
     ValuesA => A % Values

     RowsB   => B % Rows
     ColsB   => B % Cols
     ValuesB => B % Values
     Set = .FALSE.

     IF( UsePerm ) THEN
       nA = MAXVAL( permA )
       nB = MAXVAL( permB )

       ALLOCATE(InvPermA(na),InvPermB(nB))
       invPermA = 0
       invPermB = 0
       DO i=1,SIZE(permA)
         IF( permA(i) > 0) invPermA(permA(i)) = i
         IF( permB(i) > 0) invPermB(permB(i)) = i
       END DO

       NULLIFY(Perm)
       ALLOCATE(Perm(SIZE(permA)))
       IF(PRESENT(PermC)) PermC => Perm
       Perm = PermA
       j = MAXVAL(PermA)

       DO i=1,SIZE(PermB)
         IF(PermA(i) == 0 .AND. PermB(i) > 0 ) THEN
           j = j+1
           Perm(i) = j
         END IF
       END DO

       ! Fast way to check whether the entry has been created.
       ALLOCATE(ColUsed(j))
       ColUsed = 0
     END IF

100  kb = 0
     iC = 0
     IF( UsePerm ) THEN
       DO iC=1,SIZE(InvPermA)
         i = InvPermA(iC)

         iA = PermA(i)
         IF(iA /= iC) CALL Fatal('CRS_MergeMatrix','This Should be True by construction!')
         iB = PermB(i)

         nA = 0
         IF( iA > 0 ) nA = RowsA(iA+1)-RowsA(iA)
         nB = 0
         IF( iB > 0 ) nB = RowsB(iB+1)-RowsB(iB)

         IF(nA == 0) CALL Fatal('CRS_MergeMatrix','This should not happen for nA!')

         ! Do the case with A active (with or without B)
         IF( nB > 0 ) THEN
           DO j=RowsA(iA),RowsA(iA+1)-1
             kb = kb + 1
             colj = Perm(invPermA(ColsA(j)))
             ColUsed(colj) = kb

             IF( Set ) THEN
               Cols(kb) = colj
               Values(kb) = ValuesA(j)
             END IF
           END DO
           DO j=RowsB(iB),RowsB(iB+1)-1
             colj = Perm(invPermB(ColsB(j)))
             kb0 = ColUsed(colj)

             IF(kb0 > 0 ) THEN
               IF( Set ) THEN
                 Values(kb0) = Values(kb0) + ValuesB(j)
               END IF
             ELSE
               kb = kb + 1
               IF( Set ) THEN
                 Cols(kb) = colj
                 Values(kb) = ValuesB(j)
               END IF
             END IF
           END DO
           DO j=RowsA(iA),RowsA(iA+1)-1
             colj = Perm(invPermA(ColsA(j)))
             ColUsed(colj) = 0
           END DO
         ELSE
           DO j=RowsA(iA),RowsA(iA+1)-1
             kb = kb + 1
             IF( Set ) THEN
               colj = Perm(invPermA(ColsA(j)))
               Cols(kb) = colj
               Values(kb) = ValuesA(j)
             END IF
           END DO
         END IF
         IF( Set ) THEN
           Rows(iC+1) = kb+1
         END IF
       END DO

       ! Do the nodes with only B active
       iC = SIZE(InvPermA)
       DO i=1,n
         iA = PermA(i)
         iB = PermB(i)

         IF(iA > 0 .OR. iB == 0) CYCLE

         nB = RowsB(iB+1)-RowsB(iB)
         iC = Perm(i)

         DO j=RowsB(iB),RowsB(iB+1)-1
           kb = kb + 1
           IF( Set ) THEN
             colj = Perm(invPermB(ColsB(j)))
             Cols(kb) = colj
             Values(kb) = ValuesB(j)
           END IF
         END DO
         IF( Set ) THEN
           Rows(iC+1) = kb+1
         END IF
       END DO
     ELSE
       DO i=1,n
         nA = RowsA(i+1)-RowsA(i)
         nB = RowsB(i+1)-RowsB(i)
         IF( nA > 0 .AND. nB > 0 ) THEN
           WRITE (Message,'(A,I0,I0)') 'Code the possibility to merge rows: ',iA,iB
           CALL Fatal('CRS_MergeMatrix',Message)
         ELSE IF( nA > 0 ) THEN
           DO j=RowsA(i),RowsA(i+1)-1
             kb = kb + 1
             IF( Set ) THEN
               Cols(kb) = ColsA(j)
               Values(kb) = ValuesA(j)
             END IF
           END DO
         ELSE IF( nB > 0 ) THEN
           DO j=RowsB(i),RowsB(i+1)-1
             kb = kb + 1
             IF( Set ) THEN
               Cols(kb) = ColsB(j)
               Values(kb) = ValuesB(j)
             END IF
           END DO
         END IF
         IF( Set ) THEN
           Rows(i+1) = kb+1
         END IF
       END DO
     END IF

     IF( kb == 0 ) THEN
       CALL Fatal('CRS_MergeMatrix','Union size is zero?')
     END IF

     IF(.NOT. Set) THEN
       IF( UsePerm ) THEN
         nC = iC
       ELSE
         nC = n
       END IF
       ALLOCATE( Rows(nC+1), Cols(kb), Values(kb) )
       Rows = 0
       Cols = 0
       Values = 0.0_dp
       Rows(1) = 1

       CALL Info('CRS_MergeMatrix','Combined matrix has '//I2S(nC)//' rows',Level=10)
       CALL Info('CRS_MergeMatrix','Combined matrix has '//I2S(kb)//' nonzeros',Level=10)

       Set = .TRUE.
       CALL Info('CRS_MergeMatrix','Done Allocating and going now really',Level=9)
       GOTO 100
     END IF

     IF( PRESENT(C) ) THEN
       C % Rows => Rows
       C % Cols => Cols
       C % Values => Values
       C % NumberOfRows = nC
     ELSE
       DEALLOCATE( RowsA, RowsB, ColsA, ColsB, ValuesA, ValuesB )
       B % NumberOfRows = 0
       A % Rows => Rows
       A % Cols => Cols
       A % Values => Values
       A % NumberOfRows = nC
     END IF

     IF(UsePerm) THEN
       DEALLOCATE(invPermA, invPermB, ColUsed)
     END IF

     CALL Info('CRS_MergeMatrix','Merging of matrices finished',Level=9)

!------------------------------------------------------------------------------
   END SUBROUTINE CRS_MergeMatrix
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Build (or refresh) a block CRS view of a complex matrix.
!>
!> A complex system is stored as 2N real rows of 2x2 blocks [Re -Im; Im Re],
!> which is fourfold redundant: the even row is determined by the odd one and
!> the column index is repeated four times per block. The odd row already IS
!> the block row, so the structure costs nothing to derive --
!>     block row i runs Rows(2*i-1) .. Rows(2*i)-1 in steps of two
!>     block column   = (Cols(j)+1)/2
!> and only the coefficients have to be gathered. CMPLX(V(j),-V(j+1)) recovers
!> a rather than conj(a), since the odd row physically stores (Re,-Im).
!>
!> This is the same structure CRS_ComplexIncompleteLU derives for the ILU
!> factors, which have been held in compact complex form all along. Aliasing
!> BRows/BCols onto ILURows/ILUCols would save the structure arrays whenever
!> the factorisation has no fill, but only ILU0 guarantees that: ILUT drops and
!> adds, so an equal nonzero count would not prove an equal structure, and the
!> matvec would then outlive an ILU rebuild pointing at freed memory. Own the
!> arrays instead; they are the small part.
!>
!> The structure is built once and the values refreshed on every call, because
!> assembly writes the scalar form, which stays canonical.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_BuildBlockCRS( A )
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A
!------------------------------------------------------------------------------
    INTEGER :: i,j,k,n,nb,istat
!------------------------------------------------------------------------------
    n  = A % NumberOfRows / 2
    nb = ( A % Rows(A % NumberOfRows+1) - 1 ) / 4

    IF( .NOT. ASSOCIATED( A % BCols ) ) THEN
      ALLOCATE( A % BRows(n+1), A % BCols(nb), A % BDiag(n), STAT=istat )
      IF( istat /= 0 ) CALL Fatal('CRS_BuildBlockCRS', &
          'Memory allocation error for block structure of size: '//I2S(nb))

      ! BDiag(i) locates the diagonal block of block row i, the counterpart of
      ! Diag for the scalar form. Noted here rather than searched for later: the
      ! complex diagonal preconditioner wants exactly this, once per iteration.
      A % BDiag = 0
      k = 1
      DO i=1,n
        A % BRows(i) = k
        DO j=A % Rows(2*i-1), A % Rows(2*i)-1, 2
          A % BCols(k) = ( A % Cols(j) + 1 ) / 2
          IF( A % BCols(k) == i ) A % BDiag(i) = k
          k = k + 1
        END DO
      END DO
      A % BRows(n+1) = k

      ! A block row with no diagonal block leaves BDiag at zero, and a consumer
      ! indexing CValues(0) would read rubbish rather than fail. Drop the whole
      ! array in that case so consumers fall back to the scalar diagonal, which
      ! is no worse off than it was before the view existed.
      IF( ANY( A % BDiag(1:n) == 0 ) ) THEN
        CALL Info('CRS_BuildBlockCRS', &
            'Some block row has no diagonal block; no block diagonal offered',Level=6)
        DEALLOCATE( A % BDiag )
        NULLIFY( A % BDiag )
      END IF

      CALL Info('CRS_BuildBlockCRS','Block view: '//I2S(n)//' block rows, '// &
          I2S(nb)//' blocks, from '//I2S(A % NumberOfRows)//' scalar rows and '// &
          I2S(A % Rows(A % NumberOfRows+1)-1)//' scalar entries',Level=6)
    END IF

    IF( .NOT. ASSOCIATED( A % CValues ) ) THEN
      ALLOCATE( A % CValues(nb), STAT=istat )
      IF( istat /= 0 ) CALL Fatal('CRS_BuildBlockCRS', &
          'Memory allocation error for block values of size: '//I2S(nb))
    END IF

    k = 1
    DO i=1,n
      DO j=A % Rows(2*i-1), A % Rows(2*i)-1, 2
        A % CValues(k) = CMPLX( A % Values(j), -A % Values(j+1), KIND=dp )
        k = k + 1
      END DO
    END DO

    ! A separate preconditioning matrix shares this structure, so view it too --
    ! it is what the complex ILU factorizes whenever it exists.
    IF( ASSOCIATED( A % PrecValues ) ) THEN
      IF( .NOT. ASSOCIATED( A % CPrecValues ) ) THEN
        ALLOCATE( A % CPrecValues(nb), STAT=istat )
        IF( istat /= 0 ) CALL Fatal('CRS_BuildBlockCRS', &
            'Memory allocation error for block prec values of size: '//I2S(nb))
        CALL Info('CRS_BuildBlockCRS', &
            'Block view of the preconditioning matrix too',Level=6)
      END IF

      k = 1
      DO i=1,n
        DO j=A % Rows(2*i-1), A % Rows(2*i)-1, 2
          A % CPrecValues(k) = CMPLX( A % PrecValues(j), &
              -A % PrecValues(j+1), KIND=dp )
          k = k + 1
        END DO
      END DO
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_BuildBlockCRS
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Rebuild the scalar 2N values of a complex matrix from its block view, i.e.
!> the exact inverse of the value pass of CRS_BuildBlockCRS. Block row i owns
!> scalar rows 2i-1 and 2i, holding (x,-y) and (y,x) for a coefficient x+iy, so
!> nothing here rounds -- component extraction and negation are exact -- and the
!> array comes back with the bits it had before it was released.
!>
!> A % Values must already be allocated to its original length. The structure
!> arrays are untouched throughout, so they are still the ones the view was
!> derived from.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_ExpandBlockCRS( A )
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A
!------------------------------------------------------------------------------
    INTEGER :: i,k,n,t,nj,o,e
!------------------------------------------------------------------------------
    IF( .NOT. ASSOCIATED( A % CValues ) .OR. .NOT. ASSOCIATED( A % BRows ) ) THEN
      CALL Fatal('CRS_ExpandBlockCRS','No block view to expand from')
    END IF

    n = A % NumberOfRows / 2

    k = 1
    DO i=1,n
      o  = A % Rows(2*i-1)
      e  = A % Rows(2*i)
      nj = e - o
      DO t=0,nj-1,2
        A % Values(o+t)   =  REAL(  A % CValues(k), KIND=dp )
        A % Values(o+t+1) = -AIMAG( A % CValues(k) )
        A % Values(e+t)   =  AIMAG( A % CValues(k) )
        A % Values(e+t+1) =  REAL(  A % CValues(k), KIND=dp )
        k = k + 1
      END DO
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_ExpandBlockCRS
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Release the block CRS view, if one was built. The sparsity pattern may
!> change between solves; this drops the view so it is rederived.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_FreeBlockCRS( A )
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A
!------------------------------------------------------------------------------
    IF( ASSOCIATED( A % BRows ) )   DEALLOCATE( A % BRows )
    IF( ASSOCIATED( A % BCols ) )   DEALLOCATE( A % BCols )
    IF( ASSOCIATED( A % BDiag ) )   DEALLOCATE( A % BDiag )
    IF( ASSOCIATED( A % CValues ) ) DEALLOCATE( A % CValues )
    IF( ASSOCIATED( A % CPrecValues ) ) DEALLOCATE( A % CPrecValues )
    NULLIFY( A % BRows, A % BCols, A % BDiag, A % CValues, A % CPrecValues )
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_FreeBlockCRS
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Matrix vector product (v = Au) against the block CRS view. Same arithmetic
!> as CRS_ComplexMatrixVectorMultiply, but reading one contiguous COMPLEX per
!> block instead of two reals strided out of a fourfold redundant array, and
!> one block column index instead of four scalar ones.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_BlockComplexMatrixVectorMultiply( A,u,v )
!------------------------------------------------------------------------------
    COMPLEX(KIND=dp), DIMENSION(*), INTENT(IN) :: u   !< Vector to be multiplied
    COMPLEX(KIND=dp), DIMENSION(*), INTENT(OUT) :: v  !< Result vector
    TYPE(Matrix_t), INTENT(IN) :: A                   !< Structure holding matrix
!------------------------------------------------------------------------------
    INTEGER, POINTER :: BCols(:),BRows(:)
    COMPLEX(KIND=dp), POINTER :: CValues(:)
    INTEGER :: i,j,k,n
    COMPLEX(KIND=dp) :: r1,r2,r3,r4
!------------------------------------------------------------------------------
    n = A % NumberOfRows / 2
    BRows   => A % BRows
    BCols   => A % BCols
    CValues => A % CValues

    ! The sum is split over four partial sums so that the products do not have
    ! to wait on each other, exactly as the CASE DEFAULT branch of
    ! CRS_ComplexMatrixVectorMultiply does. Matching its grouping is not just
    ! for speed: summation order decides the rounding, and keeping the two the
    ! same is what makes this product bit-for-bit identical to the scalar one.
    ! k counts the blocks of the row, one complex entry each.
    !
    ! No ndeg-blocked variants here yet. They would pay off the same way as in
    ! the scalar product -- for even ndeg > 2 the block columns of a step run
    ! consecutively, so u(BCols(j)+1) etc. could replace the repeated BCols
    ! loads -- but ndeg is 2 for an ordinary complex field, which lands here.
!$omp parallel do private(j,k,r1,r2,r3,r4) schedule(guided)
    DO i=1,n
       r1 = 0.0_dp; r2 = 0.0_dp; r3 = 0.0_dp; r4 = 0.0_dp
       k = BRows(i+1) - BRows(i)
!DIR$ IVDEP
       DO j=BRows(i),BRows(i)+4*(k/4)-1,4
          r1 = r1 + CValues(j)   * u(BCols(j))
          r2 = r2 + CValues(j+1) * u(BCols(j+1))
          r3 = r3 + CValues(j+2) * u(BCols(j+2))
          r4 = r4 + CValues(j+3) * u(BCols(j+3))
       END DO
       DO j=BRows(i)+4*(k/4),BRows(i+1)-1
          r1 = r1 + CValues(j) * u(BCols(j))
       END DO
       v(i) = r1 + r2 + r3 + r4
    END DO
!$omp end parallel do
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_BlockComplexMatrixVectorMultiply
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!>    Matrix vector product (v = Au) for a matrix given in CRS format
!>    assuming complex valued matrix equation.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_ComplexMatrixVectorMultiply( A,u,v )
!------------------------------------------------------------------------------
    COMPLEX(KIND=dp), DIMENSION(*), INTENT(IN) :: u   !< Vector to be multiplied
    COMPLEX(KIND=dp), DIMENSION(*), INTENT(OUT) :: v  !< Result vector
    TYPE(Matrix_t), INTENT(IN) :: A                !< Structure holding matrix
!------------------------------------------------------------------------------
    INTEGER, POINTER  CONTIG :: Cols(:),Rows(:)
    REAL(KIND=dp), POINTER  CONTIG :: Values(:)
    INTEGER :: i,j,k,l,m,n
    COMPLEX(KIND=dp) :: r1,r2,r3,r4,r5
!------------------------------------------------------------------------------
    n = A % NumberOfRows / 2
    Rows   => A % Rows
    Cols   => A % Cols
    Values => A % Values

    ! The complex equation is stored in a real matrix where every complex entry
    ! takes two consecutive real ones, the real part and the negated imaginary
    ! part, and complex row i is the odd numbered one of a pair of real rows. So
    ! the entries of complex row i are read off real row 2i-1 two at a time.
    !
    ! As in the real product a small dense block may be used to cut down indirect
    ! memory addressing. Here ndeg counts real dofs, so a block spans ndeg/2
    ! complex entries whose columns follow each other, and only an even ndeg says
    ! anything about a complex matrix.
    !-------------------------------------------------------------------------------
    m = 0
    IF( A % ndeg > 2 .AND. MODULO( A % ndeg, 2 ) == 0 ) m = A % ndeg / 2

    ! The unrolled loops below step through each row a whole block at a time and
    ! assume the columns of each step are consecutive, so every row has to hold a
    ! whole number of blocks. Code that edits a matrix in place can break that --
    ! dropping stored zeros, or appending columns to a row -- and the result is
    ! then a silently wrong product rather than a crash, which is expensive to
    ! track down. The scan is over rows, not entries, so it costs about a
    ! percent of the multiplication it guards. Whoever changes the structure
    ! should set ndeg to 1.
    IF( m > 1 ) THEN
      DO i=1,n
        IF( MODULO(Rows(2*i)-Rows(2*i-1), A % ndeg) /= 0 ) THEN
          WRITE(Message,'(A,I0,A,I0,A,I0)') 'Row ',2*i-1,' holds ',Rows(2*i)-Rows(2*i-1), &
              ' entries, which is not a multiple of ndeg = ',A % ndeg
          CALL Fatal('CRS_ComplexMatrixVectorMultiply',Message)
        END IF
      END DO
    END IF

    SELECT CASE( m )

    CASE( 5, 10 )
      !$omp parallel do private(j,l,r1,r2,r3,r4,r5) schedule(guided)
      DO i=1,n
        r1 = 0.0_dp; r2 = 0.0_dp; r3 = 0.0_dp; r4 = 0.0_dp; r5 = 0.0_dp
        !DIR$ IVDEP
        DO j=Rows(2*i-1),Rows(2*i)-1,10
          l = (Cols(j)+1)/2
          r1 = r1 + CMPLX( Values(j),  -Values(j+1), KIND=dp ) * u(l)
          r2 = r2 + CMPLX( Values(j+2),-Values(j+3), KIND=dp ) * u(l+1)
          r3 = r3 + CMPLX( Values(j+4),-Values(j+5), KIND=dp ) * u(l+2)
          r4 = r4 + CMPLX( Values(j+6),-Values(j+7), KIND=dp ) * u(l+3)
          r5 = r5 + CMPLX( Values(j+8),-Values(j+9), KIND=dp ) * u(l+4)
        END DO
        v(i) = r1 + r2 + r3 + r4 + r5
      END DO
      !$omp end parallel do

    CASE( 4, 8 )
      !$omp parallel do private(j,l,r1,r2,r3,r4) schedule(guided)
      DO i=1,n
        r1 = 0.0_dp; r2 = 0.0_dp; r3 = 0.0_dp; r4 = 0.0_dp
        !DIR$ IVDEP
        DO j=Rows(2*i-1),Rows(2*i)-1,8
          l = (Cols(j)+1)/2
          r1 = r1 + CMPLX( Values(j),  -Values(j+1), KIND=dp ) * u(l)
          r2 = r2 + CMPLX( Values(j+2),-Values(j+3), KIND=dp ) * u(l+1)
          r3 = r3 + CMPLX( Values(j+4),-Values(j+5), KIND=dp ) * u(l+2)
          r4 = r4 + CMPLX( Values(j+6),-Values(j+7), KIND=dp ) * u(l+3)
        END DO
        v(i) = r1 + r2 + r3 + r4
      END DO
      !$omp end parallel do

    CASE( 3, 6 )
      !$omp parallel do private(j,l,r1,r2,r3) schedule(guided)
      DO i=1,n
        r1 = 0.0_dp; r2 = 0.0_dp; r3 = 0.0_dp
        !DIR$ IVDEP
        DO j=Rows(2*i-1),Rows(2*i)-1,6
          l = (Cols(j)+1)/2
          r1 = r1 + CMPLX( Values(j),  -Values(j+1), KIND=dp ) * u(l)
          r2 = r2 + CMPLX( Values(j+2),-Values(j+3), KIND=dp ) * u(l+1)
          r3 = r3 + CMPLX( Values(j+4),-Values(j+5), KIND=dp ) * u(l+2)
        END DO
        v(i) = r1 + r2 + r3
      END DO
      !$omp end parallel do

    CASE( 2 )
      !$omp parallel do private(j,l,r1,r2) schedule(guided)
      DO i=1,n
        r1 = 0.0_dp; r2 = 0.0_dp
        !DIR$ IVDEP
        DO j=Rows(2*i-1),Rows(2*i)-1,4
          l = (Cols(j)+1)/2
          r1 = r1 + CMPLX( Values(j),  -Values(j+1), KIND=dp ) * u(l)
          r2 = r2 + CMPLX( Values(j+2),-Values(j+3), KIND=dp ) * u(l+1)
        END DO
        v(i) = r1 + r2
      END DO
      !$omp end parallel do

    CASE DEFAULT
      ! No block to lean on, but the sum may still be split over four partial sums
      ! so that the products do not have to wait on each other. k counts the
      ! complex entries of the row.
      !$omp parallel do private(j,k,r1,r2,r3,r4) schedule(guided)
      DO i=1,n
        r1 = 0.0_dp; r2 = 0.0_dp; r3 = 0.0_dp; r4 = 0.0_dp
        k = ( Rows(2*i) - Rows(2*i-1) ) / 2
        !DIR$ IVDEP
        DO j=Rows(2*i-1),Rows(2*i-1)+8*(k/4)-1,8
          r1 = r1 + CMPLX( Values(j),  -Values(j+1), KIND=dp ) * u((Cols(j)+1)/2)
          r2 = r2 + CMPLX( Values(j+2),-Values(j+3), KIND=dp ) * u((Cols(j+2)+1)/2)
          r3 = r3 + CMPLX( Values(j+4),-Values(j+5), KIND=dp ) * u((Cols(j+4)+1)/2)
          r4 = r4 + CMPLX( Values(j+6),-Values(j+7), KIND=dp ) * u((Cols(j+6)+1)/2)
        END DO
        DO j=Rows(2*i-1)+8*(k/4),Rows(2*i)-1,2
          r1 = r1 + CMPLX( Values(j),-Values(j+1), KIND=dp ) * u((Cols(j)+1)/2)
        END DO
        v(i) = r1 + r2 + r3 + r4
      END DO
      !$omp end parallel do
    END SELECT
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_ComplexMatrixVectorMultiply
!------------------------------------------------------------------------------


!-------------------------------------------------------------------------------
  SUBROUTINE CRS_ApplyProjector( PMatrix, u, uperm, v, vperm, Trans )
!-------------------------------------------------------------------------------
    TYPE(Matrix_t) :: PMatrix
    REAL(KIND=dp) :: u(:),v(:)
    LOGICAL, OPTIONAL :: Trans
    INTEGER, POINTER :: uperm(:), vperm(:)
!-------------------------------------------------------------------------------
    INTEGER :: i,j,k,l,n
    REAL(KIND=dp), POINTER :: Values(:)
    LOGICAL :: LTrans
    INTEGER, POINTER :: Rows(:), Cols(:)
!-------------------------------------------------------------------------------
    LTrans = .FALSE.
    IF ( PRESENT( Trans ) ) LTrans = Trans

    n = PMatrix % NumberOfRows
    Rows   => PMatrix % Rows
    Cols   => PMatrix % Cols
    Values => PMatrix % Values

    IF ( ASSOCIATED( uperm ) .AND. ASSOCIATED( vperm ) ) THEN
       IF ( LTrans ) THEN
          DO i=1,n
             k = uperm(i)
             IF ( k > 0 ) THEN
                DO j=Rows(i),Rows(i+1)-1
                   l = vperm(Cols(j))
                   IF ( l > 0 ) v(l) = v(l) + u(k) * Values(j)
                END DO
             END IF
          END DO
       ELSE
          DO i=1,n
             l = vperm(i)
             IF ( l > 0 ) THEN
               IF ( ANY(Values(Rows(i):Rows(i+1)-1)/=0) ) v(l)=0
             END IF
          END DO

          DO i=1,n
             l = vperm(i)
             IF ( l > 0 ) THEN
                DO j = Rows(i), Rows(i+1)-1
                   k = uperm(Cols(j))
                   IF ( k>0 ) v(l) = v(l) + u(k) * Values(j)
                END DO
             END IF
          END DO
       END IF
    ELSE
       IF ( LTrans ) THEN
          DO i=1,n
             DO j=Rows(i),Rows(i+1)-1
                v(Cols(j)) = v(Cols(j)) + u(i) * Values(j)
             END DO
          END DO
       ELSE
          DO i=1,n
             DO j = Rows(i), Rows(i+1)-1
                v(i) = v(i) + u(Cols(j)) * Values(j)
             END DO
          END DO
       END IF
    END IF
!-------------------------------------------------------------------------------
  END SUBROUTINE CRS_ApplyProjector
!-------------------------------------------------------------------------------




!------------------------------------------------------------------------------
!>    Diagonal preconditioning of a CRS format matrix. Matrix is accessed
!>    from a global variable GlobalMatrix. Note that if the matrix has been
!> scaled so that the diagonal entries are already ones, this subroutine is obsolete.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_DiagPrecondition( u,v,ipar )
!------------------------------------------------------------------------------
    REAL(KIND=dp), DIMENSION(*), INTENT(OUT) :: u  !< Resulting approximate solution after preconditioning
    REAL(KIND=dp), DIMENSION(*), INTENT(IN) :: v  !< Given right-hand-side
    INTEGER, DIMENSION(*) :: ipar   !< structure holding info from (HUTIter-iterative solver package)
!------------------------------------------------------------------------------
    INTEGER :: i,j,n
    INTEGER, POINTER :: Cols(:),Rows(:),Diag(:)
    REAL(KIND=dp), POINTER :: Values(:)

    Diag   => GlobalMatrix % Diag
    Rows   => GlobalMatrix % Rows
    Cols   => GlobalMatrix % Cols
    Values => GlobalMatrix % Values

    n = GlobalMatrix % NumberOfRows

    IF ( .NOT. GlobalMatrix % Ordered ) THEN
       !$OMP PARALLEL DO
       DO i=1,N
          CALL SortF( Rows(i+1)-Rows(i),Cols(Rows(i):Rows(i+1)-1), &
                   Values(Rows(i):Rows(i+1)-1) )
       END DO
       !$OMP END PARALLEL DO
       !$OMP PARALLEL DO
       DO i=1,N
          DO j=Rows(i),Rows(i+1)-1
             IF ( Cols(j) == i ) THEN
                Diag(i) = j
                EXIT
             END IF
          END DO
       END DO
       !$OMP END PARALLEL DO
       GlobalMatrix % Ordered = .TRUE.
    END IF

    !$OMP PARALLEL DO
    DO i=1,n
       IF  ( ABS( Values(Diag(i))) > AEPS ) THEN
           u(i) = v(i) / Values(Diag(i))
       ELSE
           u(i) = v(i)
       END IF
    END DO
    !$OMP END PARALLEL DO
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_DiagPrecondition
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
!>    Diagonal preconditioning of a CRS format matrix for complex valued matrix equations.
!>    Matrix is accessed from a global variable GlobalMatrix.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_ComplexDiagPrecondition( u,v,ipar )
!------------------------------------------------------------------------------
    COMPLEX(KIND=dp), DIMENSION(*), INTENT(OUT) :: u  !< Resulting approximate solution after preconditioning
    COMPLEX(KIND=dp), DIMENSION(*), INTENT(IN) :: v  !< Given right-hand-side
    INTEGER, DIMENSION(*) :: ipar   !< structure holding info from (HUTIter-iterative solver package)
!------------------------------------------------------------------------------
    INTEGER :: i,j,n
    INTEGER, POINTER :: Cols(:),Rows(:),Diag(:)
    COMPLEX(KIND=dp) :: A
    REAL(KIND=dp), POINTER :: Values(:)

    Diag   => GlobalMatrix % Diag
    Rows   => GlobalMatrix % Rows
    Cols   => GlobalMatrix % Cols
    Values => GlobalMatrix % Values

    n = GlobalMatrix % NumberOfRows

    ! Take the diagonal block straight from the view when there is one. This is
    ! the only preconditioner that reads the coefficients on EVERY iteration, so
    ! it is also the only one where the compact read is worth anything in time
    ! rather than only in what the scalar form is still needed for.
    !
    ! It comes before the sort below, which only the scalar fallback needs.
    ! The sort is not dead: the parallel InsideMatrix (SolveHutiter) reaches
    ! here unordered, with A % Values already released by IterSolver, and
    ! SortF then dereferenced the null Values (SIGSEGV with complex diagonal
    ! preconditioning in parallel). Reordering under a live view would also
    ! misalign it; BDiag was located by column, so the view needs no sort.
    IF( ASSOCIATED( GlobalMatrix % BDiag ) .AND. &
        ASSOCIATED( GlobalMatrix % CValues ) ) THEN
      !$OMP PARALLEL DO
      DO i=1,n/2
         u(i) = v(i) / GlobalMatrix % CValues( GlobalMatrix % BDiag(i) )
      END DO
      !$OMP END PARALLEL DO
      RETURN
    END IF

    IF ( .NOT. GlobalMatrix % Ordered ) THEN
       DO i=1,N
          CALL SortF( Rows(i+1)-Rows(i),Cols(Rows(i):Rows(i+1)-1), &
                   Values(Rows(i):Rows(i+1)-1) )
       END DO

       DO i=1,N
          DO j=Rows(i),Rows(i+1)-1
             IF ( Cols(j) == i ) THEN
                Diag(i) = j
                EXIT
             END IF
          END DO
       END DO
       GlobalMatrix % Ordered = .TRUE.
    END IF

    !$OMP PARALLEL DO PRIVATE(A)
    DO i=1,n/2
       A = CMPLX( Values(Diag(2*i-1)), -Values(Diag(2*i-1)+1), KIND=dp )
       u(i) = v(i) / A
    END DO
    !$OMP END PARALLEL DO
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_ComplexDiagPrecondition
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Picks the block diagonal entries from matrix A to build matrix B.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_BlockDiagonal(A,B,Blocks)
!------------------------------------------------------------------------------
    TYPE(Matrix_t), INTENT(IN) :: A      !< The initial matrix
    TYPE(Matrix_t) :: B  !< The block diagonal matrix
    INTEGER, INTENT(IN) :: Blocks        !< Number of blocks used in the decomposition
!------------------------------------------------------------------------------
    INTEGER :: i,j,k,l,kb,n

    IF(Blocks <= 1) RETURN

    N = A % NumberOfRows
    B % NumberOfRows = N

    kb = 0
    DO i=1,N
      DO k= A % Rows(i), A % Rows(i+1)-1
        l = A % Cols(k)
        IF( MOD(i,Blocks) == MOD(l,Blocks)) kb = kb + 1
      END DO
    END DO
    ALLOCATE(B % Rows(N+1),B % Cols(kb), B % Values(kb), B % Diag(n))

    kb = 1
    DO i=1,N
      B % Rows(i) = kb
      DO k = A % Rows(i), A % Rows(i+1)-1
        l = A % Cols(k)
        IF( MOD(i,Blocks) == MOD(l,Blocks) ) THEN
          B % Values(kb) = A % Values(k)
          B % Cols(kb) = A % Cols(k)
          IF( B % Cols(kb) == i) B % Diag(i) = kb
          kb = kb + 1
        END IF
      END DO
    END DO
    B % Rows(N+1) = kb

!------------------------------------------------------------------------------
  END SUBROUTINE CRS_BlockDiagonal
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Removes zeros from the matrix structure.
!> This might be done in order to save memory, or to speed up the matrix
!> operations. One must be careful since the fact the an entry is zero
!> does not always imply that it would be zero throughout the simulation.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_RemoveZeros( A, NoDiag, RemoveEps )
!-------------------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A          !< The matrix which will be returned with the non-zeros removed
    LOGICAL, OPTIONAL :: NoDiag  !< Can we also loose the diag if it happens to be zero?
    REAL(KIND=dp), OPTIONAL :: RemoveEps
    !-------------------------------------------------------------------------------------------
    INTEGER :: i,j,k,l,iml,kb,kb0,n,rowkb
    INTEGER, POINTER CONTIG :: Cols(:), Rows(:), Diag(:)
    REAL(KIND=DP) :: val, imval, reps
    REAL(KIND=DP), POINTER CONTIG :: Values(:)
    LOGICAL :: IsComplex, Hit, ImHit, CheckDiag

    N = A % NumberOfRows

    IsComplex = A % Complex

    IF( PRESENT( NoDiag ) ) THEN
      CheckDiag = .NOT. NoDiag
    ELSE
      CheckDiag = .TRUE.
    END IF

    IF( PRESENT( RemoveEps ) ) THEN
      reps = RemoveEps
    ELSE
      reps = ( EPSILON( reps ) ) **2
    END IF

    ! Count the number of nonzeros
    ! The diagonal entry is assumed always to exist.
    kb = 0

    IF( IsComplex ) THEN
      DO i=1,N
        DO k= A % Rows(i), A % Rows(i+1)-1, 2
          l = A % Cols(k)
          val = A % Values(k)
          Hit = ( ( CheckDiag .AND. i == l ) .OR. ABS( val ) > reps )

          iml = A % Cols(k+1)
          imval = A % Values(k+1)
          ImHit = ( ( CheckDiag .AND. i == iml ) .OR. ABS( imval ) > reps )

          IF( Hit .OR. ImHit ) kb = kb + 2
        END DO
      END DO
    ELSE
      DO i=1,N
        DO k= A % Rows(i), A % Rows(i+1)-1
          l = A % Cols(k)
          val = A % Values(k)
          Hit = ( ( CheckDiag .AND. i == l ) .OR. ABS( val ) > reps )
          IF( Hit ) kb = kb + 1
        END DO
      END DO
    END IF

    kb0 = SIZE( A % Values )


    IF( kb == kb0 ) THEN
      CALL Info('CRS_RemoveZeros','There are no zeros to remove',Level=6)
      RETURN
    END IF

    WRITE( Message,'(A,F8.3,A)') 'Fraction of zeros to remove: ',100.0*(1.0-1.0*kb/kb0),' %'
    CALL Info('CRS_RemoveZeros', Message)

    ! These are new
    ALLOCATE(Cols(kb), Values(kb))

    ! These are overwritten
    Diag => A % Diag
    Rows => A % Rows


    kb = 0
    Rows(1) = 1

    IF( IsComplex ) THEN
      DO i=1,N
        kb0 = kb+1
        DO k = A % Rows(i), A % Rows(i+1)-1,2
          l = A % Cols(k)
          val = A % Values(k)
          Hit = ( ( CheckDiag .AND. i == l ) .OR. ABS( val ) > reps )

          iml = A % Cols(k+1)
          imval = A % Values(k+1)
          ImHit = ( ( CheckDiag .AND. i == iml ) .OR. ABS( imval ) > reps )

          IF( Hit .OR. ImHit ) THEN
            kb = kb + 1
            IF( CheckDiag .AND. i == l ) Diag(i) = kb
            Values(kb) = val
            Cols(kb) = l

            kb = kb + 1
            IF( CheckDiag .AND. i == iml ) Diag(i) = kb
            Values(kb) = imval
            Cols(kb) = iml
          END IF
        END DO
        Rows(i) = kb0
      END DO

    ELSE
      DO i=1,N
        kb0 = kb+1
        DO k = A % Rows(i), A % Rows(i+1)-1
          l = A % Cols(k)
          val = A % Values(k)

          Hit = ( i == l .OR. ABS( val ) > reps )

          IF( Hit ) THEN
            kb = kb + 1
            IF( CheckDiag .AND. i == l ) Diag(i) = kb

            ! Set the new entry to the matrix
            Values(kb) = val
            Cols(kb) = l
          END IF

        END DO
        Rows(i) = kb0
      END DO
    END IF
    Rows(N+1) = kb+1


    DEALLOCATE( A % Values, A % Cols )
    A % Values => Values
    A % Cols => Cols

    ! This can no longer have structured blocks
    A % Ndeg = -1

    IF(.NOT. CheckDiag ) THEN
      IF( ASSOCIATED( A % Diag ) ) DEALLOCATE( A % Diag )
    END IF

!------------------------------------------------------------------------------
  END SUBROUTINE CRS_RemoveZeros
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Makes a algebraic lower order scheme assuming steady state advection-diffusion equation.
!> This can be applied together with flux corrected transport (FCT) scheme.
!> Also creates a lumped mass to MassValuesLumped and saves the original stiffness
!> matrix values to BulkValues.
!
!> For more information see, for example,
!> Dmitri Kuzmin (2008): "Explicit and implicit FEM-FCT algorithms with flux linearization"
!------------------------------------------------------------------------------
  SUBROUTINE CRS_FCTLowOrder( A )
    USE SparIterGlobals
#if defined(ELMER_HAVE_MPI_MODULE)
    USE mpi
#endif
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A           !< Initial higher order matrix
!------------------------------------------------------------------------------
    INTEGER :: i,j,k,k2,l,kb,n, proc0, proc1,p,q, gi,gj
    REAL(KIND=dp) :: Aij,Aji,Aii,Dij,dFij,msum
    REAL(KIND=dp), POINTER :: ML(:)
    INTEGER, POINTER :: Rows(:), Cols(:),Diag(:)
    LOGICAL :: Found, Positive
    INTEGER :: pcount
    TYPE(Solver_t), POINTER :: Solver
    TYPE(element_t), POINTER :: Element
    LOGICAL, ALLOCATABLE :: ActiveNodes(:), RowFound(:)
    REAL(KIND=dp) :: w

    TYPE(Matrix_t), POINTER :: im

#if defined(ELMER_HAVE_MPIF_HEADER)
    INCLUDE "mpif.h"
#endif

    CALL Info('CRS_FCTLowOrder','Making low order FCT correction to matrix',Level=5)

    N = A % NumberOfRows
    Rows => A % Rows
    Cols => A % Cols
    Diag => A % Diag

    Solver => CurrentModel % Solver
    ALLOCATE(ActiveNodes(n)); activeNodes=.FALSE.

    DO i=1,Solver % NumberofActiveElements
      Element => Solver % Mesh % Elements(Solver % ActiveElements(i))
      IF ( Element % PartIndex /= ParEnv % MyPE ) CYCLE
      ActiveNodes(Solver % Variable % Perm(Element % NodeIndexes)) = .TRUE.
    END do

    IF(.NOT. ASSOCIATED(A % FCT_D) ) THEN
      ALLOCATE( A % FCT_D(SIZE( A % Values) ) )
    END IF
    A % FCT_D = 0.0_dp

    IF(.NOT. ASSOCIATED(A % BulkValues) ) THEN
      ALLOCATE( A % BulkValues(SIZE( A % Values) ) )
    END IF
    A % BulkValues = A % Values

    ! Save also the r.h.s. before time integration and BCs. It is needed to
    ! compute the time derivative for the antidiffusive fluxes.
    IF( ASSOCIATED( A % RHS ) ) THEN
      IF(.NOT. ASSOCIATED(A % BulkRHS) ) THEN
        ALLOCATE( A % BulkRHS(SIZE( A % RHS) ) )
      END IF
      A % BulkRHS = A % RHS
    END IF

    ! In parallel the entries of halo elements are needed for the low order matrix.
    IF( ParEnv % PEs > 1 ) THEN
      IF(.NOT. ASSOCIATED( A % HaloValues ) ) THEN
        CALL Fatal('CRS_FCTLowOrder','FCT in parallel requires halo elements, '//&
            'partition the mesh with ElmerGrid option -haloedge!')
      END IF
    END IF

    ! In parallel the local matrix entries are contributions that are summed over
    ! the partitions. The artificial diffusion d_ij is computed from the full a_ij
    ! in every partition sharing the edge (i,j). Hence each partition may only add
    ! its share of it to the matrix, otherwise interface edges get it many times.
    ! The share is the fraction of elements of the edge that this partition owns.
    ! FCT_D still holds the full d_ij as that is needed for the antidiffusive fluxes.
    ! The shares depend only on the matrix structure and the mesh. Hence they are
    ! computed only once for the matrix and stored in FCT_W.
    IF( ParEnv % PEs > 1 ) THEN
      IF( ASSOCIATED( A % FCT_W ) ) THEN
        IF( SIZE( A % FCT_W ) /= SIZE( A % Values ) ) THEN
          DEALLOCATE( A % FCT_W )
          A % FCT_W => NULL()
        END IF
      END IF
      IF( .NOT. ASSOCIATED( A % FCT_W ) ) THEN
        CALL Info('CRS_FCTLowOrder','Computing the parallel edge weights',Level=10)
        ALLOCATE( A % FCT_W(SIZE(A % Values)) )
        CALL CRS_FCTEdgeWeights( A, Solver, A % FCT_W )
      END IF
    END IF

    pcount = 0
    Positive = .TRUE.

    N = A % NumberOfRows
    Rows => A % Rows
    Cols => A % Cols
    Diag => A % Diag

    DO i=1,n
      IF ( .NOT. ActiveNodes(i) ) CYCLE

      Aii = A % Values(A % Diag(i))
      IF( Aii > 0.0_dp ) pcount = pcount + 1
      DO k = Rows(i), Rows(i+1)-1
        j = Cols(k)
        IF ( .NOT. ActiveNodes(j) ) CYCLE

        IF( i >= j ) CYCLE

        ! First find entry (j,i)
        Found = .FALSE.
        DO k2 = Rows(j), Rows(j+1)-1
          IF( Cols(k2) == i ) THEN
            Found = .TRUE.
            EXIT
          END IF
        END DO
        IF(.NOT. Found ) THEN
          CALL Fatal('CRS_FCTLowOrder','Entry not found, matrix topology not symmetric!?')
        END IF

        ! Modified so that it also works similarly to A and -A
        Aij = A % Values(k); Aji = A % Values(k2)
        IF (ParEnv % PEs>1) THEN
          Aij = Aij + A % HaloValues(k)
          Aji = Aji + A % HaloValues(k2)
        END IF

        ! Formula (30) in Kuzmin's paper
        ! Positive = Aii > 0.0_dp
        ! In Kuzmin's paper matrix K is -K compared to Elmer convention.
        ! Hence also the condition here is opposite.
        IF( Positive ) THEN
          Dij = MIN( -Aij, -Aji, 0.0_dp )
        ELSE
          Dij = MAX( -Aij, -Aji, 0.0_dp )
        END IF

        IF(.FALSE.) THEN
          PRINT *,'ij',i,j,Cols(k2),Cols(k)
          PRINT *,'Diag',Cols(Diag(i)),Cols(Diag(j))
          PRINT *,'A',Aij,Aji,Aii,Dij
        END IF

        ! Formula (32) in Kuzmin's paper
        IF( ABS(Dij) > 0._dp ) THEN
          A % FCT_D(k)  = A % FCT_D(k)  + Dij
          A % FCT_D(k2) = A % FCT_D(k2) + Dij
          A % FCT_D(Diag(i)) = A % FCT_D(Diag(i)) - Dij
          A % FCT_D(Diag(j)) = A % FCT_D(Diag(j)) - Dij

          ! Add the share of this partition to the matrix
          w = 1.0_dp
          IF( ParEnv % PEs > 1 ) w = A % FCT_W(k)
          A % Values(k)  = A % Values(k)  + w * Dij
          A % Values(k2) = A % Values(k2) + w * Dij
          A % Values(Diag(i)) = A % Values(Diag(i)) - w * Dij
          A % Values(Diag(j)) = A % Values(Diag(j)) - w * Dij
        END IF
      END DO
    END DO

    WRITE( Message,'(A,I0,A,I0,A)') 'Positive diagonals ',pcount,' (out of ',n,')'
    CALL Info('CRS_FCTLowOrder',Message,Level=8)


    ! Just some optional stuff for debugging purposes
    IF (.FALSE.) THEN
      CALL CRS_RowSumInfo( A, A % BulkValues )
      CALL CRS_RowSumInfo( A, A % Values )
      CALL CRS_RowSumInfo( A, A % FCT_D )
    END IF

    ! Create a lumped mass matrix by computing the rowsums of the
    ! initial mass matrix. In steady state there is no mass matrix.
    IF( ASSOCIATED( A % MassValues ) ) THEN
      CALL Info('CRS_FCTLowOrder','Creating lumped mass matrix',Level=10)
      IF(.NOT. ASSOCIATED(A % MassValuesLumped)) THEN
        ALLOCATE(A % MassValuesLumped(n))
      END IF
      ML => A % MassValuesLumped
      DO i=1,n
        msum = 0.0_dp
        DO j=Rows(i),Rows(i+1)-1
          msum = msum + A % MassValues(j)
        END DO
        ML(i) = msum
      END DO
    END IF

!------------------------------------------------------------------------------
  END SUBROUTINE CRS_FCTLowOrder
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Weights for the edges (i,j) of the FCT stencil in parallel. In parallel the local
!> matrix entries are contributions summed over the partitions while the FCT
!> quantities (d_ij, f_ij) are computed for the full edge in every partition that
!> has it. The weight of an edge is the fraction of its elements owned by this
!> partition, so that the weights sum to one over the partitions. The elements
!> include the halo elements. In serial all the weights are one.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_FCTEdgeWeights( A, Solver, EdgeW )
    USE SparIterGlobals
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A
    TYPE(Solver_t) :: Solver
    REAL(KIND=dp) :: EdgeW(:)
!------------------------------------------------------------------------------
    REAL(KIND=dp), ALLOCATABLE :: EdgeAll(:)
    TYPE(Element_t), POINTER :: Element
    INTEGER, POINTER :: Perm(:)
    INTEGER :: e,ia,ib,nd,i,j,k

    IF( ParEnv % PEs <= 1 ) THEN
      EdgeW = 1.0_dp
      RETURN
    END IF

    ALLOCATE( EdgeAll(SIZE(A % Values)) )
    EdgeW = 0.0_dp; EdgeAll = 0.0_dp
    Perm => Solver % Variable % Perm

    DO e=1,Solver % NumberOfActiveElements
      Element => Solver % Mesh % Elements(Solver % ActiveElements(e))
      nd = Element % TYPE % NumberOfNodes
      DO ia=1,nd
        i = Perm(Element % NodeIndexes(ia))
        IF( i <= 0 ) CYCLE
        DO ib=1,nd
          IF( ia == ib ) CYCLE
          j = Perm(Element % NodeIndexes(ib))
          IF( j <= 0 ) CYCLE
          k = CRS_Search( A % Rows(i+1)-A % Rows(i), A % Cols(A % Rows(i):A % Rows(i+1)-1), j )
          IF( k == 0 ) CYCLE
          k = k + A % Rows(i) - 1
          EdgeAll(k) = EdgeAll(k) + 1.0_dp
          IF( Element % PartIndex == ParEnv % MyPE ) EdgeW(k) = EdgeW(k) + 1.0_dp
        END DO
      END DO
    END DO

    WHERE( EdgeAll > 0.0_dp )
      EdgeW = EdgeW / EdgeAll
    ELSEWHERE
      EdgeW = 0.0_dp
    END WHERE

    DEALLOCATE( EdgeAll )
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_FCTEdgeWeights
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
!> Copies the matrix topology from matrix A to build matrix B. Note that the
!> topology is really reused, so that if matrix A is destroyed also matrix B
!> becomes unusable.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_CopyMatrixTopology(A,B)
!------------------------------------------------------------------------------
    TYPE(Matrix_t), INTENT(IN) :: A  !< Initial matrix
    TYPE(Matrix_t) :: B              !< New matrix with same matrix topology
!------------------------------------------------------------------------------
    INTEGER :: kb,n,istat
    N = A % NumberOfRows

    IF ( n == 0 ) THEN
      CALL Fatal('CRS_CopyMatrixTopology','The first matrix is assumed to exist')
    END IF

    IF ( A % FORMAT /= MATRIX_CRS ) THEN
      CALL Fatal('CRS_CopyMatrixTopology','The matrix structure should be CRS!')
    END IF
    IF ( B % NumberOfRows /= 0 ) THEN
      CALL Fatal('CRS_CopyMatrixTopology','The other matrix is assumed not to exist')
    END IF

    CALL Info('CRS_CopyMatrixTopology','Reusing matrix topology',Level=9)


    B % NumberOfRows = n
    B % ListMatrix => NULL()
    B % FORMAT = A % FORMAT

    B % Rows => A % Rows
    B % Cols => A % Cols
    IF( ASSOCIATED( A % Diag ) ) THEN
      B % Diag => A % Diag
    END IF

!    IF( ASSOCIATED( A % rhs ) ) THEN
!      ALLOCATE( B % rhs(n), STAT = istat )
!      IF( istat /= 0 ) CALL Fatal('CRS_CopyMatrixTopology','memory allocation error 1')
!      B % rhs = 0.0_dp
!    END IF

    kb = SIZE( A % Values )
    ALLOCATE( B % Values(kb), STAT=istat )
    IF( istat /= 0 ) CALL Fatal('CRS_CopyMatrixTopology','memory allocation error 2')
    B % Values = 0.0_dp

!------------------------------------------------------------------------------
  END SUBROUTINE CRS_CopyMatrixTopology
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Picks a block from matrix A to build matrix B. It is assumed that the
!> matrix is split into given number of equally sized blocks.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_BlockMatrixPick(A,B,Blocks,Nrow,Ncol,PickPrec)
!------------------------------------------------------------------------------
    TYPE(Matrix_t), INTENT(IN) :: A   !< Initial matrix
    TYPE(Matrix_t) :: B   !< Submatrix picked from the larger matrix
    INTEGER, INTENT(IN) :: Blocks     !< Number of blocks in the initial matrix
    INTEGER, INTENT(IN) :: Nrow       !< Row to be picked
    INTEGER, INTENT(IN) :: Ncol       !< Column to be picked
    LOGICAL, INTENT(IN), OPTIONAL :: PickPrec
!------------------------------------------------------------------------------
    INTEGER :: i,j,k,l,kb,n,Nrow0,Ncol0,nsub
    INTEGER :: lsub,isub,istat,modNcol
    LOGICAL :: NewMatrix, Diagonal, DoPrec

    IF(Blocks <= 1) THEN
      CALL Fatal('CRS_BlockMatrixPick','No applicable to just one block!')
      RETURN
    END IF

    CALL Info('CRS_BlockMatrixPick','Picking block ('//I2S(Nrow)//&
        ','//I2S(Ncol)//') from matrix',Level=10)

    DoPrec = .FALSE.
    IF(PRESENT(PickPrec)) DoPrec = PickPrec .AND. ASSOCIATED(A % PrecValues)


    N = A % NumberOfRows
    Nsub = N / Blocks
    modNcol = MOD( Ncol,Blocks)

    NewMatrix = ( B % NumberOfRows == 0 )
    Diagonal = ( Nrow == Ncol )

    IF( NewMatrix ) THEN
      CALL Info('CRS_BlockMatrixPick','Allocating new matrix',Level=12)
      B % ListMatrix => NULL()
      B % FORMAT = MATRIX_CRS

      B % NumberOfRows = Nsub
      kb = 0

      DO isub=1,Nsub
        i = Blocks * ( isub - 1 ) + Nrow
        DO k= A % Rows(i), A % Rows(i+1)-1
          l = A % Cols(k)
          IF( MOD(l,Blocks) == modNcol ) THEN
            kb = kb + 1
          END IF
        END DO
      END DO

      IF( kb == 0 ) THEN
        CALL Warn('CRS_BlockMatrixPick','No matrix entries in submatrix')
        RETURN
      END IF

      ALLOCATE(B % Rows(nsub+1),B % Cols(kb), B % Values(kb),STAT=istat )
      IF( istat /= 0 ) CALL Fatal('CRS_BlockMatrixPick','memory allocation error for matrix')

      IF(DoPrec) THEN
        ALLOCATE(B % PrecValues(kb),STAT=istat )
        IF( istat /= 0 ) CALL Fatal('CRS_BlockMatrixPick','memory allocation error for precvalues')
      END IF
    ELSE
      CALL Info('CRS_BlockMatrixPick','Using existing matrix structure',Level=12)
    END IF

    IF( Diagonal ) THEN
      IF( .NOT. ASSOCIATED( B % Diag ) ) THEN
        ALLOCATE( B % Diag(nsub), STAT=istat)
        IF( istat /= 0 ) CALL Fatal('CRS_BlockMatrixPick','memory allocation error for diag')
      END IF
      IF( .NOT. ASSOCIATED( B % Rhs ) ) THEN
        ALLOCATE( B % rhs(nsub), STAT=istat)
        IF( istat /= 0 ) CALL Fatal('CRS_BlockMatrixPick','memory allocation error rhs')
      END IF
    END IF


    kb = 1
    DO isub=1,Nsub

      IF( NewMatrix ) B % Rows(isub) = kb
      i = Blocks * ( isub - 1 ) + Nrow

      DO k = A % Rows(i), A % Rows(i+1)-1

        l = A % Cols(k)
        IF( MOD( l, Blocks ) == modNcol ) THEN
          lsub = ( l - 1) / Blocks + 1

          B % Values(kb) = A % Values(k)
          IF(DoPrec) B % PrecValues(kb) = A % PrecValues(k)

          IF( NewMatrix ) THEN
            B % Cols(kb) = lsub
            IF( Diagonal .AND. isub == lsub ) B % Diag(isub) = kb
          END IF
          kb = kb + 1
        END IF
      END DO

      IF( Diagonal ) B % rhs(isub) = A % rhs(i)

    END DO
    IF( NewMatrix ) B % Rows(Nsub+1) = kb

!------------------------------------------------------------------------------
  END SUBROUTINE CRS_BlockMatrixPick
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Picks a block from matrix A to build matrix B. It is assumed that the
!> matrix is split by intervals given by the users. For example for AV matrix
!> the user would give the size of V as the input and choose then blocks
!> (1,1), (1,2), (2,1) or (2,2). This logic assumes that nodes are numbered
!> first, followed by other dofs.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_PartMatrixPick(A,B,Splits,Nrow,Ncol,PreserveColumnIndex)
!------------------------------------------------------------------------------
    TYPE(Matrix_t), INTENT(IN) :: A   !< Initial matrix
    TYPE(Matrix_t), INTENT(OUT) :: B  !< Submatrix picked from the larger matrix
    INTEGER, INTENT(IN) :: Splits(:)  !< Position for the splits
    INTEGER, INTENT(IN) :: Nrow       !< Row to be picked
    INTEGER, INTENT(IN) :: Ncol       !< Column to be picked
    LOGICAL, INTENT(IN) :: PreserveColumnIndex !< Whether to start column index from 1 or preserve it
!------------------------------------------------------------------------------
    INTEGER :: blocks, i,j,k,l,kb,n,kb0
    INTEGER :: lsub,isub,istat,n1,n2,m1,m2,nsub,msub
    LOGICAL :: NewMatrix, Diagonal
    REAL(KIND=dp) :: PickRatio

    blocks = SIZE( Splits ) + 1

    CALL Info('CRS_PartMatrixPick','Picking block ('//I2S(Nrow)//','//I2S(Ncol)//&
        ') part out of ('//I2S(blocks)//','//I2S(blocks)//')',Level=6)

    N = A % NumberOfRows

    IF(blocks <= 1) THEN
      CALL Fatal('CRS_PartMatrixPick','No applicable to just one block!')
    END IF
    IF( Nrow > blocks .OR. Nrow < 1 ) THEN
      CALL Fatal('CRS_PartMatrixPick','Invalid value for Nrow: '//I2S(Nrow))
    END IF
    IF( Ncol > blocks .OR. Ncol < 1) THEN
      CALL Fatal('CRS_PartMatrixPick','Invalid value for Ncol: '//I2S(Nrow))
    END IF

    i = MINVAL( Splits )
    IF( i <= 0 ) THEN
      CALL Fatal('CRS_PartMatrixPick','Split must be positive: '//I2S(i))
    END IF
    i = MAXVAL( Splits )
    IF( i >= n ) THEN
      CALL Fatal('CRS_PartMatrixPick','Split must be smaller than matrix size: '//I2S(i))
    END IF

    kb0 = A % Rows(n+1) - 1
    CALL Info('CRS_PartMatrixPick','Number of nonzeros in initial matrix: '//I2S(kb0),Level=7)

    IF( Nrow == 1 ) THEN
      n1 = 1
    ELSE
      n1 = splits(nrow-1) + 1
    END IF
    IF( Nrow == blocks ) THEN
      n2 = n
    ELSE
      n2 = splits(nrow)
    END IF
    nsub = n2 - n1 + 1
    CALL Info('CRS_PartMatrixPick',&
        'Picking rows from '//I2S(n1)//' to '//I2S(n2),Level=7)

    IF( Ncol == 1 ) THEN
      m1 = 1
    ELSE
      m1 = splits(ncol-1) + 1
    END IF
    IF( Ncol == blocks ) THEN
      m2 = n
    ELSE
      m2 = splits(ncol)
    END IF
    msub = m2 - m1 + 1
    CALL Info('CRS_PartMatrixPick',&
        'Picking columns from '//I2S(m1)//' to '//I2S(m2),Level=7)

    CALL Info('CRS_PartMatrixPick',&
        'Sizes of submatrix is '//I2S(nsub)//' x '//I2S(msub),Level=7)


    NewMatrix = ( B % NumberOfRows == 0 )
    Diagonal = ( Nrow == Ncol )

    IF( NewMatrix ) THEN
      B % ListMatrix => NULL()
      B % FORMAT = MATRIX_CRS

      B % NumberOfRows = Nsub
      kb = 0

      DO i=n1,n2
        DO k= A % Rows(i), A % Rows(i+1)-1
          l = A % Cols(k)
          IF( l >= m1 .AND. l <= m2 ) THEN
            kb = kb + 1
          END IF
        END DO
      END DO

      IF( kb == 0 ) THEN
        CALL Warn('CRS_PartMatrixPick','No matrix entries in submatrix')
        RETURN
      END IF

      CALL Info('CRS_PartMatrixPick','Number of nonzeros in submatrix: '//I2S(kb))

      ALLOCATE(B % Rows(nsub+1),B % Cols(kb), B % Values(kb),STAT=istat )
      IF( istat /= 0 ) CALL Fatal('CRS_PartMatrixPick','memory allocation error 1')
    END IF

    IF( Diagonal ) THEN
      IF( .NOT. ASSOCIATED( B % Diag ) ) THEN
        ALLOCATE( B % Diag(nsub), STAT=istat)
        IF( istat /= 0 ) CALL Fatal('CRS_PartkMatrixPick','memory allocation error 2')
      END IF
      IF( .NOT. ASSOCIATED( B % Rhs ) ) THEN
        ALLOCATE( B % rhs(nsub), STAT=istat)
        IF( istat /= 0 ) CALL Fatal('CRS_PartMatrixPick','memory allocation error 3')
      END IF
    END IF

    kb = 1
    DO i=n1,n2
      isub = i-n1+1
      IF( NewMatrix ) B % Rows(isub) = kb
      DO k= A % Rows(i), A % Rows(i+1)-1
        l = A % Cols(k)
        IF( l >= m1 .AND. l <= m2 ) THEN
          B % Values(kb) = A % Values(k)
          IF( NewMatrix ) THEN
            IF( PreserveColumnIndex ) THEN
              lsub = l
            ELSE
              lsub = l-m1+1
            END IF
            B % Cols(kb) = lsub
            IF( Diagonal .AND. isub == lsub ) B % Diag(isub) = kb
          END IF
          kb = kb + 1
        END IF
      END DO
      IF( Diagonal ) B % rhs(isub) = A % rhs(i)
    END DO
    IF( NewMatrix ) B % Rows(isub+1) = kb
    kb = kb - 1

    PickRatio = 1.0_dp * kb / kb0
    WRITE( Message,'(A,F8.3,A)') 'Pick matrix ratio is: ',100*PickRatio,' %'
    CALL Info('CRS_PartMatrixPick',Message,Level=6)

!------------------------------------------------------------------------------
  END SUBROUTINE CRS_PartMatrixPick
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Picks a block from matrix A to build matrix B.
!> This subroutine enables the use of
!> nontrivial block decompositions.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_BlockMatrixPick2(A,B,BlockStruct,Nrow,Ncol,PickPrec)
!------------------------------------------------------------------------------
    TYPE(Matrix_t), INTENT(IN) :: A   !< Initial matrix
    TYPE(Matrix_t) :: B   !< Submatrix picked from the larger matrix
    INTEGER, POINTER :: BlockStruct(:)     !< Block decomposition structure of the initial matrix
    INTEGER, INTENT(IN) :: Nrow       !< Row to be picked
    INTEGER, INTENT(IN) :: Ncol       !< Column to be picked
    LOGICAL, INTENT(IN), OPTIONAL :: PickPrec
!------------------------------------------------------------------------------
    INTEGER :: i,j,k,l,kb,n,Nrow0,Ncol0,nsub,Mrow,Mcol,mr,mc,imsub,lmsub
    INTEGER :: lsub,isub,istat,modNcol,Blocks
    LOGICAL :: NewMatrix, Allocated, Diagonal, Hit, DoPrec
    INTEGER, ALLOCATABLE :: Irow(:), Icol(:)

    Blocks = SIZE( BlockStruct )

    IF(Blocks <= 1) THEN
      CALL Fatal('CRS_BlockMatrixPick2','Not applicable for just one block!')
      RETURN
    END IF

    DoPrec = .FALSE.
    IF(PRESENT(PickPrec)) DoPrec = PickPrec .AND. ASSOCIATED(A % PrecValues)

    N = A % NumberOfRows

    Mrow = 0
    Mcol = 0
    ALLOCATE( Irow(Blocks), Icol(Blocks) )
    Irow = 0
    Icol = 0

    DO i=1,Blocks
      IF( BlockStruct(i) == Nrow ) THEN
        Mrow = Mrow + 1
        Irow(Mrow) = i
      END IF
      IF( BlockStruct(i) == Ncol ) THEN
        Mcol = Mcol + 1
        Icol(Mcol) = i
      END IF
    END DO

    IF( Mrow == 0 .OR. Mcol == 0 ) THEN
      CALL Fatal('CRS_BlockMatrixPick2','Nothing to pick!')
    END IF

    Nsub = N / Blocks
    modNcol = MOD( Ncol,Blocks)

    NewMatrix = ( B % NumberOfRows == 0 )
    Allocated = .NOT. NewMatrix
    Diagonal = ( Nrow == Ncol )

    IF( .NOT. Allocated ) THEN
      !PRINT *,'block rows no:',Mrow,' inds:',Irow(1:Mrow)
      !PRINT *,'block cols no:',Mcol,' inds:',Icol(1:Mcol)
      B % ListMatrix => NULL()
      B % FORMAT = MATRIX_CRS
      B % NumberOfRows = Mrow *  Nsub
    END IF

100 kb = 1
    DO isub=1,Nsub

      DO mr=1,Mrow
        imsub = Mrow*(isub-1)+mr
        IF( Allocated .AND. NewMatrix ) B % Rows( imsub ) = kb
        i = Blocks * ( isub - 1 ) + Irow(mr)

        DO k= A % Rows(i), A % Rows(i+1)-1
          l = A % Cols(k)
          Hit = .FALSE.

          DO mc = 1, Mcol
            IF( MOD(l,Blocks) == MOD( Icol(mc), Blocks) ) THEN
              Hit = .TRUE.
              EXIT
            END IF
          END DO

          IF( Hit ) THEN
            IF( Allocated ) THEN
              lmsub = Mcol * ( ( l - 1) / Blocks ) + mc

              B % Values(kb) = A % Values(k)
              IF(DoPrec) B % PrecValues(kb) = A % PrecValues(k)

              IF( NewMatrix ) THEN
                B % Cols(kb) = lmsub
                IF( Diagonal ) THEN
                  IF( imsub == lmsub ) B % Diag(imsub) = kb
                END IF
              END IF
              IF( Diagonal ) B % rhs(imsub) = A % rhs(i)
            END IF
            kb = kb + 1
          END IF

        END DO
      END DO
    END DO

    IF( .NOT. Allocated ) THEN
      IF( kb == 1 ) THEN
        CALL Warn('CRS_BlockMatrixPick2','No matrix entries in submatrix')
        RETURN
      END IF

      ALLOCATE(B % Rows(Mrow*nsub+1),B % Cols(kb-1), B % Values(kb-1),STAT=istat )
      IF( istat /= 0 ) CALL Fatal('CRS_BlockMatrixPick2','memory allocation error 1')

      B % Rows(Mrow*Nsub+1) = kb

      IF( Diagonal ) THEN
        ALLOCATE( B % Diag(Mrow*nsub), B % rhs(Mrow*nsub), STAT=istat)
        IF( istat /= 0 ) CALL Fatal('CRS_BlockMatrixPick2','memory allocation error 2')
      END IF

      IF(DoPrec) THEN
        ALLOCATE(B % PrecValues(kb-1),STAT=istat )
        IF( istat /= 0 ) CALL Fatal('CRS_BlockMatrixPick2','memory allocation error 3')
      END IF


      IF( A % COMPLEX ) THEN
        IF( MOD( Mrow, 2) == 0 .AND. MOD( Mcol, 2) == 0 ) THEN
          B % COMPLEX = .TRUE.
        END IF
      END IF

      IF( A % Ndeg > 1 ) THEN
        IF( Mrow == Mcol ) THEN
          B % Ndeg = Mrow
        END IF
      END IF

      Allocated = .TRUE.
      GOTO 100
    END IF


!------------------------------------------------------------------------------
  END SUBROUTINE CRS_BlockMatrixPick2
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Copies some preconditioning structures from matrix A to B.
!> The intent is to allow saving of memory and CPU time for cases
!> where similar preconditioning could be used for many components.
!------------------------------------------------------------------------------
  FUNCTION CRS_CopyMatrixPrec(A,B) RESULT(Status)
!------------------------------------------------------------------------------
    TYPE(Matrix_t), INTENT(IN) :: A  !< Initial matrix
    TYPE(Matrix_t) :: B  !< New matrix with the same preconditioner
    LOGICAL :: Status  !< Returns true if copying was successful or unnecessary
!------------------------------------------------------------------------------
    INTEGER :: n

    Status = .FALSE.

    IF( ASSOCIATED( B % IluValues ) .OR. ASSOCIATED( B % ILUValues4 ) .OR. &
        ALLOCATED( B % ILUSplit ) ) THEN
!      CALL Info('CRS_CopyMatrixPrec','ILU preconditioner already exists')
      Status = .TRUE.
    END IF

    IF( ASSOCIATED( B % Ematrix ) ) THEN
!      CALL Info('CRS_CopyMatrixPrec','AMG preconditioner already exists')
      Status = .TRUE.
    END IF

    IF( Status ) RETURN

    IF( SIZE( A % Values ) /= SIZE( B % Values ) ) THEN
      !PRINT *,'sizes',SIZE( A % Values ), SIZE( B % Values )
      CALL Info('CRS_CopyMatrixPrec','Mismatch in size, returning')
      RETURN
    END IF

    IF( ASSOCIATED( A % IluValues ) .OR. ASSOCIATED( A % ILUValues4 ) .OR. &
        ALLOCATED( A % ILUSplit ) ) THEN
      CALL Info('CRS_CopyMatrixPrec','Reusing ILU preconditioner topology',Level=9)
      B % IluRows => A % IluRows
      B % IluCols => A % IluCols
      B % IluDiag => A % IluDiag

      n = A % ILURows( A % NumberOfRows + 1 ) - 1
      ALLOCATE( B % IluValues(n) )
      B % IluValues = 0.0_dp
      Status = .TRUE.
      RETURN
    END IF

    RETURN

    ! This should be still worked on....
    !------------------------------------------------
    IF( ASSOCIATED( A % Ematrix ) ) THEN
      CALL Info('CRS_CopyMatrixPrec','Reusing AMG preconditioner topology',Level=9)
      B % Ematrix => A % Ematrix
    END IF

  END FUNCTION CRS_CopyMatrixPrec

!------------------------------------------------------------------------------
!> Creates CRS matrix of different size but same structure.
!------------------------------------------------------------------------------


  SUBROUTINE CRS_CreateChildMatrix( ParentMat, ParentDofs, ChildMat, Dofs, ColDofs, &
      CreateRhs, NoReuse, Diagonal )

    TYPE(Matrix_t) :: ParentMat
    INTEGER :: ParentDofs
    INTEGER :: Dofs
    TYPE(Matrix_t), POINTER :: ChildMat
    INTEGER, OPTIONAL :: ColDofs
    LOGICAL, OPTIONAL :: CreateRhs
    LOGICAL, OPTIONAL :: NoReuse
    LOGICAL, OPTIONAL :: Diagonal

    INTEGER :: i,j,ii,jj,k,l,m,n,nn,Cdofs,Cmult
    LOGICAL :: ReuseMatrix
    LOGICAL :: IsDiagonal

    IF( PRESENT( ColDofs ) ) THEN
      CDofs = ColDofs
    ELSE
      CDofs = Dofs
    END IF

    IF( PRESENT( Diagonal ) ) THEN
      IsDiagonal = Diagonal
    ELSE
      IsDiagonal = .FALSE.
    END IF

    ReuseMatrix = ( Dofs == ParentDofs .AND. CDofs == ParentDofs )
    IF( PRESENT( NoReuse ) ) THEN
      IF( NoReuse ) ReuseMatrix = .FALSE.
    END IF


    IF( ReuseMatrix ) THEN
      CALL Info('CRS_CreateChildMatrix','Reusing initial matrix topology',Level=8)

      ChildMat % Cols => ParentMat % Cols
      ChildMat % Rows => ParentMat % Rows
      ChildMat % Diag => ParentMat % Diag

      ChildMat % NumberOfRows = ParentMat % NumberOfRows

      m = SIZE( ParentMat % Values )
      ALLOCATE( ChildMat % Values(m) )
      ChildMat % Values = 0.0_dp

    ELSE IF( Dofs == ParentDofs .AND. Cdofs == ParentDofs ) THEN
      CALL Info('CRS_CreateChildMatrix','Copying initial matrix topology',Level=8)

      ALLOCATE( ChildMat % Cols( SIZE(ParentMat % Cols) ) )
      ALLOCATE( ChildMat % Rows( SIZE(ParentMat % Rows) ) )
      ALLOCATE( ChildMat % Diag( SIZE(ParentMat % Diag) ) )

      ChildMat % Cols = ParentMat % Cols
      ChildMat % Rows = ParentMat % Rows
      ChildMat % Diag = ParentMat % Diag

      ChildMat % NumberOfRows = ParentMat % NumberOfRows

      m = SIZE( ParentMat % Values )
      ALLOCATE( ChildMat % Values(m) )
      ChildMat % Values = 0.0_dp
    ELSE IF( IsDiagonal ) THEN

      CALL Info('CRS_CreateChildMatrix','Multiplying initial matrix topology for diagonal system',Level=8)

      IF( CDofs /= Dofs ) THEN
        CALL Fatal('CRS_CreateChildMatrix','Diagonal matrix must be square matrix!')
      END IF

      cmult = Dofs / ParentDofs
      IF( cmult <= 1 .OR. Dofs /= cmult * ParentDofs ) THEN
        CALL Fatal('CRS_CreateChildMatrix','Diagonal child matrix must be a multiple of parent matrix!')
      END IF

      ALLOCATE( ChildMat % Cols( SIZE(ParentMat % Cols) * cmult ) )
      ALLOCATE( ChildMat % Rows( (SIZE(ParentMat % Rows)-1) * cmult + 1 ) )

      ChildMat % NumberOfRows = ParentMat % NumberOfRows * cmult

      ii = 0
      jj = 0
      ChildMat % Rows(1) = 1
      DO i=1, ParentMat % NumberOFRows

        DO k=1,cmult

          ii = ii + 1
          DO j=ParentMat % Rows(i), ParentMat % Rows(i+1)-1
            nn = ParentMat % Cols(j)
            jj = jj + 1
            ChildMat % Cols(jj) = cmult*(nn-1) + k
          END DO

          ChildMat % Rows(ii+1) = jj+1
        END DO
      END DO

      ALLOCATE( ChildMat % Values(jj) )
      ChildMat % Values = 0.0_dp

      IF( Dofs == CDofs ) THEN
        ALLOCATE( ChildMat % Diag( SIZE(ParentMat % Diag) * cmult ) )
        DO i=1,ChildMat % NumberOfRows
          DO j=ChildMat % Rows(i), ChildMat % Rows(i+1)-1
            IF (ChildMat % Cols(j) == i) THEN
              ChildMat % Diag(i) = j
              EXIT
            END IF
          END DO
        END DO
      END IF

    ELSE
      CALL Info('CRS_CreateChildMatrix','Multiplying initial matrix topology',Level=8)

      ALLOCATE( ChildMat % Cols( SIZE(ParentMat % Cols) * Dofs * CDofs / ParentDofs**2 ) )
      ALLOCATE( ChildMat % Rows( (SIZE(ParentMat % Rows)-1) * Dofs / ParentDofs + 1 ) )

      ChildMat % NumberOfRows = ParentMat % NumberOfRows * Dofs / ParentDofs

      ii = 0
      jj = 0
      ChildMat % Rows(1) = 1
      DO i=1, ParentMat % NumberOFRows, ParentDOFs
        DO k=1,Dofs
          ii = ii + 1
          DO j=ParentMat % Rows(i), ParentMat % Rows(i+1)-1, ParentDOFs
            nn = (ParentMat % Cols(j)-1) / ParentDofs + 1
            DO l=1,CDofs
              jj = jj + 1
              ChildMat % Cols(jj) = Dofs*(nn-1) + l
            END DO
          END DO
          ChildMat % Rows(ii+1) = jj+1
        END DO
      END DO

      ALLOCATE( ChildMat % Values(jj) )
      ChildMat % Values = 0.0_dp

      IF( Dofs == CDofs ) THEN
        ALLOCATE( ChildMat % Diag( SIZE(ParentMat % Diag) * Dofs / ParentDofs ) )
        DO i=1,ChildMat % NumberOfRows
          DO j=ChildMat % Rows(i), ChildMat % Rows(i+1)-1
            IF (ChildMat % Cols(j) == i) THEN
              ChildMat % Diag(i) = j
              EXIT
            END IF
          END DO
        END DO
      END IF
    END IF

    IF( PRESENT( CreateRhs ) ) THEN
      IF( CreateRhs ) THEN
        ALLOCATE( ChildMat % rhs(ChildMat % NumberOfRows ) )
        ChildMat % rhs = 0.0_dp
      END IF
    END IF

    CALL Info('CRS_CreateChildMatrix','Created matrix with rows: '&
        //I2S( ChildMat % NumberOfRows),Level=10 )


  END SUBROUTINE CRS_CreateChildMatrix



!------------------------------------------------------------------------------
!> Incomplete Cholesky only uses the lower triangle (and the diagonal) of the
!> factor, both in the factorization and in the solves. Replace the ILU pattern
!> of A (n rows) by its lower triangular part, so that the solves need not stream
!> over the unused upper part. Call before the factor values are allocated.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_CompactLowerILUPattern( A, n )
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A
    INTEGER, INTENT(IN) :: n
!------------------------------------------------------------------------------
    INTEGER :: i,k,m,istat
    INTEGER, POINTER :: LRows(:),LCols(:),LDiag(:)
!------------------------------------------------------------------------------
    m = 0
    DO i=1,n
      m = m + A % ILUDiag(i) - A % ILURows(i) + 1
    END DO
    ALLOCATE( LRows(n+1), LCols(m), LDiag(n), STAT=istat )
    IF ( istat /= 0 ) CALL Fatal( 'CRS_CompactLowerILUPattern', 'Memory allocation error.' )

    m = 0
    LRows(1) = 1
    DO i=1,n
      DO k=A % ILURows(i), A % ILUDiag(i)
        m = m + 1
        LCols(m) = A % ILUCols(k)
      END DO
      LDiag(i) = m
      LRows(i+1) = m+1
    END DO

    ! The ILU0 pattern of a real matrix is that of the matrix itself:
    IF ( .NOT. ASSOCIATED( A % ILURows, A % Rows ) ) DEALLOCATE( A % ILURows )
    IF ( .NOT. ASSOCIATED( A % ILUCols, A % Cols ) ) DEALLOCATE( A % ILUCols )
    IF ( .NOT. ASSOCIATED( A % ILUDiag, A % Diag ) ) DEALLOCATE( A % ILUDiag )
    A % ILURows => LRows
    A % ILUCols => LCols
    A % ILUDiag => LDiag

    CALL Info('CRS_CompactLowerILUPattern','Lower triangular pattern for incomplete Cholesky, nonzeros: '&
        //I2S(m),Level=10)
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_CompactLowerILUPattern
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!>    Builds an incomplete (ILU(n)) factorization for a iterative solver
!>    preconditioner. Real matrix version.
!------------------------------------------------------------------------------
  FUNCTION CRS_IncompleteLU(A,ILUn,Params) RESULT(Status)
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A          !< Structure holding input matrix, will also hold the factorization on exit.
    INTEGER, INTENT(IN) :: ILUn  !< Order of fills allowed 0-9
    TYPE(ValueList_t), POINTER, INTENT(in) :: Params !<
    LOGICAL :: Status            !< Whether or not the factorization succeeded.
!------------------------------------------------------------------------------
    LOGICAL :: Warned, Retry, Found, HavePattern, Split
    INTEGER :: i,j,k,l,m,n,p,istat,nb,nd
    INTEGER, POINTER :: Cols(:),Rows(:),Diag(:)
    REAL(KIND=dp), POINTER :: ILUValues(:), Values(:)
    REAL(KIND=dp) :: st, tx, scl, cFactor, r1, r2, r3, r4
    LOGICAL, ALLOCATABLE :: C(:), D(:)
    REAL(KIND=dp), ALLOCATABLE ::  S(:), T(:)
    INTEGER, POINTER :: ILUCols(:),ILURows(:),ILUDiag(:)
    INTEGER, POINTER :: PRows(:),PCols(:),PDiag(:)
    INTEGER, ALLOCATABLE :: Blk(:)
    TYPE(Matrix_t), POINTER :: A1
    CHARACTER(LEN=20) :: str
!------------------------------------------------------------------------------

    IF( A % Cholesky ) THEN
      str = 'IC('//I2S(ILUn)//') (Real)'
    ELSE
      str = 'ILU('//I2S(ILUn)//') (Real)'
    END IF

    CALL Info( 'CRS_IncompleteLU', TRIM(str)//'  Performing Factorization:',Level=6)
    st = CPUTime()

    N = A % NumberOfRows

    ! The pattern of the factors exists if any of the factors do: the split factors, or
    ! the single precision copy, replace the combined ones (see the end of this routine):
    HavePattern = ASSOCIATED(A % ILUValues) .OR. ASSOCIATED(A % ILUValues4) .OR. &
        ALLOCATED(A % ILUSplit)

    ! Factorize directly into separate L and U arrays (see ILUSplit_t), by default.
    ! Not for incomplete Cholesky, whose factor already has only the lower triangle.
    Split = .NOT. A % Cholesky
    IF( ASSOCIATED(Params) .AND. Split ) THEN
      Split = ListGetLogical( Params, 'Linear System ILU Split Factors', Found )
      IF( .NOT. Found ) Split = .TRUE.
    END IF

    ! Any single precision or split copy is stale from here on:
    IF( ASSOCIATED(A % ILUValues4) ) DEALLOCATE(A % ILUValues4)
    IF( ALLOCATED(A % ILUSplit) ) DEALLOCATE(A % ILUSplit)

    IF(N == 0) THEN
       A % ILURows => A % Rows
       A % ILUCols => A % Cols
       A % ILUDiag => A % Diag

       Status = .TRUE.
       RETURN
    END IF

    Diag   => A % Diag
    Rows   => A % Rows
    Cols   => A % Cols
    IF(ASSOCIATED(A % PrecValues)) THEN
      Values => A % PrecValues
    ELSE
      Values => A % Values
    END IF

    IF ( .NOT. HavePattern ) THEN

       ! Optionally drop the couplings between contiguous row blocks, making the
       ! factors block diagonal, so that the triangular solves of the blocks can be
       ! done in parallel (block Jacobi within the partition):
       ! --------------------------------------------------------------------------
       IF( ALLOCATED(A % ILUBlocks) ) DEALLOCATE(A % ILUBlocks)
       nb = 1
       IF( ASSOCIATED(Params) ) THEN
         nb = ListGetInteger( Params, 'Linear System ILU Blocks', Found )
         IF( .NOT. Found ) nb = 1
       END IF
       nd = 1
       IF( A % ndeg > 1 ) THEN
         IF( MODULO(n, A % ndeg) == 0 ) nd = A % ndeg
       END IF
       nb = MAX( 1, MIN( nb, n/nd ) )

       IF( nb > 1 ) THEN
         ! Block boundaries, aligned with the (ndeg x ndeg) node blocks:
         ALLOCATE( A % ILUBlocks(nb+1), Blk(n) )
         DO k=1,nb
           A % ILUBlocks(k) = 1 + nd * INT( (INT(k-1,8)*(n/nd)) / nb )
         END DO
         A % ILUBlocks(nb+1) = n+1
         DO k=1,nb
           Blk(A % ILUBlocks(k):A % ILUBlocks(k+1)-1) = k
         END DO

         m = 0
         DO i=1,n
           DO k=Rows(i),Rows(i+1)-1
             IF( Blk(Cols(k)) == Blk(i) ) m = m + 1
           END DO
         END DO
         ALLOCATE( PRows(n+1), PCols(m), PDiag(n) )
         m = 0
         PRows(1) = 1
         DO i=1,n
           DO k=Rows(i),Rows(i+1)-1
             IF( Blk(Cols(k)) == Blk(i) ) THEN
               m = m + 1
               PCols(m) = Cols(k)
               IF( Cols(k) == i ) PDiag(i) = m
             END IF
           END DO
           PRows(i+1) = m+1
         END DO
         DEALLOCATE( Blk )
         CALL Info('CRS_IncompleteLU','Block diagonal factors with blocks: '//I2S(nb)// &
             ', kept nonzeros: '//I2S(m)//' of '//I2S(Rows(n+1)-1),Level=6)
       END IF

       IF ( ILUn == 0 ) THEN
         IF( nb > 1 ) THEN
           A % ILURows => PRows
           A % ILUCols => PCols
           A % ILUDiag => PDiag
         ELSE
           A % ILURows => A % Rows
           A % ILUCols => A % Cols
           A % ILUDiag => A % Diag
         END IF
       ELSE
          IF( nb > 1 ) THEN
            ALLOCATE( A1 )
            A1 % Rows => PRows
            A1 % Cols => PCols
            A1 % Diag => PDiag
            CALL InitializeILU1( A1,n )
            A % ILURows => A1 % ILURows
            A % ILUCols => A1 % ILUCols
            A % ILUDiag => A1 % ILUDiag
            DEALLOCATE( PRows, PCols, PDiag, A1 )
          ELSE
            CALL InitializeILU1( A,n )
          END IF

          IF ( ILUn > 1 ) THEN
             ALLOCATE( A1 )

             DO i=1,ILUn-1
                CALL Info('CRS_IncompleLU','Recursive round: '//I2S(i),Level=7)

                A1 % Cols => A % ILUCols
                A1 % Rows => A % ILURows
                A1 % Diag => A % ILUDiag

                CALL InitializeILU1( A1,n )

                A % ILUCols => A1 % ILUCols
                A % ILURows => A1 % ILURows
                A % ILUDiag => A1 % ILUDiag

                DEALLOCATE( A1 % Cols, A1 % Rows, A1 % Diag )
             END DO

             DEALLOCATE(A1)
          END IF
       END IF

       ! Incomplete Cholesky only uses the lower triangle (and the diagonal) of
       ! the factor, both in the factorization and in the solves. Compact the
       ! pattern so that the solves need not stream over the unused upper part:
       ! ------------------------------------------------------------------------
       IF ( A % Cholesky ) CALL CRS_CompactLowerILUPattern( A, n )

       IF ( .NOT. Split ) THEN
         m = A % ILURows(N+1)-1
         ALLOCATE( A % ILUValues(A % ILURows(N+1)-1), STAT=istat )

         IF ( istat /= 0 ) THEN
           CALL Fatal( 'CRS_IncompleteLU', 'Memory allocation error.' )
         ELSE
           CALL Info('CRS_IncompleteLU','Allocated LU matrix of size: '//i2s(m),Level=10 )
         END IF
       END IF
    ELSE IF ( .NOT. ASSOCIATED(A % ILUValues) .AND. .NOT. Split ) THEN
       ! The pattern is kept, but the values went with earlier split factors:
       ALLOCATE( A % ILUValues(A % ILURows(N+1)-1), STAT=istat )
       IF ( istat /= 0 ) CALL Fatal( 'CRS_IncompleteLU', 'Memory allocation error.' )
    END IF

    ! Combined factors from an earlier factorization without splitting:
    IF ( Split .AND. ASSOCIATED(A % ILUValues) ) DEALLOCATE( A % ILUValues )

    ILURows   => A % ILURows
    ILUCols   => A % ILUCols
    ILUDiag   => A % ILUDiag
    ILUValues => A % ILUValues
!
!   Allocate space for storing one full row:
!   ----------------------------------------
    ALLOCATE( C(n), S(n) )
    C = .FALSE.
    S =  0.0d0

    IF ( A % Cholesky ) THEN
      CALL Info('CRS_IncompleteLU','Performing incomplete Cholesky',Level=12)

      ALLOCATE( T(n) )

      Retry = ListGetLogical( Params, 'Linear System Cholesky Retry', Found )
      IF( Retry ) THEN
        cFactor = ListGetCReal( Params, 'Linear System Cholesky Factor', Found )
        cFactor = cFactor + 1._dp
      END IF

      Scl = 1._dp

1     CONTINUE

     T =  0._dp
     !
     ! The factorization row by row:
     ! -----------------------------
     Warned = .FALSE.
     DO i=1,n

       ! Convert current row to full form for speed,
       ! only flagging the nonzero entries:
       ! -------------------------------------------
       DO k=Rows(i), Diag(i)
         j = Cols(k)
         T(j) = Values(k)
       END DO

       DO k=ILURows(i), ILUDiag(i)
         j = ILUCols(k)
         C(j) = .TRUE.
         S(j) = ILUValues(k)
       END DO

       ! This is the factorization part for the current row:
       ! ---------------------------------------------------
       S(i) = Scl * T(i)
       DO m=ILURows(i),ILUDiag(i)-1
         j = ILUCols(m)
         r1 = T(j); r2 = 0.0_dp; r3 = 0.0_dp; r4 = 0.0_dp
         p = ILUDiag(j) - ILURows(j)
!DIR$ IVDEP
         DO l = ILURows(j),ILURows(j)+4*(p/4)-1,4
           r1 = r1 - S(ILUCols(l))   * ILUValues(l)
           r2 = r2 - S(ILUCols(l+1)) * ILUValues(l+1)
           r3 = r3 - S(ILUCols(l+2)) * ILUValues(l+2)
           r4 = r4 - S(ILUCols(l+3)) * ILUValues(l+3)
         END DO
         DO l = ILURows(j)+4*(p/4),ILUDiag(j)-1
           r1 = r1 - S(ILUCols(l)) * ILUValues(l)
         END DO
         S(j) = (r1 + r2 + r3 + r4) * ILUValues(ILUDiag(j))
         S(i) = S(i) - S(j)**2
       END DO

       IF ( S(i) <= AEPS ) THEN
         S(i) = 1._dp
         IF ( .NOT. Warned )  THEN
           CALL Warn( 'Cholesky factorization:', &
               'Negative diagonal: not pos.def. or badly conditioned matrix' )
           Warned = .TRUE.
         END IF
         IF ( Retry ) THEN
           Scl = Scl * cFactor
           WRITE(Message, *) Scl
           CALL Warn( 'Cholesky factorization:', &
                  'Retry using diagonal scaling:'//TRIM(Message) )
           GOTO 1
         END IF
       ELSE
         S(i) = 1._dp / SQRT(S(i))
       END IF

       ! Convert the row back to  CRS format:
       ! ------------------------------------
       DO k=Rows(i), Diag(i)
         j = Cols(k)
         T(j) = 0._dp
       END DO

       DO k=ILURows(i), ILUDiag(i)
         j = ILUCols(k)
         ILUValues(k) = S(j)
         S(j) =  0._dp
         C(j) = .FALSE.
       END DO
     END DO

    ELSE IF ( Split ) THEN
      CALL Info('CRS_IncompleteLU','Performing incomplete LU into split factors',Level=12)
      CALL SplitILUPattern()
      CALL SplitILUFactorize( A % ILUSplit % LPtr, A % ILUSplit % LCols, A % ILUSplit % LVals, &
          A % ILUSplit % UPtr, A % ILUSplit % UCols, A % ILUSplit % UVals )
    ELSE
      CALL Info('CRS_IncompleteLU','Performing incomplete LU',Level=12)

     ! The factorization row by row:
     ! -----------------------------
     DO i=1,N

       ! Convert current row to full form for speed,
       ! only flagging the nonzero entries:
       ! -------------------------------------------
       DO k=Rows(i), Rows(i+1)-1
          S(Cols(k)) = Values(k)
       END DO

       DO k = ILURows(i), ILURows(i+1)-1
          C(ILUCols(k)) = .TRUE.
       END DO
!
!      This is the factorization part for the current row:
!      ---------------------------------------------------
       DO m=ILURows(i),ILUDiag(i)-1
         k = ILUCols(m)
         IF ( S(k) == 0._dp ) CYCLE

         IF ( ABS(ILUValues(ILUDiag(k))) > AEPS ) &
           S(k) = S(k) / ILUValues(ILUDiag(k))

!DIR$ IVDEP
         DO l = ILUDiag(k)+1, ILURows(k+1)-1
           j = ILUCols(l)
           IF ( C(j) ) THEN
             S(j) = S(j) - S(k) * ILUValues(l)
           END IF
         END DO
       END DO


!
!      Convert the row back to  CRS format:
!      ------------------------------------
       DO k=ILURows(i), ILURows(i+1)-1
         IF ( C(ILUCols(k)) ) THEN
           ILUValues(k)  = S(ILUCols(k))
           S(ILUCols(k)) =  0.0d0
           C(ILUCols(k)) = .FALSE.
         END IF
       END DO

       ! Entries of A outside the ILU pattern (block diagonal factors, or BILU
       ! refactorization reading the full rows of A) must not leak to later rows:
       DO k=Rows(i), Rows(i+1)-1
         S(Cols(k)) = 0.0d0
       END DO
     END DO

     ! Prescale the diagonal for the LU solve:
     ! ---------------------------------------
     DO i=1,N
       IF ( ABS(ILUValues(ILUDiag(i))) < AEPS ) THEN
         ILUValues(ILUDiag(i)) = 1.0d0
       ELSE
         ILUValues(ILUDiag(i)) = 1.0d0 / ILUValues(ILUDiag(i))
       END IF
     END DO
    END IF


!------------------------------------------------------------------------------
    IF( InfoActive(20) .AND. .NOT. Split ) THEN
      PRINT *,'ILU range:',MINVAL(ILUValues),MAXVAL(ILUValues),&
          SUM(ILUValues)/SIZE(ILUValues),SUM(ABS(ILUValues))/SIZE(ILUValues)
    END IF

    WRITE(Message,'(a,a,i9)') TRIM(str), ', NOF nonzeros: ',ILURows(n+1)
    CALL Info( 'CRS_IncompleteLU', Message, Level=6 )

    WRITE(Message,'(a,a,i9)') TRIM(str), ', filling (%) : ', &
         FLOOR(ILURows(n+1)*(100.0d0/Rows(n+1)))
    CALL Info( 'CRS_IncompleteLU', Message, Level=6 )

    WRITE(Message,'(a,a,F8.2)') TRIM(str), ', Factorization time (s): ', CPUTime()-st
    CALL Info( 'CRS_IncompleteLU', Message, Level=6 )

    ! The triangular solves are memory bound: optionally keep a single precision
    ! copy of the factors for them (the vectors and sums stay double precision).
    IF( ASSOCIATED(Params) .AND. Split ) THEN
      IF( ListGetLogical( Params, 'Linear System ILU Single Precision', Found ) ) THEN
        ASSOCIATE( SF => A % ILUSplit )
          ALLOCATE( SF % LVals4(SIZE(SF % LVals)), SF % UVals4(SIZE(SF % UVals)), STAT=istat )
          IF ( istat /= 0 ) CALL Fatal( 'CRS_IncompleteLU', 'Memory allocation error.' )
          SF % LVals4 = REAL( SF % LVals, KIND=4 )
          SF % UVals4 = REAL( SF % UVals, KIND=4 )
          DEALLOCATE( SF % LVals, SF % UVals )
        END ASSOCIATE
        CALL Info('CRS_IncompleteLU','Using single precision factors in the solve',Level=10)
      END IF
    ELSE IF( ASSOCIATED(Params) ) THEN
      IF( ListGetLogical( Params, 'Linear System ILU Single Precision', Found ) ) THEN
        m = ILURows(n+1)-1
        ALLOCATE( A % ILUValues4(m), STAT=istat )
        IF ( istat /= 0 ) CALL Fatal( 'CRS_IncompleteLU', 'Memory allocation error.' )
        !$OMP PARALLEL DO
        DO i=1,m
          A % ILUValues4(i) = REAL(ILUValues(i),KIND=4)
        END DO
        !$OMP END PARALLEL DO
        ! Only the single precision factors are used from here on. The pattern (ILURows,
        ! ILUCols, ILUDiag) is kept for refactorizations.
        DEALLOCATE( A % ILUValues )
        CALL Info('CRS_IncompleteLU','Using single precision factors in the solve',Level=10)
      END IF
    END IF

    Status = .TRUE.
!------------------------------------------------------------------------------

  CONTAINS

!------------------------------------------------------------------------------
!> Allocate A % ILUSplit for the pattern ILURows, ILUCols, ILUDiag, see ILUSplit_t.
!> The values are double precision for the factorization.
!------------------------------------------------------------------------------
    SUBROUTINE SplitILUPattern()
!------------------------------------------------------------------------------
      INTEGER :: nl, nu, jl, ju
!------------------------------------------------------------------------------
      ALLOCATE( A % ILUSplit )
      ASSOCIATE( SF => A % ILUSplit )

      ALLOCATE( SF % LPtr(n+1), SF % UPtr(n+1), STAT=istat )
      IF ( istat /= 0 ) CALL Fatal( 'CRS_IncompleteLU', 'Memory allocation error.' )

      SF % LPtr(1) = 1
      DO i=1,n
        SF % LPtr(i+1) = SF % LPtr(i) + ILUDiag(i) - ILURows(i)
      END DO
      SF % UPtr(n+1) = 1
      DO i=n,1,-1
        SF % UPtr(i) = SF % UPtr(i+1) + ILURows(i+1) - ILUDiag(i)
      END DO
      nl = SF % LPtr(n+1) - 1
      nu = SF % UPtr(1) - 1

      ALLOCATE( SF % LCols(MAX(nl,1)), SF % UCols(nu), &
          SF % LVals(MAX(nl,1)), SF % UVals(nu), STAT=istat )
      IF ( istat /= 0 ) CALL Fatal( 'CRS_IncompleteLU', 'Memory allocation error.' )

      !$OMP PARALLEL DO PRIVATE(j,jl,ju)
      DO i=1,n
        jl = SF % LPtr(i)
        DO j=ILURows(i),ILUDiag(i)-1
          SF % LCols(jl) = ILUCols(j)
          jl = jl + 1
        END DO
        ! The diagonal first, then the strictly upper part:
        ju = SF % UPtr(i+1)
        DO j=ILUDiag(i),ILURows(i+1)-1
          SF % UCols(ju) = ILUCols(j)
          ju = ju + 1
        END DO
      END DO
      !$OMP END PARALLEL DO

      END ASSOCIATE
      CALL Info('CRS_IncompleteLU','Allocated split L and U factors, nonzeros: '//I2S(nl+nu),Level=10)
!------------------------------------------------------------------------------
    END SUBROUTINE SplitILUPattern
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> The incomplete LU factorization of the "Performing incomplete LU" branch, done
!> directly in the split storage (see ILUSplit_t). The arithmetic is the same.
!------------------------------------------------------------------------------
    SUBROUTINE SplitILUFactorize( LPtr, LCols, LVals, UPtr, UCols, UVals )
!------------------------------------------------------------------------------
      INTEGER :: LPtr(:), LCols(:), UPtr(:), UCols(:)
      REAL(KIND=dp) :: LVals(:), UVals(:)
!------------------------------------------------------------------------------
      INTEGER :: dk
!------------------------------------------------------------------------------
      DO i=1,N
        ! Convert current row to full form for speed, only flagging the nonzero entries:
        DO k=Rows(i), Rows(i+1)-1
          S(Cols(k)) = Values(k)
        END DO
        DO k=LPtr(i),LPtr(i+1)-1
          C(LCols(k)) = .TRUE.
        END DO
        DO k=UPtr(i+1),UPtr(i)-1
          C(UCols(k)) = .TRUE.
        END DO

        ! The factorization part for the current row: the strictly upper part of
        ! row k follows its diagonal UVals(UPtr(k+1)).
        DO m=LPtr(i),LPtr(i+1)-1
          k = LCols(m)
          IF ( S(k) == 0._dp ) CYCLE

          dk = UPtr(k+1)
          IF ( ABS(UVals(dk)) > AEPS ) S(k) = S(k) / UVals(dk)

!DIR$ IVDEP
          DO l=dk+1,UPtr(k)-1
            j = UCols(l)
            IF ( C(j) ) THEN
              S(j) = S(j) - S(k) * UVals(l)
            END IF
          END DO
        END DO

        ! Convert the row back to the split format:
        DO k=LPtr(i),LPtr(i+1)-1
          j = LCols(k)
          LVals(k) = S(j)
          S(j) = 0.0_dp
          C(j) = .FALSE.
        END DO
        DO k=UPtr(i+1),UPtr(i)-1
          j = UCols(k)
          UVals(k) = S(j)
          S(j) = 0.0_dp
          C(j) = .FALSE.
        END DO

        ! Entries of A outside the ILU pattern (block diagonal factors, or BILU
        ! refactorization reading the full rows of A) must not leak to later rows:
        DO k=Rows(i), Rows(i+1)-1
          S(Cols(k)) = 0.0_dp
        END DO
      END DO

      ! Prescale the diagonal for the LU solve:
      DO i=1,N
        dk = UPtr(i+1)
        IF ( ABS(UVals(dk)) < AEPS ) THEN
          UVals(dk) = 1.0_dp
        ELSE
          UVals(dk) = 1.0_dp / UVals(dk)
        END IF
      END DO
!------------------------------------------------------------------------------
    END SUBROUTINE SplitILUFactorize
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
    SUBROUTINE InitializeILU1( A, n )
!------------------------------------------------------------------------------
      TYPE(Matrix_t) :: A
      INTEGER :: n
      INTEGER :: i,j,k,l,istat,RowMin,RowMax,Nonzeros
      INTEGER :: C(n)
      INTEGER, POINTER :: Cols(:),Rows(:),Diag(:), &
           ILUCols(:),ILURows(:),ILUDiag(:)
!------------------------------------------------------------------------------

      Diag => A % Diag
      Rows => A % Rows
      Cols => A % Cols

      ALLOCATE( A % ILURows(N+1),A % ILUDiag(N),STAT=istat )
      IF ( istat /= 0 ) THEN
         CALL Fatal( 'CRS_IncompleteLU', 'Memory allocation error.' )
      END IF

      ILURows => A % ILURows
      ILUDiag => A % ILUDiag
!
!     Count fills, row by row:
!     ------------------------
      NonZeros = Rows(N+1) - 1

      C = 0
      DO i=1,n
         DO k=Rows(i), Rows(i+1)-1
            C(Cols(k)) = 1
         END DO

         DO k = Cols(Rows(i)), i-1
            IF ( C(k) /= 0 ) THEN
               DO l=Diag(k)+1, Rows(k+1)-1
                  j = Cols(l)
                  IF ( C(j) == 0 ) THEN
                    Nonzeros = Nonzeros + 1

                    IF( Nonzeros == HUGE( NonZeros ) ) THEN
                      CALL Error('CRS_IncompleteLU','Number of nonzeros larger than HUGE(Integer)')
                      CALL Fatal('CRS_IncompleteLU','Try some cheaper preconditioner!')
                    END IF

                  END IF
               END DO
            END IF
         END DO

         DO k = Rows(i), Rows(i+1)-1
            C(Cols(k)) = 0
         END DO
      END DO

      CALL Info('CRS_IncompleteLU','Number of nonzeros: '//I2S(NonZeros),Level=12)

!------------------------------------------------------------------------------

      ALLOCATE( A % ILUCols(Nonzeros),STAT=istat )
      IF ( istat /= 0 ) THEN
         CALL Fatal( 'CRS_IncompleteLU', 'Memory allocation error.' )
      END IF
      ILUCols => A % ILUCols

!------------------------------------------------------------------------------

!
!     Update row nonzero structures:
!     ------------------------------
      C = 0
      ILURows(1) = 1
      DO i=1,n
         DO k=Rows(i), Rows(i+1)-1
            C(Cols(k)) = 1
         END DO

         RowMin = Cols(Rows(i))
         RowMax = Cols(Rows(i+1)-1)

         DO k=RowMin, i-1
            IF ( C(k) == 1 ) THEN
               DO l=Diag(k)+1,Rows(k+1)-1
                  j = Cols(l)
                  IF ( C(j) == 0 ) THEN
                     C(j) = 2
                     RowMax = MAX( RowMax, j )
                  END IF
               END DO
            END IF
         END DO

         j = ILURows(i) - 1
         DO k = RowMin, RowMax
            IF ( C(k) > 0 ) THEN
               j = j + 1
               C(k) = 0
               ILUCols(j) = k
               IF ( k == i ) ILUDiag(i) = j
            END IF
         END DO
         ILURows(i+1) = j + 1
      END DO

      CALL Info('CRS_IncompleteLU','Updated nonzero elements',Level=20)

!------------------------------------------------------------------------------
    END SUBROUTINE InitializeILU1
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
  END FUNCTION CRS_IncompleteLU
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!>    Builds an incomplete (ILU(n)) factorization for an iterative solver
!>    preconditioner. Complex matrix version.
!------------------------------------------------------------------------------
  FUNCTION CRS_ComplexIncompleteLU(A,ILUn,Params) RESULT(Status)
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A  !< Structure holding input matrix, will also hold the factorization on exit.
    INTEGER, INTENT(IN) :: ILUn   !< Order of fills allowed 0-9
    TYPE(ValueList_t), POINTER, OPTIONAL, INTENT(IN) :: Params !< Solver parameters
    LOGICAL :: Status  !< Whether or not the factorization succeeded.
!------------------------------------------------------------------------------
    INTEGER :: i,j,k,l,m,n,p,istat
    LOGICAL :: SinglePrec, Found, HavePattern, Split
    INTEGER, POINTER :: Cols(:),Rows(:),Diag(:)
    REAL(KIND=dp), POINTER ::  Values(:)
    ! Scattering a row of A into the dense work row is the only place the
    ! factorization touches A itself; everything below it already works on the
    ! compact complex factors. Read the block view of A where one exists, which
    ! is a contiguous walk over one COMPLEX per block rather than a strided one
    ! over a fourfold redundant real array. The scalar path stays as the
    ! fallback: the view is optional and the preconditioner cannot depend on it.
    LOGICAL :: UseBlock
    INTEGER, POINTER :: BCols(:),BRows(:)
    COMPLEX(KIND=dp), POINTER :: CValues(:)
    COMPLEX(KIND=dp), POINTER :: ILUValues(:)
    INTEGER, POINTER :: ILUCols(:),ILURows(:),ILUDiag(:)
    TYPE(Matrix_t), POINTER :: A1
    REAL(KIND=dp) :: st
    COMPLEX(KIND=dp) :: r1, r2, r3, r4
    LOGICAL, ALLOCATABLE :: C(:)
    COMPLEX(KIND=dp), ALLOCATABLE :: S(:), T(:)
    CHARACTER(LEN=20) :: str
!------------------------------------------------------------------------------

    IF( A % Cholesky ) THEN
      str = 'IC('//I2S(ILUn)//') (Complex)'
    ELSE
      str = 'ILU('//I2S(ILUn)//') (Complex)'
    END IF

    CALL Info( 'CRS_ComplexIncompleteLU', TRIM(str)//'  Performing Factorization:',Level=6)
    st = CPUTime()

    N = A % NumberOfRows

    ! The pattern of the factors exists if any of the factors do: the split factors, or
    ! the single precision copy, replace the combined ones (see the end of this routine):
    HavePattern = ASSOCIATED(A % CILUValues) .OR. ASSOCIATED(A % CILUValues4) .OR. &
        ALLOCATED(A % ILUSplit)

    ! Factorize directly into separate L and U arrays (see ILUSplit_t), by default.
    ! Not for incomplete Cholesky, whose factor already has only the lower triangle.
    Split = .NOT. A % Cholesky
    IF( Split .AND. PRESENT(Params) ) THEN
      IF( ASSOCIATED(Params) ) THEN
        Split = ListGetLogical( Params, 'Linear System ILU Split Factors', Found )
        IF( .NOT. Found ) Split = .TRUE.
      END IF
    END IF

    ! Any single precision or split copy is stale from here on:
    IF( ASSOCIATED(A % CILUValues4) ) DEALLOCATE(A % CILUValues4)
    IF( ALLOCATED(A % ILUSplit) ) DEALLOCATE(A % ILUSplit)

    Diag   => A % Diag
    Rows   => A % Rows
    Cols   => A % Cols
    IF(ASSOCIATED(A % PrecValues)) THEN
      CALL Info( 'CRS_ComplexIncompleteLU', 'Factorizing PrecValues', Level=20 )
      Values => A % PrecValues
    ELSE
      CALL Info( 'CRS_ComplexIncompleteLU', 'Factorizing the primary matrix', Level=20 )
      Values => A % Values
    END IF

    ! Read the rows from whichever view mirrors the array being factorized. The
    ! two share BRows and BCols; only the coefficients differ.
    UseBlock = ASSOCIATED( A % BCols )
    IF( UseBlock ) THEN
      IF( ASSOCIATED( A % PrecValues ) ) THEN
        UseBlock = ASSOCIATED( A % CPrecValues )
        IF( UseBlock ) CValues => A % CPrecValues
      ELSE
        UseBlock = ASSOCIATED( A % CValues )
        IF( UseBlock ) CValues => A % CValues
      END IF
    END IF
    IF( UseBlock ) THEN
      BRows   => A % BRows
      BCols   => A % BCols
      CALL Info( 'CRS_ComplexIncompleteLU', 'Reading rows from the block view', Level=20 )
    END IF

    IF ( .NOT. HavePattern ) THEN

       ALLOCATE( A1 )
       A1 % NumberOfRows = N / 2

       ALLOCATE( A1 % Rows(n/2+1) )
       ALLOCATE( A1 % Diag(n/2) )
       ALLOCATE( A1 % Cols(SIZE(A % Cols) / 4) )

       A1 % Rows(1) = 1
       k = 0
       DO i=1,n,2
          DO j=A % Rows(i),A % Rows(i+1)-1,2
             k = k + 1
             A1 % Cols(k) = (A % Cols(j)+1) / 2
             IF ( A % Cols(j) == i ) A1 % Diag((i+1)/2) = k
          END DO
          A1 % Rows((i+1)/2+1) = k+1
       END DO

       IF ( ILUn == 0 ) THEN
          A % ILUCols => A1 % Cols
          A % ILURows => A1 % Rows
          A % ILUDiag => A1 % Diag
       ELSE
          CALL InitializeComplexILU1( A1, n/2 )

          A % ILUCols => A1 % ILUCols
          A % ILURows => A1 % ILURows
          A % ILUDiag => A1 % ILUDiag

          DEALLOCATE( A1 % Cols,A1 % Rows,A1 % Diag )
       END IF

       DEALLOCATE( A1 )

       IF ( ILUn > 1 ) THEN
          ALLOCATE( A1 )
          A1 % NumberOfRows = N / 2

          DO i=1,ILUn-1
             A1 % Cols => A % ILUCols
             A1 % Rows => A % ILURows
             A1 % Diag => A % ILUDiag

             CALL InitializeComplexILU1( A1, n/2 )

             A % ILUCols => A1 % ILUCols
             A % ILURows => A1 % ILURows
             A % ILUDiag => A1 % ILUDiag

             DEALLOCATE( A1 % Cols,A1 % Rows,A1 % Diag )
          END DO

          DEALLOCATE(A1)
       END IF

       ! Incomplete Cholesky only needs the lower triangle of the factor:
       IF ( A % Cholesky ) CALL CRS_CompactLowerILUPattern( A, n/2 )

       IF ( .NOT. Split ) THEN
         ALLOCATE( A % CILUValues(A % ILURows(N/2+1)),STAT=istat )

         IF ( istat /= 0 ) THEN
            CALL Fatal( 'CRS_ComplexIncompleteLU', 'Memory allocation error.' )
         END IF
       END IF
    ELSE IF ( .NOT. ASSOCIATED(A % CILUValues) .AND. .NOT. Split ) THEN
       ! The pattern is kept, but the values went with earlier split or single factors:
       ALLOCATE( A % CILUValues(A % ILURows(N/2+1)), STAT=istat )
       IF ( istat /= 0 ) CALL Fatal( 'CRS_ComplexIncompleteLU', 'Memory allocation error.' )
    END IF

    ! Combined factors from an earlier factorization without splitting:
    IF ( Split .AND. ASSOCIATED(A % CILUValues) ) DEALLOCATE( A % CILUValues )

    ILURows   => A % ILURows
    ILUCols   => A % ILUCols
    ILUDiag   => A % ILUDiag
    ILUValues => A % CILUValues

!
!   Allocate space for storing one full row:
!   ----------------------------------------
    ALLOCATE( C(n/2), S(n/2) )
    C = .FALSE.
    S =  0.0d0

    IF ( A % Cholesky ) THEN
      ALLOCATE( T(n/2) )
      T =  0.0d0
     !
     ! The factorization row by row:
     ! -----------------------------
     DO i=1,N/2

       ! Convert current row to full form for speed,
       ! only flagging the nonzero entries:
       ! -------------------------------------------
       IF( UseBlock ) THEN
          DO k = BRows(i), BRows(i+1)-1
             T(BCols(k)) = CValues(k)
          END DO
       ELSE
          DO k = Rows(2*i-1), Rows(2*i)-1,2
             T((Cols(k)+1)/2) = CMPLX( Values(k), -Values(k+1), KIND=dp )
          END DO
       END IF

       DO j=ILURows(i), ILUDiag(i)
          C(ILUCols(j)) = .TRUE.
          S(ILUCols(j)) = ILUValues(j)
       END DO

       ! This is the factorization part for the current row:
       ! ---------------------------------------------------
       S(i) = T(i)
       DO m=ILURows(i),ILUDiag(i)-1
         j = ILUCols(m)
         r1 = T(j); r2 = (0.0_dp,0.0_dp); r3 = (0.0_dp,0.0_dp); r4 = (0.0_dp,0.0_dp)
         p = ILUDiag(j) - ILURows(j)
!DIR$ IVDEP
         DO l = ILURows(j),ILURows(j)+4*(p/4)-1,4
           r1 = r1 - S(ILUCols(l))   * CONJG(ILUValues(l))
           r2 = r2 - S(ILUCols(l+1)) * CONJG(ILUValues(l+1))
           r3 = r3 - S(ILUCols(l+2)) * CONJG(ILUValues(l+2))
           r4 = r4 - S(ILUCols(l+3)) * CONJG(ILUValues(l+3))
         END DO
         DO l = ILURows(j)+4*(p/4),ILUDiag(j)-1
           r1 = r1 - S(ILUCols(l)) * CONJG(ILUValues(l))
         END DO
         S(j) = (r1 + r2 + r3 + r4) * ILUValues(ILUDiag(j))
         S(i) = S(i) - S(j)*CONJG(S(j))
       END DO

       S(i) = 1._dp / SQRT(S(i))

       ! Convert the row back to  CRS format:
       ! ------------------------------------
       IF( UseBlock ) THEN
         DO k = BRows(i), BRows(i+1)-1
           T(BCols(k)) =  0._dp
         END DO
       ELSE
         DO k = Rows(2*i-1), Rows(2*i)-1,2
           T((Cols(k)+1)/2) =  0._dp
         END DO
       END IF

       DO k=ILURows(i), ILUDiag(i)
         ILUValues(k)  = S(ILUCols(k))
         S(ILUCols(k)) =  0._dp
         C(ILUCols(k)) = .FALSE.
       END DO
     END DO

    ELSE IF ( Split ) THEN
      CALL Info('CRS_ComplexIncompleteLU','Performing incomplete LU into split factors',Level=12)
      CALL ComplexSplitILUPattern()
      CALL ComplexSplitILUFactorize( A % ILUSplit % LPtr, A % ILUSplit % LCols, A % ILUSplit % CLVals, &
          A % ILUSplit % UPtr, A % ILUSplit % UCols, A % ILUSplit % CUVals )
    ELSE

     ! The factorization row by row:
     ! -----------------------------
     DO i=1,N/2

       ! Convert the current row to full form for speed,
       ! only flagging the nonzero entries:
       ! -----------------------------------------------
       DO k = ILURows(i), ILURows(i+1)-1
         C(ILUCols(k)) = .TRUE.
       END DO

       IF( UseBlock ) THEN
         DO k = BRows(i), BRows(i+1)-1
           S(BCols(k)) = CValues(k)
         END DO
       ELSE
         DO k = Rows(2*i-1), Rows(2*i)-1,2
           S((Cols(k)+1)/2) = CMPLX( Values(k), -Values(k+1), KIND=dp )
         END DO
       END IF

       ! This is the factorization part for the current row:
       ! ---------------------------------------------------
       DO m=ILURows(i),ILUDiag(i)-1
         k = ILUCols(m)
         IF ( S(k) == 0._dp ) CYCLE

         IF ( ABS(ILUValues(ILUDiag(k))) > AEPS ) &
           S(k) = S(k) / ILUValues(ILUDiag(k))

!DIR$ IVDEP
         DO l = ILUDiag(k)+1, ILURows(k+1)-1
           j = ILUCols(l)
           IF ( C(j) ) THEN
             S(j) = S(j) - S(k) * ILUValues(l)
           END IF
         END DO
       END DO

       ! Convert the row back to  CRS format:
       ! ------------------------------------
       DO k=ILURows(i), ILURows(i+1)-1
         ILUValues(k)  = S(ILUCols(k))
         S(ILUCols(k)) =  0._dp
         C(ILUCols(k)) = .FALSE.
       END DO
     END DO

     ! Prescale the diagonal for the LU solve:
     ! ---------------------------------------
     DO i=1,n/2
       IF ( ABS(ILUValues(ILUDiag(i))) < AEPS ) THEN
         ILUValues(ILUDiag(i)) = 1._dp
       ELSE
         ILUValues(ILUDiag(i)) = 1._dp / ILUValues(ILUDiag(i))
       END IF
     END DO
    END IF

!------------------------------------------------------------------------------

    WRITE(Message,'(a,a,i9)') TRIM(str), ', NOF nonzeros: ',ILURows(n/2+1)
    CALL Info( 'CRS_ComplexIncompleteLU', Message, Level=6 )

    WRITE(Message,'(a,a,i9)') TRIM(str), ', filling (%) : ', &
         FLOOR(ILURows(n/2+1)*(400.0d0/Rows(n+1)))
    CALL Info( 'CRS_ComplexIncompleteLU', Message, Level=6 )

    WRITE(Message,'(a,a,F8.2)') TRIM(str), ', Factorization ready at (s): ', CPUTime()-st
    CALL Info( 'CRS_ComplexIncompleteLU', Message, Level=6 )

    ! Optionally keep a single precision copy of the factors for the
    ! (memory bound) triangular solves; the arithmetic stays double precision.
    SinglePrec = .FALSE.
    IF( PRESENT(Params) ) THEN
      IF( ASSOCIATED(Params) ) THEN
        SinglePrec = ListGetLogical( Params, 'Linear System ILU Single Precision', Found )
      END IF
    END IF
    IF( SinglePrec .AND. Split ) THEN
      ASSOCIATE( SF => A % ILUSplit )
        ALLOCATE( SF % CLVals4(SIZE(SF % CLVals)), SF % CUVals4(SIZE(SF % CUVals)), STAT=istat )
        IF ( istat /= 0 ) CALL Fatal( 'CRS_ComplexIncompleteLU', 'Memory allocation error.' )
        SF % CLVals4 = CMPLX( SF % CLVals, KIND=4 )
        SF % CUVals4 = CMPLX( SF % CUVals, KIND=4 )
        DEALLOCATE( SF % CLVals, SF % CUVals )
      END ASSOCIATE
      CALL Info('CRS_ComplexIncompleteLU','Using single precision factors in the solve',Level=10)
    ELSE IF( SinglePrec ) THEN
      m = ILURows(n/2+1)-1
      ALLOCATE( A % CILUValues4(m), STAT=istat )
      IF ( istat /= 0 ) CALL Fatal( 'CRS_ComplexIncompleteLU', 'Memory allocation error.' )
      !$OMP PARALLEL DO
      DO i=1,m
        A % CILUValues4(i) = CMPLX(ILUValues(i),KIND=4)
      END DO
      !$OMP END PARALLEL DO
      ! Only the single precision factors are used from here on. The pattern (ILURows,
      ! ILUCols, ILUDiag) is kept for refactorizations.
      DEALLOCATE( A % CILUValues )
      CALL Info('CRS_ComplexIncompleteLU','Using single precision factors in the solve',Level=10)
    END IF

    Status = .TRUE.
!------------------------------------------------------------------------------

  CONTAINS

!------------------------------------------------------------------------------
!> Allocate A % ILUSplit for the pattern ILURows, ILUCols, ILUDiag of the n/2
!> complex rows, see ILUSplit_t. The values are double precision.
!------------------------------------------------------------------------------
    SUBROUTINE ComplexSplitILUPattern()
!------------------------------------------------------------------------------
      INTEGER :: nr, nl, nu, jl, ju
!------------------------------------------------------------------------------
      nr = n/2
      ALLOCATE( A % ILUSplit )
      ASSOCIATE( SF => A % ILUSplit )

      ALLOCATE( SF % LPtr(nr+1), SF % UPtr(nr+1), STAT=istat )
      IF ( istat /= 0 ) CALL Fatal( 'CRS_ComplexIncompleteLU', 'Memory allocation error.' )

      SF % LPtr(1) = 1
      DO i=1,nr
        SF % LPtr(i+1) = SF % LPtr(i) + ILUDiag(i) - ILURows(i)
      END DO
      SF % UPtr(nr+1) = 1
      DO i=nr,1,-1
        SF % UPtr(i) = SF % UPtr(i+1) + ILURows(i+1) - ILUDiag(i)
      END DO
      nl = SF % LPtr(nr+1) - 1
      nu = SF % UPtr(1) - 1

      ALLOCATE( SF % LCols(MAX(nl,1)), SF % UCols(nu), &
          SF % CLVals(MAX(nl,1)), SF % CUVals(nu), STAT=istat )
      IF ( istat /= 0 ) CALL Fatal( 'CRS_ComplexIncompleteLU', 'Memory allocation error.' )

      !$OMP PARALLEL DO PRIVATE(j,jl,ju)
      DO i=1,nr
        jl = SF % LPtr(i)
        DO j=ILURows(i),ILUDiag(i)-1
          SF % LCols(jl) = ILUCols(j)
          jl = jl + 1
        END DO
        ! The diagonal first, then the strictly upper part:
        ju = SF % UPtr(i+1)
        DO j=ILUDiag(i),ILURows(i+1)-1
          SF % UCols(ju) = ILUCols(j)
          ju = ju + 1
        END DO
      END DO
      !$OMP END PARALLEL DO

      END ASSOCIATE
      CALL Info('CRS_ComplexIncompleteLU','Allocated split L and U factors, nonzeros: '//I2S(nl+nu),Level=10)
!------------------------------------------------------------------------------
    END SUBROUTINE ComplexSplitILUPattern
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> The complex incomplete LU factorization done directly in the split storage
!> (see ILUSplit_t). The arithmetic is that of the combined factorization.
!------------------------------------------------------------------------------
    SUBROUTINE ComplexSplitILUFactorize( LPtr, LCols, LVals, UPtr, UCols, UVals )
!------------------------------------------------------------------------------
      INTEGER :: LPtr(:), LCols(:), UPtr(:), UCols(:)
      COMPLEX(KIND=dp) :: LVals(:), UVals(:)
!------------------------------------------------------------------------------
      INTEGER :: dk
!------------------------------------------------------------------------------
      DO i=1,N/2
        ! Convert the current row to full form for speed, only flagging the nonzero entries:
        DO k=LPtr(i),LPtr(i+1)-1
          C(LCols(k)) = .TRUE.
        END DO
        DO k=UPtr(i+1),UPtr(i)-1
          C(UCols(k)) = .TRUE.
        END DO

        IF( UseBlock ) THEN
          DO k = BRows(i), BRows(i+1)-1
            S(BCols(k)) = CValues(k)
          END DO
        ELSE
          DO k = Rows(2*i-1), Rows(2*i)-1,2
            S((Cols(k)+1)/2) = CMPLX( Values(k), -Values(k+1), KIND=dp )
          END DO
        END IF

        ! The factorization part for the current row: the strictly upper part of
        ! row k follows its diagonal UVals(UPtr(k+1)).
        DO m=LPtr(i),LPtr(i+1)-1
          k = LCols(m)
          IF ( S(k) == 0._dp ) CYCLE

          dk = UPtr(k+1)
          IF ( ABS(UVals(dk)) > AEPS ) S(k) = S(k) / UVals(dk)

!DIR$ IVDEP
          DO l=dk+1,UPtr(k)-1
            j = UCols(l)
            IF ( C(j) ) THEN
              S(j) = S(j) - S(k) * UVals(l)
            END IF
          END DO
        END DO

        ! Convert the row back to the split format:
        DO k=LPtr(i),LPtr(i+1)-1
          j = LCols(k)
          LVals(k) = S(j)
          S(j) = 0._dp
          C(j) = .FALSE.
        END DO
        DO k=UPtr(i+1),UPtr(i)-1
          j = UCols(k)
          UVals(k) = S(j)
          S(j) = 0._dp
          C(j) = .FALSE.
        END DO
      END DO

      ! Prescale the diagonal for the LU solve:
      DO i=1,N/2
        dk = UPtr(i+1)
        IF ( ABS(UVals(dk)) < AEPS ) THEN
          UVals(dk) = 1._dp
        ELSE
          UVals(dk) = 1._dp / UVals(dk)
        END IF
      END DO
!------------------------------------------------------------------------------
    END SUBROUTINE ComplexSplitILUFactorize
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
    SUBROUTINE InitializeComplexILU1( A, n )
!------------------------------------------------------------------------------
      TYPE(Matrix_t) :: A
      INTEGER :: n

      INTEGER :: i,j,k,l,istat,RowMin,RowMax,Nonzeros

      INTEGER :: C(n)
      INTEGER, POINTER :: Cols(:),Rows(:),Diag(:), &
           ILUCols(:),ILURows(:),ILUDiag(:)
!------------------------------------------------------------------------------

      Diag => A % Diag
      Rows => A % Rows
      Cols => A % Cols

      ALLOCATE( A % ILURows(N+1),A % ILUDiag(N),STAT=istat )
      IF ( istat /= 0 ) THEN
         CALL Fatal( 'CRS_ComplexIncompleteLU', 'Memory allocation error.' )
      END IF

      ILURows => A % ILURows
      ILUDiag => A % ILUDiag

!
!     Count fills, row by row:
!     ------------------------
      NonZeros = Rows(N+1) - 1
      C = 0
      DO i=1,n
         DO k=Rows(i), Rows(i+1)-1
            C(Cols(k)) = 1
         END DO

         DO k = Cols(Rows(i)), i-1
            IF ( C(k) /= 0 ) THEN
               DO l=Diag(k)+1, Rows(k+1)-1
                  j = Cols(l)
                  IF ( C(j) == 0 ) Nonzeros = Nonzeros + 1
               END DO
            END IF
         END DO

         DO k = Rows(i), Rows(i+1)-1
            C(Cols(k)) = 0
         END DO
      END DO

!------------------------------------------------------------------------------

      ALLOCATE( A % ILUCols(Nonzeros),STAT=istat )
      IF ( istat /= 0 ) THEN
         CALL Fatal( 'CRS_ComplexIncompleteLU', 'Memory allocation error.' )
      END IF
      ILUCols => A % ILUCols

!------------------------------------------------------------------------------

!
!     Update row nonzero structures:
!     ------------------------------
      C = 0
      ILURows(1) = 1
      DO i=1,n
         DO k=Rows(i), Rows(i+1)-1
            C(Cols(k)) = 1
         END DO

         RowMin = Cols(Rows(i))
         RowMax = Cols(Rows(i+1)-1)

         DO k=RowMin, i-1
            IF ( C(k) == 1 ) THEN
               DO l=Diag(k)+1,Rows(k+1)-1
                  j = Cols(l)
                  IF ( C(j) == 0 ) THEN
                     C(j) = 2
                     RowMax = MAX( RowMax, j )
                  END IF
               END DO
            END IF
         END DO

         j = ILURows(i) - 1
         DO k = RowMin, RowMax
            IF ( C(k) > 0 ) THEN
               j = j + 1
               C(k) = 0
               ILUCols(j) = k
               IF ( k == i ) ILUDiag(i) = j
            END IF
         END DO
         ILURows(i+1) = j + 1
      END DO
!------------------------------------------------------------------------------
    END SUBROUTINE InitializeComplexILU1
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
  END FUNCTION CRS_ComplexIncompleteLU
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!>    Builds an incomplete (ILUT) factorization for an iterative solver
!>    preconditioner. Real matrix version.
!------------------------------------------------------------------------------
  FUNCTION CRS_ILUT(A,TOL) RESULT(Status)
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A  !< Structure holding input matrix, will also hold the factorization on exit.
    REAL(KIND=dp), INTENT(IN) :: TOL  !< Drop toleranece: if ILUT(i,j) <= NORM(A(i,:))*TOL the value is dropped.
    LOGICAL :: Status    !< Whether or not the factorization succeeded.
!------------------------------------------------------------------------------
    INTEGER :: n
    REAL(KIND=dp) :: t
!------------------------------------------------------------------------------

    CALL Info( 'CRS_ILUT', 'Performing factorization:', Level=6 )
    t = CPUTime()

    n = A % NumberOfRows

    IF ( ASSOCIATED( A % ILUValues ) ) THEN
       DEALLOCATE( A % ILURows, A % ILUDiag, A % ILUCols, A % ILUValues )
    ELSE IF ( ALLOCATED( A % ILUSplit ) .OR. ASSOCIATED( A % ILUValues4 ) ) THEN
       ! Pattern of split or single precision factors: ILU(0) shares the matrix structure
       IF ( .NOT. ASSOCIATED( A % ILURows, A % Rows ) ) DEALLOCATE( A % ILURows )
       IF ( .NOT. ASSOCIATED( A % ILUCols, A % Cols ) ) DEALLOCATE( A % ILUCols )
       IF ( .NOT. ASSOCIATED( A % ILUDiag, A % Diag ) ) DEALLOCATE( A % ILUDiag )
    END IF
    IF ( ASSOCIATED( A % ILUValues4 ) ) DEALLOCATE( A % ILUValues4 )
    IF( ALLOCATED(A % ILUSplit) ) DEALLOCATE(A % ILUSplit)
    IF ( ALLOCATED( A % ILUBlocks ) ) DEALLOCATE( A % ILUBlocks )
!
!   ... and then to the point:
!   --------------------------
    CALL ComputeILUT( A, n, TOL )
!
    WRITE( Message, * ) 'ILU(T) (Real), NOF nonzeros: ',A % ILURows(N+1)
    CALL Info( 'CRS_ILUT', Message, Level=6 )
    WRITE( Message, * ) 'ILU(T) (Real), filling (%): ', &
         FLOOR(A % ILURows(N+1)*(100.0d0/A % Rows(N+1)))
    CALL Info( 'CRS_ILUT', Message, Level=6 )
    WRITE(Message,'(A,F8.2)') 'ILU(T) (Real), Factorization ready at (s): ', CPUTime()-t
    CALL Info( 'CRS_ILUT', Message, Level=6 )

    Status = .TRUE.
!------------------------------------------------------------------------------

  CONTAINS

!------------------------------------------------------------------------------
    SUBROUTINE ComputeILUT( A,n,TOL )
!------------------------------------------------------------------------------
      REAL(KIND=dp) :: TOL
      INTEGER :: n
      TYPE(Matrix_t) :: A
!------------------------------------------------------------------------------
      INTEGER, PARAMETER :: WORKN = 128
      INTEGER :: i,j,k,l,m,istat, RowMin, RowMax
      REAL(KIND=dp) :: NORMA
      REAL(KIND=dp), POINTER CONTIG :: Values(:), ILUValues(:), CWork(:)
      INTEGER, POINTER CONTIG :: Cols(:), Rows(:), Diag(:), &
           ILUCols(:), ILURows(:), ILUDiag(:), IWork(:)
      LOGICAL :: C(n)
      REAL(KIND=dp) :: S(n), cptime, ttime, t
      REAL(KIND=dp), ALLOCATABLE :: RowNorms(:)
!------------------------------------------------------------------------------

      ttime  = CPUTime()
      cptime = 0.0d0

      Diag => A % Diag
      Rows => A % Rows
      Cols => A % Cols
      IF(ASSOCIATED(A % PrecValues)) THEN
        Values => A % PrecValues
      ELSE
        Values => A % Values
      END IF

      ALLOCATE( A % ILURows(N+1),A % ILUDiag(N),STAT=istat )
      IF ( istat /= 0 ) THEN
         CALL Fatal( 'CRS_ILUT', 'Memory allocation error.' )
      END IF

      ILURows => A % ILURows
      ILUDiag => A % ILUDiag

      ALLOCATE( ILUCols( WORKN*N ),  ILUValues( WORKN*N ), STAT=istat )
      IF ( istat /= 0 ) THEN
         CALL Fatal( 'CRS_ILUT', 'Memory allocation error.' )
      END IF
!     Precompute row norms for drop tolerance (original A, not modified during factorization)
      ALLOCATE( RowNorms(n) )
      !$OMP PARALLEL DO
      DO i=1,n
        RowNorms(i) = NORM2( Values(Rows(i):Rows(i+1)-1) )
      END DO
      !$OMP END PARALLEL DO

!
!     The factorization row by row:
!     -----------------------------
      ILURows(1) = 1
      S =  0.0d0
      C = .FALSE.

      DO i=1,n
!
!        Convert the current row to full form for speed,
!        only flagging the nonzero entries:
!        -----------------------------------------------
         DO k=Rows(i), Rows(i+1) - 1
            C(Cols(k)) = .TRUE.
            S(Cols(k)) = Values(k)
         END DO
!
!        Check bandwidth for speed, bandwidth optimization
!        helps here A LOT, use it!
!        -------------------------------------------------
         RowMin = Cols(Rows(i))
         RowMax = Cols(Rows(i+1)-1)
!
!        Here is the factorization part for the current row:
!        ---------------------------------------------------
         DO k=RowMin,i-1
            IF ( C(k) ) THEN
               IF ( ABS(ILUValues(ILUDiag(k))) > AEPS ) &
                 S(k) = S(k) / ILUValues(ILUDiag(k))

               DO l=ILUDiag(k)+1, ILURows(k+1)-1
                  j = ILUCols(l)
                  IF ( .NOT. C(j) ) THEN
                     C(j) = .TRUE.
                     RowMax = MAX( RowMax,j )
                  END IF
                  S(j) = S(j) - S(k) * ILUValues(l)
               END DO
            END IF
         END DO
!
!        This is the ILUT part, drop element ILU(i,j), if
!        ABS(ILU(i,j)) <= NORM(A(i,:))*TOL:
!        -------------------------------------------------
         NORMA = RowNorms(i)

         j = ILURows(i)-1
         DO k=RowMin, RowMax
            IF ( C(k) ) THEN
               IF ( ABS(S(k)) >= TOL*NORMA .OR. k==i ) THEN
                  j = j + 1
                  ILUCols(j)   = k
                  ILUValues(j) = S(k)
                  IF ( k == i ) ILUDiag(i) = j
               END IF
               S(k) =  0.0d0
               C(k) = .FALSE.
            END IF
         END DO
         ILURows(i+1) = j + 1
!
!        Preparations for the next row:
!        ------------------------------
         IF ( i < N ) THEN
!
!           Check if still enough workspace:
!           --------------------------------
            IF ( SIZE(ILUCols) < ILURows(i+1) + N ) THEN

               t = CPUTime()
!              k = ILURows(i+1) + MIN( WORKN, n-i ) * n
               k = ILURows(i+1) + MIN( 0.75d0*ILURows(i+1), (n-i)*(1.0d0*n) )
               m = ILURows(i+1) - 1
               ALLOCATE( IWork(k), STAT=istat )
               IF ( istat /= 0 ) THEN
                  CALL Fatal( 'CRS_ILUT', 'Memory allocation error.' )
               END IF
               IWork(1:m) = ILUCols(1:m)
               DEALLOCATE( ILUCols )

               ALLOCATE( CWork(k), STAT=istat )
               IF ( istat /= 0 ) THEN
                  CALL Fatal( 'CRS_ILUT', 'Memory allocation error.' )
               END IF
               CWork(1:m) = ILUValues(1:m)
               DEALLOCATE( ILUValues )

               ILUCols   => IWork
               ILUValues => CWork
               NULLIFY( IWork, CWork )
               cptime = cptime + ( CPUTime() - t )
!              PRINT*,'tot: ', CPUTime()-ttime, 'copy: ', cptime
            END IF
         END IF
      END DO
!
!     Prescale the diagonal for the LU solve:
!     ---------------------------------------
      DO i=1,n
         IF ( ABS(ILUValues(ILUDiag(i))) < AEPS ) THEN
            ILUValues(ILUDiag(i)) = 1.0d0
         ELSE
            ILUValues(ILUDiag(i)) = 1.0d0 / ILUValues(ILUDiag(i))
         END IF
      END DO

      A % ILUCols   => ILUCols
      A % ILUValues => ILUValues
      DEALLOCATE( RowNorms )
!------------------------------------------------------------------------------
    END SUBROUTINE ComputeILUT
!------------------------------------------------------------------------------
  END FUNCTION CRS_ILUT
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
!>    Builds an incomplete (ILUT) factorization for an iterative solver
!>    preconditioner. Complex matrix version.
!------------------------------------------------------------------------------
  FUNCTION CRS_ComplexILUT(A,TOL) RESULT(Status)
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A  !< Structure holding input matrix, will also hold the factorization on exit.
    REAL(KIND=dp), INTENT(IN) :: TOL  !< Drop toleranece: if ILUT(i,j) <= NORM(A(i,:))*TOL the value is dropped.
    LOGICAL :: Status    !< Whether or not the factorization succeeded.
!------------------------------------------------------------------------------
    INTEGER :: n
    REAL(KIND=dp) :: t
!------------------------------------------------------------------------------

    CALL Info( 'CRS_ComplexILUT', 'ILU(T) (Complex), Starting factorization: ', Level=5 )
    t = CPUTime()

    n = A % NumberOfRows / 2

    IF ( ASSOCIATED( A % CILUValues ) ) THEN
       DEALLOCATE( A % ILURows, A % ILUCols, A % ILUDiag, A % CILUValues )
    ELSE IF ( ALLOCATED( A % ILUSplit ) .OR. ASSOCIATED( A % CILUValues4 ) ) THEN
       ! Pattern of split or single precision factors, never shared in the complex case
       DEALLOCATE( A % ILURows, A % ILUCols, A % ILUDiag )
    END IF
    IF ( ASSOCIATED( A % CILUValues4 ) ) DEALLOCATE( A % CILUValues4 )
    IF ( ALLOCATED( A % ILUSplit ) ) DEALLOCATE( A % ILUSplit )
!
!   ... and then to the point:
!   --------------------------
    CALL ComplexComputeILUT( A, n, TOL )

!------------------------------------------------------------------------------

    WRITE( Message, * ) 'ILU(T) (Complex), NOF nonzeros: ',A % ILURows(n+1)
    CALL Info( 'CRS_ComplexILUT', Message, Level=6 )
    WRITE( Message, * ) 'ILU(T) (Complex), filling (%): ', &
         FLOOR(A % ILURows(n+1)*(400.0d0/A % Rows(2*n+1)))
    CALL Info( 'CRS_ComplexILUT', Message, Level=6 )
    WRITE(Message,'(A,F8.2)') 'ILU(T) (Complex), Factorization ready at (s): ', CPUTime()-t
    CALL Info( 'CRS_ComplexILUT', Message, Level=6 )

    Status = .TRUE.
!------------------------------------------------------------------------------

  CONTAINS

!------------------------------------------------------------------------------
    SUBROUTINE ComplexComputeILUT( A,n,TOL )
!------------------------------------------------------------------------------
      REAL(KIND=dp) :: TOL
      INTEGER :: n
      TYPE(Matrix_t) :: A
!------------------------------------------------------------------------------
      INTEGER, PARAMETER :: WORKN = 128

      INTEGER :: i,j,k,l,m,istat,RowMin,RowMax
      REAL(KIND=dp) :: NORMA

      REAL(KIND=dp), POINTER CONTIG :: Values(:)
      COMPLEX(KIND=dp), POINTER CONTIG :: ILUValues(:), CWork(:)

      INTEGER, POINTER CONTIG :: Cols(:), Rows(:), Diag(:), &
           ILUCols(:), ILURows(:), ILUDiag(:), IWork(:)

      LOGICAL :: C(n)
      COMPLEX(KIND=dp) :: S(n)
      REAL(KIND=dp), ALLOCATABLE :: RowNorms(:)
      INTEGER, POINTER CONTIG :: BRows(:), BCols(:)
      COMPLEX(KIND=dp), POINTER CONTIG :: CValues(:)
      LOGICAL :: UseBlock
!------------------------------------------------------------------------------

      Diag => A % Diag
      Rows => A % Rows
      Cols => A % Cols
      IF (ASSOCIATED(A % PrecValues)) THEN
        Values => A % PrecValues
      ELSE
        Values => A % Values
      END IF

      ! Read the rows from the block view mirroring whatever is being
      ! factorized, as CRS_ComplexIncompleteLU does. Both views share BRows and
      ! BCols; only the coefficients differ.
      UseBlock = ASSOCIATED( A % BCols )
      IF( UseBlock ) THEN
        IF( ASSOCIATED( A % PrecValues ) ) THEN
          UseBlock = ASSOCIATED( A % CPrecValues )
          IF( UseBlock ) CValues => A % CPrecValues
        ELSE
          UseBlock = ASSOCIATED( A % CValues )
          IF( UseBlock ) CValues => A % CValues
        END IF
      END IF
      IF( UseBlock ) THEN
        BRows => A % BRows
        BCols => A % BCols
        CALL Info( 'CRS_ComplexILUT','Reading rows from the block view', Level=20 )
      END IF

      ALLOCATE( A % ILURows(n+1),A % ILUDiag(n),STAT=istat )
      IF ( istat /= 0 ) THEN
         CALL Fatal( 'CRS_ComplexILUT', 'Memory allocation error.' )
      END IF

      ILURows => A % ILURows
      ILUDiag => A % ILUDiag

      ALLOCATE( ILUCols( WORKN*N ),  ILUValues( WORKN*N ), STAT=istat )
      IF ( istat /= 0 ) THEN
         CALL Fatal( 'CRS_ComplexILUT', 'Memory allocation error.' )
      END IF
!     Precompute row norms for drop tolerance
      ALLOCATE( RowNorms(n) )
      ! The block form of the odd scalar row is (x1,-y1,x2,-y2,...), so building
      ! that sequence back and handing it to the same intrinsic keeps the norm
      ! bit-identical. It matters: RowNorms sets the drop tolerance, so a
      ! last-bit difference would silently change which entries ILUT keeps.
      !$OMP PARALLEL DO
      DO i=1,n
        IF( UseBlock ) THEN
          RowNorms(i) = NORM2( [ ( REAL(CValues(k),KIND=dp), &
              -AIMAG(CValues(k)), k=BRows(i),BRows(i+1)-1 ) ] )
        ELSE
          RowNorms(i) = NORM2( Values(Rows(2*i-1):Rows(2*i)-1) )
        END IF
      END DO
      !$OMP END PARALLEL DO

!
!     The factorization row by row:
!     -----------------------------
      ILURows(1) = 1
      C = .FALSE.
      S = CMPLX( 0.0d0, 0.0d0, KIND=dp )

      DO i=1,n
!
!        Convert the current row to full form for speed,
!        only flagging the nonzero entries:
!        -----------------------------------------------
         IF( UseBlock ) THEN
            DO k=BRows(i), BRows(i+1)-1
               C(BCols(k)) = .TRUE.
               S(BCols(k)) = CValues(k)
            END DO
         ELSE
            DO k=Rows(2*i-1), Rows(2*i)-1,2
               C((Cols(k)+1) / 2) = .TRUE.
               S((Cols(k)+1) / 2) = CMPLX( Values(k), -Values(k+1), KIND=dp )
            END DO
         END IF
!
!        Check bandwidth for speed, bandwidth optimization
!        helps here A LOT, use it!
!        -------------------------------------------------
         IF( UseBlock ) THEN
            RowMin = BCols(BRows(i))
            RowMax = BCols(BRows(i+1)-1)
         ELSE
            RowMin = (Cols(Rows(2*i-1)) + 1) / 2
            RowMax = (Cols(Rows(2*i)-1) + 1) / 2
         END IF
!
!        Here is the factorization part for the current row:
!        ---------------------------------------------------
         DO k=RowMin,i-1
            IF ( C(k) ) THEN
               IF ( ABS(ILUValues(ILUDiag(k))) > AEPS ) &
                 S(k) = S(k) / ILUValues(ILUDiag(k))

               DO l=ILUDiag(k)+1, ILURows(k+1)-1
                  j = ILUCols(l)
                  IF ( .NOT. C(j) ) THEN
                     C(j) = .TRUE.
                     RowMax = MAX( RowMax,j )
                  END IF
                  S(j) = S(j) - S(k) * ILUValues(l)
               END DO
            END IF
         END DO

!
!        This is the ILUT part, drop element ILUT(i,j), if
!        ABS(ILUT(i,j)) <= NORM(A(i,:))*TOL:
!        -------------------------------------------------
         NORMA = RowNorms(i)

         j = ILURows(i)-1
         DO k=RowMin, RowMax
            IF ( C(k) ) THEN
               IF ( ABS(S(k)) > TOL*NORMA .OR. k==i ) THEN
                  j = j + 1
                  ILUCols(j)   = k
                  ILUValues(j) = S(k)
                  IF ( k == i ) ILUDiag(i) = j
               END IF
               C(k) = .FALSE.
               S(k) = CMPLX( 0.0d0, 0.0d0, KIND=dp )
            END IF
         END DO
         ILURows(i+1) = j + 1
!
!        Preparations for the next row:
!        ------------------------------
         IF ( i < N ) THEN
!
!           Check if still enough workspace:
!           --------------------------------
            IF ( SIZE(ILUCols) < ILURows(i+1) + n ) THEN
!              k = ILURows(i+1) + MIN( WORKN, n-i ) * n
               k = ILURows(i+1) + MIN( 0.75d0*ILURows(i+1), (n-i)*(1.0d0*n) )
               m = ILURows(i+1) - 1

               ALLOCATE( IWork(k), STAT=istat )
               IF ( istat /= 0 ) THEN
                  CALL Fatal( 'CRS_ComplexILUT', 'Memory allocation error.' )
               END IF
               IWork(1:m) = ILUCols(1:m)
               DEALLOCATE( ILUCols )

               ALLOCATE( CWork(k), STAT=istat )
               IF ( istat /= 0 ) THEN
                  CALL Fatal( 'CRS_ComplexILUT', 'Memory allocation error.' )
               END IF
               CWork(1:m) = ILUValues(1:m)
               DEALLOCATE( ILUValues )

               ILUCols   => IWork
               ILUValues => CWork
            END IF
         END IF
      END DO
!
!     Prescale the diagonal for the LU solve:
!     ---------------------------------------
      DO i=1,n
         IF ( ABS(ILUValues(ILUDiag(i))) < AEPS ) THEN
            ILUValues(ILUDiag(i)) = 1.0d0
         ELSE
            ILUValues(ILUDiag(i)) = 1.0d0 / ILUValues(ILUDiag(i))
         END IF
      END DO

      A % ILUCols    => ILUCols
      A % CILUValues => ILUValues
      NULLIFY( ILUCols, ILUValues )
      DEALLOCATE( RowNorms )
!------------------------------------------------------------------------------
    END SUBROUTINE ComplexComputeILUT
!------------------------------------------------------------------------------
  END FUNCTION CRS_ComplexILUT
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
!>    Incomplete factorization preconditioner solver for a CRS format matrix.
!>    Matrix is accessed from a global variable GlobalMatrix. The real version.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_LUPrecondition( u,v,ipar )
!------------------------------------------------------------------------------
    INTEGER, DIMENSION(*), INTENT(IN) :: ipar  !< structure holding info from (HUTIter-iterative solver package)
    REAL(KIND=dp), DIMENSION(HUTI_NDIM), INTENT(IN) :: v   !< Right-hand-side vector
    REAL(KIND=dp), DIMENSION(HUTI_NDIM), INTENT(OUT) :: u   !< Solution vector

    INTEGER :: i

    !$OMP PARALLEL DO
    DO i=1,HUTI_NDIM
       u(i) = v(i)
    END DO
    !$OMP END PARALLEL DO
    CALL CRS_LUSolve( HUTI_NDIM,GlobalMatrix,u )
  END SUBROUTINE CRS_LUPrecondition
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
!>    Incomplete factorization preconditioner solver for a CRS format matrix.
!>    Matrix is accessed from a global variable GlobalMatrix. The Complex version.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_ComplexLUPrecondition( u,v,ipar )
!------------------------------------------------------------------------------
    INTEGER, DIMENSION(*), INTENT(IN) :: ipar  !< structure holding info from (HUTIter-iterative solver package)
    COMPLEX(KIND=dp), DIMENSION(HUTI_NDIM), INTENT(IN) :: v !< Right-hand-side vector
    COMPLEX(KIND=dp), DIMENSION(HUTI_NDIM), INTENT(OUT) :: u !< Solution vector

    u = v
    CALL CRS_ComplexLUSolve( HUTI_NDIM,GlobalMatrix,u )
  END SUBROUTINE CRS_ComplexLUPrecondition
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
!>    Solve a system (Ax=b) after factorization A=LUD has been done. This
!>    routine is meant as a part of  a preconditioner for an iterative solver.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_LUSolve( N,A,b )
!------------------------------------------------------------------------------
    TYPE(Matrix_t), INTENT(IN) :: A  !< Structure holding input matrix
    INTEGER, INTENT(IN) :: N   !< Size of the system
    REAL(KIND=dp) :: b(n)   !< on entry the RHS vector, on exit the solution vector.
!------------------------------------------------------------------------------
    INTEGER :: i,ib,nb
    REAL(KIND=dp) :: s1
    REAL(KIND=dp), POINTER CONTIG :: Values(:)
    INTEGER, POINTER CONTIG :: Cols(:),Rows(:),Diag(:)
#ifdef HAVE_MKL
    INTERFACE
      SUBROUTINE mkl_dcsrtrsv(uplo, transa, diag, m, a, ia, ja, x, y)
        USE Types
        CHARACTER :: uplo, transa, diag
        INTEGER :: m
        REAL(KIND=dp) :: a(*)
        INTEGER :: ia(*), ja(*)
        REAL(KIND=dp) :: x(*), y(*)
      END SUBROUTINE mkl_dcsrtrsv
    END INTERFACE
    REAL(KIND=dp), ALLOCATABLE :: tmp(:)
#endif
!------------------------------------------------------------------------------

    Diag => A % ILUDiag
    Rows => A % ILURows
    Cols => A % ILUCols
    Values => A % ILUValues

    IF ( ALLOCATED( A % ILUSplit ) ) THEN
      ! Separate L and U factors (see ILUSplit_t):
      IF ( ALLOCATED( A % ILUBlocks ) ) THEN
        nb = SIZE( A % ILUBlocks ) - 1
        !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ib)
        DO ib=1,nb
          CALL CRS_LUSolveSplit( A % ILUBlocks(ib), A % ILUBlocks(ib+1)-1, A % ILUSplit, b )
        END DO
        !$OMP END PARALLEL DO
      ELSE
        CALL CRS_LUSolveSplit( 1, n, A % ILUSplit, b )
      END IF
      RETURN
    END IF

!
!   if no ilu provided do diagonal solve:
!   -------------------------------------
    IF ( .NOT. ASSOCIATED( Values ) .AND. .NOT. ASSOCIATED( A % ILUValues4 ) ) THEN
       DO i=1,A % NumberOfRows
         s1 = A % Values(A % Diag(i))
         IF(s1 /= 0 ) b(i) = b(i) / s1
       END DO
       RETURN
    END IF

#ifdef HAVE_MKL
    ! MKL needs the double precision factors, and does the solve serially:
    IF ( .NOT. A % Cholesky ) THEN
      IF ( .NOT. ASSOCIATED( A % ILUValues4 ) .AND. .NOT. ALLOCATED( A % ILUBlocks ) ) THEN
        ALLOCATE(tmp(n))
        ! Forward: L is unit lower triangular
        CALL mkl_dcsrtrsv('L', 'N', 'U', n, Values, Rows, Cols, b, tmp)
        b(1:n) = tmp(1:n)
        ! Backward: unit upper triangular solve, then apply pre-inverted diagonal
        CALL mkl_dcsrtrsv('U', 'N', 'U', n, Values, Rows, Cols, b, tmp)
        !$OMP PARALLEL DO
        DO i=1,n
          b(i) = Values(Diag(i)) * tmp(i)
        END DO
        !$OMP END PARALLEL DO
        DEALLOCATE(tmp)
        RETURN
      END IF
    END IF
#endif

    IF ( ALLOCATED( A % ILUBlocks ) ) THEN
      ! Block diagonal factors: the blocks are independent.
      nb = SIZE( A % ILUBlocks ) - 1
      !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ib)
      DO ib=1,nb
        IF ( ASSOCIATED( A % ILUValues4 ) ) THEN
          CALL CRS_LUSolveRange4( A % ILUBlocks(ib), A % ILUBlocks(ib+1)-1, A % Cholesky, &
              Rows, Cols, Diag, A % ILUValues4, b )
        ELSE
          CALL CRS_LUSolveRange8( A % ILUBlocks(ib), A % ILUBlocks(ib+1)-1, A % Cholesky, &
              Rows, Cols, Diag, Values, b )
        END IF
      END DO
      !$OMP END PARALLEL DO
    ELSE
      IF ( ASSOCIATED( A % ILUValues4 ) ) THEN
        CALL CRS_LUSolveRange4( 1, n, A % Cholesky, Rows, Cols, Diag, A % ILUValues4, b )
      ELSE
        CALL CRS_LUSolveRange8( 1, n, A % Cholesky, Rows, Cols, Diag, Values, b )
      END IF
    END IF

  END SUBROUTINE CRS_LUSolve
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Triangular solves of CRS_LUSolve for rows i0..i1 with the split factors.
!> The factors must not couple rows i0..i1 to other rows. Called from a parallel region.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_LUSolveSplit( i0, i1, S, b )
!------------------------------------------------------------------------------
    INTEGER, INTENT(IN) :: i0, i1
    TYPE(ILUSplit_t), INTENT(IN) :: S
    REAL(KIND=dp) :: b(*)
!------------------------------------------------------------------------------
    IF ( ALLOCATED( S % LVals4 ) ) THEN
      CALL CRS_LUSolveSplit4( i0, i1, S % LPtr, S % LCols, S % LVals4, &
          S % UPtr, S % UCols, S % UVals4, b )
    ELSE
      CALL CRS_LUSolveSplit8( i0, i1, S % LPtr, S % LCols, S % LVals, &
          S % UPtr, S % UCols, S % UVals, b )
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_LUSolveSplit
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  SUBROUTINE CRS_LUSolveSplit8( i0, i1, LPtr, LCols, LVals, UPtr, UCols, UVals, b )
!------------------------------------------------------------------------------
    INTEGER, INTENT(IN) :: i0, i1
    INTEGER, INTENT(IN) :: LPtr(*), LCols(*), UPtr(*), UCols(*)
    REAL(KIND=dp), INTENT(IN) :: LVals(*), UVals(*)
    REAL(KIND=dp) :: b(*)
!------------------------------------------------------------------------------
    INTEGER :: i,j,j0,k
    REAL(KIND=dp) :: s1,s2,s3,s4
!------------------------------------------------------------------------------
    ! Forward substitute (solve z from Lz = b), L unit lower triangular
    DO i=i0,i1
      s1 = b(i); s2 = 0.0_dp; s3 = 0.0_dp; s4 = 0.0_dp
      j0 = LPtr(i)
      k = LPtr(i+1) - j0
!DIR$ IVDEP
      DO j=j0,j0+4*(k/4)-1,4
        s1 = s1 - LVals(j)   * b(LCols(j))
        s2 = s2 - LVals(j+1) * b(LCols(j+1))
        s3 = s3 - LVals(j+2) * b(LCols(j+2))
        s4 = s4 - LVals(j+3) * b(LCols(j+3))
      END DO
      DO j=j0+4*(k/4),LPtr(i+1)-1
        s1 = s1 - LVals(j) * b(LCols(j))
      END DO
      b(i) = s1 + s2 + s3 + s4
    END DO

    ! Backward substitute (solve x from UDx = z), D is pre-inverted. The rows
    ! are stored in reverse order: this reads UVals forward.
    DO i=i1,i0,-1
      s1 = b(i); s2 = 0.0_dp; s3 = 0.0_dp; s4 = 0.0_dp
      j0 = UPtr(i+1) + 1
      k = UPtr(i) - j0
!DIR$ IVDEP
      DO j=j0,j0+4*(k/4)-1,4
        s1 = s1 - UVals(j)   * b(UCols(j))
        s2 = s2 - UVals(j+1) * b(UCols(j+1))
        s3 = s3 - UVals(j+2) * b(UCols(j+2))
        s4 = s4 - UVals(j+3) * b(UCols(j+3))
      END DO
      DO j=j0+4*(k/4),UPtr(i)-1
        s1 = s1 - UVals(j) * b(UCols(j))
      END DO
      b(i) = UVals(UPtr(i+1)) * (s1 + s2 + s3 + s4)
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_LUSolveSplit8
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  SUBROUTINE CRS_LUSolveSplit4( i0, i1, LPtr, LCols, LVals, UPtr, UCols, UVals, b )
!------------------------------------------------------------------------------
    INTEGER, INTENT(IN) :: i0, i1
    INTEGER, INTENT(IN) :: LPtr(*), LCols(*), UPtr(*), UCols(*)
    REAL(KIND=4), INTENT(IN) :: LVals(*), UVals(*)
    REAL(KIND=dp) :: b(*)
!------------------------------------------------------------------------------
    INTEGER :: i,j,j0,k
    REAL(KIND=dp) :: s1,s2,s3,s4
!------------------------------------------------------------------------------
    ! Forward substitute (solve z from Lz = b), L unit lower triangular
    DO i=i0,i1
      s1 = b(i); s2 = 0.0_dp; s3 = 0.0_dp; s4 = 0.0_dp
      j0 = LPtr(i)
      k = LPtr(i+1) - j0
!DIR$ IVDEP
      DO j=j0,j0+4*(k/4)-1,4
        s1 = s1 - LVals(j)   * b(LCols(j))
        s2 = s2 - LVals(j+1) * b(LCols(j+1))
        s3 = s3 - LVals(j+2) * b(LCols(j+2))
        s4 = s4 - LVals(j+3) * b(LCols(j+3))
      END DO
      DO j=j0+4*(k/4),LPtr(i+1)-1
        s1 = s1 - LVals(j) * b(LCols(j))
      END DO
      b(i) = s1 + s2 + s3 + s4
    END DO

    ! Backward substitute (solve x from UDx = z), D is pre-inverted. The rows
    ! are stored in reverse order: this reads UVals forward.
    DO i=i1,i0,-1
      s1 = b(i); s2 = 0.0_dp; s3 = 0.0_dp; s4 = 0.0_dp
      j0 = UPtr(i+1) + 1
      k = UPtr(i) - j0
!DIR$ IVDEP
      DO j=j0,j0+4*(k/4)-1,4
        s1 = s1 - UVals(j)   * b(UCols(j))
        s2 = s2 - UVals(j+1) * b(UCols(j+1))
        s3 = s3 - UVals(j+2) * b(UCols(j+2))
        s4 = s4 - UVals(j+3) * b(UCols(j+3))
      END DO
      DO j=j0+4*(k/4),UPtr(i)-1
        s1 = s1 - UVals(j) * b(UCols(j))
      END DO
      b(i) = UVals(UPtr(i+1)) * (s1 + s2 + s3 + s4)
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_LUSolveSplit4
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Triangular solves of CRS_LUSolve for rows i0..i1, which the factors must not
!> couple to other rows. Only local variables: called from a parallel region.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_LUSolveRange8( i0, i1, Chol, Rows, Cols, Diag, Vals, b )
!------------------------------------------------------------------------------
    INTEGER, INTENT(IN) :: i0, i1
    LOGICAL, INTENT(IN) :: Chol
    INTEGER, INTENT(IN) :: Rows(*), Cols(*), Diag(*)
    REAL(KIND=dp), INTENT(IN) :: Vals(*)
    REAL(KIND=dp) :: b(*)
!------------------------------------------------------------------------------
    INTEGER :: i,j,k
    REAL(KIND=dp) :: s1,s2,s3,s4
!------------------------------------------------------------------------------
    IF ( Chol ) THEN
      ! Forward substitute (solve z from Lz = b)
      DO i=i0,i1
        s1 = b(i); s2 = 0.0_dp; s3 = 0.0_dp; s4 = 0.0_dp
        k = Diag(i) - Rows(i)
!DIR$ IVDEP
        DO j=Rows(i),Rows(i)+4*(k/4)-1,4
          s1 = s1 - Vals(j)   * b(Cols(j))
          s2 = s2 - Vals(j+1) * b(Cols(j+1))
          s3 = s3 - Vals(j+2) * b(Cols(j+2))
          s4 = s4 - Vals(j+3) * b(Cols(j+3))
        END DO
        DO j=Rows(i)+4*(k/4),Diag(i)-1
          s1 = s1 - Vals(j) * b(Cols(j))
        END DO
        b(i) = (s1 + s2 + s3 + s4) * Vals(Diag(i))
      END DO

      ! Backward substitute (solve x from L^Tx = z) - scatter, no unrolling
      DO i=i1,i0,-1
        b(i) = b(i) * Vals(Diag(i))
!DIR$ IVDEP
        DO j=Rows(i),Diag(i)-1
           b(Cols(j)) = b(Cols(j)) - Vals(j) * b(i)
        END DO
      END DO
    ELSE
      ! Forward substitute (solve z from Lz = b), L unit lower triangular
      DO i=i0,i1
        s1 = b(i); s2 = 0.0_dp; s3 = 0.0_dp; s4 = 0.0_dp
        k = Diag(i) - Rows(i)
!DIR$ IVDEP
        DO j=Rows(i),Rows(i)+4*(k/4)-1,4
          s1 = s1 - Vals(j)   * b(Cols(j))
          s2 = s2 - Vals(j+1) * b(Cols(j+1))
          s3 = s3 - Vals(j+2) * b(Cols(j+2))
          s4 = s4 - Vals(j+3) * b(Cols(j+3))
        END DO
        DO j=Rows(i)+4*(k/4),Diag(i)-1
          s1 = s1 - Vals(j) * b(Cols(j))
        END DO
        b(i) = s1 + s2 + s3 + s4
      END DO

      ! Backward substitute (solve x from UDx = z), D is pre-inverted
      DO i=i1,i0,-1
        s1 = b(i); s2 = 0.0_dp; s3 = 0.0_dp; s4 = 0.0_dp
        k = Rows(i+1) - Diag(i) - 1
!DIR$ IVDEP
        DO j=Diag(i)+1,Diag(i)+4*(k/4),4
          s1 = s1 - Vals(j)   * b(Cols(j))
          s2 = s2 - Vals(j+1) * b(Cols(j+1))
          s3 = s3 - Vals(j+2) * b(Cols(j+2))
          s4 = s4 - Vals(j+3) * b(Cols(j+3))
        END DO
        DO j=Diag(i)+4*(k/4)+1,Rows(i+1)-1
          s1 = s1 - Vals(j) * b(Cols(j))
        END DO
        b(i) = Vals(Diag(i)) * (s1 + s2 + s3 + s4)
      END DO
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_LUSolveRange8
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Triangular solves of CRS_LUSolve for rows i0..i1, which the factors must not
!> couple to other rows. Only local variables: called from a parallel region.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_LUSolveRange4( i0, i1, Chol, Rows, Cols, Diag, Vals, b )
!------------------------------------------------------------------------------
    INTEGER, INTENT(IN) :: i0, i1
    LOGICAL, INTENT(IN) :: Chol
    INTEGER, INTENT(IN) :: Rows(*), Cols(*), Diag(*)
    REAL(KIND=4), INTENT(IN) :: Vals(*)
    REAL(KIND=dp) :: b(*)
!------------------------------------------------------------------------------
    INTEGER :: i,j,k
    REAL(KIND=dp) :: s1,s2,s3,s4
!------------------------------------------------------------------------------
    IF ( Chol ) THEN
      ! Forward substitute (solve z from Lz = b)
      DO i=i0,i1
        s1 = b(i); s2 = 0.0_dp; s3 = 0.0_dp; s4 = 0.0_dp
        k = Diag(i) - Rows(i)
!DIR$ IVDEP
        DO j=Rows(i),Rows(i)+4*(k/4)-1,4
          s1 = s1 - Vals(j)   * b(Cols(j))
          s2 = s2 - Vals(j+1) * b(Cols(j+1))
          s3 = s3 - Vals(j+2) * b(Cols(j+2))
          s4 = s4 - Vals(j+3) * b(Cols(j+3))
        END DO
        DO j=Rows(i)+4*(k/4),Diag(i)-1
          s1 = s1 - Vals(j) * b(Cols(j))
        END DO
        b(i) = (s1 + s2 + s3 + s4) * Vals(Diag(i))
      END DO

      ! Backward substitute (solve x from L^Tx = z) - scatter, no unrolling
      DO i=i1,i0,-1
        b(i) = b(i) * Vals(Diag(i))
!DIR$ IVDEP
        DO j=Rows(i),Diag(i)-1
           b(Cols(j)) = b(Cols(j)) - Vals(j) * b(i)
        END DO
      END DO
    ELSE
      ! Forward substitute (solve z from Lz = b), L unit lower triangular
      DO i=i0,i1
        s1 = b(i); s2 = 0.0_dp; s3 = 0.0_dp; s4 = 0.0_dp
        k = Diag(i) - Rows(i)
!DIR$ IVDEP
        DO j=Rows(i),Rows(i)+4*(k/4)-1,4
          s1 = s1 - Vals(j)   * b(Cols(j))
          s2 = s2 - Vals(j+1) * b(Cols(j+1))
          s3 = s3 - Vals(j+2) * b(Cols(j+2))
          s4 = s4 - Vals(j+3) * b(Cols(j+3))
        END DO
        DO j=Rows(i)+4*(k/4),Diag(i)-1
          s1 = s1 - Vals(j) * b(Cols(j))
        END DO
        b(i) = s1 + s2 + s3 + s4
      END DO

      ! Backward substitute (solve x from UDx = z), D is pre-inverted
      DO i=i1,i0,-1
        s1 = b(i); s2 = 0.0_dp; s3 = 0.0_dp; s4 = 0.0_dp
        k = Rows(i+1) - Diag(i) - 1
!DIR$ IVDEP
        DO j=Diag(i)+1,Diag(i)+4*(k/4),4
          s1 = s1 - Vals(j)   * b(Cols(j))
          s2 = s2 - Vals(j+1) * b(Cols(j+1))
          s3 = s3 - Vals(j+2) * b(Cols(j+2))
          s4 = s4 - Vals(j+3) * b(Cols(j+3))
        END DO
        DO j=Diag(i)+4*(k/4)+1,Rows(i+1)-1
          s1 = s1 - Vals(j) * b(Cols(j))
        END DO
        b(i) = Vals(Diag(i)) * (s1 + s2 + s3 + s4)
      END DO
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_LUSolveRange4
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
!>    Solve a complex system Ax=b after factorization A=LUD has been
!>    done. This routine is meant as a part of  a preconditioner for an
!>    iterative solver.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_ComplexLUSolve( N,A,b )
!------------------------------------------------------------------------------
    TYPE(Matrix_t), INTENT(IN) :: A   !< Structure holding input matrix
    INTEGER, INTENT(IN) :: N          !< Size of the system
    COMPLEX(KIND=dp) :: b(N)          !< on entry the RHS vector, on exit the solution vector.
!------------------------------------------------------------------------------
    COMPLEX(KIND=dp), POINTER :: Values(:)
    INTEGER, POINTER :: Cols(:),Rows(:),Diag(:)
!------------------------------------------------------------------------------

    Diag => A % ILUDiag
    Rows => A % ILURows
    Cols => A % ILUCols
    Values => A % CILUValues

    IF ( ALLOCATED( A % ILUSplit ) ) THEN
      ! Separate L and U factors (see ILUSplit_t):
      ASSOCIATE( SF => A % ILUSplit )
        IF ( ALLOCATED( SF % CLVals4 ) ) THEN
          CALL CRS_ComplexLUSolveSplit4( n, SF % LPtr, SF % LCols, SF % CLVals4, &
              SF % UPtr, SF % UCols, SF % CUVals4, b )
        ELSE
          CALL CRS_ComplexLUSolveSplit8( n, SF % LPtr, SF % LCols, SF % CLVals, &
              SF % UPtr, SF % UCols, SF % CUVals, b )
        END IF
      END ASSOCIATE
      RETURN
    END IF

!
!   if no ilu provided do diagonal solve:
!   -------------------------------------
    IF ( .NOT. ASSOCIATED( Values ) .AND. .NOT. ASSOCIATED( A % CILUValues4 ) ) RETURN

    IF ( ASSOCIATED( A % CILUValues4 ) ) THEN
      CALL CRS_ComplexLUSolve4( n, A % Cholesky, Rows, Cols, Diag, A % CILUValues4, b )
    ELSE
      CALL CRS_ComplexLUSolve8( n, A % Cholesky, Rows, Cols, Diag, Values, b )
    END IF

  END SUBROUTINE CRS_ComplexLUSolve
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Triangular solves of CRS_ComplexLUSolve with the split factors (see ILUSplit_t).
!------------------------------------------------------------------------------
  SUBROUTINE CRS_ComplexLUSolveSplit8( n, LPtr, LCols, LVals, UPtr, UCols, UVals, b )
!------------------------------------------------------------------------------
    INTEGER, INTENT(IN) :: n
    INTEGER, INTENT(IN) :: LPtr(*), LCols(*), UPtr(*), UCols(*)
    COMPLEX(KIND=dp), INTENT(IN) :: LVals(*), UVals(*)
    COMPLEX(KIND=dp) :: b(*)
!------------------------------------------------------------------------------
    INTEGER :: i,j,j0,k
    COMPLEX(KIND=dp) :: s1,s2,s3,s4
!------------------------------------------------------------------------------
    ! Forward substitute, L unit lower triangular
    DO i=1,n
      s1 = b(i); s2 = (0.0_dp,0.0_dp); s3 = (0.0_dp,0.0_dp); s4 = (0.0_dp,0.0_dp)
      j0 = LPtr(i)
      k = LPtr(i+1) - j0
      DO j=j0,j0+4*(k/4)-1,4
        s1 = s1 - LVals(j)   * b(LCols(j))
        s2 = s2 - LVals(j+1) * b(LCols(j+1))
        s3 = s3 - LVals(j+2) * b(LCols(j+2))
        s4 = s4 - LVals(j+3) * b(LCols(j+3))
      END DO
      DO j=j0+4*(k/4),LPtr(i+1)-1
        s1 = s1 - LVals(j) * b(LCols(j))
      END DO
      b(i) = s1 + s2 + s3 + s4
    END DO

    ! Backward substitute, D is pre-inverted. The rows are stored in reverse
    ! order: this reads UVals forward.
    DO i=n,1,-1
      s1 = b(i); s2 = (0.0_dp,0.0_dp); s3 = (0.0_dp,0.0_dp); s4 = (0.0_dp,0.0_dp)
      j0 = UPtr(i+1) + 1
      k = UPtr(i) - j0
      DO j=j0,j0+4*(k/4)-1,4
        s1 = s1 - UVals(j)   * b(UCols(j))
        s2 = s2 - UVals(j+1) * b(UCols(j+1))
        s3 = s3 - UVals(j+2) * b(UCols(j+2))
        s4 = s4 - UVals(j+3) * b(UCols(j+3))
      END DO
      DO j=j0+4*(k/4),UPtr(i)-1
        s1 = s1 - UVals(j) * b(UCols(j))
      END DO
      b(i) = UVals(UPtr(i+1)) * (s1 + s2 + s3 + s4)
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_ComplexLUSolveSplit8
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Triangular solves of CRS_ComplexLUSolve with the split factors (see ILUSplit_t).
!------------------------------------------------------------------------------
  SUBROUTINE CRS_ComplexLUSolveSplit4( n, LPtr, LCols, LVals, UPtr, UCols, UVals, b )
!------------------------------------------------------------------------------
    INTEGER, INTENT(IN) :: n
    INTEGER, INTENT(IN) :: LPtr(*), LCols(*), UPtr(*), UCols(*)
    COMPLEX(KIND=4), INTENT(IN) :: LVals(*), UVals(*)
    COMPLEX(KIND=dp) :: b(*)
!------------------------------------------------------------------------------
    INTEGER :: i,j,j0,k
    COMPLEX(KIND=dp) :: s1,s2,s3,s4
!------------------------------------------------------------------------------
    ! Forward substitute, L unit lower triangular
    DO i=1,n
      s1 = b(i); s2 = (0.0_dp,0.0_dp); s3 = (0.0_dp,0.0_dp); s4 = (0.0_dp,0.0_dp)
      j0 = LPtr(i)
      k = LPtr(i+1) - j0
      DO j=j0,j0+4*(k/4)-1,4
        s1 = s1 - LVals(j)   * b(LCols(j))
        s2 = s2 - LVals(j+1) * b(LCols(j+1))
        s3 = s3 - LVals(j+2) * b(LCols(j+2))
        s4 = s4 - LVals(j+3) * b(LCols(j+3))
      END DO
      DO j=j0+4*(k/4),LPtr(i+1)-1
        s1 = s1 - LVals(j) * b(LCols(j))
      END DO
      b(i) = s1 + s2 + s3 + s4
    END DO

    ! Backward substitute, D is pre-inverted. The rows are stored in reverse
    ! order: this reads UVals forward.
    DO i=n,1,-1
      s1 = b(i); s2 = (0.0_dp,0.0_dp); s3 = (0.0_dp,0.0_dp); s4 = (0.0_dp,0.0_dp)
      j0 = UPtr(i+1) + 1
      k = UPtr(i) - j0
      DO j=j0,j0+4*(k/4)-1,4
        s1 = s1 - UVals(j)   * b(UCols(j))
        s2 = s2 - UVals(j+1) * b(UCols(j+1))
        s3 = s3 - UVals(j+2) * b(UCols(j+2))
        s4 = s4 - UVals(j+3) * b(UCols(j+3))
      END DO
      DO j=j0+4*(k/4),UPtr(i)-1
        s1 = s1 - UVals(j) * b(UCols(j))
      END DO
      b(i) = UVals(UPtr(i+1)) * (s1 + s2 + s3 + s4)
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_ComplexLUSolveSplit4
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Triangular solves of CRS_ComplexLUSolve.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_ComplexLUSolve8( n, Chol, Rows, Cols, Diag, Vals, b )
!------------------------------------------------------------------------------
    INTEGER, INTENT(IN) :: n
    LOGICAL, INTENT(IN) :: Chol
    INTEGER, INTENT(IN) :: Rows(*), Cols(*), Diag(*)
    COMPLEX(KIND=dp), INTENT(IN) :: Vals(*)
    COMPLEX(KIND=dp) :: b(*)
!------------------------------------------------------------------------------
    INTEGER :: i,j,k
    COMPLEX(KIND=dp) :: s1,s2,s3,s4
!------------------------------------------------------------------------------
    IF ( Chol ) THEN
      !
      ! Forward substitute
      DO i=1,n
        s1 = b(i); s2 = (0.0_dp,0.0_dp); s3 = (0.0_dp,0.0_dp); s4 = (0.0_dp,0.0_dp)
        k = Diag(i) - Rows(i)
        DO j=Rows(i),Rows(i)+4*(k/4)-1,4
          s1 = s1 - Vals(j)   * b(Cols(j))
          s2 = s2 - Vals(j+1) * b(Cols(j+1))
          s3 = s3 - Vals(j+2) * b(Cols(j+2))
          s4 = s4 - Vals(j+3) * b(Cols(j+3))
        END DO
        DO j=Rows(i)+4*(k/4),Diag(i)-1
          s1 = s1 - Vals(j) * b(Cols(j))
        END DO
        b(i) = (s1 + s2 + s3 + s4) * Vals(Diag(i))
      END DO

      !
      ! Backward substitute — scatter, no unrolling
      DO i=n,1,-1
         b(i) = b(i) * Vals(Diag(i))
         DO j=Rows(i),Diag(i)-1
           b(Cols(j)) = b(Cols(j)) - Vals(j) * b(i)
         END DO
      END DO
    ELSE
      !
      ! Forward substitute, L unit lower triangular
      DO i=1,n
        s1 = b(i); s2 = (0.0_dp,0.0_dp); s3 = (0.0_dp,0.0_dp); s4 = (0.0_dp,0.0_dp)
        k = Diag(i) - Rows(i)
        DO j=Rows(i),Rows(i)+4*(k/4)-1,4
          s1 = s1 - Vals(j)   * b(Cols(j))
          s2 = s2 - Vals(j+1) * b(Cols(j+1))
          s3 = s3 - Vals(j+2) * b(Cols(j+2))
          s4 = s4 - Vals(j+3) * b(Cols(j+3))
        END DO
        DO j=Rows(i)+4*(k/4),Diag(i)-1
          s1 = s1 - Vals(j) * b(Cols(j))
        END DO
        b(i) = s1 + s2 + s3 + s4
      END DO

      !
      ! Backward substitute, D is pre-inverted
      DO i=n,1,-1
        s1 = b(i); s2 = (0.0_dp,0.0_dp); s3 = (0.0_dp,0.0_dp); s4 = (0.0_dp,0.0_dp)
        k = Rows(i+1) - Diag(i) - 1
        DO j=Diag(i)+1,Diag(i)+4*(k/4),4
          s1 = s1 - Vals(j)   * b(Cols(j))
          s2 = s2 - Vals(j+1) * b(Cols(j+1))
          s3 = s3 - Vals(j+2) * b(Cols(j+2))
          s4 = s4 - Vals(j+3) * b(Cols(j+3))
        END DO
        DO j=Diag(i)+4*(k/4)+1,Rows(i+1)-1
          s1 = s1 - Vals(j) * b(Cols(j))
        END DO
        b(i) = Vals(Diag(i)) * (s1 + s2 + s3 + s4)
      END DO
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_ComplexLUSolve8
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Triangular solves of CRS_ComplexLUSolve.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_ComplexLUSolve4( n, Chol, Rows, Cols, Diag, Vals, b )
!------------------------------------------------------------------------------
!> Same as CRS_ComplexLUSolve8 but with single precision factors. The products
!> are written out in real and imaginary parts: the mixed kind COMPLEX product
!> compiles to code slow enough to eat the whole bandwidth gain (gfortran 15,
!> microbenchmarked: 13.4 ms vs 9.7 ms, double precision factors 14.4 ms).
!------------------------------------------------------------------------------
    INTEGER, INTENT(IN) :: n
    LOGICAL, INTENT(IN) :: Chol
    INTEGER, INTENT(IN) :: Rows(*), Cols(*), Diag(*)
    COMPLEX(KIND=4), INTENT(IN) :: Vals(*)
    COMPLEX(KIND=dp) :: b(*)
!------------------------------------------------------------------------------
    INTEGER :: i,j,k,l
    REAL(KIND=dp) :: sr1,si1,sr2,si2,vr,vi,br,bi
!------------------------------------------------------------------------------

    ! Forward substitute: z_i = b_i - sum_j L_ij z_j (times the diagonal for Cholesky)
    DO i=1,n
      sr1 = REAL(b(i),dp); si1 = AIMAG(b(i)); sr2 = 0.0_dp; si2 = 0.0_dp
      k = Diag(i) - Rows(i)
      DO j=Rows(i),Rows(i)+2*(k/2)-1,2
        l = Cols(j); vr = REAL(Vals(j),dp); vi = REAL(AIMAG(Vals(j)),dp)
        br = REAL(b(l),dp); bi = AIMAG(b(l))
        sr1 = sr1 - (vr*br - vi*bi); si1 = si1 - (vr*bi + vi*br)
        l = Cols(j+1); vr = REAL(Vals(j+1),dp); vi = REAL(AIMAG(Vals(j+1)),dp)
        br = REAL(b(l),dp); bi = AIMAG(b(l))
        sr2 = sr2 - (vr*br - vi*bi); si2 = si2 - (vr*bi + vi*br)
      END DO
      DO j=Rows(i)+2*(k/2),Diag(i)-1
        l = Cols(j); vr = REAL(Vals(j),dp); vi = REAL(AIMAG(Vals(j)),dp)
        br = REAL(b(l),dp); bi = AIMAG(b(l))
        sr1 = sr1 - (vr*br - vi*bi); si1 = si1 - (vr*bi + vi*br)
      END DO
      sr1 = sr1 + sr2; si1 = si1 + si2
      IF ( Chol ) THEN
        vr = REAL(Vals(Diag(i)),dp); vi = REAL(AIMAG(Vals(Diag(i))),dp)
        b(i) = CMPLX( vr*sr1 - vi*si1, vr*si1 + vi*sr1, KIND=dp )
      ELSE
        b(i) = CMPLX( sr1, si1, KIND=dp )
      END IF
    END DO

    IF ( Chol ) THEN
      ! Backward substitute (solve x from L^T x = z) - scatter, no unrolling
      DO i=n,1,-1
        vr = REAL(Vals(Diag(i)),dp); vi = REAL(AIMAG(Vals(Diag(i))),dp)
        br = REAL(b(i),dp); bi = AIMAG(b(i))
        sr1 = vr*br - vi*bi; si1 = vr*bi + vi*br
        b(i) = CMPLX( sr1, si1, KIND=dp )
        DO j=Rows(i),Diag(i)-1
          l = Cols(j); vr = REAL(Vals(j),dp); vi = REAL(AIMAG(Vals(j)),dp)
          b(l) = b(l) - CMPLX( vr*sr1 - vi*si1, vr*si1 + vi*sr1, KIND=dp )
        END DO
      END DO
    ELSE
      ! Backward substitute (solve x from UDx = z), D is pre-inverted
      DO i=n,1,-1
        sr1 = REAL(b(i),dp); si1 = AIMAG(b(i)); sr2 = 0.0_dp; si2 = 0.0_dp
        k = Rows(i+1) - Diag(i) - 1
        DO j=Diag(i)+1,Diag(i)+2*(k/2),2
          l = Cols(j); vr = REAL(Vals(j),dp); vi = REAL(AIMAG(Vals(j)),dp)
          br = REAL(b(l),dp); bi = AIMAG(b(l))
          sr1 = sr1 - (vr*br - vi*bi); si1 = si1 - (vr*bi + vi*br)
          l = Cols(j+1); vr = REAL(Vals(j+1),dp); vi = REAL(AIMAG(Vals(j+1)),dp)
          br = REAL(b(l),dp); bi = AIMAG(b(l))
          sr2 = sr2 - (vr*br - vi*bi); si2 = si2 - (vr*bi + vi*br)
        END DO
        DO j=Diag(i)+2*(k/2)+1,Rows(i+1)-1
          l = Cols(j); vr = REAL(Vals(j),dp); vi = REAL(AIMAG(Vals(j)),dp)
          br = REAL(b(l),dp); bi = AIMAG(b(l))
          sr1 = sr1 - (vr*br - vi*bi); si1 = si1 - (vr*bi + vi*br)
        END DO
        sr1 = sr1 + sr2; si1 = si1 + si2
        vr = REAL(Vals(Diag(i)),dp); vi = REAL(AIMAG(Vals(Diag(i))),dp)
        b(i) = CMPLX( vr*sr1 - vi*si1, vr*si1 + vi*sr1, KIND=dp )
      END DO
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE CRS_ComplexLUSolve4
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!>    Matrix vector product (v = Au) for a matrix given in CRS format. The
!>    matrix is accessed from a global variable GlobalMatrix.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_MatrixVectorProd( u,v,ipar )
!------------------------------------------------------------------------------
    INTEGER, DIMENSION(*), INTENT(IN) :: ipar  !< Structure holding info HUTIter-iterative solver package
    REAL(KIND=dp), INTENT(IN) :: u(*)  !< vector to multiply u
    REAL(KIND=dp) :: v(*)              !< result vector
!------------------------------------------------------------------------------
    INTEGER, POINTER CONTIG :: Cols(:),Rows(:)
    REAL(KIND=dp), POINTER CONTIG :: Values(:)
    INTEGER :: i,j,n
    REAL(KIND=dp) :: s
!------------------------------------------------------------------------------

    n      =  GlobalMatrix % NumberOfRows
    Rows   => GlobalMatrix % Rows
    Cols   => GlobalMatrix % Cols
    Values => GlobalMatrix % Values

    IF ( HUTI_EXTOP_MATTYPE == HUTI_MAT_NOTTRPSED ) THEN
      CALL CRS_MatrixVectorMultiply( GlobalMatrix, u, v )
    ELSE
      v(1:n) = 0.0d0
      DO i=1,n
        s = u(i)
        DO j=Rows(i),Rows(i+1)-1
          v(Cols(j)) = v(Cols(j)) + s * Values(j)
        END DO
      END DO
    END IF

  END SUBROUTINE CRS_MatrixVectorProd
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!>    Complex matrix vector product (v = Au) for a matrix given in
!>    CRS format. The matrix is accessed from a global variable
!>    GlobalMatrix.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_ComplexMatrixVectorProd( u,v,ipar )
!------------------------------------------------------------------------------
    INTEGER, DIMENSION(*), INTENT(IN) :: ipar      !< Structure holding info HUTIter-iterative solver package
    COMPLEX(KIND=dp), INTENT(IN) :: u(HUTI_NDIM)   !< vector to multiply u
    COMPLEX(KIND=dp) :: v(HUTI_NDIM)               !< result vector
!------------------------------------------------------------------------------
    INTEGER, POINTER :: Cols(:),Rows(:)
    INTEGER :: i,j,n
    COMPLEX(KIND=dp) :: s,rsum
    REAL(KIND=dp), POINTER :: Values(:)
!------------------------------------------------------------------------------

    n      =  HUTI_NDIM
    Rows   => GlobalMatrix % Rows
    Cols   => GlobalMatrix % Cols
    Values => GlobalMatrix % Values

    IF ( HUTI_EXTOP_MATTYPE == HUTI_MAT_NOTTRPSED ) THEN
      CALL CRS_ComplexMatrixVectorMultiply( GlobalMatrix, u, v )
    ELSE
      v = CMPLX( 0.0d0, 0.0d0, KIND=dp )
      DO i=1,n
        rsum = u(i)
!DIR$ IVDEP
        DO j=Rows(2*i-1),Rows(2*i)-1,2
          s = CMPLX( Values(j), -Values(j+1), KIND=dp )
          v((Cols(j)+1)/2) = v((Cols(j)+1)/2) + s * rsum
        END DO
      END DO
    END IF

  END SUBROUTINE CRS_ComplexMatrixVectorProd
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!>    As CRS_ComplexMatrixVectorProd, but the untransposed product is taken
!>    against the block CRS view. The transposed branch stays on the scalar
!>    path: it is a scatter rather than a gather and gains nothing here.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_BlockComplexMatrixVectorProd( u,v,ipar )
!------------------------------------------------------------------------------
    INTEGER, DIMENSION(*), INTENT(IN) :: ipar      !< Structure holding info HUTIter-iterative solver package
    COMPLEX(KIND=dp), INTENT(IN) :: u(HUTI_NDIM)   !< vector to multiply u
    COMPLEX(KIND=dp) :: v(HUTI_NDIM)               !< result vector
!------------------------------------------------------------------------------
    IF ( HUTI_EXTOP_MATTYPE == HUTI_MAT_NOTTRPSED ) THEN
      CALL CRS_BlockComplexMatrixVectorMultiply( GlobalMatrix, u, v )
    ELSE
      CALL CRS_ComplexMatrixVectorProd( u, v, ipar )
    END IF

  END SUBROUTINE CRS_BlockComplexMatrixVectorProd
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Check the matrix for correctness.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_InspectMatrix( A )
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A   !< Structure holding the matrix
!------------------------------------------------------------------------------

    REAL(KIND=dp), POINTER :: Values(:)
    INTEGER, POINTER :: Cols(:),Rows(:),Diag(:)
    INTEGER :: i,j,k,k2,n,ColMin,ColMax,RowMin,RowMax,ColN,RowN,ValN,UnSym
    REAL(KIND=dp) :: ValMin,ValMax,TotalSum,DiagSum
    LOGICAL :: Hit

    Diag   => A % Diag
    Rows   => A % Rows
    Cols   => A % Cols
    Values => A % Values

    n = A % NumberOfRows
    RowMin = MINVAL( Rows )
    RowMax = MAXVAL( Rows )
    RowN = SIZE( Rows )

    PRINT *,'Rows (size '//I2S(RowN)//') range:',RowMin, RowMax

    IF( RowMin < 1 ) THEN
      PRINT *,'Outliers:'
      j =  0
      DO i=1,RowN
        IF( Rows(i) < 1 ) THEN
          j = j + 1
          IF( j < 10 ) PRINT *,'i',i,Rows(i)
        END IF
      END DO
      IF( j > 0 ) THEN
        PRINT *,'Number of row outliers:',j
      END IF
    END IF

    ColMin = MINVAL( Cols )
    ColMax = MAXVAL( Cols )
    ColN = SIZE( Cols )
    PRINT *,'Cols (size '//I2S(ColN)//') range:',ColMin, ColMax

    IF( ColMin < 1 ) THEN
      PRINT *,'Outliers:'
      j = 0
      DO i=1,ColN
        IF( Cols(i) < 1 ) THEN
          j = j + 1
          IF( j < 10 )PRINT *,'i',i,Cols(i)
        END IF
      END DO
      IF( j > 0 ) THEN
        PRINT *,'Number of column outliers:',j
      END IF
    END IF

    ValMin = MINVAL( Values )
    ValMax = MAXVAL( Values )
    ValN = SIZE( Values )
    TotalSum = SUM( Values )

    PRINT *,'Values (size '//I2S(ValN)//') range:',ValMin,ValMax,TotalSum

    IF( ColN /= RowMax - 1  ) THEN
      PRINT *,'Conflicting max row index :',n,RowMax-1
    END IF
    IF( N /= ColMax  ) THEN
      PRINT *,'Conflicting max row index:',N,ColMax
    END IF
    IF( ColN /= ValN  ) THEN
      PRINT *,'Conflicting size of Values vs. Cols:',ValN,ColN
    END IF

    PRINT *,'Checking Diag vector:'
    j = 0
    DO i=1,n
      IF( i /= Cols(Diag(i)) ) THEN
        j = j + 1
        IF( j < 10 ) PRINT *,'diag:',i,Cols(Diag(i))
      END IF
    END DO
    IF( j > 0 ) THEN
      PRINT *,'Number of erroneous diag entries:',j
    ELSE
      DiagSum = SUM( Values(Diag) )
      PRINT *,'diagonal sum:',DiagSum

! ratios are used to study cluster MG method, for example
      PRINT *,'ratios:',TotalSum/DiagSum,(TotalSum-DiagSum)/DiagSum

      TotalSum = SUM( ABS( Values ) )
      DiagSum = SUM( ABS( Values(Diag) ) )
      PRINT *,'abs ratios:',TotalSum/DiagSum,(TotalSum-DiagSum)/DiagSum

    END IF

    UnSym = 0
    DO i=1,n
      DO k=Rows(i),Rows(i+1)-1
        j = Cols(k)
        Hit = .FALSE.
        DO k2=Rows(j),Rows(j+1)-1
          IF( Cols(k2) == i ) THEN
            Hit = .TRUE.
            EXIT
          END IF
        END DO
        IF( .NOT. Hit ) THEN
          UnSym = UnSym + 1
          IF( UnSym < 10 ) PRINT *,'unsym:',i,j
        END IF
      END DO
    END DO

    PRINT *,'Number of unsymmetric entries in matrix topology:',UnSym


  END SUBROUTINE CRS_InspectMatrix


!------------------------------------------------------------------------------
!> Eliminate redundant entries in matrix A by summing same (i,j) combinations
!> together. It is assumed that the same entries are on the same CRS row.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_PackMatrix( A )
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A     !< Structure holding the matrix
!------------------------------------------------------------------------------
    INTEGER :: i,j,k,k2,n,rowi,nofs0
    INTEGER, ALLOCATABLE :: LocalCols(:), ColIndex(:)
    INTEGER, POINTER :: Cols(:),Rows(:),Diag(:)
    REAL(KIND=dp), POINTER :: Values(:), TValues(:)
    REAL(KIND=dp), ALLOCATABLE :: LocalValues(:), LocalTValues(:)
!------------------------------------------------------------------------------

    IF(A % NumberOfRows == 0 ) RETURN

    Rows    => A % Rows
    Cols    => A % Cols
    Diag    => A % Diag
    Values  => A % Values
    TValues => A % TValues

    nofs0 = Rows(A % NumberOfRows+1)-1

    n = 0
    DO i=1,A % NumberOfRows
      n = MAX( n, Rows(i+1)+1-Rows(i) )
    END DO

    ALLOCATE( LocalCols(n), LocalValues(n), LocalTValues(n) )
    LocalCols = 0
    LocalValues = 0.0_dp

    ALLOCATE(ColIndex(MAXVAL(Cols)))
    ColIndex = 0

    k2 = 0
    DO i=1,A % NumberOfRows
      Rowi = k2+1

      ! Memorize the matrix row
      DO k=1,Rows(i+1)-Rows(i)
        LocalCols(k)   = Cols(Rows(i)+k-1)
        LocalValues(k) = Values(Rows(i)+k-1)
        IF(ASSOCIATED(TValues)) &
          LocalTValues(k) = TValues(Rows(i)+k-1)
      END DO

      ! Pack the matrix row
      DO k=1,Rows(i+1)-Rows(i)
        j = LocalCols(k)
        IF( ColIndex(j) == 0 ) THEN
          k2 = k2 + 1
          ColIndex(j) = k2
          Cols(k2) = Cols(Rows(i)+k-1)
          Values(k2) = LocalValues(k)
          IF(ASSOCIATED(TValues)) &
            TValues(k2) = LocalTValues(k)
        ELSE
          Values(ColIndex(j)) = Values(ColIndex(j)) + LocalValues(k)
          IF(ASSOCIATED(TValues)) &
            TValues(ColIndex(j)) = TValues(ColIndex(j)) + LocalTValues(k)
        END IF
      END DO

      ! Nullify the index table
      DO k=1,Rows(i+1)-Rows(i)
        j = LocalCols(k)
        ColIndex(j) = 0
      END DO
      Rows(i) = Rowi
    END DO
    Rows(i) = k2+1

    CALL Info('CRS_PackMatrix','Number of summed-up matrix entries: '&
        //I2S(nofs0-k2),Level=8)

  END SUBROUTINE CRS_PackMatrix
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> At first call register the matrix topology.
!> At second round change the matrix topology of the vectors.
!> Without change in topology all matrix operations with BulkValues,
!> MassValues, DampValues etc. would break down.
!------------------------------------------------------------------------------
  SUBROUTINE CRS_ChangeTopology( A, Init )
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A     !< Structure holding the matrix
    LOGICAL :: Init
!------------------------------------------------------------------------------
    LOGICAL, SAVE :: InitDone = .FALSE.
    INTEGER, ALLOCATABLE, SAVE :: Rows0(:), Cols0(:)
    REAL(KIND=dp), POINTER :: Aold(:), Anew(:)
    INTEGER, SAVE :: n0
    INTEGER :: i,j,k,j2,k2,ivec,n


    IF( A % NumberOfRows == 0 ) RETURN

    IF(Init) THEN
      IF(InitDone) THEN
        CALL Warn('CRS_ChangeTopology','We already have initialized Cols0 and Rows0!')
        DEALLOCATE(Cols0,Rows0)
      END IF
      n0 = SIZE(A % Cols)
      CALL Info('CRS_ChangeTopology','Original matrix non-zeros: '//I2S(n0),Level=12)

      ALLOCATE( Cols0(n0), Rows0( SIZE( A % Rows ) ) )
      Cols0 = A % Cols
      Rows0 = A % Rows
      InitDone = .TRUE.
    ELSE
      n = SIZE( A % Cols )

      IF( n == n0 ) THEN
        IF( ALL( Cols0 == A % Cols ) ) THEN
          CALL Info('CRS_ChangeTopology','Topology is unaltered!',Level=20)
          DEALLOCATE(Cols0,Rows0)
          InitDone = .FALSE.
          RETURN
        END IF
      END IF

      IF( SIZE(A % Rows) /= SIZE(Rows0) ) THEN
        CALL Fatal('CRS_ChangeTopology','This routine assumes constant number of rows!')
      END IF

      CALL Info('CRS_ChangeTopology','New matrix non-zeros: '//I2S(n),Level=12)

      DO ivec=1,5
        NULLIFY(Aold)
        SELECT CASE(ivec)
        CASE( 1 )
          Aold => A % BulkValues
        CASE( 2 )
          Aold => A % MassValues
        CASE( 3 )
          Aold => A % DampValues
        CASE( 4 )
          Aold => A % BulkMassValues
        CASE( 5 )
          Aold => A % BulkDampValues
        END SELECT

        IF( .NOT. ASSOCIATED(Aold) ) CYCLE

        NULLIFY(Anew)
        ALLOCATE(Anew(n))
        Anew = 0.0_dp

        DO i=1,A % NumberOfRows
          DO j = Rows0(i), Rows0(i+1)-1
            k = Cols0(j)
            DO j2 = A % Rows(i), A % Rows(i+1)-1
              k2 = A % Cols(j2)
              IF( k == k2 ) THEN
                Anew(j2) = Aold(j)
                EXIT
              END IF
            END DO
          END DO
        END DO

        DEALLOCATE( Aold )

        SELECT CASE(ivec)
        CASE( 1 )
          A % BulkValues => Anew
        CASE( 2 )
          A % MassValues => Anew
        CASE( 3 )
          A % DampValues => Anew
        CASE( 4 )
          A % BulkMassValues => Anew
        CASE( 5 )
          A % BulkDampValues => Anew
        END SELECT

        CALL Info('CRS_ChangeTopology','Done changing matrix '//I2S(n)//' topology',Level=20)


      END DO

      DEALLOCATE(Cols0,Rows0)
      InitDone = .FALSE.

      A % ndeg = -1

      ! Any block CRS view describes the old sparsity pattern and is now wrong.
      CALL CRS_FreeBlockCRS( A )

      CALL Info('CRS_ChangeTopology','Matrix topology changed',Level=30)
    END IF

  END SUBROUTINE CRS_ChangeTopology

!------------------------------------------------------------------------------
!> Check that matrix has a repeating block of size "dofs" that can be
!> utilized in Matrix-Vector products, for example.
!------------------------------------------------------------------------------
  FUNCTION CRS_CheckStructuredDofs( A, dofs) RESULT ( Failed )
!------------------------------------------------------------------------------
    TYPE(Matrix_t), INTENT(IN) :: A                !< Structure holding matrix
    INTEGER :: dofs                                !< Size of dense block to be tested
    LOGICAL :: Failed
!------------------------------------------------------------------------------
    INTEGER, POINTER  CONTIG :: Cols(:),Rows(:)
    INTEGER :: i,j,k,n,m
!------------------------------------------------------------------------------
    n = A % NumberOfRows
    Rows   => A % Rows
    Cols   => A % Cols

    Failed = .FALSE.
    DO i=1,n
      DO j=Rows(i),Rows(i+1)-1,dofs
        DO k=1,dofs-1
          IF( Cols(j+k)-Cols(j) /= k ) THEN
            Failed = .TRUE.
            EXIT
          END IF
        END DO
      END DO
    END DO

  END FUNCTION CRS_CheckStructuredDofs




END MODULE CRSMatrix
!------------------------------------------------------------------------------

!> \} ElmerLib

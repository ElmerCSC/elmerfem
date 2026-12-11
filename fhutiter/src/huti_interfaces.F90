!/*****************************************************************************/
! *
! *  Elmer, A Finite Element Software for Multiphysical Problems
! *
! *  SPDX-FileCopyrightText: 1995- CSC - IT Center for Science Ltd.
! *
! * SPDX-License-Identifier: LGPL-2.1-or-later
! *
! *****************************************************************************/
!
!/******************************************************************************
! *
! *  Authors: Sami Ilvonen, Mikko Byckling
! *
! *  Original Date: 26 Feb 2014
! *
! *****************************************************************************/

! Module that provides the interfaces for procedure pointers that used in 
! solvers

#include "huti_fdefs.h"

MODULE huti_interfaces
  IMPLICIT NONE

  ABSTRACT INTERFACE
     SUBROUTINE mv_iface_s(x, r, ipar)
       IMPLICIT NONE
       REAL, DIMENSION(*) :: x, r
       INTEGER, DIMENSION(*) :: ipar
     END SUBROUTINE mv_iface_s

     SUBROUTINE pc_iface_s(p, b, ipar)
       IMPLICIT NONE
       REAL, DIMENSION(*) :: p, b
       INTEGER, DIMENSION(*) :: ipar
     END SUBROUTINE pc_iface_s

     FUNCTION dotp_iface_s(n, x, xinc, y, yinc) RESULT(res)
       IMPLICIT NONE
       INTEGER :: n, xinc, yinc
       REAL, DIMENSION(*) :: x, y
       REAL :: res
     END FUNCTION dotp_iface_s

     FUNCTION norm_iface_s(n, b, k) RESULT(res)
       IMPLICIT NONE
       INTEGER :: n, k
       REAL, DIMENSION(*) :: b
       REAL :: res
     END FUNCTION norm_iface_s
       
     FUNCTION stopc_iface_s(x, b, r, ipar, dpar) RESULT(res)
       IMPLICIT NONE
       REAL, DIMENSION(*) :: x, b, r
       INTEGER, DIMENSION(*) :: ipar
       DOUBLE PRECISION, DIMENSION(*) :: dpar
       REAL :: res
     END FUNCTION stopc_iface_s

     SUBROUTINE mv_iface_d(x, r, ipar)
       IMPLICIT NONE
       DOUBLE PRECISION, DIMENSION(*) :: x, r
       INTEGER, DIMENSION(*) :: ipar
     END SUBROUTINE mv_iface_d

     SUBROUTINE pc_iface_d(p, b, ipar)
       IMPLICIT NONE
       DOUBLE PRECISION, DIMENSION(*) :: p, b
       INTEGER, DIMENSION(*) :: ipar
     END SUBROUTINE pc_iface_d

     FUNCTION dotp_iface_d(n, x, xinc, y, yinc) RESULT(res)
       IMPLICIT NONE
       INTEGER :: n, xinc, yinc
       DOUBLE PRECISION, DIMENSION(*) :: x, y
       DOUBLE PRECISION :: res
     END FUNCTION dotp_iface_d

     FUNCTION norm_iface_d(n, b, k) RESULT(res)
       IMPLICIT NONE
       INTEGER :: n, k
       DOUBLE PRECISION, DIMENSION(*) :: b
       DOUBLE PRECISION :: res
     END FUNCTION norm_iface_d
       
     FUNCTION stopc_iface_d(x, b, r, ipar, dpar) RESULT(res)
       IMPLICIT NONE
       DOUBLE PRECISION, DIMENSION(*) :: x, b, r
       INTEGER, DIMENSION(*) :: ipar
       DOUBLE PRECISION, DIMENSION(*) :: dpar
       DOUBLE PRECISION res
     END FUNCTION stopc_iface_d

     SUBROUTINE mv_iface_c(x, r, ipar)
       IMPLICIT NONE
       COMPLEX, DIMENSION(*) :: x, r
       INTEGER, DIMENSION(*) :: ipar
     END SUBROUTINE mv_iface_c

     SUBROUTINE pc_iface_c(p, b, ipar)
       IMPLICIT NONE
       COMPLEX, DIMENSION(*) :: p, b
       INTEGER, DIMENSION(*) :: ipar
     END SUBROUTINE pc_iface_c

     FUNCTION dotp_iface_c(n, x, xinc, y, yinc) RESULT(res)
       IMPLICIT NONE
       INTEGER :: n, xinc, yinc
       COMPLEX, DIMENSION(*) :: x, y
       COMPLEX :: res
     END FUNCTION dotp_iface_c

     FUNCTION norm_iface_c(n, b, k) RESULT(res)
       IMPLICIT NONE
       INTEGER :: n, k
       COMPLEX, DIMENSION(*) :: b
       REAL :: res
     END FUNCTION norm_iface_c
       
     FUNCTION stopc_iface_c(x, b, r, ipar, dpar) RESULT(res)
       IMPLICIT NONE
       COMPLEX, DIMENSION(*) :: x, b, r
       INTEGER, DIMENSION(*) :: ipar
       DOUBLE PRECISION, DIMENSION(*) :: dpar
       REAL :: res
     END FUNCTION stopc_iface_c

     SUBROUTINE mv_iface_z(x, r, ipar)
       IMPLICIT NONE
       DOUBLE COMPLEX, DIMENSION(*) :: x, r
       INTEGER, DIMENSION(*) :: ipar
     END SUBROUTINE mv_iface_z

     SUBROUTINE pc_iface_z(p, b, ipar)
       IMPLICIT NONE
       DOUBLE COMPLEX, DIMENSION(*) :: p, b
       INTEGER, DIMENSION(*) :: ipar
     END SUBROUTINE pc_iface_z

     FUNCTION dotp_iface_z(n, x, xinc, y, yinc) RESULT(res)
       IMPLICIT NONE
       INTEGER :: n, xinc, yinc
       DOUBLE COMPLEX, DIMENSION(*) :: x, y
       DOUBLE COMPLEX :: res
     END FUNCTION dotp_iface_z

     FUNCTION norm_iface_z(n, b, k) RESULT(res)
       IMPLICIT NONE
       INTEGER :: n, k
       DOUBLE COMPLEX, DIMENSION(*) :: b
       DOUBLE PRECISION :: res
     END FUNCTION norm_iface_z
       
     FUNCTION stopc_iface_z(x, b, r, ipar, dpar) RESULT(res)
       IMPLICIT NONE
       DOUBLE COMPLEX, DIMENSION(*) :: x, b, r
       INTEGER, DIMENSION(*) :: ipar
       DOUBLE PRECISION, DIMENSION(*) :: dpar
       DOUBLE PRECISION :: res
     END FUNCTION stopc_iface_z

  END INTERFACE

  ! Iterator call, single precision
    ABSTRACT INTERFACE
        SUBROUTINE huti_itercall_s(x, b, ipar, dpar, work, &
                             mvfun, pcondfun, pcondrfun, dotfun, normfun, stopcfun )
            IMPORT :: mv_iface_s, pc_iface_s, dotp_iface_s, norm_iface_s, stopc_iface_s
            IMPLICIT NONE

            PROCEDURE(mv_iface_s), POINTER :: mvfun
            PROCEDURE(pc_iface_s), POINTER :: pcondfun, pcondrfun
            PROCEDURE(dotp_iface_s), POINTER :: dotfun
            PROCEDURE(norm_iface_s), POINTER :: normfun
            PROCEDURE(stopc_iface_s), POINTER :: stopcfun

            INTEGER, DIMENSION(HUTI_IPAR_DFLTSIZE) :: ipar
            REAL, DIMENSION(HUTI_NDIM) :: x, b
            DOUBLE PRECISION, DIMENSION(HUTI_DPAR_DFLTSIZE) :: dpar
            REAL, DIMENSION(HUTI_WRKDIM,HUTI_NDIM) :: work
        END SUBROUTINE huti_itercall_s

        SUBROUTINE huti_itercall_d(x, b, ipar, dpar, work, &
                             mvfun, pcondfun, pcondrfun, dotfun, normfun, stopcfun )
            IMPORT :: mv_iface_d, pc_iface_d, dotp_iface_d, norm_iface_d, stopc_iface_d
            IMPLICIT NONE

            PROCEDURE(mv_iface_d), POINTER :: mvfun
            PROCEDURE(pc_iface_d), POINTER :: pcondfun, pcondrfun
            PROCEDURE(dotp_iface_d), POINTER :: dotfun
            PROCEDURE(norm_iface_d), POINTER :: normfun
            PROCEDURE(stopc_iface_d), POINTER :: stopcfun

            INTEGER, DIMENSION(HUTI_IPAR_DFLTSIZE) :: ipar
            DOUBLE PRECISION, DIMENSION(HUTI_NDIM) :: x, b
            DOUBLE PRECISION, DIMENSION(HUTI_DPAR_DFLTSIZE) :: dpar
            DOUBLE PRECISION, DIMENSION(HUTI_WRKDIM,HUTI_NDIM) :: work
        END SUBROUTINE huti_itercall_d

        SUBROUTINE huti_itercall_c(x, b, ipar, dpar, work, &
                             mvfun, pcondfun, pcondrfun, dotfun, normfun, stopcfun )
            IMPORT :: mv_iface_c, pc_iface_c, dotp_iface_c, norm_iface_c, stopc_iface_c
            IMPLICIT NONE
            PROCEDURE(mv_iface_c), POINTER :: mvfun
            PROCEDURE(pc_iface_c), POINTER :: pcondfun, pcondrfun
            PROCEDURE(dotp_iface_c), POINTER :: dotfun
            PROCEDURE(norm_iface_c), POINTER :: normfun
            PROCEDURE(stopc_iface_c), POINTER :: stopcfun

            INTEGER, DIMENSION(HUTI_IPAR_DFLTSIZE) :: ipar
            COMPLEX, DIMENSION(HUTI_NDIM) :: x, b
            DOUBLE PRECISION, DIMENSION(HUTI_DPAR_DFLTSIZE) :: dpar
            COMPLEX, DIMENSION(HUTI_WRKDIM,HUTI_NDIM) :: work
        END SUBROUTINE huti_itercall_c

        SUBROUTINE huti_itercall_z(x, b, ipar, dpar, work, &
                             mvfun, pcondfun, pcondrfun, dotfun, normfun, stopcfun )
            IMPORT :: mv_iface_z, pc_iface_z, dotp_iface_z, norm_iface_z, stopc_iface_z
            IMPLICIT NONE
            PROCEDURE(mv_iface_z), POINTER :: mvfun
            PROCEDURE(pc_iface_z), POINTER :: pcondfun, pcondrfun
            PROCEDURE(dotp_iface_z), POINTER :: dotfun
            PROCEDURE(norm_iface_z), POINTER :: normfun
            PROCEDURE(stopc_iface_z), POINTER :: stopcfun

            INTEGER, DIMENSION(HUTI_IPAR_DFLTSIZE) :: ipar
            DOUBLE COMPLEX, DIMENSION(HUTI_NDIM) :: x, b
            DOUBLE PRECISION, DIMENSION(HUTI_DPAR_DFLTSIZE) :: dpar
            DOUBLE COMPLEX, DIMENSION(HUTI_WRKDIM,HUTI_NDIM) :: work
        END SUBROUTINE huti_itercall_z
    END INTERFACE
END MODULE huti_interfaces

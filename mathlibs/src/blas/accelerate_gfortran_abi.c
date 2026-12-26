/*****************************************************************************
 *  Elmer, A Finite Element Software for Multiphysical Problems
 *
 *  Copyright 1st April 1995 - , CSC - IT Center for Science Ltd., Finland
 *
 *  Licensed under the GNU Lesser General Public License v2.1 or later.
 *
 *  macOS Apple Accelerate.framework + GNU Fortran (-fno-f2c) complex dot
 *  product ABI bridge. Accelerate's legacy Fortran BLAS symbols (zdotc_,
 *  zdotu_, cdotc_, cdotu_) use the f2c hidden return-pointer convention,
 *  whereas GNU Fortran expects register return, causing SIGSEGV or ARPACK
 *  ZNAUPD -9 failures across all 47 complex solver tests on macOS.
 *  Forwarding through CBLAS void-subroutine entry points resolves the ABI.
 *****************************************************************************/

extern void cblas_zdotc_sub(const int n, const void *x, const int incx,
                            const void *y, const int incy, void *dotc);
extern void cblas_zdotu_sub(const int n, const void *x, const int incx,
                            const void *y, const int incy, void *dotu);
extern void cblas_cdotc_sub(const int n, const void *x, const int incx,
                            const void *y, const int incy, void *dotc);
extern void cblas_cdotu_sub(const int n, const void *x, const int incx,
                            const void *y, const int incy, void *dotu);

double _Complex zdotc_(const int *n, const double _Complex *x, const int *incx,
                       const double _Complex *y, const int *incy) {
  double _Complex res = 0.0;
  cblas_zdotc_sub(*n, x, *incx, y, *incy, &res);
  return res;
}

double _Complex zdotu_(const int *n, const double _Complex *x, const int *incx,
                       const double _Complex *y, const int *incy) {
  double _Complex res = 0.0;
  cblas_zdotu_sub(*n, x, *incx, y, *incy, &res);
  return res;
}

float _Complex cdotc_(const int *n, const float _Complex *x, const int *incx,
                      const float _Complex *y, const int *incy) {
  float _Complex res = 0.0f;
  cblas_cdotc_sub(*n, x, *incx, y, *incy, &res);
  return res;
}

float _Complex cdotu_(const int *n, const float _Complex *x, const int *incx,
                      const float _Complex *y, const int *incy) {
  float _Complex res = 0.0f;
  cblas_cdotu_sub(*n, x, *incx, y, *incy, &res);
  return res;
}

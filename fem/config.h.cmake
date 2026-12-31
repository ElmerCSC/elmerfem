/* Don't use multiline c-style comments */

#ifndef CONFIG_H_FEM
#define CONFIG_H_FEM

/* This is for easier transition to new bindings */
#ifdef USE_ISO_C_BINDINGS
#define FC_FUNC(name, NAME) name
#define FC_FUNC_(name, NAME) name
#endif

#cmakedefine ELMER_FEM_VERSION "${ELMER_FEM_VERSION}"
#cmakedefine ELMER_FEM_REVISION "${ELMER_FEM_REVISION}"
#cmakedefine ELMER_FEM_BRANCH "${ELMER_FEM_BRANCH}"
#cmakedefine ELMER_FEM_COMPILATIONDATE "${ELMER_FEM_COMPILATIONDATE}"
#cmakedefine HAVE_INTTYPES_H
#cmakedefine ELMER_SOLVER_HOME "${ELMER_SOLVER_HOME}"

#cmakedefine OFF_KIND @OFF_KIND@

/* These require more work */
#cmakedefine STDCALLBULL @FC_STDCALLBULL@

#define STDCALLBULL

#define HAVE_ARPACK
#define HAVE_BLAS
/* Define to 1 if you have the `dlclose' function. */
#define HAVE_DLCLOSE

/* Define to 1 if you have the `dlerror' function. */
#define HAVE_DLERROR

/* Define to 1 if you have the `dlopen' function. */
#define HAVE_DLOPEN

/* Define if your system has dlopen, dlsym, dlerror, and dlclose for dynamic */
/* linking */
#cmakedefine HAVE_DLOPEN_API

/* Define if you have quad precision real numbers. */
/* define HAVE_QP */
#cmakedefine HAVE_QP

/* Define if your system has LoadLibrary API (e.g. WIN32)*/
#cmakedefine HAVE_LOADLIBRARY_API

/* Define to 1 if you have the `dlsym' function. */
#cmakedefine HAVE_DLSYM

/* Define if your system has dyld for dynamic linking */
#cmakedefine HAVE_DYLD_API

/* Define to 1 if you have the `fseeko' function. */
#define HAVE_FSEEKO

/* Define to 1 if you have the `ftello' function. */
#define HAVE_FTELLO

/* Does the fortran environment implement etime */
#define HAVE_F_ETIME

/* Does the fortran environment implement flush */
#define HAVE_F_FLUSH

/* Define if you have a HUTI library. */
#define HAVE_HUTI

/* Define if you have a HYPRE library. */
/* define HAVE_HYPRE */
#cmakedefine HAVE_HYPRE

/* Define if the linked HYPRE library was configured --with-cuda. */
#cmakedefine HAVE_HYPRE_CUDA

/* Define if you have a MKL library */
#cmakedefine HAVE_MKL

/* Define if you have a CPardiso solver from MKL */
#cmakedefine HAVE_CPARDISO

/* Define if you have a CHOLMOD library */
#cmakedefine HAVE_CHOLMOD

/* Define if you have NVIDIA's cuDSS GPU sparse direct solver */
#cmakedefine HAVE_CUDSS
#cmakedefine ELMER_CUDSS_COMMLAYER_NAME @ELMER_CUDSS_COMMLAYER_NAME@

/* Define if you have LAPACK library. */
#define HAVE_LAPACK

/* Define to 1 if you have the `dl' library (-ldl). */
#define HAVE_LIBDL

/* Define if you have a MATC library. */
#define HAVE_MATC

/* ... */
#define HAVE_MPI

#define ELMER_STRIP(x) ELMER_UNWRAP x
#define ELMER_UNWRAP(content) content

/* Macro expansions based on compiler OpenMP feature support */
#if defined(_OPENMP) && _OPENMP >= 201511
/* OpenMP 4.5 or newer */
#define ELMER_OMP !$OMP
#define ELMER_OMP_SIMD !$OMP SIMD
#define ELMER_OMP_SIMD_CLAUSE(clauses) !$OMP SIMD ELMER_STRIP(clauses)
#define ELMER_OMP_DECLARE_SIMD !$OMP DECLARE SIMD
#define ELMER_LINEAR_REF(var) LINEAR(REF(var))
#elif defined(_OPENMP) && _OPENMP >= 201307
/* OpenMP 4.0 or newer */
#define ELMER_OMP !$OMP
#define ELMER_OMP_SIMD !$OMP SIMD ELMER_STRIP(clauses)
#define ELMER_OMP_SIMD_CLAUSE(clauses) !$OMP SIMD ELMER_STRIP(clauses)
#define ELMER_OMP_DECLARE_SIMD !$OMP DECLARE SIMD
#define ELMER_LINEAR_REF(var)
#else
/* older versions or no OpenMP */
#define ELMER_OMP !
#define ELMER_OMP_SIMD !DIR$ IVDEP
#define ELMER_OMP_SIMD_CLAUSE(clauses) !DIR$ IVDEP
#define ELMER_OMP_DECLARE_SIMD !
#define ELMER_LINEAR_REF(var)
#endif

/* LFortran does not expand macros within an expanded !$OMP line, so ELMER_STRIP would remain */
#if defined(__LFORTRAN__)
#undef ELMER_OMP_SIMD_CLAUSE
#define ELMER_OMP_SIMD_CLAUSE(clauses) !DIR$ IVDEP
#endif

#cmakedefine HAVE_AMGX
#cmakedefine HAVE_ROCALUTION

/* Define if you have a MUMPS library. */
/* define HAVE_MUMPS */
#cmakedefine HAVE_MUMPS

/* define HAVE_MUMPS_DIST_RHS: Mumps 5.3+ distributed right-hand side */
#cmakedefine HAVE_MUMPS_DIST_RHS

/* Define if you have a PARPACK library. */
#define HAVE_PARPACK

/* Define to 1 if you have the <stdint.h> header file. */
#define HAVE_STDINT_H

/* Define to 1 if you have the <stdlib.h> header file. */
#define HAVE_STDLIB_H

/* Define to 1 if you have the <strings.h> header file. */
#define HAVE_STRINGS_H

/* Define to 1 if you have the <string.h> header file. */
#define HAVE_STRING_H

/* Define to 1 if you have the <sys/stat.h> header file. */
#define HAVE_SYS_STAT_H

/* Define to 1 if you have the <sys/types.h> header file. */
#define HAVE_SYS_TYPES_H

/* Define if you have a UMFPACK library. */
#cmakedefine HAVE_UMFPACK

/* Define to the Fortran type that matches SuiteSparse_long. */
#cmakedefine UMFPACK_LONG_FORTRAN_TYPE @UMFPACK_LONG_FORTRAN_TYPE@

/* Define to 1 if you have the <unistd.h> header file. */
#define HAVE_UNISTD_H

/* Detected platform. */
#define LINUX

/* Name of package */
#cmakedefine PACKAGE @PACKAGE@

/* Define to the full name of this package. */
#cmakedefine PACKAGE_NAME @PACKAGE_NAME@

/* Define to the version of this package. */
#cmakedefine PACKAGE_VERSION @PACKAGE_VERSION@

/* Shared lib filename extension */
#cmakedefine SHL_EXTENSION "@SHL_EXTENSION@"

/* MMG: HAVE_MMG/HAVE_PARMMG come from ADD_DEFINITIONS() in the top-level
   CMakeLists.txt (needed project-wide, e.g. by elmerice/Solvers, which
   doesn't use this config.h), not redefined here to avoid duplicate
   macro-definition warnings. */

#define ELMER_LINKTYP ${ELMER_LINKTYP}
#define ENABLE_DYNAMIC_LINKING 1

#cmakedefine CONTIG ${FC_CONTIG}


/* Have these defined only for debugging or optimization purposes */
/* #define DEVEL_LISTCOUNTER */
#define DEVEL_LISTUSAGE
/* #define DEVEL_KEYWORDMISSES */


#cmakedefine HAVE_LUA

#cmakedefine HAVE_ZOLTAN

#cmakedefine HAVE_EXTOPTIM 

#cmakedefine HAVE_ADIOS2

#endif

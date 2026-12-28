/*****************************************************************************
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
! ******************************************************************************
! *
! *  Utilities for dynamic loading of user functions, and other operating
! *  system interfaces.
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

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
/* #include <elmer/matc.h> maybe in the future */

/* eg. FC_CHAR_PTR and FC_FUNC is defined here */

#include "../config.h"

#if defined(WIN32) || defined(MINGW32)
#  include <direct.h>
#  include <windows.h>
#define ELMER_PATH_SEPARATOR ";"
#else
#include <strings.h>
#  include <dlfcn.h>
#  include <sys/stat.h>
#  include <unistd.h>
#  ifdef __APPLE__
#    include <mach-o/dyld.h>
#  endif
#define ELMER_PATH_SEPARATOR ":"
#endif

#define MAX_PATH_LEN 512
#define ERROR_BUF_LEN 10*MAX_PATH_LEN

/* pc needs more bits on 64bit arch  */
#ifdef ARCH_32_BITS
#define f_ptr int32_t *
#else
#define f_ptr int64_t *
#endif

/*#if defined(MINGW32)*/
/*--------------------------------------------------------------------------
  work around mingw rxvt shell stdio/err buffering troubles
  -------------------------------------------------------------------------*/
/*void STDCALLBULL FC_FUNC_(set_stdio_bufs,SET_STDIO_BUFS) ()*/
/*[>void set_stdio_bufs_()<]*/
/*{*/
   /*setvbuf( stdout, NULL, _IOLBF, 2048 );*/
   /*setvbuf( stderr, NULL, _IONBF, 2048 );*/
/*}*/
/*#endif*/

/*--------------------------------------------------------------------------
  This routine will return the home directory of elmer solver.
  -------------------------------------------------------------------------*/
#ifdef USE_ISO_C_BINDINGS
void STDCALLBULL getsolverhome( char *solverDir, int *len)
#else
void STDCALLBULL FC_FUNC(getsolverhome,GETSOLVERHOME)
     ( char *solverDir, int *len)
#endif
{
  *len = 0;

  char *elmer_home = getenv("ELMER_HOME");

  if(elmer_home != NULL) {
    /* Return solver home relative to ELMER_HOME*/
#if defined(WIN32) || defined(MINGW32)
    _snprintf(solverDir, MAX_PATH_LEN, "%s\\share\\elmersolver", elmer_home);
#else
    snprintf(solverDir, MAX_PATH_LEN, "%s/share/elmersolver", elmer_home);
#endif
    *len = strlen(elmer_home) + 18;
    if(*len > MAX_PATH_LEN) *len = MAX_PATH_LEN;
    return;
  }

#if defined(WIN32) || defined(MINGW32)
  static char appPath[MAX_PATH_LEN] = "";
  static char appDir[MAX_PATH_LEN] = "";
  char *exeName = NULL;
  int n = 0;

  /* Get the full module file name  */
  if(GetModuleFileName(NULL, appPath, MAX_PATH_LEN) == 0) return;
  exeName = strrchr(appPath, '\\');
  if(exeName == NULL) return;
  n = (int)(exeName - appPath);
  if(n < 0) return; /* play safe */
  if(n > MAX_PATH_LEN) n = MAX_PATH_LEN;

  /* This is where the executable resides */
  strncpy(appDir, appPath, n);

  /* Return solver home relative to appDir */
  _snprintf(solverDir, MAX_PATH_LEN, "%s\\..\\share\\elmersolver", appDir);
  *len = n + 21;
  if(*len > MAX_PATH_LEN) *len = MAX_PATH_LEN;
#else

  /* Use the directory defined in config.h */
  snprintf(solverDir, MAX_PATH_LEN, "%s", ELMER_SOLVER_HOME);
  *len = strlen(ELMER_SOLVER_HOME);
  if(*len > MAX_PATH_LEN) *len = MAX_PATH_LEN;
#endif
}

/*--------------------------------------------------------------------------
  Return the directory holding the running executable, without a trailing
  separator.  ElmerSolver spawns ViewFactors and Radiators when the radiation
  factor files are missing; resolving those through PATH picks up whichever
  build happens to come first there, which need not be the one this solver was
  built or installed with.  Both live in the same directory as ElmerSolver
  itself -- fem/src in a build tree, bin/ once installed -- so that is what to
  ask for.  *len is left 0 when the path cannot be determined, and the caller
  is then expected to fall back to the bare command name.
  -------------------------------------------------------------------------*/
#ifdef USE_ISO_C_BINDINGS
void STDCALLBULL getexedir( char *exeDir, int *len )
#else
void STDCALLBULL FC_FUNC(getexedir,GETEXEDIR) ( char *exeDir, int *len )
#endif
{
  char path[MAX_PATH_LEN];
  char *sep = NULL;
  int n = 0;

  *len = 0;

#if defined(WIN32) || defined(MINGW32)
  n = (int)GetModuleFileName( NULL, path, MAX_PATH_LEN );
  if( n <= 0 || n >= MAX_PATH_LEN ) return;
  path[n] = '\0';
  sep = strrchr( path, '\\' );
  if( sep == NULL ) sep = strrchr( path, '/' );
#elif defined(__APPLE__)
  {
    uint32_t bufsize = MAX_PATH_LEN;
    if( _NSGetExecutablePath( path, &bufsize ) != 0 ) return;
    path[MAX_PATH_LEN-1] = '\0';
    sep = strrchr( path, '/' );
  }
#else
  n = (int)readlink( "/proc/self/exe", path, MAX_PATH_LEN-1 );
  if( n <= 0 ) return;
  path[n] = '\0';
  sep = strrchr( path, '/' );
#endif

  if( sep == NULL ) return;

  n = (int)(sep - path);
  if( n <= 0 || n > MAX_PATH_LEN ) return;

  strncpy( exeDir, path, n );
  *len = n;
}

/*--------------------------------------------------------------------------
  This routine will create a directory given name of the directory.
  -------------------------------------------------------------------------*/
#ifdef USE_ISO_C_BINDINGS
void STDCALLBULL makedirectory(char *Name)
#else
void STDCALLBULL FC_FUNC(makedirectory,MAKEDIRECTORY)
     (char *Name)
#endif
{
#if defined(WIN32) || defined(MINGW32)
    if ( _mkdir( Name ) != 0 ) {
#else
    if ( mkdir( Name, 0750 ) != 0 ) {
//      chmod( Name, 0750 );
#endif
    }
}

#ifdef OBSOLITE
#ifndef USE_ISO_C_BINDINGS
/*--------------------------------------------------------------------------
  This routine execute a operating system command.
  -------------------------------------------------------------------------*/
void STDCALLBULL FC_FUNC(systemc,SYSTEMC) ( char *str )
{
   system( str );
}

/*--------------------------------------------------------------------------
  This routine will return value of a environment variable to a
  given string variable.
  -------------------------------------------------------------------------*/
void STDCALLBULL FC_FUNC(envir,ENVIR) (char *Name, char *Value, int *len)
{
    if ( getenv( Name ) ) {
      strncpy( Value,(char *)getenv(Name), MAX_PATH_LEN );
      *len = strlen( Value );
    } else {
      *len = 0;
      *Value = '\0';
    }
}
#endif
#endif /* OBSOLITE */

/*--------------------------------------------------------------------------
  Set or clear ELMER_NO_MPI in the process environment.  Used by
  RadiationFactors before/after spawning ViewFactors or Radiators so the
  child does not try to join the parent's MPI job via inherited PMI vars.
  Avoids shell-syntax tricks (VAR=1 cmd) that do not work on Windows.
  ---------------------------------------------------------------------------*/
void elmersetnompi( int *set )
{
#ifdef _WIN32
    _putenv( *set ? "ELMER_NO_MPI=1" : "ELMER_NO_MPI=" );
#else
    if ( *set )
        setenv( "ELMER_NO_MPI", "1", 1 );
    else
        unsetenv( "ELMER_NO_MPI" );
#endif
}

/*--------------------------------------------------------------------------
  Sleep for the given number of milliseconds.
  ---------------------------------------------------------------------------*/
void elmersleep( int *msec )
{
#if defined(WIN32) || defined(MINGW32)
    Sleep( *msec );
#else
    usleep( 1000 * *msec );
#endif
}

/*--------------------------------------------------------------------------
  Disable hwloc's "gl" discovery component before MPI_Init.  The component
  probes X displays via NV-CONTROL (XOpenDisplay) only to attach display
  objects to GPUs; nothing in MPI binding/mapping or Elmer uses them.  On
  Wayland desktops (e.g. Ubuntu 26.04) the probe can hang when the MPI library
  discovers the topology in-process, i.e. singleton runs without mpiexec.
  A user-provided HWLOC_COMPONENTS (even empty) is left untouched, which also
  serves as the opt-out.  No-op on Windows (no X, no gl plugin).  On macOS the
  usual hwloc builds have no gl plugin, so the variable is simply ignored.
  ---------------------------------------------------------------------------*/
void elmerhwlocnogl( void )
{
#if !defined(_WIN32) && !defined(WIN32) && !defined(MINGW32)
    if ( !getenv( "HWLOC_COMPONENTS" ) )
        setenv( "HWLOC_COMPONENTS", "-gl", 0 );
#endif
}

/*--------------------------------------------------------------------------
  Internal: convert function names into to fortran mangled form for dynamical
  loading
  ---------------------------------------------------------------------------*/
static void STDCALLBULL fortranMangle(char *orig, char *mangled)
{
  int uscore, i;

  strcpy( mangled, orig );

  if(ELMER_LINKTYP == 1 || ELMER_LINKTYP == 3 || ELMER_LINKTYP == 4)
  {
    for( i=0 ; i<strlen(mangled) ; i++ ) /* to lower case */
    {
      if ( mangled[i] >= 'A'  && mangled[i] <= 'Z' )
        mangled[i] += 'a' - 'A';
    }
  }
  if(ELMER_LINKTYP == 2)
  {
    for( i=0; i<strlen(mangled); i++ ) /* to upper case */
    {
      if ( mangled[i] >= 'a'  && mangled[i] <= 'z' )
        mangled[i] += 'A' - 'a';
    }
  }

  if(ELMER_LINKTYP == 1) /* underscore */
  {
      strcat( mangled, "_" );
  }
  else if(ELMER_LINKTYP == 4) /* 1-2 underscores  */
  {
    uscore = 0;
    for( i=0; i<strlen(mangled); i++ )
      if(mangled[i] == '_')
        uscore++;

    if(uscore == 0)
    {
      strcat( mangled, "_" );
    }
    else
    {
      strcat( mangled, "__" );
    }
  }

}

/*--------------------------------------------------------------------------
  INTERNAL: Appends two paths with slash checking
  Args: path1, path2 - string to join
 -------------------------------------------------------------------------*/
static void STDCALLBULL append_path(char *path1, char *path2)
{
    size_t len1;

    len1 = strnlen(path1, 2*MAX_PATH_LEN);
#if defined(WIN32) || defined(MINGW)
    if (path1[len1-1] != '\\') {
        strncat(path1, "\\", 2*MAX_PATH_LEN-1);
    }
#else
    if (path1[len1-1] != '/') {
        strncat(path1, "/", 2*MAX_PATH_LEN-1);
    }
#endif
    strncat(path1, path2, 2*MAX_PATH_LEN-1);
}

/*--------------------------------------------------------------------------
  INTERNAL: Tries to open library with dlopen, first without
            any extensions and then with SHL_EXTENSION.
  Args: Libname - name of the library file
        Handle - handle to the dl, NULL if fails
        error_buf - string buffer for error messages
 -------------------------------------------------------------------------*/
static void STDCALLBULL try_dlopen(char *LibName, void **Handle, char *errorBuf)
{
    static char dl_names[2][2*MAX_PATH_LEN];
    char error_tmp[MAX_PATH_LEN];
    int i;

    strncpy(dl_names[0], LibName, 2*MAX_PATH_LEN);
    strncpy(dl_names[1], LibName, 2*MAX_PATH_LEN);

    strncat(dl_names[1], SHL_EXTENSION, MAX_PATH_LEN-1);

    for (i = 0; i < 2; i++) {
#ifdef HAVE_DLOPEN_API
        if ((*Handle = dlopen(dl_names[i], RTLD_NOW)) == NULL) {
            strncat(errorBuf, dlerror(), MAX_PATH_LEN-1);
            strncat(errorBuf, "\n", MAX_PATH_LEN-1);
        } else {
            break;
        }
#elif defined(HAVE_LOADLIBRARY_API)
        if ((*Handle = LoadLibrary(dl_names[i])) == NULL) {
            sprintf(error_tmp, "Can not find %s.\n", dl_names[i]);
            strncat(errorBuf, error_tmp, ERROR_BUF_LEN-1);
        } else {
            break;
        }
#endif
    }
}

/*--------------------------------------------------------------------------
  INTERNAL: Parses the search path and tries to open a solver.
            First search is done without any path prefixes.
  Args: SearchPath - colon separated list of search paths
        Library - name of the library file to be opened
        Handle - handle to the dl file, NULL if fails
        error_buf - string buffer for error messages
 --------------------------------------------------------------------------*/
static void STDCALLBULL
try_open_solver(char *SearchPath, char *Library, void **Handle, char *errorBuf)
{
    static char CurrentLib[2*MAX_PATH_LEN];
    char *tok;

    /* Try to open first without any prefixes */
    try_dlopen(Library, Handle, errorBuf);

    /* and then using the provided paths */
    if (*Handle == NULL) {

        tok = strtok(SearchPath, ELMER_PATH_SEPARATOR);
        while (tok != NULL) {
            strncpy(CurrentLib, tok, 2*MAX_PATH_LEN);
            append_path(CurrentLib, Library);

            try_dlopen(CurrentLib, Handle, errorBuf);
            if (*Handle != NULL)
                break;
            tok = strtok(NULL, ELMER_PATH_SEPARATOR);
        }
    }
}

/*--------------------------------------------------------------------------
  This routine will return address of a function given path to a dynamically
  loaded library and name of the routine.
  -------------------------------------------------------------------------*/
#ifdef USE_ISO_C_BINDINGS
void *STDCALLBULL loadfunction_c( int *Quiet, int *abort_not_found,
        char *Library, char *Name, int *mangle )
#else
void *STDCALLBULL FC_FUNC(loadfunction,LOADFUNCTION) ( int *Quiet, int *abort_not_found,
                                    char *Library, char *Name, int *mangle )
#endif
{
/*--------------------------------------------------------------------------*/
   void (*Function)(),*Handle;
   char *cptr;
   static char ElmerLib[2*MAX_PATH_LEN], NewLibName[3*MAX_PATH_LEN],
               NewName[MAX_PATH_LEN], ErrorBuffer[ERROR_BUF_LEN];
/*--------------------------------------------------------------------------*/
   static char appPath[MAX_PATH_LEN] = "";
   char *exeName = NULL;
   int n = 0;
/*--------------------------------------------------------------------------*/
   memset(appPath, 0, MAX_PATH_LEN);
   memset(ElmerLib, 0, 2*MAX_PATH_LEN);
   memset(NewLibName, 0, 3*MAX_PATH_LEN);
   memset(NewName, 0, MAX_PATH_LEN);
   memset(ErrorBuffer, 0, ERROR_BUF_LEN);
/*--------------------------------------------------------------------------*/
   if(*mangle) {
     fortranMangle( Name, NewName );
   } else {
     strncpy( NewName, Name, MAX_PATH_LEN-1 );
   }
   strncpy( NewLibName, Library, 3*MAX_PATH_LEN );

   if ( *Quiet==0 ) {
     fprintf(stdout,"Loading user function library: [%s]...[%s]\n", Library, Name );
     fflush(stdout);
   }

   /* First path is always current directory (.) */
   strncpy(ElmerLib, ".", 2*MAX_PATH_LEN);
   cptr = (char *)getenv( "ELMER_LIB" );
   if ( cptr != NULL ) {
      strncat( ElmerLib, ELMER_PATH_SEPARATOR, 2*MAX_PATH_LEN-1 );
      strncat( ElmerLib, cptr, 2*MAX_PATH_LEN-1 );
   } else {
      cptr = (char *)getenv("ELMER_HOME");
      if ( cptr != NULL  ) {
         strncat( ElmerLib, ELMER_PATH_SEPARATOR, 2*MAX_PATH_LEN-1);
         strncat( ElmerLib, cptr, 2*MAX_PATH_LEN-1 );
         strncat( ElmerLib, "/share/elmersolver/lib", 2*MAX_PATH_LEN-1 );
      } else {
#if defined(WIN32) || defined(MINGW32)
        /* Should not get here unless WIN32 implements DLOPEN_API */
        GetModuleFileName(NULL, appPath, MAX_PATH_LEN);
        exeName = strrchr(appPath, '\\');
        n = (int)(exeName - appPath);
        if(n < 0) n = 0;
        if(n > MAX_PATH_LEN) n = MAX_PATH_LEN;
        strncat(ElmerLib, ELMER_PATH_SEPARATOR, 2*MAX_PATH_LEN-1);
        strncat(ElmerLib, appPath, n);
        strncat(ElmerLib, "\\..\\share\\elmersolver\\lib", 2*MAX_PATH_LEN-1);
#else
        strncat( ElmerLib, ELMER_PATH_SEPARATOR, 2*MAX_PATH_LEN-1 );
        strncat( ElmerLib, ELMER_SOLVER_HOME, 2*MAX_PATH_LEN-1 );
        strncat( ElmerLib, "/lib", 2*MAX_PATH_LEN-1 );
#endif
      }
   }

   cptr = (char *)getenv( "ELMER_MODULES_PATH" );
   if ( cptr != NULL ) {
      strncat( ElmerLib, ELMER_PATH_SEPARATOR, 2*MAX_PATH_LEN-1);
      strncat( ElmerLib, cptr, 2*MAX_PATH_LEN-1);
   }

   try_open_solver(ElmerLib, Library, &Handle, ErrorBuffer);
   if ( Handle == NULL ) {
      fprintf(stderr, "%s", ErrorBuffer);
      exit(1);
   }

#ifdef HAVE_DLOPEN_API

   if ( (Function = (void(*)())dlsym( Handle,NewName)) == NULL && *abort_not_found )
   {
      fprintf( stderr, "Load: FATAL: Can't find procedure [%s]\n", NewName );
      exit(1);
   }

#elif defined(HAVE_LOADLIBRARY_API)

   if ( (Function = (void *)GetProcAddress(Handle,NewName)) == NULL && *abort_not_found )
   {
     fprintf( stderr,"Load: FATAL: Can't find procedure [%s]\n", NewName );
     exit(0);
   }

#endif

   return (void *)Function;
}

/*--------------------------------------------------------------------------
  INTERNAL: Execute given function returning integer value
  -------------------------------------------------------------------------*/
static int IntExec( int (STDCALLBULL *Function)(void *),void *Model )
{
   return (*Function)( Model );
}

/*--------------------------------------------------------------------------
   Execute given function returning integer value
   -------------------------------------------------------------------------*/
#ifdef USE_ISO_C_BINDINGS
int STDCALLBULL execintfunction_c( f_ptr Function,void *Model )
#else
int STDCALLBULL FC_FUNC(execintfunction,EXECINTFUNCTION) ( f_ptr Function,void *Model )
#endif
{
  return IntExec( (int (STDCALLBULL *)())*Function,Model );
}

/*--------------------------------------------------------------------------
   INTERNAL: Execute given function returning double value
  -------------------------------------------------------------------------*/
static void DoubleArrayExec(
              double *(STDCALLBULL *Function)(void *, int *, double *, double *),
              void *Model, int *Node, double *Value, double *Array )
{
   (*Function)( Model,Node,Value,Array );
}

/*--------------------------------------------------------------------------
   Execute given function returning double value
   -------------------------------------------------------------------------*/
#ifdef USE_ISO_C_BINDINGS
void STDCALLBULL execrealarrayfunction_c( f_ptr Function, void *Model, int *Node, double *Value, double *Array )
#else
void STDCALLBULL FC_FUNC(execrealarrayfunction,EXECREALARRAYFUNCTION)
     ( f_ptr Function,
       void *Model, int *Node, double *Value, double *Array )
#endif
{
  DoubleArrayExec(
    (double*(STDCALLBULL *)(void *, int *, double *, double *)) *Function,
    Model, Node, Value, Array );
}

/*--------------------------------------------------------------------------
   INTERNAL: Execute given function returning double value
  -------------------------------------------------------------------------*/
static double DoubleExec(
  double (STDCALLBULL *Function)(void *, int *, double *),
  void *Model, int *Node, double *Value )
{
   return (*Function)( Model,Node,Value );
}

/*--------------------------------------------------------------------------
   Execute given function returning double value
   -------------------------------------------------------------------------*/
#ifdef USE_ISO_C_BINDINGS
double STDCALLBULL execrealfunction_c( f_ptr Function, void *Model, int *Node, double *Value )
#else
double STDCALLBULL FC_FUNC(execrealfunction,EXECREALFUNCTION)
     ( f_ptr Function, void *Model,
       int *Node, double *Value )
#endif
{
  return DoubleExec(
    (double (STDCALLBULL *)(void *, int *, double *)) *Function,
    Model, Node, Value );
}

/*--------------------------------------------------------------------------
   INTERNAL: Execute given function returning double value
  -------------------------------------------------------------------------*/
static double ConstDoubleExec(
  double (STDCALLBULL *Function)(void *, double *, double *, double *),
  void *Model, double *x, double *y, double *z )
{
   return (*Function)( Model, x,y,z );
}

/*--------------------------------------------------------------------------
   Execute given function returning double value
   -------------------------------------------------------------------------*/
#ifdef USE_ISO_C_BINDINGS
double STDCALLBULL execconstrealfunction_c( f_ptr Function, void *Model, double *x, double *y, double *z )
#else
double STDCALLBULL FC_FUNC(execconstrealfunction,EXECCONSTREALFUNCTION)
     ( f_ptr Function, void *Model,
       double *x, double *y, double *z )
#endif
{
  return ConstDoubleExec(
    (double (STDCALLBULL *)(void *, double *, double *, double *)) *Function,
    Model, x, y, z );
}


/*--------------------------------------------------------------------------
   Return argument (just to fool Fortran type checking)
   -------------------------------------------------------------------------*/
#ifdef USE_ISO_C_BINDINGS
void *STDCALLBULL addrfunc_c( void *Function )
#else
void *STDCALLBULL FC_FUNC(addrfunc,ADDRFUNC) ( void *Function )
#endif
{
   return (void *)Function;
}

/*--------------------------------------------------------------------------
   INTERNAL: Call solver routines at given address
  -------------------------------------------------------------------------*/
static void DoExecSolver(
  void (STDCALLBULL *SolverProc)(void *, void *, void *, void *),
  void *Model, void *Solver, void *dt, void *Transient)
{
  (*SolverProc)( Model,Solver,dt,Transient );
  return;
}

/*--------------------------------------------------------------------------
   Call solver routines at given address
   -------------------------------------------------------------------------*/
#ifdef USE_ISO_C_BINDINGS
void STDCALLBULL execsolver_c( f_ptr *SolverProc, void *Model, void *Solver, void *dt, void *Transient )
#else
void STDCALLBULL FC_FUNC(execsolver,EXECSOLVER)
     ( f_ptr *SolverProc, void *Model, void *Solver, void *dt, void *Transient )
#endif
{
  DoExecSolver(
    (void (STDCALLBULL *)(void *, void *, void *, void *))*SolverProc,
    Model, Solver, dt, Transient );
}

/*--------------------------------------------------------------------------
   INTERNAL: Call lin. solve routines at given address
  -------------------------------------------------------------------------*/
static int DoLinSolveProcs(
  int (STDCALLBULL *SolverProc)(void *, void *, void *, void *, void *, void *, void *, void *),
  void *Model, void *Solver, void *Matrix, void *b,
  void *x, void *n, void *DOFs, void *Norm )
{
   return (*SolverProc)( Model,Solver,Matrix,b,x,n, DOFs,Norm );
}


/*--------------------------------------------------------------------------
   Call lin. solver routines at given address
   -------------------------------------------------------------------------*/
#ifdef USE_ISO_C_BINDINGS
int STDCALLBULL execlinsolveprocs_c( f_ptr *SolverProc, void *Model, void *Solver, void *Matrix,
                  void *b, void *x, void *n, void *DOFs, void *Norm )
#else
int STDCALLBULL FC_FUNC(execlinsolveprocs,EXECLINSOLVEPROCS)
     ( f_ptr *SolverProc, void *Model, void *Solver, void *Matrix, void *b, void *x, void *n, void *DOFs, void *Norm )
#endif
{
  return DoLinSolveProcs(
    (int (STDCALLBULL *)(void *, void *, void *, void *, void *, void *, void *, void *)) *SolverProc,
    Model, Solver, Matrix, b, x, n, DOFs, Norm );
}

char *mtc_domath(const char *);
void mtc_init(FILE *,FILE *, FILE *);
void *mtc_compile(char *);
char *mtc_eval(void *);
char *mtc_eval_real(void *, double **, int *);
void  mtc_free_compiled(void *);
void  mtc_set_real_array(const char *, double *, int);
int   mtc_eval_batch(void *, const char *, double *, int, int, int, double *);

/* Compile-cache for per-element MATC expression evaluation.
 * Variable-setting calls ("tx=1.5 2.3 ...") are always unique and go through
 * mtc_domath as before.  Expression strings from ptr%CValue are constant for
 * the lifetime of a simulation and are compiled once then re-evaluated. */

typedef struct { char *expr; int len; void *handle; } MtcCacheEntry_t;
static MtcCacheEntry_t *mtc_cache      = NULL;
static int              mtc_cache_n    = 0;
static int              mtc_cache_cap  = 0;
static int              mtc_cache_last = -1;
static int              mtc_been_here  = 0;
#pragma omp threadprivate(mtc_cache, mtc_cache_n, mtc_cache_cap, mtc_cache_last, mtc_been_here)

static void mtc_init_once(void)
{
  char cc[32];
  if (mtc_been_here) return;
  /* mtc_init() must run in every thread (MATC uses per-thread state via
   * the threadprivate cache), but concurrent first-use calls from different
   * threads corrupt shared MATC initialisation state.  Serialise them. */
#pragma omp critical (matc_init)
  {
    mtc_init(NULL, stdout, stderr);
    strcpy(cc, "format( 12,\"rowform\")");
    mtc_domath(cc);
  }
  mtc_been_here = 1;
}

/* Look up a compiled expression by its text, given as (expr, len) straight
 * from the caller's buffer (not NUL terminated).  The last hit is tried
 * first: the same keyword is typically evaluated many times in a row. */
static void *mtc_cache_lookup(const char *expr, int len)
{
  int i;
  MtcCacheEntry_t *e;

  if (mtc_cache_last >= 0) {
    e = &mtc_cache[mtc_cache_last];
    if (e->len == len && memcmp(e->expr, expr, len) == 0)
      return e->handle;
  }
  for (i = 0; i < mtc_cache_n; i++) {
    e = &mtc_cache[i];
    if (e->len == len && memcmp(e->expr, expr, len) == 0) {
      mtc_cache_last = i;
      return e->handle;
    }
  }
  return NULL;
}

/* Compile and cache; expr must be NUL terminated here. */
static void *mtc_cache_compile(const char *expr, int len)
{
  void *handle = mtc_compile((char *)expr);
  if (handle) {
    if (mtc_cache_n == mtc_cache_cap) {
      mtc_cache_cap = mtc_cache_cap ? mtc_cache_cap * 2 : 64;
      mtc_cache = (MtcCacheEntry_t *)realloc(mtc_cache,
                      mtc_cache_cap * sizeof(MtcCacheEntry_t));
    }
    mtc_cache[mtc_cache_n].expr   = strdup(expr);
    mtc_cache[mtc_cache_n].len    = len;
    mtc_cache[mtc_cache_n].handle = handle;
    mtc_cache_last = mtc_cache_n++;
  }
  return handle;
}

static void *mtc_cache_get(const char *expr)
{
  int len = (int)strlen(expr);
  void *handle = mtc_cache_lookup(expr, len);
  if (!handle) handle = mtc_cache_compile(expr, len);
  return handle;
}

/*--------------------------------------------------------------------------
  This routine will call matc and return matc variable array values
  -------------------------------------------------------------------------*/
#ifdef USE_ISO_C_BINDINGS
void STDCALLBULL matc_get_array(char *name, double *values, int *nrows, int *ncols )
#else
void STDCALLBULL FC_FUNC_(matc_get_array,MATC_GET_ARRAY) (char *name,
           double *values, int *nrows, int *ncols )
#endif
{
void var_copy_transpose(char *name,double *values,int nrows,int ncols);
  var_copy_transpose(name,values,*nrows,*ncols);
}

/*--------------------------------------------------------------------------
  This routine will call matc and return matc result
  -------------------------------------------------------------------------*/
#ifdef USE_ISO_C_BINDINGS
void STDCALLBULL matc_c( char *cmd, int *len, char *result, int *reslen )
#else
void STDCALLBULL FC_FUNC(matc_c,MATC) (char *cmd,int *cmdlen,char *result,int *reslen)
#endif
{
#define MAXLEN 8192

  char *ptr, *ccmd;
  int slen, start;

  /* MB: Critical section removed since Matc library
   * modified to be thread safe */

   slen = *len;
   mtc_init_once();

  ccmd = (char *)malloc(slen+1);
  strncpy( ccmd, cmd, slen);
  ccmd[slen] = '\0';

  start = 0;
  if (strncmp(ccmd,"nc:",3)==0) start=3;

  ptr  = (char *)mtc_domath(&ccmd[start]);
  if (ptr) {
    slen = strlen(ptr)-1; /* ignore linfeed! */
  } else {
    slen =  0;
  }

  if(slen >= *reslen) {
    fprintf( stderr, "MATC result too long %d %d\n", *len, *reslen );
    exit(0);
  } else if (slen>0) {
    *reslen = slen;
    strncpy(result, (const char*)ptr, slen);

    if ( strncmp(result, "MATC ERROR:",11)==0 || strncmp(result,"WARNING:",8)==0 ) {
      if (start==0) {
          fprintf( stderr, "Solver input file error: %s\n", result );
          fprintf( stderr, "...offending input line: %s\n", ccmd );
          exit(1);
      } else {
        result[0]=' ';
        *reslen = 0;
        }
    }
  } else {
    *reslen = 0;
    *result = ' ';
  }
  free(ccmd);
}

/*--------------------------------------------------------------------------
  Like matc_c but compiles the expression on first use and re-evaluates the
  cached parse tree on every subsequent call.  Used for MATC expressions that
  appear as material/BC parameters — same string, many different variable
  values per element.
  -------------------------------------------------------------------------*/
#ifdef USE_ISO_C_BINDINGS
void STDCALLBULL matc_c_cached( char *cmd, int *len, char *result, int *reslen )
#else
void STDCALLBULL FC_FUNC(matc_c_cached,MATC_C_CACHED) (char *cmd,int *cmdlen,char *result,int *reslen)
#endif
{
  char *ptr, *ccmd;
  int slen, start;
  void *handle;

  slen = *len;
  mtc_init_once();

  ccmd = (char *)malloc(slen + 1);
  strncpy(ccmd, cmd, slen);
  ccmd[slen] = '\0';

  start = 0;
  if (strncmp(ccmd, "nc:", 3) == 0) start = 3;

  handle = mtc_cache_get(&ccmd[start]);

  /* Failed compile: fall back to mtc_domath so the MATC ERROR message
   * reaches Elmer's output — same behaviour as the non-cached path. */
  if (!handle) {
    ptr = mtc_domath(&ccmd[start]);
  } else {
    ptr = (char *)mtc_eval(handle);
  }
  if (ptr) {
    slen = strlen(ptr) - 1; /* ignore linefeed */
  } else {
    slen = 0;
  }

  if (slen >= *reslen) {
    fprintf(stderr, "MATC result too long %d %d\n", *len, *reslen);
    exit(0);
  } else if (slen > 0) {
    *reslen = slen;
    strncpy(result, (const char *)ptr, slen);

    if (strncmp(result, "MATC ERROR:", 11) == 0 || strncmp(result, "WARNING:", 8) == 0) {
      if (start == 0) {
        fprintf(stderr, "Solver input file error: %s\n", result);
        fprintf(stderr, "...offending input line: %s\n", ccmd);
        exit(1);
      } else {
        result[0] = ' ';
        *reslen = 0;
      }
    }
  } else {
    *reslen = 0;
    *result = ' ';
  }
  free(ccmd);
}

/*--------------------------------------------------------------------------
  INTERNAL: turn the output of one MATC evaluation of cmd (printed text ptr,
  captured reals vals[0..nv-1]) into the results of matc_c_cached_real.
  -------------------------------------------------------------------------*/
static void matc_real_result(char *cmd, int len, int start, char *ptr,
                             double *vals, int nv, double *values, int maxn,
                             int *n, char *result, int *reslen)
{
  int i, pos, slen = ptr ? (int)strlen(ptr) : 0;

  if (slen == 0) {
    /* Normal case: nothing but real numbers was printed. */
    for (i = 0; i < nv && i < maxn; i++) values[i] = vals[i];
    *n = nv;
    *reslen = 0;
    return;
  }

  if (strncmp(ptr, "MATC ERROR:", 11) == 0 || strncmp(ptr, "WARNING:", 8) == 0) {
    if (start == 0) {
      fprintf(stderr, "Solver input file error: %.*s\n", slen - 1, ptr);
      fprintf(stderr, "...offending input line: %.*s\n", len, cmd);
      exit(1);
    }
    *n = 0;
    *reslen = 0;
    return;
  }

  /* Unexpected text output: fall back to the text result. */
  *n = -1;
  pos = 0;
  for (i = 0; i < nv; i++) {
    if (pos + 32 >= *reslen) {
      fprintf(stderr, "MATC result too long %d %d\n", len, *reslen);
      exit(0);
    }
    pos += sprintf(result + pos, "%.17g ", vals[i]);
  }
  slen--; /* ignore linefeed */
  if (pos + slen >= *reslen) {
    fprintf(stderr, "MATC result too long %d %d\n", len, *reslen);
    exit(0);
  }
  memcpy(result + pos, ptr, slen);
  *reslen = pos + slen;
}

/*--------------------------------------------------------------------------
  Like matc_c_cached but returns the result as doubles: *n values, of which
  the first min(*n,*maxn) are stored in values[], at full double precision
  and without formatting/parsing text.  *reslen is set to 0.

  If the evaluation printed text other than real numbers (should not happen
  for numeric parameters), *n = -1 and the old-style result string, with
  any captured numbers first, is returned in result (*reslen chars) for the caller
  to parse.  MATC errors are handled as in matc_c_cached.
  -------------------------------------------------------------------------*/
#ifdef USE_ISO_C_BINDINGS
void STDCALLBULL matc_c_cached_real( char *cmd, int *len, double *values, int *maxn,
                                     int *n, char *result, int *reslen )
#else
void STDCALLBULL FC_FUNC(matc_c_cached_real,MATC_C_CACHED_REAL) (char *cmd, int *len,
            double *values, int *maxn, int *n, char *result, int *reslen)
#endif
{
  char *ptr, *ccmd = NULL, *expr;
  double *vals = NULL;
  int nv = 0, start, elen;
  void *handle;

  mtc_init_once();

  start = 0;
  if (*len >= 3 && strncmp(cmd, "nc:", 3) == 0) start = 3;
  expr = cmd + start;
  elen = *len - start;

  /* Hot path: cached expression, no copy of the command string needed. */
  handle = mtc_cache_lookup(expr, elen);
  if (!handle) {
    ccmd = (char *)malloc(*len + 1);
    memcpy(ccmd, cmd, *len);
    ccmd[*len] = '\0';
    handle = mtc_cache_compile(&ccmd[start], elen);
  }

  /* Failed compile: let mtc_domath produce the MATC ERROR message. */
  if (!handle)
    ptr = mtc_domath(&ccmd[start]);
  else {
    /* small scalar program: bytecode, else the general evaluator */
    double v;
    if (mtc_eval_batch(handle, NULL, NULL, 0, 0, 1, &v) == 1) {
      matc_real_result(cmd, *len, start, "", &v, 1, values, *maxn, n, result, reslen);
      free(ccmd);
      return;
    }
    ptr = mtc_eval_real(handle, &vals, &nv);
  }

  matc_real_result(cmd, *len, start, ptr, vals, nv, values, *maxn, n, result, reslen);
  free(ccmd);
}

/*--------------------------------------------------------------------------
  Batch version of matc_c_cached_real for expressions of one parameter
  variable: evaluates the expression *nn times, setting variable 'name' to
  params[k*ld .. k*ld+np-1] (like matc_c_set_params) before evaluation k,
  and stores the single real result in out[k].  Saves the per-call overhead
  of the Fortran/C glue for element-wise evaluations.

  *ndone is the number of evaluations stored in out[].  If *ndone < *nn,
  evaluation *ndone did not give exactly one real value without other output
  (error, warning, text, several values): it has been evaluated once and its
  result is returned in values, *n, result and *reslen exactly as from
  matc_c_cached_real, for the caller to handle as it would that; the caller
  continues the batch after it.  If the expression can't be compiled,
  nothing is evaluated: *ndone = 0 and *n = -2, and the caller should use
  the single evaluation path for the first item.
  -------------------------------------------------------------------------*/
#ifdef USE_ISO_C_BINDINGS
void STDCALLBULL matc_c_cached_real_batch( char *cmd, int *len, char *name, int *namelen,
                     double *params, int *np, int *ld, int *nn, double *out, int *ndone,
                     double *values, int *maxn, int *n, char *result, int *reslen )
#else
void STDCALLBULL FC_FUNC(matc_c_cached_real_batch,MATC_C_CACHED_REAL_BATCH) ( char *cmd,
                     int *len, char *name, int *namelen,
                     double *params, int *np, int *ld, int *nn, double *out, int *ndone,
                     double *values, int *maxn, int *n, char *result, int *reslen )
#endif
{
  char nbuf[128], *cname = nbuf, *expr, *ptr, *ccmd;
  double *vals = NULL;
  int k, nv = 0, start, elen, nlen = *namelen;
  void *handle;

  mtc_init_once();

  *ndone = 0;
  *n = 0;

  start = 0;
  if (*len >= 3 && strncmp(cmd, "nc:", 3) == 0) start = 3;
  expr = cmd + start;
  elen = *len - start;

  handle = mtc_cache_lookup(expr, elen);
  if (!handle) {
    ccmd = (char *)malloc(*len + 1);
    memcpy(ccmd, cmd, *len);
    ccmd[*len] = '\0';
    handle = mtc_cache_compile(&ccmd[start], elen);
    free(ccmd);
    if (!handle) { *n = -2; *reslen = 0; return; }
  }

  if (nlen >= (int)sizeof(nbuf)) cname = (char *)malloc(nlen + 1);
  memcpy(cname, name, nlen);
  cname[nlen] = '\0';

  for (k = 0; k < *nn; k++) {
    /* as many items as the bytecode can do, then one the general way */
    k += mtc_eval_batch(handle, cname, params + (size_t)k * (*ld), *np, *ld,
                        *nn - k, out + k);
    if (k >= *nn) break;
    mtc_set_real_array(cname, params + (size_t)k * (*ld), *np);
    ptr = mtc_eval_real(handle, &vals, &nv);
    if (nv == 1 && (!ptr || !*ptr)) {
      out[k] = vals[0];
      continue;
    }
    matc_real_result(cmd, *len, start, ptr, vals, nv, values, *maxn, n, result, reslen);
    break;
  }
  *ndone = k;
  if (k == *nn) *reslen = 0;
  if (cname != nbuf) free(cname);
}

/*--------------------------------------------------------------------------
  Set a named MATC real variable directly from a Fortran array, bypassing
  string formatting and parsing.  Called instead of matc_c for the variable-
  setting step in SetGetMatcParams.
  -------------------------------------------------------------------------*/
#ifdef USE_ISO_C_BINDINGS
void STDCALLBULL matc_c_set_params( char *name, int *namelen,
                                    double *values, int *n )
#else
void STDCALLBULL FC_FUNC(matc_c_set_params,MATC_C_SET_PARAMS)
                        ( char *name, int *namelen, double *values, int *n )
#endif
{
  char buf[128], *cname = buf;
  int len = *namelen;

  mtc_init_once();

  if (len >= (int)sizeof(buf)) cname = (char *)malloc(len + 1);
  memcpy(cname, name, len);
  cname[len] = '\0';

  mtc_set_real_array(cname, values, *n);
  if (cname != buf) free(cname);
}

/*--------------------------------------------------------------------------
  INTERNAL: execute user material function
  -------------------------------------------------------------------------*/
static double DoViscFunction(
  double (STDCALLBULL *SolverProc)(void *, void *, void *, void *, void *, void *, void *, void *, void *),
  void *Model, void *Element, void *Nodes, void *n,
  void *Basis, void *GradBasis, void *Viscosity, void *Velo, void *GradV )
{
   double s;
   s = (*SolverProc)( Model,Element,Nodes,n,Basis,GradBasis,
                   Viscosity, Velo, GradV );
   return s;
}

/*--------------------------------------------------------------------------
  This routine will call user defined material def. function
  -------------------------------------------------------------------------*/
#ifdef USE_ISO_C_BINDINGS
double STDCALLBULL materialuserfunction_c( f_ptr Function, void *Model, void *Element,
    void *Nodes, void *n, void *nd, void *Basis, void *GradBasis, void *Viscosity, void *Velo, void *gradV )
#else
double STDCALLBULL FC_FUNC(materialuserfunction,MATERIALUSERFUNCTION)
  ( f_ptr Function, void *Model, void *Element, void *Nodes, void *n, void *nd, void *Basis, void *GradBasis, void *Viscosity, void *Velo, void *gradV )
#endif
{
   return DoViscFunction(
    (double (STDCALLBULL *)(void *, void *, void *, void *, void *, void *, void *, void *, void *)) *Function,
    Model, Element, Nodes, n, Basis, GradBasis, Viscosity, Velo, gradV );
}

/*--------------------------------------------------------------------------
  INTERNAL: execute user material function
  -------------------------------------------------------------------------*/
static void DoSimulationProc( void (STDCALLBULL *SimulationProc)(void *), void *Model )
{
  (*SimulationProc)( Model );
}

/*--------------------------------------------------------------------------
  This routine will call user defined material def. function
  -------------------------------------------------------------------------*/
#ifdef USE_ISO_C_BINDINGS
void STDCALLBULL execsimulationproc_c( f_ptr Function, void *Model )
#else
void STDCALLBULL FC_FUNC(execsimulationproc,EXECSIMULATIONPROC)
     ( f_ptr Function, void *Model )
#endif
{
   DoSimulationProc( (void (STDCALLBULL *)(void *)) *Function, Model );
}


/*--------------------------------------------------------------------------
  INTERNAL: execute (Krylov) iterator
  -------------------------------------------------------------------------*/
static void DoIterCall(
  void (STDCALLBULL *iterProc)(void *,void *,void *,void *,void *,
                               void (STDCALLBULL *)(),
                               void (STDCALLBULL *)(),
                               void (STDCALLBULL *)(),
                               void (STDCALLBULL *)(),
                               void (STDCALLBULL *)(),
                               void (STDCALLBULL *)()),
  void *x,void *b,void *ipar,void *dpar,void *work,
  void (STDCALLBULL *mvProc)(),
  void (STDCALLBULL *pcondProc)(),
  void (STDCALLBULL *pcondrProc)(),
  void (STDCALLBULL *dotProc)(),
  void (STDCALLBULL *normProc)(),
  void (STDCALLBULL *STOPC)() )
{
  (*iterProc)( x,b,ipar,dpar,work,mvProc,pcondProc,
       pcondrProc,dotProc,normProc,STOPC );
}

/*--------------------------------------------------------------------------
  This routine will call (Krylov) iterator
  -------------------------------------------------------------------------*/
#ifdef USE_ISO_C_BINDINGS
void STDCALLBULL itercall_c( f_ptr iterProc, void *x, void *b, void *ipar, void *dpar, void *work,
       f_ptr mvProc, f_ptr pcondProc, f_ptr pcondrProc, f_ptr dotProc, f_ptr normProc, f_ptr STOPC )
#else
void STDCALLBULL FC_FUNC(itercall,ITERCALL)
     ( f_ptr iterProc, void *x, void *b, void *ipar, void *dpar, void *work,
       f_ptr mvProc, f_ptr pcondProc, f_ptr pcondrProc, f_ptr dotProc, f_ptr normProc, f_ptr STOPC )
#endif
{
   DoIterCall( (void (STDCALLBULL *)(void *,void *,void *,void *,void *,
                                     void (STDCALLBULL *)(),
                                     void (STDCALLBULL *)(),
                                     void (STDCALLBULL *)(),
                                     void (STDCALLBULL *)(),
                                     void (STDCALLBULL *)(),
                                     void (STDCALLBULL *)())) *iterProc,
       x,b,ipar,dpar,work,
       (void (STDCALLBULL *)())*mvProc,
       (void (STDCALLBULL *)())*pcondProc,
       (void (STDCALLBULL *)())*pcondrProc,
       (void (STDCALLBULL *)())*dotProc,
       (void (STDCALLBULL *)())*normProc,
       (void (STDCALLBULL *)())*STOPC );
}

/*--------------------------------------------------------------------------
  INTERNAL: execute localmatrix call
  -------------------------------------------------------------------------*/
static void DoLocalCall(
  void (STDCALLBULL *localProc)(void *, void *, void *, void *, void *, void *, void *),
  void *Model, void *Solver, void *G, void *F, void *Element, void *n, void *nd )
{
  (*localProc)( Model, Solver, G, F, Element, n, nd );
}

/*--------------------------------------------------------------------------
  This routine will call local matrix add-on
  -------------------------------------------------------------------------*/
#ifdef USE_ISO_C_BINDINGS
void STDCALLBULL execlocalproc_c( f_ptr localProc, void *Model,void *Solver,
      void *G, void *F, void *Element,void *n,void *nd )
#else
void STDCALLBULL FC_FUNC(execlocalproc, EXECLOCALPROC )
     ( f_ptr localProc, void *Model,void *Solver,void *G, void *F, void *Element,void *n,void *nd )
#endif
{
  DoLocalCall(
    (void (STDCALLBULL *)(void *, void *, void *, void *, void *, void *, void *)) *localProc,
    Model, Solver, G, F, Element, n, nd );
}



/*--------------------------------------------------------------------------
  INTERNAL: execute complete localmatrix call
  -------------------------------------------------------------------------*/
static void DoLocalAssembly(
  void (STDCALLBULL *LocalAssembly)(void *, void *, void *, void *, void *, void *, void *,void *, void *, void *, void *),
  void *Model,void *Solver,void *dt,void *transient,void *M, void *D, void *S,void *F, void *Element,void *n,void *nd )
{
  (*LocalAssembly)( Model, Solver, dt, transient, M, D, S, F, Element, n, nd );
}

/*--------------------------------------------------------------------------
  This routine will call complete local matrix add-on
  -------------------------------------------------------------------------*/
#ifdef USE_ISO_C_BINDINGS
void STDCALLBULL execlocalassembly_c( f_ptr LocalAssembly, void *Model,
          void *Solver,void *dt,void *transient, void *M, void *D, void *S,void *F,
                       void *Element,void *n,void *nd )
#else
void STDCALLBULL FC_FUNC(execlocalassembly, EXECLOCALASSEMBLY )
     ( f_ptr LocalAssembly, void *Model,void *Solver,void *dt,void *transient,void *M, void *D, void *S,void *F,void *Element,void *n,void *nd )
#endif
{
  DoLocalAssembly(
    (void (STDCALLBULL *)(void *, void *, void *, void *, void *, void *, void *,void *, void *, void *, void *)) *LocalAssembly,
    Model, Solver, dt, transient, M, D, S, F, Element, n, nd );
}



/*--------------------------------------------------------------------------
  INTERNAL: execute complete localmatrix call
  -------------------------------------------------------------------------*/
static void DoMatVecSubr(
  void (STDCALLBULL *matvec)(void **, void *, void *, void *,void *, void *, void *, void *),
  void **SpMV, void *n, void *rows, void *cols, void *vals, void *u, void *v, void *reinit )
{
  (*matvec)( SpMV,n,rows,cols,vals,u,v,reinit);
}

/*--------------------------------------------------------------------------
  This routine will call complete local matrix add-on
  -------------------------------------------------------------------------*/
#ifdef USE_ISO_C_BINDINGS
void STDCALLBULL matvecsubrext_c( f_ptr matvec, void **SpMV, void *n, void *rows,
               void *cols, void *vals, void *u, void *v,void *reinit )
#else
void STDCALLBULL FC_FUNC(matvecsubr, MMATVECSUBR)
     ( f_ptr matvec, void **SpMV, void *n, void *rows, void *cols, void *vals, void *u, void *v,void *reinit )
#endif
{
  DoMatVecSubr(
    (void (STDCALLBULL *)(void **, void *, void *, void *,void *, void *, void *, void *)) *matvec,
    SpMV, n, rows, cols, vals, u, v, reinit);
}

/***********************************************************************
|
|  MATC.H - Last Edited 7. 8. 1988
|
************************************************************************/


/*
 * $Id: matc.h,v 1.2 2007/06/08 08:12:19 jpr Exp $
 *
 * $Log: matc.h,v $
 * Revision 1.2  2007/06/08 08:12:19  jpr
 * *** empty log message ***
 *
 * Revision 1.1  2005/05/27 12:26:22  vierinen
 * changed header install location
 *
 * Revision 1.1.1.1  2005/04/14 13:29:14  vierinen
 * initial matc automake package
 *
 * Revision 1.3  2001/06/08 09:20:29  jpr
 * *** empty log message ***
 *
 * Revision 1.2  1998/08/01 12:34:49  jpr
 *
 * Added Id, started Log.
 *
 *
 */

#include <stdio.h>
#include <stdlib.h>
#include <ctype.h>
#include <math.h>
#include <setjmp.h>
#include <string.h>
#include <signal.h>
#include <stdlib.h>
#include <stdarg.h>
#include <time.h>
#include <unistd.h>
#include <sys/types.h>


#ifdef MODULE_MATC
#define EXT
#else
#define EXT extern
#endif

/*******************************************************************
                 LIST HANDLING DEFINITIONS
*******************************************************************/

typedef struct list {
  struct list *next;              /* pointer to next item in list */
  char *name;                     /* name of list item            */
} LIST;

/*
    pointers to start of global lists
*/
/* listheaders: per-thread pointer to the list headers, in struct MTC_TLS
   below (allocated in matc.c::mtc_init() for thread safety). */

  /* Data with thread-local storage cannot be reliably accessed across DLL
     borders.  Use an accessor function instead (always available).  */
  LIST * mtc_get_listheaders(void);

/*
    Symbol list generation counters, used to validate the name resolutions
    cached in TREE nodes (see TREEENTRY.res_*).

    Adding or removing a named item only changes how that one name resolves,
    so it bumps just the hash bucket of the name (SYMGEN_BUMP_NAME); this
    keeps e.g. the per-evaluation delete/re-add of "ans" from invalidating
    every cache.  Changes that may affect any name (purging a list, swapping
    a list head as user function calls do) bump the global counter
    (SYMGEN_BUMP).  A cached resolution is valid only while both its global
    and its bucket generation are unchanged.  mtc_symgen starts at 1 so zeroed
    (fresh) tree nodes never match.
*/
#define SYMGEN_NBUCKETS 512

static inline int symgen_hash(const char *s)
{
  unsigned int h = 2166136261u;
  while (*s) { h ^= (unsigned char)*s++; h *= 16777619u; }
  return (int)(h % SYMGEN_NBUCKETS);
}

/*
    Error recovery state.

    mtc_cmd_dirty is set when the command being executed changes persistent
    state: any symbol list change (all go through the SYMGEN_BUMP macros) or
    an existing variable getting a new matrix (MTC_SET_DIRTY).  On error,
    the command's allocations are freed only if it is not dirty; otherwise
    they may be referenced from persistent state and are kept (the effects of
    the statements completed before the error remain).

    User function calls (fnc_exec) push the caller's VARIABLES list head
    onto mtc_fnc_heads; an error handler that saw depth d0 on entry restores
    the head saved at d0 if the error happened inside a function call.
*/
void mtc_fnc_push(LIST *head);
void mtc_fnc_pop(void);
void mtc_recover_heads(int depth0);

/*
    Pooled temporaries (scalar blocks, matrix view wrappers; see variable.c)
    are plain malloc blocks outside ALLOC_HEAD tracking.  Live ones are kept
    on per-thread lists, each block stamped with an allocation sequence
    number.  An error handler records mtc_live_mark (the sequence number at
    entry); on error, var_release_live_temps() releases the blocks allocated
    after the mark: wrappers drop their reference to the borrowed matrix,
    scalar blocks go back to the pool.
*/
unsigned long var_live_seq(void);
void var_release_live_temps(unsigned long mark);
/*
    Hot per-thread state, grouped in one thread-local struct: in a -fPIC
    library each distinct thread-local variable costs a __tls_get_addr call
    per access, while one struct's address is computed once per function.
    The macros keep the individual names.
*/
typedef struct {
  LIST *listheaders_;
  int   symgen;
  int   cmd_dirty, cmd_depth0;
  int   fnc_depth, fnc_cap;
  LIST **fnc_heads;
  unsigned long live_mark;
  unsigned int cmd_seq;
  unsigned int fmt_gen;         /* bumped by format(): output mode changes */
  void *scalar_shadow;          /* eval.c: mtc_scalar_program() state */
  FILE *math_in_, *math_out_, *math_err_;
  jmp_buf *jmpbuf_;
  char *math_out_str_;
  int   math_out_count_, math_out_allocated_;
  int   symgen_bucket[SYMGEN_NBUCKETS];
} MTC_TLS;

#ifdef MODULE_MATC
#ifdef _OPENMP
  EXT MTC_TLS mtc_tls = { .symgen = 1 };
#else
  static LIST mtc_listheaders_static[5] = {
      {
        NULL, "Allocations"                   /* memory allocations */
      }, {
        NULL, "Constants"                     /* global CONSTANTS */
      }, {
        NULL, "Currently defined VARIABLES"   /* global VARIABLES */
      }, {
        NULL, "Builtin Functions"             /* internal commands */
      }, {
        NULL, "User Functions"                /* user defined functions */
      }
    };
  EXT MTC_TLS mtc_tls = { .listheaders_ = mtc_listheaders_static, .symgen = 1 };
#endif
#else
  EXT MTC_TLS mtc_tls;
#endif
#ifdef _OPENMP
#pragma omp threadprivate(mtc_tls)
#endif

/* Take a thread-local address into a local pointer once: the empty asm
   stops GCC from rematerializing it (a __tls_get_addr call in -fPIC code)
   at every use. */
#if defined(__GNUC__)
#define MTC_TLS_PIN(p) __asm__("" : "+r"(p))
#else
#define MTC_TLS_PIN(p) ((void)0)
#endif

#define listheaders        (mtc_tls.listheaders_)
#define mtc_symgen         (mtc_tls.symgen)
#define mtc_symgen_bucket  (mtc_tls.symgen_bucket)
#define mtc_cmd_dirty      (mtc_tls.cmd_dirty)
#define mtc_cmd_depth0     (mtc_tls.cmd_depth0)
#define mtc_fnc_heads      (mtc_tls.fnc_heads)
#define mtc_fnc_depth      (mtc_tls.fnc_depth)
#define mtc_fnc_cap        (mtc_tls.fnc_cap)
#define mtc_live_mark      (mtc_tls.live_mark)
#define mtc_cmd_seq        (mtc_tls.cmd_seq)
#define math_in            (mtc_tls.math_in_)
#define math_out           (mtc_tls.math_out_)
#define math_err           (mtc_tls.math_err_)
#define jmpbuf             (mtc_tls.jmpbuf_)
#define math_out_str       (mtc_tls.math_out_str_)
#define math_out_count     (mtc_tls.math_out_count_)
#define math_out_allocated (mtc_tls.math_out_allocated_)

/* Changes to VARIABLES and to variables' matrices made inside user function
 * calls started by the command (depth > mtc_cmd_depth0) only touch the
 * calls' local lists, which error recovery discards: they don't make the
 * command dirty.  Changes to the other symbol lists always do (lists.c), as
 * do a function's exports to its caller (funcs.c). */
#define MTC_SET_DIRTY() \
  ((void)(mtc_fnc_depth <= mtc_cmd_depth0 ? (mtc_cmd_dirty = 1) : 0))

#define SYMGEN_BUMP() (mtc_symgen++, MTC_SET_DIRTY())
#define SYMGEN_BUMP_NAME(name) \
  do { if (name) mtc_symgen_bucket[symgen_hash(name)]++; else mtc_symgen++; \
       MTC_SET_DIRTY(); } while (0)

#define ALLOCATIONS 0
#define CONSTANTS   1
#define VARIABLES   2
#define COMMANDS    3
#define FUNCTIONS   4

#define MAX_HEADERS 5

#if defined(_OPENMP) && defined(_WIN32)
/* Windows: avoid direct thread-local access (see mtc_get_listheaders).
   Elsewhere libmatc accesses its own thread-local data directly, which
   avoids a function call on every list access in the evaluation loop. */
#define LISTHEADERS (mtc_get_listheaders())
#else
#define LISTHEADERS listheaders
#endif /* _OPENMP */
#define ALLOC_HEAD LISTHEADERS[ALLOCATIONS].next
#define CONST_HEAD LISTHEADERS[CONSTANTS].next
#define VAR_HEAD   LISTHEADERS[VARIABLES].next
#define COM_HEAD   LISTHEADERS[COMMANDS].next
#define FUNC_HEAD  LISTHEADERS[FUNCTIONS].next

#define NEXT(lst) (lst)->next
#define NAME(lst) (lst)->name

/*******************************************************************
                      MEMORY HANDLING
********************************************************************/

/*
    memory allocation and deallocation routines
*/
#define ALLOCMEM(size) mem_alloc(size)
#define FREEMEM(ptr) mem_free(ptr)

/*
    we use a lot of string copying.
*/
#define STRCOPY(str) strcpy((char *)ALLOCMEM(strlen(str)+1),(str))

typedef struct alloc_list {
    struct alloc_list *next;
    char *mem;
} ALLOC_LIST;

#define ALLOC_LST(mem) (ALLOC_LIST *)((char *)mem-sizeof(ALLOC_LIST))
#define ALLOC_PTR(lst) (char *)((char *)lst+sizeof(ALLOC_LIST))

/*******************************************************************
                           VARIABLES
*******************************************************************/

/*
 *    MATC matrix is internally represented by this structure.
 */
typedef struct MATRIX
{
   int type,                    /* TYPE_DOUBLE or TYPE_STRING       */
       refcount,                /* reference count                  */
       nrow, ncol;              /* number of rows and columns       */
   double *data;                /* pointer to double array          */
} MATRIX;


/*
 *   list of VARIABLES
 */

typedef struct variable
{
    struct variable *next;       /* pointer to next item in list     */
    char *name;                  /* name of the item                 */
    int changed;
    MATRIX *this;
} VARIABLE;

/*
     shortcuts for accessing structure MATRIX
*/
#define MATR(ptr)    (ptr)->this->data
#define TYPE(ptr)    (ptr)->this->type
#define NROW(ptr)    (ptr)->this->nrow
#define NCOL(ptr)    (ptr)->this->ncol
#define REFCNT(ptr)  (ptr)->this->refcount
#define M(ptr,i,j)   (ptr)->this->data[(i) * NCOL(ptr) + (j)]

#define VARIABLESIZE sizeof(VARIABLE)
#define MATRIXSIZE   sizeof(MATRIX)
#define MATSIZE(ptr) NROW(ptr)*NCOL(ptr)*sizeof(double)

/* True when MATRIX data is packed immediately after the MATRIX struct
 * (combined allocation from mat_new for 1x1 double). */
#define MAT_DATA_EMBEDDED(m)      ((m)->data == (double *)((char *)(m) + MATRIXSIZE))
/* True when VARIABLE, MATRIX and data are all in one block
 * (combined allocation from var_temp_new for 1x1 double). */
#define VAR_SCALAR_COMBINED(v)    ((v)->this == (MATRIX *)((char *)(v) + VARIABLESIZE))
/* True when VARIABLE is a pool-backed view wrapper (borrows its MATRIX pointer).
 * Stored in a high bit of 'changed' which is only meaningful for named variables. */
#define VAR_WRAPPER_POOL_FLAG  0x40000000
#define VAR_WRAPPER_POOLED(v)  ((v)->changed & VAR_WRAPPER_POOL_FLAG)

#define TYPE_DOUBLE  0
#define TYPE_COMPLEX 1       /* this is not */
#define TYPE_STRING  2

/*******************************************************************
               INTERNAL COMMANDS AND USER FUNCTIONS
*******************************************************************/

typedef struct command
{
  struct command *next;        /* pointer to next item in list    */
  char *name;                  /* name of the item                */
  int flags,                   /* CMDFLAG_PW & CMDFLAG_CE         */
      minp, maxp;              /* min. and max. no. of parameters */
   VARIABLE *(*sub)(VARIABLE *);         /* function to execute             */
  char *help;                  /* help string... */
} COMMAND;

#define COMSIZE sizeof(COMMAND)

#define CMDFLAG_PW 1           /* element by element operation    */
#define CMDFLAG_CE 2           /* command can be executed when
                                  preprocessing if constant
                                  arguments.                      */

/*******************************************************************
               USER DEFINED FUNCTIONS
*******************************************************************/

typedef struct function
{
  struct function *next;     /* pointer to next function in list  */
  char *name,                /* name of the function              */
       **parnames,           /* function parameter names (if any) */
       **exports,            /* functions exported variables      */
       **imports,            /* functions imported variables      */
       *help;                /* functions help text               */
  int parcount;              /* defined number of parameters      */
  struct clause *body;       /* function body                     */
} FUNCTION;

#define FUNCSIZE sizeof(FUNCTION)

/*******************************************************************
               MISC DEFINITIONS FOR PARSER
*******************************************************************/

typedef enum symbols {
  nullsym,  leftpar,  rightpar, indopen, indclose, power, times, ptimes, divide,
  plus, minus, reduction,  transpose, eq, neq, lt, gt, le, ge, and, or, not,
  assignsym, apply, resize, vector, statemend, argsep, name, number, string,
  funcsym, import, export, ifsym, thensym, elsesym, whilesym, forsym,
  beginsym, endsym, comment, systemcall
} SYMTYPE;

#ifdef MODULE_MATC

/*--------------------------------------------------------------------*/

SYMTYPE ssymbols[] = {
  leftpar, rightpar, indopen, indclose, beginsym, endsym, power, times, ptimes,
  divide, plus,  minus,  reduction,   transpose, lt,  gt, and, or, not,
  assignsym, apply, resize, vector, statemend, argsep, comment, systemcall
};

char csymbols[] = {
  '(', ')', '[', ']', '{', '}', '^', '*', '#', '/', '+', '-', '\?',
  '\'', '<', '>', '&', '|', '~', '=', '@', '%', ':', ';', ',', '!', '$'
};

/*--------------------------------------------------------------------*/

/*--------------------------------------------------------------------*/

char *reswords[] = {
  "function", "import", "export", "if", "then", "else", "while", "for",
  "begin", "end", NULL
};

SYMTYPE rsymbols[] = {
  funcsym, import, export, ifsym, thensym, elsesym, whilesym, forsym,
  beginsym, endsym
};

/*--------------------------------------------------------------------*/

char *symchars = "`._";

#else

   EXT SYMTYPE ssymbols[];
   EXT char csymbols[];
   EXT char *reswords[];
   EXT SYMTYPE rsymbols[];
   EXT char *symchars;
   /* #pragma omp threadprivate(ssymbols, csymbols, reswords, rsymbols, symchars)
    * TODO: this should be added when GCC 4.8 arrives if needed */
#endif

/*
    dataentry for expression trees
*/
typedef struct treeentry
{
  struct tree *args,       /* parameters for functions                   */
              *subs;       /* indexes for VARIABLES, equation results    */
  int entrytype;           /* type of entrydata                          */

  union data_entry
  {
     char *s_data;          /* function or VARIABLE names or string constants */
     double d_data;         /* numeric constant                               */
     VARIABLE *c_data;      /* real constant, with no name references         */
     MATRIX *(*v_data)();   /* function address (for builtin operations)      */
  } entrydata;

  /*
   * ETYPE_NAME resolution cache: what SDATA resolved to (command, variable
   * or user function) the last time this node was evaluated, valid while
   * res_gen == mtc_symgen.  Avoids linear strcmp name lookups on every
   * evaluation of a compiled expression.
   */
  int  res_gen;              /* mtc_symgen at resolution time           */
  int  res_bgen;             /* mtc_symgen_bucket[res_hash] at that time */
  int  res_hash;             /* symgen_hash(s_data)                      */
  int  res_kind;
  void *res_ptr;

  /* Statement (mtc_cmd_seq) in which the scalar fast evaluation of this
   * node last failed: not retried while evaluating it (see eval.c). */
  unsigned int scalar_fail;

  /* ETYPE_OPER: scalar operator code for eval_scalar(), 0 = not yet known,
   * -1 = none (eval.c). */
  int scalar_op;

} TREEENTRY;

#define ETYPE_NAME   0
#define ETYPE_NUMBER 1
#define ETYPE_STRING 2
#define ETYPE_OPER   3
#define ETYPE_CONST  4
#define ETYPE_EQUAT  5

/* res_kind values for the ETYPE_NAME resolution cache */
#define RES_NONE     0
#define RES_COMMAND  1
#define RES_VARIABLE 2
#define RES_FUNCTION 3
#define RES_ASSIGN_OK 4   /* assignment target: no name conflict */

/*
 *   four leaf tree, isn't that odd
 */
typedef struct tree {
  struct tree *next;
  struct tree *link;
  struct tree *left, *right;
  TREEENTRY tentry;
} TREE;

/*
    shortcuts for accessing above structures
*/
#define SDATA(ptr) (ptr)->tentry.entrydata.s_data
#define DDATA(ptr) (ptr)->tentry.entrydata.d_data
#define CDATA(ptr) (ptr)->tentry.entrydata.c_data
#define VDATA(ptr) (ptr)->tentry.entrydata.v_data
#define ETYPE(ptr) (ptr)->tentry.entrytype
#define SUBS(ptr)  (ptr)->tentry.subs
#define ARGS(ptr)  (ptr)->tentry.args
#define LEFT(ptr)  (ptr)->left
#define RIGHT(ptr) (ptr)->right

/*
    this is an operations list. data can be one of
    the following:

        ifsym, elsesym, whilesym, forsym, assignsym, funcsym

     every input line is compiled to this type of list,
     and it is used to hold function bodies.
*/

typedef struct clause
{
   struct clause *link;
   struct clause *jmp;
   TREE *this;
   SYMTYPE data;
} CLAUSE;

int mtc_scalar_program(CLAUSE *root);   /* eval.c */

#define LINK(ptr)  (ptr)->link

/*******************************************************************
                           THIS AND THAT
*******************************************************************/

#ifdef sign
#  undef sign
#endif
#ifdef max
#  undef max
#endif
#ifdef min
#  undef min
#endif
#ifdef abs
#  undef abs
#endif

#define sign(x) ((x) > 0 ? 1 : ((x) < 0 ? -1 : 0))
#define max(x,y) ((x) > (y) ? (x) : (y))
#define min(x,y) ((x) > (y) ? (y) : (x))
#define abs(x) ((x) > 0 ? (x) : -(x))

#define FOREVER for(;;)
#ifndef TRUE
#define TRUE 1
#endif
#ifndef FALSE
#define FALSE 0
#endif

/*
    promptmode flags:

       PMODE_MAIN  ===>   MATC>
       PMODE_BLOCK ===>   ....>
*/
#define PMODE_MAIN  "MATC> "
#define PMODE_BLOCK "....> "
#define PMODE_CONT  "####> "

/* math_in, math_out, math_err, jmpbuf (see doread(), error() in matc.c):
   in struct MTC_TLS above. */

EXT int term;
#pragma omp threadprivate(term)

#ifdef VAX
struct desc
{
  int length;
  char *addr;
} ;
#endif

#define COMMENT '!'               /* comment introducer        */
#define SYSTEM '$'                /* system()-call introducer  */

#define STRING_OUTPUT

#ifdef STRING_OUTPUT
/* math_out_str, math_out_count: in struct MTC_TLS above. */
#endif

void mem_free_all(void);


#ifdef MODULE_MATC
void error_matc( char *format, ... )
{
    va_list args;

    va_start( args, format );
#ifdef STRING_OUTPUT
    if ( math_out_count+512 > math_out_allocated )
    {
        math_out_allocated += 512;
        math_out_str = (char *)realloc( math_out_str, math_out_allocated );
    }
    math_out_count += sprintf( &math_out_str[math_out_count], "MATC ERROR: " );
    math_out_count += vsprintf( &math_out_str[math_out_count], format, args );
#else
    fprintf( math_err, "MATC ERROR: " );
    vfprintf( math_err, format, args );
#endif
    va_end( args );

    /* Release pooled temporaries of the failed command (before freeing
     * ALLOC_HEAD: a released wrapper may free a matrix on that list). */
    var_release_live_temps(mtc_live_mark);

    /* Free the failed command's allocations only if nothing persistent
     * may refer to them (see mtc_cmd_dirty). */
    if (!mtc_cmd_dirty)
      (void)mem_free_all();
    else
      ALLOC_HEAD = (LIST *)NULL;
    longjmp( *jmpbuf, 2 );
}

void PrintOut( char *format, ... )
{

    va_list args;

    va_start( args, format );
#ifdef STRING_OUTPUT
    if ( math_out_count+512 > math_out_allocated )
    {
        math_out_allocated += 512;
        math_out_str = (char *)realloc( math_out_str, math_out_allocated );
    }
    math_out_count += vsprintf( &math_out_str[math_out_count], format, args );
#else
    vfprintf( math_out, format, args );
#endif
    va_end( args );
}
#else
extern void error_matc( char *format, ... );
extern void PrintOut( char *format, ... );
#endif

#define error error_matc

/*******************************************************************
                       function prototypes
*******************************************************************/
#include "fnames.h"

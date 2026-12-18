/*****************************************************************************
 *
 *  Elmer, A Finite Element Software for Multiphysical Problems
 *
 *  Copyright 1st April 1995 - , CSC - IT Center for Science Ltd., Finland
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 *
 * This library is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with this library (in file ../LGPL-2.1); if not, write
 * to the Free Software Foundation, Inc., 51 Franklin Street,
 * Fifth Floor, Boston, MA  02110-1301  USA
 *
 *****************************************************************************/

/*******************************************************************************
 *
 *     MATC variable manipulation.
 *
 *******************************************************************************
 *
 *                     Author:       Juha Ruokolainen
 *
 *                    Address: CSC - IT Center for Science Ltd.
 *                                Keilaranta 14, P.O. BOX 405
 *                                  02101 Espoo, Finland
 *                                  Tel. +358 0 457 2723
 *                                Telefax: +358 0 457 2302
 *                              EMail: Juha.Ruokolainen@csc.fi
 *
 *                       Date: 30 May 1996
 *
 *                Modified by:
 *
 *       Date of modification:
 *
 ******************************************************************************/
/*********************************************************************
|
|  VARIABLE.C - Last Edited 9. 8. 1988
|
***********************************************************************/

/*======================================================================
|Syntax of the manual pages:
|
|FUNCTION NAME(...) params ...
|
$  usage of the function and type of the parameters
?  explain the effects of the function
=  return value and the type of value if not of type int
@  globals effected directly by this routine
!  current known bugs or limitations
&  functions called by this function
~  these functions may interest you as an alternative function or
|  because they control this function somehow
^=====================================================================*/


/*
 * $Id: variable.c,v 1.6 2007/05/11 07:53:32 jpr Exp $
 *
 * $Log: variable.c,v $
 * Revision 1.6  2007/05/11 07:53:32  jpr
 * *** empty log message ***
 *
 * Revision 1.5  2006/02/07 10:21:42  jpr
 * Changed visibility of some variables to local scope.
 *
 * Revision 1.4  2006/02/02 06:54:44  jpr
 * small formatting changes.
 *
 * Revision 1.2  2005/05/27 12:26:22  vierinen
 * changed header install location
 *
 * Revision 1.1.1.1  2005/04/14 13:29:14  vierinen
 * initial matc automake package
 *
 * Revision 1.2  1998/08/01 12:34:58  jpr
 * Added Id, started Log.
 *
 *
 */

#include "elmer/matc.h"

static LIST *lst_find_cached(int which, char *name);

/* Pool block header, see the pool functions below. */
typedef struct pool_hdr {
    struct pool_hdr *prev, *next;
    unsigned long seq;
} POOL_HDR;

#define VCACHE_N       8
#define VCACHE_NAMELEN 32
#define VAR_OR_CONST   (-1)

typedef struct {
    LIST *ptr;
    int  which, hash, gen, bgen;
    char name[VCACHE_NAMELEN];
} VCACHE;

/*
 * This file's per-thread state, grouped in one thread-local struct so that
 * each function computes its address once (see MTC_TLS in matc.h).
 */
static struct vtls_s {
    POOL_HDR     *scalar_live_, *wrapper_live_;   /* live pool blocks         */
    unsigned long live_seq_;
    VARIABLE     *scalar_pool_head_, *wrapper_pool_head_;  /* free blocks     */
    int           scalar_pool_count_, wrapper_pool_count_;
    int           var_pprec_, var_pinp_, var_rowintime_;    /* print format    */
    int           var_capture_, var_cap_n_, var_cap_size_;  /* mtc_eval_real   */
    double       *var_cap_buf_;
    int           vcache_next_;
    VCACHE        vcache_[VCACHE_N];             /* recent lookups           */
} vtls = { .var_pprec_ = 3 };
#pragma omp threadprivate (vtls)

#define scalar_live        (vtls.scalar_live_)
#define wrapper_live       (vtls.wrapper_live_)
#define live_seq           (vtls.live_seq_)
#define scalar_pool_head   (vtls.scalar_pool_head_)
#define wrapper_pool_head  (vtls.wrapper_pool_head_)
#define scalar_pool_count  (vtls.scalar_pool_count_)
#define wrapper_pool_count (vtls.wrapper_pool_count_)
#define var_pprec          (vtls.var_pprec_)
#define var_pinp           (vtls.var_pinp_)
#define var_rowintime      (vtls.var_rowintime_)
#define var_capture        (vtls.var_capture_)
#define var_cap_n          (vtls.var_cap_n_)
#define var_cap_size       (vtls.var_cap_size_)
#define var_cap_buf        (vtls.var_cap_buf_)
#define vcache_next        (vtls.vcache_next_)
#define vcache             (vtls.vcache_)

/* --------------------------------------------------------------------------
 * Per-thread freelist for combined VARIABLE+MATRIX+double scalar temporaries.
 * Pool blocks are allocated with malloc() directly (no ALLOC_LIST prefix),
 * so they must never pass through FREEMEM/mem_free.
 * --------------------------------------------------------------------------*/
#define SCALAR_POOL_CAP  32
#define SCALAR_BLOCK_SZ  (VARIABLESIZE + MATRIXSIZE + sizeof(double))

/*
 * Every pool block carries a POOL_HDR in front of it.  While a block is in
 * use it is on a per-thread doubly linked "live" list (newest first) with an
 * increasing sequence number, so that error recovery can release the
 * temporaries an aborted evaluation left behind (see mtc_live_mark in
 * matc.h).  Free blocks sit on the pool freelists, linked through NEXT().
 */

#define PHDR(v) ((POOL_HDR *)(v) - 1)
#define PBLK(h) ((VARIABLE *)((POOL_HDR *)(h) + 1))


static void live_link(POOL_HDR **head, POOL_HDR *h, unsigned long *seq)
{
    h->seq  = ++*seq;
    h->prev = NULL;
    h->next = *head;
    if (*head) (*head)->prev = h;
    *head = h;
}

static void live_unlink(POOL_HDR **head, POOL_HDR *h)
{
    if (h->prev) h->prev->next = h->next; else *head = h->next;
    if (h->next) h->next->prev = h->prev;
}

unsigned long var_live_seq(void)
{
    return live_seq;
}


static VARIABLE *scalar_pool_pop(void)
{
    struct vtls_s *V = &vtls;
    MTC_TLS_PIN(V);
    VARIABLE *ptr;
    if (V->scalar_pool_head_) {
        ptr = V->scalar_pool_head_;
        V->scalar_pool_head_ = (VARIABLE *)NEXT(ptr);
        V->scalar_pool_count_--;
    } else {
        POOL_HDR *h = (POOL_HDR *)malloc(sizeof(POOL_HDR) + SCALAR_BLOCK_SZ);
        if (!h) error("Can't alloc mem.\n");
        ptr = PBLK(h);
    }
    live_link(&V->scalar_live_, PHDR(ptr), &V->live_seq_);
    return ptr;
}

static void scalar_pool_push(VARIABLE *ptr)
{
    struct vtls_s *V = &vtls;
    MTC_TLS_PIN(V);
    live_unlink(&V->scalar_live_, PHDR(ptr));
    if (V->scalar_pool_count_ < SCALAR_POOL_CAP) {
        NEXT(ptr) = (struct variable *)V->scalar_pool_head_;
        V->scalar_pool_head_ = ptr;
        V->scalar_pool_count_++;
    } else {
        free(PHDR(ptr));
    }
}

/* --------------------------------------------------------------------------
 * Per-thread freelist for plain VARIABLE view-wrappers (no embedded MATRIX).
 * Used for ETYPE_NAME and ETYPE_CONST results that borrow an existing MATRIX.
 * --------------------------------------------------------------------------*/
#define WRAPPER_POOL_CAP  32


static void wrapper_pool_push(VARIABLE *ptr)
{
    struct vtls_s *V = &vtls;
    MTC_TLS_PIN(V);
    live_unlink(&V->wrapper_live_, PHDR(ptr));
    if (V->wrapper_pool_count_ < WRAPPER_POOL_CAP) {
        NEXT(ptr) = (struct variable *)V->wrapper_pool_head_;
        V->wrapper_pool_head_ = ptr;
        V->wrapper_pool_count_++;
    } else {
        free(PHDR(ptr));
    }
}

VARIABLE *var_wrapper_new(MATRIX *m)
/*======================================================================
?  Return a pool-backed VARIABLE view-wrapper borrowing MATRIX m.
|  Increments m->refcount. Free with var_delete_temp / var_delete_temp_el.
^=====================================================================*/
{
    struct vtls_s *V = &vtls;
    MTC_TLS_PIN(V);
    VARIABLE *ptr;
    if (V->wrapper_pool_head_) {
        ptr = V->wrapper_pool_head_;
        V->wrapper_pool_head_ = (VARIABLE *)NEXT(ptr);
        V->wrapper_pool_count_--;
    } else {
        POOL_HDR *h = (POOL_HDR *)malloc(sizeof(POOL_HDR) + VARIABLESIZE);
        if (!h) error("Can't alloc mem.\n");
        ptr = PBLK(h);
    }
    live_link(&V->wrapper_live_, PHDR(ptr), &V->live_seq_);
    NEXT(ptr) = NULL;
    NAME(ptr) = NULL;
    ptr->changed = VAR_WRAPPER_POOL_FLAG;
    ptr->this = m;
    REFCNT(ptr)++;
    return ptr;
}

VARIABLE *const_new(char *name, int type, int nrow, int ncol)
/*======================================================================
?  return a new global VARIABLE given name, type, and matrix size.
|  VARIABLE is linked to CONSTANTS lists.
|
=  pointer to a new VARIABLE
&  mat_new(), lst_add(), ALLOCMEM, FREEMEM, STRCOPY
^=====================================================================*/
{
  VARIABLE *ptr;

  /*
       Allocate the structure and link to global list of VARIABLES.
  */

  ptr =   (VARIABLE *)ALLOCMEM(VARIABLESIZE);    /* list entry          */
  ptr->this = mat_new(type, nrow, ncol);         /* allocate new MATRIX */
  REFCNT(ptr) = 1;                               /* one reference       */
  NAME(ptr) = STRCOPY(name);                     /* name as given       */

  lst_add(CONSTANTS, (LIST *)ptr);               /* add to list   */

  return ptr;
}

VARIABLE *var_new(char *name, int type, int nrow, int ncol)
/*======================================================================
?  return a new global VARIABLE given name, type, and matrix size.
|  VARIABLE is linked to VARIABLES list.
|
=  pointer to a new VARIABLE
&  var_check(), lst_add(), ALLOCMEM, FREEMEM, STRCOPY
^=====================================================================*/
{
  VARIABLE *ptr;

  /*
   * Delete old definition of name if any...
   */
  var_delete(name);

  /*
   *    Allocate the structure and link to global list of VARIABLES.
   */
  ptr =   (VARIABLE *)ALLOCMEM(VARIABLESIZE);    /* list entry          */
  ptr->this = mat_new(type, nrow, ncol);         /* allocate new MATRIX */
  REFCNT(ptr) = 1;                               /* one reference       */
  NAME(ptr) = STRCOPY(name);                     /* name as given       */

  lst_addhead(VARIABLES, (LIST *)ptr);           /* add to list */

  return ptr;
}

void var_create_vector( char *name, int ntime, int ncol, double *data )
{
    VARIABLE *var = var_new( name,TYPE_DOUBLE, ntime, ncol );
    int i;

    if (!MAT_DATA_EMBEDDED(var->this))
        FREEMEM( MATR(var) );
    MATR(var) = data;
}

VARIABLE *var_rename(VARIABLE *ptr, char *str)
{
  VARIABLE *res;

  if (ptr == (VARIABLE *)NULL) return NULL;

  res = (VARIABLE *)lst_find_cached( VARIABLES, str );

  if (res == NULL && REFCNT(ptr) > 1)
  {
    res = (VARIABLE *)ALLOCMEM(VARIABLESIZE);
    NAME(res) = STRCOPY(str);
    res->this = mat_copy(ptr->this);
    REFCNT(res) = 1;
    lst_addhead(VARIABLES, (LIST *)res);
  }
  else if (res == NULL)
  {
    res = (VARIABLE *)ALLOCMEM(VARIABLESIZE);
    NAME(res) = STRCOPY(str);
    if (VAR_SCALAR_COMBINED(ptr)) {
      /* MATRIX is embedded in ptr's combined block — must copy, not share,
       * so var_delete_temp(ptr) can safely free the whole block. */
      res->this = mat_copy(ptr->this);
      REFCNT(res) = 1;
    } else {
      res->this = ptr->this;
      REFCNT(res)++;
    }
    lst_addhead(VARIABLES, (LIST *)res);
  }
  else
  {
     if ( res != ptr )
     {
#if 1
         /* In-place copy only if res owns its matrix: a matrix shared
          * with another variable (e.g. after "a = b") must not be
          * overwritten, or the other variable changes too. */
         if ( NROW(res) == NROW(ptr) && NCOL(res) == NCOL(ptr) &&
              TYPE(res) == TYPE(ptr) && REFCNT(res) == 1 )
         {
             if ( MATR(res) != MATR(ptr) )
               memcpy( MATR(res),MATR(ptr), NROW(res)*NCOL(res)*sizeof(double) );
         }
         else
#endif
         {
            if (--REFCNT(res) == 0)
            {
                if (!MAT_DATA_EMBEDDED(res->this))
                    FREEMEM( (char *)MATR(res) );
                FREEMEM( (char *)res->this );
             }
            if (VAR_SCALAR_COMBINED(ptr)) {
              res->this = mat_copy(ptr->this);
              REFCNT(res) = 1;
            } else {
              res->this = ptr->this;
              REFCNT(res)++;
            }
            MTC_SET_DIRTY();
         }
     }
  }

  if ( res != ptr ) var_delete_temp(ptr);

  return res;
}



/*
 * Capture mode for mtc_eval_real(): while on, var_print() of a real matrix
 * appends its values (row by row, i.e. in the order "rowform" would print
 * them) to a buffer instead of formatting text.  This gives the caller the
 * same numbers the text path would, without sprintf/strtod and without
 * truncating to the print precision.  Only used in "rowform" output mode,
 * where the text output is nothing but the numbers.
 */

void var_capture_begin(void)
{
  var_capture = TRUE;
  var_cap_n = 0;
}

double *var_capture_end(int *n)
{
  var_capture = FALSE;
  *n = var_cap_n;
  return var_cap_buf;
}

VARIABLE *var_format(VARIABLE *var)
{
  mtc_tls.fmt_gen++;    /* see var_batch_ans() */

  if (*MATR(var) > 0 && *MATR(var) < 20)
  {
    var_pprec = *MATR(var);
  }

  if (NEXT(var) != NULL)
  {
    char *frm = var_to_string(NEXT(var));

    if (strcmp(frm,"input") == 0)
    {
      var_pinp = TRUE;
    }
    else
    {
      var_pinp = FALSE;
      if ( strcmp(frm,"rowform") == 0)
         var_rowintime = TRUE;
      else
         var_rowintime = FALSE;
    }
    FREEMEM(frm);
  }

  return (VARIABLE *)NULL;
}

/*
 * Fast path of mtc_eval() for a scalar statement: what put_result() does
 * for a real scalar result going to "ans" and printed in capture mode, when
 * that needs no allocation (capture mode on and room in its buffer, "ans" an
 * unshared real scalar).  var_scalar_ans(nout) returns "ans" if so and
 * nout more values can be captured, else NULL; var_scalar_capture() then
 * captures a value.
 */
static VARIABLE *var_ans_scalar(MTC_TLS *T);

VARIABLE *var_scalar_ans(int nout)
{
  MTC_TLS *T = &mtc_tls;

  MTC_TLS_PIN(T);
  if (!(var_capture && var_rowintime && !var_pinp) || var_cap_n + nout > var_cap_size)
    return NULL;
  return var_ans_scalar(T);
}

/*
 * The same check for the bytecode batches of mtc_eval_batch(), which stand
 * for mtc_eval_real() calls (capture mode on, buffer empty) without turning
 * capture mode on: "ans" if a value printed by a scalar statement would be
 * captured and "ans" is an unshared real scalar, else NULL.  The output
 * mode part stays true until format() changes it (mtc_tls.fmt_gen): the
 * capture buffer never shrinks.
 */
VARIABLE *var_batch_ans(void)
{
  MTC_TLS *T = &mtc_tls;

  MTC_TLS_PIN(T);
  if (!(var_rowintime && !var_pinp) || var_cap_size < 1) return NULL;
  return var_ans_scalar(T);
}

/* "ans" if it is an unshared real scalar, else NULL. */
static VARIABLE *var_ans_scalar(MTC_TLS *T)
{
  /* "ans" lookup, valid while the symbol generations are unchanged */
  static VARIABLE *ans_ptr = NULL;
  static int ans_gen = 0, ans_bgen = 0, ans_hash = -1;
#pragma omp threadprivate(ans_ptr, ans_gen, ans_bgen, ans_hash)
  VARIABLE *ans;

  if (ans_hash < 0) ans_hash = symgen_hash("ans");
  if (ans_ptr && ans_gen == T->symgen && ans_bgen == T->symgen_bucket[ans_hash])
    ans = ans_ptr;
  else
  {
    ans = ans_ptr = (VARIABLE *)lst_find_cached(VARIABLES, "ans");
    ans_gen = T->symgen;
    ans_bgen = T->symgen_bucket[ans_hash];
  }
  if (!ans || TYPE(ans) != TYPE_DOUBLE || NROW(ans) != 1 || NCOL(ans) != 1 ||
      REFCNT(ans) != 1)
    return NULL;
  return ans;
}

void var_scalar_capture(double v)
{
  var_cap_buf[var_cap_n++] = v;
}

void var_print(VARIABLE *ptr)
{
  double maxp, minp, maxx;
  int i, j, k;
  char fmt[80];

  if (ptr == (VARIABLE *)NULL) return;

  if (var_capture && var_rowintime && !var_pinp && TYPE(ptr) == TYPE_DOUBLE)
  {
    k = NROW(ptr) * NCOL(ptr);
    if (var_cap_n + k > var_cap_size)
    {
      var_cap_size = 2 * (var_cap_n + k) + 16;
      var_cap_buf = (double *)realloc(var_cap_buf, var_cap_size * sizeof(double));
      if (!var_cap_buf) error("Can't alloc mem.\n");
    }
    memcpy(var_cap_buf + var_cap_n, MATR(ptr), k * sizeof(double));
    var_cap_n += k;
    return;
  }

  if (TYPE(ptr) == TYPE_STRING)
  {
    if (var_pinp)
      PrintOut( "%d %d %% \"",NROW(ptr),NCOL(ptr) );

    for(i = 0; i < NROW(ptr); i++)
    {
      for(j = 0; j < NCOL(ptr); j++)
        PrintOut( "%c",  (char)M(ptr,i,j));
      if (var_pinp)
      {
        if (i < NROW(ptr)-1)
          PrintOut("\"\\");
        else
          PrintOut("\"");
      }
      PrintOut( "\n");
    }
    return;
  }

  k = 0;
  do
  {
    if (var_pinp)
      PrintOut("%d %d %% ", NROW(ptr), NCOL(ptr));
    else if (NCOL(ptr) > 8 && !var_rowintime )
      PrintOut( "\nColumns %d trough %d\n\n",
              k, min(NCOL(ptr) - 1, k + 7));

    if (var_pinp || var_rowintime )
      sprintf(fmt, "%%.%dg",var_pprec );
    else
      sprintf(fmt, "%% %d.%dg",var_pprec+7,var_pprec);

    for(i = 0; i < NROW(ptr); i++)
    {
      if ( var_rowintime ) {
         for( j=0; j<NCOL(ptr); j++ ) {
           if ( j>0 ) PrintOut(" ");
           PrintOut( fmt, M(ptr,i,j));
         }
      } else {
         for(j = 0; j < 80/(var_pprec+7) && k + j < NCOL(ptr); j++)
           PrintOut( fmt, M(ptr,i,j+k));

         if (var_pinp)
           if (i < NROW(ptr)-1) PrintOut("\\");
       }

      PrintOut("\n");
    }

    k += j;
  } while(k < NCOL(ptr));
}

void var_delete(char *str)
{
    VARIABLE *ptr;

    ptr = var_check(str);

    if ( ptr != (VARIABLE *)NULL )
    {
        if ( --REFCNT(ptr) == 0 )
        {
            if (!MAT_DATA_EMBEDDED(ptr->this))
                FREEMEM((char *)MATR(ptr));
            FREEMEM((char *)ptr->this);
        }
        lst_free(VARIABLES, (LIST *)ptr);
     }

     return;
}

VARIABLE *var_vdelete(VARIABLE *var)
{
   var_delete( var_to_string( var ) );
   return (VARIABLE *)NULL;
}


void var_free(void)
{
    VARIABLE *ptr, *ptrn;

    for ( ptr = (VARIABLE *)VAR_HEAD; ptr; )
    {
        ptrn = NEXT(ptr);
        if ( NAME(ptr) ) FREEMEM(NAME(ptr));

        if (VAR_SCALAR_COMBINED(ptr)) {
            /* VARIABLE+MATRIX+data packed in one pool block (no ALLOC_LIST
             * header: never FREEMEM it). */
            scalar_pool_push(ptr);
        } else if (VAR_WRAPPER_POOLED(ptr)) {
            /* Pool block view wrapper; MATRIX is shared (owned by another var). */
            if ( --REFCNT(ptr) == 0 ) {
                if (!MAT_DATA_EMBEDDED(ptr->this))
                    FREEMEM((char *)MATR(ptr));
                FREEMEM((char *)ptr->this);
            }
            wrapper_pool_push(ptr);
        } else {
            /* Normal ALLOCMEM-allocated VARIABLE — FREEMEM is correct. */
            if ( --REFCNT(ptr) == 0 ) {
                if (!MAT_DATA_EMBEDDED(ptr->this))
                    FREEMEM((char *)MATR(ptr));
                FREEMEM((char *)ptr->this);
            }
            FREEMEM((char *)ptr);
        }
        ptr = ptrn;
    }

    listheaders[VARIABLES].next = (LIST *)NULL; SYMGEN_BUMP();

    return;
}

void const_free(void)
{
    VARIABLE *ptr;

    for( ptr = (VARIABLE *)CONST_HEAD; ptr; ptr = NEXT(ptr) )
    {
        if ( --REFCNT(ptr) == 0 )
        {
            if (!MAT_DATA_EMBEDDED(ptr->this))
                FREEMEM((char *)MATR(ptr));
            FREEMEM((char *)ptr->this);
        }
    }

    lst_purge(CONSTANTS);

    return;
}

VARIABLE *var_varlist(void)
/*======================================================================
?  print a list of VARIABLES for the user
|
=  (VARIABLE *)NULL
&  lst_print()
^=====================================================================*/
{
    lst_print(CONSTANTS); lst_print(VARIABLES);

    return NULL;
}

VARIABLE *var_ccheck(VARIABLE *var)
/*======================================================================
?  look for a VARIABLE from the global list of VARIABLES and return
|  it or (VARIABLE *)NULL if not found.
|
=  VARIABLE *
&  var_check(), var_to_string()
^=====================================================================*/
{
    VARIABLE *res;
    char *str;
    int i, n;

    for(n = 0, res = var; res != NULL; n++, res=NEXT(res));
    res = var_temp_new(TYPE_DOUBLE, 1, n);

    for( i=0; i<n; i++, var=NEXT(var) )
    {
        str = var_to_string(var);

       if ( var_check(str) == NULL )
           M(res,0,i) = FALSE;
       else
           M(res,0,i) = TRUE;

       FREEMEM(str);
    }

    return res;
}

/*
 * Small per-thread cache of recent successful variable lookups, so that
 * names looked up on every evaluation ("tx", "ans") don't cost a strcmp walk
 * through the variable list each time.  An entry is valid while the symbol
 * generation counters for its name are unchanged (see mtc_symgen in matc.h):
 * any add/remove of an item of that name, or any list head swap, invalidates.
 * Only found items are cached.  'which' is VARIABLES, or VAR_OR_CONST for the
 * var_check() lookup order (VARIABLES, then CONSTANTS).
 */


static LIST *lst_find_cached(int which, char *name)
{
    struct vtls_s *V = &vtls;   /* thread-local addresses once (see MTC_TLS) */
    MTC_TLS *T = &mtc_tls;
    MTC_TLS_PIN(V); MTC_TLS_PIN(T);
    VCACHE *e;
    LIST *res;
    int i;

    for(i = 0; i < VCACHE_N; i++)
    {
        e = &V->vcache_[i];
        if (e->ptr && e->which == which && e->gen == T->symgen &&
            e->bgen == T->symgen_bucket[e->hash] && strcmp(e->name, name) == 0)
            return e->ptr;
    }

    if (which == VAR_OR_CONST)
    {
        if ((res = lst_find(VARIABLES, name)) == NULL)
            res = lst_find(CONSTANTS, name);
    }
    else
        res = lst_find(which, name);

    if (res && strlen(name) < VCACHE_NAMELEN)
    {
        e = &V->vcache_[V->vcache_next_];
        V->vcache_next_ = (V->vcache_next_ + 1) % VCACHE_N;
        strcpy(e->name, name);
        e->which = which;
        e->hash  = symgen_hash(name);
        e->gen   = T->symgen;
        e->bgen  = T->symgen_bucket[e->hash];
        e->ptr   = res;
    }
    return res;
}

VARIABLE *var_check(char *str)
/*======================================================================
?  look for a VARIABLE from the global list of VARIABLES and return
|  it or (VARIABLE *)NULL if not found.
|
=  VARIABLE *
&  lst_find()
^=====================================================================*/
{
  return (VARIABLE *)lst_find_cached(VAR_OR_CONST, str);
}

VARIABLE *var_temp_copy(VARIABLE *from)
/*======================================================================
?  Make a temporary (not linked to global list of VARIABLES)
|  copy of a VARIABLE *from and.
|
=  pointer to new VARIABLE
&  ALLOCMEM
^=====================================================================*/
{
    VARIABLE *to;

    /*
     *  if there's nothing to copy return.
     */
    if ( from == NULL ) return NULL;

    to = (VARIABLE *)ALLOCMEM(VARIABLESIZE);  /* list entry */
    to->this = mat_copy(from->this);
    REFCNT(to) = 1;

    return to;
}

VARIABLE *var_temp_new(int type, int nrow, int ncol)
/*======================================================================
?  Make a new temporary (not linked to global list of VARIABLES)
|  VARIABLE, type and matrix dimensions from function parameters.
|
=  pointer to new VARIABLE entry
&  ALLOCMEM
^=====================================================================*/
{
    VARIABLE *ptr;
    MATRIX   *mat;

    if (type == TYPE_DOUBLE && nrow == 1 && ncol == 1) {
        /* Pop from per-thread pool (or malloc on first use).
         * Pool blocks bypass ALLOC_HEAD tracking; never pass to FREEMEM. */
        ptr = scalar_pool_pop();
        NEXT(ptr) = NULL;
        NAME(ptr) = NULL;
        ptr->changed = 0;
        mat = (MATRIX *)((char *)ptr + VARIABLESIZE);
        mat->type     = TYPE_DOUBLE;
        mat->refcount = 1;
        mat->nrow     = mat->ncol = 1;
        mat->data     = (double *)((char *)mat + MATRIXSIZE);
        *mat->data    = 0.0;
        ptr->this     = mat;
        return ptr;
    }

    ptr = (VARIABLE *)ALLOCMEM(VARIABLESIZE);
    ptr->this = mat_new(type, nrow, ncol);
    REFCNT(ptr) = 1;

    return ptr;
}


void var_copy_transpose(char *name, double *values, int nrows, int ncols)
{
  VARIABLE *var;
  int i,j;

  var = var_check(name);
  if(!var) return;

  for(i=0; i<min(nrows,NROW(var)); i++)
  for(j=0; j<min(ncols,NCOL(var)); j++)
    values[nrows*i+j] = M(var,j,i);
}


void var_delete_temp_el( VARIABLE *ptr )
{
    if ( ptr != NULL )
    {
        if ( --REFCNT(ptr) == 0 )
        {
            if (VAR_SCALAR_COMBINED(ptr)) {
                /* Combined scalar pool block: return VARIABLE+MATRIX+data. */
                scalar_pool_push(ptr);
            } else if (VAR_WRAPPER_POOLED(ptr)) {
                /* View wrapper: MATRIX has no more references — free it,
                 * then return the bare VARIABLE block to the wrapper pool. */
                if (!MAT_DATA_EMBEDDED(ptr->this))
                    FREEMEM((char *)MATR(ptr));
                FREEMEM((char *)ptr->this);
                wrapper_pool_push(ptr);
            } else {
                if (!MAT_DATA_EMBEDDED(ptr->this))
                    FREEMEM((char *)MATR(ptr));
                FREEMEM((char *)ptr->this);
                FREEMEM((char *)ptr);
            }
        } else {
            /* REFCNT > 0: MATRIX still referenced by another variable.
             * Recycle the VARIABLE wrapper only (not the MATRIX). */
            if (VAR_SCALAR_COMBINED(ptr))
                /* never shared — dead branch */;
            else if (VAR_WRAPPER_POOLED(ptr))
                wrapper_pool_push(ptr);
            else
                FREEMEM((char *)ptr);
        }
    }
    return;
}

void var_delete_temp( VARIABLE *head )
{
    VARIABLE *ptr, *ptr1;

    for( ptr = head; ptr; )
    {
        ptr1 = NEXT(ptr);
        var_delete_temp_el(ptr);
        ptr = ptr1;
    }
    return;
}

void var_release_live_temps(unsigned long mark)
/*======================================================================
?  Error recovery: release the pooled temporaries allocated after 'mark'
|  that the aborted evaluation left live.  Wrappers first: a wrapper may
|  borrow the MATRIX embedded in a scalar block (a function parameter),
|  whose own reference keeps it alive until the block itself is released.
|  Must run before mem_free_all(), as a wrapper may hold the last reference
|  to a MATRIX on the ALLOC_HEAD list.
^=====================================================================*/
{
    VARIABLE *ptr;

    while (wrapper_live && wrapper_live->seq > mark)
    {
        ptr = PBLK(wrapper_live);
        if ( --REFCNT(ptr) == 0 )
        {
            if (!MAT_DATA_EMBEDDED(ptr->this))
                FREEMEM((char *)MATR(ptr));
            FREEMEM((char *)ptr->this);
        }
        wrapper_pool_push(ptr);
    }

    while (scalar_live && scalar_live->seq > mark)
        scalar_pool_push(PBLK(scalar_live));
}

char *var_to_string(VARIABLE *ptr)
{
    char *str;
    int i;

    str = ALLOCMEM(NCOL(ptr)+1);

    for( i=0; i<NCOL(ptr); i++ )
    {
        str[i] = (char)M(ptr, 0, i);
    }

    return str;
}

void var_reset_status(char *name)
{
   VARIABLE *ptr = var_check(name);

   if ( ptr ) ptr->changed = 0;
}

VARIABLE *var_com_free()
{
  VARIABLE *ptr;

  var_free();
  return NULL;
}


int var_get_status(char *name)
{
   VARIABLE *ptr = var_check(name);

   if ( ptr )
      return ptr->changed;
   else
      return 0;
}

void var_com_init(void)
{
   static char *existsHelp =
   {
       "exists(name)\n"
       "Return TRUE if variable by given name exists otherwise return FALSE.\n"
   };

   static char *whoHelp =
   {
       "who\n"
       "Gives list of currently defined variables.\n"
   };

   static char *formatHelp =
   {
      "format(precision)\n"
      "Set number of digits used in printing values in MATC.\n\n"
   };

   static char *deleteHelp =
   {
      "delete(name)\n"
      "Delete a variable with given name.\n"
   };

   static char *clearHelp =
   {
      "clear()\n"
      "Clear all variables.\n"
   };

   com_init( "exists",  FALSE, FALSE, var_ccheck , 1, 1000, existsHelp );
   com_init( "who"   ,  FALSE, FALSE, var_varlist, 0, 0,    whoHelp    );
   com_init( "format" , FALSE, FALSE, var_format, 1, 2,     formatHelp );
   com_init( "delete",  FALSE, FALSE, var_vdelete, 1, 1,    deleteHelp );
   com_init( "clear",   FALSE, FALSE, var_com_free, 0, 0,    clearHelp );
}

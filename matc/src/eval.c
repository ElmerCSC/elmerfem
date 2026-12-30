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
 *     Evaluate expression threes in format parsed by parser.c.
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
/***********************************************************************
|
|  EVAL.C - Last Edited 6. 8. 1988
|
***********************************************************************/
#include "../config.h"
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
 * $Id: eval.c,v 1.5 2006/02/02 06:51:16 jpr Exp $
 *
 * $Log: eval.c,v $
 * Revision 1.4  2005/08/25 13:44:22  vierinen
 * windoze stuff
 *
 * Revision 1.3  2005/05/27 12:26:20  vierinen
 * changed header install location
 *
 * Revision 1.2  2005/05/26 12:34:53  vierinen
 * windows stuff
 *
 * Revision 1.1.1.1  2005/04/14 13:29:14  vierinen
 * initial matc automake package
 *
 * Revision 1.2  1998/08/01 12:34:35  jpr
 *
 * Added Id, started Log.
 *
 *
 */

#include "elmer/matc.h"
#include <limits.h>

#define SCALAR_REAL(v) (TYPE(v) == TYPE_DOUBLE && NROW(v) == 1 && NCOL(v) == 1)

/* Result of operator function fn for real scalars (binary: a fn b, else
 * fn a), as the opr_* functions compute it for 1x1 operands.  Returns 0 if
 * fn has no scalar fast path. */
static int scalar_oper(void *fn, double a, double b, int binary, double *r)
{
  if (binary) {
    if      (fn == (void *)opr_add)  *r = a + b;
    else if (fn == (void *)opr_subs) *r = a - b;
    else if (fn == (void *)opr_mul || fn == (void *)opr_pmul) *r = a * b;
    else if (fn == (void *)opr_div)  *r = a / b;
    else if (fn == (void *)opr_pow)  *r = pow(a, b);
    else if (fn == (void *)opr_lt)   *r = (a <  b) ? 1 : 0;
    else if (fn == (void *)opr_le)   *r = (a <= b) ? 1 : 0;
    else if (fn == (void *)opr_gt)   *r = (a >  b) ? 1 : 0;
    else if (fn == (void *)opr_ge)   *r = (a >= b) ? 1 : 0;
    else if (fn == (void *)opr_eq)   *r = (a == b) ? 1 : 0;
    else if (fn == (void *)opr_neq)  *r = (a != b) ? 1 : 0;
    else if (fn == (void *)opr_or)   *r = (a || b) ? 1 : 0;
    else if (fn == (void *)opr_and)  *r = (a && b) ? 1 : 0;
    else return 0;
  } else {
    if      (fn == (void *)opr_minus) *r = -a;
    else if (fn == (void *)opr_not)   *r = (a == 0) ? 1 : 0;
    else if (fn == (void *)opr_trans) *r = a;
    else return 0;
  }
  return 1;
}

enum { SOP_NONE = -1, SOP_ADD = 1, SOP_SUB, SOP_MUL, SOP_DIV, SOP_POW,
       SOP_LT, SOP_LE, SOP_GT, SOP_GE, SOP_EQ, SOP_NEQ, SOP_OR, SOP_AND,
       SOP_NEG, SOP_NOT, SOP_TRANS };

/* The scalar operator code of an ETYPE_OPER node, looked up once. */
static int scalar_opcode(TREE *t)
{
  void *fn = VDATA(t);
  int op = SOP_NONE;

  if (t->tentry.scalar_op) return t->tentry.scalar_op;
  if (LEFT(t) && RIGHT(t)) {
    if      (fn == (void *)opr_add)  op = SOP_ADD;
    else if (fn == (void *)opr_subs) op = SOP_SUB;
    else if (fn == (void *)opr_mul || fn == (void *)opr_pmul) op = SOP_MUL;
    else if (fn == (void *)opr_div)  op = SOP_DIV;
    else if (fn == (void *)opr_pow)  op = SOP_POW;
    else if (fn == (void *)opr_lt)   op = SOP_LT;
    else if (fn == (void *)opr_le)   op = SOP_LE;
    else if (fn == (void *)opr_gt)   op = SOP_GT;
    else if (fn == (void *)opr_ge)   op = SOP_GE;
    else if (fn == (void *)opr_eq)   op = SOP_EQ;
    else if (fn == (void *)opr_neq)  op = SOP_NEQ;
    else if (fn == (void *)opr_or)   op = SOP_OR;
    else if (fn == (void *)opr_and)  op = SOP_AND;
  } else if (LEFT(t) || RIGHT(t)) {
    if      (fn == (void *)opr_minus) op = SOP_NEG;
    else if (fn == (void *)opr_not)   op = SOP_NOT;
    else if (fn == (void *)opr_trans) op = SOP_TRANS;
  }
  return t->tentry.scalar_op = op;
}

/* Same results as scalar_oper(). */
static double scalar_apply(int op, double a, double b)
{
  switch (op) {
    case SOP_ADD:   return a + b;
    case SOP_SUB:   return a - b;
    case SOP_MUL:   return a * b;
    case SOP_DIV:   return a / b;
    case SOP_POW:   return pow(a, b);
    case SOP_LT:    return (a <  b) ? 1 : 0;
    case SOP_LE:    return (a <= b) ? 1 : 0;
    case SOP_GT:    return (a >  b) ? 1 : 0;
    case SOP_GE:    return (a >= b) ? 1 : 0;
    case SOP_EQ:    return (a == b) ? 1 : 0;
    case SOP_NEQ:   return (a != b) ? 1 : 0;
    case SOP_OR:    return (a || b) ? 1 : 0;
    case SOP_AND:   return (a && b) ? 1 : 0;
    case SOP_NEG:   return -a;
    case SOP_NOT:   return (a == 0) ? 1 : 0;
    default:        return a;   /* SOP_TRANS */
  }
}

/*
 * Allocation-free evaluation of a scalar expression tree: numbers,
 * parentheses, the operators of scalar_oper(), variables holding a real
 * scalar, elements of real variables with scalar constant-like indexes and
 * pointwise builtin functions of scalar arguments, all with the same results
 * as evaltree().  Returns 0 for anything else, including all error cases,
 * which evaltree() then handles; the node is then marked so that the
 * evaltree() descent of the same statement doesn't retry it.
 * Only side-effect-free constructs are accepted, so an abandoned attempt
 * needs no undoing.
 */
/*
 * Pending results of mtc_scalar_program(): values assigned to existing
 * scalar variables, the state of "ans" and the printed values.  Nothing is
 * written to the variables before the whole program has run.
 */
#define SHADOW_N 16
typedef struct {
  int nvar, nout;
  VARIABLE *var[SHADOW_N];
  double val[SHADOW_N];
  VARIABLE *ans;                /* "ans" at start, may be NULL */
  int ans_state;                /* 0 unchanged, 1 deleted, 2 set */
  double ans_val;
  double out[SHADOW_N];
} SCALAR_SHADOW;

/* Value of variable var as seen by the running scalar program: 0 if it
 * can't be used (deleted "ans"), 2 if *v is the pending value, 1 if the
 * variable itself is to be read. */
static int shadow_get(SCALAR_SHADOW *sh, VARIABLE *var, double *v)
{
  int i;
  if (var == sh->ans && sh->ans) {
    if (sh->ans_state == 1) return 0;
    if (sh->ans_state == 2) { *v = sh->ans_val; return 2; }
    return 1;
  }
  for (i = 0; i < sh->nvar; i++)
    if (sh->var[i] == var) { *v = sh->val[i]; return 2; }
  return 1;
}

static int shadow_set(SCALAR_SHADOW *sh, VARIABLE *var, double v)
{
  int i;
  for (i = 0; i < sh->nvar; i++)
    if (sh->var[i] == var) { sh->val[i] = v; return 1; }
  if (sh->nvar >= SHADOW_N) return 0;
  sh->var[sh->nvar] = var;
  sh->val[sh->nvar++] = v;
  return 1;
}

static int eval_scalar(MTC_TLS *T, TREE *t, double *v, int depth);

static int eval_scalar_name(MTC_TLS *T, TREE *t, double *v, int depth)
{
  TREE *arg;
  double x[3];
  int n;

  /* the name must resolve (cached) as in evaltree */
  if (t->tentry.res_gen != T->symgen ||
      t->tentry.res_bgen != T->symgen_bucket[t->tentry.res_hash])
    return 0;

  for (n = 0, arg = ARGS(t); arg; arg = NEXT(arg), n++)
    if (n >= 3 || !eval_scalar(T, arg, &x[n], depth + 1)) return 0;

  if (t->tentry.res_kind == RES_VARIABLE)
  {
    VARIABLE *var = (VARIABLE *)t->tentry.res_ptr;
    int rows = NROW(var), cols = NCOL(var);

    if (T->scalar_shadow)
    {
      /* pending value of a variable assigned by the running program */
      double sv;
      switch (shadow_get((SCALAR_SHADOW *)T->scalar_shadow, var, &sv))
      {
        case 0: return 0;
        case 2:
          if (n > 2 || (n >= 1 && x[0] != 0) || (n == 2 && x[1] != 0)) return 0;
          *v = sv;
          return 1;
      }
    }
    if (TYPE(var) != TYPE_DOUBLE) return 0;
    if (rows == 1 && cols == 1)
    {
      /* a scalar: indexes, if any, must be 0 (see com_el) */
      if ((n >= 1 && x[0] != 0) || (n >= 2 && x[1] != 0) || n > 2) return 0;
      *v = M(var, 0, 0);
      return 1;
    }
    if (n == 1)         /* linear index into the row-major data */
    {
      if (!(x[0] >= 0 && x[0] < (double)rows * cols)) return 0;
      *v = MATR(var)[(int)x[0]];
      return 1;
    }
    if (n == 2)
    {
      if (!(x[0] >= 0 && x[0] < rows && x[1] >= 0 && x[1] < cols)) return 0;
      *v = M(var, (int)x[0], (int)x[1]);
      return 1;
    }
    return 0;
  }

  if (t->tentry.res_kind == RES_COMMAND)
  {
    COMMAND *com = (COMMAND *)t->tentry.res_ptr;

    if (!(com->flags & CMDFLAG_PW) || n < 1 || n < com->minp || n > com->maxp)
      return 0;
    switch (n)
    {
      case 1: *v = ((double (*)(double)) com->sub)(x[0]); break;
      case 2: *v = ((double (*)(double, double)) com->sub)(x[0], x[1]); break;
      case 3: *v = ((double (*)(double, double, double)) com->sub)(x[0], x[1], x[2]); break;
    }
    return 1;
  }

  return 0;
}

static int assign_name_conflict(TREE *t);

/* Runs clauses like evalclause() would, for programs of expression
 * statements, assignments to existing unshared real scalars and if/else
 * with scalar conditions, into the shadow store.  0: can't (do nothing). */
static int scalar_clauses(MTC_TLS *T, CLAUSE *root, SCALAR_SHADOW *sh)
{
  double v;

  while (root)
  {
    if (root->data == endsym) return 1;
    T->cmd_seq++;

    switch (root->data)
    {
      case nullsym:
        break;

      case assignsym:
      {
        TREE *target = root->this;
        VARIABLE *var = NULL;

        if (!LINK(root)) return 0;
        if (target)
        {
          /* plain existing variable, name check as in evalclause */
          if (ARGS(target)) return 0;
          if (target->tentry.res_kind != RES_ASSIGN_OK ||
              target->tentry.res_gen != T->symgen ||
              target->tentry.res_bgen != T->symgen_bucket[target->tentry.res_hash])
            return 0;
          var = (VARIABLE *)target->tentry.res_ptr;
          if (!var || TYPE(var) != TYPE_DOUBLE || NROW(var) != 1 || NCOL(var) != 1 ||
              REFCNT(var) != 1)
            return 0;
        }
        if (!eval_scalar(T, LINK(root)->this, &v, 0)) return 0;

        if (var && var != sh->ans)
        {
          /* x = expr: "ans" is deleted, x set */
          if (!shadow_set(sh, var, v)) return 0;
          if (sh->ans) sh->ans_state = 1;
          else return 0;  /* keep it simple: "ans" must exist */
        }
        else
        {
          /* expr (or ans = expr): "ans" set; printed unless assignment */
          if (!sh->ans) return 0;
          sh->ans_state = 2;
          sh->ans_val = v;
          if (!var) {
            if (sh->nout >= SHADOW_N) return 0;
            sh->out[sh->nout++] = v;
          }
        }
        root = LINK(root);
        break;
      }

      case ifsym:
        if (!eval_scalar(T, root->this, &v, 0)) return 0;
        if (v == 0)
        {
          root = root->jmp;
          if (root->data == elsesym)
          {
            if (!scalar_clauses(T, LINK(root), sh)) return 0;
            root = root->jmp;
          }
        }
        else
        {
          if (!scalar_clauses(T, LINK(root), sh)) return 0;
          root = root->jmp;
          if (root->data == elsesym) root = root->jmp;
        }
        break;

      default:
        return 0;
    }
    root = LINK(root);
  }
  return 1;
}

/*
 * Whole compiled program fast path (mtc_eval): a small program of scalar
 * statements (see scalar_clauses()) in capture mode, whose results can be
 * stored without allocation.  Does what evalclause() would and returns 1,
 * or returns 0 having changed nothing.
 */
int mtc_scalar_program(CLAUSE *root)
{
  VARIABLE *var_scalar_ans(int nout);
  void var_scalar_capture(double v);
  SCALAR_SHADOW sh;
  MTC_TLS *T = &mtc_tls;
  int i, ok;

  MTC_TLS_PIN(T);

  /* capture mode with "ans" an unshared real scalar */
  if ((sh.ans = var_scalar_ans(1)) == NULL) return 0;
  sh.nvar = sh.nout = 0;
  sh.ans_state = 0;

  T->scalar_shadow = &sh;
  ok = scalar_clauses(T, root, &sh);
  T->scalar_shadow = NULL;

  /* the "ans" deleted at the end, or more output than fits: full path */
  if (!ok || sh.ans_state == 1 || !var_scalar_ans(sh.nout)) return 0;

  /* commit */
  for (i = 0; i < sh.nvar; i++)
  {
    M(sh.var[i], 0, 0) = sh.val[i];
    sh.var[i]->changed = 1;
  }
  if (sh.ans_state == 2)
  {
    M(sh.ans, 0, 0) = sh.ans_val;
    sh.ans->changed = 1;
  }
  for (i = 0; i < sh.nout; i++) var_scalar_capture(sh.out[i]);
  return 1;
}

static int eval_scalar(MTC_TLS *T, TREE *t, double *v, int depth)
{
  int ok = 0;

  if (!t || LINK(t) || SUBS(t) || depth > 100) return 0;
  if (t->tentry.scalar_fail == T->cmd_seq) return 0;

  switch (ETYPE(t))
  {
    case ETYPE_NUMBER:
      *v = DDATA(t);
      return 1;

    case ETYPE_EQUAT:
      ok = eval_scalar(T, LEFT(t), v, depth + 1);
      break;

    case ETYPE_OPER:
    {
      double a, b = 0.0;
      int op = scalar_opcode(t);

      if (op == SOP_NONE) break;
      if (LEFT(t) && RIGHT(t))
        ok = eval_scalar(T, LEFT(t), &a, depth + 1) &&
             eval_scalar(T, RIGHT(t), &b, depth + 1);
      else
        ok = eval_scalar(T, LEFT(t) ? LEFT(t) : RIGHT(t), &a, depth + 1);
      if (ok) *v = scalar_apply(op, a, b);
      break;
    }

    case ETYPE_NAME:
      ok = eval_scalar_name(T, t, v, depth);
      break;
  }

  if (!ok) t->tentry.scalar_fail = T->cmd_seq;
  return ok;
}


VARIABLE *evaltree(TREE *root)
/*======================================================================
?  Evaluate the equation tree (real hard). The tree might be a list of
|  trees. If there is more than one tree in the list, the return value
|  will be a single column vector, the result from each tree is
|  concatenated to this vector. If there's only one tree, return
|  value is tree's evaluated result.
|
&  strlen(), fopen(), fclose(), var_temp_new(), var_temp_copy(),
|  var_delete_temp(), com_check(), var_check(), fnc_check(),
|  fnc_exec(), com_pointw(), com_source()
|
^=====================================================================*/
{

  VARIABLE *first,     /* used to hold start address for    */
                       /* temporary list of VARIABLES, the  */
                       /* evaluated trees results           */
            *subs,     /* indexes for tree elements         */
            *par,      /* parameters for tree elements      */
            *res,      /* result is returned in this var.   */
                       /* probably used as a temporary too  */
            *leftptr,  /* result from left leaf             */
            *rightptr, /* result from right leaf            */
            *tmp,      /* can't manage without these        */
            *tmp1;

  FUNCTION *fnc;       /* needed, if someone's using defined functions */

  COMMAND *com;        /* needed, maybe */

  MATRIX *opres;       /* don't know really */

  TREE *argptr;        /* temporary */

  int i,               /* there's always reason for these         */
      dim,             /* the final dimension of the return value */
      argcount;        /* parameter count                         */

  char *resbeg;        /* for memcpying */

  FILE *fp;            /* used to check if a file exists */


  if (root == NULL) return NULL;

  /* Scalar expression: evaluate without temporaries. */
  if (!LINK(root) && !SUBS(root) &&
      (ETYPE(root) == ETYPE_OPER || (ETYPE(root) == ETYPE_NAME && ARGS(root))))
  {
    double v;
    if (eval_scalar(&mtc_tls, root, &v, 0))
    {
      tmp = var_temp_new(TYPE_DOUBLE, 1, 1);
      *MATR(tmp) = v;
      return tmp;
    }
  }

  dim = 0;  first = NULL;

/*-------------------------------------------------------------------*/

  /*
      while there's trees in the list.
  */
  while(root)
  {

    subs = par = tmp = NULL;

    /*
        check if the result will be indexed
    */
    argptr = SUBS(root);
    if (argptr)
    {
      subs = tmp = evaltree(argptr);
      argptr = NEXT(argptr);
      while(argptr)
      {
        NEXT(tmp) = evaltree(argptr);
        argptr = NEXT(argptr); tmp = NEXT(tmp);
      }
    }

    switch(ETYPE(root))
    {

    /******************************************************
              some kind of existing identifier.
    *******************************************************/
    case ETYPE_NAME:
      /*
          is there parameters for this one ?
          and how many ?
      */
      argptr = ARGS(root);
      argcount = 0;
      if (argptr)
      {
        par = tmp = evaltree(argptr);
        argptr = NEXT(argptr);
        argcount++;
        while(argptr)
        {
          argcount++;
          NEXT(tmp) = evaltree(argptr);
          argptr = NEXT(argptr); tmp = NEXT(tmp);
        }
      }


      /*
          resolve the name: builtin command, variable or user function,
          in that order of precedence.  The result is cached in the tree
          node and reused while no symbol list has changed (mtc_symgen).
      */
      com = (COMMAND *)NULL; tmp1 = (VARIABLE *)NULL; fnc = (FUNCTION *)NULL;
      if (root->tentry.res_gen == mtc_symgen &&
          root->tentry.res_bgen == mtc_symgen_bucket[root->tentry.res_hash])
      {
        switch(root->tentry.res_kind)
        {
          case RES_COMMAND:  com  = (COMMAND  *)root->tentry.res_ptr; break;
          case RES_VARIABLE: tmp1 = (VARIABLE *)root->tentry.res_ptr; break;
          case RES_FUNCTION: fnc  = (FUNCTION *)root->tentry.res_ptr; break;
        }
      }
      else
      {
        root->tentry.res_kind = RES_NONE;
        if ((com = com_check(SDATA(root))) != (COMMAND *)NULL)
        {
          root->tentry.res_kind = RES_COMMAND; root->tentry.res_ptr = com;
        }
        else if ((tmp1 = var_check(SDATA(root))) != (VARIABLE *)NULL)
        {
          root->tentry.res_kind = RES_VARIABLE; root->tentry.res_ptr = tmp1;
        }
        else if ((fnc = fnc_check(SDATA(root))) != (FUNCTION *)NULL)
        {
          root->tentry.res_kind = RES_FUNCTION; root->tentry.res_ptr = fnc;
        }
        if (root->tentry.res_kind != RES_NONE)
        {
          root->tentry.res_hash = symgen_hash(SDATA(root));
          root->tentry.res_gen  = mtc_symgen;
          root->tentry.res_bgen = mtc_symgen_bucket[root->tentry.res_hash];
        }
      }

      /*
          one of the builtin commands (sin, ones, help, ...)
      */
      if (com != (COMMAND *)NULL)
      {

        if (argcount < com->minp || argcount > com->maxp)
        {
          if (com->minp == com->maxp)
          {
            error( "Builtin function [%s] requires %d argument(s).\n", SDATA(root), com->minp);
          }
          else
          {
             error("Builtin function [%s] takes from %d to %d argument(s).\n",
                       SDATA(root), com->minp, com->maxp);
          }
        }


        if (com->flags & CMDFLAG_PW)
        {
          tmp = com_pointw((double (*)())com->sub, par);
        }
        else
        {
          tmp = ((VARIABLE *(*)(VARIABLE *)) (com->sub))(par);
        }
      }


      /*
          a variable name
      */
      else if (tmp1 != (VARIABLE *)NULL)
      {
        tmp = var_wrapper_new(tmp1->this);
        if (par != NULL)
        {
          subs = par; par = NULL;
        }
      }

      /*
          user defined function
      */
      else if (fnc != (FUNCTION *)NULL)
      {
        tmp = fnc_exec(fnc, par); par = NULL;
      }


      /*
           maybe a file name ?
      */
      else if ((fp = fopen(SDATA(root),"r")) != (FILE *)NULL)
      {
        fclose(fp);
        tmp = var_temp_new(TYPE_STRING, 1, strlen(SDATA(root)));
        for(i = 0; i < strlen(SDATA(root)); i++)
        {
          M(tmp, 0, i) = SDATA(root)[i];
        }
        (*com_source)(tmp);
        var_delete_temp(tmp);
        tmp = NULL;
      }

      /*
          troubles!
      */
      else
      {
        error("Undeclared identifier: [%s].\n", SDATA(root));
      }

      break;


    /******************************************************
                  single string constant
    *******************************************************/
    case ETYPE_STRING:
      tmp = var_temp_new(TYPE_STRING, 1, strlen(SDATA(root)));
      for(i = 0; i < strlen(SDATA(root)); i++)
      {
        M(tmp,0,i) = SDATA(root)[i];
      }
      break;

    /******************************************************
                  single numeric constant
    *******************************************************/
    case ETYPE_NUMBER:
      tmp = var_temp_new(TYPE_DOUBLE, 1, 1);
      M(tmp,0,0) = DDATA(root);
      break;

    /******************************************************
                    constant matrix
    *******************************************************/
    case ETYPE_CONST:
      tmp = var_wrapper_new(CDATA(root)->this);
      break;

    /******************************************************
                           huh ?
    *******************************************************/
    case ETYPE_EQUAT:
      tmp = evaltree(LEFT(root));
      break;

    /******************************************************
         left oper [right]
         oper = divide, multiply, transpose, power,...
    *******************************************************/
    case ETYPE_OPER:
      /*
       *   evaluate both leafs.
       */
      leftptr = rightptr = NULL; opres = NULL;

      leftptr  = evaltree(LEFT(root));
      rightptr = evaltree(RIGHT(root));

      /* An operand that gives no value (e.g. a user function that sets
       * none): the operator functions would dereference NULL. */
      if ((LEFT(root) && !leftptr) || (RIGHT(root) && !rightptr))
        error("Operand has no value.\n");

      /* Scalar fast path: real 1x1 operands of the elementwise operators,
       * computed directly into a pooled scalar (same result as the opr_*
       * functions, without allocating a matrix). */
      {
        VARIABLE *x = leftptr ? leftptr : rightptr;
        double r;
        if (x && SCALAR_REAL(x) &&
            (!(leftptr && rightptr) || SCALAR_REAL(rightptr)) &&
            scalar_oper(VDATA(root), M(x,0,0),
                        (leftptr && rightptr) ? M(rightptr,0,0) : 0.0,
                        (leftptr && rightptr) != 0, &r))
        {
          var_delete_temp(leftptr);
          var_delete_temp(rightptr);
          tmp = var_temp_new(TYPE_DOUBLE, 1, 1);
          *MATR(tmp) = r;
          break;
        }
      }

      if (leftptr && rightptr)
        opres = ((MATRIX *(*)(MATRIX *, MATRIX *)) (VDATA(root)))(leftptr->this, rightptr->this);
      else if (leftptr)
        opres = ((MATRIX *(*)(MATRIX *, MATRIX *)) (VDATA(root)))(leftptr->this, NULL);
      else if (rightptr)
        opres = ((MATRIX *(*)(MATRIX *, MATRIX *)) (VDATA(root)))(rightptr->this, NULL);

      var_delete_temp(leftptr);
      var_delete_temp(rightptr);

      if (opres != NULL)
      {
        if (opres->nrow == 1 && opres->ncol == 1 && opres->type == TYPE_DOUBLE) {
          /* Scalar result: use pool block to avoid ALLOCMEM overhead.
           * opres is at the head of ALLOC_HEAD here so mat_free is O(1). */
          tmp = var_temp_new(TYPE_DOUBLE, 1, 1);
          *MATR(tmp) = *opres->data;
          mat_free(opres);
        } else {
          tmp = (VARIABLE *)ALLOCMEM(VARIABLESIZE);
          tmp->this = opres;
          REFCNT(tmp) = 1;
        }
      }

      break;
    }

    /*
       if NULL result, don't really know what to do, so we try quitting.
    */
    /*
    if (tmp == (VARIABLE *)NULL)
    {
      if (subs) var_delete_temp(subs);
      if (par) var_delete_temp(par);
      if (first) var_delete_temp(first);
      return (VARIABLE *)NULL;
    }
    */

    /******************************************************
       deleting temporaries, preparing for next loop
    *******************************************************/
    if (subs != NULL)
    {
      if (tmp != NULL)
      {
        tmp1 = tmp;
        NEXT(tmp1) = subs;
        tmp = com_el(tmp1);
        var_delete_temp(tmp1);
      }
      else
      {
        var_delete_temp(subs);
      }
      tmp1 = subs = NULL;
    }

    if (first == NULL)
    {
      first = res = tmp;
    }
    else if (tmp != NULL)
    {
      NEXT(res) = tmp; res = NEXT(res);
    }

    if (subs) var_delete_temp(subs);
    if (par) var_delete_temp(par);

    if (tmp != NULL) dim += NROW(tmp) * NCOL(tmp);/* count size of the result */

    root = LINK(root);
  }
 /*-------------------------------------------------------------------*/

  /*
      there was only one tree, so return  it's result.
  */
  if (tmp == first) return first;

  /*
      it was a list of trees, concatenate the results
  */
  res = var_temp_new(TYPE(first), 1, dim);

  resbeg = (char *)MATR(res);
  for(tmp = first; tmp; tmp = NEXT(tmp))
  {
    memcpy(resbeg, (char *)MATR(tmp), MATSIZE(tmp));
    resbeg += MATSIZE(tmp);
  }
  /*
      and delete rest of the temporaries.
  */
  var_delete_temp(first);

  return res;
}

/*
 * Assignment target name check: the name must not be a user function, a
 * builtin command or a constant.  The "no conflict" result is cached in the
 * target's tree node (never evaluated itself, so its resolution cache is
 * free), valid while the symbol generation for the name is unchanged.
 */
static int assign_name_conflict(TREE *t)
{
  char *r = SDATA(t);

  if (t->tentry.res_kind == RES_ASSIGN_OK && t->tentry.res_gen == mtc_symgen &&
      t->tentry.res_bgen == mtc_symgen_bucket[t->tentry.res_hash])
    return FALSE;

  if (fnc_check(r) || com_check(r) || lst_find(CONSTANTS, r))
    return TRUE;

  t->tentry.res_kind = RES_ASSIGN_OK;
  t->tentry.res_ptr  = lst_find(VARIABLES, r);   /* for mtc_scalar_program() */
  t->tentry.res_hash = symgen_hash(r);
  t->tentry.res_gen  = mtc_symgen;
  t->tentry.res_bgen = mtc_symgen_bucket[t->tentry.res_hash];
  return FALSE;
}

VARIABLE *evalclause(CLAUSE *root)
/*======================================================================
?  Evaluate the operations list. The list contains equations trees
|  (actually lists of trees :-).
|
&  ALLOCMEM, FREEMEM, STRCOPY, var_temp_new(), var_delete_temp(),
&  var_check(), com_check(), fnc_check(), evaltree(),
^=====================================================================*/
{
  VARIABLE *ptr = NULL,
           *res, *par, *tmp;      /* used for something magic */

  TREE *argptr;                   /* pointer to parameters    */

  double *d;

  int i;

/*-------------------------------------------------------------------*/

  while(root)
  {
    if (root->data == endsym) return ptr;

    mtc_cmd_seq++;   /* new scope for eval_scalar() failure marks */

    switch(root->data)
    {
      /************************************************************
                       System call
      ************************************************************/
      case systemcall:
      {
#if defined(WIN32) || defined(MINGW32)
           FILE *fp = _popen( SDATA(root->this), "r" );
#else
           FILE *fp = popen( SDATA(root->this), "r" );
#endif
           static char s[121];
#pragma omp threadprivate (s)

           if ( !fp ) error( "systemcall: open failure: [%s].\n", SDATA(root->this) );

           while( fgets( s, 120, fp ) ) PrintOut( s );

#if defined(WIN32) || defined(MINGW32)
           _pclose( fp );
#else
           pclose( fp );
#endif
      }
      break;
      /************************************************************
                       Function definition
      ************************************************************/
      case funcsym:
      {

        FUNCTION *fnc;                    /* pointer to created function */
        TREE *tptr;                       /*  function parameters        */
        char *name = SDATA(root->this);   /* function name */
        int i, n, argcount;               /* well... */

        /*
            check for name conflicts
        */
        if (var_check(name) || com_check(name))
        {
          error( "Function not created [%s], identifier in use.\n",name);
        }

        /*
         *   allocate mem for FUNCTION structure and add it
         *   to the the FUNCTIONS list
         */
        if ((fnc = fnc_check(name))) fnc_free_entry(fnc);
        fnc = (FUNCTION *)ALLOCMEM(sizeof(FUNCTION));
        NAME(fnc) = STRCOPY(name);
        lst_add(FUNCTIONS, (LIST *)fnc);

        /*
         *   copy parameter names to the structure.
         */
        argcount = 0;
        for(tptr = ARGS(root->this); tptr; tptr = NEXT(tptr)) argcount++;
        if (argcount > 0)
        {
          fnc -> parnames = (char **)ALLOCMEM(argcount * sizeof(char *));
          for(i = 0, tptr = ARGS(root->this); tptr; tptr = NEXT(tptr))
            fnc -> parnames[i++] = STRCOPY(SDATA(tptr));
        }
        fnc -> parcount = argcount;

        /*
         *   copy help text if any to the structure.
         */
        argcount = n = 0;
        for( tptr = SUBS(root->this); tptr; tptr = NEXT(tptr))
        {
            if ( SDATA(tptr) )
            {
                argcount++;
                n += strlen( SDATA(tptr) );
            }
        }
        if ( argcount > 0 && n > 0)
        {
            fnc->help = (char *)ALLOCMEM( (n+argcount+1)*sizeof(char) );
            for( tptr = SUBS(root->this); tptr; tptr = NEXT(tptr) )
            {
                if ( SDATA(tptr) )
                {
                    strcat( fnc->help, SDATA(tptr) );
                    strcat( fnc->help, "\n" );
                }
            }
        }

        /*
         *   copy imported variable names to the structure.
         */
        argcount = 0;
        for(tptr = LEFT(root->this); tptr; tptr = NEXT(tptr)) argcount++;
        if (argcount > 0)
        {
          fnc -> imports = (char **)ALLOCMEM((argcount+1) * sizeof(char *));
          for(i = 0, tptr = LEFT(root->this); tptr; tptr = NEXT(tptr))
            fnc -> imports[i++] = STRCOPY(SDATA(tptr));
          fnc -> imports[i] = NULL;
        }
        else
          fnc -> imports = NULL;

        /*
         *   copy exported variable names to the structure.
         */
        argcount = 0;
        for(tptr = RIGHT(root->this); tptr; tptr = NEXT(tptr)) argcount++;
        if (argcount > 0)
        {
          fnc -> exports = (char **)ALLOCMEM((argcount+1) * sizeof(char *));
          for(i = 0, tptr = RIGHT(root->this); tptr; tptr = NEXT(tptr))
            fnc -> exports[i++] = STRCOPY(SDATA(tptr));
          fnc -> exports[i] = NULL;
        }
        else
          fnc -> exports = NULL;

        /*
            and finally the function body
        */
        fnc -> body = LINK(root); LINK(root) = NULL;

/*        PrintOut( "Function defined: [%s].\n", name); */

        return NULL;
      }


      /***************************************************************
                             statement
      ****************************************************************/
      case assignsym:
      {

        int  iflg = FALSE,          /* is the result indexed   */
             pflg = TRUE;           /* should it be printed to */
                                    /* output stream           */

        char *r = "ans";            /* resulted VARIABLE name  */

        par = NULL;

        /*
         *   there is an explicit assignment  (ie. x = x + 1, not x + 1)
         */
        if (root->this)
        {
          /*
           *  VARIABLE name
           */
          r = SDATA( root->this );

          /*
           *  check for name conflicts
           */
          if ( assign_name_conflict(root->this) )
          {
              error( "VARIABLE not created [%s], identifier in use.\n", r );
          }

          /*
           *   is it indexed ?
           */
          pflg = FALSE;
          argptr = ARGS(root->this);
          if (argptr)
          {
            iflg = TRUE;
            if ((par = tmp = evaltree(argptr)) != NULL)
            {
              argptr = NEXT(argptr);
              while(argptr)
              {
                if ((NEXT(tmp) = evaltree(argptr)) == NULL) break;
                argptr = NEXT(argptr);
                tmp = NEXT(tmp);
              }
            }
          }
        }

        /*
         *  evaluate the right side of the statement
         *  and put the result where it belongs
         */
        ptr = evaltree( LINK(root)->this );
        ptr = put_result( ptr, r, par, iflg, pflg );

        if ( par ) var_delete_temp( par );
        root = LINK(root);

      break;
      }

      /***************************************************************
                             if statement
      ****************************************************************/
      case ifsym:

        if ((res = evaltree(root->this)) != NULL)
        {
          for(i = 0, d=MATR(res); i < NROW(res)*NCOL(res); i++)
            if (*d++ == 0) break;

          /*
           *   condition false
           */
          if (*--d == 0)
          {
            root = root->jmp;
            if (root->data == elsesym)
            {
              ptr = evalclause(LINK(root));
              root = root -> jmp;
            }
          }

          /*
           *   condition true
           */
          else
          {
            ptr = evalclause(LINK(root));
            root = root->jmp;
            if (root->data == elsesym)
            {
              root = root->jmp;
            }
          }
          var_delete_temp(res);
        }
        else
        {
          root = root -> jmp;
          if (root->data == elsesym)
          {
            root = root->jmp;
          }
        }
      break;

      /***************************************************************
                             while statement
      ****************************************************************/
      case whilesym:

        while(TRUE)
        {
          if ((res = evaltree(root->this)) == NULL) break;

          for(i=0, d=MATR(res); i < NROW(res)*NCOL(res); i++)
            if (*d++ == 0) break;

          /*
              condition true, go for another loop
          */
          if (*--d != 0)
          {
            ptr = evalclause(LINK(root));
            var_delete_temp(res);
          }

          /*
              condition false, done with while-loop
          */
          else
          {
            var_delete_temp(res);
            break;
          }
        }
        root = root->jmp;
      break;

      /***************************************************************
                             for statement
      ****************************************************************/
      case forsym:
      {
        VARIABLE *var;
        char *r;

        /*
         *  VARIABLE name
         */
        r = SDATA(root->this);

        /*
         *  check for name conflicts
         */
        if (assign_name_conflict(root->this))
        {
          error( "VARIABLE not created [%s], identifier in use.\n ", r);
        }

        if ((res = evaltree(LINK(root->this))) != NULL)
        {
          if ((var = var_check(r)) == NULL)
            var = var_new(r,TYPE(res),1,1);

          d = MATR(res);
          for(i = 0; i < NCOL(res)*NROW(res); i++)
          {
            *MATR(var) = *d++;
            ptr = evalclause(LINK(root));
          }

          var_delete_temp(res);
        }
        root = root->jmp;
      break;
      }
    }
    root = LINK(root);
  }
  return ptr;
}

VARIABLE *put_values(VARIABLE *ptr, char *resname, VARIABLE *par)
/*======================================================================
?  extract values from ptr, indexes in par, and put them to res
^=====================================================================*/
{
  static double defind = 0.0;
#pragma omp threadprivate (defind)

  double *ind1,
         *ind2,
         *dtmp;

  int i, j, k,
      rows, cols,
      size1, size2,
      imax1, imax2,
      ind;

  VARIABLE *res;

  res = (VARIABLE *)lst_find(VARIABLES, resname);

  if (NEXT(par) == NULL)
  {
    if (
      res != NULL && NROW(par) == NROW(res) && NCOL(par) == NCOL(res)
                  && !(NROW(res) == 1 && NCOL(res) == 1)
      )
    {
      int logical = TRUE,
          csize   = 0;

      dtmp = MATR(par);
      for(i = 0; i < NROW(par)*NCOL(par); i++)
        if (dtmp[i] != 0 && dtmp[i] != 1)
        {
          logical = FALSE;
          break;
        }

      if (logical)
      {
        /* res's matrix may be shared with another variable (e.g. after
         * "a = b"): copy before writing into it, or "b" changes too. */
        if (REFCNT(res) > 1)
        {
          --REFCNT(res);
          res->this = mat_copy(res->this);
          REFCNT(res) = 1;
          MTC_SET_DIRTY();
        }
        imax1 = NROW(ptr) * NCOL(ptr);
        dtmp  = MATR(ptr);
        for(i = 0, k = 0; i < NROW(res); i++)
          for(j = 0,csize=0; j < NCOL(res); j++)
          {
            while(M(par,i,j)==1 && j+csize<NCOL(res) && k+csize<imax1) csize++;
            if (csize > 0)
            {
              memcpy(&M(res,i,j),&dtmp[k],csize*sizeof(double));
              j += csize-1;
              k += csize;
              csize = 0;
              if (k >= imax1) k = 0;
            }
          }
         var_delete_temp(ptr);
         return res;
      }
      else
      {
        ind1  = &defind;
        size1 = 1;
        ind2  = MATR(par);
        size2 = NCOL(par);
      }
    }
    else
    {
      ind1  = &defind;
      size1 = 1;
      ind2  = MATR(par);
      size2 = NCOL(par);
    }
  }
  else
  {
    ind1  = MATR(par);
    size1 = NCOL(par);
    ind2  = MATR(NEXT(par));
    size2 = NCOL(NEXT(par));
  }

  /* Indexes are truncated to int: they must be in (-1, INT_MAX); a negative
     or NaN one would write outside the matrix. */
  for(i = 0; i < size1; i++)
    if (!(ind1[i] > -1.0 && ind1[i] < (double)INT_MAX)) error("Index out of bounds.\n");
  for(i = 0; i < size2; i++)
    if (!(ind2[i] > -1.0 && ind2[i] < (double)INT_MAX)) error("Index out of bounds.\n");

  imax1 = (int)ind1[0];
  for(i = 1; i < size1; i++)
  {
    imax1 = max(imax1, (int)ind1[i]);
  }

  imax2 = (int)ind2[0];
  for(i = 1; i < size2; i++)
  {
    imax2 = max(imax2, (int)ind2[i]);
  }

  if (res == NULL)
  {
    res = var_new(resname, TYPE(ptr), imax1+1, imax2+1);
  }
  else if (NROW(res) <= imax1 || NCOL(res) <= imax2)
  {
    int ir = NROW(res), jc = NCOL(res);
    MATRIX *t;

    imax1 = max(ir, imax1 + 1);
    imax2 = max(jc, imax2 + 1);

    t = mat_new(TYPE(res), imax1, imax2);
    dtmp = t->data;

    for(i = 0; i < ir; i++)
    {
      memcpy(&dtmp[i*imax2],&M(res,i,0),jc*sizeof(double));
    }

    if (--REFCNT(res) == 0)
    {
      mat_free(res->this);
    }
    res->this = t;
    REFCNT(res) = 1;
    MTC_SET_DIRTY();
  }
  else if (REFCNT(res) > 1)
  {
    --REFCNT(res);
    res->this = mat_copy(res->this);
    REFCNT(res) = 1;
    MTC_SET_DIRTY();
  }

  imax1 = NROW(ptr) * NCOL(ptr);
  dtmp = MATR(ptr);
  for(i = 0, k = 0; i < size1; i++)
  {
    ind = (int)ind1[i];
    for(j = 0; j < size2; j++)
    {
      memcpy(&M(res,ind,(int)ind2[j]),&dtmp[k++],sizeof(double));
      if (k >= imax1) k = 0;
    }
  }

  var_delete_temp(ptr);

  return res;
}

VARIABLE *put_result(VARIABLE *ptr, char *resname, VARIABLE *par,
    int indexflag, int printflag)
/*======================================================================
?  copy VARIABLE from one place to another
|  and conditionally print the result
^=====================================================================*/
{
   VARIABLE *res = NULL;

  /*
   * Any statement result replaces "ans".  When the result goes to "ans"
   * itself, let var_rename() update the existing variable in place instead
   * of deleting and re-creating it on every evaluation.
   */
  if (indexflag || strcmp(resname, "ans") != 0) var_delete( "ans" );
  if (indexflag && par)
  {
    res = put_values(ptr, resname, par);
  }
  else
  {
    res = var_rename( ptr, resname );
  }

  if ( res ) res->changed = 1;
  if (printflag) var_print(res);

  return res;
}


/*======================================================================
 *  Bytecode for small scalar programs
 *
 *  The programs mtc_scalar_program() accepts (see scalar_clauses() and
 *  eval_scalar()) are compiled once into flat stack code and then run for a
 *  batch of parameter sets with the parameter variable (Elmer's "tx") read
 *  straight from the caller's array: no tree walk, no name checks, no
 *  variable updates between the evaluations.
 *
 *  Each evaluation does exactly what mtc_scalar_program() would do after
 *  mtc_set_real_array(name, params): the variables assigned by the program
 *  and "ans" are kept in registers, an evaluation works on a copy of them
 *  (the shadow of mtc_scalar_program()) that is committed only when it ran
 *  to the end with the outcome the batch needs (one value printed, "ans"
 *  not deleted).  At the end of the batch the registers are written back to
 *  the variables and the parameter variable is set to the last parameters,
 *  so the state is as after evaluating the items one by one.  Anything else
 *  ends the batch early, for the caller to evaluate that item the old way.
 *======================================================================*/

/*
 * The instructions.  BC_ADD..BC_AND are in the order of SOP_ADD..SOP_AND,
 * BC_ADDK..BC_POWK (x op constant d) in the order of SOP_ADD..SOP_POW.
 * BC_RSUBK, BC_RDIVK, BC_RPOWK: constant d op x.  BC_PARAM0: the parameter
 * variable, BC_PARAMK: its element d (a constant index).
 */
#define BC_OPS(X) \
  X(BC_NUM) X(BC_PARAM) X(BC_PARAM0) X(BC_PARAMK) X(BC_REG) X(BC_VAR) \
  X(BC_CALL1) X(BC_CALL2) X(BC_CALL3) \
  X(BC_ADD) X(BC_SUB) X(BC_MUL) X(BC_DIV) X(BC_POW) X(BC_LT) X(BC_LE) \
  X(BC_GT) X(BC_GE) X(BC_EQ) X(BC_NEQ) X(BC_OR) X(BC_AND) \
  X(BC_ADDK) X(BC_SUBK) X(BC_MULK) X(BC_DIVK) X(BC_POWK) \
  X(BC_RSUBK) X(BC_RDIVK) X(BC_RPOWK) X(BC_NEG) X(BC_NOT) \
  X(BC_STORE) X(BC_ANSSET) X(BC_ANSOUT) X(BC_JZ) X(BC_JMP) X(BC_END)

#define BC_ENUM(x) x,
enum { BC_OPS(BC_ENUM) BC_NOPS };

typedef struct {
  const void *lab;      /* threaded dispatch: address of the op's code */
  int op, n, a;         /* opcode, argument count, operand */
  double d;             /* constant */
  void *p;              /* BC_VAR: VARIABLE *, BC_CALLn: function */
} BC_INS;

#define BC_MAXCODE 512
#define BC_MAXREG  16
#define BC_MAXNAME 32
#define BC_MAXSTACK 64

typedef struct {
  int state;                    /* 0 not built, 1 ok, 2 can't (names), 3 never */
  int threaded;                 /* code[].lab set */
  int ncode;
  BC_INS code[BC_MAXCODE];
  int nreg;                     /* reg 0 is "ans" */
  VARIABLE *reg[BC_MAXREG];
  int nname;                    /* names the code depends on */
  int hash[BC_MAXNAME], bgen[BC_MAXNAME];
  int gen;                      /* mtc_symgen when built */
  char pname[32];               /* parameter variable, "" if none */
  VARIABLE *pvar;               /* and the variable itself */
  VARIABLE *ans;                /* "ans" as var_batch_ans() last gave it, */
  int ans_gen, ans_bgen;        /* valid while these symbol generations */
  unsigned int ans_fmt;         /* and the output mode are unchanged */
  int sp, maxsp;                /* stack depth while compiling */
} BC_PROG;

static int bc_emit(BC_PROG *bc, int op, int n, int a, double d, void *p, int dsp)
{
  BC_INS *ins;
  if (bc->ncode >= BC_MAXCODE) return -1;
  ins = &bc->code[bc->ncode];
  ins->op = op; ins->n = n; ins->a = a; ins->d = d; ins->p = p;
  bc->sp += dsp;
  if (bc->sp > bc->maxsp) bc->maxsp = bc->sp;
  if (bc->maxsp > BC_MAXSTACK) return -1;
  return bc->ncode++;
}

/* Note that the code depends on how name resolves. */
static int bc_name(BC_PROG *bc, char *name)
{
  int i, h = symgen_hash(name);
  for (i = 0; i < bc->nname; i++) if (bc->hash[i] == h) return 1;
  if (bc->nname >= BC_MAXNAME) return 0;
  bc->hash[bc->nname] = h;
  bc->bgen[bc->nname++] = mtc_symgen_bucket[h];
  return 1;
}

static int bc_reg(BC_PROG *bc, VARIABLE *var)
{
  int i;
  for (i = 0; i < bc->nreg; i++) if (bc->reg[i] == var) return i;
  if (bc->nreg >= BC_MAXREG) return -1;
  bc->reg[bc->nreg] = var;
  return bc->nreg++;
}

/* Compile expression t (as eval_scalar() would evaluate it).  Returns 0 on
 * success, 2 if a name doesn't resolve to something compilable (may change),
 * 3 if the expression is never compilable. */
static int bc_expr(BC_PROG *bc, TREE *t, int depth)
{
  int r;

  if (!t || LINK(t) || SUBS(t) || depth > 100) return 3;

  switch (ETYPE(t))
  {
    case ETYPE_NUMBER:
      return bc_emit(bc, BC_NUM, 0, 0, DDATA(t), NULL, 1) < 0 ? 3 : 0;

    case ETYPE_EQUAT:
      return bc_expr(bc, LEFT(t), depth + 1);

    case ETYPE_OPER:
    {
      int op = scalar_opcode(t), bop;
      if (op == SOP_NONE) return 3;
      if (LEFT(t) && RIGHT(t))
      {
        int s0 = bc->sp, start = bc->ncode, mid;

        if ((r = bc_expr(bc, LEFT(t), depth + 1))) return r;
        mid = bc->ncode;
        if ((r = bc_expr(bc, RIGHT(t), depth + 1))) return r;

        if (op >= SOP_ADD && op <= SOP_POW)
        {
          /* x op constant: the constant goes into the op */
          if (bc->ncode == mid + 1 && bc->code[mid].op == BC_NUM)
          {
            bc->code[mid].op = BC_ADDK + (op - SOP_ADD);
            bc->sp = s0 + 1;
            return 0;
          }
          /* constant op x: the same, the operands swapped (exact for + and *) */
          if (mid == start + 1 && bc->code[start].op == BC_NUM)
          {
            static const int kop[] = { BC_ADDK, BC_RSUBK, BC_MULK, BC_RDIVK, BC_RPOWK };
            double k = bc->code[start].d;
            memmove(&bc->code[start], &bc->code[start + 1],
                    (bc->ncode - start - 1) * sizeof(BC_INS));
            bc->ncode--;
            return bc_emit(bc, kop[op - SOP_ADD], 0, 0, k, NULL, -1) < 0 ? 3 : 0;
          }
        }
        bop = BC_ADD + (op - SOP_ADD);  /* same order as SOP_ADD..SOP_AND */
        return bc_emit(bc, bop, 0, 0, 0, NULL, -1) < 0 ? 3 : 0;
      }
      if ((r = bc_expr(bc, LEFT(t) ? LEFT(t) : RIGHT(t), depth + 1))) return r;
      if (op == SOP_TRANS) return 0;
      return bc_emit(bc, op == SOP_NEG ? BC_NEG : BC_NOT, 0, 0, 0, NULL, 0) < 0 ? 3 : 0;
    }

    case ETYPE_NAME:
    {
      char *name = SDATA(t);
      COMMAND *com;
      VARIABLE *var;
      TREE *arg;
      int n = 0, argstart = bc->ncode;

      for (arg = ARGS(t); arg; arg = NEXT(arg), n++)
      {
        if (n >= 3) return 3;
        if ((r = bc_expr(bc, arg, depth + 1))) return r;
      }
      if (!bc_name(bc, name)) return 3;

      /* resolution order of evaltree(): command, variable, function */
      if ((com = com_check(name)) != NULL)
      {
        if (!(com->flags & CMDFLAG_PW) || n < 1 || n < com->minp || n > com->maxp)
          return 3;
        return bc_emit(bc, BC_CALL1 + n - 1, n, 0, 0, (void *)com->sub, 1 - n) < 0 ? 3 : 0;
      }
      if ((var = var_check(name)) != NULL)
      {
        if (bc->pname[0] && strcmp(name, bc->pname) == 0)
        {
          if (n == 0)
            return bc_emit(bc, BC_PARAM0, 0, 0, 0, NULL, 1) < 0 ? 3 : 0;
          if (n == 1 && bc->ncode == argstart + 1 && bc->code[argstart].op == BC_NUM)
          {
            bc->code[argstart].op = BC_PARAMK;    /* index in d */
            return 0;
          }
          return bc_emit(bc, BC_PARAM, n, 0, 0, NULL, 1 - n) < 0 ? 3 : 0;
        }
        /* BC_VAR now, turned into BC_REG if the variable gets a register */
        return bc_emit(bc, BC_VAR, n, 0, 0, var, 1 - n) < 0 ? 3 : 0;
      }
      return 2;
    }
  }
  return 3;
}

/* Compile clauses as scalar_clauses() runs them. */
static int bc_clauses(BC_PROG *bc, CLAUSE *root)
{
  int r, jz, jmp;

  while (root)
  {
    if (root->data == endsym) return 0;

    switch (root->data)
    {
      case nullsym:
        break;

      case assignsym:
      {
        TREE *target = root->this;
        VARIABLE *var = NULL;
        int reg = 0;

        if (!LINK(root)) return 3;
        if (target)
        {
          char *name = SDATA(target);
          if (ARGS(target)) return 3;
          if (!bc_name(bc, name)) return 3;
          /* as assign_name_conflict() */
          if (fnc_check(name) || com_check(name) || lst_find(CONSTANTS, name)) return 2;
          if ((var = (VARIABLE *)lst_find(VARIABLES, name)) == NULL) return 2;
          if (bc->pname[0] && strcmp(name, bc->pname) == 0) return 3;
          if (strcmp(name, "ans") == 0) var = NULL;    /* ans = expr */
          else if ((reg = bc_reg(bc, var)) < 0) return 3;
        }
        if ((r = bc_expr(bc, LINK(root)->this, 0))) return r;
        if (var)
          r = bc_emit(bc, BC_STORE, 0, reg, 0, NULL, -1);
        else
          r = bc_emit(bc, target ? BC_ANSSET : BC_ANSOUT, 0, 0, 0, NULL, -1);
        if (r < 0) return 3;
        root = LINK(root);
        break;
      }

      case ifsym:
        if ((r = bc_expr(bc, root->this, 0))) return r;
        if ((jz = bc_emit(bc, BC_JZ, 0, 0, 0, NULL, -1)) < 0) return 3;
        if ((r = bc_clauses(bc, LINK(root)))) return r;
        if ((jmp = bc_emit(bc, BC_JMP, 0, 0, 0, NULL, 0)) < 0) return 3;
        bc->code[jz].a = bc->ncode;
        root = root->jmp;
        if (root->data == elsesym)
        {
          if ((r = bc_clauses(bc, LINK(root)))) return r;
          root = root->jmp;
        }
        bc->code[jmp].a = bc->ncode;
        break;

      default:
        return 3;
    }
    root = LINK(root);
  }
  return 0;
}

static void bc_build(BC_PROG *bc, CLAUSE *root, const char *pname)
{
  int i, r;

  bc->ncode = bc->nname = 0;
  bc->threaded = 0;
  bc->ans = NULL;
  bc->sp = bc->maxsp = 0;
  bc->gen = mtc_symgen;
  bc->nreg = 1;                 /* reg 0: "ans", set per batch */
  bc->reg[0] = NULL;
  bc->pname[0] = '\0';
  bc->pvar = NULL;
  if (pname)
  {
    /* a variable (mtc_set_real_array() has created it) */
    if (strlen(pname) >= sizeof(bc->pname)) { bc->state = 3; return; }
    strcpy(bc->pname, pname);
    if (!bc_name(bc, bc->pname)) { bc->state = 3; return; }
    if (com_check(bc->pname)) { bc->state = 3; return; }
    if ((bc->pvar = var_check(bc->pname)) == NULL) { bc->state = 2; return; }
  }

  r = bc_clauses(bc, root);
  if (!r && bc_emit(bc, BC_END, 0, 0, 0, NULL, 0) < 0) r = 3;
  if (r) { bc->state = r; return; }

  /* variables that get assigned are read from their registers */
  for (i = 0; i < bc->ncode; i++)
  {
    BC_INS *ins = &bc->code[i];
    int k;
    if (ins->op != BC_VAR) continue;
    for (k = 1; k < bc->nreg; k++)
      if (bc->reg[k] == (VARIABLE *)ins->p) { ins->op = BC_REG; ins->a = k; break; }
    /* reads of "ans" come from reg 0 */
    if (ins->op == BC_VAR && strcmp(NAME((VARIABLE *)ins->p), "ans") == 0)
    {
      ins->op = BC_REG; ins->a = 0;
    }
  }
  bc->state = 1;
}

/* The code is still valid: names resolve as when it was built. */
static int bc_valid(MTC_TLS *T, BC_PROG *bc)
{
  int i;
  if (bc->gen != T->symgen) return 0;
  for (i = 0; i < bc->nname; i++)
    if (T->symgen_bucket[bc->hash[i]] != bc->bgen[i]) return 0;
  return 1;
}

/* The indexing rule of a real scalar (see eval_scalar_name()). */
#define BC_SCALAR_IDX(n, x) \
  (!((n) >= 1 && (x)[0] != 0) && !((n) >= 2 && (x)[1] != 0))

/* Threaded dispatch (computed goto) where the compiler has it. */
#if defined(__GNUC__) && !defined(__NVCOMPILER) && !defined(BC_NO_THREADED)
#define BC_THREADED 1
#endif

/*
 * Run the code for nn parameter sets (params[k*ld .. k*ld+np-1]), results
 * in out[].  Returns the number of items done; see the header comment.
 *
 * The top of the stack is kept in acc, the rest in st[] (st[0] holding
 * whatever acc was when the stack was empty).  The registers are updated
 * in place; the first write of a register in an item saves its old value
 * in undo[], so an item that doesn't finish as required is rolled back.
 */
static int bc_run(MTC_TLS *T, BC_PROG *bc, double *params, int np, int ld, int nn,
                  double *out)
{
  VARIABLE *var_batch_ans(void);
  double reg[BC_MAXREG], undo[BC_MAXREG], st[BC_MAXSTACK + 4];
  unsigned int dirty = 0, wd;
  int ans_set = 0, nreg = bc->nreg, i, k;
  VARIABLE *ans;

#ifdef BC_THREADED
#define BC_LABEL(x) &&L_##x,
  static const void *const bc_lab[] = { BC_OPS(BC_LABEL) };
#define BC_OP(x)    L_##x:
#define BC_NEXT     do { ins++; goto *ins->lab; } while (0)
#define BC_JUMP(t)  do { ins = bc->code + (t); goto *ins->lab; } while (0)

  if (!bc->threaded)
  {
    for (i = 0; i < bc->ncode; i++) bc->code[i].lab = bc_lab[bc->code[i].op];
    bc->threaded = 1;
  }
#else
#define BC_OP(x)    case x:
#define BC_NEXT     do { ins++; goto dispatch; } while (0)
#define BC_JUMP(t)  do { ins = bc->code + (t); goto dispatch; } while (0)
#endif

/* first write of register r in this item: keep the old value */
#define BC_UNDO(r) \
  do { if (!(wd & (1u << (r)))) { undo[r] = reg[r]; wd |= 1u << (r); } } while (0)

/* pop the n arguments of an indexed name into x[] (n = 0: make room) */
#define BC_POPARGS(n) \
  do { if (n) { x[(n) - 1] = acc; for (i = (n) - 2; i >= 0; i--) x[i] = *--sp; } \
       else *sp++ = acc; } while (0)

  /* output captured as in mtc_eval_real(), "ans" an unshared scalar
   * (checked below with the other registers) */
  {
    static int ans_hash = -1;
#pragma omp threadprivate(ans_hash)
    if (ans_hash < 0) ans_hash = symgen_hash("ans");
    if (bc->ans && bc->ans_fmt == T->fmt_gen && bc->ans_gen == T->symgen &&
        bc->ans_bgen == T->symgen_bucket[ans_hash])
      ans = bc->ans;
    else
    {
      if ((ans = var_batch_ans()) == NULL) { bc->ans = NULL; return 0; }
      bc->ans = ans;
      bc->ans_fmt = T->fmt_gen;
      bc->ans_gen = T->symgen;
      bc->ans_bgen = T->symgen_bucket[ans_hash];
    }
  }
  bc->reg[0] = ans;

  for (i = 0; i < nreg; i++)
  {
    VARIABLE *v = bc->reg[i];
    if (TYPE(v) != TYPE_DOUBLE || NROW(v) != 1 || NCOL(v) != 1 || REFCNT(v) != 1)
      return 0;
    reg[i] = M(v, 0, 0);
  }

  for (k = 0; k < nn; k++)
  {
    const double *p = params ? params + (size_t)k * ld : NULL;
    BC_INS *ins = bc->code;
    double *sp = st, acc = 0, x[3], outv = 0;
    int ans_state = 0, nout = 0;

    wd = 0;

#ifdef BC_THREADED
    goto *ins->lab;
    {
#else
dispatch:
    switch (ins->op)
    {
#endif
      BC_OP(BC_NUM) *sp++ = acc; acc = ins->d; BC_NEXT;

      BC_OP(BC_PARAM0)
        if (np != 1) goto fail;
        *sp++ = acc; acc = p[0];
        BC_NEXT;

      BC_OP(BC_PARAMK)
      {
        double d = ins->d;
        if (np == 1)
        {
          if (d != 0) goto fail;
          *sp++ = acc; acc = p[0];
        }
        else
        {
          if (!(d >= 0 && d < np)) goto fail;
          *sp++ = acc; acc = p[(int)d];
        }
        BC_NEXT;
      }

      BC_OP(BC_PARAM)
      {
        int n = ins->n;
        BC_POPARGS(n);
        if (np == 1)
        {
          if (n > 2 || !BC_SCALAR_IDX(n, x)) goto fail;
          acc = p[0];
        }
        else if (n == 1)
        {
          if (!(x[0] >= 0 && x[0] < np)) goto fail;
          acc = p[(int)x[0]];
        }
        else if (n == 2)
        {
          if (!(x[0] >= 0 && x[0] < 1 && x[1] >= 0 && x[1] < np)) goto fail;
          acc = p[(int)x[1]];
        }
        else goto fail;
        BC_NEXT;
      }

      BC_OP(BC_REG)
      {
        int n = ins->n;
        BC_POPARGS(n);
        if (ins->a == 0 && ans_state == 1) goto fail;    /* deleted "ans" */
        if (n > 2 || !BC_SCALAR_IDX(n, x)) goto fail;
        acc = reg[ins->a];
        BC_NEXT;
      }

      BC_OP(BC_VAR)
      {
        VARIABLE *var = (VARIABLE *)ins->p;
        int n = ins->n, rows, cols;
        BC_POPARGS(n);
        if (TYPE(var) != TYPE_DOUBLE) goto fail;
        rows = NROW(var); cols = NCOL(var);
        if (rows == 1 && cols == 1)
        {
          if (n > 2 || !BC_SCALAR_IDX(n, x)) goto fail;
          acc = M(var, 0, 0);
        }
        else if (n == 1)
        {
          if (!(x[0] >= 0 && x[0] < (double)rows * cols)) goto fail;
          acc = MATR(var)[(int)x[0]];
        }
        else if (n == 2)
        {
          if (!(x[0] >= 0 && x[0] < rows && x[1] >= 0 && x[1] < cols)) goto fail;
          acc = M(var, (int)x[0], (int)x[1]);
        }
        else goto fail;
        BC_NEXT;
      }

      BC_OP(BC_CALL1) acc = ((double (*)(double))ins->p)(acc); BC_NEXT;
      BC_OP(BC_CALL2) sp--; acc = ((double (*)(double, double))ins->p)(sp[0], acc); BC_NEXT;
      BC_OP(BC_CALL3) sp -= 2;
        acc = ((double (*)(double, double, double))ins->p)(sp[0], sp[1], acc); BC_NEXT;

      BC_OP(BC_ADD) sp--; acc = sp[0] + acc; BC_NEXT;
      BC_OP(BC_SUB) sp--; acc = sp[0] - acc; BC_NEXT;
      BC_OP(BC_MUL) sp--; acc = sp[0] * acc; BC_NEXT;
      BC_OP(BC_DIV) sp--; acc = sp[0] / acc; BC_NEXT;
      BC_OP(BC_POW) sp--; acc = pow(sp[0], acc); BC_NEXT;
      BC_OP(BC_LT)  sp--; acc = (sp[0] <  acc) ? 1 : 0; BC_NEXT;
      BC_OP(BC_LE)  sp--; acc = (sp[0] <= acc) ? 1 : 0; BC_NEXT;
      BC_OP(BC_GT)  sp--; acc = (sp[0] >  acc) ? 1 : 0; BC_NEXT;
      BC_OP(BC_GE)  sp--; acc = (sp[0] >= acc) ? 1 : 0; BC_NEXT;
      BC_OP(BC_EQ)  sp--; acc = (sp[0] == acc) ? 1 : 0; BC_NEXT;
      BC_OP(BC_NEQ) sp--; acc = (sp[0] != acc) ? 1 : 0; BC_NEXT;
      BC_OP(BC_OR)  sp--; acc = (sp[0] || acc) ? 1 : 0; BC_NEXT;
      BC_OP(BC_AND) sp--; acc = (sp[0] && acc) ? 1 : 0; BC_NEXT;

      BC_OP(BC_ADDK)  acc = acc + ins->d; BC_NEXT;
      BC_OP(BC_SUBK)  acc = acc - ins->d; BC_NEXT;
      BC_OP(BC_MULK)  acc = acc * ins->d; BC_NEXT;
      BC_OP(BC_DIVK)  acc = acc / ins->d; BC_NEXT;
      BC_OP(BC_POWK)  acc = pow(acc, ins->d); BC_NEXT;
      BC_OP(BC_RSUBK) acc = ins->d - acc; BC_NEXT;
      BC_OP(BC_RDIVK) acc = ins->d / acc; BC_NEXT;
      BC_OP(BC_RPOWK) acc = pow(ins->d, acc); BC_NEXT;

      BC_OP(BC_NEG) acc = -acc; BC_NEXT;
      BC_OP(BC_NOT) acc = (acc == 0) ? 1 : 0; BC_NEXT;

      BC_OP(BC_STORE)              /* x = expr: x set, "ans" deleted */
        BC_UNDO(ins->a);
        reg[ins->a] = acc;
        acc = *--sp;
        ans_state = 1;
        BC_NEXT;

      BC_OP(BC_ANSSET)             /* ans = expr */
        BC_UNDO(0);
        reg[0] = acc;
        acc = *--sp;
        ans_state = 2;
        BC_NEXT;

      BC_OP(BC_ANSOUT)             /* expr: "ans" set and printed */
        if (nout) goto fail;    /* the batch takes one value per item */
        BC_UNDO(0);
        reg[0] = outv = acc;
        acc = *--sp;
        ans_state = 2;
        nout = 1;
        BC_NEXT;

      BC_OP(BC_JZ)
      {
        double c = acc;
        acc = *--sp;
        if (c == 0) BC_JUMP(ins->a);
        BC_NEXT;
      }

      BC_OP(BC_JMP) BC_JUMP(ins->a);

      BC_OP(BC_END)
        if (ans_state == 1 || nout != 1) goto fail;
        dirty |= wd;
        if (ans_state == 2) ans_set = 1;
        out[k] = outv;
        continue;

#ifndef BC_THREADED
      default:
        goto fail;
#endif
    }

fail:
    /* roll this item back */
    for (i = 0; i < nreg; i++)
      if (wd & (1u << i)) reg[i] = undo[i];
    break;
  }

#undef BC_OP
#undef BC_NEXT
#undef BC_JUMP
#undef BC_UNDO
#undef BC_POPARGS

  /* write back */
  for (i = 1; i < nreg; i++)
    if (dirty & (1u << i))
    {
      M(bc->reg[i], 0, 0) = reg[i];
      bc->reg[i]->changed = 1;
    }
  if (ans_set)
  {
    M(ans, 0, 0) = reg[0];
    ans->changed = 1;
  }
  return k;
}

void mtc_set_real_array(const char *name, double *values, int n);   /* matc.c */

/* strcmp() == 0 for the short names here, without the library call */
static int bc_streq(const char *a, const char *b)
{
  while (*a && *a == *b) { a++; b++; }
  return *a == *b;
}

int mtc_bc_batch(CLAUSE *root, void **slot, const char *name,
                 double *params, int np, int ld, int nn, double *out)
{
  BC_PROG *bc = (BC_PROG *)*slot;
  MTC_TLS *T = &mtc_tls;
  int done;

  MTC_TLS_PIN(T);
  if (nn <= 0) return 0;
  if (bc && bc->state == 3) return 0;
  if (name && np < 1) return 0;

  if (!bc)
  {
    bc = (BC_PROG *)calloc(1, sizeof(BC_PROG));
    if (!bc) return 0;
    *slot = bc;
  }
  if (bc->state == 0 || !bc_valid(T, bc) || !bc_streq(bc->pname, name ? name : ""))
  {
    /* the parameter variable must exist when compiling */
    if (name) mtc_set_real_array(name, params, np);
    bc_build(bc, root, name);
  }
  if (bc->state != 1) return 0;

  if (name)
  {
    /* the parameter variable with the size of the batch, as
     * mtc_set_real_array() makes it (a size change keeps the variable) */
    VARIABLE *pv = bc->pvar;
    if (TYPE(pv) != TYPE_DOUBLE || NROW(pv) != 1 || NCOL(pv) != np)
    {
      mtc_set_real_array(name, params, np);
      if (!bc_valid(T, bc) || TYPE(pv) != TYPE_DOUBLE || NROW(pv) != 1 ||
          NCOL(pv) != np)
        return 0;
    }
    /* shared with another variable, which mtc_set_real_array() would
     * change along with it for every item */
    if (REFCNT(pv) != 1) return 0;
  }

  done = bc_run(T, bc, params, np, ld, nn, out);

  /* the parameter variable as set for the last item done (what
   * mtc_set_real_array() does for an unchanged size) */
  if (name && done > 0)
  {
    double *d = MATR(bc->pvar), *s = params + (size_t)(done - 1) * ld;
    int i;
    for (i = 0; i < np; i++) d[i] = s[i];
  }
  if (T->math_out_str_) T->math_out_str_[0] = '\0';
  T->math_out_count_ = 0;
  return done;
}

void mtc_bc_free(void *bc)
{
  free(bc);
}

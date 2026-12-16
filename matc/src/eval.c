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

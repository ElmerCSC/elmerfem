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
 *     MATC main module.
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
|  MATC - Last Edited 9. 8. 1988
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
 * $Id: matc.c,v 1.7 2007/06/08 08:12:17 jpr Exp $
 *
 * $Log: matc.c,v $
 * Revision 1.7  2007/06/08 08:12:17  jpr
 * *** empty log message ***
 *
 * Revision 1.6  2006/02/07 10:21:42  jpr
 * Changed visibility of some variables to local scope.
 *
 * Revision 1.5  2006/02/02 06:54:44  jpr
 * small formatting changes.
 *
 * Revision 1.3  2005/08/25 13:44:22  vierinen
 * windoze stuff
 *
 * Revision 1.2  2005/05/27 12:26:20  vierinen
 * changed header install location
 *
 * Revision 1.1.1.1  2005/04/14 13:29:14  vierinen
 * initial matc automake package
 *
 * Revision 1.2  1998/08/01 12:34:48  jpr
 *
 * Added Id, started Log.
 *
 *
 */

#include <locale.h>
#if !defined(_WIN32)
#include <langinfo.h>
#endif

/* Make LC_NUMERIC "C" for MATC's number formatting and parsing.  Where the
 * current radix character can be queried cheaply, setlocale() (~150
 * instructions even when nothing changes) is called only when needed. */
static void mtc_c_numeric(void)
{
#if !defined(_WIN32)
  const char *radix = nl_langinfo(RADIXCHAR);
  if (radix && radix[0] == '.' && radix[1] == '\0') return;
#endif
  setlocale(LC_NUMERIC, "C");
}

#define MODULE_MATC
#include "elmer/matc.h"
#include "str.h"
#include "../config.h"

#ifdef DEBUG
      static FILE *fplog;
      static int tot;
#pragma omp threadprivate (fplog, tot)
#endif
/*======================================================================
? main program, initialize few constants and go for it.
^=====================================================================*/
void mtc_init( FILE *input_file, FILE *output_file, FILE *error_file )
{
   VARIABLE *ptr;

   char str[256];

   int i;                    /* i'm getting tired with all these i's */

   static char *evalHelp =
   {
       "eval( str )\n\n"
       "Evaluate content of the variable named in \"str\". Another form of this command is @str.\n"
   };

   static char *sourceHelp =
   {
       "source( name )\n\n"
       "Execute commands from file given \"name\".\n"
   };

   static char *helpHelp =
   {
       "help or help(\"symbol\")\n\n"
       "First form of the command gives list of available commands.\n"
       "Second form gives help on specific routine.\n"
   };

#ifdef _OPENMP
   /* Allocate listheaders for each thread separately */
#pragma omp parallel
   {
	   /* Do malloc and initialize listheaders */
	   listheaders = (LIST *) malloc(sizeof(LIST)*MAX_HEADERS);
	   /* memory allocations */
	   listheaders[ALLOCATIONS].next = NULL;
	   listheaders[ALLOCATIONS].name = "Allocations";
	   /* global CONSTANTS */
	   listheaders[CONSTANTS].next = NULL; SYMGEN_BUMP();
	   listheaders[CONSTANTS].name = "Constants";
	   /* global VARIABLES */
	   listheaders[VARIABLES].next = NULL; SYMGEN_BUMP();
	   listheaders[VARIABLES].name = "Currently defined VARIABLES";
	   /* internal commands */
	   listheaders[COMMANDS].next = NULL; SYMGEN_BUMP();
	   listheaders[COMMANDS].name = "Builtin Functions";
	   /* user defined functions */
	   listheaders[FUNCTIONS].next = NULL; SYMGEN_BUMP();
	   listheaders[FUNCTIONS].name = "User Functions";
   }
#endif /* _OPENMP */

#ifdef DEBUG
      fplog = fopen("matcdbg","w");
#endif
  ALLOC_HEAD = (LIST *)NULL;

  /*
   *   input & output & error streams
   */
  math_in  = input_file;
  math_err = error_file;
  math_out = output_file;

  mtr_com_init();          /* initialize matrix handling commands   */
  var_com_init();          /*     ""     VARIABLE  ""      ""       */
  fnc_com_init();          /*     ""     function handling commands */
  fil_com_init();          /*     ""     file handling commands     */
  gra_com_init();          /*     ""     graphics commands          */
  str_com_init();          /*     ""     string handling            */

  /*
   *    and few others.
   */
  com_init( "eval"   , FALSE, FALSE, com_apply,   1, 1, evalHelp   );
  com_init( "source" , FALSE, FALSE, com_source,  1, 1, sourceHelp );
  com_init( "help"   , FALSE, FALSE, com_help   , 0, 1, helpHelp   );
  com_init( "quit"   , FALSE, FALSE, com_quit   , 0, 0, "quit\n" );
  com_init( "exit"   , FALSE, FALSE, com_quit   , 0, 0, "exit\n" );

  /*
   *    these constants will always be there for you.
   */
  ptr = const_new("true", TYPE_DOUBLE, 1, 1);
  M(ptr,0,0) = 1.0;

  ptr = const_new("false", TYPE_DOUBLE, 1, 1);
  M(ptr,0,0) = 0.0;

  ptr = const_new("stdin", TYPE_DOUBLE, 1, 1);
  M(ptr,0,0) = 0;

  ptr = const_new("stdout", TYPE_DOUBLE, 1, 1);
  M(ptr,0,0) = 1;

  ptr = const_new("stderr", TYPE_DOUBLE, 1, 1);
  M(ptr,0,0) = 2;

  ptr = const_new("pi", TYPE_DOUBLE, 1, 1);
  M(ptr,0,0) = 2*acos(0.0);

#if 0
  /*
   *  trap INTERRUPT and Floating Point Exception signals
   */
   signal(SIGFPE, sig_trap);

   sprintf( str, "%s/lib/mc.ini", getenv("ELMER_POST_HOME") );

   if ( (math_in = fopen( str, "r" ) ) != (FILE *)NULL)
   {
       doread();
       fclose( math_in );
   }

  /*
   *   and finally standard input.
   */
  math_in = stdin;

  doread();

  var_free();
  com_free();
  fnc_free();
  const_free();

  mem_free_all();

#ifdef DEBUG
      fclose(fplog);
#endif
#endif

  return;   /* done */
}

/* Set when a quit/exit command was executed by mtc_domath(). */
static int mtc_quit_flag = 0;

int mtc_quit_requested( void )
{
  int flag;
#pragma omp atomic read
  flag = mtc_quit_flag;
  return flag;
}

char * mtc_domath( const char *str )
{
  setlocale(LC_NUMERIC, "C");

  int depth0 = mtc_fnc_depth, dirty0 = mtc_cmd_dirty;
  unsigned long mark0 = mtc_live_mark;
  int cdepth0 = mtc_cmd_depth0;

  jmp_buf jmp, *savejmp;         /* save program context */

  void (*sigfunc)() =  (void (*)())signal( SIGINT, sig_trap );

  if ( !str || !*str )
  {
      str = (char *)doread();
      signal( SIGINT, sigfunc );
      return math_out_str;
  }

  savejmp = jmpbuf;
  jmpbuf = &jmp;

#ifdef DEBUG
  fprintf( stderr, "got [%s]\n", str );
#endif
  if ( math_out_str ) math_out_str[0] = '\0';
  math_out_count  = 0;

  /*
   *   try it
   */
  if (*str != '\0')
  {
     ALLOC_HEAD = (LIST *)NULL;
     mtc_cmd_dirty = 0;
     mtc_live_mark = var_live_seq(); mtc_cmd_seq++;
     mtc_cmd_depth0 = mtc_fnc_depth;

    /*
     *  normal return takes branch 1,
     *  error() takes branch 2,
     *  quit() takes branch 3.
     */
    switch (setjmp(*jmpbuf))
    {
      case 0:
        (void)doit( str );
        longjmp(*jmpbuf, 1);
      break;

      case 1:
      break;

      case 2:
        mtc_recover_heads(depth0);
      break;

      case 3:
#pragma omp atomic write
        mtc_quit_flag = 1;
      break;
    }
  }

  mtc_cmd_dirty |= dirty0;
  mtc_live_mark = mark0;
  mtc_cmd_depth0 = cdepth0;
  jmpbuf = savejmp;

  signal( SIGINT, sigfunc );

  return math_out_str;
}

/* listheaders is not an exported symbol (it lives in thread-local mtc_tls);
   external users (ElmerGUI) must go through this accessor. */
LIST * mtc_get_listheaders(void) { return listheaders; }

void mtc_fnc_push(LIST *head)
{
  if (mtc_fnc_depth == mtc_fnc_cap)
  {
    mtc_fnc_cap = mtc_fnc_cap ? 2*mtc_fnc_cap : 16;
    mtc_fnc_heads = (LIST **)realloc(mtc_fnc_heads, mtc_fnc_cap*sizeof(LIST *));
  }
  mtc_fnc_heads[mtc_fnc_depth++] = head;
}

void mtc_fnc_pop(void)
{
  if (mtc_fnc_depth > 0) mtc_fnc_depth--;
}

void mtc_recover_heads(int depth0)
/*
 * After an error: if it happened inside user function call(s) started
 * after the handler was entered (at depth0), the VARIABLES head is still
 * that of a function's local list; restore the caller's list.
 */
{
  if (mtc_fnc_depth > depth0)
  {
    VAR_HEAD = mtc_fnc_heads[depth0]; SYMGEN_BUMP();
    mtc_fnc_depth = depth0;
  }
}

char *doread(void)
/*======================================================================
?  doread() is really the main loop of this program. Function reads
|  it's input as strings and gives them to function doit() for
|  execution. setjmp() function is used for error recovery.
|
|  Memory allocated during the lifetime of this function is
|  collected to a list represented by the global VARIABLE
|  ALLOCLIST *alloc_list. If function error() is called, this
|  list is used to deallocate memory. Normally (well I certainly
|  hope so) functions which allocate memory deallocate it themselves.
|
|  Program stays in this function until an end of file -condition
|  is reached or exit- or quit-commands are given.
|
@  jmp_buf *jmpbuf, ALLOC_LIST *alloc_list
&  ALLOCMEM, FREEMEM, setjmp(), longjmp()
~  doit(), quit(), error()
^=====================================================================*/
{
  int depth0 = mtc_fnc_depth, dirty0 = mtc_cmd_dirty;
  unsigned long mark0 = mtc_live_mark;
  int cdepth0 = mtc_cmd_depth0;

  jmp_buf jmp, *savejmp;         /* save program context */

  char *p, *q;                   /* buffer for input stream */

  savejmp = jmpbuf;
  jmpbuf = &jmp;

  if ( math_out_str ) math_out_str[0] = '\0';
  math_out_count  = 0;

  p  = q = ALLOCMEM(4096);
  /*
   *   try it
   */
  while(dogets(p, PMODE_MAIN))
  {
    if (*p != '\0')
    {
      ALLOC_HEAD = (LIST *)NULL;
      mtc_cmd_dirty = 0;
      mtc_live_mark = var_live_seq(); mtc_cmd_seq++;
      mtc_cmd_depth0 = mtc_fnc_depth;

      /*
       *  normal return takes branch 1,
       *  error() takes branch 2,
       *  quit() takes branch 3.
       */
      switch (setjmp(*jmpbuf))
      {
        case 0:
          (void)doit(p);
          longjmp(*jmpbuf, 1);
	break;

        case 1:
	break;

        case 2:
          mtc_recover_heads(depth0);
        break;

        case 3:
         goto ret;
        break;
      }
    }
  }

 ret:

  mtc_cmd_dirty |= dirty0;
  mtc_live_mark = mark0;
  mtc_cmd_depth0 = cdepth0;
  jmpbuf = savejmp;

  FREEMEM(q);

  return math_out_str;
}

VARIABLE *com_quit(void)
/*======================================================================
?  Quit current doread entry by longjumping back to it (nasty).
&  longjmp
~  doread
^=====================================================================*/
{
  longjmp(*jmpbuf, 3);

  return (VARIABLE *)NULL;   /* won't be executed (hopefully) */
}

int dogets(char *buff, char *prompt)
/*======================================================================
?  Get line from input stream. If both input & output streams are
|  connected to terminal, this function gives user one of three
|  (default) prompts:
|
|     MATC>
|        - normal prompt                      (PMODE_MAIN)
|     ....>
|        - begin end- block is being defined  (PMODE_BLOCK)
|     ####>                                   (PMODE_CONT)
|        - user has given a #-sign as a last character of
|          previous line, this line will be concatenated with it
|
|  If current comment character is found from input stream, the
|  line after this character is discarded. Likewise if current
|  system command character is found, the rest of the line is
|  passed to system()-call.
|
=  line got -> TRUE, EOF -> FALSE
!  There should be a way to get an echo when reading from file.
&  fprintf(), isatty(), fileno(), strlen(), fgets(), system()
^=====================================================================*/
{
   char *ptr = buff, *p;    /* Can't get rid of these. */

   if ( !math_in ) return FALSE;

   /*
       Try figuring out if input & output streams are
       terminals, if they both are, give user a prompt.
   */
   if (isatty(fileno(math_in)) && isatty(fileno(math_out)))
     PrintOut( "%s", prompt );

   /*
      i'm not in the mood to explain this.
   */
   *ptr++ = ' ';

   /*
        Go for it.
   */
   while((ptr = fgets(ptr, 256, math_in)) != NULL)
   {

     ptr[strlen(ptr)-1] = '\0';

     /*
      *    Check if the user wants to continue with this line.
      */
     while(ptr[strlen(ptr)-1] == '\\')
     {
       ptr += strlen(ptr) - 1;
       dogets(ptr, PMODE_CONT);
     }

     /*
      *   if there is only spaces in this line,
      *   don't bother returning it, instead
      *   let's read afresh, otherwise return.
      */
     p = ptr; while(isspace(*p)) p++;

     if (*p != '\0')   /* GOOD EXIT HERE */
     {
#if 0
       /*
        *   Look for the system character, if found
        *   pass rest of the line to system()-call
        */
       for(p = buff; *p; p++)
       {
         switch(*p)
         {
           case SYSTEM:
             system(p + 1);
             PrintOut("\n");
             *p = '\0'; p--;
           break;
         }
       }
#endif
       if (*buff != '\0')
         return TRUE;          /* OR IF WE ARE HONEST, IT'S HERE */
     }

     /*
          if it's terminal give a prompt.
     */
     if (isatty(fileno(math_in)) && isatty(fileno(math_out)))
         PrintOut("%s", prompt);
   }

   return FALSE;
}


void com_init(char *word, int flag_pw, int flag_ce, VARIABLE *(*sub)(),
    int minp, int maxp, char *help_text )
/*======================================================================
?  Adds commands to global command list.
|
|  Parameters:
|      char *word
|         - the keyword user gives for this command to be executed.
|      int flag_pw
|         - flag telling if the command can be executed element
|           by element using function *(*sub)().
|      int flag_ce
|         - flag telling if the command can be executed when
|           preprocessing if constant arguments
|      double *(*sub)()
|         - function to be executed when this command is given
|      int minp, maxp
|         - maximum and minimum number of parameters to command
|
|  The global list of available commands is updated (or created if
|  nonexistent).
|
&  lst_add()
~  *_com_init()
^=====================================================================*/
{
  COMMAND *ptr;        /* can't get rid of this */


  /*
     Fill the structure...
  */
  ptr = (COMMAND *)ALLOCMEM(COMSIZE);
  NAME(ptr) = STRCOPY(word);
  if (flag_pw)
    ptr->flags |= CMDFLAG_PW;
  if (flag_ce)
    ptr->flags |= CMDFLAG_CE;
  ptr->minp = minp;
  ptr->maxp = maxp;
  ptr->sub  = sub;
  ptr->help = help_text;

  /*
     ...and update the list.
  */
  lst_add(COMMANDS, (LIST *)ptr);

  return;
}

void com_free(void)
/*======================================================================
?  Deletes the list of commands and frees associated memory.
|
&  lst_purge()
^=====================================================================*/
{
  /*
       Give memory back to system
  */
  lst_purge(COMMANDS);

  return;
}

COMMAND *com_check(char *str)
/*======================================================================
?  Look for command from COMMANDS list by name.
|
=  COMMAND *NULL if does not exist, pointer to command otherwise
&  lst_find()
^=====================================================================*/
{
  return (COMMAND *)lst_find(COMMANDS, str);
}

VARIABLE *com_help( VARIABLE *ptr )
/*======================================================================
?  Print list of commands and user defined functions from global lists.
|
!  The command to get here is "help" but it really is not very helpful.
|
&  lst_print()
^=====================================================================*/
{
   COMMAND  *cmd;
   FUNCTION *fnc;
   char *name;

   if ( !ptr )
   {

       lst_print(COMMANDS);
       lst_print(FUNCTIONS);

   } else {

      name = var_to_string( ptr );

      if ( (cmd = com_check( name ) ) !=  (COMMAND *)NULL )
      {

          if ( cmd->help )
              PrintOut( "\n%s\n", cmd->help );
          else
              PrintOut( "\nSorry: no help available on [%s].\n", name );

      } else if ( (fnc = fnc_check( name ) ) !=  (FUNCTION *)NULL )
      {

          if ( fnc->help )
              PrintOut( "\n%s", fnc->help );
          else
              PrintOut( "\nSorry: no help available on [%s].\n", name );

      } else {

          error( "help: symbol not found: [%s]\n", name );

      }

      FREEMEM( name );
   }

  return (VARIABLE *)NULL;
}

VARIABLE *com_pointw(double (*sub)(), VARIABLE *ptr)
/*======================================================================
?  This routine does a function call (*sub)(), for each element in
|  matrix given by ptr.
|
=  a temporary VARIABLE for which M(res, i, j) = (*sub)(M(ptr, i, j)
&  var_temp_new(), *(sub)()
^=====================================================================*/
{
  VARIABLE *res,*ptr2; /*  pointer to result structure */

  double *a, *a2, *a3, *b; /* pointer to matrices */
  int n, m, sz;            /* matrix dimensions   */

  int i;             /* loop index          */

  /*
     Get space for result and ...
  */
  n = NROW(ptr); m = NCOL(ptr);
  res = var_temp_new(TYPE(ptr) ,n , m);

  sz = n*m;
  a = MATR(ptr); b = MATR(res);

  /*
      ...to action.
  */
  ptr2 = NEXT(ptr);
  if(ptr2)
  {
    if(n!=NROW(ptr2)||m!=NCOL(ptr2))
    {
      error("Pointwise function arguments must all be of same size.");
    }
    a2   = MATR(ptr2);

    ptr2 = NEXT(ptr2);
    if(ptr2)
    {
      if(n!=NROW(ptr2)||m!=NCOL(ptr2))
      {
         error("Pointwise function arguments must all be of same size,");
      }
      if(NEXT(ptr2))
      {
        error("Currently at most three arguments for pointwise functions allowed, sorry.");
      }
      a3 = MATR(ptr2);
      for(i = 0; i < sz; i++)
        *b++ = ((double (*)(double, double, double)) sub)(*a++, *a2++, *a3++);
    }
    else
    {
      for(i = 0; i < sz; i++)
        *b++ = ((double (*)(double, double)) sub)(*a++, *a2++);
    }
  }
  else
  {
    for(i = 0; i < sz; i++)
      *b++ = ((double (*)(double)) sub)(*a++);
  }

  return res;
}

VARIABLE *com_el(VARIABLE *ptr)
/*======================================================================
?  Extracts specified elements from a matrix. Indexes are given by two
|  column vectors. The values of the elements of these vectors give
|  the required indexes. If there is only one index vector given
|  it is assumed to be column index and row index is set to scalar 0.
|
|  If matrix x is, for example,
|
|        1 2
|        3 4
|
|  you get the first row by
|
|        x[0, 0 1]
|
|  or by
|
|        x(0 1)
|
=  A new temporary VARIABLE, whose size equals to
|  number of row indexes times number of column indexes.
|
&  var_temp_new(), var_delete_temp()
^=====================================================================*/
{
  VARIABLE *res,               /* result ... */
           *par = NEXT(ptr);   /* pointer to list of VARIABLES */
                               /* containing indexes            */

  static double defind = 0.0;
#pragma omp threadprivate (defind)
  double *ind1 = &defind, *ind2;

  int      i, j, k,      /* loop indexes */
           rows, cols,   /* no. of rows and columns in the matrix */
                         /* to be indexed.                        */
           size1 = 1, size2,
           ind;

  rows = NROW(ptr); cols = NCOL(ptr);

  /*
   * check if scalar ....
   */
  if (rows == 1 && cols == 1)
  {
    if (*MATR(par) != 0) error("Index out of bounds.\n");
    if (NEXT(par) != NULL)
      if (*MATR(NEXT(par)) != 0) error("Index out of bounds.\n");
    res = var_temp_new(TYPE(ptr),1,1);
    *MATR(res) = *MATR(ptr);
    return res;
  }

  /*
     The matrix will be indexed by two column vectors.
     If there is just one assume it's column index and
     make rowindex 0.
  */
  if (NEXT(par) == NULL)
  {
    if (NROW(par) == rows && NCOL(par) == cols)
    {
      int logical = TRUE,
          onecount=0;

      double *dtmp;

      dtmp = MATR(par);
      for(i = 0; i < NROW(par)*NCOL(par); i++)
        if (dtmp[i] == 0)
        {
        }
        else if (dtmp[i] == 1)
        {
          onecount++;
        }
        else
        {
          logical = FALSE;
          break;
        }

      if (logical)
      {
        if (onecount == 0) return NULL;

        res = var_temp_new(TYPE(ptr),1,onecount);
        for(i=0,k=0; i < rows; i++)
          for(j=0; j < cols; j++)
            if (M(par,i,j) == 1)
            {
              memcpy(&M(res,0,k++),&M(ptr,i,j),sizeof(double));
            }
        return res;
      }
    }

    ind2 = MATR(par); size2 = NCOL(par);
    cols *= rows; rows = 1;
  }
  else
  {
    ind1 = MATR(par); size1 = NCOL(par);
    size2 = NCOL(NEXT(par));
    ind2  = MATR(NEXT(par));
  }

  /*
      Space for result
  */
  res = var_temp_new(TYPE(ptr), size1, size2);

  /*
     Extract the values (try making sense out of that
     if you feel like it).
  */
  for(i = 0; i < size1; i++)
  {
    /* truncated to int, so in range iff in (-1, rows); also rejects NaN */
    if (!(ind1[i] > -1.0 && ind1[i] < rows)) error("Index out of bounds.\n");
    ind = (int)ind1[i];
    for(j = 0; j < size2; j++)
      if (ind2[j] > -1.0 && ind2[j] < cols)
        memcpy(&M(res,i,j),&M(ptr,ind,(int)ind2[j]),sizeof(double));
      else
        error("Index out of bounds.\n");
  }

  return res;
}

VARIABLE *com_source(VARIABLE *ptr)
/*======================================================================
?  Redirect input stream to a file, whose name is given.
|
@  FILE *math_in
&  ALLOCMEM, FREEMEM, fopen(), fclose(), error()
^=====================================================================*/
{
  char *name;               /* Hold converted string (file name) */

  FILE *save_in = math_in;  /* Save previous input stream until  */
                            /* we are done with the new file.    */

  /*
      convert the file name from ptr.
  */
  name = var_to_string(ptr);

  /*
      Execute the file.
  */
  if ((math_in = fopen(name,"r")) != NULL)
  {
/*   PrintOut("Executing commands from file, %s...\n", name); */
     doread();
     fclose(math_in);
  }
  else
  {
    PrintOut( "Source: Can't open file, %s.\n",name );
  }

  math_in = save_in;
  FREEMEM(name);

  return (VARIABLE *)NULL;
}


VARIABLE *com_apply(VARIABLE *ptr)
/*======================================================================
?  Executes given string.
|
&  ALLOCMEM, FREEMEM, doit()
^=====================================================================*/
{
  VARIABLE *res;        /* result pointer */

  char *p, *q;          /* holds the string to be executed, after */
                        /* conversion from structure VARIABLE *   */

  int i, j;             /* just loop indexes */


  /*
      Allocate space for the string...
  */
  p = q = ALLOCMEM(NROW(ptr) * NCOL(ptr) + 1);

  /*
      ... convert it ...
  */
  for(i = 0; i < NROW(ptr); i++)
    for(j = 0; j < NCOL(ptr); j++)
      *p++ = (char)M(ptr,i,j);

  *p = '\0';

  /*
      ... and try executing it.
  */
  res = doit( q );

  FREEMEM(q);

  /*
      The result of doit() is a named VARIABLE (typically "ans"), which
      the caller's put_result() may delete before using it: return a
      detached temporary copy instead.
  */
  return var_temp_copy(res);
}

typedef struct {
    CLAUSE *root;
    LIST   *alloc_head;
    void   *bc[2];      /* bytecode (eval.c): [0] no parameter variable, [1] with one */
} MTC_COMPILED;

void *mtc_compile(char *str)
{
    MTC_COMPILED *compiled;
    LIST *saved;
    jmp_buf jmp, *savejmp;
    int dirty0 = mtc_cmd_dirty;

    if (!str || !*str) return NULL;

    setlocale(LC_NUMERIC, "C");

    /* Isolate parse-tree allocations so they survive across eval calls */
    saved = (LIST *)ALLOC_HEAD;
    ALLOC_HEAD = (LIST *)NULL;

    mtc_cmd_dirty = 0;  /* parsing changes no persistent state */
    savejmp = jmpbuf;
    jmpbuf = &jmp;

    compiled = (MTC_COMPILED *)calloc(1, sizeof(MTC_COMPILED));

    switch (setjmp(jmp))
    {
        case 0:
            compiled->root       = doit_compile(str);
            compiled->alloc_head = (LIST *)ALLOC_HEAD;
        break;

        default:
            /* error_matc already freed ALLOC_HEAD and wrote to math_out_str */
            free(compiled);
            compiled = NULL;
        break;
    }

    mtc_cmd_dirty = dirty0;
    jmpbuf     = savejmp;
    ALLOC_HEAD = saved;

    return (void *)compiled;
}

char *mtc_eval(void *handle)
{
    MTC_COMPILED *compiled = (MTC_COMPILED *)handle;
    MTC_TLS *T = &mtc_tls;
    int depth0, dirty0, cdepth0;
    unsigned long mark0;
    jmp_buf jmp, *savejmp;

    MTC_TLS_PIN(T);
    depth0 = T->fnc_depth; dirty0 = T->cmd_dirty;
    mark0 = T->live_mark; cdepth0 = T->cmd_depth0;

    if (!compiled) return NULL;

    /* Small scalar program: no temporaries, no error exits. */
    if (mtc_scalar_program(compiled->root))
    {
        if (T->math_out_str_) T->math_out_str_[0] = '\0';
        T->math_out_count_ = 0;
        return T->math_out_str_;
    }

    /* Force period-decimal formatting for the result string regardless of
     * the process's ambient locale. mtc_compile() does the same before
     * parsing; this call was dropped from the eval hot path for performance
     * (commit 21a648a9e), but on a machine whose Windows regional format
     * uses a non-'.' decimal separator (e.g. Finnish, most of Europe:
     * comma), the number this formats (e.g. "2,857142857") gets misread by
     * Fortran's list-directed READ, which treats the comma as an item
     * separator and silently truncates the value at the decimal point
     * (2,857142857 -> 2.0).  mtc_c_numeric() only calls setlocale() when
     * the radix character isn't already '.', keeping the hot path cheap. */
    mtc_c_numeric();

    savejmp = T->jmpbuf_;
    T->jmpbuf_ = &jmp;

    if (T->math_out_str_) T->math_out_str_[0] = '\0';
    T->math_out_count_ = 0;

    T->listheaders_[ALLOCATIONS].next = (LIST *)NULL;
    T->cmd_dirty = 0;
    T->live_mark = var_live_seq(); T->cmd_seq++;
    T->cmd_depth0 = T->fnc_depth;

    switch (setjmp(jmp))
    {
        case 0:
            (void)evalclause(compiled->root);
            longjmp(*jmpbuf, 1);
        break;

        case 1:
        break;

        case 2:
            mtc_recover_heads(depth0);
        break;

        case 3:
        break;
    }

    T = &mtc_tls;   /* T is not volatile: don't rely on it after longjmp */
    T->cmd_dirty |= dirty0;
    T->live_mark = mark0;
    T->cmd_depth0 = cdepth0;
    T->jmpbuf_ = savejmp;
    return T->math_out_str_;
}

char *mtc_eval_real(void *handle, double **values, int *n)
/*
 * Like mtc_eval(), but printed real results are returned as doubles in
 * *values (*n of them, in print order; buffer owned by MATC, valid until the
 * next call) instead of as text.  The returned string holds whatever text
 * was still printed (error messages, warnings, strings); it is empty in the
 * normal case.
 */
{
    void var_capture_begin(void);
    double *var_capture_end(int *);
    char *str;

    var_capture_begin();
    str = mtc_eval(handle);
    *values = var_capture_end(n);
    return str;
}

int mtc_eval_batch(void *handle, const char *name, double *params,
                   int np, int ld, int nn, double *out)
/*
 * Evaluate a compiled program for nn parameter sets: for k = 0..nn-1 the
 * same as mtc_set_real_array(name, params + k*ld, np) followed by
 * mtc_eval_real(handle, ...) giving exactly one real value, stored in
 * out[k].  Small scalar programs are run as bytecode (see eval.c).
 * Returns the number of items done, which is less than nn if item k could
 * not be done this way (any other kind of program, other or more output,
 * errors): the state is then as after items 0..k-1, and the caller should
 * evaluate item k with mtc_set_real_array() and mtc_eval_real().
 * With name NULL there is no parameter variable: params, np and ld are not
 * used, and nn should be 1.
 */
{
    int mtc_bc_batch(CLAUSE *, void **, const char *, double *, int, int, int, double *);
    MTC_COMPILED *compiled = (MTC_COMPILED *)handle;

    if (!compiled) return 0;
    if (!name) nn = (nn > 1) ? 1 : nn;
    return mtc_bc_batch(compiled->root, &compiled->bc[name ? 1 : 0], name,
                        params, np, ld, nn, out);
}

void mtc_set_real_array(const char *name, double *values, int n)
/*
 * Directly set a named MATC variable to a 1×n real array, bypassing the
 * string/parse/eval cycle.  On first call the variable is allocated in
 * isolation so it persists across mtc_eval's ALLOC_HEAD resets.  On every
 * subsequent call with the same size it is just a memcpy — no allocation.
 */
{
    /* Detached data buffers of n doubles (n < SPARE_N), kept for reuse by
     * the size change below.  A MATRIX's data is always nrow*ncol long. */
#define SPARE_N 9
    static double *spare[SPARE_N];
#pragma omp threadprivate(spare)
    /* last name looked up, valid while the symbol generations for it are
     * unchanged (see mtc_symgen) */
    static char last_name[32];
    static VARIABLE *last_ptr = NULL;
    static int last_gen = 0, last_bgen = 0, last_hash = 0;
#pragma omp threadprivate(last_name, last_ptr, last_gen, last_bgen, last_hash)
    VARIABLE *ptr;
    LIST *saved;
    int old_n, target_n = (n > 0) ? n : 1;

    if (last_ptr && last_gen == mtc_symgen &&
        last_bgen == mtc_symgen_bucket[last_hash] && strcmp(name, last_name) == 0)
        ptr = last_ptr;
    else {
        ptr = var_check((char *)name);
        last_ptr = NULL;
        if (ptr && strlen(name) < sizeof(last_name)) {
            strcpy(last_name, name);
            last_ptr = ptr;
            last_hash = symgen_hash(name);
            last_gen  = mtc_symgen;
            last_bgen = mtc_symgen_bucket[last_hash];
        }
    }

    /* Size change of an unshared 1×m real array (e.g. keywords with one and
     * two parameters evaluated in turn): swap just the data buffer.  Re-
     * creating the variable would also invalidate the name caches. */
    if (ptr && NROW(ptr) == 1 && NCOL(ptr) != target_n &&
        TYPE(ptr) == TYPE_DOUBLE && REFCNT(ptr) == 1) {
        saved = (LIST *)ALLOC_HEAD;
        ALLOC_HEAD = (LIST *)NULL;
        old_n = NCOL(ptr);
        if (!MAT_DATA_EMBEDDED(ptr->this)) {
            if (old_n < SPARE_N && !spare[old_n])
                spare[old_n] = MATR(ptr);
            else
                FREEMEM((char *)MATR(ptr));
        }
        if (target_n < SPARE_N && spare[target_n]) {
            MATR(ptr) = spare[target_n];
            spare[target_n] = NULL;
        } else {
            MATR(ptr) = (double *)ALLOCMEM(target_n * sizeof(double));
        }
        NCOL(ptr) = target_n;
        ALLOC_HEAD = saved;
    }

    if (ptr && NROW(ptr) == 1 && NCOL(ptr) == target_n) {
        if (n > 0)
            memcpy(MATR(ptr), values, n * sizeof(double));
        else
            M(ptr, 0, 0) = 0.0;
        return;
    }

    /* First call or size change: allocate in isolation so the variable
     * survives the ALLOC_HEAD = NULL reset inside mtc_eval. */
    saved = (LIST *)ALLOC_HEAD;
    ALLOC_HEAD = (LIST *)NULL;

    /* var_new() calls var_delete() internally, safe to call unconditionally */
    ptr = var_new((char *)name, TYPE_DOUBLE, 1, target_n);
    if (n > 0)
        memcpy(MATR(ptr), values, n * sizeof(double));
    else
        M(ptr, 0, 0) = 0.0;

    ALLOC_HEAD = saved;
}

void mtc_free_compiled(void *handle)
{
    MTC_COMPILED *compiled = (MTC_COMPILED *)handle;
    LIST *saved;

    if (!compiled) return;

    {
        void mtc_bc_free(void *);
        mtc_bc_free(compiled->bc[0]);
        mtc_bc_free(compiled->bc[1]);
    }

    /* Expose compile-time allocations so mem_free_all() can bulk-free them */
    saved = (LIST *)ALLOC_HEAD;
    ALLOC_HEAD = compiled->alloc_head;
    mem_free_all();
    ALLOC_HEAD = saved;

    free(compiled);
}

void mem_free(void *mem)
/*======================================================================
?  Free memory given by argument, and unlink it from allocation list.
|  Currently FREEMEM(ptr) is defined to be mem_free(ptr).
|
&  free()
~  mem_alloc(), mem_free_all()
^=====================================================================*/
{
  ALLOC_LIST *lst;

#ifdef DEBUG
  tot--; fprintf(fplog,"free addr: %d total: %d\n", ALLOC_LST(mem), tot);
  fflush( fplog );
#endif
  /*
      if the list is empty return
  */
  if ( (lst = (ALLOC_LIST *)ALLOC_HEAD) == (ALLOC_LIST *)NULL )
  {
#if 1
/* ????? */
     free( ALLOC_LST(mem) );
#else
fprintf( stderr, "SHOULD THIS HAPPEN ????\n" );
#endif
    return;
  }

  /*
   *  it's not the header, look if it's in list at all
   */
  if (ALLOC_PTR(lst) != mem)
  {

    for(; NEXT(lst); lst = NEXT(lst))
    {
      if (ALLOC_PTR(NEXT(lst)) == mem) break;
    }

    /*
     *  item was not found from the list. free ptr and return.
     */
    if (NEXT(lst) == (ALLOC_LIST *)NULL)
    {
      free(ALLOC_LST(mem));
      return;
    }

    /*
     *   unlink
     */
    NEXT(lst) = NEXT(NEXT(lst));
  }

  /*
   *  item was the header, unlink it
   */
  else
    ALLOC_HEAD = NEXT(ALLOC_HEAD);

  /*
   *  and at last return memory back to system
   */
  free(ALLOC_LST(mem));

  return;
}

void mem_free_all(void)
/*======================================================================
?  Free all memory allocated since last entry of doread.
|  (actually free all memory from list ALLOCATIONS).
|
~  mem_alloc(), mem_free(), doread(), error()
^=====================================================================*/
{
  ALLOC_LIST *lst, *lstn;

  for(lst = (ALLOC_LIST *)ALLOC_HEAD; lst;)
  {
#ifdef DEBUG
  tot--; fprintf(fplog,"freeall addr: %d total: %d\n", lst, tot);
  fflush( fplog );
#endif
    lstn = NEXT(lst);
    free( (char *)lst );
    lst = lstn;
  }

  ALLOC_HEAD = (LIST *)NULL;  /* security */

  return;
}

void *mem_alloc(size_t size)
/*======================================================================
?  Allocate memory and link it to  memory allocation list.
|
~   calloc(), free(), error()
^=====================================================================*/
{
  ALLOC_LIST *lst;

  /*
   *    try allocating memory
   */
  if ((lst = (ALLOC_LIST *)calloc(size+sizeof(ALLOC_LIST), 1)) != NULL)
  {
    LIST *lh = listheaders;   /* thread-local address once */
    NEXT(lst) = (ALLOC_LIST *)lh[ALLOCATIONS].next; lh[ALLOCATIONS].next = (LIST *)lst;
  }
  else
    error("Can't alloc mem.\n");

#ifdef DEBUG
  tot++; fprintf(fplog,"alloc addr: %d size: %d total: %d\n",
                          lst, size, tot);
  fflush( fplog );
#endif
  return ALLOC_PTR(lst);
}

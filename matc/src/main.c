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


#include <stdio.h>
#include <signal.h>
#include <string.h>
#include "../config.h"

#ifdef USE_READLINE
# ifdef HAVE_READLINE_READLINE_H
#  include <readline/readline.h>
#  include <readline/history.h>
# else
#  ifdef HAVE_READLINE_H
#   include <readline.h>
#   include <history.h>
#  endif
# endif
#endif 

/* prototype */
char *mtc_domath(const char *);
void mtc_init( FILE *, FILE *, FILE *);
int mtc_quit_requested( void );

int main( int argc, char **argv )
{
  char strt[2000];
  char *str;
  char *ioptr;
  FILE *in = stdin;

  /*
   *  "matc script" reads its input from the given file instead of stdin,
   *  as "matc < script" would.
   */
  if ( argc > 2 )
  {
    fprintf( stderr, "usage: %s [script]\n", argv[0] );
    return 1;
  }
  if ( argc == 2 && (in = fopen( argv[1], "r" )) == NULL )
  {
    fprintf( stderr, "%s: can't open file: %s\n", argv[0], argv[1] );
    return 1;
  }

  (void)mtc_init( in, stdout, stderr );
  str = mtc_domath( "source(\"mc.ini\")" );

  signal( SIGINT, SIG_IGN );

  while( 1 )
  {
#ifdef USE_READLINE
    if ( in == stdin )
    {
      str = readline ("MATC> ");
      if ( !str ) break;   /* EOF */
      /* add to history */
      if (*str)
	add_history (str);
    }
    else
#endif
    {
      ioptr = fgets( strt,  2000 , in);
      if ( !ioptr ) break;   /* EOF or read error */
      str = strt;
    }
      
/* kludge to enable exit. */
#if defined(WIN32) || defined(MINGW32)
      if( stricmp(str,"exit") == 0    || stricmp(str,"quit") == 0 ||
          stricmp(str,"exit\n") == 0  || stricmp(str,"quit\n") == 0 )
#else
      if( strcasecmp(str,"exit") == 0    || strcasecmp(str,"quit") == 0 ||
          strcasecmp(str,"exit\n") == 0  || strcasecmp(str,"quit\n") == 0 )
#endif
      {
	break;
      }
      if ( *str ) fprintf( stdout, "%s\n", mtc_domath( str ) );
      
#ifdef USE_READLINE
      if ( in == stdin ) free(str);
#endif
      /* quit/exit executed as a statement, e.g. "x = 1; quit" */
      if ( mtc_quit_requested() ) break;
    }  

    if ( in != stdin ) fclose( in );
    return 0;
}

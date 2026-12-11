/*****************************************************************************
 *
 *  Elmer, A Finite Element Software for Multiphysical Problems
 *
 *  SPDX-FileCopyrightText: 1995- CSC - IT Center for Science Ltd.
 *
 *  SPDX-License-Identifier: LGPL-2.1-or-later
 *
 *****************************************************************************/

/******************************************************************************
 *
 *  Authors: Juhani Kataja
 *
 *  Original Date: 08 Jun 1997
 *
 *****************************************************************************/

#include <stdio.h>
#include <string.h>
#include <lua.h>
#include <lauxlib.h>
#include <lualib.h>
#include <math.h>

typedef struct {
  double a;
  double b;
} history_t;

typedef struct NumArray {
  int size;
  double values[1];
} NumArray;

int luaopen_array(lua_State *L);

static void stackDump(lua_State *L) ;

int getfield(lua_State* L, const char* key) ;

void load(lua_State* L, char * filename, int* width, int* height) ;

lua_State* lua_init();

void lua_runfile(lua_State* L, const char* filename);



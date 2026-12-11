/*****************************************************************************
 *                                                                           *
 *  Elmer, A Finite Element Software for Multiphysical Problems              *
 *                                                                           *
 *  SPDX-FileCopyrightText: 1995- CSC - IT Center for Science Ltd.            *
 *                                                                           *
 *  SPDX-License-Identifier: GPL-2.0-or-later                                *
 *                                                                           *
 *****************************************************************************/

/*****************************************************************************
 *                                                                           *
 *  ElmerGUI meshutils                                                       *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef MESHUTILS_H
#define MESHUTILS_H

#include <math.h>
#include "meshtype.h"
#include "helpers.h"

#define SHARPEDGE     0
#define UNKNOWN      -1
#define MYPI 3.14159265

class Meshutils
{
 public:
  Meshutils();
  ~Meshutils();

  void clearMesh(mesh_t*);
  void findEdgeElementPoints(mesh_t*);
  void findSurfaceElements(mesh_t*);
  void findSurfaceElementEdges(mesh_t*);
  void findSurfaceElementParents(mesh_t*);
  void findEdgeElementParents(mesh_t*);
  void findSurfaceElementNormals(mesh_t*);
  void findSharpEdges(mesh_t*, double);
  void findSharpPoints(mesh_t*, double);
  int divideEdgeBySharpPoints(mesh_t*);
  int divideSurfaceBySharpEdges(mesh_t*);
  void sort_index(int n, double *a, int *b);
  void increaseElementOrder(mesh_t*);
  void decreaseElementOrder(mesh_t*);
  int cleanHangingSharpEdges(mesh_t*);
};
#endif // #ifndef MESHUTILS_H

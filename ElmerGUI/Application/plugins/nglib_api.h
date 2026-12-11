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
 *  ELMER/Mesh3D nglib_api                                                   *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef NGLIB_API_H
#define NGLIB_API_H

namespace nglib {
#include "nglib.h"
}

#include "src/helpers.h"
#include "src/meshutils.h"

class NglibAPI
{
 public:
  NglibAPI();
  ~NglibAPI();

  void setNgmesh(nglib::Ng_Mesh*);
  void setNggeom2D(nglib::Ng_Geometry_2D*);
  void setDim(int);
  int getDim() const;
  mesh_t* createElmerMeshStructure();
  void create2D(mesh_t*);
  void create3D(mesh_t*);

 private:
  nglib::Ng_Mesh* ngmesh;
  nglib::Ng_Geometry_2D *geom2d;
  int ngDim;
};

#endif // #ifndef NGLIB_API_H

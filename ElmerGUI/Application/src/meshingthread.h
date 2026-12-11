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
 *  ElmerGUI meshingthread                                                   *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef MESHINGTHREAD_H
#define MESHINGTHREAD_H

#include <QThread>

#ifdef WIN32
#include <windows.h>
#else
#include <dlfcn.h>
#endif

#include "plugins/tetlib_api.h"
#include "plugins/nglib_api.h"

namespace nglib {
#include "nglib.h"
}

class MeshingThread : public QThread
{
  Q_OBJECT

public:
  MeshingThread(QObject *parent = 0);
  ~MeshingThread();

  void generate(int generatorType, QString cs,
		TetlibAPI *tetlibAPI, 
		nglib::Ng_Mesh *ngmesh,
		nglib::Ng_STL_Geometry *nggeom, 
		nglib::Ng_Geometry_2D *nggeom2d,
		int ngDim, nglib::Ng_Meshing_Parameters *mp);

  void stopMeshing();

  nglib::Ng_Mesh *getNgMesh();

protected:
  void run();
  
private:
  int generatorType;

  // tetlib:
  QString tetgenControlString;
  TetlibAPI *tetlibAPI;
  tetgenio *in;
  tetgenio *out;
  delegate_tetrahedralize_t delegate_tetrahedralize;

  // nglib:
  NglibAPI *nglibAPI;
  nglib::Ng_Mesh *ngmesh;
  nglib::Ng_STL_Geometry *nggeom;
  nglib::Ng_Geometry_2D *nggeom2d;
  nglib::Ng_Meshing_Parameters *mp;
  int ngDim;
};

#endif // MESHINGTHREAD_H

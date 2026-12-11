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
 *  ElmerGUI cadview                                                         *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef CADVIEW_H
#define CADVIEW_H

#include <QHash>
#include <QMainWindow>


#include "cadpreferences.h"

namespace nglib {
#include "nglib.h"
}

#include <TopoDS_Shape.hxx>
#include <Standard_Version.hxx>

#if OCC_VERSION_HEX >= 0x060800
#include <BRepMesh_IncrementalMesh.hxx>
#endif

#ifndef VTK_MAJOR_VERSION
#include "vtkVersionMacros.h"
#endif

class QMenu;
class QAction;
#if VTK_MAJOR_VERSION >= 8
class QVTKOpenGLNativeWidget;
#else
class QVTKWidget;
#endif
class vtkRenderer;
class vtkActor;
class vtkPolyData;
class vtkAppendPolyData;

class pt {
public:
  int n;
  double x;
  double y;
};

class seg {
public:
  int p0;
  int p1;
  int bc;
};

class CadView : public QMainWindow {
  Q_OBJECT

public:
  CadView(QWidget *parent = 0);
  ~CadView();

  QSize minimumSizeHint() const;
  QSize sizeHint() const;

#if VTK_MAJOR_VERSION >= 8
  QVTKOpenGLNativeWidget* GetQVTKWidget();
#else
  QVTKWidget* GetQVTKWidget();
#endif

  bool readFile(QString);
  void generateSTL();

  void setMesh(nglib::Ng_Mesh *);
  void setGeom(nglib::Ng_STL_Geometry *);
  void setMp(nglib::Ng_Meshing_Parameters *);
  void setDeflection(double);
  double lengthOf(double *);
  void differenceOf(double *, double *, double *);
  int getFaceNumber(vtkActor *);
  int getDim();
  void generateIn2dFile();

private slots:
  void closeSlot();
  void generateSTLSlot();
  void cadPreferencesSlot();
  void reloadSlot();

private:
  void createActions();
  void createMenus();
  void clearScreen();
  TopoDS_Shape readBrep(QString);
  TopoDS_Shape readStep(QString);
  TopoDS_Shape readIges(QString);
  void restrictMeshSizeLocal(nglib::Ng_Mesh *, vtkPolyData *, double, double);

  QMenu *fileMenu;
  QMenu *modelMenu;

  QAction *exitAct;
  QAction *reloadAct;
  QAction *cadPreferencesAct;

#if VTK_MAJOR_VERSION >= 8
  QVTKOpenGLNativeWidget* qVTKWidget;
#else
  QVTKWidget* qVTKWidget;
#endif
  vtkRenderer* renderer;

  vtkAppendPolyData *stlSurfaceData;
  vtkAppendPolyData *stlEdgeData;

  int numberOfFaces;
  double modelLength;

  nglib::Ng_Mesh *mesh;
  nglib::Ng_STL_Geometry *geom;
  nglib::Ng_Meshing_Parameters *mp;

  CadPreferences *cadPreferences;

  QString fileName;

  QHash<vtkActor *, int> actorToFace;

  int modelDim;

  TopoDS_Shape shape;
};

#endif // CADVIEW_H

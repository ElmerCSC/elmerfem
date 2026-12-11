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
 *  ElmerGUI featureedge                                                     *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef FEATUREEDGE_H
#define FEATUREEDGE_H

#include <QWidget>
#include <vtkUnstructuredGrid.h>
#include <vtkRenderer.h>
#include <vtkActor.h>
#include "ui_featureedge.h"

class VtkPost;
class Preferences;

class FeatureEdge : public QDialog
{
  Q_OBJECT

public:
  FeatureEdge(QWidget *parent = 0);
  ~FeatureEdge();

  Ui::featureEdgeDialog ui;

  //void draw(VtkPost*, Preferences*);
  void removeActorFrom(vtkRenderer*);
  void addActorTo(vtkRenderer*);
  void draw(VtkPost*, Preferences*, vtkUnstructuredGrid*);

signals:

private slots:

private:
  vtkActor* actor;
};

#endif // FEATUREEDGE_H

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
 *  ElmerGUI surface                                                         *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef SURFACE_H
#define SURFACE_H

#include <QWidget>
#include <vtkLookupTable.h>
#include "ui_surface.h"

class ScalarField;
class VtkPost;
class TimeStep;

class Surface : public QDialog
{
  Q_OBJECT

public:
  Surface(QWidget *parent = 0);
  ~Surface();

  Ui::surfaceDialog ui;

  void populateWidgets(VtkPost*);
  void draw(VtkPost*, TimeStep*);

signals:
  void drawSurfaceSignal();
  void hideSurfaceSignal();

public slots:
  QString GetFieldName();                           // get field name
  bool SetFieldName(QString);                       // set field name
  void SetMinVal(double);                           // set minimum
  void SetMaxVal(double);                           // set maximum
  void KeepLimits(bool);                            // keep limits
  void SetComputeNormals(bool);                     // shade model
  void SetFeatureAngle(int);                        // feature angle
  void SetOpacity(int);                             // set opacity
  void SetClipPlane(bool);                          // set clipping

private slots:
  void cancelButtonClicked();
  void okButtonClicked();
  void applyButtonClicked();
  void surfaceSelectionChanged(int);
  void keepLimitsSlot(int);
  void nullColorButtonClicked();

private:
  ScalarField *scalarField;
  int scalarFields;
  QColor nullColor;
  void setNullColor(QColor);
};

#endif // SURFACE_H

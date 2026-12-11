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
 *  ElmerGUI booundarypropertyeditor                                         *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef BOUNDARYPROPERTYEDITOR_H
#define BOUNDARYPROPERTYEDITOR_H

#include <QWidget>
#include <QDomDocument>
#include "projectio.h"
#include "dynamiceditor.h"
#include "bodypropertyeditor.h"
#include "ui_boundarypropertyeditor.h"

class BoundaryPropertyEditor : public QDialog
{
  Q_OBJECT

signals:
  void BoundaryAsABodyChanged(BoundaryPropertyEditor *, int);
  void BoundaryComboChanged(BoundaryPropertyEditor *, QString);

public:
  BoundaryPropertyEditor(QWidget *parent = 0);
  ~BoundaryPropertyEditor();

  void appendToProject(QDomDocument*, QDomElement*);
  void readFromProject(QDomDocument*, QDomElement*);

  Ui::boundaryPropertyDialog ui;
  DynamicEditor *condition;

  int bodyID;
  BodyPropertyEditor *bodyProperties;

  bool touched;

public slots:
  void boundaryAsABodyChanged(int);
  void boundaryComboChanged(QString);

private slots:
  void applySlot();
  void discardSlot();

private:
  ProjectIO projectIO;

};

#endif // BOUNDARYPROPERTYEDITOR_H

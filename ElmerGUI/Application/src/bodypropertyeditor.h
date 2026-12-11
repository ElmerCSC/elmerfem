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
 *  ElmerGUI bodypropertyeditor                                              *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef BODYPROPERTYEDITOR_H
#define BODYPROPERTYEDITOR_H

#include <QWidget>
#include <QDomDocument>
#include "projectio.h"
#include "dynamiceditor.h"
#include "ui_bodypropertyeditor.h"

class BodyPropertyEditor : public QDialog
{
  Q_OBJECT

signals:
  void BodyMaterialComboChanged(BodyPropertyEditor *, QString);
  void BodyInitialComboChanged(BodyPropertyEditor *, QString);
  void BodyForceComboChanged(BodyPropertyEditor *, QString);
  void BodyEquationComboChanged(BodyPropertyEditor *, QString);

public:
  BodyPropertyEditor(QWidget *parent = 0);
  ~BodyPropertyEditor();

  Ui::bodyPropertyDialog ui;
  DynamicEditor *material;
  DynamicEditor *initial;
  DynamicEditor *force;
  DynamicEditor *equation;

  void appendToProject(QDomDocument*, QDomElement*);
  void readFromProject(QDomDocument*, QDomElement*);

  bool touched;

public slots:
  void materialComboChanged(QString);
  void initialComboChanged(QString);
  void forceComboChanged(QString);
  void equationComboChanged(QString);

private slots:
  void applySlot();
  void discardSlot();

private:
  ProjectIO projectIO;
};

#endif // BODYPROPERTYEDITOR_H

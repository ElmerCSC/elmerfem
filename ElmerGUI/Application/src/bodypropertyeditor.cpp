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

#include <QtGui>
#include <iostream>
#include "mainwindow.h"
#include "bodypropertyeditor.h"

using namespace std;

BodyPropertyEditor::BodyPropertyEditor(QWidget *parent)
  : QDialog(parent)
{
  ui.setupUi(this);

  touched = false;

  material = NULL;
  initial  = NULL;
  force    = NULL;
  equation = NULL;

  connect(ui.applyButton, SIGNAL(clicked()), this, SLOT(applySlot()));

  connect(ui.discardButton, SIGNAL(clicked()), this, SLOT(discardSlot()));

  connect(ui.materialCombo, SIGNAL(currentTextChanged(const QString)), this, 
           SLOT(materialComboChanged(QString)));

  connect(ui.initialConditionCombo, SIGNAL(currentTextChanged(const QString)), this, 
           SLOT(initialComboChanged(QString)));

  connect(ui.bodyForceCombo, SIGNAL(currentTextChanged(const QString)), this, 
           SLOT(forceComboChanged(QString)));

  connect(ui.equationCombo, SIGNAL(currentTextChanged(const QString)), this, 
           SLOT(equationComboChanged(QString)));
  
  ui.applyButton->setIcon(QIcon::fromTheme("list-add"));
  ui.discardButton->setIcon(QIcon::fromTheme("dialog-error-round"));
}

BodyPropertyEditor::~BodyPropertyEditor()
{
}

void BodyPropertyEditor::applySlot()
{
  touched = true;
  this->close();
}

void BodyPropertyEditor::discardSlot()
{
  touched = false;
  this->close();
}

void BodyPropertyEditor::materialComboChanged(QString text)
{
   emit( BodyMaterialComboChanged(this,text) );
}

void BodyPropertyEditor::initialComboChanged(QString text)
{
   emit( BodyInitialComboChanged(this,text) );
}

void BodyPropertyEditor::forceComboChanged(QString text)
{
   emit( BodyForceComboChanged(this,text) );
}

void BodyPropertyEditor::equationComboChanged(QString text)
{
   emit( BodyEquationComboChanged(this,text) );
}

void BodyPropertyEditor::appendToProject(QDomDocument *projectDoc, QDomElement *item)
{
  projectIO.parentWidget = this;
  projectIO.appendToProject(projectDoc, item);
}

void BodyPropertyEditor::readFromProject(QDomDocument *projectDoc, QDomElement *item)
{
  projectIO.parentWidget = this;
  projectIO.readFromProject(projectDoc, item);
}

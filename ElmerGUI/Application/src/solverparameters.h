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
 *  ElmerGUI solverparameters                                                *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef SOLVERPARAMETERS_H
#define SOLVERPARAMETERS_H

#include <QWidget>
#include <QDomDocument>
#include "dynamiceditor.h"
#include "projectio.h"
#include "ui_solverparameters.h"

class SolverParameterEditor : public QDialog
{
  Q_OBJECT

public:
  SolverParameterEditor(QWidget *parent = 0);
  ~SolverParameterEditor();

  DynamicEditor *generalOptions;
  Ui::solverParameterEditor ui;

  QString solverName;

  void appendToProject(QDomDocument*, QDomElement*);
  void readFromProject(QDomDocument*, QDomElement*);

signals:

private slots:
  void hypreStateChanged(int);
  void parasailsStateChanged(int);
  void boomerAMGStateChanged(int);
  void whatsThisButtonClicked();

private:
   ProjectIO projectIO; 

  QPushButton *whatsThisButton;
};

#endif // SOLVERPARAMETERS_H

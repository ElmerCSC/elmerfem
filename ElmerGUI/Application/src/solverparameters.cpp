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

#include <QtGui>
#include <iostream>
#include "solverparameters.h"

using namespace std;

SolverParameterEditor::SolverParameterEditor(QWidget *parent)
  : QDialog(parent)
{
  ui.setupUi(this);
  generalOptions = NULL;
  solverName = "";

  this->setWindowIcon(QIcon(":/icons/Mesh3D.png"));

  connect(ui.applyButton, SIGNAL(clicked()), this, SLOT(close()));

  connect(ui.useHypre, SIGNAL(stateChanged(int)), this, SLOT(hypreStateChanged(int)));
  connect(ui.useParasails, SIGNAL(stateChanged(int)), this, SLOT(parasailsStateChanged(int)));
  connect(ui.useBoomerAMG, SIGNAL(stateChanged(int)), this, SLOT(boomerAMGStateChanged(int)));

  hypreStateChanged(0);
  
  ui.applyButton->setIcon(QIcon::fromTheme("dialog-accept"));

  whatsThisButton = new QPushButton(tr("Whatis"));
  whatsThisButton->setIcon(QIcon::fromTheme("text-questionmark"));
  connect(whatsThisButton, SIGNAL(clicked()), this, SLOT(whatsThisButtonClicked()));
  whatsThisButton->setWhatsThis("Press this button, then click the widget to be explained.");
  ui.buttonLayout->addWidget(whatsThisButton);  
}

SolverParameterEditor::~SolverParameterEditor()
{
}

void SolverParameterEditor::appendToProject(QDomDocument *projectDoc, QDomElement *item)
{
  projectIO.parentWidget = this;
  projectIO.appendToProject(projectDoc, item);
}

void SolverParameterEditor::readFromProject(QDomDocument *projectDoc, QDomElement *item)
{
  projectIO.parentWidget = this;
  projectIO.readFromProject(projectDoc, item);
}

void SolverParameterEditor::hypreStateChanged(int)
{
  if(ui.useHypre->isChecked()) {
    ui.parasailsGroup->setEnabled(true);
    ui.boomerAMGGroup->setEnabled(true);
  } else {
    ui.parasailsGroup->setEnabled(false);
    ui.boomerAMGGroup->setEnabled(false);
  }

}

void SolverParameterEditor::parasailsStateChanged(int)
{
  if(ui.useParasails->isChecked()) {
    ui.boomerAMGGroup->setEnabled(false);
  } else {
    ui.boomerAMGGroup->setEnabled(true);
  }
}

void SolverParameterEditor::boomerAMGStateChanged(int)
{
  if(ui.useBoomerAMG->isChecked()) {
    ui.parasailsGroup->setEnabled(false);
  } else {
    ui.parasailsGroup->setEnabled(true);
  }
}

void SolverParameterEditor::whatsThisButtonClicked()
{
  QWhatsThis::enterWhatsThisMode();
}

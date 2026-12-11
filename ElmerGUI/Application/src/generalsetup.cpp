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
 *  ElmerGUI generalsetup                                                    *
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
#include "generalsetup.h"
#include <QWhatsThis>

using namespace std;

GeneralSetup::GeneralSetup(QWidget *parent)
  : QDialog(parent)
{
  ui.setupUi(this);

  connect(ui.acceptButton, SIGNAL(clicked()), 
	  this, SLOT(acceptButtonClicked()));

  setWindowIcon(QIcon(":/icons/Mesh3D.png"));

  // Set minimum height for free text editors:
  QTextEdit *te = ui.headerFreeTextEdit;
  QFont currentFont = te->currentFont();
  QFontMetrics fontMetrics(currentFont);
  int fontHeight = fontMetrics.height();

  ui.headerFreeTextEdit->setMinimumHeight(3*fontHeight);
  ui.simulationFreeTextEdit->setMinimumHeight(3*fontHeight);
  ui.constantsFreeTextEdit->setMinimumHeight(3*fontHeight);  

  ui.acceptButton->setIcon(QIcon::fromTheme("dialog-accept"));

  whatsThisButton = new QPushButton(tr("Whatis"));
  whatsThisButton->setIcon(QIcon::fromTheme("text-questionmark"));
  connect(whatsThisButton, SIGNAL(clicked()), this, SLOT(whatsThisButtonClicked()));
  whatsThisButton->setWhatsThis("Press this button, then click the widget to be explained.");
  ui.buttonLayout->addWidget(whatsThisButton);   
}

GeneralSetup::~GeneralSetup()
{
}

void GeneralSetup::acceptButtonClicked()
{
  this->close();
}

void GeneralSetup::appendToProject(QDomDocument *projectDoc, QDomElement *item)
{
  projectIO.parentWidget = this;
  projectIO.appendToProject(projectDoc, item);
}

void GeneralSetup::readFromProject(QDomDocument *projectDoc, QDomElement *item)
{
  projectIO.parentWidget = this;
  projectIO.readFromProject(projectDoc, item);
}

void GeneralSetup::whatsThisButtonClicked()
{
  QWhatsThis::enterWhatsThisMode();
}
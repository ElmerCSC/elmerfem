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
 *  ElmerGUI cadpreferences                                                  *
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
#include "cadpreferences.h"

using namespace std;

CadPreferences::CadPreferences(QWidget *parent)
  : QDialog(parent)
{
  ui.setupUi(this);

  connect(ui.applyButton, SIGNAL(clicked()), this, SLOT(close()));
  
  ui.applyButton->setIcon(QIcon::fromTheme("dialog-accept"));
}

CadPreferences::~CadPreferences()
{
}

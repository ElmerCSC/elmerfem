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
 *  ElmerGUI boundarydivision                                                *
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
#include "boundarydivision.h"

BoundaryDivide::BoundaryDivide(QWidget *parent)
  : QDialog(parent)
{
  ui.setupUi(this);

  connect(ui.angleDegreeEdit, SIGNAL(textChanged(const QString&)), this, SLOT(defineAngle(const QString&)));
  connect(ui.divideButton, SIGNAL(clicked()), this, SLOT(divideBoundary()));
  connect(ui.closeButton, SIGNAL(clicked()), this, SLOT(close()));

  ui.angleDegreeEdit->setText("20.0");

  target = TARGET_UNKNOWN;
  
  ui.divideButton->setIcon(QIcon::fromTheme("dialog-accept"));
  ui.closeButton->setIcon(QIcon::fromTheme("dialog-error-round"));
}

BoundaryDivide::~BoundaryDivide()
{
}

void BoundaryDivide::defineAngle(const QString &qs)
{
  angleDegree = qs;
}

void BoundaryDivide::divideBoundary()
{
  double angle = angleDegree.toDouble();

  if(target == TARGET_SURFACES)
    emit(signalDoDivideSurface(angle));

  if(target == TARGET_EDGES)
    emit(signalDoDivideEdge(angle));
  
  close();
}

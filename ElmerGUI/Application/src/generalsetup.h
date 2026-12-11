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

#ifndef GENERALSETUP_H
#define GENERALSETUP_H

#include <QWidget>
#include <QDomDocument>
#include "projectio.h"
#include "ui_generalsetup.h"

class GeneralSetup : public QDialog
{
  Q_OBJECT

public:
  GeneralSetup(QWidget *parent = 0);
  ~GeneralSetup();

  Ui::setupDialog ui;

  void appendToProject(QDomDocument*, QDomElement*);
  void readFromProject(QDomDocument*, QDomElement*);

signals:

private slots:
  void acceptButtonClicked();
  void whatsThisButtonClicked();

private:
  ProjectIO projectIO;
  
  QPushButton *whatsThisButton;
};

#endif // GENERALSETUP_H

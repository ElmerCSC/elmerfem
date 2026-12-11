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
 *  ElmerGUI parallel control                                                *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef PARALLEL_H
#define PARALLEL_H

#include <QWidget>
#include <QDomDocument>
#include "projectio.h"
#include "ui_parallel.h"

class Parallel : public QDialog
{
  Q_OBJECT

public:
  Parallel(QWidget *parent = 0);
  ~Parallel();

  Ui::parallelDialog ui;

  void appendToProject(QDomDocument*, QDomElement*);
  void readFromProject(QDomDocument*, QDomElement*);

signals:

private slots:
  void okButtonClicked();
  void defaultsButtonClicked();
  void browseButtonClicked(); 

private:
  ProjectIO projectIO;

};

#endif // PARALLEL_H

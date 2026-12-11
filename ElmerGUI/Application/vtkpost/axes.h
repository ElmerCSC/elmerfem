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
 *  ElmerGUI axes                                                            *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef AXES_H
#define AXES_H

#include <QWidget>
#include "ui_axes.h"

class VtkPost;

class Axes : public QDialog
{
  Q_OBJECT

public:
  Axes(QWidget *parent = 0);
  ~Axes();

  Ui::axesDialog ui;

  void draw(VtkPost*);

signals:

private slots:

private:

};

#endif // AXES_H

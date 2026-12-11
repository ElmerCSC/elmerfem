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
 *  ElmerGUI meshpoint                                                       *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef MESHPOINT_H
#define MESHPOINT_H

#include <QWidget>
#include "ui_meshpoint.h"

class VtkPost;
class Preferences;

class MeshPoint : public QDialog
{
  Q_OBJECT

public:
  MeshPoint(QWidget *parent = 0);
  ~MeshPoint();

  Ui::meshPointDialog ui;

  void draw(VtkPost*, Preferences*);

signals:

private slots:

private:

};

#endif // MESHPOINT_H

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
 *  ElmerGUI meshedge                                                        *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef MESHEDGE_H
#define MESHEDGE_H

#include <QWidget>
#include "ui_meshedge.h"

class VtkPost;
class Preferences;

class MeshEdge : public QDialog
{
  Q_OBJECT

public:
  MeshEdge(QWidget *parent = 0);
  ~MeshEdge();

  Ui::meshEdgeDialog ui;

  void draw(VtkPost*, Preferences*);

signals:

private slots:

private:

};

#endif // MESHEDGE_H

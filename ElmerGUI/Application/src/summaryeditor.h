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
 *  ElmerGUI summaryeditor                                                   *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef SUMMARYEDITOR_H
#define SUMMARYEDITOR_H

#include <QWidget>
#include "ui_summaryeditor.h"

class SummaryEditor : public QDialog
{
  Q_OBJECT

public:
  SummaryEditor(QWidget *parent = 0);
  ~SummaryEditor();

  Ui::summaryDialog ui;

private slots:

private:

};

#endif // SUMMARYEDITOR_H

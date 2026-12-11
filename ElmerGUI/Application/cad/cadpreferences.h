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
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                  *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef CADPREFERENCES_H
#define CADPREFERENCES_H

#include <QDialog>
#include "ui_cadpreferences.h"

class CadPreferences : public QDialog {
  Q_OBJECT

public:
  CadPreferences(QWidget *parent = 0);
  ~CadPreferences();

  Ui::cadPreferencesDialog ui;

private slots:

private:
};

#endif // CADPREFERENCES_H

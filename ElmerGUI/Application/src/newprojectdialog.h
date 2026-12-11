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
 *  ElmerGUI newproject                                                      *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Author: Saeki Takayuki                                                   *
 *  Original Date: 15 Feb 2020                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef NEWPROJECTDIALOG_H
#define NEWPROJECTDIALOG_H

#include <QWidget>
#include "ui_newproject.h"

class NewProjectDialog : public QDialog
{
  Q_OBJECT

public:
  NewProjectDialog(QWidget *parent = 0);
  ~NewProjectDialog();

  Ui::newProjectDialog ui;

  void setDirectories(QString& deaultDir, QString& extraDir);
  
signals:

private slots:
  void elmerMeshToggled(bool);
  void geometryFileToggled(bool);
  void laterToggled(bool);
  void projectDirClicked(bool);
  void meshDirClicked(bool);
  void geometryFileClicked(bool);
  void addSolverClicked(bool);
  void removeSolverClicked(bool);
  void selectedSolverChanged(int);
  void unselectedSolverChanged(int);
    
private:
  QString defaultDirName;
  QString extraDirPath;
  bool isEdfFile(QString);
};

#endif // NEWPROJECTDIALOG_H

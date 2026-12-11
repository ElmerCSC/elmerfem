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
 *  ElmerGUI materiallibrary                                                 *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                  *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef MATERIALLIBRARY_H
#define MATERIALLIBRARY_H

#include <QWidget>
#include <QDomDocument>
#include "dynamiceditor.h"
#include "ui_materiallibrary.h"

class MaterialLibrary : public QDialog
{
  Q_OBJECT

public:
  MaterialLibrary(QWidget *parent = 0);
  ~MaterialLibrary();

  Ui::MaterialLibrary ui;

  DynamicEditor *editor;
  QDomDocument *elmerDefs;

signals:

private slots:
  void okButtonClicked();
  void appendButtonClicked();
  void clearButtonClicked();
  void closeButtonClicked();
  void itemDoubleClicked(QListWidgetItem*);
  void fileChanged(int);

private:
  QDomDocument materialDoc;
  void appendDocument(QString);
  void appendFileToComboBox(QString);
  void addExtraMaterialLibraryFilesToComboBox();

};

#endif // MATERIALLIBRARY_H

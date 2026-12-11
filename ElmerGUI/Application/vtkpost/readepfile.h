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
 *  ElmerGUI readepfile                                                      *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef READEPFILE_H
#define READEPFILE_H

#include <QWidget>
#include "ui_readepfile.h"

class ReadEpFile : public QDialog
{
  Q_OBJECT

public:
  ReadEpFile(QWidget *parent = 0);
  ~ReadEpFile();

  Ui::readEpFileDialog ui;

  void readHeader();
  
  QStringList vtuFileNameList;

signals:
  void readPostFileSignal(QString);

private slots:
  void browseButtonClickedSlot();
  void applyButtonClickedSlot();
  void cancelButtonClickedSlot();
  void okButtonClickedSlot();
  void allButtonClickedSlot();

private:

};

#endif // READEPFILE_H

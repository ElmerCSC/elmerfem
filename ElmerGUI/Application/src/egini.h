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
 *  ElmerGUI egini                                                           *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef EGINI_H
#define EGINI_H

#include <QWidget>
#include <QDomDocument>
#include <QFile>
#include <QMessageBox>
#include <QtGui>

class EgIni : public QDialog
{
  Q_OBJECT

public:
  EgIni(QWidget *parent = 0);
  ~EgIni();
  
  bool isPresent(QString tag);
  bool isSet(QString tag);
  QString value(QString tag);
  
private:
  bool iniLoaded;
  QDomDocument iniDoc;
  QDomElement root;
  QDomElement element;

};

#endif // EGINI_H

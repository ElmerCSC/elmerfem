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
 *  ElmerGUI ecmaconsole                                                     *
 *                                                                           *
 *  Modified from the PythonQt console by Florian Link / MeVis Research      *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef ECMACONSOLE_H
#define ECMACONSOLE_H

#include <QTextEdit>
#include <QString>
#include <QStringList>
#include <QHash>

#if WITH_QT6
#include <QJSValue>
#endif

class QWidget;
class QKeyEvent;
class QMouseEvent;
class QMetaObject;
class QCompleter;

class EcmaConsole : public QTextEdit
{
  Q_OBJECT

public:
  EcmaConsole(QWidget* parent = 0);
  ~EcmaConsole();
  void clearHistory();
  void addNames(QString, const QMetaObject*);
  void initCompleter();
  
#if WITH_QT6
  template<class... A> QJSValue print(A... args);
#endif

public slots:
  void keyPressEvent(QKeyEvent*);
  void mousePressEvent(QMouseEvent*);
  void mouseReleaseEvent(QMouseEvent*);
  void mouseDoubleClickEvent(QMouseEvent*);
  void insertCompletion(const QString&);

signals:
  void cmd(QString);

private:
  QString prompt;
  int getPromptPos();
  void execLine();
  void scanHistory();
  void handleTabCompletion();
  int historyPtr;
  QStringList history;
  QHash<QString, QStringList> names;
  QCompleter* completer;
};

#endif

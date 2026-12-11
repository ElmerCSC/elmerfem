/*****************************************************************************
 *                                                                           *
 *  Elmer, A Finite Element Software for Multiphysical Problems              *
 *                                                                           *
 *  SPDX-FileCopyrightText: 1995- CSC - IT Center for Science Ltd.           *
 *                                                                           *
 *  SPDX-License-Identifier: GPL-2.0-or-later                                *
 *                                                                           *
 *****************************************************************************/

/*****************************************************************************
 *                                                                           *
 *  ElmerGUI TwodView                                                        *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/
#ifndef TWODVIEW_H
#define TWODVIEW_H

#include <QMainWindow>

class RenderArea;
class CurveEditor;
class QAction;
class QMenu;

class TwodView : public QMainWindow
{
Q_OBJECT

public:
  TwodView(QWidget *parent = 0);
  ~TwodView();

public slots:
  void statusMessage(QString message);
  void openSlot();
  void saveSlot();
  void helpSlot();
  void addPointSlot();
  void addCurveSlot();
  void deletePointSlot();
  void deleteCurveSlot();

private:
  void createActions();
  void createMenus();
  void createStatusBar();

  RenderArea *renderArea;
  CurveEditor *curveEditor;
  QAction *openAction;
  QAction *saveAction;
  QAction *quitAction;
  QAction *addPointAction;
  QAction *addCurveAction;
  QAction *deletePointAction;
  QAction *deleteCurveAction;
  QAction *fitAction;
  QAction *drawPointsAction;
  QAction *drawSplinesAction;
  QAction *drawTangentsAction;
  QAction *drawPointNumbersAction;
  QAction *drawSplineNumbersAction;
  QAction *drawMaterialNumbersAction;
  QAction *helpAction;
  QMenu *fileMenu;
  QMenu *editMenu;
  QMenu *viewMenu;
  QMenu *helpMenu;
};

#endif // TWODVIEW_H

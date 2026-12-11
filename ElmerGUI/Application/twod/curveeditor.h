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
 *  ElmerGUI CurveEditor                                                     *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/
#ifndef CURVEEDITOR_H
#define CURVEEDITOR_H

#include <QTabWidget>

class QTableWidget;
class RenderArea;

class CurveEditor : public QTabWidget
{
Q_OBJECT

public:
  CurveEditor(QWidget *parent = 0);
  ~CurveEditor();

  void setRenderArea(RenderArea *renderArea);
  void addPoint(int idx, double x, double y);
  void addCurve(int in, int out, int pts, int *p);
  void modifyPoint(int idx, double x, double y);
  void clearAll();
  void addPoint();
  void addCurve();
  void deletePoint();
  void deleteCurve();

signals:
  void statusMessage(QString message);

private slots:
  void cCellChanged(int row, int col);
  void pCellChanged(int row, int col);

private:
  QTableWidget *pTable;
  QTableWidget *cTable;
  RenderArea *renderArea;

};

#endif // CURVEEDITOR_H

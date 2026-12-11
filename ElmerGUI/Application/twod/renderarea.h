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
 *  ElmerGUI RenderArea                                                      *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/
#ifndef RENDERAREA_H
#define RENDERAREA_H

#include <QWidget>
#include <QHash>

class CurveEditor;
class QTableWidget;

class Spline
{
 public:
  int out;
  int in;
  int np;
  int p[3];
};

class RenderArea : public QWidget
{
 Q_OBJECT

 public:
  RenderArea(QWidget *parent = 0);
  ~RenderArea();

  void setCurveEditor(CurveEditor *curveEditor);
  void modifyPoint(int idx, double x, double y);
  void modifyCurve(int idx, int in, int out, int np, int p1, int p2, int p3);
  void updatePoints(QTableWidget *table);
  void updateCurves(QTableWidget *table);

 public slots:
  void fitSlot();
  void readSlot(QString fileName);
  void saveSlot(QString fileName);
  void drawPointsSlot(bool state);
  void drawSplinesSlot(bool state);
  void drawTangentsSlot(bool state);
  void drawPointNumbersSlot(bool state);
  void drawSplineNumbersSlot(bool state);
  void drawMaterialNumbersSlot(bool state);

 signals:
  void statusMessage(QString message);

 protected:
  void paintEvent(QPaintEvent *event);  
  void mousePressEvent(QMouseEvent *event);
  void mouseReleaseEvent(QMouseEvent *event);
  void mouseMoveEvent(QMouseEvent *event);
  void wheelEvent(QWheelEvent *event);

 private:
  QHash<int, QPointF> points;
  QHash<int, Spline> splines;
  QVector<int> bodies;
  QRectF viewport;
  QRectF renderport;
  int selectedPoint;  
  int pointRadius;
  QPointF mapToViewport(QPointF point) const;
  QPointF mapToRenderport(QPointF point) const;
  QPointF quadNurbs(double u, QPointF P0, QPointF P1, QPointF P2) const;
  QPoint lastPos;
  bool drawPoints;
  bool drawSplines;
  bool drawTangents;
  bool drawPointNumbers;
  bool drawSplineNumbers;
  bool drawMaterialNumbers;
  CurveEditor *curveEditor;
  bool reading;
};

#endif //  RENDERAREA_H

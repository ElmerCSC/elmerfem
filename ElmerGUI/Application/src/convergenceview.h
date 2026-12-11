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
 *  ElmerGUI convergenceview                                                 *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef CONVERGENCEVIEW_H
#define CONVERGENCEVIEW_H

#include <QMainWindow>
#include <QHash>
#include <QIcon>
#include "maxlimits.h"

#include <qwt_plot.h>
#include <qwt_plot_marker.h>
#include <qwt_plot_curve.h>
#include <qwt_plot_grid.h>
#include <qwt_legend.h>
/*#include <qwt_data.h> <-- deprecated in Qwt6, using qwt_compat.h instead
#include <qwt_compat.h> <-- Removed in Qwt 6.2 */
#include <qwt_text.h>
#include <qwt_scale_engine.h>

#define MAX_NOF_PENS 25
#if QWT_VERSION >= 0x060100
#define QwtLog10ScaleEngine QwtLogScaleEngine
#endif


class CurveData
{
public:
  CurveData();
  
  void append(double*, double*, int);
  
  int count() const;
  int size() const;
  const double *x() const;
  const double *y() const;
  
private:
  int d_count;
  QVector<double> d_x;
  QVector<double> d_y;
};

class Curve
{
public:
  CurveData *d_data;
  QwtPlotCurve *d_curve;
};

class ConvergenceView : public QMainWindow
{
  Q_OBJECT

public:
  ConvergenceView(Limit *limit, QWidget *parent = 0);
  ~ConvergenceView();

  QSize minimumSizeHint() const;
  QSize sizeHint() const;

  void appendData(double, QString);
  void appendData(double*, int, QString);
  void removeData();

  QString title;

private slots:
  void savePictureSlot();
  void showGridSlot();
  void showLegendSlot();
  void showNSHistorySlot();
  void showSSHistorySlot();
  void clearHistorySlot();

private:
  QwtPlot *plot;
  QwtPlotGrid *grid;
  QwtLegend *legend;
  QwtLog10ScaleEngine *scaleEngine;

  QHash<QString, Curve*> curveList;
  QPen *pen;

  QAction *savePictureAct;
  QAction *exitAct;
  QAction *showGridAct;
  QAction *showLegendAct;
  QAction *showNSHistoryAct;
  QAction *showSSHistoryAct;
  QAction *clearHistoryAct;

  QMenu *fileMenu;
  QMenu *viewMenu;

  QToolBar *fileToolBar;
  QToolBar *viewToolBar;

  void createActions();
  void createMenus();
  void createToolBars();
  void createStatusBar();  

  bool showGrid;
  bool showLegend;
  bool showNSHistory;
  bool showSSHistory;

  QIcon iconChecked;
};

#endif // CONVERGENCEVIEW_H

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
 *  ElmerGUI colorbar                                                        *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef COLORBAR_H
#define COLORBAR_H

#include <QWidget>
#include "ui_colorbar.h"

class VtkPost;

class ColorBar : public QDialog
{
  Q_OBJECT

public:
  ColorBar(QWidget *parent = 0);
  ~ColorBar();

  Ui::colorBarDialog ui;

  void populateWidgets(VtkPost*);
  void draw(VtkPost*);

signals:
  void drawColorBarSignal();
  void hideColorBarSignal();

public slots:
  bool SetFieldName(QString);                       // set field name
  void UseHorizontalLayout(bool);                   // horizontal layout
  void UseVerticalLayout(bool);                     // vertical layout
  void AnnotateFieldName(bool);                     // annotate field name
  void SetLabels(int);                              // set nof labels
  void SetLineWidth(double);                        // set line width
  void SetLength(double);                           // set bar length

private slots:
  void cancelButtonClicked();
  void okButtonClicked();
  void applyButtonClicked();
  void colorSelectionChanged(int);

private:

};

#endif // COLORBAR_H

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
 *  ElmerGUI text                                                            *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef TEXT_H
#define TEXT_H

#include <QWidget>
#include "ui_text.h"

class VtkPost;

class Text : public QDialog
{
  Q_OBJECT

public:
  Text(QWidget *parent = 0);
  ~Text();

  Ui::textDialog ui;

  void draw(VtkPost*);

public slots:
  void SetMessage(QString);
  void SetPosX(int);
  void SetPosY(int);
  void SetLeft();
  void SetCentered();
  void SetRight();
  void SetSize(int);
  void SetBold(bool);
  void SetItalic(bool);
  void SetShadow(bool);
  void SetRed(double);
  void SetGreen(double);
  void SetBlue(double);
  void SetRGB(double, double, double);

signals:
  void drawTextSignal();
  void hideTextSignal();

private slots:
  void applyButtonClicked();
  void cancelButtonClicked();
  void okButtonClicked();

private:
  double red;
  double green;
  double blue;

};

#endif // TEXT_H

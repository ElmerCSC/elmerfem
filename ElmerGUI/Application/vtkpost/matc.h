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
 *  ElmerGUI matc                                                            *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef MATC_H
#define MATC_H

#include <QWidget>
#include "ui_matc.h"

#include "mc.h"

extern "C" VARIABLE *var_temp_new(int,int,int);
extern "C" VARIABLE *var_new(char *,int,int,int);
extern "C" VARIABLE *var_check(char *);
extern "C" VARIABLE *var_temp_new(int,int,int);
extern "C" void var_delete(char *);
extern "C" char *mtc_domath(const char *);
extern "C" void mtc_init(FILE *,FILE *,FILE *);
extern "C" void com_init(char *,int,int,VARIABLE *(*)(VARIABLE *),int,int,char*);


class VtkPost;

extern VtkPost *vtkp;

class Matc : public QDialog
{
  Q_OBJECT

public:
  Matc(QWidget *parent = 0);
  ~Matc();

  Ui::mcDialog ui;

  QString domatc(VtkPost*);

public slots:
  bool SetCommand(QString);                         // Enter matc cmd

private slots:
  void okButtonClicked();

private:
  static VARIABLE *com_curl(VARIABLE *);
  static VARIABLE *com_div(VARIABLE *);
  static VARIABLE *com_grad(VARIABLE *);
  static VARIABLE *com_display(VARIABLE *);
  static void grad(VtkPost*, double *, double *);
  static void div(VtkPost*, double *, double *);
  static void curl(VtkPost*, double *, double *);
};

#endif // MATC_H

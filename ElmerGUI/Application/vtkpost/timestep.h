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
 *  ElmerGUI timestep                                                        *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef TIMESTEP_H
#define TIMESTEP_H

#include <QWidget>
#include "ui_timestep.h"

class vtkRenderWindow;
class QIcon;

class TimeStep : public QDialog
{
  Q_OBJECT

public:
  TimeStep(QWidget *parent = 0);
  ~TimeStep();

  Ui::timeStepDialog ui;

  int maxSteps;

signals:
  void timeStepChangedSignal();

public slots:
  void SetCurrent(int);                             // set current step
  void SetStart(int);                               // set first step
  void SetStop(int);                                // set last step
  void SetIncrement(int);                           // set increment
  void SetMatcCmd(QString);                         // set MATC cmd
  void RegenerateBeforeDrawing(bool);               // regenerate actors
  void SaveFrames(bool);                            // save frames
  void SetSaveDirectory(QString);                   // set save dir
  void Loop();                                      // toggle looping
  bool IsLooping();                                 // is loop on?
  void DrawCurrent();                               // draw current frame

  void canProceedWithNextSlot(vtkRenderWindow*);

private slots:
  void cancelButtonClicked();
  void applyButtonClicked();
  void okButtonClicked();
  void loopButtonClicked();
  void browseButtonClicked();

private:
  bool loopOn;
  QString saveDir;
};

#endif // TIMESTEP_H

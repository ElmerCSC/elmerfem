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
 *  ElmerGUI helpers                                                         *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef HELPERS_H
#define HELPERS_H

#include "meshtype.h"
#include <QMatrix4x4>

#if WITH_QT5 || WITH_QT6
#define QREAL_OR_FLOAT float
#else
#define QREAL_OR_FLOAT qreal
#endif

class Helpers
{
 public:
  Helpers();
  ~Helpers();

  void invertMatrix(const QREAL_OR_FLOAT *a, QREAL_OR_FLOAT *b);
  void crossProduct(QREAL_OR_FLOAT *a, QREAL_OR_FLOAT *b, QREAL_OR_FLOAT *c);
  QREAL_OR_FLOAT vlen(QREAL_OR_FLOAT *a);
  void normalize(QREAL_OR_FLOAT *a);

 private:

};

#endif // HELPERS_H

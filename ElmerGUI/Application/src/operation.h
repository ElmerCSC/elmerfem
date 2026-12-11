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
 *  ElmerGUI operation_t                                                     *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef OPERATION_H
#define OPERATION_H

#include <QDomDocument>

enum OpTypes {
  OP_UNIFY_SURFACE,
  OP_DIVIDE_SURFACE,
  OP_UNIFY_EDGE,
  OP_DIVIDE_EDGE
};

class operation_t {
 public:
  operation_t();  
  ~operation_t();
  
  operation_t *next;
  int type;
  double angle;
  int selected;
  int *select_set;

  void appendToProject(QDomDocument*, QDomElement*);
  int readFromProject(QDomDocument*, QDomElement*);
};

#endif // OPERATION_H

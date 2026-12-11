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
 *  ElmerGUI epmesh                                                          *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef EPMESH_H
#define EPMESH_H

class QString;

// EpNode:
//========
class EpNode
{
 public:
  EpNode();
  ~EpNode();

  double x[3];
};

// EpElement:
//===========
class EpElement
{
 public:
  EpElement();
  ~EpElement();

  QString groupName;
  int code;
  int indexes;
  int *index;
};

// EpMesh:
//=========
class EpMesh
{
 public:
  EpMesh();
  ~EpMesh();

  int epNodes;
  EpNode *epNode;

  int epElements;
  EpElement *epElement;
};

// ScalarField:
//=============
class ScalarField
{
 public:
  ScalarField();
  ~ScalarField();

  QString name;
  int values;
  double *value;
  double minVal;
  double maxVal;
};

#endif // EPMESH_H

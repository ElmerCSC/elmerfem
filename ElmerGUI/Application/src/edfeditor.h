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
 *  ElmerGUI edfeditor                                                       *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef EDFEDITOR_H
#define EDFEDITOR_H

#include <QWidget>
#include <QDomDocument>
#include <QIcon>
#include <QTreeWidget>
#include <QHash>
#include "dynamiceditor.h"

class QPushButton;

class EdfEditor : public QWidget
{
  Q_OBJECT

public:
  EdfEditor(QWidget *parent = 0);
  ~EdfEditor();

  QSize minimumSizeHint() const;
  QSize sizeHint() const;

  void setupEditor(QDomDocument *elmerDefs);
  bool appendFrom(QString);
  QString defaultEdfDir();

signals:

protected:
  void keyPressEvent(QKeyEvent*);
  void keyReleaseEvent(QKeyEvent*);
  
private slots:
  void addButtonClicked();
  void removeButtonClicked();
  void expandCollapseAllButtonClicked();
  void openButtonClicked();
  void appendButtonClicked();
  void saveAsButtonClicked();
  void applyButtonClicked();
  void previewButtonClicked();

  void treeItemClicked(QTreeWidgetItem*, int);
  void updateElement(QTreeWidgetItem*, int);

private:
  QIcon addIcon;
  QIcon removeIcon;
  QIcon collapseIcon;
  QIcon expandIcon;
  QIcon openIcon;
  QIcon appendIcon;
  QIcon saveAsIcon;
  QIcon applyIcon;
  QIcon previewIcon;

  QTreeWidget *edfTree;
  QPushButton *addButton;
  QPushButton *removeButton;
  QPushButton *expandCollapseAllButton;
  QPushButton *openButton;
  QPushButton *appendButton;
  QPushButton *saveAsButton;
  QPushButton *applyButton;
  QPushButton *previewButton;

  DynamicEditor *dynamicEditorSimulation;
  DynamicEditor *dynamicEditorConstants;
  DynamicEditor *dynamicEditorMaterial;
  DynamicEditor *dynamicEditorSolver;
  DynamicEditor *dynamicEditorBC;
  DynamicEditor *dynamicEditorIC;
  DynamicEditor *dynamicEditorEquation;
  DynamicEditor *dynamicEditorBodyForce;

  QDomDocument *elmerDefs;
  QHash<QTreeWidgetItem*, QDomElement> elementForItem;
  void insertItemForElement(QDomElement, QTreeWidgetItem*);

  bool expandCollapseAll;
  QTreeWidgetItem *lastActiveItem;
  bool ctrlPressed;
  bool altPressed;

  QString defaultDir;
};

#endif // EDFEDITOR_H

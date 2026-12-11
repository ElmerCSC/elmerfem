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
 *  ElmerGUI dynamiceditor                                                   *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef DYNAMICEDITOR_H
#define DYNAMICEDITOR_H

enum BodyTypes {
  BODY_MATERIAL,
  BODY_INITIAL,
  BODY_FORCE,
  BODY_EQUATION
};

enum MatTypes {
  MAT_APPLY,
  MAT_OK,
  MAT_NEW,
  MAT_DELETE
};

// #ifndef WITH_QT5
#include <QWidget>
#include <QtGui>
#include <QIcon>
#include <QDomDocument>
#include <QLayout>
// #else
// #include <QtGui>
// #include <QIcon>
// #include <QDomDocument>
// #include <QLayout>
// #endif

#if WITH_QT5 || WITH_QT6
#include <QtWidgets>
#endif

class QTabWidget;
class QPushButton;

class hash_entry_t
{
 public:
  QWidget *widget,*label;
  QDomElement elem;
};

class DynLineEdit : public QWidget
{
  Q_OBJECT

public:
  DynLineEdit(QWidget *parent=0);
 ~DynLineEdit();
  QString name;
  QLineEdit *lineEdit;

private:
  QTextEdit *textEdit;
  QLabel *label;
  QFrame *frame;
  QLayout *layout;
  QPushButton *closeButton;

private slots:
  void editSlot();
  void lineEditClose();
};

class DynamicEditor : public QWidget
{
  Q_OBJECT

public:
  DynamicEditor(QWidget *parent = 0);
  ~DynamicEditor();

  QSize minimumSizeHint() const;
  QSize sizeHint() const;

  void setupTabs(QDomDocument *doc, const QString &Section, int ID);

  QTabWidget *tabWidget;
  QLineEdit *nameEdit;
  int tabs;

  QGroupBox *spareBox;
  QScrollArea *spareScroll;

  QPushButton *whatsThisButton;  
  QPushButton *okButton;
  QPushButton *newButton;
  QPushButton *applyButton;
  QPushButton *spareButton;
  QPushButton *discardButton;

  QAction *menuAction;  // action for menu item
  int ID;               // id in propertyarray

  bool touched;

  QHash<QString, hash_entry_t> hash;

  void dumpHash(QDomDocument*, QDomElement*);
  void populateHash(QDomElement*);

signals:
  void dynamicEditorReady(int, int);
  void dynamicEditorSpareButtonClicked(int, int);

private slots:
  void whatsThisButtonClicked();
  void okButtonClicked();
  void newButtonClicked();
  void applyButtonClicked();
  void discardButtonClicked();
  void spareButtonClicked();
  void lSlot(int);
  void comboSlot(QString);
  void textChangedSlot(QString);

private:
  hash_entry_t h;

  QIcon newIcon;
  QIcon addIcon;
  QIcon okIcon;
  QIcon removeIcon;

  QDomElement root;
  QDomElement all_stuff;
  QDomElement element;
  QDomElement name;
  QDomElement section;
  QDomElement param;
};

#endif // DYNAMICEDITOR_H

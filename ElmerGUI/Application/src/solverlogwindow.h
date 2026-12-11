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
 *  ElmerGUI solverLogwindow                                                       *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef SOLVERLOGWINDOW_H
#define SOLVERLOGWINDOW_H

#define SOLVERLOG_HIGHLIGHTING_NONE	0
#define SOLVERLOG_HIGHLIGHTING_LIGHT	1
#define SOLVERLOG_HIGHLIGHTING_DARK	2

#include <QMainWindow>
#include <QSyntaxHighlighter>

#if WITH_QT6
#include <QRegularExpression>
#define REG_EXP_CLASS QRegularExpression
#define OPTION_CASE_INSENSITIVE QRegularExpression::CaseInsensitiveOption
#else 
#define REG_EXP_CLASS QRegExp
#define OPTION_CASE_INSENSITIVE Qt::CaseInsensitive
#endif

class QTextEdit;
class QLineEdit;

class SolverLogHighlighter : public QSyntaxHighlighter
{
    Q_OBJECT

public:
    SolverLogHighlighter(int type, QTextDocument *parent = 0);

protected:
    void highlightBlock(const QString &text);

private:
    struct HighlightingRule
    {
#if WITH_QT6
        QRegularExpression pattern;
#else
        REG_EXP_CLASS pattern;
#endif
        QTextCharFormat format;
    };
    QVector<HighlightingRule> highlightingRules;

#if WITH_QT6
    QRegularExpression commentStartExpression;
    QRegularExpression commentEndExpression;
#else
    REG_EXP_CLASS commentStartExpression;
    REG_EXP_CLASS commentEndExpression;
#endif

    QTextCharFormat blockFormat;
    QTextCharFormat classFormat;
    QTextCharFormat commentFormat;
    QTextCharFormat quotationFormat;
    QTextCharFormat keywordFormat;
    QTextCharFormat simulationTypeFormat;
    QTextCharFormat valueFormat;  
		QTextCharFormat suffixFormat;
};

class SolverLogWindow : public QMainWindow
{
  Q_OBJECT

public:
  SolverLogWindow(QWidget *parent = 0);
  ~SolverLogWindow();

  QSize minimumSizeHint() const;
  QSize sizeHint() const;

  QTextEdit* getTextEdit(void);
  SolverLogHighlighter *highlighter; 
  void setFirstTime(bool);
  void setFound(bool);

private slots:
  void newSlot();
  void openSlot();
  void saveSlot();
  void printSlot();
  void findSlot();
	void fontSlot();
	void highlightingNoneSlot();
	void highlightingLightSlot();
	void highlightingDarkSlot();

private:
  QTextEdit *textEdit;
  bool firstTime;
  bool found;

  QLineEdit *lineEdit;

  QAction *newAct;
  QAction *openAct;
  QAction *saveAct;
  QAction *printAct;
  QAction *exitAct;
  QAction *cutAct;
  QAction *copyAct;
  QAction *pasteAct;
  QAction *findAct;
	QAction *fontAct;
	QAction *highlightingNoneAct;
	QAction *highlightingLightAct;
	QAction *highlightingDarkAct;

  QMenu *fileMenu;
  QMenu *editMenu;
	QMenu *preferenceMenu;
	QMenu *highlightingMenu;

  QToolBar *fileToolBar;
  QToolBar *editToolBar;

  void createActions();
  void createMenus();
  void createToolBars();
  void createStatusBar();
};

#endif

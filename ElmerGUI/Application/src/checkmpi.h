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
 *  ElmerGUI checkmpi                                                        *
 *                                                                           *
 *****************************************************************************
 *                                                                           *
 *  Authors: Mikko Lyly, Juha Ruokolainen and Peter Råback                   *
 *                                                                           *
 *  Original Date: 15 Mar 2008                                               *
 *                                                                           *
 *****************************************************************************/

#ifndef CHECKMPI_H
#define CHECKMPI_H

#ifdef WIN32
#include <windows.h>
#include <psapi.h>
#include <TCHAR.h>
#endif

#define MAX_PROCIDS 1000

class CheckMpi
{
public:
  CheckMpi();
  ~CheckMpi();

  int findSmpd();

private:
 
};

#endif // CHECKMPI_H

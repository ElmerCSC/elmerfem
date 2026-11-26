/*****************************************************************************/
/*
 *  Elmer, A Finite Element Software for Multiphysical Problems
 *
 *  Copyright 1st April 1995 - , CSC - IT Center for Science Ltd., Finland
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 *
 * This library is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with this library (in file ../LGPL-2.1); if not, write
 * to the Free Software Foundation, Inc., 51 Franklin Street,
 * Fifth Floor, Boston, MA  02110-1301  USA
 *
 *****************************************************************************/

/*
 * Disable hwloc's "gl" component before MPI_Init.
 *
 * Elmer does not use hwloc directly, but the MPI runtime does: Open MPI
 * loads the hardware topology with hwloc during MPI_Init. hwloc's "gl"
 * component looks for NVIDIA GPUs by connecting to the X displays :0 to :9
 * (independently of DISPLAY) and querying the NV-CONTROL extension. If an
 * X display socket accepts no connections, for example the on-demand
 * Xwayland sockets of a GNOME session on Ubuntu 26.04, connect() blocks
 * forever and ElmerSolver hangs in MPI_Init without printing anything.
 * This was seen when ElmerSolver runs without mpirun; under mpirun the
 * processes get the topology from the launcher.
 *
 * Elmer has no use for the X display information that "gl" adds, and the
 * other GPU components (pci, opencl, levelzero, ...) stay enabled. So set
 * HWLOC_COMPONENTS=-gl here, before the first topology load. The same can
 * be done outside Elmer by setting the variable in the environment.
 *
 * An explicitly set HWLOC_COMPONENTS is never overridden, so users keep
 * full control, for example HWLOC_COMPONENTS=gl to enable the component.
 *
 * Called from Fortran (ParCommInit) on the main thread before MPI_Init,
 * when no other threads exist, so no locking is needed. Idempotent.
 */

#ifndef _WIN32

#include <stdlib.h>

void elmer_neutralize_hwloc_gl(void)
{
  static int done = 0;
  if (done) return;
  done = 1;

  /* Respect an explicit user configuration of hwloc. */
  if (getenv("HWLOC_COMPONENTS")) return;

  setenv("HWLOC_COMPONENTS", "-gl", 0);
}

#else /* _WIN32 */

/* hwloc's "gl" component needs X11, so it does not exist on Windows and
 * there is nothing to disable. Keep the symbol so Fortran callers need no
 * platform conditionals. */
void elmer_neutralize_hwloc_gl(void)
{
}

#endif /* _WIN32 */

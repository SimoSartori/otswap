# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2026 Simone Sartori
#
# This program is free software; you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the Free
# Software Foundation; either version 2 of the License, or (at your option)
# any later version.

# Stand-in for the CMake package of meshsearch's Python wheel: a library
# target built in the consuming project, not an imported one, with its alias.
if (NOT TARGET meshsearch_standin)
  add_library(meshsearch_standin STATIC ${CMAKE_CURRENT_LIST_DIR}/empty.cpp)
  add_library(meshsearch::meshsearch ALIAS meshsearch_standin)
endif()

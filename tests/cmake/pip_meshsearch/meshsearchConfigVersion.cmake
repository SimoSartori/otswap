# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2026 Simone Sartori
#
# This program is free software; you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the Free
# Software Foundation; either version 2 of the License, or (at your option)
# any later version.

# Stand-in for the version file of the CMake package in meshsearch's Python
# wheel: version 1.0.0, compatible within the same major version.
set(PACKAGE_VERSION "1.0.0")
if (PACKAGE_FIND_VERSION_MAJOR EQUAL 1 AND NOT PACKAGE_VERSION VERSION_LESS PACKAGE_FIND_VERSION)
  set(PACKAGE_VERSION_COMPATIBLE TRUE)
else()
  set(PACKAGE_VERSION_COMPATIBLE FALSE)
endif()

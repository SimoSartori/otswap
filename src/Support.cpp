// SPDX-License-Identifier: GPL-2.0-or-later
/********************************************************************
 * Copyright (C) 2026 by Simone Sartori, simone.sartori@inaf.it     *
 *                                                                  *
 * This program is free software; you can redistribute it and/or    *
 * modify it under the terms of the GNU General Public License as   *
 * published by the Free Software Foundation; either version 2 of   *
 * the License, or (at your option) any later version.              *
 *                                                                  *
 * This program is distributed in the hope that it will be useful,  *
 * but WITHOUT ANY WARRANTY; without even the implied warranty of   *
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the    *
 * GNU General Public License for more details.                     *
 *                                                                  *
 * You should have received a copy of the GNU General Public        *
 * License along with this program; if not, write to the Free       *
 * Software Foundation, Inc., 51 Franklin Street, Fifth Floor,      *
 * Boston, MA 02110-1301 USA.                                       *
 ********************************************************************/

/**
 *  @file src/Support.cpp
 *
 *  @brief Random numbers, input validation and coordinate conversion.
 *
 *  @author Simone Sartori <simone.sartori@inaf.it>
 */

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <exception>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include <meshsearch/MeshGrid.h>

#include "otswap/Random.h"

#include "detmath.h"
#include "internal.h"

namespace {

  std::uint64_t splitmix64 (std::uint64_t x)
  {
    x += 0x9e3779b97f4a7c15ull;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
    return x ^ (x >> 31);
  }

}


// ============================================================================


double otswap::uniformReal (std::mt19937& engine, const double lo, const double hi)
{
  for (const double bound : {lo, hi})
    if (!std::isfinite(bound))
      throw Error("the interval of a uniform draw has a bound of " + std::to_string(bound) +
                  "; both bounds must be finite");

  if (!(lo < hi))
    throw Error("the interval of a uniform draw is [" + std::to_string(lo) + ", " + std::to_string(hi) +
                "); the lower bound must be below the upper one");

  const double width = hi - lo;
  if (!std::isfinite(width))
    throw Error("the interval of a uniform draw is [" + std::to_string(lo) + ", " + std::to_string(hi) +
                "); its width, the upper bound minus the lower, must be finite");

  const std::uint64_t high = (std::uint64_t)(engine() >> 5);
  const std::uint64_t low = (std::uint64_t)(engine() >> 6);
  const double unit = (double)((high << 26) + low) / 9007199254740992.;
  const double value = lo + unit * width;
  return value >= hi ? std::nextafter(hi, lo) : value;
}


// ============================================================================


std::mt19937 otswap::internal::stream (const unsigned seed, const unsigned realization,
                                      const Stream id)
{
  const std::uint64_t inner =
    splitmix64(((std::uint64_t)(std::uint32_t)seed << 32) | (std::uint32_t)realization);
  const std::uint64_t key = splitmix64(inner ^ (std::uint64_t)id);

  std::seed_seq words {(std::uint32_t)key, (std::uint32_t)(key >> 32)};
  return std::mt19937(words);
}


// ============================================================================


std::size_t otswap::internal::check_coordinates (const std::vector<double>& a,
                                                 const std::string& name,
                                                 const bool allowEmpty)
{
  if (a.empty()) {
    if (allowEmpty) return 0;
    throw Error(name + " is empty");
  }

  if (a.size() % 3 != 0)
    throw Error(name + " holds " + std::to_string(a.size()) +
                " entries, which is not a multiple of three");

  for (std::size_t i = 0; i < a.size(); ++i)
    if (!std::isfinite(a[i]))
      throw Error(name + " holds a non-finite value at entry " +
                  std::to_string(i) + " (object " + std::to_string(i/3) +
                  ", component " + std::to_string(i%3) + "), each from 0");

  return a.size() / 3;
}


// ============================================================================


std::size_t otswap::internal::check_sky (const std::vector<double>& sky,
                                         const std::string& name,
                                         const bool allowEmpty)
{
  constexpr double kPi = 3.14159265358979323846;

  const std::size_t nObjects = check_coordinates(sky, name, allowEmpty);

  for (std::size_t i = 0; i < nObjects; ++i)
    if (!(std::fabs(sky[3*i+1]) <= kPi/2.))
      throw Error(name + " holds a declination of " + std::to_string(sky[3*i+1]) + " at object " +
                  std::to_string(i) + " (from 0), outside [-pi/2, pi/2]");

  return nObjects;
}


// ============================================================================


void otswap::internal::check_flags (const Result& result)
{
  auto check = [&result] (const std::vector<std::uint8_t>& flags, const std::string& name) {
    if (!flags.empty() && flags.size() != result.nObjects)
      throw Error("the result is malformed: " + name + " holds " + std::to_string(flags.size()) +
                  " entries for " + std::to_string(result.nObjects) + " objects");
  };
  check(result.outsideRedshiftCut, "outsideRedshiftCut");
  check(result.outsideDistanceCut, "outsideDistanceCut");
  check(result.outsideMask, "outsideMask");
  check(result.outsideBox, "outsideBox");

  auto check3 = [&result] (const std::vector<double>& rows, const std::string& name) {
    if (!rows.empty() && rows.size() != 3 * result.nObjects)
      throw Error("the result is malformed: " + name + " holds " + std::to_string(rows.size()) +
                  " entries for " + std::to_string(result.nObjects) + " objects");
  };
  check3(result.tracers, "tracers");
  check3(result.tracersSky, "tracersSky");
  check3(result.lagrangian, "lagrangian");
  check3(result.lagrangianSky, "lagrangianSky");
  if (!result.lagrangianDistance.empty() && result.lagrangianDistance.size() != result.nObjects)
    throw Error("the result is malformed: lagrangianDistance holds " +
                std::to_string(result.lagrangianDistance.size()) + " entries for " +
                std::to_string(result.nObjects) + " objects");

  if (result.periodic) {
    if (result.geometry != Geometry::Box)
      throw Error("the result is malformed: it is periodic but its geometry is not Box");
    if (!result.box)
      throw Error("the result is malformed: it is periodic but has no box");
    check_box(*result.box);
  }
}


// ============================================================================


const char* otswap::internal::geometry_name (const Geometry g)
{
  switch (g) {
    case Geometry::Box: return "box";
    case Geometry::LightconeSky: return "lightcone_sky";
    case Geometry::LightconeCartesian: return "lightcone_cartesian";
  }
  return "box";
}


// ============================================================================


void otswap::internal::check_ids (const std::vector<std::int64_t>& ids, const std::size_t nObjects)
{
  if (ids.empty()) return;
  if (ids.size() != nObjects)
    throw Error("ids holds " + std::to_string(ids.size()) + " entries for " + std::to_string(nObjects) +
                " objects; give one per object, or none");

  std::vector<std::pair<std::int64_t, std::size_t>> sorted(ids.size());
  for (std::size_t i = 0; i < ids.size(); ++i) sorted[i] = {ids[i], i};
  std::sort(sorted.begin(), sorted.end());
  std::size_t start = 0, first = 0, second = ids.size();
  for (std::size_t k = 1; k < sorted.size(); ++k) {
    if (sorted[k].first != sorted[k-1].first) start = k;
    else if (k == start + 1 && sorted[k].second < second) {
      first = sorted[start].second;
      second = sorted[k].second;
    }
  }
  if (second < ids.size())
    throw Error("ids holds " + std::to_string(ids[first]) + " twice, at entries " + std::to_string(first) +
                " and " + std::to_string(second) + "; each object needs its own ID");
}


// ============================================================================


otswap::BoxLimits otswap::internal::bounding_box (const std::vector<double>& positions)
{
  const std::size_t n = positions.size() / 3;

  BoxLimits box;
  for (int k = 0; k < 3; ++k) {
    double lo = positions[(std::size_t)k], hi = lo;
    for (std::size_t i = 1; i < n; ++i) {
      lo = std::min(lo, positions[3*i+k]);
      hi = std::max(hi, positions[3*i+k]);
    }
    box.lower[(std::size_t)k] = lo;
    box.upper[(std::size_t)k] = hi;
  }

  return box;
}


// ============================================================================


unsigned otswap::internal::check_config (const Config& config)
{
  if (config.nRealizations == 0)
    throw Error("the number of realizations is 0; it must be at least 1");

  if (!std::isfinite(config.convergence) || config.convergence <= 0. || config.convergence >= 1.)
    throw Error("the convergence threshold is " + std::to_string(config.convergence) +
                "; it must lie strictly between 0 and 1");

  if (!std::isfinite(config.cellSize) || config.cellSize <= 0.)
    throw Error("the grid cell size is " + std::to_string(config.cellSize) +
                " mean particle separations; it must be positive");

  if (config.seed != 0) return config.seed;

  std::random_device rd;
  unsigned drawn = rd();
  while (drawn == 0) drawn = rd();
  return drawn;
}


// ============================================================================


void otswap::internal::check_random_supply (const std::size_t nRandoms,
                                            const std::size_t nObjects,
                                            const unsigned nRealizations)
{
  const std::size_t needed = (std::size_t)nRealizations * nObjects;
  if (nRandoms >= needed) return;

  const double ratio = nObjects > 0 ? (double)nRandoms / (double)nObjects : 0.;
  throw Error("the randoms are not dense enough: " + std::to_string(nRandoms) +
              " randoms for " + std::to_string(nObjects) + " tracers is a ratio of " +
              std::to_string(ratio) + ", below the " + std::to_string(nRealizations) +
              " realizations requested; " + std::to_string(needed) + " randoms are needed");
}


// ============================================================================


void otswap::internal::rethrow (const std::exception_ptr failure, const char* file,
                                const char* function, const int line)
{
  try {
    std::rethrow_exception(failure);
  }
  catch (const meshsearch::Error& e) {
    std::throw_with_nested(Error(std::string("meshsearch: ") + e.what(), file, function, line));
  }
}


// ============================================================================


meshsearch::MeshGrid otswap::internal::mesh_grid (const std::vector<double>& X,
                                                  const std::vector<double>& Y,
                                                  const std::vector<double>& Z,
                                                  const double cellsize,
                                                  const std::array<std::array<double,2>,3>& limits,
                                                  const bool periodic,
                                                  const char* file, const char* function,
                                                  const int line)
{
  try {
    meshsearch::MeshGrid::Options options;
    options.limits = limits;
    options.periodic = {periodic, periodic, periodic};
    return meshsearch::MeshGrid(X, Y, Z, cellsize, options);
  }
  catch (...) {
    rethrow(std::current_exception(), file, function, line);
  }
}


// ============================================================================


void otswap::internal::to_cartesian (const double ra, const double dec, const double distance,
                                     double& x, double& y, double& z)
{
  x = distance * det_cos(dec) * det_cos(ra);
  y = distance * det_cos(dec) * det_sin(ra);
  z = distance * det_sin(dec);
}


// ============================================================================


void otswap::internal::to_sky (const double x, const double y, const double z,
                               double& ra, double& dec, double& distance)
{
  distance = std::sqrt(x*x + y*y + z*z);

  if (distance == 0.) {
    ra = 0.;
    dec = 0.;
    return;
  }

  ra = normalize_ra(det_atan2(y, x));
  dec = det_asin(std::max(-1., std::min(1., z/distance)));
}


// ============================================================================


double otswap::internal::normalize_ra (const double ra)
{
  constexpr double twopi = 2. * 3.14159265358979323846;
  double normalized = std::fmod(ra, twopi);
  if (normalized < 0.) normalized += twopi;
  return normalized;
}


// ============================================================================


double otswap::internal::fold_ra (const double ra)
{
  constexpr double twopi = 2. * 3.14159265358979323846;
  const double normalized = normalize_ra(ra);
  return (normalized == 0. || normalized >= twopi) ? 0. : normalized;
}


// ============================================================================


double otswap::internal::profile_at (const std::vector<double>& x,
                                     const std::vector<double>& y,
                                     const double at)
{
  if (x.size() == 1) return y[0];

  std::size_t i = (std::size_t)(std::lower_bound(x.begin(), x.end(), at) - x.begin());
  if (i == 0) i = 1;
  if (i == x.size()) i = x.size() - 1;
  if (at == x[i]) return y[i];

  const double f = (at - x[i-1]) / (x[i] - x[i-1]);
  return y[i-1] + f * (y[i] - y[i-1]);
}

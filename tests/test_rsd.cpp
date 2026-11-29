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
 *  @file tests/test_rsd.cpp
 *
 *  @brief The redshift-space correction of otswap/RSD.h: each step against
 *  a direct computation, the whole chain in both geometries, the bias
 *  table reader, and the agreement of a Result with its tracers.
 */

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iomanip>
#include <limits>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include <fitsio.h>
#include <meshsearch/MeshGrid.h>

#include "otswap/OT.h"
#include "otswap/Random.h"
#include "internal.h"
#include "check.h"

using namespace otswap;

namespace {

  const double kNaN = std::numeric_limits<double>::quiet_NaN();
  const double kInf = std::numeric_limits<double>::infinity();

  std::string temporary (const std::string& name)
  {
    const char* dir = std::getenv("TMPDIR");
    std::string base = dir != nullptr ? dir : "/tmp";
    if (!base.empty() && base.back() != '/') base += '/';
    return base + "otswap_test_rsd_" + name;
  }

  bool same_bits (const std::vector<double>& a, const std::vector<double>& b)
  {
    return a.size() == b.size() &&
           (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
  }

  bool close (const double a, const double b, const double relative)
  {
    return std::fabs(a - b) <= relative * std::max(1., std::max(std::fabs(a), std::fabs(b)));
  }

  std::vector<double> uniform_points (const std::size_t n, const double size, std::mt19937& rng)
  {
    std::vector<double> p(3 * n);
    for (double& v : p) v = uniformReal(rng, 0., size);
    return p;
  }

  // The average written out over every pair, with the system exp.
  std::vector<double> direct_average (const std::vector<double>& p, const std::vector<double>& v,
                                      const std::vector<unsigned>& r, const double sigma,
                                      const bool weighted, std::vector<unsigned>& nn,
                                      std::vector<unsigned>& nr)
  {
    const std::size_t n = v.size();
    std::vector<double> out(n, kNaN);
    nn.assign(n, 0);
    nr.assign(n, 0);
    const double cutoff2 = (3. * sigma) * (3. * sigma);
    for (std::size_t i = 0; i < n; ++i) {
      double sum = 0., norm = 0.;
      for (std::size_t j = 0; j < n; ++j) {
        if (r[j] == 0) continue;
        const double dx = p[3*j] - p[3*i], dy = p[3*j+1] - p[3*i+1], dz = p[3*j+2] - p[3*i+2];
        const double d2 = dx*dx + dy*dy + dz*dz;
        if (d2 > cutoff2) continue;
        const double w = (weighted ? (double)r[j] : 1.) * std::exp(-d2 / (2. * sigma * sigma));
        sum += w * v[j];
        norm += w;
        ++nn[i];
        nr[i] += r[j];
      }
      if (nn[i] > 0) out[i] = sum / norm;
    }
    return out;
  }

  // A Result for N tracers holding only what the correction reads: the
  // geometry, the tracers, the mean displacements and the valid
  // realizations.
  Result box_with (const std::vector<double>& mean, const std::vector<unsigned>& valid,
                   const std::vector<double>& tracers)
  {
    Result r;
    r.nObjects = valid.size();
    r.nRealizations = 1;
    r.meanDisplacement = mean;
    r.validRealizations = valid;
    r.tracers = tracers;
    return r;
  }

  // The same for a lightcone, the tracers at sky converted with table.
  Result lightcone_with (const std::vector<double>& mean, const std::vector<unsigned>& valid,
                         const std::vector<double>& sky, const DistanceTable& table)
  {
    Result r = box_with(mean, valid, toCartesian(sky, table));
    r.geometry = Geometry::LightconeSky;
    r.tracersSky = sky;
    return r;
  }

  // The tracers a correction left uncorrected, in increasing order.
  std::vector<std::size_t> uncorrected_of (const RealSpaceCatalog& c)
  {
    std::vector<std::size_t> out;
    for (std::size_t i = 0; i < c.nObjects; ++i)
      if (c.status[i] == CorrectionStatus::NoValidNeighbour || c.status[i] == CorrectionStatus::LeftOut)
        out.push_back(i);
    return out;
  }

  // Comoving distance 3000 z Mpc/h on [0, zMax], constant growth rate f.
  DistanceTable linear_table (const double zMax, const double f)
  {
    std::vector<double> z, d, g;
    for (int k = 0; k <= 1000; ++k) {
      z.push_back(zMax * k / 1000.);
      d.push_back(3000. * zMax * k / 1000.);
      g.push_back(f);
    }
    return DistanceTable(z, d, g);
  }

  std::string captured_clog (const std::function<void()>& f)
  {
    std::ostringstream text;
    std::streambuf* old = std::clog.rdbuf(text.rdbuf());
    try {
      f();
    }
    catch (...) {
      std::clog.rdbuf(old);
      throw;
    }
    std::clog.rdbuf(old);
    return text.str();
  }

  std::size_t lines (const std::string& s)
  {
    std::size_t n = 0;
    for (const char c : s) if (c == '\n') ++n;
    return n;
  }

  class Flushes : public std::stringbuf {
  public:

    std::vector<std::string> chunks;

    std::string text () const
    {
      std::string all;
      for (const std::string& c : chunks) all += c;
      return all + str();
    }

    bool one_line_each () const
    {
      if (!str().empty()) return false;
      for (const std::string& c : chunks)
        if (lines(c) != 1 || c.back() != '\n') return false;
      return true;
    }

  protected:

    int sync () override
    {
      chunks.push_back(str());
      str("");
      return 0;
    }
  };

  void write_text (const std::string& file, const std::string& text)
  {
    std::ofstream out(file);
    out << text;
  }

  // A full-sky Healpix mask of NSIDE 16, every pixel observed, in the
  // layout Mask reads: one vector column of 1024 floats per row in HDU 2.
  void write_full_mask (const std::string& file)
  {
    std::remove(file.c_str());
    std::vector<float> pixels(12 * 16 * 16, 1.f);
    fitsfile* fptr = nullptr;
    int status = 0;
    const std::string create = "!" + file;
    fits_create_file(&fptr, create.c_str(), &status);
    char name[] = "SIGNAL";
    char form[] = "1024E";
    char* ttype[] = {name};
    char* tform[] = {form};
    fits_create_tbl(fptr, BINARY_TBL, 3, 1, ttype, tform, nullptr, nullptr, &status);
    int nside = 16;
    char ordering[] = "RING";
    fits_write_key(fptr, TINT, "NSIDE", &nside, nullptr, &status);
    fits_write_key(fptr, TSTRING, "ORDERING", ordering, nullptr, &status);
    fits_write_col(fptr, TFLOAT, 1, 1, 1, (long)pixels.size(), pixels.data(), &status);
    fits_close_file(fptr, &status);
  }

  // Sky coordinates of n objects in a patch, redshifts uniform in [z0, z1].
  std::vector<double> sky_points (const std::size_t n, const double z0, const double z1,
                                  std::mt19937& rng)
  {
    std::vector<double> sky(3 * n);
    for (std::size_t i = 0; i < n; ++i) {
      sky[3*i]   = uniformReal(rng, 0.2, 0.7);
      sky[3*i+1] = uniformReal(rng, -0.25, 0.25);
      sky[3*i+2] = uniformReal(rng, z0, z1);
    }
    return sky;
  }

  std::vector<std::size_t> inside (const std::vector<double>& sky, const double lo, const double hi)
  {
    std::vector<std::size_t> keep;
    for (std::size_t i = 0; i < sky.size() / 3; ++i)
      if (sky[3*i+2] >= lo && sky[3*i+2] <= hi) keep.push_back(i);
    return keep;
  }

  std::vector<double> rows (const std::vector<double>& a, const std::vector<std::size_t>& keep)
  {
    std::vector<double> out;
    for (const std::size_t i : keep) out.insert(out.end(), a.begin() + 3*i, a.begin() + 3*i + 3);
    return out;
  }

  bool same_double (const double a, const double b)
  {
    return std::memcmp(&a, &b, sizeof a) == 0;
  }

}

int main ()
{
  std::mt19937 rng(20261006);

  group("projection: the radial and the axis component, NaN carried through, bad input refused");
  {
    const std::vector<double> p {3., 4., 0., 0., 0., -2.};
    const std::vector<double> d {1., 2., 3., kNaN, 0., 0.};
    const std::vector<double> radial = radialProjection(d, p);
    check(radial.size() == 2 && radial[0] == (3.*1. + 4.*2. + 0.*3.) / 5., "r.d/|r| for a position");
    check(std::isnan(radial[1]), "NaN for a NaN displacement");

    const std::vector<double> axis = axisProjection(d, 2);
    check(axis[0] == 3. && axis[1] == 0., "the axis component, copied");

    check_throws([&] { radialProjection({1., 1., 1.}, {0., 0., 0.}); }, "a position at the origin raises");
    check_throws([&] { radialProjection({1., 2., 3.}, p); }, "a size mismatch raises");
    check_throws([&] { radialProjection({1., 2., kInf, 0., 0., 0.}, p); }, "an infinite displacement raises");
    check_throws([&] { axisProjection(d, 3); }, "an axis beyond 2 raises");
    check(throws_naming([&] { radialProjection({0., 0., 0., 0., 0., 0.}, {1., 0., 0., 0., 0., 0.}); }, "object 1"),
          "the message names the object at the origin");
  }

  const std::size_t n = 3000;
  const std::vector<double> points = uniform_points(n, 100., rng);
  std::vector<double> values(n);
  std::vector<unsigned> valid(n);
  for (std::size_t i = 0; i < n; ++i) {
    valid[i] = uniformInt(rng, 4);   // a quarter of the objects invalid
    values[i] = valid[i] > 0 ? uniformReal(rng, -5., 5.) : kNaN;
  }

  group("average: equal to the sum over every pair, weighted or not, with the same diagnostics");
  {
    for (const bool weighted : {false, true}) {
      std::vector<unsigned> dn, dr;
      const NeighbourAverage average = neighbourAverage(points, values, valid, 6., weighted);
      const std::vector<double>& got = average.values;
      const std::vector<unsigned>& nn = average.nNeighbours;
      const std::vector<unsigned>& nr = average.nRealizationsAveraged;
      const std::vector<double> expected = direct_average(points, values, valid, 6., weighted, dn, dr);
      std::size_t bad = 0, nans = 0;
      for (std::size_t i = 0; i < n; ++i) {
        if (std::isnan(expected[i])) { if (!std::isnan(got[i])) ++bad; ++nans; continue; }
        if (!close(got[i], expected[i], 1.e-12)) ++bad;
      }
      const std::string mode = weighted ? " (weighted by realizations)" : "";
      check(bad == 0, std::to_string(bad) + " averages differ from the direct sum" + mode);
      check(nn == dn && nr == dr, "the diagnostics are the direct counts" + mode);
      check(nans < n / 10, "few objects are left without a neighbour" + mode);
    }
  }

  group("sigma = 0 returns the input unchanged, with diagnostics 1 and the own count for a valid object");
  {
    std::vector<double> anything = values;
    anything[0] = 123.;          // an invalid object's value is returned as given
    const NeighbourAverage average = neighbourAverage(points, anything, valid, 0., false);
    const std::vector<double>& got = average.values;
    const std::vector<unsigned>& nn = average.nNeighbours;
    const std::vector<unsigned>& nr = average.nRealizationsAveraged;
    check(same_bits(got, anything), "the values come back bit for bit");
    bool diagnostics = true;
    for (std::size_t i = 0; i < n; ++i)
      diagnostics = diagnostics && nn[i] == (valid[i] > 0 ? 1u : 0u) && nr[i] == valid[i];
    check(diagnostics, "and the diagnostics count the object itself");
  }

  group("a negative or NaN sigma raises, with a message that names no argument");
  {
    throws_with([&] { neighbourAverage(points, values, valid, -1.); },
                "the smoothing width is -1.000000 in coordinate units; it must be finite and non-negative",
                "a negative sigma raises");
    throws_with([&] { neighbourAverage(points, values, valid, kNaN); },
                "the smoothing width is nan in coordinate units; it must be finite and non-negative",
                "and a NaN one");
  }

  group("an invalid object receives the average of its valid neighbours; NaN only without any");
  {
    // Three valid objects around the origin, an invalid one among them and
    // an invalid one 100 away; they span a volume, as the grid needs.
    const std::vector<double> p {0., 0., 0.,  1., 0., 0.3,  0., 1., -0.2,  0.5, 0.5, 0.1,  100., 0., 5.};
    const std::vector<double> v {1., 2., 3., kNaN, kNaN};
    const std::vector<unsigned> r {1, 1, 1, 0, 0};
    std::vector<unsigned> dn, dr;
    const NeighbourAverage average = neighbourAverage(p, v, r, 2., false);
    const std::vector<double>& got = average.values;
    const std::vector<unsigned>& nn = average.nNeighbours;
    const std::vector<unsigned>& nr = average.nRealizationsAveraged;
    const std::vector<double> expected = direct_average(p, v, r, 2., false, dn, dr);
    check(close(got[3], expected[3], 1.e-14) && nn[3] == 3, "the invalid object amid valid ones is averaged");
    check(std::isnan(got[4]) && nn[4] == 0 && nr[4] == 0, "the isolated one receives NaN");
    check(got[0] != 1. && nn[0] == 3, "a valid object is averaged with its neighbours too");
  }

  group("normalisation: a constant comes back unchanged everywhere, at the edges of the catalogue too");
  {
    const std::vector<double> constant(n, 0.7);
    std::vector<unsigned> all(n, 2);
    const std::vector<double> got = neighbourAverage(points, constant, all, 8., true).values;
    double worst = 0.;
    for (const double g : got) worst = std::max(worst, std::fabs(g - 0.7));
    check(worst < 1.e-14, "the largest deviation from the constant is " + std::to_string(worst));
  }

  group("the average does not depend on the internal cell within rounding, and its counts not at all");
  {
    const double cell = internal::neighbour_cell(points);
    check(cell > 0. && std::isfinite(cell), "the cell is positive");
    std::vector<unsigned> nn0, nr0;
    const std::vector<double> reference =
      internal::neighbour_average(points, values, valid, 6., false, cell, nn0, nr0);
    for (const double factor : {0.3, 0.5, 2., 5.}) {
      std::vector<unsigned> nn, nr;
      const std::vector<double> got =
        internal::neighbour_average(points, values, valid, 6., false, cell * factor, nn, nr);
      std::size_t bad = 0;
      for (std::size_t i = 0; i < n; ++i)
        if (!(std::isnan(got[i]) && std::isnan(reference[i])) && !close(got[i], reference[i], 1.e-13)) ++bad;
      check(bad == 0 && nn == nn0 && nr == nr0,
            "a cell " + std::to_string(factor) + " times as large changes nothing beyond rounding");
    }
  }

#ifdef _OPENMP
  group("the average is the same bit for bit with 1 and with 4 threads");
  {
    const int before = omp_get_max_threads();
    omp_set_num_threads(1);
    const std::vector<double> one = neighbourAverage(points, values, valid, 6., true).values;
    omp_set_num_threads(4);
    const std::vector<double> four = neighbourAverage(points, values, valid, 6., true).values;
    omp_set_num_threads(before);
    check(same_bits(one, four), "1 and 4 threads agree");
  }
#endif

  group("the internal cell is 4 (V/N)^(1/3); positions spanning no volume are refused by the grid, "
        "as an Error with meshsearch's nested in it");
  {
    const double cell = internal::neighbour_cell(points);
    double lo[3], hi[3];
    for (int k = 0; k < 3; ++k) { lo[k] = hi[k] = points[(std::size_t)k]; }
    for (std::size_t i = 0; i < n; ++i)
      for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], points[3*i+k]); hi[k] = std::max(hi[k], points[3*i+k]); }
    const double volume = (hi[0] - lo[0]) * (hi[1] - lo[1]) * (hi[2] - lo[2]);
    check(close(cell, 4. * std::cbrt(volume / (double)n), 1.e-15), "the cell of a catalogue filling its box");

    std::vector<double> plane = uniform_points(400, 50., rng), line = uniform_points(400, 50., rng);
    for (std::size_t i = 0; i < 400; ++i) { plane[3*i+2] = 7.; line[3*i+1] = 0.; line[3*i+2] = 0.; }
    const std::vector<double> single {1., 2., 3.};
    const std::vector<double> same {2., 2., 2.,  2., 2., 2.,  2., 2., 2.};
    for (const auto& c : {std::make_pair(std::string("a single object"), single),
                          std::make_pair(std::string("a plane"), plane),
                          std::make_pair(std::string("a line"), line),
                          std::make_pair(std::string("coincident objects"), same)}) {
      const std::size_t m = c.second.size() / 3;
      const std::vector<double> v(m, 1.);
      const std::vector<unsigned> r(m, 1);
      check(internal::neighbour_cell(c.second) == 0., c.first + ": the cell is 0");
      check_nested<meshsearch::Error>([&] { neighbourAverage(c.second, v, r, 3.); }, "meshsearch: ",
                                      c.first + ": the grid refuses it, before any parallel region");
      check(neighbourAverage(c.second, v, r, 0.).values == v, c.first + ": with sigma = 0 there is no grid, and no error");
    }
  }

  group("factor: b(z) interpolated between nodes, extrapolated from the end segments, f/(b + 3f/5)");
  {
    const DistanceTable table = linear_table(3., 0.8);
    const std::vector<double> zb {0.5, 1., 2.}, b {1., 1.5, 3.5};
    const std::vector<double> z {0.75, 1., 1.5, 2.5, 0.25};
    const double bz[] = {1.25, 1.5, 2.5, 4.5, 0.75};
    std::size_t extrapolated = 99;
    const std::vector<double> got = rsdFactor(z, table, BiasTable{zb, b}, &extrapolated);
    bool ok = true;
    for (std::size_t i = 0; i < z.size(); ++i)
      ok = ok && close(got[i], 0.8 / (bz[i] + 3. * 0.8 / 5.), 1.e-14);
    check(ok, "the factor at nodes, between them and beyond both ends");
    check(extrapolated == 2, "the two redshifts beyond the table are counted");

    check(captured_clog([&] { rsdFactor(z, table, BiasTable{zb, b}); }).empty(),
          "nothing is written, extrapolation or not");
    std::size_t inside = 99;
    rsdFactor({0.6, 1.9}, table, BiasTable{zb, b}, &inside);
    check(inside == 0, "and the count is 0 when every redshift is inside the table");

    check(throws_naming([&] { rsdFactor({1.5, 0.1}, table, BiasTable{{1., 2.}, {0.2, 1.2}}); }, "object 1"),
          "an extrapolated bias that is not positive raises, naming the object");
    check_throws([&] { rsdFactor(z, table, BiasTable{{1.}, {1.}}); }, "a single node raises");
    check_throws([&] { rsdFactor(z, table, BiasTable{{1., 2.}, {1.}}); }, "unequal lengths raise");
    check_throws([&] { rsdFactor(z, table, BiasTable{{1., 1.}, {1., 2.}}); }, "redshifts that do not increase raise");
    check_throws([&] { rsdFactor(z, table, BiasTable{{1., 2.}, {1., 0.}}); }, "a bias of 0 raises");
    check_throws([&] { rsdFactor(z, table, BiasTable{{1., kNaN}, {1., 2.}}); }, "a NaN node raises");
    check(throws_naming([&] { rsdFactor({1., 3.5}, table, BiasTable{zb, b}); }, "object 1"),
          "a redshift outside the distance table raises, naming the object");
    check_throws([&] { rsdFactor({kNaN}, table, BiasTable{zb, b}); }, "a NaN redshift raises");
    const DistanceTable noGrowth({0., 1.}, {0., 3000.});
    check_throws([&] { rsdFactor({0.5}, noGrowth, BiasTable{zb, b}); }, "a table without growth rate raises");

    check(close(rsdFactorBox(1., table, 2.), 0.8 / (2. + 0.48), 1.e-15), "the box factor");
    check_throws([&] { rsdFactorBox(1., table, 0.); }, "a box bias of 0 raises");
    check_throws([&] { rsdFactorBox(kNaN, table, 1.); }, "a NaN box redshift raises");
    check_throws([&] { rsdFactorBox(1., noGrowth, 1.); }, "a box table without growth rate raises");
  }

  group("shift: radial moves the distance by the shift, the axis moves one coordinate; NaN carried");
  {
    const std::vector<double> p {3., 4., 12.,  1., 1., 1.};
    const std::vector<double> radial = shiftRadially(p, {2., kNaN});
    const double r = std::sqrt(radial[0]*radial[0] + radial[1]*radial[1] + radial[2]*radial[2]);
    check(close(r, 15., 1.e-15) && close(radial[0] / radial[2], 3. / 12., 1.e-15),
          "a positive shift moves outwards, along the line of sight");
    check(std::isnan(radial[3]) && std::isnan(radial[4]) && std::isnan(radial[5]), "a NaN shift gives a NaN row");

    const std::vector<double> axis = shiftAlongAxis(p, {2., -1.}, 1);
    check(axis[0] == 3. && axis[1] == 6. && axis[2] == 12. && axis[4] == 0., "the axis coordinate alone moves");
    check_throws([&] { shiftRadially(p, {kInf, 0.}); }, "an infinite shift raises");
    check_throws([&] { shiftRadially(p, {1.}); }, "a size mismatch raises");
    check_throws([&] { shiftRadially({0., 0., 0.}, {1.}); }, "a position at the origin raises");
  }

  group("sign: a tracer whose displacement points away from the observer moves away");
  {
    const DistanceTable table = linear_table(1.5, 0.8);
    const std::vector<double> sky {0.3, 0.2, 0.5};
    double x, y, z;
    internal::to_cartesian(0.3, 0.2, 1., x, y, z);
    const Result r = lightcone_with({5. * x, 5. * y, 5. * z}, {1}, sky, table);
    const RealSpaceCatalog c = realSpaceLightcone(r, table, BiasTable{{0., 1.5}, {1.5, 1.5}}, 0.);
    check(c.sky[2] > 0.5, "the lightcone redshift grows");
    check(close(c.sky[2], 0.5 + 5. * 0.8 / (1.5 + 0.48) / 3000., 1.e-12),
          "by the factor times the displacement, in distance");
    const double moved = std::sqrt(c.cartesian[0]*c.cartesian[0] + c.cartesian[1]*c.cartesian[1] +
                                   c.cartesian[2]*c.cartesian[2]);
    check(close(moved, 1500. + c.shift[0], 1.e-14) && close(c.shift[0], 5. * 0.8 / (1.5 + 0.48), 1.e-12) &&
          c.status[0] == CorrectionStatus::Corrected,
          "the Cartesian position moves by the shift along the line of sight");

    const Result box = box_with({0., 0., -2.}, {1}, {10., 10., 10.});
    const RealSpaceCatalog cb = realSpaceBox(box, 2, 0.5, table, 1.5, 0.);
    check(cb.cartesian[2] < 10. && cb.cartesian[0] == 10. && cb.sky.empty(),
          "the box coordinate follows the displacement's sign; no sky in a box");
  }

  group("geometry: both lightcone geometries are corrected and carried to the catalogue, a box is refused by "
        "realSpaceLightcone, both lightcones by realSpaceBox");
  {
    const DistanceTable table = linear_table(1.5, 0.8);
    const std::vector<double> sky {0.3, 0.2, 0.5};
    double x, y, z;
    internal::to_cartesian(0.3, 0.2, 1., x, y, z);
    const BiasTable bias {{0., 1.5}, {1.5, 1.5}};
    const Result sk = lightcone_with({5. * x, 5. * y, 5. * z}, {1}, sky, table);
    Result cart = sk;
    cart.geometry = Geometry::LightconeCartesian;
    const RealSpaceCatalog a = realSpaceLightcone(sk, table, bias, 0.);
    const RealSpaceCatalog b = realSpaceLightcone(cart, table, bias, 0.);
    check(a.geometry == Geometry::LightconeSky && b.geometry == Geometry::LightconeCartesian &&
          same_bits(a.sky, b.sky) && same_bits(a.cartesian, b.cartesian),
          "the catalogue takes the geometry of the result, and the correction is the same");
    const Result box = box_with({0., 0., -2.}, {1}, {10., 10., 10.});
    check_throws([&] { realSpaceLightcone(box, table, bias, 0.); }, "realSpaceLightcone refuses a box");
    check_throws([&] { realSpaceBox(sk, 2, 0.5, table, 1.5, 0.); }, "realSpaceBox refuses a sky lightcone");
    check_throws([&] { realSpaceBox(cart, 2, 0.5, table, 1.5, 0.); }, "realSpaceBox refuses a Cartesian lightcone");
  }

  group("box and lightcone agree on an equivalent setup: a small patch far along the x axis");
  {
    const DistanceTable table = linear_table(1.5, 0.8);
    const std::size_t m = 600;
    std::vector<double> cart(3 * m), sky(3 * m), mean(3 * m);
    for (std::size_t i = 0; i < m; ++i) {
      const double x = 2000. + uniformReal(rng, 0., 40.);
      const double y = uniformReal(rng, -20., 20.), z = uniformReal(rng, -20., 20.);
      double ra, dec, d;
      internal::to_sky(x, y, z, ra, dec, d);
      sky[3*i] = ra; sky[3*i+1] = dec; sky[3*i+2] = d / 3000.;
      internal::to_cartesian(ra, dec, table.distanceAt(d / 3000.), cart[3*i], cart[3*i+1], cart[3*i+2]);
      for (int k = 0; k < 3; ++k) mean[3*i+k] = uniformReal(rng, -2., 2.);
    }
    const Result rl = lightcone_with(mean, std::vector<unsigned>(m, 1), sky, table);
    const Result rb = box_with(mean, std::vector<unsigned>(m, 1), cart);
    check(same_bits(rl.tracers, cart), "the two setups have the same tracers");
    const RealSpaceCatalog light = realSpaceLightcone(rl, table, BiasTable{{0., 1.5}, {1.5, 1.5}}, 8.);
    const RealSpaceCatalog box = realSpaceBox(rb, 0, 0.7, table, 1.5, 8.);
    double worst = 0.;
    for (std::size_t i = 0; i < m; ++i) {
      const double radial = table.distanceAt(light.sky[3*i+2]) - table.distanceAt(sky[3*i+2]);
      const double along = box.cartesian[3*i] - cart[3*i];
      worst = std::max(worst, std::fabs(radial - along));
    }
    check(worst < 0.03, "the radial and the x shifts differ by at most " + std::to_string(worst) +
                        " Mpc/h, for shifts of order 1");
    check(light.nNeighbours == box.nNeighbours, "with the same neighbours");
  }

  group("realSpaceBox leaves out the tracers outside the box limits: status LeftOut, not moved, never a "
        "neighbour");
  {
    const DistanceTable table = linear_table(1.5, 0.8);
    std::mt19937 rng(515);
    const std::size_t m = 600;
    std::vector<double> cart(3 * m);
    for (double& v : cart) v = uniformReal(rng, 0., 100.);
    BoxLimits limits;
    limits.lower = {0., 0., 0.};
    limits.upper = {60., 100., 100.};
    Config quietBox;
    quietBox.nRealizations = 1;
    quietBox.seed = 9;
    quietBox.verbosity = Verbosity::Silent;
    const Result r = reconstructBox(cart, {}, quietBox, limits);
    CorrectionConfig quiet;
    quiet.verbosity = Verbosity::Silent;
    const RealSpaceCatalog c = realSpaceBox(r, 2, 0.5, table, 1.5, 10., quiet);
    bool leftOut = true, corrected = true;
    std::size_t nLeftOut = 0;
    for (std::size_t i = 0; i < m; ++i) {
      if (r.outsideBox[i]) {
        ++nLeftOut;
        leftOut = leftOut && c.status[i] == CorrectionStatus::LeftOut && c.nNeighbours[i] == 0 &&
                  std::isnan(c.cartesian[3*i+2]);
      }
      else corrected = corrected && c.status[i] != CorrectionStatus::LeftOut && c.nNeighbours[i] > 0 &&
                       std::isfinite(c.cartesian[3*i+2]);
    }
    check(nLeftOut > 0 && leftOut, "the tracers outside: LeftOut, not moved, diagnostics 0");
    check(corrected, "the tracers inside are corrected");
    Result notLeftOut = r;
    std::size_t anOutside = 0;
    while (!r.outsideBox[anOutside]) ++anOutside;
    notLeftOut.validRealizations[anOutside] = 1;
    check(throws_naming([&] { realSpaceBox(notLeftOut, 2, 0.5, table, 1.5, 10., quiet); },
                        "outside the redshift or distance cut, the mask or the box limits"),
          "a tracer outside the box with valid realizations is malformed");
  }

  group("the whole chain: right ascension folded and declination kept, uncorrected only without valid "
        "neighbours, the status of each tracer");
  {
    const DistanceTable table = linear_table(1.5, 0.8);
    const double twoPi = 2. * 3.14159265358979323846;
    std::vector<double> sky {0.1, 0.1, 0.5,  0.1001, 0.1, 0.5,  0.1 + twoPi, 0.1001, 0.5,  1.0, -0.3, 0.6};
    const BiasTable flat {{0., 1.5}, {1.5, 1.5}};
    const Result r = lightcone_with({1., 1., 1.,  kNaN, kNaN, kNaN,  2., 0., 0.,  kNaN, kNaN, kNaN},
                                    {2, 0, 1, 0}, sky, table);
    const RealSpaceCatalog c = realSpaceLightcone(r, table, flat, 10.);
    check(c.nObjects == 4 && c.sky[0] == 0.1 && c.sky[1] == 0.1 && c.sky[4] == 0.1 &&
          c.sky[6] == internal::normalize_ra(0.1 + twoPi) && c.sky[6] < twoPi,
          "the angles are the input ones, the right ascension folded into [0, 2 pi)");
    check(!std::isnan(c.sky[5]) && c.nNeighbours[1] == 2 && c.nRealizationsAveraged[1] == 3,
          "the invalid tracer amid valid ones is corrected with their average");
    check(uncorrected_of(c) == std::vector<std::size_t>{3} && std::isnan(c.sky[9]) &&
          std::isnan(c.sky[11]) && std::isnan(c.cartesian[9]) && std::isnan(c.shift[3]),
          "the isolated invalid tracer alone is uncorrected, NaN rows");
    check((c.status == std::vector<CorrectionStatus>{CorrectionStatus::Corrected,
                                                     CorrectionStatus::MovedByNeighbours,
                                                     CorrectionStatus::Corrected,
                                                     CorrectionStatus::NoValidNeighbour}),
          "the status of each tracer");

    const RealSpaceCatalog zero = realSpaceLightcone(r, table, flat, 0.);
    check((uncorrected_of(zero) == std::vector<std::size_t>{1, 3}),
          "with sigma = 0 every invalid tracer is uncorrected");
    throws_with([&] { realSpaceLightcone(r, table, flat, -1.); },
                "the smoothing width is -1.000000 in coordinate units; it must be finite and non-negative",
                "a negative sigma raises");

    Result noSky = r;
    noSky.tracersSky.clear();
    check(throws_naming([&] { realSpaceLightcone(noSky, table, flat, 1.); }, "does not carry its tracers"),
          "a lightcone result without tracersSky raises");
    Result noTracers = r;
    noTracers.tracers.clear();
    check(throws_naming([&] { realSpaceLightcone(noTracers, table, flat, 1.); }, "does not carry its tracers"),
          "and one without tracers");
    Result bad = r;
    bad.meanDisplacement.pop_back();
    check_throws([&] { realSpaceLightcone(bad, table, flat, 1.); }, "a malformed result raises");
    const Result box = box_with({0., 0., 0.,  1., 1., 1.,  2., 2., 2.,  3., 3., 3.}, {1, 1, 1, 1},
                                {1., 1., 1.,  2., 2., 3.,  3., 3., 2.,  4., 5., 4.});
    check(throws_naming([&] { realSpaceLightcone(box, table, flat, 1.); }, "corrects a lightcone result"),
          "realSpaceLightcone refuses a box result");
    check(throws_naming([&] { realSpaceBox(r, 2, 0.5, table, 1.5, 1.); }, "corrects a box result"),
          "and realSpaceBox a lightcone one");
    check_throws([&] { realSpaceBox(box, 3, 0.5, table, 1.5, 1.); }, "a box axis beyond 2 raises");
  }

  group("a corrected distance outside the table raises, naming the object and suggesting a wider table");
  {
    const DistanceTable table = linear_table(0.5, 0.8);
    double x, y, z;
    internal::to_cartesian(0.2, 0.1, 1., x, y, z);
    const std::vector<double> sky {0.5, 0.1, 0.3,  0.2, 0.1, 0.49};
    const Result r = lightcone_with({0., 0., 0.,  400. * x, 400. * y, 400. * z}, {1, 1}, sky, table);
    bool named = false, suggests = false;
    try {
      realSpaceLightcone(r, table, BiasTable{{0., 0.5}, {1.5, 1.5}}, 0.);
    }
    catch (const Error& e) {
      named = std::string(e.what()).find("object 1") != std::string::npos;
      suggests = std::string(e.what()).find("wider redshift range") != std::string::npos;
    }
    check(named && suggests, "beyond the table's end");

    const Result inward = lightcone_with({0., 0., 0.,  -5000. * x, -5000. * y, -5000. * z}, {1, 1}, sky, table);
    check(throws_naming([&] { realSpaceLightcone(inward, table, BiasTable{{0., 0.5}, {1.5, 1.5}}, 0.); },
                        "not positive"),
          "and below zero distance");
  }

  group("a Result agrees with its tracers: Result::tracers is the tracer, within rounding");
  {
    const std::vector<double> tracers = uniform_points(400, 80., rng);
    Config config;
    config.nRealizations = 3;
    config.seed = 7;
    const Result box = reconstructBox(tracers, {}, 80. / std::cbrt(400.), config);

    const DistanceTable table(0.3, 0.7, -1., 0., 0., 1.5, 4000);
    std::vector<double> sky(3 * 600), randomsSky(3 * 2400);
    for (std::size_t i = 0; i < sky.size(); i += 3) {
      sky[i] = uniformReal(rng, 0.2, 0.7);
      sky[i+1] = uniformReal(rng, -0.25, 0.25);
      sky[i+2] = uniformReal(rng, 0.3, 0.6);
    }
    for (std::size_t i = 0; i < randomsSky.size(); i += 3) {
      randomsSky[i] = uniformReal(rng, 0.2, 0.7);
      randomsSky[i+1] = uniformReal(rng, -0.25, 0.25);
      randomsSky[i+2] = uniformReal(rng, 0.3, 0.6);
    }
    const Result light = reconstructLightcone(sky, randomsSky, 800., 1, table, config);
    const std::vector<double> cart = toCartesian(sky, table);

    const std::pair<const Result*, const std::vector<double>*> cases[] = {{&box, &tracers}, {&light, &cart}};
    for (const auto& c : cases) {
      const Result& r = *c.first;
      const std::vector<double>& t = *c.second;
      double worst = r.tracers.size() == t.size() ? 0. : HUGE_VAL;
      for (std::size_t k = 0; k < t.size() && k < r.tracers.size(); ++k)
        worst = std::max(worst, std::fabs(r.tracers[k] - t[k]));
      check(worst <= 1.e-12 * 3000., "every tracer, largest difference " + std::to_string(worst));
    }
  }

  group("an error of the neighbour search reaches the caller of the correction as an Error");
  {
    // Tracers in one plane: the reconstruction runs, but the neighbour grid
    // of the correction cannot be built on them.
    const DistanceTable table = linear_table(1.5, 0.8);
    std::mt19937 own(41);
    Config config;
    config.nRealizations = 1;
    config.seed = 7;

    std::vector<double> plane = uniform_points(400, 80., own);
    for (std::size_t i = 0; i < 400; ++i) plane[3*i+2] = 40.;
    const Result box = reconstructBox(plane, {}, 80. / std::cbrt(400.), config);
    check_nested<meshsearch::Error>([&] { realSpaceBox(box, 2, 0.5, table, 1.5, 10.); }, "meshsearch: ",
                                    "realSpaceBox on a box whose tracers lie in one plane");

    // Every tracer at declination 0 lies in the plane z = 0.
    std::vector<double> sky(3 * 600), randomsSky(3 * 600);
    for (std::size_t i = 0; i < sky.size(); i += 3) {
      sky[i] = uniformReal(own, 0.2, 0.7);
      sky[i+1] = 0.;
      sky[i+2] = uniformReal(own, 0.3, 0.6);
    }
    for (std::size_t i = 0; i < randomsSky.size(); i += 3) {
      randomsSky[i] = uniformReal(own, 0.2, 0.7);
      randomsSky[i+1] = uniformReal(own, -0.25, 0.25);
      randomsSky[i+2] = uniformReal(own, 0.3, 0.6);
    }
    const Result light = reconstructLightcone(sky, randomsSky, 800., 1, table, config);
    check_nested<meshsearch::Error>([&] {
      realSpaceLightcone(light, table, BiasTable{{0., 1.5}, {1.5, 1.5}}, 10.);
    }, "meshsearch: ", "realSpaceLightcone on a lightcone whose tracers lie on the celestial equator");
  }

  group("readBiasTable: ASCII and FITS, and every error");
  {
    const std::string ascii = temporary("bias.txt");
    write_text(ascii, "# z b\n0.1 1.2\n\n0.5 1.6   # text after the last column read\n1.0 2.0\n");
    const BiasTable a = io::readBiasTable(ascii);
    check(a.redshift == std::vector<double>({0.1, 0.5, 1.0}) && a.bias == std::vector<double>({1.2, 1.6, 2.0}),
          "ASCII: columns 0 and 1, comments and blank lines skipped");

    const std::string fits = temporary("bias.fits");
    io::write(fits, {{"REDSHIFT", 'D', "", "", {0.2, 0.4}, {}}, {"BIAS", 'D', "", "", {1.1, 1.3}, {}}});
    const BiasTable f = io::readBiasTable(fits);
    check(f.redshift == std::vector<double>({0.2, 0.4}) && f.bias == std::vector<double>({1.1, 1.3}),
          "FITS: the REDSHIFT and BIAS columns");

    check_throws([] { io::readBiasTable("/nonexistent/otswap/bias.txt"); }, "a missing file raises");

    const std::string wrong = temporary("wrong.fits");
    io::write(wrong, {{"REDSHIFT", 'D', "", "", {0.2, 0.4}, {}}, {"B", 'D', "", "", {1.1, 1.3}, {}}});
    check_throws([&] { io::readBiasTable(wrong); }, "FITS without a BIAS column raises");

    const std::string nonFinite = temporary("nan.fits");
    io::write(nonFinite, {{"REDSHIFT", 'D', "", "", {0.2, kNaN}, {}}, {"BIAS", 'D', "", "", {1.1, 1.3}, {}}});
    check(throws_naming([&] { io::readBiasTable(nonFinite); },
                        "the bias table " + nonFinite + ": the redshift of row 2 (from 1) is not finite"),
          "FITS with a NaN raises, naming its row from 1");
    check(throws_naming([] { rsdFactor({0.3}, DistanceTable(0.3, 0.7, -1., 0., 0., 1., 100),
                                       BiasTable{{0.1, 0.5}, {1.2, -1.}}); },
                        "the bias table: the bias of node 1 (from 0) is -1.000000; it must be finite and positive"),
          "in memory, a node is counted from 0");

    const std::pair<std::string, std::string> cases[] = {
      {"0.1\n0.5 1.6\n", "line 1 (from 1) of " + ascii + " holds 1 field(s), but column index 1 (from 0) was requested"},
      {"0.1 1.2\n", "at least 2"},
      {"0.1 1.2\nnan 1.6\n", "the redshift of line 2 (from 1) is not finite"},
      {"0.5 1.2\n0.5 1.6\n", "the redshift of line 2 (from 1), 0.500000, is not greater"},
      {"0.5 1.2\n0.4 1.6\n", "not greater"},
      {"0.1 1.2\n0.5 0\n", "the bias of line 2 (from 1) is 0.000000"},
      {"0.1 -1\n0.5 1\n", "the bias of line 1 (from 1) is -1.000000"},
      {"0.1 1.2\n0.5 nan\n", "the bias of line 2 (from 1) is nan"},
      {"0.1 1.2\n0.5 inf\n", "the bias of line 2 (from 1) is inf"},
      {"# z b\n\n0.1 1.2\n# c\n0.5 0\n", "the bias table " + ascii + ": the bias of line 5 (from 1) is 0.000000"},
      {"0.1 1.2\n0.5 1,6\n", "line 2 (from 1) of " + ascii + ": field 2 (from 1) is '1,6', which is not a number"},
    };
    for (const auto& c : cases) {
      write_text(ascii, c.first);
      check(throws_naming([&] { io::readBiasTable(ascii); }, c.second),
            std::string("ASCII \"") + c.first + "\" raises with \"" + c.second + "\"");
    }

    for (const std::string& file : {ascii, fits, wrong, nonFinite}) std::remove(file.c_str());
  }

  group("redshift cut: the kept tracers are reconstructed exactly as the pre-cut catalogue, "
        "the cut ones keep a flagged NaN row");
  {
    const DistanceTable table(0.3, 0.7, -1., 0., 0., 1.5, 4000);
    const std::vector<double> sky = sky_points(900, 0.2, 0.7, rng);
    const std::vector<double> randomsSky = sky_points(3600, 0.2, 0.7, rng);
    Config config;
    config.nRealizations = 2;
    config.seed = 11;
    config.verbosity = Verbosity::Silent;
    const RedshiftCut cut {0.3, 0.6};

    const Result withCut = reconstructLightcone(sky, randomsSky, 800., 1, table, config, cut);
    const std::vector<std::size_t> keep = inside(sky, 0.3, 0.6), keepRandoms = inside(randomsSky, 0.3, 0.6);
    const Result kept = reconstructLightcone(rows(sky, keep), rows(randomsSky, keepRandoms), 800., 1,
                                             table, config);

    const std::size_t n = 900, m = keep.size();
    check(withCut.nObjects == n && withCut.outsideRedshiftCut.size() == n, "one row per input tracer");
    bool flags = true, keptSame = true, cutNaN = true;
    std::size_t k = 0;
    for (std::size_t i = 0; i < n; ++i) {
      const bool isKept = k < m && keep[k] == i;
      flags = flags && withCut.outsideRedshiftCut[i] == (isKept ? 0 : 1);
      for (unsigned rec = 0; rec < 2; ++rec) {
        const std::size_t to = (std::size_t)rec * n + i;
        if (isKept) {
          const std::size_t from = (std::size_t)rec * m + k;
          keptSame = keptSame && withCut.valid[to] == kept.valid[from];
          for (int c = 0; c < 3; ++c)
            keptSame = keptSame && same_double(withCut.displacement[3*to+c], kept.displacement[3*from+c]);
        }
        else {
          cutNaN = cutNaN && withCut.valid[to] == 0;
          for (int c = 0; c < 3; ++c)
            cutNaN = cutNaN && std::isnan(withCut.displacement[3*to+c]);
        }
      }
      if (isKept) {
        keptSame = keptSame && withCut.validRealizations[i] == kept.validRealizations[k];
        for (int c = 0; c < 3; ++c)
          keptSame = keptSame && same_double(withCut.meanDisplacement[3*i+c], kept.meanDisplacement[3*k+c]);
        ++k;
      }
      else {
        cutNaN = cutNaN && withCut.validRealizations[i] == 0 && std::isnan(withCut.meanDisplacement[3*i]);
      }
    }
    check(m > 300 && m < 700, "the cut keeps part of the tracers");
    check(flags, "the flag marks exactly the tracers outside [0.3, 0.6]");
    check(keptSame, "the kept tracers' rows are, bit for bit, those of the catalogue cut beforehand");
    check(cutNaN, "a cut tracer has NaN rows, no valid realization and a NaN mean");

    group("distance cut, in the Cartesian overloads: as the redshift cut, on the distance from the origin");
    {
      const std::vector<double> cart = toCartesian(sky, table), cartRandoms = toCartesian(randomsSky, table);
      const DistanceCut dcut {table.distanceAt(0.3), table.distanceAt(0.6)};
      auto within = [&dcut] (const std::vector<double>& p) {
        std::vector<std::size_t> in;
        for (std::size_t i = 0; 3*i < p.size(); ++i) {
          double d, ra, dec;
          pointToSky(p[3*i], p[3*i+1], p[3*i+2], d, ra, dec);
          if (d >= dcut.min && d <= dcut.max) in.push_back(i);
        }
        return in;
      };
      const std::vector<std::size_t> in = within(cart), inRandoms = within(cartRandoms);
      const Result cc = reconstructLightcone(cart, cartRandoms, 800., 1, config, nullptr, dcut);
      const Result ccKept = reconstructLightcone(rows(cart, in), rows(cartRandoms, inRandoms), 800., 1, config);
      std::vector<std::uint8_t> expected(n, 1);
      for (const std::size_t i : in) expected[i] = 0;
      check(in.size() > 300 && in.size() < 700 && cc.outsideDistanceCut == expected &&
            cc.outsideRedshiftCut == std::vector<std::uint8_t>(n, 0),
            "the flag marks exactly the tracers whose pointToSky distance lies outside the cut; no redshift flag");
      bool same = true, nan = true;
      for (std::size_t k2 = 0, i = 0; i < n; ++i) {
        const bool isKept = k2 < in.size() && in[k2] == i;
        for (int c = 0; c < 3; ++c) {
          if (isKept) same = same && same_double(cc.meanDisplacement[3*i+c], ccKept.meanDisplacement[3*k2+c]);
          else nan = nan && std::isnan(cc.meanDisplacement[3*i+c]);
        }
        if (isKept) ++k2;
        else nan = nan && cc.validRealizations[i] == 0;
      }
      check(same && nan, "the kept rows bit for bit as the catalogue cut beforehand; NaN rows for the others");
      check(same_bits(cc.mpsProfile.mps, ccKept.mpsProfile.mps) &&
            same_bits(cc.mpsProfile.mps, measureMpsProfile(cart, 800., 1, dcut, Verbosity::Silent).mps),
            "mps(d) of the kept tracers, as measureMpsProfile with the cut gives it");
      const SelectionCounts& s = cc.selection;
      check(s.distanceCut && s.distanceCut->min == dcut.min && !s.redshiftCut &&
            s.tracersOutsideDistanceCut == n - in.size() &&
            s.randomsOutsideDistanceCut == cartRandoms.size() / 3 - inRandoms.size() &&
            s.tracersOutsideRedshiftCut == 0 && s.randomsOutsideRedshiftCut == 0 && !s.maskApplied,
            "the counts");
      check(s.message().find("outside the distance cut [") != std::string::npos &&
            s.message().find("] in coordinate units\n") != std::string::npos,
            "the report names the distance cut: " + s.message());
      const Result open = reconstructLightcone(cart, cartRandoms, 800., 1, config, nullptr, DistanceCut{});
      const Result none = reconstructLightcone(cart, cartRandoms, 800., 1, config);
      check(same_bits(open.displacement, none.displacement) && !open.selection.distanceCut &&
            open.outsideDistanceCut == std::vector<std::uint8_t>(n, 0) && open.selection.message().empty(),
            "the default cuts nothing, flags nothing, reports nothing");
      check(throws_naming([&] { reconstructLightcone(cart, cartRandoms, 800., 1, config, nullptr,
                                                     DistanceCut{kNaN, 1.}); }, "a bound of the distance cut is NaN"),
            "a NaN bound raises");
      check(throws_naming([&] { reconstructLightcone(cart, cartRandoms, 800., 1, config, nullptr,
                                                     DistanceCut{dcut.max, dcut.min}); },
                          "its lower bound exceeds the upper one"), "min > max raises");
      check(throws_naming([&] { measureMpsProfile(cart, 800., 1, DistanceCut{dcut.max, dcut.min}, Verbosity::Silent); },
                          "its lower bound exceeds the upper one"), "and in measureMpsProfile");
      check(throws_naming([&] { reconstructLightcone(cart, cartRandoms, 800., 1, config, nullptr,
                                                     DistanceCut{dcut.min, dcut.min + 1.}); },
                          "the distance cut ["), "a cut keeping too few tracers raises, naming the cut");
      check(throws_naming([&] { measureMpsProfile(cart, 800., 1, DistanceCut{dcut.min, dcut.min + 1.},
                                                  Verbosity::Silent); }, "the distance cut ["),
            "and in measureMpsProfile");
      CorrectionConfig quietCorrection;
      quietCorrection.verbosity = Verbosity::Silent;
      const RealSpaceCatalog moved = realSpaceLightcone(cc, table, BiasTable{{0.3, 0.6}, {1.2, 1.6}}, 10.,
                                                        quietCorrection);
      bool leftOut = true;
      for (std::size_t i = 0; i < n; ++i)
        leftOut = leftOut && ((moved.status[i] == CorrectionStatus::LeftOut) == (expected[i] == 1));
      check(leftOut, "realSpaceLightcone leaves the tracers outside the distance cut out");
      const Result tabled = reconstructLightcone(cart, cartRandoms, 800., 1, config, &table, dcut);
      const RealSpaceCatalog movedTabled = realSpaceLightcone(tabled, table, BiasTable{{0.3, 0.6}, {1.2, 1.6}}, 10.,
                                                              quietCorrection);
      bool near = moved.status == movedTabled.status;
      for (std::size_t i = 0; i < n; ++i)
        if (moved.status[i] != CorrectionStatus::LeftOut)
          for (std::size_t c = 0; c < 3; ++c)
            near = near && close(moved.cartesian[3*i+c], movedTabled.cartesian[3*i+c], 1e-9);
      check(near, "a Cartesian result with redshifts from its own table gives the catalogue of one without, "
                  "within rounding");
      Result cleared = tabled;
      cleared.mpsProfile = MpsProfile();
      for (std::size_t i = 0; i < n; ++i) cleared.tracersSky[3*i+2] = kNaN;
      const RealSpaceCatalog movedCleared = realSpaceLightcone(cleared, table, BiasTable{{0.3, 0.6}, {1.2, 1.6}},
                                                               10., quietCorrection);
      check(same_bits(moved.sky, movedCleared.sky) && same_bits(moved.cartesian, movedCleared.cartesian) &&
            moved.status == movedCleared.status,
            "a tracer with no redshift takes it from its distance: the same catalogue, bit for bit, whatever "
            "the geometry of the result");
    }

    const Result none = reconstructLightcone(sky, randomsSky, 800., 1, table, config);
    const Result open = reconstructLightcone(sky, randomsSky, 800., 1, table, config, RedshiftCut{});
    check(same_bits(none.displacement, open.displacement) &&
          none.outsideRedshiftCut == std::vector<std::uint8_t>(n, 0) &&
          open.outsideRedshiftCut == none.outsideRedshiftCut,
          "the default cuts nothing, and flags nothing");

    std::vector<double> far = sky;
    far[3*5+2] = 5.;
    const Result farCut = reconstructLightcone(far, randomsSky, 800., 1, table, config, cut);
    check(farCut.outsideRedshiftCut[5] == 1, "a cut tracer beyond the distance table is accepted, never converted");

    check_throws([&] { reconstructLightcone(sky, randomsSky, 800., 1, table, config, RedshiftCut{kNaN, 1.}); },
                 "a NaN bound raises");
    check_throws([&] { reconstructLightcone(sky, randomsSky, 800., 1, table, config, RedshiftCut{0.6, 0.3}); },
                 "min > max raises");
    check(throws_naming([&] { reconstructLightcone(sky, randomsSky, 800., 1, table, config, RedshiftCut{0.3, 0.301}); },
                        "tracers"), "a cut keeping too few tracers raises, with the counts");
    std::vector<double> skewed = sky_points(2400, 0.6000001, 0.7, rng);
    const std::vector<double> some = sky_points(1200, 0.3, 0.6, rng);
    skewed.insert(skewed.end(), some.begin(), some.end());
    Config three = config;
    three.nRealizations = 3;
    check(throws_naming([&] { reconstructLightcone(sky, skewed, 800., 1, table, three, cut); }, "randoms"),
          "a cut keeping too few randoms raises, with the counts");

    group("rejectMaskCrossings leaves cut tracers alone, and refuses a NaN in a valid entry");
    const std::string maskFile = temporary("full.fits");
    write_full_mask(maskFile);
    const Mask mask(maskFile);
    std::remove(maskFile.c_str());
    Result filtered = withCut;
    rejectMaskCrossings(filtered, mask);
    check(filtered.valid == withCut.valid && filtered.outsideRedshiftCut == withCut.outsideRedshiftCut,
          "a full-sky mask rejects nothing, and the flags are kept");
    const std::size_t aCut = (std::size_t)(std::find(withCut.outsideRedshiftCut.begin(),
                                                     withCut.outsideRedshiftCut.end(), 1) -
                                           withCut.outsideRedshiftCut.begin());
    Result validCut = withCut;
    validCut.valid[aCut] = 1;
    check_throws([&] { rejectMaskCrossings(validCut, mask); }, "a cut tracer with a valid entry is malformed");
    Result nanKept = withCut;
    nanKept.displacement[3 * keep[0]] = kNaN;
    check_throws([&] { rejectMaskCrossings(nanKept, mask); }, "a NaN in a kept tracer's row is malformed");
    Result badFlags = withCut;
    badFlags.outsideRedshiftCut.pop_back();
    check_throws([&] { rejectMaskCrossings(badFlags, mask); }, "a flag array of the wrong size is malformed");

    group("without a cut, invalid realizations and tracers with no valid realization are handled as before");
    for (const bool emptyFlags : {false, true}) {
      // Object 0 loses one realization, object 1 both: its mean is NaN, its
      // displacement rows stay finite, as after any filter.
      Result invalid = none;
      if (emptyFlags) invalid.outsideRedshiftCut.clear();
      invalid.valid[0] = 0;
      invalid.valid[1] = 0;
      invalid.valid[n + 1] = 0;
      internal::summarize(invalid);
      const std::string label = emptyFlags ? " (flags left empty)" : " (flags all 0)";
      check(invalid.validRealizations[1] == 0 && std::isnan(invalid.meanDisplacement[3]),
            "the tracer without a valid realization has a NaN mean" + label);

      Result filtered = invalid;
      bool threw = false;
      try {
        rejectMaskCrossings(filtered, mask);
      }
      catch (const Error&) {
        threw = true;
      }
      check(!threw && filtered.valid == invalid.valid && std::isnan(filtered.meanDisplacement[3]) &&
            filtered.validRealizations == invalid.validRealizations,
            "it is accepted and left as it was" + label);

      Result nanInvalid = invalid;
      nanInvalid.displacement[3 * 1] = kNaN;
      bool nanThrew = false;
      try {
        rejectMaskCrossings(nanInvalid, mask);
      }
      catch (const Error&) {
        nanThrew = true;
      }
      check(!nanThrew && nanInvalid.valid == invalid.valid &&
            nanInvalid.validRealizations == invalid.validRealizations && std::isnan(nanInvalid.meanDisplacement[3]),
            "a NaN in an uncut row is accepted where the realization is invalid, and left as it was" + label);

      Result nanValid = invalid;
      nanValid.displacement[3 * n] = kNaN;
      check_throws([&] { rejectMaskCrossings(nanValid, mask); },
                   "a NaN in an uncut row is refused where the realization is valid" + label);
    }

    group("the correction leaves cut tracers out: uncorrected, diagnostics 0, never a neighbour");
    const std::vector<double> zb {0.2, 0.8}, b {1.2, 1.8};
    const RealSpaceCatalog all = realSpaceLightcone(withCut, table, BiasTable{zb, b}, 10.);
    const RealSpaceCatalog sub = realSpaceLightcone(kept, table, BiasTable{zb, b}, 10.);
    bool same = true;
    k = 0;
    for (std::size_t i = 0; i < n; ++i) {
      if (k < m && keep[k] == i) {
        for (int c = 0; c < 3; ++c) same = same && same_double(all.sky[3*i+c], sub.sky[3*k+c]);
        same = same && all.nNeighbours[i] == sub.nNeighbours[k] &&
               all.nRealizationsAveraged[i] == sub.nRealizationsAveraged[k];
        ++k;
      }
      else {
        same = same && std::isnan(all.sky[3*i+2]) && all.nNeighbours[i] == 0 &&
               (all.status[i] == CorrectionStatus::LeftOut);
      }
    }
    check(same, "the kept tracers are corrected exactly as the catalogue cut beforehand; the cut ones are listed");
    check(uncorrected_of(all).size() == (n - m) + uncorrected_of(sub).size(), "and nothing else is uncorrected");
    const RealSpaceCatalog beyond = realSpaceLightcone(farCut, table, BiasTable{zb, b}, 10.);
    check(std::isnan(beyond.sky[3*5+2]), "a cut tracer beyond the distance table is not converted");
  }

  group("the selection report: one line per array listing the selections applied, one for the "
        "crossings; empty when nothing was applied");
  {
    SelectionCounts c;
    check(c.message().empty(), "no selection, no report");
    c.tracers = 100;
    c.randoms = 400;
    c.redshiftCut = RedshiftCut{0.9, 1.08};
    c.tracersOutsideRedshiftCut = 7;
    c.randomsOutsideRedshiftCut = 30;
    check(c.message() == "otswap: kept 93 of 100 tracers: 7 outside the redshift cut [0.9, 1.08]\n"
                         "otswap: kept 370 of 400 randoms: 30 outside the redshift cut [0.9, 1.08]\n",
          "the cut alone: " + c.message());
    c.redshiftCut.reset();
    c.tracersOutsideRedshiftCut = c.randomsOutsideRedshiftCut = 0;
    c.maskApplied = true;
    c.tracersOutsideMask = 5;
    c.randomsOutsideMask = 20;
    check(c.message() == "otswap: kept 95 of 100 tracers: 5 outside the mask\n"
                         "otswap: kept 380 of 400 randoms: 20 outside the mask\n",
          "the mask alone: " + c.message());
    c.tracersOutsideRedshiftCut = 7;
    c.randomsOutsideRedshiftCut = 30;
    c.tracersOutsideBoth = 2;
    c.redshiftCut = RedshiftCut{-kInf, 1e-5};
    c.maxUnobservedPixelsCrossed = 2u;
    c.displacements = 180;
    c.displacementsCrossingMask = 11;
    check(c.message() == "otswap: kept 90 of 100 tracers: 7 outside the redshift cut [-inf, 1e-05], "
                         "5 outside the mask (2 outside both)\n"
                         "otswap: kept 350 of 400 randoms: 30 outside the redshift cut [-inf, 1e-05], "
                         "20 outside the mask (0 outside both)\n"
                         "otswap: rejected 11 of 180 displacements crossing more than 2 unobserved pixels in a row\n",
          "both, an open bound, and the crossings: " + c.message());
  }

  {
    const DistanceTable table(0.3, 0.7, -1., 0., 0., 1.5, 4000);
    const std::vector<double> sky = sky_points(900, 0.2, 0.7, rng);
    const std::vector<double> randomsSky = sky_points(3600, 0.2, 0.7, rng);
    Config config;
    config.nRealizations = 2;
    config.seed = 11;
    config.verbosity = Verbosity::Silent;
    const RedshiftCut cut {0.3, 0.6};

    // NSIDE 64, RING, one pixel in nine unobserved, alternately -1 and NaN.
    std::vector<double> values(12 * 64 * 64, 1.);
    for (std::size_t p = 0; p < values.size(); p += 9) values[p] = (p % 2) ? kNaN : -1.;
    const Mask mask(values, PixelOrdering::Ring);

    const std::size_t n = 900;
    std::vector<std::size_t> keep, keepRandoms;
    std::vector<std::uint8_t> expectCut(n), expectMask(n);
    std::size_t both = 0;
    for (std::size_t i = 0; i < n; ++i) {
      expectCut[i] = !(sky[3*i+2] >= cut.min && sky[3*i+2] <= cut.max);
      expectMask[i] = !mask.allows(sky[3*i], sky[3*i+1]);
      both += expectCut[i] && expectMask[i];
      if (!expectCut[i] && !expectMask[i]) keep.push_back(i);
    }
    std::size_t randomsOutsideMask = 0;
    for (std::size_t i = 0; i < randomsSky.size() / 3; ++i) {
      const bool outsideCut = !(randomsSky[3*i+2] >= cut.min && randomsSky[3*i+2] <= cut.max);
      const bool outsideMask = !mask.allows(randomsSky[3*i], randomsSky[3*i+1]);
      randomsOutsideMask += outsideMask;
      if (!outsideCut && !outsideMask) keepRandoms.push_back(i);
    }
    const std::size_t m = keep.size();

    Config unfiltered = config;
    unfiltered.rejectCrossings = false;
    const Result masked = reconstructLightcone(sky, randomsSky, mask, 1, table, config, cut);
    const Result plain = reconstructLightcone(sky, randomsSky, mask, 1, table, unfiltered, cut);
    const Result kept = reconstructLightcone(rows(sky, keep), rows(randomsSky, keepRandoms),
                                             mask.skyAreaDeg2(), 1, table, config);

    group("mask in reconstructLightcone: both selections on every object, the flags independent");
    check(masked.outsideMask == expectMask && masked.outsideRedshiftCut == expectCut,
          "outsideMask is !Mask::allows and outsideRedshiftCut the cut, each on every tracer");
    check(both > 0 && std::count(expectMask.begin(), expectMask.end(), 1) > (std::ptrdiff_t)both &&
          m > 300 && m < 700, "some tracers carry both flags, some one, and part is kept");

    group("the kept tracers are reconstructed exactly as the catalogue selected beforehand, with "
          "the mask's area; the rest keep a NaN row");
    bool keptSame = true, outNaN = true;
    std::size_t k = 0;
    for (std::size_t i = 0; i < n; ++i) {
      const bool isKept = k < m && keep[k] == i;
      for (unsigned rec = 0; rec < 2; ++rec) {
        const std::size_t to = (std::size_t)rec * n + i;
        if (isKept) {
          const std::size_t from = (std::size_t)rec * m + k;
          keptSame = keptSame && plain.valid[to] == kept.valid[from];
          for (int c = 0; c < 3; ++c)
            keptSame = keptSame && same_double(plain.displacement[3*to+c], kept.displacement[3*from+c]);
        }
        else {
          outNaN = outNaN && plain.valid[to] == 0 && masked.valid[to] == 0;
          for (int c = 0; c < 3; ++c)
            outNaN = outNaN && std::isnan(plain.displacement[3*to+c]);
        }
      }
      if (isKept) ++k;
      else outNaN = outNaN && plain.validRealizations[i] == 0 && std::isnan(plain.meanDisplacement[3*i]);
    }
    check(keptSame, "the kept rows are, bit for bit, those of the selected catalogue");
    check(outNaN, "a tracer left out has NaN rows, no valid realization and a NaN mean");

    group("with rejectCrossings, the result is filtered as rejectMaskCrossings filters it, with "
          "the threshold of Config; without, it is not");
    Result byHand = plain;
    rejectMaskCrossings(byHand, mask, 0);
    check(masked.valid == byHand.valid && masked.filteredNside == 64 && plain.filteredNside == 0,
          "the filter is applied once, with the mask, and recorded");
    check(std::count(masked.valid.begin(), masked.valid.end(), 1) <
          std::count(plain.valid.begin(), plain.valid.end(), 1),
          "it rejects some displacements here");
    Config two = config;
    two.maxUnobservedPixelsCrossed = 2;
    Result byHandTwo = plain;
    rejectMaskCrossings(byHandTwo, mask, 2);
    check(reconstructLightcone(sky, randomsSky, mask, 1, table, two, cut).valid == byHandTwo.valid,
          "maxUnobservedPixelsCrossed is the threshold");

    group("the counts in Result::selection");
    const SelectionCounts& s = masked.selection;
    const std::size_t validBefore = (std::size_t)std::count(plain.valid.begin(), plain.valid.end(), 1);
    const std::size_t validAfter = (std::size_t)std::count(masked.valid.begin(), masked.valid.end(), 1);
    check(s.redshiftCut && s.redshiftCut->min == 0.3 && s.redshiftCut->max == 0.6 && s.maskApplied,
          "the selections applied");
    check(s.tracers == n &&
          s.tracersOutsideRedshiftCut == (std::size_t)std::count(expectCut.begin(), expectCut.end(), 1) &&
          s.tracersOutsideMask == (std::size_t)std::count(expectMask.begin(), expectMask.end(), 1) &&
          s.tracersOutsideBoth == both &&
          s.tracers - (s.tracersOutsideRedshiftCut + s.tracersOutsideMask - s.tracersOutsideBoth) == m,
          "the tracer counts");
    check(s.randoms == 3600 && s.randomsOutsideMask == randomsOutsideMask &&
          s.randoms - (s.randomsOutsideRedshiftCut + s.randomsOutsideMask - s.randomsOutsideBoth) ==
            keepRandoms.size(),
          "the random counts");
    check(s.maxUnobservedPixelsCrossed == 0u && s.displacements == 2 * m &&
          validBefore == 2 * m && s.displacementsCrossingMask == validBefore - validAfter,
          "the crossing counts");
    check(!plain.selection.maxUnobservedPixelsCrossed && plain.selection.displacements == 0,
          "no crossing count without the filter");

    group("a later rejectMaskCrossings updates Result::selection: the latest threshold, the "
          "displacements before the first filter, the rejections of every filter");
    Result later = plain;
    rejectMaskCrossings(later, mask, 2);
    const std::size_t afterTwo = (std::size_t)std::count(later.valid.begin(), later.valid.end(), 1);
    check(later.selection.maxUnobservedPixelsCrossed == 2u && later.selection.displacements == validBefore &&
          later.selection.displacementsCrossingMask == validBefore - afterTwo,
          "the first filter, threshold 2");
    rejectMaskCrossings(later, mask, 0);
    check(later.valid == masked.valid && later.selection.maxUnobservedPixelsCrossed == 0u &&
          later.selection.displacements == validBefore &&
          later.selection.displacementsCrossingMask == validBefore - validAfter,
          "a second one, threshold 0: the counts are cumulative and match the filter applied once");
    check(later.selection.message() == masked.selection.message(), "and the report is the same");
    check(later.selection.tracers == n && later.selection.redshiftCut && later.selection.maskApplied,
          "the selection counts are kept");

    group("the Cartesian mask overload: the objects on unobserved pixels by pointToSky's angles dropped, "
          "the kept ones as the Cartesian area overload on them, the filter applied");
    {
      const std::vector<double> cart = toCartesian(sky, table), cartRandoms = toCartesian(randomsSky, table);
      std::vector<std::size_t> in, inRandoms;
      std::vector<std::uint8_t> outside(n);
      for (std::size_t i = 0; i < n; ++i) {
        double d, ra, dec;
        pointToSky(cart[3*i], cart[3*i+1], cart[3*i+2], d, ra, dec);
        outside[i] = !mask.allows(ra, dec);
        if (!outside[i]) in.push_back(i);
      }
      for (std::size_t i = 0; i < cartRandoms.size() / 3; ++i) {
        double d, ra, dec;
        pointToSky(cartRandoms[3*i], cartRandoms[3*i+1], cartRandoms[3*i+2], d, ra, dec);
        if (mask.allows(ra, dec)) inRandoms.push_back(i);
      }
      const Result cm = reconstructLightcone(cart, cartRandoms, mask, 1, unfiltered);
      const Result cmFiltered = reconstructLightcone(cart, cartRandoms, mask, 1, config);
      const Result cmKept = reconstructLightcone(rows(cart, in), rows(cartRandoms, inRandoms), mask.skyAreaDeg2(),
                                                 1, unfiltered);
      check(cm.outsideMask == outside && in.size() < n && in.size() > n / 2 &&
            cm.selection.tracersOutsideMask == n - in.size() &&
            cm.selection.randomsOutsideMask == cartRandoms.size() / 3 - inRandoms.size() &&
            !cm.selection.redshiftCut && cm.outsideRedshiftCut == std::vector<std::uint8_t>(n, 0),
            "the flags and counts follow Mask::allows on pointToSky's angles; no redshift cut");
      bool keptSame = true, outNaN = true;
      for (std::size_t k = 0, i = 0; i < n; ++i) {
        const bool isKept = k < in.size() && in[k] == i;
        for (int c = 0; c < 3; ++c) {
          if (isKept) keptSame = keptSame && same_double(cm.meanDisplacement[3*i+c], cmKept.meanDisplacement[3*k+c]);
          else outNaN = outNaN && std::isnan(cm.meanDisplacement[3*i+c]);
        }
        if (isKept) ++k;
      }
      check(keptSame && outNaN, "the kept rows bit for bit as the catalogue selected beforehand; NaN rows for "
                                "the others");
      check(same_bits(cm.mpsProfile.mps, cmKept.mpsProfile.mps) && cm.mpsProfile.distance == cmKept.mpsProfile.distance,
            "the profile in distance of the kept tracers, with the mask's area");
      check(same_bits(cm.mpsProfile.mps, measureMpsProfile(cart, mask, 1, {}, Verbosity::Silent).mps),
            "measureMpsProfile with the mask gives it too");
      check(cmFiltered.filteredNside == mask.nside() && cmFiltered.selection.maxUnobservedPixelsCrossed &&
            same_bits(cmFiltered.displacement, cm.displacement),
            "with rejectCrossings, the filter is applied to the same field");
    }

    group("the report: Normal writes the selection report, then the line of the call, to Config::log; "
          "Detailed adds mps(z); Silent and a null log write nothing");
    Config loud = config;
    loud.verbosity = Verbosity::Normal;
    Result reported;
    const std::string text = captured_clog([&] {
      reported = reconstructLightcone(sky, randomsSky, mask, 1, table, loud, cut);
    });
    std::size_t without = 0;
    for (const unsigned v : reported.validRealizations) without += v == 0;
    std::ostringstream time;
    time << std::fixed << std::setprecision(2) << reported.elapsedSeconds;
    const std::string callLine = "otswap: reconstructLightcone: 2 realizations of 900 tracers in " +
                                 time.str() + " s; " + std::to_string(without) +
                                 " without a valid displacement\n";
    check(text == reported.selection.message() + callLine && lines(text) == 4,
          "the selection report, then the call: " + text);
    check(without > n - m, "the line counts the tracers left out and those the filter emptied");
    std::ostringstream own;
    Config toOwn = loud;
    toOwn.log = &own;
    check(captured_clog([&] { reconstructLightcone(sky, randomsSky, mask, 1, table, toOwn, cut); }).empty() &&
          lines(own.str()) == 4, "the log given receives it, std::clog nothing");
    Config detailed = toOwn;
    detailed.verbosity = Verbosity::Detailed;
    own.str("");
    const Result explained = reconstructLightcone(sky, randomsSky, mask, 1, table, detailed, cut);
    std::ostringstream mpsLine;
    mpsLine << "otswap: mps(z) from " << explained.mpsProfile.mps[0] << " to " << explained.mpsProfile.mps[0]
            << " in coordinate units, in 1 bin over [" << explained.mpsProfile.redshiftMin << ", "
            << explained.mpsProfile.redshiftMax << "]\n";
    check(lines(own.str()) == 5 && own.str().find(explained.selection.message() + mpsLine.str()) == 0,
          "Detailed: the mps(z) line before the call's: " + own.str());
    check(captured_clog([&] { reconstructLightcone(sky, randomsSky, mask, 1, table, config, cut); }).empty(),
          "Silent writes nothing");
    Config nowhere = loud;
    nowhere.log = nullptr;
    check(captured_clog([&] { reconstructLightcone(sky, randomsSky, mask, 1, table, nowhere, cut); }).empty(),
          "a null log writes nothing");
    const std::string areaText = captured_clog([&] { reconstructLightcone(sky, randomsSky, 800., 1, table, loud); });
    check(lines(areaText) == 1 && areaText.find("otswap: reconstructLightcone: 2 realizations of 900 tracers in ") == 0,
          "the area overload without a cut: the line of the call alone: " + areaText);
    const std::string cutText = captured_clog([&] {
      reconstructLightcone(sky, randomsSky, 800., 1, table, loud, cut);
    });
    check(lines(cutText) == 3 && cutText.find("outside the redshift cut [0.3, 0.6]") != std::string::npos &&
          cutText.find("mask") == std::string::npos,
          "the cut alone reports in two lines, then the call: " + cutText);
    const std::vector<double> boxTracers = toCartesian(sky, table);
    const std::string boxText = captured_clog([&] { reconstructBox(boxTracers, {}, 20., loud); });
    check(lines(boxText) == 1 && boxText.find("otswap: reconstructBox: 2 realizations of 900 tracers in ") == 0 &&
          boxText.find(" s; 0 without a valid displacement\n") != std::string::npos, "a box: " + boxText);
    Config boxDetailed = loud;
    boxDetailed.verbosity = Verbosity::Detailed;
    const std::string given = captured_clog([&] { reconstructBox(boxTracers, {}, 20., boxDetailed); });
    check(given.find("otswap: mean particle separation 20 in coordinate units (given)\notswap: reconstructBox: ") == 0,
          "Detailed box, mps given: " + given);
    Result computedBox;
    const std::string computedText = captured_clog([&] { computedBox = reconstructBox(boxTracers, {}, boxDetailed); });
    std::ostringstream computedMps;
    computedMps << "otswap: mean particle separation " << computedBox.mps
                << " in coordinate units (from the bounding box of the tracers)\n";
    check(computedText.find(computedMps.str()) == 0, "Detailed box, mps computed: " + computedText);
    const Result unmasked = reconstructLightcone(sky, randomsSky, 800., 1, table, config);
    check(unmasked.outsideMask == std::vector<std::uint8_t>(n, 0) && !unmasked.selection.maskApplied &&
          !unmasked.selection.redshiftCut && unmasked.selection.message().empty(),
          "the area overload flags nothing outside the mask, and applies nothing");
    const Result box = reconstructBox(toCartesian(sky, table), {}, 20., config);
    check(box.outsideMask == std::vector<std::uint8_t>(n, 0) && box.selection.tracers == 0 &&
          box.selection.message().empty(), "a box result: no flag, all counts 0");

    group("each line of a report is written, and the log flushed, as its step finishes, in the "
          "report's order; a call that throws keeps the lines of the steps it finished, without the "
          "call line");
    {
      Config stepwise = config;
      stepwise.verbosity = Verbosity::Detailed;
      Flushes rejecting;
      std::ostream rejectingLog(&rejecting);
      stepwise.log = &rejectingLog;
      const Result r = reconstructLightcone(sky, randomsSky, mask, 1, table, stepwise, cut);
      std::ostringstream profileLine;
      profileLine << "otswap: mps(z) from " << r.mpsProfile.mps[0] << " to " << r.mpsProfile.mps[0]
                  << " in coordinate units, in 1 bin over [" << r.mpsProfile.redshiftMin << ", "
                  << r.mpsProfile.redshiftMax << "]\n";
      check(rejecting.one_line_each() && rejecting.chunks.size() == 5 &&
            rejecting.text().find(r.selection.message() + profileLine.str()) == 0 &&
            rejecting.chunks[2].find("otswap: rejected ") == 0 &&
            rejecting.chunks[4].find("otswap: reconstructLightcone: ") == 0,
            "a lightcone rejecting crossings: the selection, the crossings, mps(z), then the call: " +
            rejecting.text());

      Flushes unrejecting;
      std::ostream unrejectingLog(&unrejecting);
      Config noFilter = stepwise;
      noFilter.rejectCrossings = false;
      noFilter.log = &unrejectingLog;
      const Result u = reconstructLightcone(sky, randomsSky, mask, 1, table, noFilter, cut);
      check(unrejecting.one_line_each() && unrejecting.chunks.size() == 4 &&
            unrejecting.text().find(u.selection.message() + profileLine.str()) == 0 &&
            unrejecting.chunks[3].find("otswap: reconstructLightcone: ") == 0,
            "without the filter: the selection, mps(z), then the call: " + unrejecting.text());

      Flushes profiled;
      std::ostream profiledLog(&profiled);
      measureMpsProfile(sky, mask, 1, table, cut, Verbosity::Detailed, &profiledLog);
      check(profiled.one_line_each() && profiled.chunks.size() == 3 &&
            profiled.chunks[0].find("otswap: kept ") == 0 && profiled.chunks[1] == profileLine.str() &&
            profiled.chunks[2].find("otswap: measureMpsProfile: ") == 0,
            "measureMpsProfile: the tracer line, mps(z), then the call: " + profiled.text());

      const std::vector<double> cartesian = toCartesian(sky, table);
      BoxLimits around;
      for (std::size_t k = 0; k < 3; ++k) {
        around.lower[k] = around.upper[k] = cartesian[k];
        for (std::size_t i = 0; i < n; ++i) {
          around.lower[k] = std::min(around.lower[k], cartesian[3*i+k]);
          around.upper[k] = std::max(around.upper[k], cartesian[3*i+k]);
        }
      }
      Flushes boxed;
      std::ostream boxedLog(&boxed);
      stepwise.log = &boxedLog;
      reconstructBox(cartesian, {}, 20., stepwise, around);
      check(boxed.one_line_each() && boxed.chunks.size() == 3 &&
            boxed.chunks[0].find("otswap: kept 900 of 900 tracers: 0 outside the box [") == 0 &&
            boxed.chunks[1] == "otswap: mean particle separation 20 in coordinate units (given)\n" &&
            boxed.chunks[2].find("otswap: reconstructBox: ") == 0,
            "a box with limits: the box, the mps, then the call: " + boxed.text());

      Flushes failed;
      std::ostream failedLog(&failed);
      stepwise.log = &failedLog;
      bool refused = false;
      try {
        reconstructBox(cartesian, {}, -1., stepwise, around);
      }
      catch (const Error& e) {
        refused = std::string(e.what()).find("the mean particle separation is -1.000000") != std::string::npos;
      }
      check(refused && failed.chunks.size() == 1 && failed.chunks[0] == boxed.chunks[0] && failed.str().empty(),
            "a box refused after its selection: the box line alone: " + failed.text());

      Flushes corrected;
      std::ostream correctedLog(&corrected);
      CorrectionConfig correction;
      correction.verbosity = Verbosity::Detailed;
      correction.log = &correctedLog;
      realSpaceLightcone(masked, table, BiasTable{{0.35, 0.55}, {1.2, 1.6}}, 10., correction);
      check(corrected.one_line_each() && corrected.chunks.size() == 4 &&
            corrected.chunks[0].find("otswap: b(z) extrapolated at ") == 0 &&
            corrected.chunks[3].find("otswap: realSpaceLightcone: ") == 0,
            "the correction: b(z) extrapolated, the breakdown, then the call: " + corrected.text());
    }

    group("too few objects left by the mask raise, naming the selections and the counts");
    std::vector<double> mostlyUnobserved(12 * 64 * 64, 0.);
    for (std::size_t p = 0; p < mostlyUnobserved.size(); p += 20) mostlyUnobserved[p] = 1.;
    const Mask sparse(mostlyUnobserved, PixelOrdering::Ring);
    check(throws_naming([&] { reconstructLightcone(sky, randomsSky, sparse, 1, table, config); },
                        "the mask keeps"), "the mask alone");
    check(throws_naming([&] { reconstructLightcone(sky, randomsSky, sparse, 1, table, config, cut); },
                        "the redshift cut [0.300000, 0.600000] and the mask keeps"), "both");

    group("measureMpsProfile returns Result::mpsProfile bit for bit, with and without the cut, the mask "
          "and the area, and fails as reconstructLightcone does on the same tracers");
    auto same_profile = [] (const MpsProfile& a, const MpsProfile& b) {
      return same_bits(a.redshift, b.redshift) && same_bits(a.mps, b.mps) && a.count == b.count &&
             same_double(a.redshiftMin, b.redshiftMin) && same_double(a.redshiftMax, b.redshiftMax) &&
             same_double(a.representative, b.representative);
    };
    auto message_of = [] (const std::function<void()>& f) {
      try {
        f();
      }
      catch (const Error& e) {
        return std::string(e.what());
      }
      return std::string();
    };
    const RedshiftCut none;
    check(same_profile(measureMpsProfile(sky, 800., 2, table, none, Verbosity::Silent),
                       reconstructLightcone(sky, randomsSky, 800., 2, table, config).mpsProfile),
          "the area, no cut");
    check(same_profile(measureMpsProfile(sky, 800., 1, table, cut, Verbosity::Silent),
                       reconstructLightcone(sky, randomsSky, 800., 1, table, config, cut).mpsProfile),
          "the area and the cut");
    check(same_profile(measureMpsProfile(sky, mask, 2, table, none, Verbosity::Silent),
                       reconstructLightcone(sky, randomsSky, mask, 2, table, config).mpsProfile),
          "the mask, no cut");
    const MpsProfile maskCut = measureMpsProfile(sky, mask, 1, table, cut, Verbosity::Silent);
    check(same_profile(maskCut, masked.mpsProfile), "the mask and the cut");
    check(same_profile(measureMpsProfile(rows(sky, keep), mask.skyAreaDeg2(), 1, table, none, Verbosity::Silent),
                       maskCut),
          "the mask and the cut: the profile of the catalogue selected beforehand, with the mask's area");

    const std::string binError = message_of([&] { measureMpsProfile(sky, 800., 10, table, none, Verbosity::Silent); });
    check(binError.find("redshift bin 0 (from 0) of 10") != std::string::npos &&
          binError == message_of([&] { reconstructLightcone(sky, randomsSky, 800., 10, table, config); }),
          "a bin below the threshold, the area: the same Error and message: " + binError);
    const std::string maskBinError = message_of([&] { measureMpsProfile(sky, mask, 10, table, cut, Verbosity::Silent); });
    check(maskBinError.find("holds") != std::string::npos &&
          maskBinError == message_of([&] { reconstructLightcone(sky, randomsSky, mask, 10, table, config, cut); }),
          "a bin below the threshold, the mask and the cut: " + maskBinError);
    const std::string sparseError = message_of([&] { measureMpsProfile(sky, sparse, 1, table, cut, Verbosity::Silent); });
    check(sparseError.find("the redshift cut [0.300000, 0.600000] and the mask keeps") != std::string::npos &&
          sparseError == message_of([&] { reconstructLightcone(sky, randomsSky, sparse, 1, table, config, cut); }),
          "too few tracers kept: " + sparseError);
    const RedshiftCut narrow {0.3, 0.301};
    const std::string narrowError = message_of([&] { measureMpsProfile(sky, 800., 1, table, narrow, Verbosity::Silent); });
    check(narrowError.find("tracers") != std::string::npos &&
          narrowError == message_of([&] { reconstructLightcone(sky, randomsSky, 800., 1, table, config, narrow); }),
          "too few tracers kept by the cut: " + narrowError);
    const RedshiftCut nanCut {kNaN, 1.};
    const std::string nanError = message_of([&] { measureMpsProfile(sky, 800., 1, table, nanCut, Verbosity::Silent); });
    check(!nanError.empty() &&
          nanError == message_of([&] { reconstructLightcone(sky, randomsSky, 800., 1, table, config, nanCut); }),
          "a NaN bound of the cut: " + nanError);

    group("measureMpsProfile's report: the tracer line of the selection report, then the line of the "
          "call; Detailed adds mps(z); Silent and a null log write nothing");
    const std::string tracerLine = masked.selection.message().substr(0, masked.selection.message().find('\n') + 1);
    std::ostringstream callLine1;
    callLine1 << "otswap: measureMpsProfile: 1 bin over [" << maskCut.redshiftMin << ", "
              << maskCut.redshiftMax << "]\n";
    const std::string profileText = captured_clog([&] { measureMpsProfile(sky, mask, 1, table, cut); });
    check(profileText == tracerLine + callLine1.str(), "Normal, to std::clog by default: " + profileText);
    std::ostringstream ownProfile;
    check(captured_clog([&] { measureMpsProfile(sky, mask, 1, table, cut, Verbosity::Normal, &ownProfile); })
            .empty() && ownProfile.str() == profileText, "the log given receives it, std::clog nothing");
    std::ostringstream mpsLine1;
    mpsLine1 << "otswap: mps(z) from " << maskCut.mps[0] << " to " << maskCut.mps[0]
             << " in coordinate units, in 1 bin over ["
             << maskCut.redshiftMin << ", " << maskCut.redshiftMax << "]\n";
    ownProfile.str("");
    measureMpsProfile(sky, mask, 1, table, cut, Verbosity::Detailed, &ownProfile);
    check(ownProfile.str() == tracerLine + mpsLine1.str() + callLine1.str(),
          "Detailed: the mps(z) line before the call's: " + ownProfile.str());
    check(captured_clog([&] { measureMpsProfile(sky, mask, 1, table, cut, Verbosity::Silent); }).empty(),
          "Silent writes nothing");
    check(captured_clog([&] { measureMpsProfile(sky, mask, 1, table, cut, Verbosity::Normal, nullptr); }).empty(),
          "a null log writes nothing");
    const MpsProfile twoBins = measureMpsProfile(sky, 800., 2, table, none, Verbosity::Silent);
    std::ostringstream callLine2;
    callLine2 << "otswap: measureMpsProfile: 2 bins over [" << twoBins.redshiftMin << ", "
              << twoBins.redshiftMax << "]\n";
    const std::string areaProfileText = captured_clog([&] { measureMpsProfile(sky, 800., 2, table); });
    check(areaProfileText == callLine2.str(), "the area without a cut: the line of the call alone: " + areaProfileText);
    const std::string cutProfileText = captured_clog([&] { measureMpsProfile(sky, 800., 1, table, cut); });
    check(lines(cutProfileText) == 2 &&
          cutProfileText.find("otswap: kept " + std::to_string(inside(sky, 0.3, 0.6).size()) +
                              " of 900 tracers: ") == 0 &&
          cutProfileText.find("mask") == std::string::npos && cutProfileText.find("randoms") == std::string::npos,
          "the cut alone: the tracer line, then the call: " + cutProfileText);

    group("rejectMaskCrossings leaves masked tracers alone, and refuses one with a valid entry");
    Result again = masked;
    rejectMaskCrossings(again, mask, 0);
    check(again.valid == masked.valid && again.outsideMask == masked.outsideMask,
          "filtering again with the same mask and threshold changes nothing");
    std::size_t aMasked = n;
    for (std::size_t i = 0; i < n && aMasked == n; ++i)
      if (expectMask[i] && !expectCut[i]) aMasked = i;
    Result validMasked = masked;
    validMasked.valid[aMasked] = 1;
    check(throws_naming([&] { rejectMaskCrossings(validMasked, mask); }, "outside the redshift or distance cut, the mask or the box limits"),
          "a masked tracer with a valid entry is malformed");
    Result badMask = masked;
    badMask.outsideMask.pop_back();
    check(throws_naming([&] { rejectMaskCrossings(badMask, mask); }, "outsideMask holds"),
          "an outsideMask of the wrong size is malformed");

    group("the correction leaves masked tracers out: uncorrected, diagnostics 0, never a neighbour");
    const std::vector<double> zb {0.2, 0.8}, b {1.2, 1.8};
    const RealSpaceCatalog all = realSpaceLightcone(plain, table, BiasTable{zb, b}, 10.);
    const RealSpaceCatalog sub = realSpaceLightcone(kept, table, BiasTable{zb, b}, 10.);
    bool same = true;
    k = 0;
    for (std::size_t i = 0; i < n; ++i) {
      if (k < m && keep[k] == i) {
        for (int c = 0; c < 3; ++c) same = same && same_double(all.sky[3*i+c], sub.sky[3*k+c]);
        same = same && all.nNeighbours[i] == sub.nNeighbours[k];
        ++k;
      }
      else {
        same = same && std::isnan(all.sky[3*i+2]) && all.nNeighbours[i] == 0 &&
               (all.status[i] == CorrectionStatus::LeftOut);
      }
    }
    check(same, "the kept tracers are corrected exactly as the selected catalogue; the others are listed");
    Result maskedHasValid = plain;
    maskedHasValid.validRealizations[aMasked] = 1;
    check(throws_naming([&] { realSpaceLightcone(maskedHasValid, table, BiasTable{zb, b}, 10.); },
                        "outside the redshift or distance cut, the mask or the box limits"),
          "a masked tracer with valid realizations is malformed");

    group("lagrangianSky: toSky of the tracer plus meanDisplacement, NaN rows for the flagged and those "
          "without a valid realization; recomputed by a filter");
    const double kPi = 3.14159265358979323846;
    const std::vector<double> tracerCart = toCartesian(sky, table);
    const auto lagrangian = [&] (const Result& r) {
      std::vector<double> at(3 * n, kNaN);
      for (std::size_t i = 0; i < n; ++i)
        if (!internal::excluded(r, i) && r.validRealizations[i] > 0)
          for (int c = 0; c < 3; ++c) at[3*i+c] = tracerCart[3*i+c] + r.meanDisplacement[3*i+c];
      return toSky(at, table);
    };
    check(same_bits(masked.lagrangianSky, lagrangian(masked)) &&
          same_bits(plain.lagrangianSky, lagrangian(plain)) &&
          same_bits(unmasked.lagrangianSky, lagrangian(unmasked)),
          "bit for bit, with the mask and the filter, without the filter, and with the area");
    bool rowsRight = true, someNaN = false;
    for (std::size_t i = 0; i < n; ++i) {
      const double* s = &masked.lagrangianSky[3*i];
      const bool none = internal::excluded(masked, i) || masked.validRealizations[i] == 0;
      someNaN = someNaN || (none && !internal::excluded(masked, i));
      rowsRight = rowsRight && (none ? std::isnan(s[0]) && std::isnan(s[1]) && std::isnan(s[2])
                                     : s[0] >= 0. && s[0] < 2. * kPi && std::isfinite(s[1]) &&
                                       std::isfinite(s[2]));
    }
    check(rowsRight && someNaN, "NaN rows exactly for the flagged tracers and those the filter left "
          "without a valid realization; finite rows elsewhere, right ascension in [0, 2 pi)");
    check(box.lagrangianSky.empty(), "a box result has none");
    Result refiltered = plain;
    rejectMaskCrossings(refiltered, mask, 0);
    check(same_bits(refiltered.lagrangianSky, lagrangian(refiltered)) &&
          same_bits(refiltered.lagrangianSky, masked.lagrangianSky),
          "a filter that rejects a displacement recomputes it, as the filter inside the reconstruction");
    bool lagrangianRight = refiltered.lagrangian.size() == 3 * n;
    for (std::size_t k3 = 0; lagrangianRight && k3 < 3 * n; ++k3)
      lagrangianRight = same_double(refiltered.lagrangian[k3],
                                    refiltered.tracers[k3] + refiltered.meanDisplacement[k3]);
    check(lagrangianRight, "and lagrangian, tracers + meanDisplacement");
    Result unchanged = masked;
    rejectMaskCrossings(unchanged, mask, 0);
    check(same_bits(unchanged.lagrangianSky, masked.lagrangianSky), "one that rejects nothing keeps it");
    Result badSky = masked;
    badSky.lagrangianSky.pop_back();
    check(throws_naming([&] { rejectMaskCrossings(badSky, mask); }, "lagrangianSky holds"),
          "a lagrangianSky of the wrong size is malformed for the filter");
    check(throws_naming([&] { realSpaceLightcone(badSky, table, BiasTable{zb, b}, 10.); }, "lagrangianSky holds"),
          "and for the correction");
    Result noSky = masked;
    noSky.lagrangianSky.clear();
    check(same_bits(realSpaceLightcone(noSky, table, BiasTable{zb, b}, 10.).sky,
                    realSpaceLightcone(masked, table, BiasTable{zb, b}, 10.).sky),
          "an empty one is accepted, and the correction does not read it");

    group("the lightcone Result: geometry, the configuration and its seed, the tracers, the profile, "
          "the distance table, the time");
    const std::vector<double> converted = toCartesian(sky, table);
    check(masked.geometry == Geometry::LightconeSky && box.geometry == Geometry::Box, "the geometry");
    check(masked.config.seed == 11 && masked.config.nRealizations == 2 &&
          masked.config.rejectCrossings && plain.config.rejectCrossings == false,
          "the configuration of the call");
    check(masked.tracersSky == sky && box.tracersSky.empty(), "tracersSky as given; none in a box");
    check(same_bits(masked.tracers, converted) && same_bits(plain.tracers, converted),
          "tracers: toCartesian of the sky array, the rows left out included");
    double zLo = kInf, zHi = -kInf;
    for (const std::size_t i : keep) {
      zLo = std::min(zLo, sky[3*i+2]);
      zHi = std::max(zHi, sky[3*i+2]);
    }
    const MpsProfile& profile = masked.mpsProfile;
    check(profile.redshift.size() == 1 && profile.count.size() == 1 && profile.count[0] == m &&
          profile.redshiftMin == zLo && profile.redshiftMax == zHi &&
          profile.representative == profile.mps[0] && profile.at(0.45) == profile.mps[0],
          "the profile of the kept tracers: one bin, its range, its representative value");
    check(box.mpsProfile.redshift.empty() && std::isnan(masked.mps) && box.mps == 20.,
          "a box has no profile, a lightcone no single mps");
    check(masked.distances && masked.distances->distanceAt(0.5) == table.distanceAt(0.5) &&
          !box.distances, "the distance table, in a lightcone result only");
    check(masked.elapsedSeconds > 0. && masked.elapsedSeconds < 600., "the elapsed time");
    check_throws([] { MpsProfile().at(0.5); }, "an empty profile raises");

    group("recomputeMeans gives the reconstruction's bits, from displacement and valid alone");
    Result rebuilt;
    rebuilt.nObjects = masked.nObjects;
    rebuilt.nRealizations = masked.nRealizations;
    rebuilt.geometry = Geometry::LightconeSky;
    rebuilt.displacement = masked.displacement;
    rebuilt.valid = masked.valid;
    rebuilt.tracers = masked.tracers;
    rebuilt.outsideMask = masked.outsideMask;
    rebuilt.outsideRedshiftCut = masked.outsideRedshiftCut;
    rebuilt.distances = std::make_shared<const DistanceTable>(table);
    recomputeMeans(rebuilt);
    check(same_bits(rebuilt.meanDisplacement, masked.meanDisplacement) &&
          rebuilt.validRealizations == masked.validRealizations &&
          same_bits(rebuilt.lagrangian, masked.lagrangian) &&
          same_bits(rebuilt.lagrangianSky, masked.lagrangianSky),
          "meanDisplacement, validRealizations, lagrangian and lagrangianSky");
    rebuilt.distances.reset();
    recomputeMeans(rebuilt);
    check(rebuilt.lagrangianSky.empty() && !rebuilt.lagrangian.empty(), "no table, no lagrangianSky");
    rebuilt.tracers.clear();
    recomputeMeans(rebuilt);
    check(rebuilt.lagrangian.empty() && same_bits(rebuilt.meanDisplacement, masked.meanDisplacement),
          "no tracers, no lagrangian");
    Result wrong = rebuilt;
    wrong.valid[3] = 2;
    check(throws_naming([&] { recomputeMeans(wrong); }, "every entry must be 0 or 1"), "a valid of 2");
    wrong = rebuilt;
    wrong.displacement.pop_back();
    check(throws_naming([&] { recomputeMeans(wrong); }, "displacement and valid hold"), "a short displacement");
    wrong = rebuilt;
    wrong.tracers.assign(3, 0.);
    check(throws_naming([&] { recomputeMeans(wrong); }, "tracers holds 3 entries"), "a short tracers");

    group("the lightcone catalogue: shift, factor, valid realizations, geometry, time");
    {
      const RealSpaceCatalog c = realSpaceLightcone(plain, table, BiasTable{zb, b}, 10.);
      std::vector<double> keptZ;
      for (const std::size_t i : keep) keptZ.push_back(sky[3*i+2]);
      std::size_t extrapolated = 0;
      const std::vector<double> factor = rsdFactor(keptZ, table, BiasTable{zb, b}, &extrapolated);
      bool factorRight = true, shiftRight = true, someShift = false;
      std::size_t kk = 0;
      for (std::size_t i = 0; i < n; ++i) {
        const bool isKept = kk < m && keep[kk] == i;
        factorRight = factorRight && (isKept ? same_double(c.factor[i], factor[kk]) : std::isnan(c.factor[i]));
        if (isKept) ++kk;
        if (std::isnan(c.sky[3*i+2])) {
          shiftRight = shiftRight && std::isnan(c.shift[i]);
          continue;
        }
        someShift = true;
        const double moved = table.distanceAt(c.sky[3*i+2]) - table.distanceAt(sky[3*i+2]);
        shiftRight = shiftRight && std::fabs(moved - c.shift[i]) < 1.e-6;
      }
      check(factorRight, "factor: rsdFactor at the redshift of each tracer kept, NaN for the others");
      check(shiftRight && someShift, "shift: the comoving distance moved, NaN where nothing moved");
      check(c.validRealizations == plain.validRealizations && c.geometry == Geometry::LightconeSky &&
            c.elapsedSeconds > 0., "validRealizations copied, the geometry, the time");
      check(c.shift.size() == n && c.factor.size() == n, "one entry per tracer");
      std::vector<double> shifts = c.shift;
      for (double& v : shifts) if (std::isnan(v)) v = 0.;
      const std::vector<double> moved = shiftRadially(plain.tracers, shifts);
      bool cartesianRight = true;
      for (std::size_t i = 0; i < n; ++i)
        for (int k = 0; k < 3; ++k)
          cartesianRight = cartesianRight && (std::isnan(c.shift[i]) ? std::isnan(c.cartesian[3*i+k])
                                                                     : same_double(c.cartesian[3*i+k], moved[3*i+k]));
      check(cartesianRight, "cartesian: shiftRadially of the tracer by its shift, bit for bit; NaN rows elsewhere");
    }

    group("IDs: the reconstructions set none; realSpaceLightcone and realSpaceBox copy them, compute the "
          "same, and refuse malformed ones");
    {
      check(masked.ids.empty() && plain.ids.empty() && box.ids.empty(),
            "the reconstruction functions leave ids empty");
      std::vector<std::int64_t> ids(n);
      for (std::size_t i = 0; i < n; ++i) ids[i] = 1000 - 3 * (std::int64_t)i;
      Result withIds = plain, boxWithIds = box;
      withIds.ids = ids;
      boxWithIds.ids = ids;
      const RealSpaceCatalog c = realSpaceLightcone(withIds, table, BiasTable{zb, b}, 10.);
      const RealSpaceCatalog without = realSpaceLightcone(plain, table, BiasTable{zb, b}, 10.);
      check(c.ids == ids && without.ids.empty(), "realSpaceLightcone copies the IDs, or none");
      check(same_bits(c.cartesian, without.cartesian) && same_bits(c.sky, without.sky) &&
            same_bits(c.shift, without.shift) && c.status == without.status,
            "realSpaceLightcone computes the same with and without IDs");
      const RealSpaceCatalog cb = realSpaceBox(boxWithIds, 2, 0.5, table, 1.5, 10.);
      const RealSpaceCatalog withoutB = realSpaceBox(box, 2, 0.5, table, 1.5, 10.);
      check(cb.ids == ids && withoutB.ids.empty() && same_bits(cb.cartesian, withoutB.cartesian),
            "realSpaceBox copies the IDs, and computes the same");
      Result shortIds = plain, boxTwice = box;
      shortIds.ids = {1, 2};
      boxTwice.ids = ids;
      boxTwice.ids[7] = boxTwice.ids[3];
      check(throws_naming([&] { realSpaceLightcone(shortIds, table, BiasTable{zb, b}, 10.); },
                          "ids holds 2 entries for " + std::to_string(n) +
                          " objects; give one per object, or none"),
            "realSpaceLightcone refuses IDs of the wrong length");
      check(throws_naming([&] { realSpaceBox(boxTwice, 2, 0.5, table, 1.5, 10.); },
                          "ids holds " + std::to_string(ids[3]) + " twice, at entries 3 and 7; each object "
                          "needs its own ID"),
            "realSpaceBox refuses a repeated ID");
    }

    group("the correction's report: b(z) extrapolated, then the line of the call; Detailed adds the "
          "breakdown; Silent nothing");
    {
      const std::vector<double> narrowZ {0.35, 0.55}, narrowB {1.2, 1.6};
      std::ostringstream normal, detailedText;
      CorrectionConfig c;
      c.log = &normal;
      const RealSpaceCatalog cat = realSpaceLightcone(masked, table, BiasTable{narrowZ, narrowB}, 10., c);
      std::size_t keptOutside = 0;
      for (const std::size_t i : keep) keptOutside += sky[3*i+2] < 0.35 || sky[3*i+2] > 0.55;
      std::ostringstream time;
      time << std::fixed << std::setprecision(2) << cat.elapsedSeconds;
      const std::size_t u = uncorrected_of(cat).size();
      const std::string expected =
        "otswap: b(z) extrapolated at " + std::to_string(keptOutside) + " of " + std::to_string(m) +
        " redshifts, outside the bias table's range [0.35, 0.55]\n"
        "otswap: realSpaceLightcone: corrected " + std::to_string(n - u) + " of " + std::to_string(n) +
        " tracers in " + time.str() + " s; " + std::to_string(u) + " left uncorrected\n";
      check(normal.str() == expected && cat.nExtrapolated == keptOutside && keptOutside > 0,
            "Normal: " + normal.str());
      c.log = &detailedText;
      c.verbosity = Verbosity::Detailed;
      const RealSpaceCatalog cat2 = realSpaceLightcone(masked, table, BiasTable{narrowZ, narrowB}, 10., c);
      std::size_t moved = 0;
      for (std::size_t i = 0; i < n; ++i)
        moved += !std::isnan(cat2.sky[3*i+2]) && masked.validRealizations[i] == 0;
      const std::string breakdown =
        "otswap: corrected " + std::to_string(n - u) + " tracers, " + std::to_string(moved) +
        " of them moved with the average of their neighbours (no valid realization)\n"
        "otswap: left " + std::to_string(u) + " uncorrected: " + std::to_string(n - m) +
        " left out of the reconstruction, " + std::to_string(u - (n - m)) +
        " with no valid tracer within 3 sigma\n";
      check(detailedText.str().find(breakdown) != std::string::npos && lines(detailedText.str()) == 4 &&
            moved > 0, "Detailed: " + detailedText.str());
      c.verbosity = Verbosity::Silent;
      check(captured_clog([&] { realSpaceLightcone(masked, table, BiasTable{narrowZ, narrowB}, 10., c); }).empty(),
            "Silent writes nothing, the count is still kept");
      CorrectionConfig boxConfig;
      std::ostringstream boxText;
      boxConfig.log = &boxText;
      const Result boxResult = reconstructBox(converted, {}, 20., config);
      const RealSpaceCatalog bc = realSpaceBox(boxResult, 2, 0.5, table, 1.5, 10., boxConfig);
      check(lines(boxText.str()) == 1 && boxText.str().find("otswap: realSpaceBox: corrected ") == 0 &&
            bc.nExtrapolated == 0, "a box: one line: " + boxText.str());
      CorrectionConfig weighted;
      weighted.weightByRealizations = true;
      weighted.verbosity = Verbosity::Silent;
      check(!same_bits(realSpaceLightcone(masked, table, BiasTable{zb, b}, 10., weighted).sky,
                       realSpaceLightcone(masked, table, BiasTable{zb, b}, 10., c).sky),
            "weightByRealizations is read from the configuration");
    }

    group("tracers left out of a lightcone: converted when their redshift lies in the table, NaN "
          "otherwise");
    {
      const DistanceTable shortTable(0.3, 0.7, -1., 0., 0., 0.65, 4000);
      Config quiet = config;
      const Result r = reconstructLightcone(sky, randomsSky, 800., 1, shortTable, quiet, RedshiftCut{0.2, 0.6});
      bool right = true;
      std::size_t beyond = 0, convertible = 0;
      for (std::size_t i = 0; i < n; ++i) {
        const double z = sky[3*i+2];
        const double* t = &r.tracers[3*i];
        if (z > 0.65) {
          ++beyond;
          right = right && std::isnan(t[0]) && std::isnan(t[1]) && std::isnan(t[2]);
        }
        else {
          if (z > 0.6) ++convertible;
          const std::vector<double> one = toCartesian({sky[3*i], sky[3*i+1], z}, shortTable);
          right = right && same_double(t[0], one[0]) && same_double(t[1], one[1]) && same_double(t[2], one[2]);
        }
      }
      check(right && beyond > 0 && convertible > 0,
            "rows beyond the table NaN, the others toCartesian's, cut or not");
    }

    group("a declination outside [-pi/2, pi/2] is refused, with or without a mask; pi/2 is accepted");
    const double above = std::nextafter(kPi / 2., 2.);
    std::vector<double> bad = sky;
    bad[3*7+1] = above;
    std::vector<double> badRandoms = randomsSky;
    badRandoms[3*9+1] = -above;
    check(throws_naming([&] { reconstructLightcone(bad, randomsSky, 800., 1, table, config); },
                        "the tracer sky array holds a declination of 1.570796 at object 7 (from 0), outside [-pi/2, pi/2]"),
          "the sky overload, tracers");
    check(throws_naming([&] { reconstructLightcone(sky, badRandoms, 800., 1, table, config); },
                        "the random sky array holds a declination of -1.570796 at object 9 (from 0)"),
          "the sky overload, randoms");
    check(throws_naming([&] { reconstructLightcone(sky, badRandoms, mask, 1, table, config); },
                        "the random sky array holds a declination"), "the sky mask overload");
    check(throws_naming([&] { toCartesian(bad, table); }, "the sky array holds a declination"), "toCartesian");
    const std::vector<double> poles {1., kPi / 2., 0.5, 2., -kPi / 2., 0.5};
    bool accepted = true;
    try {
      toCartesian(poles, table);
    }
    catch (const Error&) {
      accepted = false;
    }
    check(accepted, "the poles themselves are accepted");
  }

  {
    group("lagrangianSky: a mean position below the table's smallest distance has a NaN redshift and "
          "keeps its right ascension and declination");
    // Every object in a shell 0.2 Mpc/h thick at the table's lower end: the
    // mean of matched randoms lies on a chord, closer to the observer.
    const DistanceTable shell(0.3, 0.7, -1., 0., 0.5, 0.6, 2000);
    const DistanceTable fromZero(0.3, 0.7, -1., 0., 0., 0.6, 2000);
    const std::vector<double> sky = sky_points(600, 0.5, 0.5001, rng);
    const std::vector<double> randomsSky = sky_points(2400, 0.5, 0.5001, rng);
    Config config;
    config.nRealizations = 4;
    config.seed = 5;
    config.verbosity = Verbosity::Silent;
    const Result r = reconstructLightcone(sky, randomsSky, 800., 1, shell, config);
    const std::vector<double> cart = toCartesian(sky, shell);
    std::size_t below = 0;
    bool kept = true, raises = true;
    for (std::size_t i = 0; i < 600; ++i) {
      const std::vector<double> at {cart[3*i] + r.meanDisplacement[3*i],
                                    cart[3*i+1] + r.meanDisplacement[3*i+1],
                                    cart[3*i+2] + r.meanDisplacement[3*i+2]};
      const std::vector<double> s = toSky(at, fromZero);
      const double* l = &r.lagrangianSky[3*i];
      if (s[2] < 0.5) {
        ++below;
        kept = kept && std::isnan(l[2]) && same_double(l[0], s[0]) && same_double(l[1], s[1]);
        raises = raises && throws_naming([&] { toSky(at, shell); }, "covering a wider redshift range");
      }
      else {
        kept = kept && same_double(l[0], s[0]) && same_double(l[1], s[1]) && std::isfinite(l[2]);
      }
    }
    check(below > 0 && below < 600, std::to_string(below) + " of 600 below the table");
    check(kept, "their redshift NaN, right ascension and declination as toSky's; the rest finite");
    check(raises, "toSky itself raises for them, suggesting a wider table");
  }

  group("messages number objects, entries and components from 0, and say so");
  {
    const DistanceTable table = linear_table(1.5, 0.8);
    auto message = [] (auto&& f) {
      try { f(); }
      catch (const Error& e) { return std::string(e.what()); }
      return std::string();
    };
    const double inf = std::numeric_limits<double>::infinity();
    check(message([&] { axisProjection({0., 0., 0., 1., inf, 0.}, 0); }) ==
            "the displacement array holds an infinite value at entry 4 (from 0), in object 1 (from 0)",
          "an infinite displacement: the entry and the object");
    check(message([&] { radialProjection({0., 0., 0., 1., 0., 0.}, {1., 0., 0., 0., 0., 0.}); }) ==
            "object 1 (from 0) is at the origin, or too far from it for its distance to be finite; its line "
            "of sight is undefined",
          "a position at the origin: the object");
    check(message([&] { toSky({1., 0., 0., 0., 0., inf}, table); }) ==
            "object 1 (from 0) of the Cartesian array: component 2 (from 0) is infinite",
          "toSky: the object and the component");
    check(message([&] { toCartesian({0., 0., 0.5, 0., 0., 9.}, table); })
            .rfind("object 1 (from 0) of the sky array: ", 0) == 0,
          "toCartesian: the object whose redshift the table does not cover");
    check(message([&] { skyToRadians({0., 10., 0.5, 0., 95., 0.5}); }) ==
            "the sky array holds a declination of 95.000000 degrees at object 1 (from 0), outside [-90, 90]",
          "skyToRadians: the object of the declination in degrees");
  }

  return report("test_rsd");
}

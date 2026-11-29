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
 *  @file tests/test_reconstruct.cpp
 *
 *  @brief The guarantees the reconstruction states: a valid permutation,
 *  a cost that never rises, a known optimum found, and a result that a
 *  seed pins down whatever the thread count.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include <meshsearch/MeshGrid.h>

#include "otswap/Random.h"

#include "detmath.h"
#include "internal.h"
#include "check.h"

using namespace otswap;

namespace {

  // A cube of nSide^3 lattice sites, jittered so that no two tracers
  // coincide and the neighbour lookup has a well-defined answer.
  std::vector<double> lattice (const unsigned nSide, const double spacing,
                               const double jitter, const unsigned seed)
  {
    std::mt19937 rng(seed);
    std::vector<double> out;
    out.reserve(3ull * nSide * nSide * nSide);

    for (unsigned i = 0; i < nSide; ++i)
      for (unsigned j = 0; j < nSide; ++j)
        for (unsigned k = 0; k < nSide; ++k) {
          out.push_back(i * spacing + uniformReal(rng, -jitter, jitter));
          out.push_back(j * spacing + uniformReal(rng, -jitter, jitter));
          out.push_back(k * spacing + uniformReal(rng, -jitter, jitter));
        }

    return out;
  }

  template <typename F>
  bool message_contains (F&& f, const std::string& text)
  {
    try {
      f();
    }
    catch (const Error& e) {
      return std::string(e.what()).find(text) != std::string::npos;
    }
    return false;
  }

  double total_cost (const Result& r, const unsigned rec)
  {
    const std::size_t base = 3 * (std::size_t)rec * r.nObjects;
    double sum = 0.;
    for (std::size_t i = 0; i < r.nObjects; ++i)
      for (int c = 0; c < 3; ++c) {
        const double d = r.displacement[base + 3*i + c];
        sum += d*d;
      }
    return sum;
  }

  /// The random matched in displacement d ([realization][object]): the
  /// tracer plus its displacement, the random within rounding.
  std::array<double, 3> matched (const Result& r, const std::size_t d)
  {
    const std::size_t i = d % r.nObjects;
    return {r.tracers[3*i] + r.displacement[3*d], r.tracers[3*i+1] + r.displacement[3*d+1],
            r.tracers[3*i+2] + r.displacement[3*d+2]};
  }

}

int main ()
{
  const unsigned nSide = 8;                       // 512 objects, above the 114 floor
  const double spacing = 10.;
  const std::vector<double> tracers = lattice(nSide, spacing, 1.0, 11);
  const std::size_t nObjects = tracers.size() / 3;

  group("a catalog below the neighbour floor is refused, loudly");
  {
    const std::vector<double> tiny(3 * 50, 0.);
    Config c;
    c.nRealizations = 1;
    check_throws([&] { reconstructBox(tiny, {}, spacing, c); },
                 "fewer objects than the neighbourhood needs raises");
  }

  group("malformed input is refused before any work is done");
  {
    Config c;
    c.nRealizations = 1;
    check_throws([&] { reconstructBox({}, {}, spacing, c); }, "an empty tracer array");
    check_throws([&] { reconstructBox({1., 2.}, {}, spacing, c); },
                 "a tracer array whose size is not a multiple of three");
    check_throws([&] { reconstructBox(tracers, {}, 0., c); },
                 "a non-positive mean particle separation");
    check_throws([&] { reconstructBox(tracers, {}, -1., c); }, "a negative separation");

    std::vector<double> nonFinite = tracers;
    nonFinite[7] = std::nan("");
    check_throws([&] { reconstructBox(nonFinite, {}, spacing, c); },
                 "a non-finite coordinate");

    Config two;
    two.nRealizations = 2;
    check_throws([&] { reconstructBox(tracers, tracers, spacing, two); },
                 "randoms too few for the realizations requested");
  }

  group("an error of the neighbour search reaches the caller as an Error, meshsearch's nested in it");
  {
    // A cell of 1e-12 mps: the tracer grid would need far more cells along
    // an axis than it can count, and refuses before allocating anything.
    Config c;
    c.nRealizations = 1;
    c.cellSize = 1.e-12;
    check_nested<meshsearch::Error>([&] { reconstructBox(tracers, {}, spacing, c); },
                                    "meshsearch: ", "reconstructBox with the mps");
    check_nested<meshsearch::Error>([&] { reconstructBox(tracers, {}, c); },
                                    "meshsearch: ", "reconstructBox without the mps");
    try {
      reconstructBox(tracers, {}, spacing, c);
    }
    catch (const Error& e) {
      const std::string file = e.file();
      check(file.size() >= 15 && file.compare(file.size() - 15, 15, "Reconstruct.cpp") == 0,
            "the Error carries the location of the rethrow, in Reconstruct.cpp; got " + file);
    }
  }

  group("the matching is a permutation: every random is used at most once");
  {
    Config c;
    c.nRealizations = 3;
    c.seed = 2024;
    c.convergence = 1.e-2;

    // One lattice per realization, each with its own jitter, so that no
    // two randoms in the supply share a position and a repeated position
    // in the output can only mean a repeated match.
    std::vector<double> supply;
    for (unsigned r = 0; r < c.nRealizations; ++r) {
      const std::vector<double> block = lattice(nSide, spacing, 4.0, 99 + r);
      supply.insert(supply.end(), block.begin(), block.end());
    }

    const Result result = reconstructBox(tracers, supply, spacing, c);

    check(result.nObjects == nObjects, "the result reports the object count");
    check(result.nRealizations == 3, "the result reports the realization count");
    check(result.displacement.size() == 3 * 3 * nObjects, "displacement has the stated size");
    check(result.tracers.size() == 3 * nObjects, "tracers has the stated size");
    check(result.meanDisplacement.size() == 3 * nObjects,
          "meanDisplacement has the stated size");
    check(result.validRealizations.size() == nObjects,
          "validRealizations has the stated size");
    check(result.valid.size() == 3 * nObjects, "valid has the stated size");

    for (const std::uint8_t v : result.valid)
      check(v == 1, "every displacement is valid before a filter is applied");
    for (const unsigned v : result.validRealizations)
      check(v == 3, "every object counts every realization before a filter is applied");

    // Without a filter the mean is over every realization, summed in
    // realization order.
    bool plainMean = true;
    for (std::size_t i = 0; i < nObjects; ++i)
      for (int k = 0; k < 3; ++k) {
        double sum = 0.;
        for (unsigned rec = 0; rec < 3; ++rec)
          sum += result.displacement[3 * ((std::size_t)rec * nObjects + i) + k];
        if (result.meanDisplacement[3*i+k] != sum / 3.) plainMean = false;
      }
    check(plainMean, "the mean displacement is the plain mean over the realizations");

    for (unsigned rec = 0; rec < 3; ++rec) {
      std::set<std::array<double, 3>> used;
      for (std::size_t i = 0; i < nObjects; ++i)
        used.insert(matched(result, (std::size_t)rec * nObjects + i));
      check(used.size() == nObjects,
            "no random is matched to two tracers within a realization");
    }
  }

  group("with one realization the mean displacement is that realization");
  {
    Config c;
    c.nRealizations = 1;
    c.seed = 7;
    const Result result = reconstructBox(tracers, {}, spacing, c);

    for (std::size_t i = 0; i < nObjects; ++i)
      for (int k = 0; k < 3; ++k)
        check_close(result.meanDisplacement[3*i+k], result.displacement[3*i+k], 1.e-12,
                    "with one realization the mean is that realization");
  }

  group("the total cost never rises across a sweep, and the loop terminates");
  {
    Config c;
    c.nRealizations = 2;
    c.seed = 31337;
    c.convergence = 1.e-3;

    const std::vector<double> mps(nObjects, spacing);
    std::vector<std::vector<double>> trace;

    internal::reconstruct(tracers, {}, mps, spacing, c,
                          internal::check_config(c), nullptr, &trace);

    check(trace.size() == 2, "each realization reports its sweeps");

    for (const auto& perRealization : trace) {
      check(!perRealization.empty(), "at least one sweep ran");
      for (std::size_t s = 1; s < perRealization.size(); ++s)
        check(perRealization[s] <= perRealization[s-1] + 1.e-9 * perRealization[0],
              "the mean cost does not rise from one sweep to the next");
    }
  }

  group("a tighter convergence never leaves a worse matching");
  {
    Config loose, tight;
    loose.nRealizations = tight.nRealizations = 1;
    loose.seed = tight.seed = 555;
    loose.convergence = 5.e-2;
    tight.convergence = 1.e-4;

    const Result a = reconstructBox(tracers, {}, spacing, loose);
    const Result b = reconstructBox(tracers, {}, spacing, tight);

    check(total_cost(b, 0) <= total_cost(a, 0),
          "the tighter run ends at or below the looser one");
  }

  group("a configuration with a known optimum is approached, to a local optimum");
  {
    // The randoms are the tracers themselves, so the optimal assignment
    // is the identity and its cost is exactly zero: the answer is known
    // in advance and the search can be measured against it.
    //
    // 4-opt local search need not reach it: the loop ends when a sweep
    // changes few enough pairs, which a matching that is not optimal can
    // satisfy. What is checked here is what the algorithm guarantees: a
    // large, monotone reduction towards the known answer, and a majority
    // of pairs recovered exactly.
    Config c;
    c.nRealizations = 1;
    c.seed = 4;
    c.convergence = 1.e-4;

    const std::vector<double> mps(nObjects, spacing);
    std::vector<std::vector<double>> trace;
    const Result result =
      internal::reconstruct(tracers, tracers, mps, spacing, c, 4, nullptr, &trace);

    const double seeded = trace[0].front();
    const double reached = total_cost(result, 0) / (double)nObjects;

    check(reached < 0.1 * seeded,
          "the search removes over nine tenths of the cost it started with");
    check(reached < 0.5 * spacing * spacing,
          "it ends well below the squared mean separation");
    check(trace[0].back() <= trace[0].front(),
          "and it never ends above where it started");

    std::size_t exact = 0;
    for (std::size_t i = 0; i < nObjects; ++i) {
      double d = 0.;
      for (int k = 0; k < 3; ++k) {
        const double e = result.displacement[3*i+k];
        d += e*e;
      }
      if (d == 0.) ++exact;
    }
    check(exact > nObjects / 2, "more than half the tracers find their own copy");
  }

  group("a seed pins the result down, and the thread count does not move it");
  {
    Config c;
    c.nRealizations = 4;
    c.seed = 98765;
    c.convergence = 1.e-3;

#ifdef _OPENMP
    const int restore = omp_get_max_threads();
    omp_set_num_threads(1);
#endif
    const Result one = reconstructBox(tracers, {}, spacing, c);

#ifdef _OPENMP
    omp_set_num_threads(4);
#endif
    const Result many = reconstructBox(tracers, {}, spacing, c);

#ifdef _OPENMP
    omp_set_num_threads(restore);
#endif

    check(one.displacement == many.displacement,
          "the displacements are bit-identical at one and four threads");
    check(one.meanDisplacement == many.meanDisplacement,
          "the mean displacement is bit-identical at one and four threads");

    const Result again = reconstructBox(tracers, {}, spacing, c);
    check(one.displacement == again.displacement, "the same seed repeats exactly");

    // The same with randoms given, so that their assignment to
    // realizations is drawn too.
    std::vector<double> supply;
    for (unsigned r = 0; r < c.nRealizations + 1; ++r) {
      const std::vector<double> block = lattice(nSide, spacing, 4.0, 300 + r);
      supply.insert(supply.end(), block.begin(), block.end());
    }
#ifdef _OPENMP
    omp_set_num_threads(1);
#endif
    const Result givenOne = reconstructBox(tracers, supply, spacing, c);
#ifdef _OPENMP
    omp_set_num_threads(4);
#endif
    const Result givenMany = reconstructBox(tracers, supply, spacing, c);
#ifdef _OPENMP
    omp_set_num_threads(restore);
#endif
    check(givenOne.displacement == givenMany.displacement,
          "with randoms given, the result is bit-identical at one and four threads");

    Config other = c;
    other.seed = 98766;
    const Result different = reconstructBox(tracers, {}, spacing, other);
    check(one.displacement != different.displacement, "a different seed gives a different run");
  }

  group("the cell size affects speed only, never the result");
  {
    Config c;
    c.nRealizations = 2;
    c.seed = 4321;

    std::vector<double> supply;
    for (unsigned r = 0; r < c.nRealizations; ++r) {
      const std::vector<double> block = lattice(nSide, spacing, 4.0, 500 + r);
      supply.insert(supply.end(), block.begin(), block.end());
    }

    const DistanceTable distances(0.3, 0.7, -1., 0., 0., 1.5, 4000);
    std::mt19937 rng(77);
    std::vector<double> sky(3 * 1200), randomSky(3 * 2400);
    for (std::vector<double>* s : {&sky, &randomSky})
      for (std::size_t i = 0; i < s->size(); i += 3) {
        (*s)[i]   = uniformReal(rng, 0.2, 0.6);
        (*s)[i+1] = uniformReal(rng, -0.2, 0.2);
        (*s)[i+2] = uniformReal(rng, 0.5, 0.9);
      }

    c.cellSize = 4.;
    const Result boxRef = reconstructBox(tracers, {}, spacing, c);
    const Result givenRef = reconstructBox(tracers, supply, spacing, c);
    const Result coneRef = reconstructLightcone(sky, randomSky, 1500., 3, distances, c);

    for (const double cellSize : {1., 2., 8.}) {
      c.cellSize = cellSize;
      const std::string at = " at cell size " + std::to_string((int)cellSize) + " as at 4";
      const Result box = reconstructBox(tracers, {}, spacing, c);
      const Result given = reconstructBox(tracers, supply, spacing, c);
      const Result cone = reconstructLightcone(sky, randomSky, 1500., 3, distances, c);
      check(box.displacement == boxRef.displacement,
            "box, generated randoms: the same result" + at);
      check(given.displacement == givenRef.displacement,
            "box, randoms given: the same result" + at);
      check(cone.displacement == coneRef.displacement,
            "lightcone: the same result" + at);
    }
  }

  group("randoms outside the bounding box of the tracers are accepted");
  {
    // The randoms reach a full spacing beyond the tracers on every side.
    Config c;
    c.seed = 8080;
    c.nRealizations = 2;
    std::vector<double> wide;
    std::mt19937 rng(17);
    const double lo = -1.5 * spacing, hi = (nSide + 0.5) * spacing;
    for (std::size_t i = 0; i < 2 * nObjects; ++i)
      for (int k = 0; k < 3; ++k) wide.push_back(uniformReal(rng, lo, hi));

    Result r;
    bool ran = true;
    try {
      r = reconstructBox(tracers, wide, spacing, c);
    }
    catch (const Error&) {
      ran = false;
    }
    check(ran, "a box reconstruction with such randoms runs");

    if (ran)
      for (unsigned rec = 0; rec < 2; ++rec) {
        std::set<std::array<double, 3>> used;
        for (std::size_t i = 0; i < nObjects; ++i)
          used.insert(matched(r, (std::size_t)rec * nObjects + i));
        check(used.size() == nObjects, "and its matching is a permutation");
      }
  }

  group("mps(z) on a synthetic catalog recovers the density it was built from");
  {
    // A shell of constant comoving number density, so that every bin must
    // return the same mean particle separation, n^(-1/3).
    const DistanceTable distances(0.3, 0.7, -1., 0., 0., 1.5, 4000);

    const double skyAreaDeg2 = 2000.;
    const double fullSky = 4. * 3.14159265358979323846 * (180./3.14159265358979323846)
                              * (180./3.14159265358979323846);
    const double skyFraction = skyAreaDeg2 / fullSky;

    const unsigned nBins = 6;
    const double zLo = 0.4, zHi = 1.0;
    const double step = (zHi - zLo) / nBins;
    const double density = 2.e-3;                 // objects per (Mpc/h)^3

    std::vector<double> sky;
    std::mt19937 rng(5);

    for (unsigned b = 0; b < nBins; ++b) {
      const double lo = zLo + b*step, hi = zLo + (b+1)*step;
      const double dLo = distances.distanceAt(lo), dHi = distances.distanceAt(hi);
      const double volume = skyFraction * (4.*3.14159265358979323846/3.)
                            * (dHi*dHi*dHi - dLo*dLo*dLo);
      const unsigned count = (unsigned)(density * volume);

      for (unsigned i = 0; i < count; ++i) {
        const double t = (i + 0.5) / (double)count;
        sky.push_back(uniformReal(rng, 0., 1.));
        sky.push_back(uniformReal(rng, -0.1, 0.1));
        sky.push_back(lo + t * (hi - lo));
      }
    }

    // Pin the observed range so the measured bin edges are the intended
    // ones; without this the first and last bin would be shifted.
    sky[2] = zLo;
    sky[sky.size()-1] = zHi;

    const MpsProfile profile =
      internal::mps_profile(sky, skyAreaDeg2, nBins, distances);

    const double expected = std::pow(density, -1./3.);
    check(profile.mps.size() == nBins, "one node per bin");
    for (unsigned b = 0; b < nBins; ++b)
      check_close(profile.mps[b], expected, 0.02 * expected,
                  "the recovered separation matches the density it was built from");

    const double rep = internal::representative(profile);
    check(rep == profile.representative, "the profile carries its representative value");
    check_close(rep, expected, 0.02 * expected,
                "the representative separation is that same value");
  }

  group("an under-populated redshift bin is refused, naming the bin and the count");
  {
    const DistanceTable distances(0.3, 0.7, -1., 0., 0., 2., 2000);

    std::vector<double> sky;
    for (unsigned i = 0; i < 400; ++i) {
      sky.push_back(0.1);
      sky.push_back(0.);
      sky.push_back(0.5 + 0.5 * (double)i / 400.);
    }

    // 400 tracers over 40 bins leaves 10 per bin, far below the floor.
    check_throws([&] { internal::mps_profile(sky, 1000., 40, distances); },
                 "a thinly populated bin raises");

    try {
      internal::mps_profile(sky, 1000., 40, distances);
    }
    catch (const Error& e) {
      const std::string message = e.what();
      check(message.find("bin 0") != std::string::npos, "the message names the bin");
      check(message.find("supports at most") != std::string::npos,
            "the message says how many bins the catalog supports");
    }

    throws_with([&] { internal::mps_profile(sky, 1000., 0, distances); },
                "the number of redshift bins is 0; it must be at least 1", "zero bins raise");
    check_throws([&] { internal::mps_profile(sky, -1., 4, distances); },
                 "a non-positive sky area raises");
    check_throws([&] { internal::mps_profile(sky, 1.e9, 4, distances); },
                 "a sky area beyond the whole sky raises");
  }

  group("the lightcone entry points run, and agree with each other");
  {
    const DistanceTable distances(0.3, 0.7, -1., 0., 0., 1.5, 4000);

    const double skyAreaDeg2 = 1500.;
    const unsigned nBins = 4;
    const double zLo = 0.5, zHi = 0.9;

    // 1600 tracers over four bins leaves 400 in each, above the floor.
    const std::size_t nLc = 1600;
    std::mt19937 rng(21);

    std::vector<double> sky(3 * nLc);
    for (std::size_t i = 0; i < nLc; ++i) {
      sky[3*i]   = uniformReal(rng, 0.2, 0.6);
      sky[3*i+1] = uniformReal(rng, -0.2, 0.2);
      sky[3*i+2] = zLo + (zHi - zLo) * (double)i / (double)(nLc - 1);
    }

    std::vector<double> randomSky(3 * nLc);
    for (std::size_t i = 0; i < nLc; ++i) {
      randomSky[3*i]   = uniformReal(rng, 0.2, 0.6);
      randomSky[3*i+1] = uniformReal(rng, -0.2, 0.2);
      randomSky[3*i+2] = uniformReal(rng, zLo, zHi);
    }

    Config c;
    c.nRealizations = 1;
    c.seed = 606;
    c.convergence = 1.e-2;

    const Result fromSky =
      reconstructLightcone(sky, randomSky, skyAreaDeg2, nBins, distances, c);

    check(fromSky.nObjects == nLc, "the sky overload reports the object count");
    check(fromSky.displacement.size() == 3 * nLc, "and returns a field of the right size");

    // toCartesian is the conversion the sky overload performs.
    const std::vector<double> cart = toCartesian(sky, distances);
    const std::vector<double> randomCart = toCartesian(randomSky, distances);

    bool sameConversion = true;
    for (std::size_t i = 0; i < nLc; ++i) {
      double x, y, z;
      internal::to_cartesian(sky[3*i], sky[3*i+1], distances.distanceAt(sky[3*i+2]), x, y, z);
      if (x != cart[3*i] || y != cart[3*i+1] || z != cart[3*i+2]) sameConversion = false;
    }
    check(sameConversion, "toCartesian is the per-object conversion, bit for bit");

    // Exactly a permutation: the seeding pass pairs every tracer.
    std::set<std::array<double, 3>> used;
    for (std::size_t i = 0; i < nLc; ++i)
      used.insert(matched(fromSky, i));
    check(used.size() == nLc, "the lightcone matching is a permutation too");

    check_throws([&] {
      reconstructLightcone(cart, randomCart, skyAreaDeg2, 20, c);
    }, "too many bins for the catalog raises, in the Cartesian overload too");

    // Randoms spread wider on the sky and deeper in redshift than the
    // tracers, so that many lie outside the bounding box of the tracers.
    std::vector<double> wideSky(3 * nLc);
    for (std::size_t i = 0; i < nLc; ++i) {
      wideSky[3*i]   = uniformReal(rng, 0.1, 0.7);
      wideSky[3*i+1] = uniformReal(rng, -0.3, 0.3);
      wideSky[3*i+2] = uniformReal(rng, zLo - 0.05, zHi + 0.05);
    }
    bool wideRan = true;
    try {
      const Result wide = reconstructLightcone(sky, wideSky, skyAreaDeg2, nBins, distances, c);
      std::set<std::array<double, 3>> wideUsed;
      for (std::size_t i = 0; i < nLc; ++i)
        wideUsed.insert(matched(wide, i));
      check(wideUsed.size() == nLc, "a lightcone with randoms outside the tracers' box matches a permutation");
    }
    catch (const Error&) {
      wideRan = false;
    }
    check(wideRan, "a lightcone with randoms outside the bounding box of the tracers runs");

    const DistanceTable narrow(0.3, 0.7, -1., 0., 0.6, 0.8, 500);
    check_throws([&] {
      reconstructLightcone(sky, randomSky, skyAreaDeg2, nBins, narrow, c);
    }, "redshifts outside the distance table raise");

    group("a redshift outside the distance table names the tracer or random and its row in the input array");
    {
      // The cut drops the first 80 tracers and the first 10 randoms, among
      // others, so a row counted after the selection would differ from the
      // input row.
      const RedshiftCut cut {0.52, 2.};
      std::vector<double> randoms = randomSky;
      randoms.insert(randoms.end(), randomSky.begin(), randomSky.end());
      for (std::size_t i = 0; i < 10; ++i) randoms[3*i+2] = 0.3;
      const std::string range = " is outside the tabulated range [" + std::to_string(0.) + ", " +
                                std::to_string(1.5) + "]; the redshifts of the tracers and randoms kept "
                                "must lie in the distance table";

      std::vector<double> farRandoms = randoms;
      farRandoms[3*20+2] = 1.6;
      throws_with([&] {
        reconstructLightcone(sky, farRandoms, skyAreaDeg2, nBins, distances, c, cut);
      }, "the random in row 20 (from 0) of the random sky array: the redshift " + std::to_string(1.6) + range,
         "a random beyond the table, after dropped rows");

      std::vector<double> farTracers = sky;
      farTracers[3*1500+2] = 1.6;
      throws_with([&] {
        reconstructLightcone(farTracers, randoms, skyAreaDeg2, nBins, distances, c, cut);
      }, "the tracer in row 1500 (from 0) of the tracer sky array: the redshift " + std::to_string(1.6) + range,
         "a tracer beyond the table, after dropped rows");
      const std::string tracersOnly = " is outside the tabulated range [" + std::to_string(0.) + ", " +
                                      std::to_string(1.5) + "]; the redshifts of the tracers kept "
                                      "must lie in the distance table";
      throws_with([&] {
        measureMpsProfile(farTracers, skyAreaDeg2, nBins, distances, cut);
      }, "the tracer in row 1500 (from 0) of the tracer sky array: the redshift " + std::to_string(1.6) +
         tracersOnly, "measureMpsProfile gives the same message, naming the tracers only");
    }

    group("an error of the neighbour search reaches the caller of every lightcone overload as an Error");
    Config fine = c;
    fine.cellSize = 1.e-12;
    const Mask fullSky(std::vector<double>(12, 1.), PixelOrdering::Ring);
    check_nested<meshsearch::Error>([&] {
      reconstructLightcone(sky, randomSky, skyAreaDeg2, nBins, distances, fine);
    }, "meshsearch: ", "the sky overload with the sky area");
    check_nested<meshsearch::Error>([&] {
      reconstructLightcone(cart, randomCart, skyAreaDeg2, nBins, fine);
    }, "meshsearch: ", "the Cartesian overload with the sky area");
    check_nested<meshsearch::Error>([&] {
      reconstructLightcone(sky, randomSky, fullSky, nBins, distances, fine);
    }, "meshsearch: ", "the sky overload with a mask");
    check_nested<meshsearch::Error>([&] {
      reconstructLightcone(cart, randomCart, fullSky, nBins, fine);
    }, "meshsearch: ", "the Cartesian overload with a mask");

    group("the Cartesian overloads: a profile in distance, measureMpsProfile's; the table fills the "
          "redshifts only; pointToSky gives the angles and distances");
    {
      const auto bits = [] (const std::vector<double>& a, const std::vector<double>& b) {
        return a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0;
      };
      const Result bare = reconstructLightcone(cart, randomCart, skyAreaDeg2, nBins, c);
      const Result tabled = reconstructLightcone(cart, randomCart, skyAreaDeg2, nBins, c, &distances);

      std::set<std::array<double, 3>> cartUsed;
      for (std::size_t i = 0; i < nLc; ++i) cartUsed.insert(matched(bare, i));
      check(cartUsed.size() == nLc && bare.geometry == Geometry::LightconeCartesian && bare.tracers == cart,
            "a lightcone result, the tracers as given, the matching a permutation");

      const MpsProfile measured = measureMpsProfile(cart, skyAreaDeg2, nBins, {}, Verbosity::Silent);
      const MpsProfile& p = bare.mpsProfile;
      check(p.redshift.empty() && p.distance.size() == nBins && std::isnan(p.redshiftMin) &&
            bits(p.distance, measured.distance) && bits(p.mps, measured.mps) && p.count == measured.count &&
            p.distanceMin == measured.distanceMin && p.distanceMax == measured.distanceMax &&
            p.representative == measured.representative,
            "the profile is in distance, measureMpsProfile's bit for bit");

      double dMin = INFINITY, dMax = -INFINITY;
      bool angles = true, noRedshift = true, redshifts = true;
      for (std::size_t i = 0; i < nLc; ++i) {
        double d, ra, dec;
        pointToSky(cart[3*i], cart[3*i+1], cart[3*i+2], d, ra, dec);
        dMin = std::min(dMin, d);
        dMax = std::max(dMax, d);
        angles = angles && bare.tracersSky[3*i] == ra && bare.tracersSky[3*i+1] == dec;
        noRedshift = noRedshift && std::isnan(bare.tracersSky[3*i+2]);
        redshifts = redshifts && tabled.tracersSky[3*i+2] == distances.redshiftAt(d);
      }
      check(p.distanceMin == dMin && p.distanceMax == dMax, "binned over the tracers' distances");
      check(angles && noRedshift && redshifts,
            "tracersSky: pointToSky's angles; redshifts NaN without a table, the table's with one");

      check(bits(bare.displacement, tabled.displacement) && bare.valid == tabled.valid &&
            bits(bare.mpsProfile.mps, tabled.mpsProfile.mps) && !bare.distances && tabled.distances,
            "the table changes nothing of the reconstruction; only the result with one keeps it");

      bool lagrangian = true;
      for (std::size_t i = 0; i < nLc; ++i) {
        double d, ra, dec;
        pointToSky(bare.lagrangian[3*i], bare.lagrangian[3*i+1], bare.lagrangian[3*i+2], d, ra, dec);
        lagrangian = lagrangian && bare.lagrangianDistance[i] == d && bare.lagrangianSky[3*i] == ra &&
                     bare.lagrangianSky[3*i+1] == dec && std::isnan(bare.lagrangianSky[3*i+2]) &&
                     tabled.lagrangianDistance[i] == d && tabled.lagrangianSky[3*i] == ra &&
                     tabled.lagrangianSky[3*i+2] == distances.redshiftAt(d);
      }
      check(lagrangian, "lagrangianSky and lagrangianDistance by pointToSky; the redshift the table's, "
                        "NaN without one");
      check(fromSky.lagrangianDistance.size() == nLc, "a sky result carries lagrangianDistance too");

      throws_with([&] { reconstructLightcone(cart, randomCart, skyAreaDeg2, 0, c); },
                  "the number of distance bins is 0; it must be at least 1", "zero bins raise");
      check(message_contains([&] { measureMpsProfile(cart, skyAreaDeg2, 20, {}, Verbosity::Silent); },
                             "distance bin 0 (from 0) of 20"), "a thin bin raises, named as a distance bin");
      std::vector<double> flat(3 * nLc, 0.);
      for (std::size_t i = 0; i < nLc; ++i) flat[3*i] = 1000.;
      check(message_contains([&] { measureMpsProfile(flat, skyAreaDeg2, 1, {}, Verbosity::Silent); },
                             "every tracer is at distance 1000"), "a single distance raises");
    }

    group("pointToSky: toSky's angles and distance, bit for bit; the origin and NaN; noexcept");
    {
      static_assert(noexcept(pointToSky(0., 0., 0., std::declval<double&>(), std::declval<double&>(),
                                        std::declval<double&>())), "pointToSky is noexcept");
      const std::vector<double> back = toSky(cart, distances);
      bool same = true;
      for (std::size_t i = 0; i < nLc; ++i) {
        double d, ra, dec;
        pointToSky(cart[3*i], cart[3*i+1], cart[3*i+2], d, ra, dec);
        same = same && back[3*i] == ra && back[3*i+1] == dec && back[3*i+2] == distances.redshiftAt(d);
      }
      check(same, "every point of the lightcone");
      double d = 1., ra = 1., dec = 1.;
      pointToSky(0., 0., 0., d, ra, dec);
      check(d == 0. && ra == 0. && dec == 0., "the origin: all three 0");
      pointToSky(NAN, 1., 1., d, ra, dec);
      check(std::isnan(d) && std::isnan(ra) && std::isnan(dec), "a NaN coordinate: all three NaN");
      pointToSky(0., -2., 0., d, ra, dec);
      check(d == 2. && ra > 4.71 && ra < 4.72 && dec == 0., "the right ascension folded into [0, 2 pi)");
    }
  }

  group("the box Result: geometry, configuration with the seed used, tracers, lagrangian, mps, time");
  {
    Config c;
    c.nRealizations = 2;
    c.seed = 77;
    const Result r = reconstructBox(tracers, {}, spacing, c);
    check(r.geometry == Geometry::Box && r.config.seed == 77 && r.config.nRealizations == 2,
          "the geometry and the configuration");
    check(r.tracers == tracers && r.tracersSky.empty() && r.mps == spacing && !r.distances &&
          r.lagrangianSky.empty() && r.mpsProfile.redshift.empty(),
          "the tracers as given, the mps given, nothing of a lightcone");
    const BoxLimits bounds = internal::bounding_box(tracers);
    check(r.box && r.box->lower == bounds.lower && r.box->upper == bounds.upper,
          "Result::box: the bounding box of the tracers, with mps given too");
    check(r.outsideBox == std::vector<std::uint8_t>(nObjects, 0) && !r.selection.boxLimits &&
          r.selection.tracers == 0 && r.selection.message().empty(),
          "without limits, no tracer is flagged and nothing is selected");
    bool lagrangian = r.lagrangian.size() == 3 * nObjects;
    for (std::size_t k = 0; lagrangian && k < 3 * nObjects; ++k)
      lagrangian = r.lagrangian[k] == tracers[k] + r.meanDisplacement[k];
    check(lagrangian, "lagrangian is tracers + meanDisplacement, bit for bit");
    check(r.elapsedSeconds > 0., "the elapsed time");

    Config drawn = c;
    drawn.seed = 0;
    const Result d = reconstructBox(tracers, {}, spacing, drawn);
    check(d.config.seed != 0, "seed 0: the drawn seed is recorded");
    Config again = c;
    again.seed = d.config.seed;
    check(reconstructBox(tracers, {}, spacing, again).displacement == d.displacement,
          "and reproduces the result");
  }

  group("the box mps computed from the bounding box of the tracers, with drawn randoms, when not given");
  {
    Config c;
    c.nRealizations = 2;
    c.seed = 5;
    double lo[3], hi[3];
    for (int k = 0; k < 3; ++k) {
      lo[k] = hi[k] = tracers[(std::size_t)k];
      for (std::size_t i = 0; i < nObjects; ++i) {
        lo[k] = std::min(lo[k], tracers[3*i+k]);
        hi[k] = std::max(hi[k], tracers[3*i+k]);
      }
    }
    const BoxLimits bounds = internal::bounding_box(tracers);
    check(bounds.lower[0] == lo[0] && bounds.lower[1] == lo[1] && bounds.lower[2] == lo[2] &&
          bounds.upper[0] == hi[0] && bounds.upper[1] == hi[1] && bounds.upper[2] == hi[2],
          "the bounding box: the smallest and largest coordinate on each axis");
    const double volume = (hi[0] - lo[0]) * (hi[1] - lo[1]) * (hi[2] - lo[2]);
    const Result r = reconstructBox(tracers, {}, c);
    const double computed = r.mps;
    check_close(computed, std::cbrt(volume / (double)nObjects), 1.e-12 * computed,
                "(V / N)^(1/3) of the bounding box");
    check(r.mps == computed && r.displacement == reconstructBox(tracers, {}, computed, c).displacement,
          "the same result as with that mps given, bit for bit; Result::mps holds it");
    std::vector<double> flat = tracers;
    for (std::size_t i = 0; i < nObjects; ++i) flat[3*i+2] = 1.;
    check(message_contains([&] { reconstructBox(flat, {}, c); }, "span no volume"),
          "tracers in one plane are refused");
  }

  group("without limits, given randoms beyond the tracers widen Result::box, and the computed mps follows it");
  {
    Config c;
    c.nRealizations = 2;
    c.seed = 41;
    c.verbosity = Verbosity::Silent;
    // The randoms reach a spacing beyond the tracers on the low x side and
    // half a spacing on the high z side.
    std::vector<double> wide;
    std::mt19937 rng(43);
    for (std::size_t i = 0; i < 2 * nObjects; ++i) {
      wide.push_back(uniformReal(rng, -spacing, nSide * spacing));
      wide.push_back(uniformReal(rng, 0., nSide * spacing));
      wide.push_back(uniformReal(rng, 0., (nSide + 0.5) * spacing));
    }
    BoxLimits both = internal::bounding_box(tracers);
    const BoxLimits randomBox = internal::bounding_box(wide);
    for (std::size_t k = 0; k < 3; ++k) {
      both.lower[k] = std::min(both.lower[k], randomBox.lower[k]);
      both.upper[k] = std::max(both.upper[k], randomBox.upper[k]);
    }
    check(both.lower[0] < internal::bounding_box(tracers).lower[0] &&
          both.upper[2] > internal::bounding_box(tracers).upper[2], "the randoms do reach beyond the tracers");

    const Result r = reconstructBox(tracers, wide, c);
    check(r.box && r.box->lower == both.lower && r.box->upper == both.upper,
          "Result::box: the bounding box of the tracers and the randoms");
    const double volume = (both.upper[0] - both.lower[0]) * (both.upper[1] - both.lower[1]) *
                          (both.upper[2] - both.lower[2]);
    check(r.mps == internal::det_pow(volume / (double)nObjects, 1./3.),
          "the mps: (V / N)^(1/3) of that box, V multiplied x, y, z, bit for bit");
    bool inside = true;
    for (std::size_t d = 0; d < r.displacement.size() / 3; ++d) {
      const std::array<double, 3> m = matched(r, d);
      for (std::size_t k = 0; k < 3; ++k)
        inside = inside && m[k] >= both.lower[k] - 1.e-9 && m[k] <= both.upper[k] + 1.e-9;
    }
    check(inside, "every matched random lies in Result::box, within rounding");
    check(reconstructBox(tracers, wide, r.mps, c).displacement == r.displacement,
          "the same result as with that mps given, bit for bit");

    const Result limited = reconstructBox(tracers, wide, c, both);
    check(limited.displacement == r.displacement && limited.meanDisplacement == r.meanDisplacement &&
          limited.mps == r.mps, "limits equal to that box give the same result, bit for bit");

    const Result given = reconstructBox(tracers, wide, spacing, c);
    check(given.box && given.box->lower == both.lower && given.box->upper == both.upper,
          "with mps given, Result::box is that box too");
    const BoxLimits tracerBox = internal::bounding_box(tracers);
    const Result drawn = reconstructBox(tracers, {}, c);
    check(drawn.box && drawn.box->lower == tracerBox.lower && drawn.box->upper == tracerBox.upper,
          "with drawn randoms, Result::box is the bounding box of the tracers");

    std::vector<double> flat = tracers;
    for (std::size_t i = 0; i < nObjects; ++i) flat[3*i+2] = 1.;
    std::vector<double> flatRandoms = wide;
    for (std::size_t i = 0; i < 2 * nObjects; ++i) flatRandoms[3*i+2] = 1.;
    check(message_contains([&] { reconstructBox(flat, flatRandoms, c); },
                           "the tracers and the given randoms span no volume"),
          "tracers and randoms in one plane are refused, naming both");
    bool ran = true;
    try {
      reconstructBox(flat, wide, c);
    }
    catch (const Error&) {
      ran = false;
    }
    check(ran, "tracers in one plane with randoms spanning a volume are accepted");
  }

  // The box limits: a lattice cut across x, with one tracer on the lower x
  // face and one on the upper z face.
  std::vector<double> boxed = tracers;
  boxed[0] = -2.;
  boxed[3*1+2] = 72.;
  BoxLimits limits;
  limits.lower = {-2., -2., -2.};
  limits.upper = {52., 72., 72.};
  std::vector<std::uint8_t> outside(nObjects, 0);
  for (std::size_t i = 0; i < nObjects; ++i) outside[i] = boxed[3*i] > 52. ? 1 : 0;
  const std::size_t nOutside = (std::size_t)std::count(outside.begin(), outside.end(), 1);
  const std::size_t nInside = nObjects - nOutside;
  auto in_limits = [&limits] (const double* p) {
    return p[0] >= limits.lower[0] && p[0] <= limits.upper[0] && p[1] >= limits.lower[1] &&
           p[1] <= limits.upper[1] && p[2] >= limits.lower[2] && p[2] <= limits.upper[2];
  };

  group("box limits: the tracers outside are flagged, with NaN rows; drawn randoms fill the limits; "
        "the faces are inside");
  {
    Config c;
    c.nRealizations = 2;
    c.seed = 21;
    c.verbosity = Verbosity::Silent;
    const Result r = reconstructBox(boxed, {}, c, limits);
    check(nOutside == 128 && outside[0] == 0 && outside[1] == 0 && r.outsideBox == outside,
          "outsideBox flags the tracers outside, and not those on a face");
    check(r.outsideRedshiftCut == std::vector<std::uint8_t>(nObjects, 0) &&
          r.outsideMask == std::vector<std::uint8_t>(nObjects, 0), "the other flags are all 0");
    bool rows = true, inside = true;
    for (std::size_t i = 0; i < nObjects; ++i)
      for (unsigned rec = 0; rec < 2; ++rec) {
        const std::size_t d = (std::size_t)rec * nObjects + i;
        const std::array<double, 3> m = matched(r, d);
        if (outside[i])
          rows = rows && r.valid[d] == 0 && std::isnan(r.displacement[3*d]) && std::isnan(m[2]) &&
                 r.validRealizations[i] == 0 && std::isnan(r.meanDisplacement[3*i+1]) &&
                 std::isnan(r.lagrangian[3*i]);
        else
          rows = rows && r.valid[d] == 1 && r.validRealizations[i] == 2 && std::isfinite(m[0]) &&
                 r.lagrangian[3*i] == boxed[3*i] + r.meanDisplacement[3*i];
        if (!outside[i]) inside = inside && in_limits(m.data());
      }
    check(rows, "a flagged tracer has NaN rows and no valid realization; the others are all valid");
    check(inside, "the drawn randoms lie inside the limits");
    check(r.tracers == boxed, "Result::tracers holds every tracer given");

    const double volume = (limits.upper[0] - limits.lower[0]) * (limits.upper[1] - limits.lower[1]) *
                          (limits.upper[2] - limits.lower[2]);
    check(r.mps == internal::det_pow(volume / (double)nInside, 1./3.),
          "mps = (V / N)^(1/3), V the volume of the limits, N the tracers inside, bit for bit");
    check(r.box && r.box->lower == limits.lower && r.box->upper == limits.upper,
          "Result::box holds the limits");
    const Result given = reconstructBox(boxed, {}, r.mps, c, limits);
    check(given.displacement.size() == r.displacement.size() &&
          std::memcmp(given.displacement.data(), r.displacement.data(),
                      r.displacement.size() * sizeof(double)) == 0 && given.mps == r.mps,
          "the same result as with that mps given, bit for bit, NaN rows included");
    const SelectionCounts& s = r.selection;
    check(s.boxLimits && s.boxLimits->lower == limits.lower && s.tracers == nObjects &&
          s.tracersOutsideBox == nOutside && s.randoms == 0 && s.randomsOutsideBox == 0 &&
          !s.redshiftCut && !s.maskApplied, "the counts, randoms 0 when drawn");
  }

  group("box limits: given randoms outside them are dropped, the others used");
  {
    std::mt19937 rng(31);
    std::vector<double> randoms(3 * 3000);
    for (double& v : randoms) v = uniformReal(rng, -10., 80.);
    std::size_t randomsInside = 0;
    std::vector<std::array<double, 3>> inside;
    for (std::size_t j = 0; j < 3000; ++j)
      if (in_limits(&randoms[3*j])) {
        ++randomsInside;
        inside.push_back({randoms[3*j], randoms[3*j+1], randoms[3*j+2]});
      }
    Config c;
    c.nRealizations = 2;
    c.seed = 22;
    c.verbosity = Verbosity::Silent;
    const Result r = reconstructBox(boxed, randoms, c, limits);
    bool used = true;
    for (std::size_t d = 0; d < 2 * nObjects; ++d)
      if (!outside[d % nObjects]) {
        const std::array<double, 3> m = matched(r, d);
        used = used && std::any_of(inside.begin(), inside.end(), [&m] (const std::array<double, 3>& p) {
          return std::fabs(p[0] - m[0]) < 1.e-9 && std::fabs(p[1] - m[1]) < 1.e-9 &&
                 std::fabs(p[2] - m[2]) < 1.e-9;
        });
      }
    check(used, "every matched random is a given one inside the limits");
    check(r.selection.randoms == 3000 && r.selection.randomsOutsideBox == 3000 - randomsInside &&
          r.outsideBox == outside, "the counts of the randoms given and dropped");
  }

  group("box limits equal to the bounding box of the tracers give the result without limits, bit for bit");
  {
    Config c;
    c.nRealizations = 2;
    c.seed = 23;
    c.verbosity = Verbosity::Silent;
    const BoxLimits bounds = internal::bounding_box(tracers);
    auto same = [] (const Result& a, const Result& b) {
      return a.displacement == b.displacement && a.meanDisplacement == b.meanDisplacement && a.mps == b.mps;
    };
    check(same(reconstructBox(tracers, {}, c, bounds), reconstructBox(tracers, {}, c)),
          "with drawn randoms, mps computed");
    check(same(reconstructBox(tracers, {}, spacing, c, bounds), reconstructBox(tracers, {}, spacing, c)),
          "with drawn randoms, mps given");
    std::mt19937 rng(32);
    std::vector<double> randoms(3 * 1500);
    for (std::size_t j = 0; j < 1500; ++j)
      for (std::size_t k = 0; k < 3; ++k)
        randoms[3*j+k] = uniformReal(rng, bounds.lower[k], bounds.upper[k]);
    check(same(reconstructBox(tracers, randoms, c, bounds), reconstructBox(tracers, randoms, c)),
          "with given randoms, all inside the box");
  }

  group("box limits: bounds not finite or not ordered, and too few tracers or randoms inside, are "
        "refused, naming the box");
  {
    Config c;
    c.nRealizations = 1;
    c.verbosity = Verbosity::Silent;
    check(message_contains([&] { reconstructBox(boxed, {}, c, BoxLimits()); },
                           "the box limits hold a bound of nan on axis x; every bound must be finite"),
          "the default limits, NaN");
    BoxLimits infinite = limits;
    infinite.upper[2] = std::numeric_limits<double>::infinity();
    check(message_contains([&] { reconstructBox(boxed, {}, c, infinite); }, "of inf on axis z"),
          "an infinite bound");
    BoxLimits flat = limits;
    flat.lower[1] = flat.upper[1];
    check(message_contains([&] { reconstructBox(boxed, {}, c, flat); },
                           "the box limits are [72.000000, 72.000000] on axis y; the lower bound "
                           "must be below the upper one"), "equal bounds");
    BoxLimits small = limits;
    small.upper = {12., 12., 12.};
    check(message_contains([&] { reconstructBox(boxed, {}, c, small); },
                           "the box [-2.000000, 12.000000] x [-2.000000, 12.000000] x "
                           "[-2.000000, 12.000000] keeps 7 of 512 tracers (505 dropped); at least "
                           "114 are required"), "too few tracers inside");
    std::vector<double> few(3 * 600);
    std::mt19937 rng(33);
    for (double& v : few) v = uniformReal(rng, 0., 50.);
    Config two = c;
    two.nRealizations = 2;
    check(message_contains([&] { reconstructBox(boxed, few, two, limits); },
                           "keeps 600 of 600 randoms (0 dropped), for " + std::to_string(nInside) +
                           " tracers kept; 2 realizations need " + std::to_string(2 * nInside)),
          "too few randoms inside, counted for the tracers inside");
  }

  group("box limits: the report, Normal, Detailed and Silent");
  {
    Config c;
    c.nRealizations = 1;
    c.seed = 24;
    std::ostringstream normal, detailed, silent;
    c.log = &normal;
    reconstructBox(boxed, {}, c, limits);
    const std::string tracerLine = "otswap: kept " + std::to_string(nInside) + " of 512 tracers: " +
                                   std::to_string(nOutside) +
                                   " outside the box [-2, 52] x [-2, 72] x [-2, 72]\n";
    const std::string text = normal.str();
    check(text.find(tracerLine) == 0 && text.find("otswap: reconstructBox: 1 realization of 512 "
                                                  "tracers in ") == tracerLine.size() &&
          text.find("; " + std::to_string(nOutside) + " without a valid displacement\n") != std::string::npos &&
          std::count(text.begin(), text.end(), '\n') == 2,
          "drawn randoms: the tracer line, then the call line, which counts the tracers outside: " + text);

    std::mt19937 rng(34);
    std::vector<double> randoms(3 * 900);
    for (double& v : randoms) v = uniformReal(rng, -2., 72.);
    std::size_t randomsOutside = 0;
    for (std::size_t j = 0; j < 900; ++j) randomsOutside += in_limits(&randoms[3*j]) ? 0 : 1;
    c.verbosity = Verbosity::Detailed;
    c.log = &detailed;
    reconstructBox(boxed, randoms, c, limits);
    const std::string more = detailed.str();
    check(more.find(tracerLine + "otswap: kept " + std::to_string(900 - randomsOutside) +
                    " of 900 randoms: " + std::to_string(randomsOutside) +
                    " outside the box [-2, 52] x [-2, 72] x [-2, 72]\notswap: mean particle "
                    "separation ") == 0 &&
          more.find(" in coordinate units (from the box limits)\notswap: reconstructBox: ") != std::string::npos,
          "given randoms, Detailed: both lines, then the mps from the box limits: " + more);

    c.verbosity = Verbosity::Silent;
    c.log = &silent;
    reconstructBox(boxed, randoms, c, limits);
    check(silent.str().empty(), "Silent writes nothing");
  }

  group("recomputeMeans after an edit of valid: the means of the valid realizations, in order");
  {
    Config c;
    c.nRealizations = 3;
    c.seed = 9;
    Result r = reconstructBox(tracers, {}, spacing, c);
    const double* mean = r.meanDisplacement.data();
    r.valid[5] = 0;
    r.valid[nObjects + 5] = 0;
    r.valid[2 * nObjects + 6] = 0;
    r.valid[6] = 0;
    r.valid[nObjects + 6] = 0;
    recomputeMeans(r);
    check(r.validRealizations[5] == 1 && r.validRealizations[6] == 0 && r.validRealizations[7] == 3,
          "the counts");
    check(r.meanDisplacement[3*5+1] == r.displacement[3*(2*nObjects + 5)+1] &&
          std::isnan(r.meanDisplacement[3*6]) && std::isnan(r.lagrangian[3*6+2]),
          "one valid realization gives its displacement, none gives NaN, in lagrangian too");
    const double expected = ((r.displacement[3*7] + r.displacement[3*(nObjects+7)]) +
                             r.displacement[3*(2*nObjects+7)]) / 3.;
    check(r.meanDisplacement[3*7] == expected && r.lagrangian[3*7] == tracers[3*7] + expected,
          "the sum in realization order, then the division");
    check(r.meanDisplacement.data() == mean, "the arrays are overwritten in place");
  }

  return report("test_reconstruct");
}

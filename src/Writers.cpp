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
 *  @file src/Writers.cpp
 *
 *  @brief The writers of a Result, a RealSpaceCatalog and an MpsProfile,
 *  and the readers of the mean and the complete displacement files.
 *
 *  @author Simone Sartori <simone.sartori@inaf.it>
 */

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <iomanip>
#include <limits>
#include <locale>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <system_error>
#include <tuple>
#include <utility>
#include <vector>

#include "otswap/Version.h"

#include "internal.h"

namespace {

  using otswap::io::Column;
  using otswap::io::Keyword;

  /// Significant digits of the writers that are not lossless, and of the
  /// lossless one.
  constexpr int kPrecision = 9;
  constexpr int kLossless = 17;

  /// The EXTNAMEs of the main table and of the lightcone parts of both
  /// displacement writers, and the PRODUCT prefix of each file's parts.
  const char* const kMainExtname = "DISPLACEMENTS";
  const char* const kProfileExtname = "MPSPROF";
  const char* const kTableExtname = "DISTANCE";
  const char* const kMeanProduct = "mean displacements";
  const char* const kCompleteProduct = "complete displacements";

  /// Radians to degrees, as skyToDegrees converts.
  constexpr double kRadToDeg = 180. / 3.14159265358979323846;

  /// A set of columns and the function that fills their entries of a row,
  /// from the given offset of the two buffers.
  struct Group {
    std::vector<Column> columns;
    std::function<void(std::size_t row, double* values, std::int64_t* integers)> fill;
  };

  Column column (const std::string& name, const char type, const std::string& description,
                 const std::string& unit = "")
  {
    return Column{name, type, description, unit, {}, {}};
  }

  /// Whether the displacement writers write the column outsideDistanceCut:
  /// for a lightcone result whose profile is in distance, a result of a
  /// Cartesian overload, or one that flags a tracer in it. Absent
  /// otherwise, so that the files of a sky or box result are unchanged.
  bool has_distance_cut (const otswap::Result& r)
  {
    if (r.geometry == otswap::Geometry::Box) return false;
    if (r.geometry == otswap::Geometry::LightconeCartesian) return true;
    return !r.mpsProfile.distance.empty() ||
           std::any_of(r.outsideDistanceCut.begin(), r.outsideDistanceCut.end(),
                       [] (const std::uint8_t f) { return f != 0; });
  }

  Column distance_cut_column ()
  {
    return column("outsideDistanceCut", 'J', "1 if left out of the reconstruction by the distance cut");
  }

  /// The shortest decimal of up to 17 significant digits that reads back as
  /// value.
  std::string number (const double value)
  {
    for (int digits = 15; ; ++digits) {
      std::ostringstream out;
      out.imbue(std::locale::classic());
      out << std::setprecision(digits) << value;
      if (digits == kLossless || std::strtod(out.str().c_str(), nullptr) == value) return out.str();
    }
  }

  /// value rounded to kPrecision significant digits in the given direction:
  /// down, or up. A value that already has that many digits or fewer is kept.
  double round_outward (const double value, const bool up)
  {
    if (value == 0. || !std::isfinite(value)) return value;
    char text[64];
    std::snprintf(text, sizeof text, "%.*e", kPrecision - 1, value);
    const double nearest = std::strtod(text, nullptr);
    if (up ? nearest >= value : nearest <= value) return nearest;
    // one unit of the last digit, taken on the decimal mantissa
    const char* e = std::strchr(text, 'e');
    const long exponent = std::strtol(e + 1, nullptr, 10);
    std::string digits;
    for (const char* c = text; c != e; ++c)
      if (*c >= '0' && *c <= '9') digits += *c;
    long long mantissa = std::stoll(digits);
    const bool negative = text[0] == '-';
    // one unit of magnitude: away from zero when rounding up a positive or
    // down a negative value
    mantissa += (up != negative) ? 1 : -1;
    const std::string shifted = (negative ? "-" : "") + std::to_string(mantissa) + "e" +
                                std::to_string(exponent - (kPrecision - 1));
    return std::strtod(shifted.c_str(), nullptr);
  }

  template <typename T>
  std::string integer (const T value)
  {
    return std::to_string(value);
  }

  /// The size a field must have, checked before any row is written.
  void check_size (const std::size_t size, const std::size_t expected, const std::string& field)
  {
    if (size != expected)
      throw otswap::Error("cannot write " + field + ": it holds " + std::to_string(size) +
                          " entries where " + std::to_string(expected) + " are expected");
  }

  /// The keywords every product starts with.
  std::vector<Keyword> common (const std::string& product, const otswap::Geometry geometry,
                               const std::size_t nObjects)
  {
    return {{"PRODUCT", product, "what the file holds"},
            {"OTSWAPV", OTSWAP_VERSION, "otswap version"},
            {"GEOMETRY", otswap::internal::geometry_name(geometry), "geometry of the reconstruction"},
            {"NOBJECTS", integer(nObjects), "number of input objects"}};
  }

  const char* verbosity_name (const otswap::Verbosity v)
  {
    return v == otswap::Verbosity::Silent ? "silent" : v == otswap::Verbosity::Normal ? "normal" : "detailed";
  }

  /// The keywords of a reconstruction, shared by both displacement
  /// writers.
  /// With outwardBox, the box keywords are rounded outward to the precision
  /// of the tracer coordinates, so that the tracers as written lie inside.
  std::vector<Keyword> result_keywords (const std::string& product, const otswap::Result& r,
                                        const bool outwardBox = false)
  {
    std::vector<Keyword> k = common(product, r.geometry, r.nObjects);
    k.push_back({"NREC", integer(r.nRealizations), "realizations"});
    if (r.nRealizationsMean > 1)
      k.push_back({"NRECMEAN", integer(r.nRealizationsMean), "realizations averaged into the mean"});
    k.push_back({"SEED", integer(r.config.seed), "seed of the random streams"});
    k.push_back({"CONVERG", number(r.config.convergence), "convergence threshold of the swap loop"});
    k.push_back({"CELLSIZE", number(r.config.cellSize), "grid cell size, in units of the mps"});
    k.push_back({"REJCROSS", r.config.rejectCrossings ? "1" : "0", "config: reject mask crossings"});
    k.push_back({"CFMAXPIX", integer(r.config.maxUnobservedPixelsCrossed),
                 "config: max unobserved pixels in a row crossed"});
    k.push_back({"VERBOSE", verbosity_name(r.config.verbosity), "what the call reported"});
    if (r.geometry == otswap::Geometry::Box && !std::isnan(r.mps))
      k.push_back({"MPS", number(r.mps), "mean particle separation, in coordinate units"});
    if (r.box) {
      static const char* const axis[3] = {"X", "Y", "Z"};
      for (int c = 0; c < 3; ++c) {
        const double lo = outwardBox ? round_outward(r.box->lower[c], false) : r.box->lower[c];
        const double hi = outwardBox ? round_outward(r.box->upper[c], true) : r.box->upper[c];
        k.push_back({std::string("BOX") + axis[c] + "LO", number(lo),
                     std::string("lower ") + (char)('x' + c) + " of the box, in coordinate units"});
        k.push_back({std::string("BOX") + axis[c] + "HI", number(hi),
                     std::string("upper ") + (char)('x' + c) + " of the box, in coordinate units"});
      }
    }
    const otswap::SelectionCounts& s = r.selection;
    if (s.boxLimits) k.push_back({"BOXLIM", "1", "the box is the limits given"});
    if (r.periodic) k.push_back({"PERIODIC", "1", "the box is periodic"});
    if (s.redshiftCut && std::isfinite(s.redshiftCut->min))
      k.push_back({"ZCUTMIN", number(s.redshiftCut->min), "lower bound of the redshift cut"});
    if (s.redshiftCut && std::isfinite(s.redshiftCut->max))
      k.push_back({"ZCUTMAX", number(s.redshiftCut->max), "upper bound of the redshift cut"});
    if (s.distanceCut && std::isfinite(s.distanceCut->min))
      k.push_back({"DCUTMIN", number(s.distanceCut->min), "lower bound of the distance cut"});
    if (s.distanceCut && std::isfinite(s.distanceCut->max))
      k.push_back({"DCUTMAX", number(s.distanceCut->max), "upper bound of the distance cut"});
    if (s.maskApplied) k.push_back({"MASK", "1", "objects selected by a mask"});
    if (r.filteredNside != 0)
      k.push_back({"FILTNSID", integer(r.filteredNside), "NSIDE of the mask filter"});
    if (s.maxUnobservedPixelsCrossed)
      k.push_back({"MAXPIXCR", integer(*s.maxUnobservedPixelsCrossed),
                   "unobserved pixels in a row an arc may cross"});
    const std::pair<const char*, std::pair<std::size_t, const char*>> counts[] = {
      {"NTRAC",   {s.tracers, "tracers given"}},
      {"NTRCUT",  {s.tracersOutsideRedshiftCut, "of them, outside the redshift cut"}},
      {"NTRDCUT", {s.tracersOutsideDistanceCut, "of them, outside the distance cut"}},
      {"NTRMASK", {s.tracersOutsideMask, "of them, on an unobserved pixel"}},
      {"NTRBOTH", {s.tracersOutsideBoth, "of them, outside both"}},
      {"NTRBOX",  {s.tracersOutsideBox, "of them, outside the box limits"}},
      {"NRAND",   {s.randoms, "randoms given"}},
      {"NRNCUT",  {s.randomsOutsideRedshiftCut, "of them, outside the redshift cut"}},
      {"NRNDCUT", {s.randomsOutsideDistanceCut, "of them, outside the distance cut"}},
      {"NRNMASK", {s.randomsOutsideMask, "of them, on an unobserved pixel"}},
      {"NRNBOTH", {s.randomsOutsideBoth, "of them, outside both"}},
      {"NRNBOX",  {s.randomsOutsideBox, "of them, outside the box limits"}},
      {"NTRWRAP", {s.tracersWrapped, "tracers wrapped into the periodic box"}},
      {"NRNWRAP", {s.randomsWrapped, "randoms wrapped into the periodic box"}},
      {"NDISPL",  {s.displacements, "valid displacements before the filters"}},
      {"NDISPCR", {s.displacementsCrossingMask, "of them, rejected as crossing the mask"}}};
    for (const auto& c : counts)
      if (c.second.first != 0) k.push_back({c.first, integer(c.second.first), c.second.second});
    return k;
  }

  /// The checks of both displacement writers on the reconstruction as a
  /// whole, which the keywords record.
  void check_result (const otswap::Result& r)
  {
    if (r.nRealizations != r.config.nRealizations)
      throw otswap::Error("the result holds nRealizations = " + std::to_string(r.nRealizations) +
                          " and config.nRealizations = " + std::to_string(r.config.nRealizations) +
                          "; they must be equal");
    if (r.nRealizationsMean == 0)
      throw otswap::Error("the result holds nRealizationsMean = 0; it must be at least 1");
    if (r.nRealizationsMean > 1 && r.nRealizations != 1)
      throw otswap::Error("the result holds nRealizationsMean = " + std::to_string(r.nRealizationsMean) +
                          " and nRealizations = " + std::to_string(r.nRealizations) +
                          "; a mean over several realizations is held as one, so nRealizations must be 1");
    if (r.selection.boxLimits && !r.box)
      throw otswap::Error("the result holds selection.boxLimits and no box; box must equal the limits");
    if (r.selection.boxLimits && (r.selection.boxLimits->lower != r.box->lower ||
                                  r.selection.boxLimits->upper != r.box->upper))
      throw otswap::Error("the result holds selection.boxLimits different from its box; they must be "
                          "equal");
    if (r.selection.periodic != r.periodic)
      throw otswap::Error("the result holds periodic and selection.periodic different; they must be equal");
    if (r.periodic) {
      if (r.geometry != otswap::Geometry::Box)
        throw otswap::Error("the result is periodic and its geometry is not a box; only a box is periodic");
      if (!r.selection.boxLimits)
        throw otswap::Error("the result is periodic and holds no selection.boxLimits; a periodic box has its "
                            "limits");
      for (const std::uint8_t flag : r.outsideBox)
        if (flag != 0)
          throw otswap::Error("the result is periodic and flags a tracer in outsideBox; a periodic box drops "
                              "no tracer");
    }
  }

  /// A 3-column group over a flat [object][3] array; angles converted to
  /// degrees when the array is a sky one.
  Group triple (const std::vector<double>& a, const std::string& prefix, const char* const suffix[3],
                const std::string& description, const char* const unit[3], const bool sky)
  {
    Group g;
    for (int c = 0; c < 3; ++c)
      g.columns.push_back(column(prefix + suffix[c], 'D', description, unit[c]));
    const std::vector<double>* source = &a;
    g.fill = [source, sky] (const std::size_t row, double* values, std::int64_t*) {
      const double* p = &(*source)[3*row];
      if (!sky) {
        values[0] = p[0]; values[1] = p[1]; values[2] = p[2];
        return;
      }
      const std::vector<double> degrees =
        otswap::skyToDegrees({otswap::internal::fold_ra(p[0]), p[1], p[2]});
      values[0] = degrees[0]; values[1] = degrees[1]; values[2] = degrees[2];
    };
    return g;
  }

  const char* const kXyz[3] = {"X", "Y", "Z"};
  const char* const kSky[3] = {"RA", "Dec", "Red"};
  /// Lengths are in coordinate units, which otswap cannot name: no unit.
  const char* const kLength[3] = {"", "", ""};
  const char* const kDeg[3] = {"deg", "deg", ""};

  /// The id column, with its description, shared by the three writers.
  Column id_column ()
  {
    return column("id", 'K', "tracer ID; its input row, from 0, when no IDs were set");
  }

  /// The ID of object i: ids[i], or i when ids is empty.
  std::int64_t id_of (const std::vector<std::int64_t>& ids, const std::size_t i)
  {
    return ids.empty() ? (std::int64_t)i : ids[i];
  }

  Group id_group (const std::vector<std::int64_t>& ids)
  {
    const std::vector<std::int64_t>* source = &ids;
    return {{id_column()},
            [source] (const std::size_t row, double*, std::int64_t* integers) {
              integers[0] = id_of(*source, row);
            }};
  }

  /// Write the groups, nRows rows, then the further parts; in FITS, in an
  /// HDU of that extname when it is not empty.
  void write_groups (const std::string& file, const std::vector<Group>& groups,
                     const std::size_t nRows, const otswap::io::WriteOptions& options,
                     const std::string& extname = "",
                     const std::vector<otswap::internal::TablePart>& further = {})
  {
    std::vector<Column> columns;
    std::vector<std::size_t> offset;
    for (const Group& g : groups) {
      offset.push_back(columns.size());
      columns.insert(columns.end(), g.columns.begin(), g.columns.end());
    }
    std::vector<otswap::internal::TablePart> parts {{extname, "", columns, nRows,
      [&groups, &offset] (const std::size_t row, std::vector<double>& values,
                          std::vector<std::int64_t>& integers) {
        for (std::size_t k = 0; k < groups.size(); ++k)
          groups[k].fill(row, values.data() + offset[k], integers.data() + offset[k]);
      }, options}};
    parts.insert(parts.end(), further.begin(), further.end());
    otswap::internal::write_parts(file, parts);
  }

  /// The first column of a profile table: the bin centres, in redshift
  /// or in distance.
  Column profile_centre_column (const bool inDistance)
  {
    return inDistance ? column("distance", 'D', "centre of the distance bin, coordinate units")
                      : column("redshift", 'D', "centre of the redshift bin");
  }

  /// The keywords of a profile's binned range: ZMIN and ZMAX in redshift,
  /// DISTMIN and DISTMAX in distance.
  void profile_range_keywords (const otswap::MpsProfile& profile, std::vector<Keyword>& keywords)
  {
    if (profile.distance.empty()) {
      keywords.push_back({"ZMIN", number(profile.redshiftMin), "lowest redshift binned"});
      keywords.push_back({"ZMAX", number(profile.redshiftMax), "highest redshift binned"});
    }
    else {
      keywords.push_back({"DISTMIN", number(profile.distanceMin), "lowest distance binned, coordinate units"});
      keywords.push_back({"DISTMAX", number(profile.distanceMax), "highest distance binned, coordinate units"});
    }
  }

  std::vector<otswap::internal::TablePart> lightcone_parts (const otswap::Result& result,
                                                            const std::string& product, const bool tables,
                                                            std::vector<Keyword>& keywords)
  {
    using otswap::internal::TablePart;
    const bool lightcone = result.geometry != otswap::Geometry::Box;
    const otswap::MpsProfile& profile = result.mpsProfile;
    const bool inDistance = !profile.distance.empty();
    const std::vector<double>& centres = inDistance ? profile.distance : profile.redshift;
    const bool writeProfile = tables && lightcone && !centres.empty();
    const bool writeTable = tables && lightcone && result.distances != nullptr;
    std::vector<TablePart> parts;

    if (writeProfile) {
      if (inDistance && !profile.redshift.empty())
        throw otswap::Error("the mps profile holds both redshifts and distances");
      check_size(profile.mps.size(), centres.size(), "the mps of the profile");
      check_size(profile.count.size(), centres.size(), "the counts of the profile");
      keywords.push_back({"MPSPART", "1", inDistance ? "the mps(d) profile is written"
                                                     : "the mps(z) profile is written"});
      TablePart part;
      part.extname = kProfileExtname;
      part.twin = "mps";
      part.columns = {profile_centre_column(inDistance),
                      column("MPS", 'D', "mean particle separation in the bin"),
                      column("nTracers", 'J', "tracers in the bin")};
      part.nRows = centres.size();
      part.options.precision = kLossless;
      part.options.keywords = {{"PRODUCT", product + " mps profile", "what the table holds"},
                               {"OTSWAPV", OTSWAP_VERSION, "otswap version"}};
      profile_range_keywords(profile, part.options.keywords);
      part.options.keywords.push_back({"MPSREPR", number(profile.representative),
                                       "count-weighted median mps, coordinate units"});
      const std::vector<double>* c = &centres;
      const otswap::MpsProfile* p = &profile;
      part.fillRow = [c, p] (const std::size_t row, std::vector<double>& values, std::vector<std::int64_t>&) {
        values[0] = (*c)[row];
        values[1] = p->mps[row];
        values[2] = (double)p->count[row];
      };
      parts.push_back(part);
    }

    if (writeTable) {
      keywords.push_back({"DISTPART", "1", "the distance table is written"});
      const otswap::DistanceTable* t = result.distances.get();
      const bool growth = t->hasGrowthRate();
      TablePart part;
      part.extname = kTableExtname;
      part.twin = "distances";
      part.columns = {column("redshift", 'D', "sampled redshift"),
                      column("distance", 'D', "comoving distance")};
      if (growth) part.columns.push_back(column("growthRate", 'D', "linear growth rate f"));
      part.nRows = t->redshift().size();
      part.options.precision = kLossless;
      part.options.keywords = {{"PRODUCT", product + " distance table", "what the table holds"},
                               {"OTSWAPV", OTSWAP_VERSION, "otswap version"},
                               {"ZMIN", number(t->minRedshift()), "lowest redshift of the table"},
                               {"ZMAX", number(t->maxRedshift()), "highest redshift of the table"}};
      part.fillRow = [t, growth] (const std::size_t row, std::vector<double>& values,
                                  std::vector<std::int64_t>&) {
        values[0] = t->redshift()[row];
        values[1] = t->distance()[row];
        if (growth) values[2] = t->growthRate()[row];
      };
      parts.push_back(part);
    }
    return parts;
  }

  template <typename G>
  void check_groups (const std::vector<G>& groups, const std::vector<G>& lightconeOnly,
                     const bool lightcone, const char* const names[],
                     const std::vector<G>& boxOnly = {})
  {
    for (std::size_t i = 0; i < groups.size(); ++i) {
      for (std::size_t j = 0; j < i; ++j)
        if (groups[j] == groups[i])
          throw otswap::Error(std::string("the group ") + names[(int)groups[i]] + " is given twice");
      if (!lightcone)
        for (const G only : lightconeOnly)
          if (groups[i] == only)
            throw otswap::Error(std::string("the group ") + names[(int)groups[i]] +
                                " describes a lightcone, and this is a box");
      if (lightcone)
        for (const G only : boxOnly)
          if (groups[i] == only)
            throw otswap::Error(std::string("the group ") + names[(int)groups[i]] +
                                " describes a box, and this is a lightcone");
    }
  }

  /// The keywords of a table being read, and the text that starts every
  /// message about it.
  struct Header {
    std::string where;
    std::vector<Keyword> keywords;

    [[noreturn]] void fail (const std::string& what) const
    {
      throw otswap::Error(where + ": " + what);
    }

    const std::string* find (const std::string& name) const
    {
      for (const Keyword& k : keywords)
        if (k.name == name) return &k.value;
      return nullptr;
    }

    std::string text (const std::string& name) const
    {
      const std::string* value = find(name);
      if (value == nullptr) fail("the keyword " + name + " is missing");
      return *value;
    }

    /// An integer keyword in [0, max]; absent, the value given, or an error
    /// when none is.
    std::uint64_t whole (const std::string& name, const std::uint64_t max,
                         const std::optional<std::uint64_t> absent = std::nullopt) const
    {
      const std::string* value = find(name);
      if (value == nullptr && absent) return *absent;
      const std::string v = text(name);
      std::uint64_t n = 0;
      const auto conversion = std::from_chars(v.data(), v.data() + v.size(), n);
      if (conversion.ec != std::errc() || conversion.ptr != v.data() + v.size() || n > max)
        fail("the keyword " + name + " holds '" + v + "', not an integer in [0, " + std::to_string(max) + "]");
      return n;
    }

    /// A number keyword; absent, the value given, or an error when none is.
    double real (const std::string& name, const std::optional<double> absent = std::nullopt) const
    {
      const std::string* value = find(name);
      if (value == nullptr && absent) return *absent;
      const std::string v = text(name);
      char* end = nullptr;
      const double x = std::strtod(v.c_str(), &end);
      if (v.empty() || end != v.c_str() + v.size())
        fail("the keyword " + name + " holds '" + v + "', not a number");
      return x;
    }

    /// A keyword written as 1 or not at all: true when present.
    bool one (const std::string& name) const
    {
      const std::string* value = find(name);
      if (value == nullptr) return false;
      if (*value != "1") fail("the keyword " + name + " holds '" + *value + "', where only 1 is written");
      return true;
    }

    void product (const std::string& expected) const
    {
      const std::string found = text("PRODUCT");
      if (found != expected)
        fail("its PRODUCT is '" + found + "', where '" + expected + "' is expected" +
             (found == "mps profile" ? "; a file of writeMpsProfile has taken the place of the twin file" : ""));
    }
  };

  /// An entry of a column of 0 and 1.
  std::uint8_t flag_of (const Header& h, const std::int64_t value, const char* const column,
                        const otswap::internal::NumberedTable& table, const std::size_t row)
  {
    if (value != 0 && value != 1)
      h.fail("the column " + std::string(column) + " holds " + std::to_string(value) + " at " + table.row(row) +
             "; it must be 0 or 1");
    return (std::uint8_t)value;
  }

  /// The columns of a part, from its HDU or its twin file.
  otswap::internal::NumberedTable read_located (const otswap::internal::PartLocation& at,
                                                const std::vector<std::string>& columns,
                                                const std::vector<std::string>& integerColumns)
  {
    return otswap::internal::read_numbered(at.file, at.extname, columns, integerColumns);
  }

  /// The profile part a main table declares, its PRODUCT product + " mps
  /// profile".
  otswap::MpsProfile read_profile (const Header& main, const std::string& file, const std::string& product)
  {
    const otswap::internal::PartLocation at = otswap::internal::locate_part(file, kProfileExtname, "mps");
    if (!at.exists) main.fail("it declares MPSPART = 1, and " + at.name + " does not exist");
    const Header h {"cannot read the mps profile in " + at.name, otswap::internal::read_keywords(at.file, at.extname)};
    h.product(product + " mps profile");

    otswap::MpsProfile profile;
    const bool inDistance = h.find("DISTMIN") != nullptr;
    if (inDistance) {
      profile.distanceMin = h.real("DISTMIN");
      profile.distanceMax = h.real("DISTMAX");
    }
    else {
      profile.redshiftMin = h.real("ZMIN");
      profile.redshiftMax = h.real("ZMAX");
    }
    profile.representative = h.real("MPSREPR");
    std::vector<double>& centres = inDistance ? profile.distance : profile.redshift;
    const otswap::internal::NumberedTable numbered =
      read_located(at, {inDistance ? "distance" : "redshift", "MPS"}, {"nTracers"});
    const otswap::io::Table& t = numbered.table;
    if (t.nRows == 0) h.fail("it holds no bin");
    for (std::size_t row = 0; row < t.nRows; ++row) {
      if (t.integers[row] < 0)
        h.fail("the column nTracers holds " + std::to_string(t.integers[row]) + " at " + numbered.row(row) +
               "; a count must not be negative");
      centres.push_back(t.values[2*row]);
      profile.mps.push_back(t.values[2*row+1]);
      profile.count.push_back((std::size_t)t.integers[row]);
    }
    return profile;
  }

  /// The distance table part a main table declares, its PRODUCT product +
  /// " distance table", as a new table equal to the one written.
  std::shared_ptr<const otswap::DistanceTable> read_table (const Header& main, const std::string& file,
                                                           const std::string& product)
  {
    const otswap::internal::PartLocation at = otswap::internal::locate_part(file, kTableExtname, "distances");
    if (!at.exists) main.fail("it declares DISTPART = 1, and " + at.name + " does not exist");
    const Header h {"cannot read the distance table in " + at.name, otswap::internal::read_keywords(at.file, at.extname)};
    h.product(product + " distance table");

    const std::vector<std::string> names = otswap::io::columnNames(at.file, at.extname);
    const bool growth = std::find(names.begin(), names.end(), "growthRate") != names.end();
    std::vector<std::string> columns {"redshift", "distance"};
    if (growth) columns.push_back("growthRate");
    const otswap::io::Table t = read_located(at, columns, {}).table;
    std::vector<double> redshift(t.nRows), distance(t.nRows), growthRate(growth ? t.nRows : 0);
    for (std::size_t row = 0; row < t.nRows; ++row) {
      redshift[row] = t.values[t.nColumns*row];
      distance[row] = t.values[t.nColumns*row+1];
      if (growth) growthRate[row] = t.values[t.nColumns*row+2];
    }
    try {
      return std::make_shared<const otswap::DistanceTable>(std::move(redshift), std::move(distance),
                                                           std::move(growthRate));
    }
    catch (const otswap::Error& e) {
      h.fail(e.what());
    }
  }

  void read_result_keywords (const Header& h, otswap::Result& r)
  {
    using namespace otswap;
    const std::string geometry = h.text("GEOMETRY");
    if (geometry != "box" && geometry != "lightcone" && geometry != "lightcone_sky" &&
        geometry != "lightcone_cartesian")
      h.fail("its GEOMETRY is '" + geometry + "', not box, lightcone_sky or lightcone_cartesian");
    r.geometry = geometry == "box" ? Geometry::Box
                 : geometry == "lightcone_cartesian" ? Geometry::LightconeCartesian
                                                     : Geometry::LightconeSky;

    constexpr std::uint64_t kUnsigned = std::numeric_limits<unsigned>::max();
    constexpr std::uint64_t kSize = std::numeric_limits<std::size_t>::max();
    const std::size_t n = (std::size_t)h.whole("NOBJECTS", kSize);
    const unsigned nRec = (unsigned)h.whole("NREC", kUnsigned);
    if (n == 0) h.fail("NOBJECTS is 0; a reconstruction has at least one object");
    if (nRec == 0) h.fail("NREC is 0; a reconstruction has at least one realization");
    r.nObjects = n;
    r.nRealizations = nRec;
    if (h.find("NRECMEAN")) {
      r.nRealizationsMean = (unsigned)h.whole("NRECMEAN", kUnsigned);
      if (r.nRealizationsMean == 0) h.fail("NRECMEAN is 0; a mean is taken over at least one realization");
      if (nRec != 1)
        h.fail("it holds NRECMEAN = " + std::to_string(r.nRealizationsMean) + " and NREC = " +
               std::to_string(nRec) + "; a mean over several realizations is written with NREC = 1");
    }

    Config& config = r.config;
    config.nRealizations = nRec;
    config.seed = (unsigned)h.whole("SEED", kUnsigned);
    config.convergence = h.real("CONVERG");
    config.cellSize = h.real("CELLSIZE", Config().cellSize);
    config.rejectCrossings = h.whole("REJCROSS", 1, Config().rejectCrossings ? 1 : 0) == 1;
    config.maxUnobservedPixelsCrossed =
      (unsigned)h.whole("CFMAXPIX", kUnsigned, Config().maxUnobservedPixelsCrossed);
    const std::string verbosity = h.find("VERBOSE") ? h.text("VERBOSE") : verbosity_name(Config().verbosity);
    if (verbosity == "silent") config.verbosity = Verbosity::Silent;
    else if (verbosity == "normal") config.verbosity = Verbosity::Normal;
    else if (verbosity == "detailed") config.verbosity = Verbosity::Detailed;
    else h.fail("the keyword VERBOSE holds '" + verbosity + "', not silent, normal or detailed");

    r.mps = h.real("MPS", std::numeric_limits<double>::quiet_NaN());
    static const char* const boxKeywords[6] = {"BOXXLO", "BOXXHI", "BOXYLO", "BOXYHI", "BOXZLO", "BOXZHI"};
    int boxFound = 0;
    for (const char* k : boxKeywords) boxFound += h.find(k) ? 1 : 0;
    if (boxFound != 0 && boxFound != 6)
      h.fail("it holds " + std::to_string(boxFound) + " of the six keywords BOXXLO, BOXXHI, BOXYLO, BOXYHI, "
             "BOXZLO, BOXZHI; a box has all six");
    if (boxFound == 6) {
      BoxLimits box;
      for (int c = 0; c < 3; ++c) {
        box.lower[c] = h.real(boxKeywords[2*c]);
        box.upper[c] = h.real(boxKeywords[2*c+1]);
      }
      r.box = box;
    }

    SelectionCounts& s = r.selection;
    if (h.one("BOXLIM")) {
      if (!r.box) h.fail("BOXLIM = 1 records the limits as the box, and the box keywords are missing");
      s.boxLimits = r.box;
    }
    if (h.one("PERIODIC")) {
      if (!s.boxLimits) h.fail("PERIODIC = 1 needs the limits of the box, and BOXLIM = 1 and the six box keywords "
                               "are missing");
      if (r.geometry != Geometry::Box) h.fail("PERIODIC = 1 and the geometry is not a box");
      s.periodic = true;
      r.periodic = true;
    }
    if (h.find("ZCUTMIN") || h.find("ZCUTMAX"))
      s.redshiftCut = RedshiftCut{h.real("ZCUTMIN", -std::numeric_limits<double>::infinity()),
                                  h.real("ZCUTMAX", std::numeric_limits<double>::infinity())};
    if (h.find("DCUTMIN") || h.find("DCUTMAX"))
      s.distanceCut = DistanceCut{h.real("DCUTMIN", -std::numeric_limits<double>::infinity()),
                                  h.real("DCUTMAX", std::numeric_limits<double>::infinity())};
    s.maskApplied = h.one("MASK");
    r.filteredNside = (int)h.whole("FILTNSID", (std::uint64_t)std::numeric_limits<int>::max(), 0);
    if (h.find("MAXPIXCR")) s.maxUnobservedPixelsCrossed = (unsigned)h.whole("MAXPIXCR", kUnsigned);
    const std::pair<const char*, std::size_t*> counts[] = {
      {"NTRAC", &s.tracers}, {"NTRCUT", &s.tracersOutsideRedshiftCut},
      {"NTRDCUT", &s.tracersOutsideDistanceCut}, {"NTRMASK", &s.tracersOutsideMask},
      {"NTRBOTH", &s.tracersOutsideBoth}, {"NTRBOX", &s.tracersOutsideBox}, {"NRAND", &s.randoms},
      {"NRNCUT", &s.randomsOutsideRedshiftCut}, {"NRNDCUT", &s.randomsOutsideDistanceCut},
      {"NRNMASK", &s.randomsOutsideMask},
      {"NRNBOTH", &s.randomsOutsideBoth}, {"NRNBOX", &s.randomsOutsideBox}, {"NTRWRAP", &s.tracersWrapped},
      {"NRNWRAP", &s.randomsWrapped}, {"NDISPL", &s.displacements},
      {"NDISPCR", &s.displacementsCrossingMask}};
    for (const auto& c : counts) *c.second = (std::size_t)h.whole(c.first, kSize, 0);
  }

  void check_counts (const Header& h, const otswap::Result& r, const bool selection, const bool box)
  {
    if (!h.find("NTRAC")) return;
    const otswap::SelectionCounts& s = r.selection;
    const std::size_t n = r.nObjects;
    std::size_t cut = 0, distanceCut = 0, mask = 0, both = 0, outside = 0;
    for (std::size_t i = 0; i < n; ++i) {
      cut += r.outsideRedshiftCut[i];
      distanceCut += r.outsideDistanceCut[i];
      mask += r.outsideMask[i];
      both += (r.outsideRedshiftCut[i] | r.outsideDistanceCut[i]) & r.outsideMask[i];
      outside += r.outsideBox[i];
    }
    if (s.tracers != n)
      h.fail("NTRAC records " + std::to_string(s.tracers) + " tracers given, where NOBJECTS = " +
             std::to_string(n) + " is expected");
    const std::tuple<const char*, std::size_t, std::size_t, const char*, bool> agree[] = {
      {"NTRCUT", s.tracersOutsideRedshiftCut, cut, "outsideRedshiftCut flags", selection},
      {"NTRDCUT", s.tracersOutsideDistanceCut, distanceCut, "outsideDistanceCut flags", selection},
      {"NTRMASK", s.tracersOutsideMask, mask, "outsideMask flags", selection},
      {"NTRBOTH", s.tracersOutsideBoth, both, "outsideMask and outsideRedshiftCut or outsideDistanceCut both flag",
       selection},
      {"NTRBOX", s.tracersOutsideBox, outside, "outsideBox flags", box}};
    for (const auto& a : agree)
      if (std::get<4>(a) && std::get<1>(a) != std::get<2>(a))
        h.fail(std::string(std::get<0>(a)) + " records " + std::to_string(std::get<1>(a)) + " tracers, where " +
               std::get<3>(a) + " " + std::to_string(std::get<2>(a)));
  }

  void read_lightcone_parts (const Header& h, otswap::Result& r, const std::string& file,
                             const std::string& product)
  {
    const bool profile = h.one("MPSPART"), distances = h.one("DISTPART");
    if (r.geometry == otswap::Geometry::Box && (profile || distances))
      h.fail(std::string("it declares ") + (profile ? "MPSPART" : "DISTPART") + " = 1 in a box file; only a "
             "lightcone has an mps profile and a distance table");
    if (profile) r.mpsProfile = read_profile(h, file, product);
    if (distances) r.distances = read_table(h, file, product);
  }

}


// ============================================================================


void otswap::io::writeDisplacementMean (const std::string& file, const Result& result,
                                        const std::vector<DisplacementGroup>& groups,
                                        const bool lightconeTables)
{
  using G = DisplacementGroup;
  static const char* const names[] = {"Id", "TracerSky", "LagrangianSky", "Tracer", "Lagrangian",
                                      "Displacement", "ValidRealizations", "Selection", "OutsideBox"};
  const bool lightcone = result.geometry != Geometry::Box;
  std::vector<G> chosen = groups;
  if (chosen.empty() && lightcone)
    chosen = {G::TracerSky, G::LagrangianSky, G::Tracer, G::Lagrangian, G::Displacement,
              G::ValidRealizations, G::Selection};
  else if (chosen.empty()) {
    chosen = {G::Tracer, G::Lagrangian, G::Displacement, G::ValidRealizations};
    if (result.selection.boxLimits) chosen.push_back(G::OutsideBox);
  }
  if (groups.empty() && !result.ids.empty()) chosen.insert(chosen.begin(), G::Id);
  check_groups(chosen, {G::TracerSky, G::LagrangianSky, G::Selection}, lightcone, names,
               {G::OutsideBox});
  check_result(result);
  internal::check_flags(result);
  internal::check_ids(result.ids, result.nObjects);

  const std::size_t n = result.nObjects;
  std::vector<Group> out;
  for (const G g : chosen) {
    switch (g) {
    case G::Id:
      out.push_back(id_group(result.ids));
      break;
    case G::TracerSky:
      check_size(result.tracersSky.size(), 3 * n, "tracersSky");
      out.push_back(triple(result.tracersSky, "trac", kSky,
                           "observed right ascension, declination and redshift of the tracer",
                           kDeg, true));
      break;
    case G::LagrangianSky:
      check_size(result.lagrangianSky.size(), 3 * n, "lagrangianSky");
      out.push_back(triple(result.lagrangianSky, "lagr", kSky,
                           "mean Lagrangian position on the sky; redshift NaN beyond the table",
                           kDeg, true));
      break;
    case G::Tracer:
      check_size(result.tracers.size(), 3 * n, "tracers");
      out.push_back(triple(result.tracers, "trac", kXyz, "comoving position of the tracer", kLength,
                           false));
      break;
    case G::Lagrangian:
      check_size(result.lagrangian.size(), 3 * n, "lagrangian");
      out.push_back(triple(result.lagrangian, "lagr", kXyz,
                           "mean Lagrangian position, tracer + mean displacement", kLength, false));
      break;
    case G::Displacement:
      check_size(result.meanDisplacement.size(), 3 * n, "meanDisplacement");
      out.push_back(triple(result.meanDisplacement, "displ", kXyz,
                           "mean displacement over the valid realizations", kLength, false));
      break;
    case G::ValidRealizations: {
      check_size(result.validRealizations.size(), n, "validRealizations");
      const std::vector<unsigned>* v = &result.validRealizations;
      out.push_back({{column("nValidRec", 'J', "number of valid realizations of the tracer")},
                     [v] (const std::size_t row, double* values, std::int64_t*) {
                       values[0] = (double)(*v)[row];
                     }});
      break;
    }
    case G::Selection: {
      const Result* r = &result;
      out.push_back({{column("outsideRedshiftCut", 'J', "1 if left out of the reconstruction by the redshift cut"),
                      column("outsideMask", 'J', "1 if left out of the reconstruction by the mask")},
                     [r] (const std::size_t row, double* values, std::int64_t*) {
                       values[0] = r->outsideRedshiftCut.empty() ? 0. : (double)r->outsideRedshiftCut[row];
                       values[1] = r->outsideMask.empty() ? 0. : (double)r->outsideMask[row];
                     }});
      if (has_distance_cut(result))
        out.push_back({{distance_cut_column()},
                       [r] (const std::size_t row, double* values, std::int64_t*) {
                         values[0] = r->outsideDistanceCut.empty() ? 0. : (double)r->outsideDistanceCut[row];
                       }});
      break;
    }
    case G::OutsideBox: {
      const Result* r = &result;
      out.push_back({{column("outsideBox", 'J', "1 if left out of the reconstruction by the box limits")},
                     [r] (const std::size_t row, double* values, std::int64_t*) {
                       values[0] = r->outsideBox.empty() ? 0. : (double)r->outsideBox[row];
                     }});
      break;
    }
    }
  }

  WriteOptions options;
  options.precision = kPrecision;
  options.keywords = result_keywords("displacements", result,
                                     !internal::fits_name(file) && !result.periodic);
  const std::vector<internal::TablePart> parts =
    lightcone_parts(result, kMeanProduct, lightconeTables, options.keywords);
  write_groups(file, out, n, options, kMainExtname, parts);
}


// ============================================================================


void otswap::io::writeDisplacementComplete (const std::string& file, const Result& result,
                                            const bool lightconeTables)
{
  const std::size_t n = result.nObjects;
  const std::size_t rows = (std::size_t)result.nRealizations * n;
  const bool lightcone = result.geometry != Geometry::Box;
  check_result(result);
  check_size(result.tracers.size(), 3 * n, "tracers");
  if (lightcone) check_size(result.tracersSky.size(), 3 * n, "tracersSky");
  check_size(result.displacement.size(), 3 * rows, "displacement");
  check_size(result.valid.size(), rows, "valid");
  internal::check_flags(result);
  internal::check_ids(result.ids, n);

  std::vector<Column> columns {column("realization", 'J', "realization, from 0"), id_column()};
  if (lightcone) {
    columns.push_back(column("tracRA", 'D', "observed right ascension of the tracer, as given", "deg"));
    columns.push_back(column("tracDec", 'D', "observed declination of the tracer", "deg"));
    columns.push_back(column("tracRed", 'D', "observed redshift of the tracer"));
  }
  const std::size_t xyz = columns.size();
  for (const char* c : kXyz) columns.push_back(column(std::string("trac") + c, 'D',
                                                      "comoving position of the tracer"));
  for (const char* c : kXyz)
    columns.push_back(column(std::string("displ") + c, 'D', "displacement in this realization: matched random "
                             "minus tracer"));
  columns.push_back(column("valid", 'J', "1 valid, 0 rejected by a filter or left out"));
  columns.push_back(column("outsideRedshiftCut", 'J', "1 if left out of the reconstruction by the redshift cut"));
  columns.push_back(column("outsideMask", 'J', "1 if left out of the reconstruction by the mask"));
  columns.push_back(column("outsideBox", 'J', "1 if left out of the reconstruction by the box limits"));
  const bool distanceCut = has_distance_cut(result);
  if (distanceCut) columns.push_back(distance_cut_column());

  internal::TablePart primary;
  primary.extname = kMainExtname;
  primary.columns = std::move(columns);
  primary.nRows = rows;
  primary.options.precision = kLossless;
  primary.options.keywords = result_keywords("complete displacements", result);
  const std::vector<internal::TablePart> further =
    lightcone_parts(result, kCompleteProduct, lightconeTables, primary.options.keywords);
  const Result* r = &result;
  primary.fillRow = [r, n, lightcone, xyz, distanceCut] (const std::size_t row, std::vector<double>& values,
                                            std::vector<std::int64_t>& integers) {
    const std::size_t i = row % n;
    values[0] = (double)(row / n);
    integers[1] = id_of(r->ids, i);
    if (lightcone) {
      values[2] = r->tracersSky[3*i] * kRadToDeg;
      values[3] = r->tracersSky[3*i+1] * kRadToDeg;
      values[4] = r->tracersSky[3*i+2];
    }
    for (std::size_t c = 0; c < 3; ++c) {
      values[xyz+c] = r->tracers[3*i+c];
      values[xyz+3+c] = r->displacement[3*row+c];
    }
    values[xyz+6] = (double)r->valid[row];
    values[xyz+7] = r->outsideRedshiftCut.empty() ? 0. : (double)r->outsideRedshiftCut[i];
    values[xyz+8] = r->outsideMask.empty() ? 0. : (double)r->outsideMask[i];
    values[xyz+9] = r->outsideBox.empty() ? 0. : (double)r->outsideBox[i];
    if (distanceCut) values[xyz+10] = r->outsideDistanceCut.empty() ? 0. : (double)r->outsideDistanceCut[i];
  };

  std::vector<internal::TablePart> parts {primary};
  parts.insert(parts.end(), further.begin(), further.end());
  internal::write_parts(file, parts);
}


// ============================================================================


otswap::Result otswap::io::readDisplacementComplete (const std::string& file)
{
  const Header h {"cannot read the complete displacement file " + file, internal::read_keywords(file)};
  const std::string product = h.text("PRODUCT");
  const bool v010 = product == "displacement field" && h.text("OTSWAPV").compare(0, 4, "0.1.") == 0;
  if (product != "complete displacements" && !v010)
    h.fail("its PRODUCT is '" + product + "', where writeDisplacementComplete writes 'complete "
           "displacements' (and otswap 0.1 'displacement field')");

  Result r;
  read_result_keywords(h, r);
  const bool lightcone = r.geometry != Geometry::Box;
  const bool sky = lightcone && !v010;
  const std::size_t n = r.nObjects;
  const unsigned nRec = r.nRealizations;
  if (nRec > std::numeric_limits<std::size_t>::max() / n) h.fail("NOBJECTS x NREC overflows");
  const std::size_t rows = n * nRec;

  std::vector<std::string> columns;
  if (sky) columns = {"tracRA", "tracDec", "tracRed"};
  for (const char* p : {"trac", "displ"})
    for (const char* c : kXyz) columns.push_back(std::string(p) + c);
  std::vector<std::string> integerColumns {"realization", v010 ? "index" : "id", "valid", "outsideRedshiftCut",
                                           "outsideMask"};
  if (!v010) integerColumns.push_back("outsideBox");
  bool readDistanceCut = false;
  if (lightcone && !v010) {
    const bool fits = internal::fits_name(file);
    for (std::string name : columnNames(file)) {
      if (fits) for (char& c : name) c = (char)std::toupper((unsigned char)c);
      readDistanceCut = readDistanceCut || name == (fits ? "OUTSIDEDISTANCECUT" : "outsideDistanceCut");
    }
  }
  if (readDistanceCut) integerColumns.push_back("outsideDistanceCut");
  const internal::NumberedTable numbered = internal::read_numbered(file, "", columns, integerColumns);
  const Table& t = numbered.table;
  if (t.nRows != rows)
    h.fail("it holds " + std::to_string(t.nRows) + " rows, where NOBJECTS x NREC = " + std::to_string(n) +
           " x " + std::to_string(nRec) + " = " + std::to_string(rows) + " are expected");

  const std::size_t xyz = sky ? 3 : 0;
  std::vector<double> skyDegrees(sky ? 3 * n : 0);
  r.tracers.resize(3 * n);
  r.displacement.resize(3 * rows);
  r.valid.resize(rows);
  r.outsideRedshiftCut.resize(n);
  r.outsideMask.resize(n);
  r.outsideBox.assign(n, 0);
  r.outsideDistanceCut.assign(n, 0);
  r.ids.resize(n);
  for (std::size_t row = 0; row < rows; ++row) {
    const double* v = &t.values[row * t.nColumns];
    const std::int64_t* k = &t.integers[row * t.nIntegerColumns];
    if (k[0] != (std::int64_t)(row / n))
      h.fail(numbered.row(row) + " holds realization " + std::to_string(k[0]) + ", where " +
             std::to_string(row / n) + " is expected: the rows are the NOBJECTS = " + std::to_string(n) +
             " objects of realization 0, then those of realization 1, and so on");
    for (std::size_t c = 0; c < 3; ++c) r.displacement[3*row+c] = v[xyz+3+c];
    r.valid[row] = flag_of(h, k[2], "valid", numbered, row);
    if (row >= n) continue;
    for (std::size_t c = 0; c < 3; ++c) {
      r.tracers[3*row+c] = v[xyz+c];
      if (sky) skyDegrees[3*row+c] = v[c];
    }
    r.ids[row] = k[1];
    r.outsideRedshiftCut[row] = flag_of(h, k[3], "outsideRedshiftCut", numbered, row);
    r.outsideMask[row] = flag_of(h, k[4], "outsideMask", numbered, row);
    if (!v010) r.outsideBox[row] = flag_of(h, k[5], "outsideBox", numbered, row);
    if (readDistanceCut) r.outsideDistanceCut[row] = flag_of(h, k[6], "outsideDistanceCut", numbered, row);
  }

  bool sequential = true;
  for (std::size_t i = 0; sequential && i < n; ++i) sequential = r.ids[i] == (std::int64_t)i;
  if (sequential) r.ids.clear();
  try {
    internal::check_ids(r.ids, n);
    if (sky) r.tracersSky = skyToRadians(std::move(skyDegrees));
  }
  catch (const Error& e) {
    h.fail(e.what());
  }

  if (v010 && !lightcone) r.box = internal::bounding_box(r.tracers);
  check_counts(h, r, true, true);
  read_lightcone_parts(h, r, file, kCompleteProduct);

  recomputeMeans(r);
  return r;
}


// ============================================================================


otswap::Result otswap::io::readDisplacementMean (const std::string& file)
{
  const Header h {"cannot read the mean displacement file " + file, internal::read_keywords(file)};
  const std::string product = h.text("PRODUCT");
  if (product != "displacements")
    h.fail("its PRODUCT is '" + product + "', where a mean displacement file holds 'displacements'");

  Result r;
  read_result_keywords(h, r);
  const bool lightcone = r.geometry != Geometry::Box;
  const std::size_t n = r.nObjects;
  if (!h.find("NRECMEAN")) r.nRealizationsMean = r.nRealizations;
  r.nRealizations = 1;
  r.config.nRealizations = 1;

  const bool fits = internal::fits_name(file);
  const std::vector<std::string> names = columnNames(file);
  auto upper = [] (std::string text) {
    for (char& c : text) c = (char)std::toupper((unsigned char)c);
    return text;
  };
  auto has = [&] (const std::string& name) {
    for (const std::string& found : names)
      if (fits ? upper(found) == upper(name) : found == name) return true;
    return false;
  };
  auto any = [&] (const std::vector<std::string>& group) {
    return std::any_of(group.begin(), group.end(), has);
  };

  std::vector<std::string> columns;
  if (lightcone) columns = {"tracRA", "tracDec", "tracRed"};
  for (const char* p : {"trac", "displ"})
    for (const char* c : kXyz) columns.push_back(std::string(p) + c);
  std::vector<std::string> integerColumns {"nValidRec"};
  for (const std::vector<std::string>* required : {&columns, &integerColumns})
    for (const std::string& c : *required)
      if (!has(c)) h.fail("it has no column " + c + ", which a mean displacement file holds");

  const std::vector<std::string> lagrangian {"lagrX", "lagrY", "lagrZ"};
  const std::vector<std::string> lagrangianSky {"lagrRA", "lagrDec", "lagrRed"};
  const std::vector<std::string> selection {"outsideRedshiftCut", "outsideMask"};
  const bool readLagrangian = any(lagrangian);
  const bool readLagrangianSky = lightcone && any(lagrangianSky);
  const bool readId = has("id");
  const bool readSelection = lightcone && any(selection);
  const bool readBox = !lightcone && has("outsideBox");
  const bool readDistanceCut = lightcone && has("outsideDistanceCut");
  const std::size_t atLagrangian = columns.size();
  if (readLagrangian) columns.insert(columns.end(), lagrangian.begin(), lagrangian.end());
  const std::size_t atLagrangianSky = columns.size();
  if (readLagrangianSky) columns.insert(columns.end(), lagrangianSky.begin(), lagrangianSky.end());
  const std::size_t atId = integerColumns.size();
  if (readId) integerColumns.push_back("id");
  const std::size_t atSelection = integerColumns.size();
  if (readSelection) integerColumns.insert(integerColumns.end(), selection.begin(), selection.end());
  const std::size_t atBox = integerColumns.size();
  if (readBox) integerColumns.push_back("outsideBox");
  const std::size_t atDistanceCut = integerColumns.size();
  if (readDistanceCut) integerColumns.push_back("outsideDistanceCut");

  const internal::NumberedTable numbered = internal::read_numbered(file, "", columns, integerColumns);
  const Table& t = numbered.table;
  if (t.nRows != n)
    h.fail("it holds " + std::to_string(t.nRows) + " rows, where NOBJECTS = " + std::to_string(n) +
           " are expected");

  const std::size_t xyz = lightcone ? 3 : 0;
  std::vector<double> skyDegrees(lightcone ? 3 * n : 0);
  std::vector<double> lagrangianDegrees(readLagrangianSky ? 3 * n : 0);
  std::vector<double> lagrangianRead(readLagrangian ? 3 * n : 0);
  std::vector<unsigned> counts(n);
  r.tracers.resize(3 * n);
  r.displacement.resize(3 * n);
  r.valid.resize(n);
  r.outsideRedshiftCut.assign(n, 0);
  r.outsideMask.assign(n, 0);
  r.outsideBox.assign(n, 0);
  r.outsideDistanceCut.assign(n, 0);
  if (readId) r.ids.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    const double* v = &t.values[i * t.nColumns];
    const std::int64_t* k = &t.integers[i * t.nIntegerColumns];
    for (std::size_t c = 0; c < 3; ++c) {
      if (lightcone) skyDegrees[3*i+c] = v[c];
      r.tracers[3*i+c] = v[xyz+c];
      r.displacement[3*i+c] = v[xyz+3+c];
      if (readLagrangian) lagrangianRead[3*i+c] = v[atLagrangian+c];
      if (readLagrangianSky) lagrangianDegrees[3*i+c] = v[atLagrangianSky+c];
    }
    if (k[0] < 0 || k[0] > (std::int64_t)r.nRealizationsMean)
      h.fail("the column nValidRec holds " + std::to_string(k[0]) + " at " + numbered.row(i) +
             "; it must lie in [0, " + std::to_string(r.nRealizationsMean) +
             "], the number of realizations averaged");
    counts[i] = (unsigned)k[0];
    r.valid[i] = k[0] > 0 ? 1 : 0;
    if (readId) r.ids[i] = k[atId];
    if (readSelection) {
      r.outsideRedshiftCut[i] = flag_of(h, k[atSelection], "outsideRedshiftCut", numbered, i);
      r.outsideMask[i] = flag_of(h, k[atSelection+1], "outsideMask", numbered, i);
    }
    if (readBox) r.outsideBox[i] = flag_of(h, k[atBox], "outsideBox", numbered, i);
    if (readDistanceCut)
      r.outsideDistanceCut[i] = flag_of(h, k[atDistanceCut], "outsideDistanceCut", numbered, i);
  }

  bool sequential = true;
  for (std::size_t i = 0; sequential && i < r.ids.size(); ++i) sequential = r.ids[i] == (std::int64_t)i;
  if (sequential) r.ids.clear();
  try {
    internal::check_ids(r.ids, n);
    if (lightcone) r.tracersSky = skyToRadians(std::move(skyDegrees));
    if (readLagrangianSky) lagrangianDegrees = skyToRadians(std::move(lagrangianDegrees));
  }
  catch (const Error& e) {
    h.fail(e.what());
  }

  check_counts(h, r, readSelection, readBox);
  read_lightcone_parts(h, r, file, kMeanProduct);

  recomputeMeans(r);
  r.meanDisplacement = r.displacement;
  r.validRealizations = std::move(counts);
  if (readLagrangian) r.lagrangian = std::move(lagrangianRead);
  if (readLagrangianSky) {
    r.lagrangianSky = std::move(lagrangianDegrees);
    std::vector<double> unused;
    if (r.lagrangian.size() == 3 * n) internal::sky_of_positions(r.lagrangian, nullptr, unused, &r.lagrangianDistance);
    else r.lagrangianDistance.clear();
  }
  return r;
}


// ============================================================================


void otswap::io::writeRealSpaceCatalog (const std::string& file, const RealSpaceCatalog& catalog,
                                        const std::vector<CatalogGroup>& groups)
{
  using G = CatalogGroup;
  static const char* const names[] = {"Id", "Sky", "Cartesian", "ValidRealizations", "Neighbours",
                                      "Shift", "Status"};
  const bool lightcone = catalog.geometry != Geometry::Box;
  std::vector<G> chosen = groups;
  if (chosen.empty()) {
    chosen = lightcone ? std::vector<G>{G::Sky, G::Cartesian, G::ValidRealizations, G::Neighbours, G::Status}
                       : std::vector<G>{G::Cartesian, G::ValidRealizations, G::Neighbours, G::Status};
    if (!catalog.ids.empty()) chosen.insert(chosen.begin(), G::Id);
  }
  check_groups(chosen, {G::Sky}, lightcone, names);
  internal::check_ids(catalog.ids, catalog.nObjects);

  const std::size_t n = catalog.nObjects;
  const RealSpaceCatalog* c = &catalog;
  std::vector<Group> out;
  for (const G g : chosen) {
    switch (g) {
    case G::Id:
      out.push_back(id_group(catalog.ids));
      break;
    case G::Sky:
      check_size(catalog.sky.size(), 3 * n, "sky");
      out.push_back(triple(catalog.sky, "trac", kSky,
                           "right ascension and declination of the tracer, corrected redshift",
                           kDeg, true));
      break;
    case G::Cartesian:
      check_size(catalog.cartesian.size(), 3 * n, "cartesian");
      out.push_back(triple(catalog.cartesian, "trac", kXyz, "corrected comoving position", kLength, false));
      break;
    case G::ValidRealizations:
      check_size(catalog.validRealizations.size(), n, "validRealizations");
      out.push_back({{column("nValidRec", 'J', "number of valid OT realizations of the tracer")},
                     [c] (const std::size_t row, double* values, std::int64_t*) {
                       values[0] = (double)c->validRealizations[row];
                     }});
      break;
    case G::Neighbours:
      check_size(catalog.nNeighbours.size(), n, "nNeighbours");
      check_size(catalog.nRealizationsAveraged.size(), n, "nRealizationsAveraged");
      out.push_back({{column("nNeighbours", 'J', "valid tracers averaged within 3 sigma, the tracer "
                                                 "included if valid"),
                      column("nRealizationsAveraged", 'J', "sum of their nValidRec")},
                     [c] (const std::size_t row, double* values, std::int64_t*) {
                       values[0] = (double)c->nNeighbours[row];
                       values[1] = (double)c->nRealizationsAveraged[row];
                     }});
      break;
    case G::Shift:
      check_size(catalog.shift.size(), n, "shift");
      check_size(catalog.factor.size(), n, "factor");
      out.push_back({{column("shift", 'D', "shift applied along the line of sight"),
                      column("rsdFactor", 'D', "f/(b + 3f/5)")},
                     [c] (const std::size_t row, double* values, std::int64_t*) {
                       values[0] = c->shift[row];
                       values[1] = c->factor[row];
                     }});
      break;
    case G::Status:
      check_size(catalog.status.size(), n, "status");
      out.push_back({{column("status", 'J', "0 corrected, 1 moved by neighbours, 2 no valid neighbour, "
                                            "3 left out")},
                     [c] (const std::size_t row, double* values, std::int64_t*) {
                       values[0] = (double)(int)c->status[row];
                     }});
      break;
    }
  }

  WriteOptions options;
  options.precision = kPrecision;
  options.keywords = common("real-space catalogue", catalog.geometry, n);
  options.keywords.push_back({"SIGMA", number(catalog.sigma), "width of the average, in coordinate units"});
  options.keywords.push_back({"WEIGHTED", catalog.weightByRealizations ? "1" : "0",
                              "neighbours weighted by their valid realizations"});
  if (lightcone)
    options.keywords.push_back({"NEXTRAP", integer(catalog.nExtrapolated),
                                "tracers at which b(z) was extrapolated"});
  else {
    options.keywords.push_back({"AXIS", integer(catalog.axis), "line-of-sight axis"});
    options.keywords.push_back({"ZBOX", number(catalog.boxRedshift), "redshift of the box"});
    options.keywords.push_back({"BIAS", number(catalog.boxBias), "linear bias of the tracers"});
  }
  write_groups(file, out, n, options);
}


// ============================================================================


void otswap::io::writeMpsProfile (const std::string& file, const MpsProfile& profile)
{
  const bool inDistance = !profile.distance.empty();
  if (inDistance && !profile.redshift.empty())
    throw Error("the mps profile holds both redshifts and distances");
  const std::vector<double>& centres = inDistance ? profile.distance : profile.redshift;
  const std::size_t n = centres.size();
  if (n == 0) throw Error("cannot write an empty mean particle separation profile");
  check_size(profile.mps.size(), n, "the mps of the profile");
  check_size(profile.count.size(), n, "the counts of the profile");

  Column centre = profile_centre_column(inDistance);
  centre.data = centres;
  std::vector<Column> columns {
    centre,
    {"MPS", 'D', "mean particle separation in the bin", "", profile.mps, {}},
    {"nTracers", 'J', "tracers in the bin", "", std::vector<double>(n), {}}};
  for (std::size_t i = 0; i < n; ++i) columns[2].data[i] = (double)profile.count[i];

  WriteOptions options;
  options.precision = kPrecision;
  options.keywords = {{"PRODUCT", "mps profile", "what the file holds"},
                      {"OTSWAPV", OTSWAP_VERSION, "otswap version"}};
  profile_range_keywords(profile, options.keywords);
  options.keywords.push_back({"MPSREPR", number(profile.representative),
                              "count-weighted median mps, coordinate units"});
  write(file, columns, options);
}

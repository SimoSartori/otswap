# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2026 by Simone Sartori, simone.sartori@inaf.it
"""Tests for the Python bindings.

They cover every function and property of the package, and what only exists
at the language boundary: the conversion of array-like inputs and angle
units, the read-only views on a result and their lifetime, the in-place
update made by reject_mask_crossings, the release of the GIL and the mapping
of every invalid input onto otswap.Error.

The bit-identity tests compare the bindings with the C++ library run on the
same inputs by tests/cpp_reference.cpp. They need the path of that executable
in the environment variable OTSWAP_CPP_REFERENCE, and are skipped without it.
"""

import _thread
import gc
import math
import os
import re
import subprocess
import sys
import threading
import time

import numpy as np
import pytest

import otswap


# --------------------------------------------------------------------------
# helpers

SPHERE_DEG2 = 4 * math.pi * (180 / math.pi) ** 2


def fits_card(key, value):
    """One 80-character FITS header card."""
    if isinstance(value, bool):
        text = f"{'T' if value else 'F':>20}"
    elif isinstance(value, int):
        text = f"{value:>20}"
    else:
        text = f"'{value:<8}'"
    return f"{key:<8}= {text}".ljust(80)


def fits_block(cards):
    header = "".join(cards) + "END".ljust(80)
    return header.ljust(-(-len(header) // 2880) * 2880).encode("ascii")


def write_mask(path, pixels, nside, ordering="RING"):
    """A HEALPix map as written by healpy: one BINTABLE column of 1024
    floats per row in HDU 2, with NSIDE and ORDERING in its header."""
    pixels = np.asarray(pixels, dtype=">f4")
    assert pixels.size == 12 * nside * nside and pixels.size % 1024 == 0
    nrows = pixels.size // 1024
    primary = fits_block([fits_card("SIMPLE", True), fits_card("BITPIX", 8),
                          fits_card("NAXIS", 0), fits_card("EXTEND", True)])
    table = fits_block([
        fits_card("XTENSION", "BINTABLE"), fits_card("BITPIX", 8),
        fits_card("NAXIS", 2), fits_card("NAXIS1", 4096), fits_card("NAXIS2", nrows),
        fits_card("PCOUNT", 0), fits_card("GCOUNT", 1), fits_card("TFIELDS", 1),
        fits_card("TTYPE1", "SIGNAL"), fits_card("TFORM1", "1024E"),
        fits_card("PIXTYPE", "HEALPIX"), fits_card("ORDERING", ordering),
        fits_card("NSIDE", nside), fits_card("FIRSTPIX", 0),
        fits_card("LASTPIX", pixels.size - 1)])
    data = pixels.tobytes()
    data += b"\0" * (-len(data) % 2880)
    with open(path, "wb") as f:
        f.write(primary + table + data)
    return str(path)


# NSIDE 16, RING: rings 28 to 36 are pixels [1248, 1824), the band around the
# equator where every direction with |sin(dec)| < 0.145 falls, and none with
# |sin(dec)| > 0.21.
BAND_NSIDE = 16
BAND_PIXELS = (1248, 1824)


@pytest.fixture(scope="module")
def band_mask(tmp_path_factory):
    pixels = np.ones(12 * BAND_NSIDE ** 2)
    pixels[BAND_PIXELS[0]:BAND_PIXELS[1]] = 0
    return write_mask(tmp_path_factory.mktemp("mask") / "band.fits", pixels, BAND_NSIDE)


@pytest.fixture(scope="module")
def sieve_mask(tmp_path_factory):
    """NSIDE 256, every seventh pixel unobserved: most displacements cross
    one."""
    pixels = np.ones(12 * 256 ** 2)
    pixels[::7] = 0
    return write_mask(tmp_path_factory.mktemp("mask") / "sieve.fits", pixels, 256)


@pytest.fixture(scope="module")
def holes_mask(tmp_path_factory):
    """NSIDE 256, NESTED, one block of 4 x 4 pixels in seven unobserved: arcs
    cross runs of several unobserved pixels, so each limit up to 3 rejects
    some displacements and keeps others."""
    pixels = np.ones(12 * 256 ** 2)
    pixels[(np.arange(pixels.size) // 16) % 7 == 0] = 0
    return write_mask(tmp_path_factory.mktemp("mask") / "holes.fits", pixels, 256, "NESTED")


@pytest.fixture(scope="module")
def full_mask32(tmp_path_factory):
    return write_mask(tmp_path_factory.mktemp("mask") / "full32.fits",
                      np.ones(12 * 32 ** 2), 32)


def box_catalogue(n_side=8, spacing=10.0, seed=1):
    """A jittered lattice of n_side^3 points, mps = spacing."""
    rng = np.random.default_rng(seed)
    g = (np.arange(n_side) + 0.5) * spacing
    lattice = np.stack(np.meshgrid(g, g, g, indexing="ij"), axis=-1).reshape(-1, 3)
    return lattice + rng.uniform(-0.3, 0.3, lattice.shape) * spacing


TABLE_ARGS = dict(omega_m=0.3, h=0.7, z_min=0.0, z_max=1.5, n_samples=4000)
# The names a message for a wrong value must not hold, in either language.
IDENTIFIERS = ("nRealizations", "n_realizations", "config.", "nBins", "n_bins", "zMin", "z_min", "zMax",
               "z_max", "nSamples", "n_samples", "cellSize", "cell_size", "convergence =", "OmegaM",
               "omega_m", "w0", "sigma")
RA_DEG = (10.0, 40.0)
DEC_DEG = (-15.0, 15.0)
Z_RANGE = (0.3, 0.6)


def patch_area_deg2():
    ra = np.deg2rad(RA_DEG)
    dec = np.deg2rad(DEC_DEG)
    return (ra[1] - ra[0]) * (np.sin(dec[1]) - np.sin(dec[0])) * (180 / math.pi) ** 2


def sky_catalogue(table, n, seed):
    """n directions uniform in the patch, at distances uniform in comoving
    volume between the redshifts of Z_RANGE; angles in degrees."""
    rng = np.random.default_rng(seed)
    ra = rng.uniform(*RA_DEG, n)
    sin_dec = rng.uniform(*np.sin(np.deg2rad(DEC_DEG)), n)
    d0, d1 = table.distance_at(list(Z_RANGE))
    d = np.cbrt(rng.uniform(d0 ** 3, d1 ** 3, n))
    return np.column_stack([ra, np.rad2deg(np.arcsin(sin_dec)), table.redshift_at(d)])


@pytest.fixture(scope="module")
def table():
    return otswap.DistanceTable.flat(**TABLE_ARGS)


@pytest.fixture(scope="module")
def lightcone(table):
    """Sky coordinates in degrees of 1600 tracers and 4800 randoms."""
    return sky_catalogue(table, 1600, 11), sky_catalogue(table, 4800, 12)


def lightcone_result(table, lightcone, **kwargs):
    """reconstruct_lightcone on the sky arrays, or reconstruct_lightcone_cartesian
    when tracers and randoms are given."""
    tracers_sky, randoms_sky = lightcone
    options = dict(sky_area_deg2=patch_area_deg2(), n_bins=3, distances=table,
                   angle_unit="deg", config=otswap.Config(n_realizations=2, seed=5))
    options.update(kwargs)
    if "tracers" in kwargs:
        return otswap.reconstruct_lightcone_cartesian(options.pop("tracers"), options.pop("randoms"), **options)
    return otswap.reconstruct_lightcone(tracers_sky, randoms_sky, **options)


def same_bytes(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return a.dtype == b.dtype and a.shape == b.shape and a.tobytes() == b.tobytes()


def result_arrays(result):
    return {name: getattr(result, name) for name in
            ("displacement", "valid", "valid_realizations", "mean_displacement")}


def matched(result):
    """The random matched to each tracer in each realization, the tracer plus
    its displacement: the random within rounding."""
    return result.tracers + result.displacement


def pool_index(points, pool, atol=1e-9):
    """The row of pool each point is, within atol in every coordinate;
    fails the test for a point that is none of them."""
    index = []
    for p in points.reshape(-1, 3):
        gap = np.abs(pool - p).max(axis=1)
        assert gap.min() <= atol, f"{p} is none of the pool"
        index.append(int(gap.argmin()))
    return np.array(index)


# --------------------------------------------------------------------------
# the package


def test_exports():
    assert sorted(otswap.__all__) == sorted([
        "__version__", "AngleUnit", "BiasTable", "BoxLimits", "Config", "CorrectionConfig", "CorrectionStatus", "DistanceCut", "DistanceTable",
        "Error", "ExtrapolationWarning", "Mask", "MpsProfile", "NeighbourAverage", "RealSpaceCatalog",
        "RedshiftCut", "Result", "SelectionCounts",
        "axis_projection", "measure_mps_profile", "measure_mps_profile_cartesian", "neighbour_average", "openmp_root", "point_to_sky", "radial_projection",
        "real_space_box", "real_space_lightcone", "recompute_means", "reconstruct_box",
        "reconstruct_lightcone", "reconstruct_lightcone_cartesian", "reject_mask_crossings", "rsd_factor", "rsd_factor_box",
        "shift_along_axis", "shift_radially",
        "to_cartesian", "to_sky", "Verbosity"])
    for name in otswap.__all__:
        assert hasattr(otswap, name)
    assert otswap.AngleUnit.__args__ == ("deg", "rad")
    assert otswap.Verbosity.__args__ == ("silent", "normal", "detailed")


def test_version_is_the_one_cmake_generates():
    from pathlib import Path
    assert isinstance(otswap.__version__, str)
    cmake = Path(__file__).resolve().parent.parent / "CMakeLists.txt"
    if not cmake.exists():
        pytest.skip("run from outside the source tree")
    declared = re.search(r"project\(otswap VERSION ([0-9.]+)", cmake.read_text()).group(1)
    assert otswap.__version__ == declared


def test_error_is_a_runtime_error():
    assert issubclass(otswap.Error, RuntimeError)
    with pytest.raises(RuntimeError):
        otswap.DistanceTable.flat(-1.0, 0.7)


def test_stub_and_marker_are_installed():
    here = os.path.dirname(otswap.__file__)
    assert os.path.isfile(os.path.join(here, "__init__.pyi"))
    assert os.path.isfile(os.path.join(here, "io.pyi"))
    assert os.path.isfile(os.path.join(here, "py.typed"))


def test_openmp_root_names_the_shipped_runtime_or_none():
    root = otswap.openmp_root()
    here = os.path.dirname(os.path.abspath(otswap.__file__))
    shipped = (os.path.isfile(os.path.join(here, "openmp", "lib", "libomp.dylib"))
               and os.path.isfile(os.path.join(here, "openmp", "include", "omp.h")))
    if shipped:
        assert isinstance(root, str)
        assert os.path.realpath(root) == os.path.realpath(os.path.join(here, "openmp"))
    else:
        assert root is None
    assert not os.path.isdir(os.path.join(here, ".dylibs")) or not any(
        name.startswith("libomp") for name in os.listdir(os.path.join(here, ".dylibs")))
    with open(os.path.join(here, "__init__.pyi")) as f:
        assert "def openmp_root() -> Optional[str]:" in f.read()


def test_classes_have_no_public_constructor_where_the_spec_gives_none():
    with pytest.raises(TypeError):
        otswap.DistanceTable()
    with pytest.raises(TypeError):
        otswap.Result()


# --------------------------------------------------------------------------
# DistanceTable


def test_flat_defaults():
    default = otswap.DistanceTable.flat(0.3, 0.7)
    explicit = otswap.DistanceTable.flat(0.3, 0.7, w0=-1.0, wa=0.0, z_min=0.0,
                                         z_max=10.0, n_samples=50_000)
    z = np.linspace(0, 10, 101)
    assert same_bytes(default.distance_at(z), explicit.distance_at(z))
    assert default.min_redshift == 0.0 and default.max_redshift == 10.0
    assert default.has_growth_rate


def test_flat_properties_and_lookups(table):
    assert table.min_redshift == 0.0
    assert table.max_redshift == 1.5
    assert table.has_growth_rate is True
    z = np.linspace(0.01, 1.49, 50)
    d = table.distance_at(z)
    assert d.dtype == np.float64 and d.shape == z.shape
    assert np.all(np.diff(d) > 0)
    np.testing.assert_allclose(table.redshift_at(d), z, rtol=1e-10)
    f = table.growth_rate_at(z)
    assert np.all((f > 0.4) & (f < 1.0)) and np.all(np.diff(f) > 0)
    # at low z, D = c z / H0, which is 2997.92458 z in Mpc/h
    assert table.distance_at(1e-4) == pytest.approx(299792.458 / 100 * 1e-4, rel=1e-3)


def test_lookups_keep_the_shape_and_accept_array_likes(table):
    assert table.distance_at(0.5).shape == ()
    assert table.distance_at([[0.1, 0.2], [0.3, 0.4]]).shape == (2, 2)
    assert table.distance_at(np.array([0.1, 0.2], dtype=np.float32)).dtype == np.float64
    strided = np.linspace(0.1, 1.0, 20)[::3]
    assert same_bytes(table.distance_at(strided), table.distance_at(strided.copy()))
    assert table.redshift_at([]).shape == (0,)


def test_from_table():
    z = np.linspace(0.0, 2.0, 201)
    d = 3000.0 * z
    f = 0.5 + 0.1 * z
    t = otswap.DistanceTable.from_table(z, d, f)
    assert t.has_growth_rate and t.min_redshift == 0.0 and t.max_redshift == 2.0
    assert t.distance_at(1.0) == pytest.approx(3000.0)
    assert t.redshift_at(1500.0) == pytest.approx(0.5)
    assert t.growth_rate_at(1.0) == pytest.approx(0.6)
    plain = otswap.DistanceTable.from_table(list(z), tuple(d))
    assert not plain.has_growth_rate
    with pytest.raises(otswap.Error):
        plain.growth_rate_at(0.5)


def test_table_arrays(table):
    z = np.linspace(0.0, 2.0, 201)
    t = otswap.DistanceTable.from_table(z, 3000.0 * z, 0.5 + 0.1 * z)
    assert same_bytes(t.redshift, z) and same_bytes(t.distance, 3000.0 * z)
    assert same_bytes(t.growth_rate, 0.5 + 0.1 * z)
    assert otswap.DistanceTable.from_table(z, 3000.0 * z).growth_rate is None
    for a in (t.redshift, t.distance, t.growth_rate):
        assert not a.flags.writeable
        with pytest.raises(ValueError):
            a[0] = 1.0
    view = otswap.DistanceTable.flat(0.3, 0.7, z_max=3.0, n_samples=3000).redshift
    assert view.shape == (3000,) and view[-1] == 3.0, "a view outlives its table"
    rebuilt = otswap.DistanceTable.from_table(table.redshift, table.distance, table.growth_rate)
    zs = np.linspace(table.min_redshift, table.max_redshift, 10001)
    d = table.distance_at(zs)
    assert same_bytes(rebuilt.distance_at(zs), d) and same_bytes(rebuilt.redshift_at(d), table.redshift_at(d))
    assert same_bytes(rebuilt.growth_rate_at(zs), table.growth_rate_at(zs))


@pytest.mark.parametrize("call", [
    lambda: otswap.DistanceTable.flat(-0.1, 0.7),
    lambda: otswap.DistanceTable.flat(0.3, 0.7, z_min=2.0, z_max=1.0),
    lambda: otswap.DistanceTable.flat(0.3, 0.7, n_samples=1),
    lambda: otswap.DistanceTable.flat(0.3, 0.7, n_samples=-5),
    lambda: otswap.DistanceTable.flat(0.3, 0.7, n_samples=2.5),
    lambda: otswap.DistanceTable.flat("0.3", 0.7),
    lambda: otswap.DistanceTable.from_table([0.0, 1.0, 0.5], [0.0, 1.0, 2.0]),
    lambda: otswap.DistanceTable.from_table([0.0], [0.0]),
    lambda: otswap.DistanceTable.from_table([[0.0, 1.0]], [[0.0, 1.0]]),
    lambda: otswap.DistanceTable.from_table(["a", "b"], [0.0, 1.0]),
    lambda: otswap.DistanceTable.from_table([0.0, 1.0], [0.0, 1.0], [0.5]),
])
def test_distance_table_errors(call):
    with pytest.raises(otswap.Error):
        call()


@pytest.mark.parametrize("kwargs, text", [
    (dict(omega_m=-0.1), "the matter density parameter is -0.100000; it must lie in (0, 1]"),
    (dict(h=0.0), "the dimensionless Hubble parameter is 0.000000; it must be positive"),
    (dict(wa=math.inf),
     "the parameters of the dark-energy equation of state are -1.000000 and inf; both must be finite"),
    (dict(z_min=-0.1),
     "the lowest redshift of the distance table is -0.100000; it must be finite and non-negative"),
    (dict(z_min=2.0, z_max=1.0),
     "the highest redshift of the distance table is 1.000000; it must be finite and above the lowest, "
     "2.000000"),
    (dict(n_samples=1), "the number of redshift samples of the distance table is 1; it must be at least 2"),
])
def test_distance_table_messages_name_no_argument(kwargs, text):
    """The library's messages, as in C++, with no name of either language."""
    assert not any(name in text for name in IDENTIFIERS), text
    args = dict(omega_m=0.3, h=0.7)
    args.update(kwargs)
    with pytest.raises(otswap.Error, match="^" + re.escape(text) + "$"):
        otswap.DistanceTable.flat(**args)


def test_lookups_raise_outside_the_table(table):
    with pytest.raises(otswap.Error):
        table.distance_at([0.5, 1.6])
    with pytest.raises(otswap.Error):
        table.redshift_at(-1.0)
    with pytest.raises(otswap.Error):
        table.growth_rate_at(2.0)
    with pytest.raises(otswap.Error):
        table.distance_at("x")


# --------------------------------------------------------------------------
# to_cartesian


def test_to_cartesian_round_trips(table, lightcone):
    sky = lightcone[0]
    xyz = otswap.to_cartesian(sky, table, angle_unit="deg")
    assert xyz.shape == sky.shape and xyz.dtype == np.float64
    r = np.linalg.norm(xyz, axis=1)
    np.testing.assert_allclose(r, table.distance_at(sky[:, 2]), rtol=1e-12)
    np.testing.assert_allclose(table.redshift_at(r), sky[:, 2], rtol=1e-9)
    ra = np.rad2deg(np.arctan2(xyz[:, 1], xyz[:, 0])) % 360
    dec = np.rad2deg(np.arcsin(xyz[:, 2] / r))
    np.testing.assert_allclose(ra, sky[:, 0], rtol=0, atol=1e-10)
    np.testing.assert_allclose(dec, sky[:, 1], rtol=0, atol=1e-10)


def test_to_cartesian_deg_and_rad_are_identical(table, lightcone):
    sky = lightcone[0]
    rad = np.column_stack([np.deg2rad(sky[:, 0]), np.deg2rad(sky[:, 1]), sky[:, 2]])
    assert same_bytes(otswap.to_cartesian(sky, table, angle_unit="deg"),
                      otswap.to_cartesian(rad, table, angle_unit="rad"))


def test_to_cartesian_accepts_array_likes(table):
    sky = [[20.0, 5.0, 0.4], [30.0, -5.0, 0.5]]
    expected = otswap.to_cartesian(np.array(sky), table, angle_unit="deg")
    assert same_bytes(otswap.to_cartesian(sky, table, angle_unit="deg"), expected)
    fortran = np.asfortranarray(np.array(sky, dtype=np.float32))
    assert otswap.to_cartesian(fortran, table, angle_unit="deg").shape == (2, 3)
    assert otswap.to_cartesian(np.empty((0, 3)), table, angle_unit="rad").shape == (0, 3)


@pytest.mark.parametrize("sky, kwargs", [
    (np.zeros((4, 2)), dict(angle_unit="deg")),
    (np.zeros(3), dict(angle_unit="deg")),
    ([[20.0, 5.0, 0.4]], dict(angle_unit="degrees")),
    ([[20.0, 5.0, 0.4]], dict(angle_unit=None)),
    ([[20.0, 5.0, 3.0]], dict(angle_unit="deg")),
    ([[20.0, 5.0, np.nan]], dict(angle_unit="deg")),
    ([[20.0, 5.0, "a"]], dict(angle_unit="deg")),
])
def test_to_cartesian_errors(table, sky, kwargs):
    with pytest.raises(otswap.Error):
        otswap.to_cartesian(sky, table, **kwargs)


def test_to_cartesian_needs_a_table_and_a_keyword_unit(table):
    with pytest.raises(otswap.Error):
        otswap.to_cartesian([[20.0, 5.0, 0.4]], "table", angle_unit="deg")
    with pytest.raises(TypeError):
        otswap.to_cartesian([[20.0, 5.0, 0.4]], table)
    with pytest.raises(TypeError):
        otswap.to_cartesian([[20.0, 5.0, 0.4]], table, "deg")


def to_degrees(sky):
    """Right ascension and declination to degrees as the binding converts
    them, with 360 folded to 0."""
    out = np.array(sky, dtype=np.float64)
    out[:, :2] *= 180.0 / math.pi
    out[out[:, 0] >= 360.0, 0] = 0.0
    return out


def test_to_sky_inverts_to_cartesian(table, lightcone):
    sky = lightcone[0]
    back = otswap.to_sky(otswap.to_cartesian(sky, table, angle_unit="deg"), table, angle_unit="deg")
    assert back.shape == sky.shape and back.dtype == np.float64
    np.testing.assert_allclose(back[:, :2], sky[:, :2], rtol=0, atol=1e-12)
    np.testing.assert_allclose(back[:, 2], sky[:, 2], rtol=0, atol=1e-12)
    rad = otswap.to_sky(otswap.to_cartesian(sky, table, angle_unit="deg"), table, angle_unit="rad")
    assert same_bytes(back, to_degrees(rad))


def test_to_sky_rows_and_the_fold(table):
    xyz = [[1000.0, -1e-17, 0.0], [np.nan, 1.0, 1.0], [0.0, 0.0, 0.0], [0.0, 1000.0, 1000.0],
           [-1000.0, -1e-3, 0.0]]
    deg = otswap.to_sky(xyz, table, angle_unit="deg")
    rad = otswap.to_sky(xyz, table, angle_unit="rad")
    assert deg[0, 0] == 0.0 and rad[0, 0] == 0.0
    assert np.isnan(deg[1]).all() and np.isnan(rad[1]).all()
    assert (deg[2] == 0.0).all()
    assert deg[3, 0] == pytest.approx(90.0, abs=1e-12) and deg[3, 1] == pytest.approx(45.0, abs=1e-12)
    assert (deg[[0, 2, 3, 4], 0] < 360.0).all() and (rad[[0, 2, 3, 4], 0] < 2 * math.pi).all()
    assert deg[4, 0] == pytest.approx(180.0, abs=1e-4)
    assert otswap.to_sky(np.empty((0, 3)), table, angle_unit="deg").shape == (0, 3)


@pytest.mark.parametrize("xyz, kwargs", [
    (np.zeros((4, 2)), dict(angle_unit="deg")),
    ([[1.0, np.inf, 1.0]], dict(angle_unit="deg")),
    ([[1.0e5, 0.0, 0.0]], dict(angle_unit="deg")),
    ([[1.0, 1.0, 1.0]], dict(angle_unit="degrees")),
])
def test_to_sky_errors(table, xyz, kwargs):
    with pytest.raises(otswap.Error):
        otswap.to_sky(xyz, table, **kwargs)


def test_point_to_sky(table):
    """The distance and angles of to_sky, bit for bit, in both units, without
    a table and without raising on a value; NaN rows all NaN."""
    xyz = np.array([[1000.0, -1e-17, 0.0], [np.nan, 1.0, 1.0], [0.0, 0.0, 0.0], [0.0, 1000.0, 1000.0],
                    [-1000.0, -1e-3, 0.0], [1.0e5, 0.0, 0.0], [np.inf, 0.0, 0.0]])
    finite = [0, 2, 3, 4]
    for unit in ("deg", "rad"):
        p = otswap.point_to_sky(xyz, angle_unit=unit)
        s = otswap.to_sky(xyz[finite], table, angle_unit=unit)
        assert p.shape == (7, 3) and same_bytes(p[finite, 1:], s[:, :2])
        x, y, z = xyz[finite].T
        assert same_bytes(p[finite, 0], np.sqrt(x * x + y * y + z * z))
        assert np.isnan(p[1]).all() and (p[2] == 0.0).all()
        assert p[5, 0] == 1.0e5 and p[6, 0] == math.inf
    with pytest.raises(otswap.Error):
        otswap.point_to_sky(np.zeros((2, 2)), angle_unit="deg")
    with pytest.raises(otswap.Error):
        otswap.point_to_sky(xyz, angle_unit="degrees")
    with pytest.raises(TypeError):
        otswap.point_to_sky(xyz, "deg")


def test_distance_cut_class():
    whole = otswap.DistanceCut()
    assert whole.min == -math.inf and whole.max == math.inf and repr(whole) == "DistanceCut(min=-inf, max=inf)"
    cut = otswap.DistanceCut(800.0, 1200.0)
    assert eval(repr(cut), {"DistanceCut": otswap.DistanceCut}) == cut
    assert otswap.DistanceCut((800.0, 1200.0)) == cut and otswap.DistanceCut(800.0).max == math.inf
    assert cut != otswap.RedshiftCut(800.0, 1200.0)
    cut.max = 1000.0
    assert cut == otswap.DistanceCut(800.0, 1000.0)
    with pytest.raises(TypeError):
        hash(cut)
    with pytest.raises(otswap.Error, match="max must be a real number"):
        cut.max = None


def test_geometry_of_each_path(table, lightcone, tmp_path):
    """The sky path gives lightcone_sky, the Cartesian path lightcone_cartesian, a box box; the
    catalogue and a file written and read back keep it; an old 'lightcone' is read as sky."""
    tracers_sky, randoms_sky = lightcone
    tracers = otswap.to_cartesian(tracers_sky, table, angle_unit="deg")
    randoms = otswap.to_cartesian(randoms_sky, table, angle_unit="deg")
    quiet = otswap.Config(n_realizations=2, seed=5, verbosity="silent")
    sky = lightcone_result(table, lightcone, n_bins=2, config=quiet)
    cart = lightcone_result(table, lightcone, tracers=tracers, randoms=randoms, n_bins=2, config=quiet)
    assert sky.geometry == "lightcone_sky" and cart.geometry == "lightcone_cartesian"
    bias = otswap.BiasTable([0.0, 1.0], [1.5, 1.5])
    correction = otswap.CorrectionConfig(verbosity="silent")
    assert otswap.real_space_lightcone(sky, distances=table, bias=bias, sigma=10.0,
                                       correction=correction).geometry == "lightcone_sky"
    assert otswap.real_space_lightcone(cart, distances=table, bias=bias, sigma=10.0,
                                       correction=correction).geometry == "lightcone_cartesian"
    for name, result in (("sky", sky), ("cart", cart)):
        for ext in (".dat", ".fits"):
            path = str(tmp_path / f"{name}{ext}")
            otswap.io.write_displacement_complete(path, result)
            back = otswap.io.read_displacement_complete(path, angle_unit="deg")
            assert back.geometry == result.geometry
    old = tmp_path / "old.dat"
    otswap.io.write_displacement_mean(str(old), sky)
    old.write_text(old.read_text().replace("GEOMETRY = lightcone_sky", "GEOMETRY = lightcone"))
    assert otswap.io.read_displacement_mean(str(old), angle_unit="deg").geometry == "lightcone_sky"
    old.write_text(old.read_text().replace("GEOMETRY = lightcone", "GEOMETRY = sphere"))
    with pytest.raises(otswap.Error, match="not box, lightcone_sky or lightcone_cartesian"):
        otswap.io.read_displacement_mean(str(old), angle_unit="deg")


def test_from_arrays_outside_distance_cut(table, lightcone):
    tracers_sky, randoms_sky = lightcone
    tracers = otswap.to_cartesian(tracers_sky, table, angle_unit="deg")
    randoms = otswap.to_cartesian(randoms_sky, table, angle_unit="deg")
    cut = tuple(float(d) for d in table.distance_at([0.0, 0.55]))
    r = lightcone_result(table, lightcone, tracers=tracers, randoms=randoms, n_bins=2, distance_cut=cut)
    rebuilt = otswap.Result.from_arrays(r.displacement, r.valid, r.tracers, tracers_sky=r.tracers_sky,
                                        angle_unit="deg", distances=table,
                                        outside_distance_cut=r.outside_distance_cut, geometry="lightcone_sky")
    assert np.array_equal(rebuilt.outside_distance_cut, r.outside_distance_cut) and r.outside_distance_cut.any()
    assert same_bytes(rebuilt.mean_displacement, r.mean_displacement)
    plain = otswap.Result.from_arrays(r.displacement, r.valid, r.tracers, geometry="box")
    assert not plain.outside_distance_cut.any()


def test_to_sky_needs_a_table_and_a_keyword_unit(table):
    with pytest.raises(otswap.Error):
        otswap.to_sky([[1.0, 1.0, 1.0]], "table", angle_unit="deg")
    with pytest.raises(TypeError):
        otswap.to_sky([[1.0, 1.0, 1.0]], table, "deg")
    with pytest.raises(otswap.Error, match="wider redshift range"):
        otswap.to_sky([[1.0, 1.0, 1.0], [1.0e5, 0.0, 0.0]], table, angle_unit="rad")


# --------------------------------------------------------------------------
# Mask


def test_mask_properties(band_mask):
    mask = otswap.Mask(band_mask)
    assert mask.nside == BAND_NSIDE
    npix = 12 * BAND_NSIDE ** 2
    observed = npix - (BAND_PIXELS[1] - BAND_PIXELS[0])
    assert mask.sky_area_deg2 == pytest.approx(SPHERE_DEG2 * observed / npix, rel=1e-12)


def test_mask_allows(band_mask):
    mask = otswap.Mask(band_mask)
    ra = np.linspace(0, 359, 360)
    for sin_dec, expected in [(0.0, False), (0.14, False), (-0.14, False),
                              (0.22, True), (-0.22, True), (0.9, True)]:
        dec = np.full_like(ra, np.rad2deg(np.arcsin(sin_dec)))
        allowed = mask.allows(ra, dec, angle_unit="deg")
        assert allowed.dtype == np.bool_ and allowed.shape == ra.shape
        assert np.all(allowed == expected)
        assert same_bytes(mask.allows(np.deg2rad(ra), np.deg2rad(dec), angle_unit="rad"), allowed)


def test_mask_allows_broadcasts(band_mask):
    mask = otswap.Mask(band_mask)
    grid = mask.allows(np.array([0.0, 90.0, 180.0])[:, None], [0.0, 45.0], angle_unit="deg")
    assert grid.shape == (3, 2)
    assert not grid[:, 0].any() and grid[:, 1].all()
    assert mask.allows(10.0, 60.0, angle_unit="deg").shape == ()
    assert mask.allows(10.0, 60.0, angle_unit="deg")


@pytest.mark.parametrize("call", [
    lambda m: m.allows([1.0, 2.0], [1.0, 2.0, 3.0], angle_unit="deg"),
    lambda m: m.allows([1.0], [1.0], angle_unit="radians"),
    lambda m: m.allows(["a"], [1.0], angle_unit="deg"),
    lambda m: m.allows([1.0], [np.nan], angle_unit="deg"),
    lambda m: m.allows([np.inf], [1.0], angle_unit="deg"),
    lambda m: m.allows([1.0], [np.nextafter(90.0, 91.0)], angle_unit="deg"),
    lambda m: m.allows([1.0], [np.nextafter(np.pi / 2, 2.0)], angle_unit="rad"),
])
def test_mask_allows_errors(band_mask, call):
    with pytest.raises(otswap.Error):
        call(otswap.Mask(band_mask))


def test_mask_errors(tmp_path):
    with pytest.raises(otswap.Error):
        otswap.Mask(str(tmp_path / "missing.fits"))
    with pytest.raises(otswap.Error):
        otswap.Mask(42)


def test_mask_observed_above_zero(tmp_path):
    values = [0.5, 1e-30, 2.0, 1.0, 0.0, -0.0, -1.0, -1.6375e30, np.nan, -np.inf, np.inf]
    observed = [True, True, True, True, False, False, False, False, False, False, True]
    pixels = np.ones(12 * 16 ** 2)
    pixels[:len(values)] = values
    mask = otswap.Mask(write_mask(tmp_path / "values.fits", pixels, 16))
    # the centres of RING pixels 0 to 11: the first two rings of NSIDE 16
    centres = []
    for first, count in [(0, 4), (4, 8)]:
        z = 1 - (first // 4 + 1) ** 2 / (3 * 16 ** 2)
        for k in range(count):
            centres.append((360 * (k + 0.5) / count, math.degrees(math.asin(z))))
    ra, dec = np.array(centres[:len(values)]).T
    assert mask.allows(ra, dec, angle_unit="deg").tolist() == observed
    assert mask.sky_area_deg2 == pytest.approx(SPHERE_DEG2 * (pixels.size - 6) / pixels.size,
                                               rel=1e-12)


def test_mask_nested_ordering(tmp_path):
    pixels = np.ones(12 * 16 ** 2)
    pixels[:1024] = 0
    ring = otswap.Mask(write_mask(tmp_path / "ring.fits", pixels, 16, "RING"))
    nested = otswap.Mask(write_mask(tmp_path / "nested.fits", pixels, 16, "NESTED"))
    assert ring.sky_area_deg2 == nested.sky_area_deg2
    ra, dec = np.meshgrid(np.linspace(0, 359, 90), np.linspace(-89, 89, 45))
    assert (ring.allows(ra, dec, angle_unit="deg") != nested.allows(ra, dec, angle_unit="deg")).any()


# Mask.from_array

# A RING or NESTED map of NSIDE 16 holding integers from -4 to 6.
TWIN_VALUES = (np.arange(12 * 16 ** 2) * 7919) % 11 - 4


def same_mask(a, b):
    """NSIDE, sky area, and allows on a 181 x 91 grid, the poles included."""
    ra, dec = np.meshgrid(np.linspace(0, 360, 181), np.linspace(-90, 90, 91))
    return (a.nside == b.nside and a.sky_area_deg2 == b.sky_area_deg2
            and same_bytes(a.allows(ra, dec, angle_unit="deg"), b.allows(ra, dec, angle_unit="deg")))


@pytest.mark.parametrize("nest", [False, True])
@pytest.mark.parametrize("dtype", [np.float64, np.float32, np.int32, np.uint8, np.bool_])
def test_mask_from_array_matches_its_fits_twin(tmp_path, dtype, nest):
    raw = TWIN_VALUES if np.dtype(dtype).kind in "if" else np.clip(TWIN_VALUES, 0, None)
    values = raw.astype(dtype)
    fits = otswap.Mask(write_mask(tmp_path / "twin.fits", values.astype(np.float64), 16,
                                  "NESTED" if nest else "RING"))
    assert same_mask(otswap.Mask.from_array(values, nest=nest), fits)


def test_mask_from_array_follows_the_ordering():
    ring = otswap.Mask.from_array(TWIN_VALUES)
    nested = otswap.Mask.from_array(TWIN_VALUES, nest=True)
    assert ring.nside == nested.nside == 16
    assert not same_mask(ring, nested)
    assert same_mask(ring, otswap.Mask.from_array(TWIN_VALUES, False))


def test_mask_from_array_observed_above_zero():
    values = [0.5, 1e-30, 1e-300, 1e300, np.inf, 0.0, -0.0, -1.0, -1.6375e30, np.nan, -np.inf]
    observed = [True, True, True, True, True, False, False, False, False, False, False]
    pixels = np.ones(12 * 16 ** 2)
    pixels[:len(values)] = values
    mask = otswap.Mask.from_array(pixels)
    centres = []
    for first, count in [(0, 4), (4, 8)]:
        z = 1 - (first // 4 + 1) ** 2 / (3 * 16 ** 2)
        for k in range(count):
            centres.append((360 * (k + 0.5) / count, math.degrees(math.asin(z))))
    ra, dec = np.array(centres[:len(values)]).T
    assert mask.allows(ra, dec, angle_unit="deg").tolist() == observed
    assert mask.sky_area_deg2 == pytest.approx(SPHERE_DEG2 * (pixels.size - 6) / pixels.size,
                                               rel=1e-12)


def test_mask_from_array_input_forms():
    values = TWIN_VALUES.astype(np.float64)
    reference = otswap.Mask.from_array(values.copy())

    assert same_mask(otswap.Mask.from_array(values.tolist()), reference)

    read_only = values.copy()
    read_only.flags.writeable = False
    assert same_mask(otswap.Mask.from_array(read_only), reference)

    wide = np.zeros(2 * values.size)
    wide[::2] = values
    strided = wide[::2]
    assert not strided.flags.c_contiguous
    assert same_mask(otswap.Mask.from_array(strided), reference)

    # read once: changing the source afterwards changes nothing
    source = values.copy()
    mask = otswap.Mask.from_array(source)
    source[:] = 0
    assert same_mask(mask, reference)
    mask = otswap.Mask.from_array(strided)
    wide[:] = 0
    assert same_mask(mask, reference)


def test_mask_from_array_reads_float64_in_place():
    import tracemalloc

    def traced_peak(values):
        tracemalloc.start()
        try:
            before = tracemalloc.get_traced_memory()[0]
            otswap.Mask.from_array(values)
            return tracemalloc.get_traced_memory()[1] - before
        finally:
            tracemalloc.stop()

    values = np.ones(12 * 256 ** 2)
    assert traced_peak(values) < values.nbytes // 8
    # any other dtype is converted to float64 first
    assert traced_peak(values.astype(np.float32)) >= values.nbytes


@pytest.mark.parametrize("call", [
    lambda: otswap.Mask.from_array(np.ones((12, 16))),
    lambda: otswap.Mask.from_array(np.ones(12, dtype=np.complex128)),
    lambda: otswap.Mask.from_array(["a"] * 12),
    lambda: otswap.Mask.from_array([1.0, None] * 6),
    lambda: otswap.Mask.from_array(np.float64(1.0)),
    lambda: otswap.Mask.from_array([]),
    lambda: otswap.Mask.from_array(np.ones(13)),
    lambda: otswap.Mask.from_array(np.ones(24)),
    lambda: otswap.Mask.from_array(np.ones(12 * 3 ** 2), nest=True),
    lambda: otswap.Mask.from_array(np.ones(12), nest="yes"),
    lambda: otswap.Mask.from_array(np.ones(12), nest=1),
    lambda: otswap.Mask.from_array([[1.0, 2.0], [3.0]]),
])
def test_mask_from_array_errors(call):
    with pytest.raises(otswap.Error):
        call()


def test_mask_from_array_nside_three_is_ring_only():
    assert otswap.Mask.from_array(np.ones(12 * 3 ** 2)).nside == 3


def test_mask_fits_constructor_takes_no_ordering(band_mask):
    with pytest.raises(TypeError):
        otswap.Mask(band_mask, nest=True)


def test_stub_lists_from_array():
    stub = os.path.join(os.path.dirname(otswap.__file__), "__init__.pyi")
    with open(stub) as f:
        text = f.read()
    assert "def from_array(values: ArrayLike, nest: bool = False) -> \"Mask\":" in text


# --------------------------------------------------------------------------
# reconstruct_box and Result


def test_reconstruct_box_result():
    tracers = box_catalogue()
    result = otswap.reconstruct_box(tracers, mps=10.0, config=otswap.Config(n_realizations=3, seed=7))
    assert isinstance(result, otswap.Result)
    n = len(tracers)
    assert result.n_objects == n and result.n_realizations == 3
    assert result.displacement.shape == (3, n, 3) and result.displacement.dtype == np.float64
    assert result.tracers.shape == (n, 3) and result.tracers.dtype == np.float64
    assert result.valid.shape == (3, n) and result.valid.dtype == np.bool_
    assert result.valid.all()
    assert result.valid_realizations.shape == (n,) and result.valid_realizations.dtype == np.uint32
    assert np.all(result.valid_realizations == 3)
    assert result.mean_displacement.shape == (n, 3) and result.mean_displacement.dtype == np.float64
    np.testing.assert_allclose(result.mean_displacement, result.displacement.mean(axis=0),
                               rtol=1e-12, atol=1e-12)
    assert result.filtered_nside == 0
    # the generated randoms fill the bounding box of the tracers
    lo, hi = tracers.min(axis=0), tracers.max(axis=0)
    assert np.all(matched(result) >= lo) and np.all(matched(result) <= hi)
    # each realization matches every tracer to a distinct random
    for rec in range(3):
        assert len(np.unique(matched(result)[rec], axis=0)) == n


def test_reconstruct_box_with_randoms_uses_them():
    tracers = box_catalogue()
    rng = np.random.default_rng(3)
    randoms = rng.uniform(0, 80, (2 * len(tracers), 3))
    result = otswap.reconstruct_box(tracers, randoms, mps=10.0,
                                    config=otswap.Config(n_realizations=2, seed=4))
    # every matched random is one of them, and the two realizations use
    # disjoint subsets
    first, second = (set(pool_index(matched(result)[rec], randoms)) for rec in range(2))
    assert not first & second


def test_reconstruct_box_options_and_array_likes():
    tracers = box_catalogue()
    base = otswap.reconstruct_box(tracers, mps=10.0, config=otswap.Config(n_realizations=1, seed=9))
    again = otswap.reconstruct_box(tracers.tolist(), None, mps=10,
                                   config=otswap.Config(n_realizations=1, seed=np.int64(9)))
    assert same_bytes(base.displacement, again.displacement)
    fortran = otswap.reconstruct_box(np.asfortranarray(tracers), mps=10.0,
                                     config=otswap.Config(n_realizations=1, seed=9))
    assert same_bytes(base.displacement, fortran.displacement)
    other_seed = otswap.reconstruct_box(tracers, mps=10.0, config=otswap.Config(n_realizations=1, seed=10))
    assert not same_bytes(base.displacement, other_seed.displacement)
    loose = otswap.reconstruct_box(tracers, mps=10.0,
                                   config=otswap.Config(n_realizations=1, seed=9, convergence=0.5))
    assert loose.displacement.shape == base.displacement.shape


@pytest.mark.parametrize("with_randoms", [False, True])
def test_box_cell_size_affects_speed_only(with_randoms):
    tracers = box_catalogue()
    randoms = None
    if with_randoms:
        randoms = np.random.default_rng(6).uniform(0, 80, (2 * len(tracers), 3))
    results = [otswap.reconstruct_box(tracers, randoms, mps=10.0,
                                      config=otswap.Config(n_realizations=2, seed=9, cell_size=cell_size))
               for cell_size in (1.0, 2.0, 4.0, 8.0)]
    for result in results[1:]:
        for name, array in result_arrays(result).items():
            assert same_bytes(array, getattr(results[0], name)), name


def test_reconstruct_box_needs_keywords():
    tracers = box_catalogue()
    with pytest.raises(TypeError):
        otswap.reconstruct_box(tracers, None, 10.0)


def test_reconstruct_box_computes_the_mps_when_not_given():
    tracers = box_catalogue()
    computed = otswap.reconstruct_box(tracers, config=otswap.Config(n_realizations=2, seed=3))
    volume = np.prod(tracers.max(axis=0) - tracers.min(axis=0))
    assert computed.mps == pytest.approx((volume / len(tracers)) ** (1 / 3), rel=1e-13)
    given = otswap.reconstruct_box(tracers, mps=computed.mps, config=otswap.Config(n_realizations=2, seed=3))
    assert same_bytes(computed.displacement, given.displacement) and given.mps == computed.mps
    flat = tracers.copy()
    flat[:, 2] = 1.0
    with pytest.raises(otswap.Error, match="span no volume"):
        otswap.reconstruct_box(flat)


@pytest.mark.parametrize("args, kwargs", [
    ((np.zeros((10, 2)),), dict(mps=1.0)),
    ((np.zeros(30),), dict(mps=1.0)),
    ((np.empty((0, 3)),), dict(mps=1.0)),
    ((box_catalogue(), np.empty((0, 3))), dict(mps=10.0)),
    ((box_catalogue(), []), dict(mps=10.0)),
    ((box_catalogue(), np.zeros((10, 3))), dict(mps=10.0)),
    ((box_catalogue(), np.zeros((600, 4))), dict(mps=10.0)),
    ((box_catalogue(),), dict(mps=0.0)),
    ((box_catalogue(),), dict(mps="ten")),
    ((box_catalogue(),), dict(mps=10.0, config=otswap.Config(n_realizations=0))),
    ((box_catalogue(),), dict(mps=10.0, config=otswap.Config(convergence=-0.1))),
    ((box_catalogue(),), dict(mps=10.0, config=otswap.Config(cell_size=0.0))),
    ((box_catalogue(),), dict(mps=10.0, config=None)),
    ((box_catalogue(),), dict(mps=10.0, config=dict(seed=1))),
    (([[1.0, 2.0, np.nan]] * 20,), dict(mps=1.0)),
    (([["a", "b", "c"]],), dict(mps=1.0)),
])
def test_reconstruct_box_errors(args, kwargs):
    with pytest.raises(otswap.Error):
        otswap.reconstruct_box(*args, **kwargs)


def test_config_defaults_repr_and_equality():
    c = otswap.Config()
    assert (c.n_realizations, c.convergence, c.seed, c.cell_size, c.reject_crossings,
            c.max_unobserved_pixels_crossed, c.verbosity) == (30, 1e-3, 0, 3.0, True, 0, "normal")
    assert repr(c) == ("Config(n_realizations=30, convergence=0.001, seed=0, cell_size=3.0, "
                       "reject_crossings=True, max_unobserved_pixels_crossed=0, verbosity='normal')")
    other = otswap.Config(n_realizations=3, convergence=0.25, seed=7, cell_size=2.5, reject_crossings=False,
                          max_unobserved_pixels_crossed=4, verbosity="detailed")
    assert eval(repr(other), {"Config": otswap.Config}) == other and other != c
    for name, value in (("n_realizations", 3), ("convergence", 0.25), ("seed", 7), ("cell_size", 2.5),
                        ("reject_crossings", False), ("max_unobserved_pixels_crossed", 4),
                        ("verbosity", "detailed")):
        changed = otswap.Config()
        setattr(changed, name, value)
        assert getattr(changed, name) == value and changed != c, name
        assert changed == otswap.Config(**{name: value}), name
    assert otswap.Config(convergence=math.nan) != otswap.Config(convergence=math.nan), "NaN is unequal"
    assert (c == otswap.CorrectionConfig()) is False and c != "Config()"
    with pytest.raises(TypeError):
        hash(c)
    with pytest.raises(TypeError):
        otswap.Config(2)
    with pytest.raises(TypeError):
        otswap.Config(sigma=1.0)
    with pytest.raises(AttributeError):
        c.log = None
    assert otswap.Config(seed=np.int64(9)).seed == 9 and otswap.Config(cell_size=2).cell_size == 2.0


@pytest.mark.parametrize("name, value, text", [
    ("n_realizations", -1, "n_realizations is -1; it must be a non-negative integer"),
    ("n_realizations", 2 ** 32, "n_realizations is 4294967296; it must lie in [0, 4294967295]"),
    ("n_realizations", 1.5, "n_realizations must be an integer"),
    ("seed", -1, "seed is -1; it must be a non-negative integer"),
    ("seed", 2 ** 32, "seed is 4294967296"),
    ("seed", "1", "seed must be an integer"),
    ("convergence", None, "convergence must be a real number"),
    ("cell_size", "4", "cell_size must be a real number"),
    ("reject_crossings", 1, "reject_crossings must be True or False"),
    ("max_unobserved_pixels_crossed", -1, "max_unobserved_pixels_crossed is -1"),
    ("verbosity", "loud", "verbosity must be"),
    ("verbosity", True, "verbosity must be"),
])
def test_config_converts_each_field_when_stored(name, value, text):
    with pytest.raises(otswap.Error, match=re.escape(text)):
        otswap.Config(**{name: value})
    c = otswap.Config()
    with pytest.raises(otswap.Error, match=re.escape(text)):
        setattr(c, name, value)
    assert c == otswap.Config(), "a refused value leaves the object as it was"


def test_config_values_are_checked_by_the_call(table, lightcone):
    """Stored as given, refused by the call with the library's message, which
    names no identifier of either language and reads as in C++."""
    stored = otswap.Config(n_realizations=0, convergence=2.0, cell_size=-1.0)
    assert (stored.n_realizations, stored.convergence, stored.cell_size) == (0, 2.0, -1.0)
    cases = [
        (dict(n_realizations=0), "the number of realizations is 0; it must be at least 1"),
        (dict(convergence=-0.1),
         "the convergence threshold is -0.100000; it must lie strictly between 0 and 1"),
        (dict(convergence=math.nan), "the convergence threshold is nan; it must lie strictly between 0 and 1"),
        (dict(cell_size=0.0),
         "the grid cell size is 0.000000 mean particle separations; it must be positive"),
    ]
    for fields, text in cases:
        assert not any(name in text for name in IDENTIFIERS), text
        config = otswap.Config(verbosity="silent", **fields)
        with pytest.raises(otswap.Error, match="^" + re.escape(text) + "$"):
            otswap.reconstruct_box(box_catalogue(), mps=10.0, config=config)
        with pytest.raises(otswap.Error, match="^" + re.escape(text) + "$"):
            lightcone_result(table, lightcone, config=config)


def test_config_is_copied_and_its_keywords_are_gone(capfd):
    tracers = box_catalogue()
    config = otswap.Config(n_realizations=2, verbosity="silent")
    r = otswap.reconstruct_box(tracers, mps=10.0, config=config)
    assert config.seed == 0 and r.config.seed != 0, "the drawn seed is the result's, not the argument's"
    assert config == otswap.Config(n_realizations=2, verbosity="silent")
    otswap.reconstruct_box(tracers, mps=10.0, config=otswap.Config(n_realizations=1, seed=1))
    assert "otswap: reconstructBox" in capfd.readouterr().out, "the default config is \"normal\""
    for gone in (dict(n_realizations=2), dict(convergence=1e-3), dict(seed=1), dict(cell_size=4.0),
                 dict(verbosity="silent")):
        with pytest.raises(TypeError):
            otswap.reconstruct_box(tracers, mps=10.0, **gone)


# Box limits on box_catalogue(): x <= 50 keeps the first five of the eight
# x slabs, 320 of the 512 tracers.
LIMITS = ((0.0, 0.0, 0.0), (50.0, 80.0, 80.0))


def test_box_limits_class():
    limits = otswap.BoxLimits(*LIMITS)
    assert limits.lower == (0.0, 0.0, 0.0) and limits.upper == (50.0, 80.0, 80.0)
    assert repr(limits) == "BoxLimits(lower=(0.0, 0.0, 0.0), upper=(50.0, 80.0, 80.0))"
    assert otswap.BoxLimits([0, 0, 0], np.array([1.5, 2, 3])).upper == (1.5, 2.0, 3.0)
    assert otswap.BoxLimits((np.nan, 0, 0), (1, 1, 1)).lower[0] != 0.0, "values are checked by the call"
    for lower, upper, match in (((0, 0), (1, 1, 1), "lower must hold three numbers"),
                                ((0, 0, 0), (1, 1, 1, 1), "upper must hold three numbers"),
                                ("abc", (1, 1, 1), "lower"), ((0, 0, 0), None, "upper")):
        with pytest.raises(otswap.Error, match=match):
            otswap.BoxLimits(lower, upper)
    assert limits == otswap.BoxLimits([0, 0, 0], [50, 80, 80]) and limits != otswap.BoxLimits(*LIMITS[::-1])
    assert otswap.BoxLimits((np.nan, 0, 0), (1, 1, 1)) != otswap.BoxLimits((np.nan, 0, 0), (1, 1, 1))
    assert (limits == LIMITS) is False and limits != "box"
    with pytest.raises(TypeError):
        hash(limits)
    # the one-argument form, which the implicit conversion of another module's
    # BoxLimits parameter calls
    assert otswap.BoxLimits(LIMITS) == limits and otswap.BoxLimits(np.array(LIMITS)) == limits
    with pytest.raises(TypeError):
        otswap.BoxLimits(((0, 0), (1, 1)))
    with pytest.raises(AttributeError):
        limits.lower = (1.0, 1.0, 1.0)


def test_redshift_cut_class():
    whole = otswap.RedshiftCut()
    assert whole.min == -math.inf and whole.max == math.inf
    assert repr(whole) == "RedshiftCut(min=-inf, max=inf)"
    cut = otswap.RedshiftCut(0.2, 0.8)
    assert (cut.min, cut.max) == (0.2, 0.8) and repr(cut) == "RedshiftCut(min=0.2, max=0.8)"
    assert eval(repr(cut), {"RedshiftCut": otswap.RedshiftCut}) == cut
    assert cut == otswap.RedshiftCut(min=0.2, max=0.8) == otswap.RedshiftCut(0.2, max=0.8)
    assert otswap.RedshiftCut(0.2).max == math.inf and otswap.RedshiftCut(max=0.8).min == -math.inf
    assert otswap.RedshiftCut(0, 1) == otswap.RedshiftCut(0.0, 1.0)
    # the one-argument form, which the implicit conversion of another module's
    # RedshiftCut parameter calls
    assert otswap.RedshiftCut((0.2, 0.8)) == cut and otswap.RedshiftCut([0, 1]) == otswap.RedshiftCut(0, 1)
    assert otswap.RedshiftCut(np.array([0.2, 0.8])) == cut
    cut.min, cut.max = 0.3, 0.6
    assert cut == otswap.RedshiftCut(0.3, 0.6) and cut != whole
    assert otswap.RedshiftCut(math.nan) != otswap.RedshiftCut(math.nan)
    assert (cut == (0.3, 0.6)) is False and cut != otswap.Config()
    stored = otswap.RedshiftCut(0.8, 0.2)
    assert (stored.min, stored.max) == (0.8, 0.2), "values are checked by the call"
    with pytest.raises(TypeError):
        hash(cut)
    for args, kwargs, text in (((None,), {}, "min must be a real number"), (("a",), {}, "min must be"),
                               (((0.2, 0.5, 0.8),), {}, "min must be a real number"),
                               ((0.2, "b"), {}, "max must be a real number"),
                               (((0.2, 0.8), 1.0), {}, "min must be a real number")):
        with pytest.raises(otswap.Error, match=text):
            otswap.RedshiftCut(*args, **kwargs)
    with pytest.raises(otswap.Error, match="max must be a real number"):
        cut.max = None
    assert cut == otswap.RedshiftCut(0.3, 0.6)


def test_reconstruct_box_limits():
    tracers = box_catalogue()
    limits = otswap.BoxLimits(*LIMITS)
    r = otswap.reconstruct_box(tracers, box=limits,
                               config=otswap.Config(n_realizations=2, seed=3, verbosity="silent"))
    outside = tracers[:, 0] > 50.0
    assert outside.sum() == 192
    flags = r.outside_box
    assert flags.dtype == np.bool_ and flags.shape == (512,) and not flags.flags.writeable
    assert np.array_equal(flags, outside) and not r.outside_mask.any() and not r.outside_redshift_cut.any()
    assert not r.valid[:, outside].any() and r.valid[:, ~outside].all()
    assert np.isnan(r.displacement[:, outside]).all()
    assert np.isnan(r.mean_displacement[outside]).all() and (r.valid_realizations[outside] == 0).all()
    assert same_bytes(r.tracers, tracers)
    drawn = matched(r)[:, ~outside]
    assert (drawn >= LIMITS[0]).all() and (drawn <= LIMITS[1]).all(), "drawn randoms fill the limits"
    assert r.mps == pytest.approx((50.0 * 80.0 * 80.0 / 320) ** (1 / 3), rel=1e-13)
    assert isinstance(r.box, otswap.BoxLimits) and r.box is not limits
    assert r.box.lower == limits.lower and r.box.upper == limits.upper
    s = r.selection
    assert s.box_limits.lower == limits.lower and s.box_limits.upper == limits.upper
    assert (s.tracers, s.tracers_outside_box, s.randoms, s.randoms_outside_box) == (512, 192, 0, 0)
    assert s.redshift_cut is None and not s.mask_applied
    assert repr(s) == "otswap: kept 320 of 512 tracers: 192 outside the box [0, 50] x [0, 80] x [0, 80]"

    pair = otswap.reconstruct_box(tracers, box=((0, 0, 0), np.array([50.0, 80.0, 80.0])),
                                  config=otswap.Config(n_realizations=2, seed=3, verbosity="silent"))
    assert same_bytes(pair.displacement, r.displacement), "a pair of corners is the same box"
    given_mps = otswap.reconstruct_box(tracers, box=limits, mps=r.mps,
                                       config=otswap.Config(n_realizations=2, seed=3, verbosity="silent"))
    assert same_bytes(given_mps.displacement, r.displacement)

    randoms = np.random.default_rng(5).uniform(-10.0, 90.0, (3000, 3))
    inside = np.all((randoms >= LIMITS[0]) & (randoms <= LIMITS[1]), axis=1)
    g = otswap.reconstruct_box(tracers, randoms, box=LIMITS,
                               config=otswap.Config(n_realizations=2, seed=3, verbosity="silent"))
    pool_index(matched(g)[:, ~outside], randoms[inside])  # only the given randoms inside the limits
    assert g.selection.randoms == 3000 and g.selection.randoms_outside_box == int((~inside).sum())


def test_reconstruct_box_periodic(tmp_path, table, capsys):
    tracers = box_catalogue() + 20.0               # in [20, 100): some lie outside the box
    cube = ((0.0, 0.0, 0.0), (80.0, 80.0, 80.0))
    config = otswap.Config(n_realizations=2, seed=3, verbosity="silent")
    r = otswap.reconstruct_box(tracers, box=cube, periodic=True, config=config)
    assert r.periodic and not otswap.reconstruct_box(tracers, config=config).periodic
    assert r.cell_side is not None and 0 < r.cell_side <= config.cell_size * r.mps
    lo, hi = np.array(cube[0]), np.array(cube[1])
    assert (r.tracers >= lo).all() and (r.tracers <= hi).all(), "tracers are wrapped into the box"
    assert not r.outside_box.any() and r.valid.all()
    s = r.selection
    assert s.periodic and s.tracers == 512 and s.randoms_wrapped == 0
    assert s.tracers_wrapped == int((~np.all((tracers >= lo) & (tracers <= hi), axis=1)).sum()) > 0
    assert (np.abs(r.displacement) <= 40.0).all(), "minimum-image displacements"
    assert (r.lagrangian >= lo).all() and (r.lagrangian <= hi).all()
    assert r.mps == pytest.approx((80.0 ** 3 / 512) ** (1 / 3), rel=1e-13)
    assert repr(s).startswith(f"otswap: wrapped {s.tracers_wrapped} of 512 tracers into the periodic box")

    noisy = otswap.Config(n_realizations=1, seed=3)
    otswap.reconstruct_box(tracers, box=cube, periodic=True, config=noisy)
    assert "wrapped" in capsys.readouterr().out

    with pytest.raises(otswap.Error, match="needs its limits"):
        otswap.reconstruct_box(tracers, periodic=True, config=config)
    with pytest.raises(otswap.Error, match="integer multiple"):
        otswap.reconstruct_box(tracers, box=((0, 0, 0), (80, 80, 120)), periodic=True, config=config)

    for name in ("p.dat", "p.fits"):
        path = tmp_path / name
        otswap.io.write_displacement_complete(path, r)
        back = otswap.io.read_displacement_complete(path)
        assert back.periodic and back.selection.periodic
        assert back.selection.tracers_wrapped == s.tracers_wrapped
        assert same_values(back.displacement, r.displacement) and same_values(back.lagrangian, r.lagrangian)
    assert b"PERIODIC" in (tmp_path / "p.dat").read_bytes()
    plain = otswap.reconstruct_box(tracers, config=config)
    otswap.io.write_displacement_complete(tmp_path / "plain.dat", plain)
    assert b"PERIODIC" not in (tmp_path / "plain.dat").read_bytes()

    rebuilt = otswap.Result.from_arrays(r.displacement, r.valid, r.tracers, periodic=True, box=cube,
                                        config=config, geometry="box")
    assert rebuilt.periodic and same_values(rebuilt.lagrangian, r.lagrangian)
    assert same_values(rebuilt.mean_displacement, r.mean_displacement)
    with pytest.raises(otswap.Error, match="needs the limits"):
        otswap.Result.from_arrays(r.displacement, r.valid, r.tracers, periodic=True, geometry="box")
    plain = otswap.Result.from_arrays(r.displacement, r.valid, r.tracers, box=cube, geometry="box")
    assert not plain.periodic and plain.box == otswap.BoxLimits(*cube)
    assert plain.selection.box_limits == plain.box

    moved = otswap.real_space_box(r, axis=2, redshift=0.5, distances=table, bias=1.5, sigma=10.0,
                                  correction=otswap.CorrectionConfig(verbosity="silent"))
    assert (moved.cartesian >= lo).all() and (moved.cartesian <= hi).all()


def test_neighbour_average_periodic():
    pos = np.array([[1.0, 40.0, 40.0], [79.0, 40.0, 40.0], [40.0, 10.0, 70.0]])
    values = np.array([1.0, 3.0, 0.0])
    valid = np.array([1, 1, 0])
    cube = ((0, 0, 0), (80, 80, 80))
    plain = otswap.neighbour_average(pos, values, valid, sigma=2.0)
    wrapped = otswap.neighbour_average(pos, values, valid, sigma=2.0, box=cube, periodic=True)
    assert plain.n_neighbours[0] == 1 and wrapped.n_neighbours[0] == 2
    w = math.exp(-0.5)
    assert wrapped.values[0] == pytest.approx((1 + 3 * w) / (1 + w), rel=1e-12)
    with pytest.raises(otswap.Error, match="needs the limits"):
        otswap.neighbour_average(pos, values, valid, sigma=2.0, periodic=True)
    with pytest.raises(otswap.Error, match="periodic = True"):
        otswap.neighbour_average(pos, values, valid, sigma=2.0, box=cube)


def test_reconstruct_box_without_limits_records_the_bounding_box():
    tracers = box_catalogue()
    for kwargs in (dict(), dict(mps=10.0)):
        r = otswap.reconstruct_box(tracers,
                                   config=otswap.Config(n_realizations=2, seed=3, verbosity="silent"), **kwargs)
        assert r.box.lower == tuple(tracers.min(axis=0)) and r.box.upper == tuple(tracers.max(axis=0))
        assert not r.outside_box.any() and r.selection.box_limits is None
        assert r.selection.tracers == 0 and repr(r.selection) == "SelectionCounts(no selection)"


# Without limits, given randoms reaching beyond the tracers widen the box,
# and the computed mps follows it; limits equal to that box change nothing.
def test_reconstruct_box_given_randoms_widen_the_box(capfd):
    tracers = box_catalogue()
    randoms = np.random.default_rng(9).uniform((-10.0, 0.0, 0.0), (80.0, 80.0, 85.0), (1024, 3))
    lo = np.minimum(tracers.min(axis=0), randoms.min(axis=0))
    hi = np.maximum(tracers.max(axis=0), randoms.max(axis=0))
    assert lo[0] < tracers.min(axis=0)[0] and hi[2] > tracers.max(axis=0)[2]
    config = otswap.Config(n_realizations=2, seed=3, verbosity="silent")
    r = otswap.reconstruct_box(tracers, randoms, config=config)
    assert r.box.lower == tuple(lo) and r.box.upper == tuple(hi)
    assert r.mps == pytest.approx((np.prod(hi - lo) / len(tracers)) ** (1 / 3), rel=1e-14)
    matched = tracers[None, :, :] + r.displacement
    assert np.all(matched >= lo - 1e-9) and np.all(matched <= hi + 1e-9)
    limited = otswap.reconstruct_box(tracers, randoms, box=(lo, hi), config=config)
    assert same_bytes(limited.displacement, r.displacement) and limited.mps == r.mps
    given = otswap.reconstruct_box(tracers, randoms, mps=10.0, config=config)
    assert given.box.lower == tuple(lo) and given.box.upper == tuple(hi)
    capfd.readouterr()
    detailed = otswap.reconstruct_box(tracers, randoms,
                                      config=otswap.Config(n_realizations=2, seed=3, verbosity="detailed"))
    assert capfd.readouterr()[0].startswith(
        f"otswap: mean particle separation {detailed.mps:g} in coordinate units "
        "(from the bounding box of the tracers and the given randoms)\n")


@pytest.mark.parametrize("with_randoms", [False, True])
def test_box_limits_on_the_bounding_box_change_nothing(with_randoms):
    tracers = box_catalogue()
    lo, hi = tracers.min(axis=0), tracers.max(axis=0)
    randoms = np.random.default_rng(8).uniform(lo, hi, (1500, 3)) if with_randoms else None
    a = otswap.reconstruct_box(tracers, randoms, box=(lo, hi),
                               config=otswap.Config(n_realizations=2, seed=3, verbosity="silent"))
    b = otswap.reconstruct_box(tracers, randoms,
                               config=otswap.Config(n_realizations=2, seed=3, verbosity="silent"))
    for name in ("displacement", "mean_displacement"):
        assert same_bytes(getattr(a, name), getattr(b, name)), name
    assert a.mps == b.mps


@pytest.mark.parametrize("box, randoms, match", [
    (((np.nan, 0, 0), (50, 80, 80)), None, "a bound of nan on axis x; every bound must be finite"),
    (((0, 0, 0), (50, 80, np.inf)), None, "a bound of inf on axis z"),
    (((0, 0, 0), (50, 0, 80)), None, "are \\[0.000000, 0.000000\\] on axis y; the lower bound must be below"),
    (((0, 0, 0), (12, 12, 12)), None, "the box \\[0.000000, 12.000000\\] x .* keeps 1 of 512 tracers"),
    (LIMITS, np.full((600, 3), 10.0), "keeps 600 of 600 randoms \\(0 dropped\\), for 320 tracers kept; "
                                      "2 realizations need 640"),
    ("box", None, "box cannot be converted"),
    (((0, 0), (1, 1)), None, "^box must be an otswap.BoxLimits or a pair of corners \\(\\(x0, y0, z0\\), "
                              "\\(x1, y1, z1\\)\\); it has shape \\(2, 2\\)$"),
    (((0, 0, 0), (1, 1, 1), (2, 2, 2)), None, "box must be an otswap.BoxLimits or a pair"),
])
def test_reconstruct_box_limit_errors(box, randoms, match):
    with pytest.raises(otswap.Error, match=match):
        otswap.reconstruct_box(box_catalogue(), randoms, box=box,
                               config=otswap.Config(n_realizations=2, verbosity="silent"))


def test_box_limits_report(capfd):
    tracers = box_catalogue()
    r = otswap.reconstruct_box(tracers, box=LIMITS, config=otswap.Config(n_realizations=1, seed=2))
    out, err = capfd.readouterr()
    box = "[0, 50] x [0, 80] x [0, 80]"
    assert out == (f"otswap: kept 320 of 512 tracers: 192 outside the box {box}\n"
                   + call_line("reconstructBox", r).replace("1 realizations", "1 realization") + "\n")
    assert "; 192 without a valid displacement" in out and err == ""
    randoms = np.random.default_rng(9).uniform(0.0, 100.0, (2000, 3))
    dropped = int((~np.all((randoms >= LIMITS[0]) & (randoms <= LIMITS[1]), axis=1)).sum())
    otswap.reconstruct_box(tracers, randoms, box=LIMITS,
                           config=otswap.Config(n_realizations=1, seed=2, verbosity="detailed"))
    lines = capfd.readouterr()[0].splitlines()
    assert lines[1] == f"otswap: kept {2000 - dropped} of 2000 randoms: {dropped} outside the box {box}"
    assert lines[2].endswith(" in coordinate units (from the box limits)") and len(lines) == 4
    otswap.reconstruct_box(tracers, randoms, box=LIMITS,
                           config=otswap.Config(n_realizations=1, seed=2, verbosity="silent"))
    assert capfd.readouterr() == ("", "")


class Stdout:
    """A sys.stdout that records what it is given and runs action on the
    write of the first newline."""

    def __init__(self, action=None):
        self.action = action
        self.writes = []

    def write(self, text):
        self.writes.append(text)
        if text == "\n" and len(self.writes) == 2 and self.action is not None:
            self.action()
        return len(text)

    def flush(self):
        pass


def stepwise_box_search():
    return otswap.reconstruct_box(box_catalogue(), box=LIMITS,
                                  config=otswap.Config(n_realizations=1, seed=2, verbosity="detailed"))


def test_report_lines_are_printed_one_by_one_in_step_order(monkeypatch):
    out = Stdout()
    monkeypatch.setattr(sys, "stdout", out)
    try:
        r = stepwise_box_search()
    finally:
        monkeypatch.undo()
    assert out.writes[1::2] == ["\n"] * 3
    box = "[0, 50] x [0, 80] x [0, 80]"
    assert out.writes[0::2] == [f"otswap: kept 320 of 512 tracers: 192 outside the box {box}",
                                f"otswap: mean particle separation {r.mps:g} in coordinate units (from the box "
                                "limits)",
                                call_line("reconstructBox", r).replace("1 realizations", "1 realization")]


def test_a_failing_call_keeps_its_lines_and_has_no_call_line(capfd):
    with pytest.raises(otswap.Error, match="the mean particle separation is -1.000000"):
        otswap.reconstruct_box(box_catalogue(), box=LIMITS, mps=-1.0,
                               config=otswap.Config(n_realizations=1, seed=2))
    assert capfd.readouterr() == ("otswap: kept 320 of 512 tracers: 192 outside the box "
                                  "[0, 50] x [0, 80] x [0, 80]\n", "")


def test_an_exception_from_print_is_raised_after_the_call(monkeypatch):
    def fail():
        raise ValueError("stdout is closed")

    out = Stdout(fail)
    monkeypatch.setattr(sys, "stdout", out)
    try:
        with pytest.raises(ValueError, match="stdout is closed"):
            stepwise_box_search()
    finally:
        monkeypatch.undo()
    assert len(out.writes) == 2, "nothing is printed after the exception"


@pytest.mark.parametrize("raised_by_print", (True, False))
def test_an_interrupt_stops_the_call_at_its_next_line(monkeypatch, raised_by_print):
    def interrupt():
        if raised_by_print:
            raise KeyboardInterrupt
        _thread.interrupt_main()

    out = Stdout(interrupt)
    monkeypatch.setattr(sys, "stdout", out)
    try:
        with pytest.raises(KeyboardInterrupt):
            stepwise_box_search()
    finally:
        monkeypatch.undo()
    assert len(out.writes) == 2, "nothing is printed after the interrupt"


def test_real_space_box_leaves_out_the_tracers_outside_the_limits(table):
    r = otswap.reconstruct_box(box_catalogue(), box=LIMITS,
                               config=otswap.Config(n_realizations=2, seed=3, verbosity="silent"))
    c = otswap.real_space_box(r, axis=2, redshift=0.5, distances=table, bias=1.5, sigma=10.0,
                              correction=otswap.CorrectionConfig(verbosity="silent"))
    out = r.outside_box
    assert (c.status[out] == otswap.CorrectionStatus.LEFT_OUT).all()
    assert (c.status[~out] != otswap.CorrectionStatus.LEFT_OUT).all()
    assert np.isnan(c.cartesian[out]).all() and (c.n_neighbours[out] == 0).all()


def test_result_views_are_read_only():
    result = otswap.reconstruct_box(box_catalogue(), mps=10.0, config=otswap.Config(n_realizations=2, seed=1))
    for name, array in result_arrays(result).items():
        assert not array.flags.writeable, name
        with pytest.raises(ValueError):
            array[...] = 0
        with pytest.raises(ValueError):
            array.flags.writeable = True
        writable = array.copy()
        writable[...] = 0
    for name in ("n_objects", "n_realizations", "displacement", "valid", "filtered_nside"):
        with pytest.raises(AttributeError):
            setattr(result, name, 0)


def test_result_views_share_the_result_memory():
    result = otswap.reconstruct_box(box_catalogue(), mps=10.0, config=otswap.Config(n_realizations=2, seed=1))
    for name, array in result_arrays(result).items():
        assert np.shares_memory(array, getattr(result, name)), name


def test_result_views_outlive_the_result():
    result = otswap.reconstruct_box(box_catalogue(), mps=10.0, config=otswap.Config(n_realizations=2, seed=1))
    views = result_arrays(result)
    copies = {name: array.copy() for name, array in views.items()}
    del result
    gc.collect()
    # allocate and free memory of the same size, so that freed memory would
    # be overwritten
    for _ in range(3):
        junk = otswap.reconstruct_box(box_catalogue(seed=2), mps=10.0,
                                      config=otswap.Config(n_realizations=2, seed=2))
        del junk
        gc.collect()
    for name, array in views.items():
        assert same_bytes(array, copies[name]), name


# --------------------------------------------------------------------------
# reconstruct_lightcone


def test_reconstruct_lightcone(table, lightcone):
    tracers_sky, randoms_sky = lightcone
    result = lightcone_result(table, lightcone)
    n = len(tracers_sky)
    assert result.n_objects == n and result.n_realizations == 2
    assert result.displacement.shape == (2, n, 3)
    assert result.valid.all() and np.all(result.valid_realizations == 2)
    tracers = otswap.to_cartesian(tracers_sky, table, angle_unit="deg")
    np.testing.assert_allclose(result.tracers, tracers, rtol=1e-12, atol=1e-8)
    # every matched random is one of the randoms
    randoms = otswap.to_cartesian(randoms_sky, table, angle_unit="deg")
    pool_index(matched(result), randoms)
    # displacements are of the order of the mean particle separation
    n_per_volume = n / (patch_area_deg2() / SPHERE_DEG2 * 4 / 3 * math.pi *
                        np.diff(table.distance_at(list(Z_RANGE)) ** 3)[0])
    mps = n_per_volume ** (-1 / 3)
    assert 0.2 * mps < np.median(np.linalg.norm(result.displacement, axis=2)) < 3 * mps


def test_reconstruct_neighbour_search_error(table, lightcone):
    """An error of the neighbour search is an otswap.Error whose message starts
    with "meshsearch: ", from reconstruct_box and every form of
    reconstruct_lightcone: a cell of 1e-12 mps needs more cells than the grid
    can count."""
    for mps in (10.0, None):
        with pytest.raises(otswap.Error, match="^meshsearch: "):
            otswap.reconstruct_box(box_catalogue(), mps=mps,
                                   config=otswap.Config(n_realizations=1, cell_size=1e-12, seed=1,
                                                        verbosity="silent"))
    tracers_sky, randoms_sky = lightcone
    tracers = otswap.to_cartesian(tracers_sky, table, angle_unit="deg")
    randoms = otswap.to_cartesian(randoms_sky, table, angle_unit="deg")
    full_sky = otswap.Mask.from_array(np.ones(12))
    for area in (dict(), dict(sky_area_deg2=None, mask=full_sky)):
        for cartesian in (dict(), dict(tracers=tracers, randoms=randoms)):
            with pytest.raises(otswap.Error, match="^meshsearch: "):
                tiny = otswap.Config(n_realizations=2, seed=5, cell_size=1e-12, verbosity="silent")
                lightcone_result(table, lightcone, config=tiny, **area, **cartesian)


def test_reconstruct_lightcone_deg_and_rad_are_identical(table, lightcone):
    tracers_sky, randoms_sky = lightcone

    def rad(sky):
        return np.column_stack([np.deg2rad(sky[:, 0]), np.deg2rad(sky[:, 1]), sky[:, 2]])

    in_deg = lightcone_result(table, lightcone)
    in_rad = lightcone_result(table, (rad(tracers_sky), rad(randoms_sky)), angle_unit="rad")
    for name, array in result_arrays(in_deg).items():
        assert same_bytes(array, getattr(in_rad, name)), name


def test_reconstruct_lightcone_with_cartesian_coordinates(table, lightcone):
    """From tracers and randoms: a profile in distance, measure_mps_profile's;
    the table only fills the redshifts; the angles and distances are
    point_to_sky's."""
    tracers_sky, randoms_sky = lightcone
    tracers = otswap.to_cartesian(tracers_sky, table, angle_unit="deg")
    randoms = otswap.to_cartesian(randoms_sky, table, angle_unit="deg")
    given = lightcone_result(table, lightcone, tracers=tracers, randoms=randoms)
    bare = lightcone_result(table, lightcone, tracers=tracers, randoms=randoms, distances=None)
    for name, array in result_arrays(given).items():
        assert same_bytes(array, getattr(bare, name)), name
    assert same_bytes(given.tracers, tracers)
    profile = given.mps_profile
    assert len(profile.distance) == 3 and len(profile.redshift) == 0 and np.isnan(profile.redshift_min)
    measured = otswap.measure_mps_profile_cartesian(tracers, sky_area_deg2=patch_area_deg2(), n_bins=3,
                                                    verbosity="silent")
    assert same_bytes(measured.mps, profile.mps) and same_bytes(measured.distance, profile.distance)
    angles = otswap.point_to_sky(tracers, angle_unit="deg")
    assert same_bytes(given.tracers_sky[:, :2], angles[:, 1:]) and same_bytes(bare.tracers_sky[:, :2], angles[:, 1:])
    assert np.isnan(bare.tracers_sky[:, 2]).all() and np.isnan(bare.lagrangian_sky[:, 2]).all()
    assert same_bytes(given.tracers_sky[:, 2], table.redshift_at(angles[:, 0]))
    assert same_bytes(given.lagrangian_distance, otswap.point_to_sky(given.lagrangian, angle_unit="deg")[:, 0])
    assert bare.distances is None and given.distances is not None
    # the Cartesian coordinates are used as given
    shifted = lightcone_result(table, lightcone, tracers=tracers + 1.0, randoms=randoms + 1.0)
    assert not same_bytes(shifted.displacement, given.displacement)


@pytest.mark.parametrize("kwargs, text", [
    (dict(distance_cut=(1.0, 0.5)), "its lower bound exceeds the upper one"),
    (dict(distance_cut=(np.nan, 1e4)), "a bound of the distance cut is NaN"),
    (dict(distance_cut=(1, 2, 3)), "a (min, max) pair"),
])
def test_reconstruct_lightcone_cartesian_errors(table, lightcone, kwargs, text):
    tracers_sky, randoms_sky = lightcone
    tracers = otswap.to_cartesian(tracers_sky, table, angle_unit="deg")
    randoms = otswap.to_cartesian(randoms_sky, table, angle_unit="deg")
    with pytest.raises(otswap.Error, match=re.escape(text)):
        otswap.reconstruct_lightcone_cartesian(tracers, randoms, sky_area_deg2=patch_area_deg2(), n_bins=3,
                                               angle_unit="deg", **kwargs)


def test_lightcone_functions_are_distinct(table, lightcone):
    """The sky and the Cartesian functions take their own arguments only, and a
    missing angle_unit is a TypeError in each."""
    tracers_sky, randoms_sky = lightcone
    tracers = otswap.to_cartesian(tracers_sky, table, angle_unit="deg")
    randoms = otswap.to_cartesian(randoms_sky, table, angle_unit="deg")
    area = dict(sky_area_deg2=patch_area_deg2(), n_bins=3)
    for call in (
        lambda: otswap.reconstruct_lightcone(tracers_sky, randoms_sky, distances=table, angle_unit="deg",
                                             distance_cut=(1.0, 2.0), **area),
        lambda: otswap.reconstruct_lightcone(tracers_sky, randoms_sky, tracers=tracers, distances=table,
                                             angle_unit="deg", **area),
        lambda: otswap.reconstruct_lightcone_cartesian(tracers, randoms, angle_unit="deg",
                                                       redshift_cut=(0.3, 0.5), **area),
        lambda: otswap.reconstruct_lightcone_cartesian(tracers, randoms, **area),
        lambda: otswap.reconstruct_lightcone_cartesian(tracers, angle_unit="deg", **area),
        lambda: otswap.measure_mps_profile(tracers_sky, distances=table, angle_unit="deg",
                                           distance_cut=(1.0, 2.0), **area),
        lambda: otswap.measure_mps_profile(tracers_sky, distances=table, **area),
        lambda: otswap.measure_mps_profile_cartesian(tracers, redshift_cut=(0.3, 0.5), **area),
        lambda: otswap.measure_mps_profile_cartesian(tracers, distances=table, **area),
        lambda: otswap.measure_mps_profile_cartesian(tracers, angle_unit="deg", **area),
    ):
        with pytest.raises(TypeError):
            call()


def test_lightcone_cell_size_affects_speed_only(table, lightcone):
    results = [lightcone_result(table, lightcone,
                                config=otswap.Config(n_realizations=2, seed=5, cell_size=cell_size))
               for cell_size in (1.0, 2.0, 4.0, 8.0)]
    for result in results[1:]:
        for name, array in result_arrays(result).items():
            assert same_bytes(array, getattr(results[0], name)), name


def test_reconstruct_lightcone_needs_keywords(table, lightcone):
    with pytest.raises(TypeError):
        otswap.reconstruct_lightcone(*lightcone, patch_area_deg2(), 3, table, "deg")
    with pytest.raises(TypeError):
        otswap.reconstruct_lightcone(*lightcone, sky_area_deg2=patch_area_deg2(), n_bins=3,
                                     distances=table)


@pytest.mark.parametrize("kwargs", [
    dict(angle_unit="rad "),
    dict(angle_unit=0),
    dict(n_bins=0),
    dict(n_bins=-1),
    dict(n_bins=100),
    dict(sky_area_deg2=-1.0),
    dict(sky_area_deg2="big"),
    dict(distances=None),
    dict(config=otswap.Config(n_realizations=5)),
    dict(config=None),
    dict(config=otswap.CorrectionConfig()),
    dict(tracers=np.zeros((1600, 3)), randoms=np.zeros((10, 3))),
    dict(tracers=np.zeros((1600, 2)), randoms=np.zeros((4800, 3))),
])
def test_reconstruct_lightcone_errors(table, lightcone, kwargs):
    with pytest.raises(otswap.Error):
        lightcone_result(table, lightcone, **kwargs)


def test_zero_bins_message_names_no_argument(table, lightcone):
    text = "the number of redshift bins is 0; it must be at least 1"
    assert not any(name in text for name in IDENTIFIERS)
    with pytest.raises(otswap.Error, match="^" + re.escape(text) + "$"):
        lightcone_result(table, lightcone, n_bins=0)
    with pytest.raises(otswap.Error, match="^" + re.escape(text) + "$"):
        otswap.measure_mps_profile(lightcone[0], sky_area_deg2=patch_area_deg2(), n_bins=0, distances=table,
                                   angle_unit="deg")


def test_reconstruct_lightcone_config_keywords_are_gone(table, lightcone):
    for gone in (dict(n_realizations=2), dict(convergence=1e-3), dict(seed=1), dict(cell_size=4.0),
                 dict(reject_crossings=False), dict(max_unobserved_pixels_crossed=1),
                 dict(verbosity="silent")):
        with pytest.raises(TypeError):
            otswap.reconstruct_lightcone(*lightcone, sky_area_deg2=patch_area_deg2(), n_bins=3,
                                         distances=table, angle_unit="deg", **gone)


def test_reconstruct_lightcone_input_errors(table, lightcone):
    tracers_sky, randoms_sky = lightcone
    with pytest.raises(otswap.Error):
        lightcone_result(table, (tracers_sky[:, :2], randoms_sky))
    with pytest.raises(otswap.Error):
        lightcone_result(table, (tracers_sky, randoms_sky.ravel()))
    beyond = tracers_sky.copy()
    beyond[0, 2] = 2.0
    with pytest.raises(otswap.Error):
        lightcone_result(table, (beyond, randoms_sky))


# --------------------------------------------------------------------------
# the mask in reconstruct_lightcone


def nine_mask():
    """NSIDE 64, RING, every ninth pixel unobserved."""
    pixels = np.ones(12 * 64 ** 2)
    pixels[::9] = 0
    return otswap.Mask.from_array(pixels)


MASK_CUT = (0.35, 0.55)


def test_lightcone_mask_flags_rows_and_area(table, lightcone):
    tracers_sky, randoms_sky = lightcone
    mask = nine_mask()
    options = dict(n_bins=1, distances=table, angle_unit="deg", redshift_cut=MASK_CUT)
    plain = otswap.reconstruct_lightcone(tracers_sky, randoms_sky, mask=mask,
                                         config=otswap.Config(n_realizations=2, seed=5, reject_crossings=False,
                                                              verbosity="silent"), **options)

    def outside(sky):
        cut = ~((sky[:, 2] >= MASK_CUT[0]) & (sky[:, 2] <= MASK_CUT[1]))
        return cut, ~mask.allows(sky[:, 0], sky[:, 1], angle_unit="deg")

    cut, masked = outside(tracers_sky)
    flags = plain.outside_mask
    assert flags.dtype == np.bool_ and flags.shape == (1600,) and not flags.flags.writeable
    assert np.array_equal(flags, masked) and np.array_equal(plain.outside_redshift_cut, cut)
    assert (cut & masked).any() and (masked & ~cut).any() and (cut & ~masked).any()

    keep = ~cut & ~masked
    random_cut, random_masked = outside(randoms_sky)
    kept = otswap.reconstruct_lightcone(tracers_sky[keep], randoms_sky[~random_cut & ~random_masked],
                                        sky_area_deg2=mask.sky_area_deg2, n_bins=1, distances=table,
                                        angle_unit="deg", config=otswap.Config(n_realizations=2, seed=5))
    for name, array in result_arrays(kept).items():
        full = getattr(plain, name)
        rows = full[:, keep] if full.ndim > 1 and full.shape[1] == 1600 else full[keep]
        assert same_bytes(rows, array), name
    assert np.isnan(plain.displacement[:, ~keep]).all() and not plain.valid[:, ~keep].any()


def test_lightcone_mask_filters_the_result(table, lightcone):
    mask = nine_mask()
    options = dict(mask=mask, n_bins=1, distances=table, angle_unit="deg")
    config = otswap.Config(n_realizations=2, seed=5, verbosity="silent")
    unfiltered = otswap.Config(n_realizations=2, seed=5, reject_crossings=False, verbosity="silent")
    filtered = otswap.reconstruct_lightcone(*lightcone, config=config, **options)
    by_hand = otswap.reconstruct_lightcone(*lightcone, config=unfiltered, **options)
    assert by_hand.filtered_nside == 0 and filtered.filtered_nside == 64
    otswap.reject_mask_crossings(by_hand, mask)
    assert np.array_equal(filtered.valid, by_hand.valid)
    assert 0 < (~filtered.valid[:, ~filtered.outside_mask]).sum()

    config.max_unobserved_pixels_crossed = 2
    two = otswap.reconstruct_lightcone(*lightcone, config=config, **options)
    by_hand_two = otswap.reconstruct_lightcone(*lightcone, config=unfiltered, **options)
    otswap.reject_mask_crossings(by_hand_two, mask, max_unobserved_pixels_crossed=2)
    assert np.array_equal(two.valid, by_hand_two.valid)
    assert two.selection.max_unobserved_pixels_crossed == 2


def test_lagrangian_sky(table, lightcone):
    tracers_sky, randoms_sky = lightcone
    mask = nine_mask()
    options = dict(mask=mask, n_bins=1, distances=table, redshift_cut=MASK_CUT,
                   config=otswap.Config(n_realizations=2, seed=5, verbosity="silent"))
    deg = otswap.reconstruct_lightcone(tracers_sky, randoms_sky, angle_unit="deg", **options)
    rad = otswap.reconstruct_lightcone(to_radians(tracers_sky), to_radians(randoms_sky),
                                       angle_unit="rad", **options)
    sky = deg.lagrangian_sky
    assert sky.shape == (1600, 3) and sky.dtype == np.float64 and not sky.flags.writeable
    assert same_bytes(sky, to_degrees(rad.lagrangian_sky))

    position = otswap.to_cartesian(tracers_sky, table, angle_unit="deg") + deg.mean_displacement
    assert same_bytes(sky, otswap.to_sky(position, table, angle_unit="deg"))
    none = deg.outside_mask | deg.outside_redshift_cut | (deg.valid_realizations == 0)
    assert np.isnan(sky[none]).all() and np.isfinite(sky[~none]).all()
    assert (deg.valid_realizations[~deg.outside_mask & ~deg.outside_redshift_cut] == 0).any()
    assert ((sky[~none, 0] >= 0) & (sky[~none, 0] < 360)).all()

    otswap.reject_mask_crossings(deg, mask)
    assert same_bytes(deg.lagrangian_sky, sky), "a filter that rejects nothing keeps it"
    options["config"].reject_crossings = False
    unfiltered = otswap.reconstruct_lightcone(tracers_sky, randoms_sky, angle_unit="deg", **options)
    before = unfiltered.lagrangian_sky
    assert not np.array_equal(before, sky, equal_nan=True)
    otswap.reject_mask_crossings(unfiltered, mask)
    after = unfiltered.lagrangian_sky
    assert same_bytes(after, sky), "one that rejects recomputes it, as the filter of the call"
    assert same_bytes(after, otswap.to_sky(unfiltered.lagrangian, table, angle_unit="deg"))
    assert not np.array_equal(before, after, equal_nan=True), "the earlier copy is not updated"
    box = otswap.reconstruct_box(box_catalogue(), mps=10.0, config=otswap.Config(n_realizations=1))
    assert box.lagrangian_sky is None


def test_lightcone_selection_counts(table, lightcone):
    tracers_sky, randoms_sky = lightcone
    mask = nine_mask()
    result = otswap.reconstruct_lightcone(tracers_sky, randoms_sky, mask=mask, n_bins=1,
                                          distances=table, angle_unit="deg", redshift_cut=MASK_CUT,
                                          config=otswap.Config(n_realizations=2, seed=5, verbosity="silent"))
    s = result.selection
    assert isinstance(s, otswap.SelectionCounts)
    cut = result.outside_redshift_cut
    masked = result.outside_mask
    assert isinstance(s.redshift_cut, otswap.RedshiftCut) and s.redshift_cut == otswap.RedshiftCut(*MASK_CUT)
    assert s.redshift_cut is not s.redshift_cut and s.mask_applied
    assert (s.tracers, s.tracers_outside_redshift_cut, s.tracers_outside_mask,
            s.tracers_outside_both) == (1600, cut.sum(), masked.sum(), (cut & masked).sum())
    random_masked = ~mask.allows(randoms_sky[:, 0], randoms_sky[:, 1], angle_unit="deg")
    assert s.randoms == 4800 and s.randoms_outside_mask == random_masked.sum()
    kept = 1600 - cut.sum() - masked.sum() + (cut & masked).sum()
    assert s.displacements == 2 * kept
    assert s.displacements_crossing_mask == 2 * kept - result.valid.sum()
    assert s.max_unobserved_pixels_crossed == 0
    lines = repr(s).split("\n")
    assert lines == [
        f"otswap: kept {kept} of 1600 tracers: {cut.sum()} outside the redshift cut [0.35, 0.55], "
        f"{masked.sum()} outside the mask ({(cut & masked).sum()} outside both)",
        f"otswap: kept {4800 - s.randoms_outside_redshift_cut - s.randoms_outside_mask + s.randoms_outside_both}"
        f" of 4800 randoms: {s.randoms_outside_redshift_cut} outside the redshift cut [0.35, 0.55], "
        f"{s.randoms_outside_mask} outside the mask ({s.randoms_outside_both} outside both)",
        f"otswap: rejected {s.displacements_crossing_mask} of {s.displacements} displacements "
        "crossing more than 0 unobserved pixels in a row"]
    # the counts keep the result alive
    del result
    gc.collect()
    assert s.tracers == 1600

    plain = lightcone_result(table, lightcone)
    p = plain.selection
    assert p.redshift_cut is None and not p.mask_applied
    assert p.max_unobserved_pixels_crossed is None and p.displacements == 0
    assert p.tracers == 1600 and p.tracers_outside_mask == 0
    assert not plain.outside_mask.any() and repr(p) == "SelectionCounts(no selection)"
    box = otswap.reconstruct_box(box_catalogue(), mps=10.0, config=otswap.Config(n_realizations=1, seed=3))
    assert box.selection.tracers == 0 and not box.outside_mask.any()
    with pytest.raises(TypeError):
        otswap.SelectionCounts()


def call_line(name, result):
    return (f"otswap: {name}: {result.n_realizations} realizations of {result.n_objects} tracers in "
            f"{result.elapsed_seconds:.2f} s; {int((result.valid_realizations == 0).sum())} without a "
            "valid displacement")


def test_lightcone_report_is_printed_from_python(table, lightcone, capfd):
    mask = nine_mask()
    config = otswap.Config(n_realizations=2, seed=5)
    options = dict(n_bins=1, distances=table, angle_unit="deg")
    result = otswap.reconstruct_lightcone(*lightcone, mask=mask, redshift_cut=MASK_CUT, config=config, **options)
    out, err = capfd.readouterr()
    assert out == repr(result.selection) + "\n" + call_line("reconstructLightcone", result) + "\n"
    assert len(out.splitlines()) == 4
    assert err == "", "nothing is written to the process's stderr"

    otswap.reconstruct_lightcone(*lightcone, mask=mask, config=otswap.Config(n_realizations=2, seed=5,
                                                                            verbosity="silent"), **options)
    assert capfd.readouterr() == ("", "")
    area = otswap.reconstruct_lightcone(*lightcone, sky_area_deg2=patch_area_deg2(), config=config, **options)
    assert capfd.readouterr() == (call_line("reconstructLightcone", area) + "\n", "")

    cut = otswap.reconstruct_lightcone(*lightcone, sky_area_deg2=patch_area_deg2(),
                                       redshift_cut=MASK_CUT, config=config, **options)
    out, err = capfd.readouterr()
    assert out.splitlines() == repr(cut.selection).split("\n") + [call_line("reconstructLightcone", cut)]
    assert "outside the redshift cut [0.35, 0.55]" in out and "mask" not in out and err == ""

    config.verbosity = "detailed"
    detailed = otswap.reconstruct_lightcone(*lightcone, sky_area_deg2=patch_area_deg2(), config=config,
                                            **options)
    p = detailed.mps_profile
    assert capfd.readouterr() == (
        f"otswap: mps(z) from {p.mps[0]:g} to {p.mps[0]:g} in coordinate units, in 1 bin over "
        f"[{p.redshift_min:g}, {p.redshift_max:g}]\n" + call_line("reconstructLightcone", detailed) + "\n", "")


def test_box_and_correction_reports(table, lightcone, capfd):
    tracers = box_catalogue()
    box = otswap.reconstruct_box(tracers,
                                 config=otswap.Config(n_realizations=2, seed=1, verbosity="detailed"))
    out, err = capfd.readouterr()
    assert out == (f"otswap: mean particle separation {box.mps:g} in coordinate units "
                   "(from the bounding box of the tracers)\n" + call_line("reconstructBox", box) + "\n") and err == ""
    otswap.reconstruct_box(tracers, mps=10.0, config=otswap.Config(n_realizations=1, verbosity="detailed"))
    assert capfd.readouterr()[0].startswith("otswap: mean particle separation 10 in coordinate units (given)\n")

    r = lightcone_result(table, lightcone, n_bins=2, redshift_cut=(0.35, 0.55),
                         config=otswap.Config(n_realizations=2, seed=5, verbosity="silent"))
    capfd.readouterr()
    with pytest.warns(otswap.ExtrapolationWarning):
        c = otswap.real_space_lightcone(r, distances=table, bias=otswap.BiasTable([0.4, 0.5], [1.2, 1.6]),
                                        sigma=10.0, correction=otswap.CorrectionConfig(verbosity="detailed"))
    out, err = capfd.readouterr()
    lines = out.splitlines()
    uncorrected = int((c.status >= 2).sum())
    left_out = int(r.outside_redshift_cut.sum())
    moved = int((c.status == 1).sum())
    assert moved == int((~np.isnan(c.sky[:, 2]) & (r.valid_realizations == 0)).sum())
    assert lines == [
        f"otswap: corrected {1600 - uncorrected} tracers, {moved} of them moved with the average of their "
        "neighbours (no valid realization)",
        f"otswap: left {uncorrected} uncorrected: {left_out} left out of the reconstruction, "
        f"{uncorrected - left_out} with no valid tracer within 3 sigma",
        f"otswap: realSpaceLightcone: corrected {1600 - uncorrected} of 1600 tracers in "
        f"{c.elapsed_seconds:.2f} s; {uncorrected} left uncorrected"], "no b(z) line: it is the warning"
    assert err == ""
    with pytest.warns(otswap.ExtrapolationWarning):
        otswap.real_space_lightcone(r, distances=table, bias=otswap.BiasTable([0.4, 0.5], [1.2, 1.6]),
                                    sigma=10.0, correction=otswap.CorrectionConfig(verbosity="silent"))
    assert capfd.readouterr() == ("", ""), "silent prints nothing, and still warns"
    b = otswap.real_space_box(box, axis=1, redshift=0.5, distances=table, bias=1.5, sigma=8.0)
    n, u = len(tracers), int((b.status >= 2).sum())
    assert capfd.readouterr() == (f"otswap: realSpaceBox: corrected {n - u} of {n} tracers in "
                                  f"{b.elapsed_seconds:.2f} s; {u} left uncorrected\n", "")
    for bad in (True, "loud", None):
        with pytest.raises(otswap.Error, match="verbosity must be"):
            otswap.Config(verbosity=bad)


def test_lightcone_cartesian_with_mask(table, lightcone):
    """Cartesian tracers with the mask and a distance cut: the flags follow
    Mask.allows and the distance of point_to_sky; the counts and the report
    name the distance cut; measure_mps_profile gives the same profile."""
    tracers_sky, randoms_sky = lightcone
    mask = nine_mask()
    tracers = otswap.to_cartesian(tracers_sky, table, angle_unit="deg")
    randoms = otswap.to_cartesian(randoms_sky, table, angle_unit="deg")
    cut = otswap.DistanceCut(*table.distance_at(list(MASK_CUT)))
    result = otswap.reconstruct_lightcone_cartesian(
        tracers, randoms, mask=mask, n_bins=1, angle_unit="deg", distance_cut=cut,
        config=otswap.Config(n_realizations=2, seed=5, verbosity="silent"))
    angles = otswap.point_to_sky(tracers, angle_unit="deg")
    outside_cut = (angles[:, 0] < cut.min) | (angles[:, 0] > cut.max)
    outside_mask = ~mask.allows(angles[:, 1], angles[:, 2], angle_unit="deg")
    assert np.array_equal(result.outside_distance_cut, outside_cut) and outside_cut.any()
    assert np.array_equal(result.outside_mask, outside_mask) and outside_mask.any()
    assert not result.outside_redshift_cut.any()
    s = result.selection
    assert s.distance_cut == cut and s.redshift_cut is None and s.mask_applied
    assert s.tracers_outside_distance_cut == outside_cut.sum() and s.tracers_outside_redshift_cut == 0
    assert s.tracers_outside_both == (outside_cut & outside_mask).sum()
    assert "outside the distance cut [" in repr(s) and "in coordinate units" in repr(s)
    left_out = outside_cut | outside_mask
    assert np.isnan(result.mean_displacement[left_out]).all()
    assert (result.valid_realizations[left_out] == 0).all()
    profile = otswap.measure_mps_profile_cartesian(tracers, mask=mask, n_bins=1, distance_cut=cut,
                                                   verbosity="silent")
    assert same_bytes(profile.mps, result.mps_profile.mps)


@pytest.mark.parametrize("kwargs, text", [
    (dict(sky_area_deg2=900.0, mask="mask"), "not both"),
    (dict(), "one is required"),
    (dict(mask="mask.fits"), "mask must be an otswap.Mask"),
    (dict(mask=None), "one is required"),
    (dict(mask=True, sky_area_deg2=None), "mask must be an otswap.Mask"),
    (dict(sky_area_deg2=900.0, config="silent"), "config must be an otswap.Config"),
    (dict(sky_area_deg2=900.0, config=None), "config must be an otswap.Config"),
])
def test_lightcone_mask_argument_errors(table, lightcone, kwargs, text):
    kwargs = {k: (nine_mask() if v == "mask" else v) for k, v in kwargs.items()}
    with pytest.raises(otswap.Error, match=text):
        otswap.reconstruct_lightcone(*lightcone, n_bins=1, distances=table, angle_unit="deg",
                                     **kwargs)


# --------------------------------------------------------------------------
# measure_mps_profile: the profile of reconstruct_lightcone, without the randoms


def same_profile(a, b):
    return (same_bytes(a.redshift, b.redshift) and same_bytes(a.mps, b.mps)
            and same_bytes(a.count, b.count)
            and same_bytes(np.float64(a.redshift_min), np.float64(b.redshift_min))
            and same_bytes(np.float64(a.redshift_max), np.float64(b.redshift_max))
            and same_bytes(np.float64(a.representative), np.float64(b.representative)))


@pytest.mark.parametrize("unit", ["deg", "rad"])
@pytest.mark.parametrize("selection, n_bins", [
    (dict(sky_area_deg2="area"), 3),
    (dict(sky_area_deg2="area", redshift_cut=MASK_CUT), 1),
    (dict(mask="mask"), 3),
    (dict(mask="mask", redshift_cut=MASK_CUT), 1),
])
def test_measure_mps_profile_is_the_reconstruction_profile(table, lightcone, selection, n_bins, unit):
    selection = {k: {"area": patch_area_deg2(), "mask": nine_mask()}.get(v, v) if isinstance(v, str)
                 else v for k, v in selection.items()}
    tracers_sky, randoms_sky = lightcone
    if unit == "rad":
        tracers_sky, randoms_sky = (np.column_stack([np.deg2rad(s[:, 0]), np.deg2rad(s[:, 1]), s[:, 2]])
                                    for s in lightcone)
    options = dict(n_bins=n_bins, distances=table, angle_unit=unit, **selection)
    profile = otswap.measure_mps_profile(tracers_sky, verbosity="silent", **options)
    assert isinstance(profile, otswap.MpsProfile)
    result = otswap.reconstruct_lightcone(tracers_sky, randoms_sky,
                                          config=otswap.Config(n_realizations=2, seed=5, verbosity="silent"),
                                          **options)
    assert same_profile(profile, result.mps_profile)


@pytest.mark.parametrize("selection, n_bins, text", [
    (dict(sky_area_deg2="area"), 10, r"redshift bin 0 \(from 0\) of 10"),
    (dict(mask="mask", redshift_cut=MASK_CUT), 10, "holds"),
    (dict(sky_area_deg2="area", redshift_cut=(0.35, 0.351)), 1, "keeps"),
    (dict(sky_area_deg2="area", redshift_cut=(0.6, 0.3)), 1, "lower bound exceeds"),
])
def test_measure_mps_profile_fails_as_the_reconstruction(table, lightcone, selection, n_bins, text):
    selection = {k: {"area": patch_area_deg2(), "mask": nine_mask()}.get(v, v) if isinstance(v, str)
                 else v for k, v in selection.items()}
    options = dict(n_bins=n_bins, distances=table, angle_unit="deg", **selection)
    with pytest.raises(otswap.Error, match=text) as measured:
        otswap.measure_mps_profile(lightcone[0], verbosity="silent", **options)
    with pytest.raises(otswap.Error) as reconstructed:
        otswap.reconstruct_lightcone(*lightcone, **options,
                                     config=otswap.Config(n_realizations=2, seed=5, verbosity="silent"))
    assert type(measured.value) is type(reconstructed.value) is otswap.Error
    assert str(measured.value) == str(reconstructed.value)


def test_measure_mps_profile_report(table, lightcone, capfd):
    mask = nine_mask()
    options = dict(n_bins=1, distances=table, angle_unit="deg")
    result = otswap.reconstruct_lightcone(*lightcone, mask=mask, redshift_cut=MASK_CUT,
                                          config=otswap.Config(n_realizations=2, seed=5, verbosity="silent"),
                                          **options)
    profile = otswap.measure_mps_profile(lightcone[0], mask=mask, redshift_cut=MASK_CUT, **options)
    call = (f"otswap: measureMpsProfile: 1 bin over [{profile.redshift_min:g}, "
            f"{profile.redshift_max:g}]")
    tracer_line = repr(result.selection).split("\n")[0]
    assert capfd.readouterr() == (tracer_line + "\n" + call + "\n", "")

    otswap.measure_mps_profile(lightcone[0], mask=mask, redshift_cut=MASK_CUT, verbosity="detailed",
                               **options)
    p = profile
    assert capfd.readouterr() == (
        tracer_line + "\n" + f"otswap: mps(z) from {p.mps[0]:g} to {p.mps[0]:g} in coordinate units, in 1 bin over "
        f"[{p.redshift_min:g}, {p.redshift_max:g}]\n" + call + "\n", "")

    otswap.measure_mps_profile(lightcone[0], mask=mask, verbosity="silent", **options)
    assert capfd.readouterr() == ("", "")
    area = otswap.measure_mps_profile(lightcone[0], sky_area_deg2=patch_area_deg2(), n_bins=3,
                                      distances=table, angle_unit="deg")
    assert capfd.readouterr() == (f"otswap: measureMpsProfile: 3 bins over [{area.redshift_min:g}, "
                                  f"{area.redshift_max:g}]\n", "")
    otswap.measure_mps_profile(lightcone[0], sky_area_deg2=patch_area_deg2(), redshift_cut=MASK_CUT,
                               **options)
    out, err = capfd.readouterr()
    assert len(out.splitlines()) == 2 and out.startswith("otswap: kept ")
    assert "outside the redshift cut [0.35, 0.55]" in out and "mask" not in out and "randoms" not in out


@pytest.mark.parametrize("kwargs, text", [
    (dict(sky_area_deg2=900.0, mask="mask"), "not both"),
    (dict(), "one is required"),
    (dict(mask="mask.fits"), "mask must be an otswap.Mask"),
    (dict(sky_area_deg2=900.0, verbosity="loud"), "verbosity must be"),
])
def test_measure_mps_profile_argument_errors(table, lightcone, kwargs, text):
    kwargs = {k: (nine_mask() if v == "mask" else v) for k, v in kwargs.items()}
    with pytest.raises(otswap.Error, match=text):
        otswap.measure_mps_profile(lightcone[0], n_bins=1, distances=table, angle_unit="deg", **kwargs)
    with pytest.raises(TypeError):
        otswap.measure_mps_profile(lightcone[0], sky_area_deg2=900.0, n_bins=1, distances=table)


def test_declinations_are_checked_in_the_unit_given(table, lightcone):
    tracers_sky, randoms_sky = lightcone
    above = np.nextafter(90.0, 91.0)
    bad = tracers_sky.copy()
    bad[7, 1] = above
    options = dict(sky_area_deg2=patch_area_deg2(), n_bins=1, distances=table)
    with pytest.raises(otswap.Error, match=r"tracers_sky holds a declination of 90\.000000 degrees "
                                           r"at object 7 \(from 0\), outside \[-90, 90\]"):
        otswap.reconstruct_lightcone(bad, randoms_sky, angle_unit="deg", **options)
    bad_randoms = randoms_sky.copy()
    bad_randoms[3, 1] = -above
    with pytest.raises(otswap.Error, match=r"randoms_sky holds a declination of -90\.000000 degrees "
                                           r"at object 3"):
        otswap.reconstruct_lightcone(tracers_sky, bad_randoms, angle_unit="deg", **options)
    with pytest.raises(otswap.Error, match=r"randoms_sky holds a declination"):
        otswap.reconstruct_lightcone(tracers_sky, bad_randoms, angle_unit="deg", mask=nine_mask(),
                                     n_bins=1, distances=table)
    with pytest.raises(otswap.Error, match=r"^sky holds a declination of 90\.000000 degrees"):
        otswap.to_cartesian(bad[:10], table, angle_unit="deg")
    with pytest.raises(otswap.Error, match=r"the declination is 90\.000000 degrees; it must lie in "
                                           r"\[-90, 90\]"):
        nine_mask().allows([1.0], [above], angle_unit="deg")

    radians = np.column_stack([np.deg2rad(bad[:, 0]), np.deg2rad(bad[:, 1]), bad[:, 2]])
    radians[7, 1] = np.nextafter(np.pi / 2, 2.0)
    with pytest.raises(otswap.Error, match=r"the tracer sky array holds a declination of 1\.570796 "
                                           r"at object 7 \(from 0\), outside \[-pi/2, pi/2\]"):
        otswap.reconstruct_lightcone(radians, to_radians(randoms_sky), angle_unit="rad", **options)
    with pytest.raises(otswap.Error, match=r"the sky array holds a declination of 1\.570796"):
        otswap.to_cartesian(radians[:10], table, angle_unit="rad")

    poles = [[10.0, 90.0, 0.4], [20.0, -90.0, 0.4]]
    assert np.isfinite(otswap.to_cartesian(poles, table, angle_unit="deg")).all()
    assert otswap.to_cartesian(np.deg2rad(poles) * [1, 1, 0] + [0, 0, 0.4], table,
                               angle_unit="rad").shape == (2, 3)


def test_stub_lists_to_sky_and_lagrangian_sky():
    stub = os.path.join(os.path.dirname(otswap.__file__), "__init__.pyi")
    with open(stub) as f:
        text = f.read()
    assert "def to_sky(" in text
    assert "    def lagrangian_sky(self) -> Optional[NDArray[np.float64]]:" in text


def test_stub_lists_the_mask_keywords():
    stub = os.path.join(os.path.dirname(otswap.__file__), "__init__.pyi")
    with open(stub) as f:
        text = f.read()
    for line in ("    sky_area_deg2: Optional[float] = None,", "    mask: Optional[Mask] = None,",
                 "        reject_crossings: bool = True,", "        max_unobserved_pixels_crossed: int = 0,",
                 "        verbosity: Verbosity = \"normal\",", "class SelectionCounts:",
                 "    def outside_mask(self) -> NDArray[np.bool_]:"):
        assert line in text, line
    assert "max_forbidden_pixels" not in text


def test_stub_lists_the_configuration_classes():
    stub = os.path.join(os.path.dirname(otswap.__file__), "__init__.pyi")
    with open(stub) as f:
        text = f.read()
    for line in ("class Config:", "class CorrectionConfig:", "class RedshiftCut:",
                 "    def __init__(self, min: float = -inf, max: float = inf) -> None: ...",
                 "    config: Config = Config(),", "    correction: CorrectionConfig = CorrectionConfig(),",
                 "        config: Optional[Config] = None,", "    def config(self) -> Config:",
                 "    def distances(self) -> Optional[\"DistanceTable\"]:",
                 "    def redshift_cut(self) -> Optional[RedshiftCut]:",
                 "    redshift_cut: Optional[Union[RedshiftCut, tuple[float, float]]] = None,"):
        assert line in text, line
    assert text.count("    config: Config = Config(),") == 3
    assert text.count("    correction: CorrectionConfig = CorrectionConfig(),") == 2
    from_arrays = text.split("    def from_arrays(")[1].split(") -> \"Result\":")[0]
    assert "def seed(" not in text and "seed" not in from_arrays


# --------------------------------------------------------------------------
# reject_mask_crossings


def test_reject_mask_crossings_updates_in_place(table, lightcone, sieve_mask):
    mask = otswap.Mask(sieve_mask)
    result = lightcone_result(table, lightcone)
    displacement = result.displacement.copy()
    tracers = result.tracers.copy()
    valid = result.valid
    valid_realizations = result.valid_realizations
    mean = result.mean_displacement
    assert valid.all()

    assert otswap.reject_mask_crossings(result, mask) is None

    assert result.filtered_nside == 256
    assert 0 < (~valid).sum() < valid.size
    # the views taken before see the change, and are the same memory
    assert same_bytes(valid, result.valid)
    assert np.shares_memory(valid, result.valid)
    assert same_bytes(valid_realizations, result.valid_realizations)
    assert np.shares_memory(mean, result.mean_displacement)
    assert np.all(valid_realizations == valid.sum(axis=0))
    # the displacements themselves are not touched
    assert same_bytes(result.displacement, displacement)
    assert same_bytes(result.tracers, tracers)
    # the mean is over the valid realizations only, NaN with none
    none_valid = valid_realizations == 0
    assert np.all(np.isnan(mean[none_valid]))
    some = ~none_valid
    weights = valid[:, some, None]
    expected = (displacement[:, some] * weights).sum(axis=0) / valid_realizations[some, None]
    np.testing.assert_allclose(mean[some], expected, rtol=1e-12, atol=1e-12)


def test_reject_mask_crossings_threshold(table, lightcone, sieve_mask):
    mask = otswap.Mask(sieve_mask)
    strict = lightcone_result(table, lightcone)
    otswap.reject_mask_crossings(strict, mask)
    loose = lightcone_result(table, lightcone)
    otswap.reject_mask_crossings(loose, mask, max_unobserved_pixels_crossed=2)
    assert np.all(loose.valid >= strict.valid)
    assert loose.valid.sum() > strict.valid.sum()
    # it only ever marks displacements invalid
    before = strict.valid.copy()
    otswap.reject_mask_crossings(strict, mask, max_unobserved_pixels_crossed=1000)
    assert same_bytes(strict.valid, before)
    otswap.reject_mask_crossings(loose, mask)
    assert same_bytes(loose.valid, before)


def test_reject_mask_crossings_errors(table, lightcone, sieve_mask, full_mask32):
    result = lightcone_result(table, lightcone)
    otswap.reject_mask_crossings(result, otswap.Mask(sieve_mask))
    with pytest.raises(otswap.Error):
        otswap.reject_mask_crossings(result, otswap.Mask(full_mask32))
    with pytest.raises(otswap.Error):
        otswap.reject_mask_crossings(result, otswap.Mask(sieve_mask), max_unobserved_pixels_crossed=-1)
    with pytest.raises(otswap.Error):
        otswap.reject_mask_crossings(result, sieve_mask)
    with pytest.raises(otswap.Error):
        otswap.reject_mask_crossings("result", otswap.Mask(sieve_mask))
    box = otswap.reconstruct_box(box_catalogue(), mps=10.0,
                                 config=otswap.Config(n_realizations=1, seed=1, verbosity="silent"))
    with pytest.raises(otswap.Error, match="box geometry; a box has no sky to filter against"):
        otswap.reject_mask_crossings(box, otswap.Mask(sieve_mask))
    assert box.valid.all() and box.filtered_nside == 0


def test_reject_mask_crossings_with_a_mask_crossed_by_none(table, lightcone, full_mask32):
    result = lightcone_result(table, lightcone)
    otswap.reject_mask_crossings(result, otswap.Mask(full_mask32))
    assert result.valid.all() and result.filtered_nside == 32


# --------------------------------------------------------------------------
# the GIL


def largest_pause_while(call):
    """Runs call in a thread; returns how long the call took, and the longest
    interval during it in which this thread could not run."""
    elapsed = []

    def run():
        t0 = time.perf_counter()
        call()
        elapsed.append(time.perf_counter() - t0)

    worker = threading.Thread(target=run)
    last = time.perf_counter()
    largest = 0.0
    worker.start()
    while worker.is_alive():
        now = time.perf_counter()
        largest = max(largest, now - last)
        last = now
    worker.join()
    return elapsed[0], largest


def test_reconstructions_release_the_gil(table, lightcone, sieve_mask):
    tracers = box_catalogue(n_side=24, spacing=10.0)
    box = lambda: otswap.reconstruct_box(tracers, mps=10.0, config=otswap.Config(n_realizations=4, seed=1))
    cone = lambda: lightcone_result(table, lightcone, config=otswap.Config(seed=5, n_realizations=3))
    # The mask filter takes a lightcone result: the box field, with the sky
    # coordinates of its tracers.
    field = otswap.reconstruct_box(tracers, mps=10.0, config=otswap.Config(n_realizations=4, seed=1))
    big = otswap.Result.from_arrays(field.displacement, field.valid, field.tracers,
                                    tracers_sky=otswap.to_sky(field.tracers, table, angle_unit="deg"),
                                    angle_unit="deg", distances=table, geometry="lightcone_sky")
    mask = otswap.Mask(sieve_mask)
    crossings = lambda: otswap.reject_mask_crossings(big, mask, max_unobserved_pixels_crossed=1000)
    for call in (box, cone, crossings):
        elapsed, pause = largest_pause_while(call)
        assert elapsed > 0.02, "the call is too short to tell"
        assert pause < 0.5 * elapsed


# --------------------------------------------------------------------------
# bit identity with the C++ library

CPP_REFERENCE = os.environ.get("OTSWAP_CPP_REFERENCE")

needs_cpp = pytest.mark.skipif(
    not CPP_REFERENCE or not os.access(CPP_REFERENCE, os.X_OK),
    reason="OTSWAP_CPP_REFERENCE does not name the cpp_reference executable")


def run_cpp(tmp_path, mode, arrays, **params):
    args = [CPP_REFERENCE, mode]
    for name, array in arrays.items():
        path = tmp_path / f"{name}.in"
        np.ascontiguousarray(array, dtype=np.float64).tofile(path)
        args.append(f"{name}={path}")
    args += [f"{key}={float(value)!r}" if isinstance(value, float) else f"{key}={value}"
             for key, value in params.items()]
    out = tmp_path / "out"
    args.append(f"out={out}")
    subprocess.run(args, check=True, capture_output=True, text=True)
    return out


def read_cpp_result(out, n_realizations, n_objects):
    def load(suffix, dtype, shape):
        return np.fromfile(f"{out}.{suffix}", dtype=dtype).reshape(shape)
    return {
        "displacement": load("displacement", np.float64, (n_realizations, n_objects, 3)),
        "valid": load("valid", np.uint8, (n_realizations, n_objects)).astype(np.bool_),
        "valid_realizations": load("valid_realizations", np.uint32, (n_objects,)),
        "mean_displacement": load("mean_displacement", np.float64, (n_objects, 3)),
    }


def assert_same_result(result, reference):
    for name, array in result_arrays(result).items():
        assert same_bytes(array, reference[name]), name


def to_radians(sky):
    return np.column_stack([np.deg2rad(sky[:, 0]), np.deg2rad(sky[:, 1]), sky[:, 2]])


@needs_cpp
@pytest.mark.parametrize("with_randoms", [False, True])
def test_box_matches_cpp(tmp_path, with_randoms):
    tracers = box_catalogue()
    arrays = {"tracers": tracers}
    randoms = None
    if with_randoms:
        randoms = np.random.default_rng(3).uniform(0, 80, (3 * len(tracers), 3))
        arrays["randoms"] = randoms
    config = dict(n_realizations=3, convergence=1e-3, seed=21, cell_size=4.0)
    out = run_cpp(tmp_path, "box", arrays, mps=10.0, **config)
    result = otswap.reconstruct_box(tracers, randoms, mps=10.0, config=otswap.Config(**config))
    assert_same_result(result, read_cpp_result(out, 3, len(tracers)))


def cartesian_inputs(table, lightcone, cartesian):
    """The arrays for cpp_reference, and the arrays and cut for the binding:
    the sky ones, or Cartesian ones with a distance cut."""
    tracers_sky, randoms_sky = lightcone
    if not cartesian:
        return ({"tracers_sky": to_radians(tracers_sky), "randoms_sky": to_radians(randoms_sky)}, {},
                dict(tracers_sky=tracers_sky, randoms_sky=randoms_sky))
    tracers = otswap.to_cartesian(tracers_sky, table, angle_unit="deg") * 1.001
    randoms = otswap.to_cartesian(randoms_sky, table, angle_unit="deg") * 1.001
    lo, hi = 0.0, float(table.distance_at(0.57))
    return ({"tracers": tracers, "randoms": randoms}, dict(distance_cut_min=lo, distance_cut_max=hi),
            dict(tracers=tracers, randoms=randoms, distance_cut=(lo, hi)))


def reconstruct_given(given, **kwargs):
    """reconstruct_lightcone or reconstruct_lightcone_cartesian, by the keys of given."""
    if "tracers" in given:
        given = dict(given)
        return otswap.reconstruct_lightcone_cartesian(given.pop("tracers"), given.pop("randoms"), **given, **kwargs)
    return otswap.reconstruct_lightcone(**given, **kwargs)


def assert_cartesian_extras(result, out, cartesian):
    if not cartesian:
        return
    assert result.outside_distance_cut.any()
    assert same_bytes(result.outside_distance_cut.view(np.uint8),
                      np.fromfile(f"{out}.outside_distance_cut", dtype=np.uint8))
    assert same_bytes(result.lagrangian_distance, np.fromfile(f"{out}.lagrangian_distance", dtype=np.float64))


@needs_cpp
@pytest.mark.parametrize("cartesian", [False, True])
def test_lightcone_matches_cpp(tmp_path, table, lightcone, holes_mask, cartesian):
    arrays, cut, given = cartesian_inputs(table, lightcone, cartesian)
    bins = 2 if cartesian else 3
    config = dict(n_realizations=2, convergence=1e-3, seed=5, cell_size=4.0)
    out = run_cpp(tmp_path, "lightcone", arrays, sky_area_deg2=patch_area_deg2(), n_bins=bins,
                  **TABLE_ARGS, **config, **cut, mask=holes_mask, max_unobserved_pixels_crossed=1)
    result = reconstruct_given(given, sky_area_deg2=patch_area_deg2(),
                                          n_bins=bins, distances=table, angle_unit="deg",
                                          config=otswap.Config(**config))
    otswap.reject_mask_crossings(result, otswap.Mask(holes_mask), max_unobserved_pixels_crossed=1)
    assert not result.valid.all()
    assert_same_result(result, read_cpp_result(out, 2, len(lightcone[0])))
    assert_cartesian_extras(result, out, cartesian)


@needs_cpp
@pytest.mark.parametrize("cartesian", [False, True])
def test_lightcone_mask_overload_matches_cpp(tmp_path, table, lightcone, holes_mask, cartesian):
    arrays, cut, given = cartesian_inputs(table, lightcone, cartesian)
    bins = 2 if cartesian else 3
    config = dict(n_realizations=2, convergence=1e-3, seed=5, cell_size=4.0)
    out = run_cpp(tmp_path, "lightcone", arrays, n_bins=bins, **TABLE_ARGS, **config, **cut,
                  mask=holes_mask, max_unobserved_pixels_crossed=1)
    result = reconstruct_given(given, mask=otswap.Mask(holes_mask),
                                          n_bins=bins, distances=table, angle_unit="deg",
                                          config=otswap.Config(max_unobserved_pixels_crossed=1,
                                                               verbosity="silent", **config))
    assert result.outside_mask.any() and not result.valid.all()
    assert_same_result(result, read_cpp_result(out, 2, len(lightcone[0])))
    assert_cartesian_extras(result, out, cartesian)
    assert same_bytes(result.outside_mask.view(np.uint8),
                      np.fromfile(f"{out}.outside_mask", dtype=np.uint8))
    reference = np.fromfile(f"{out}.lagrangian_sky", dtype=np.float64).reshape(-1, 3)
    assert same_bytes(result.lagrangian_sky, to_degrees(reference))


@needs_cpp
def test_to_cartesian_matches_cpp(tmp_path, table, lightcone):
    sky = lightcone[1]
    out = run_cpp(tmp_path, "cartesian", {"sky": to_radians(sky)}, **TABLE_ARGS)
    reference = np.fromfile(f"{out}.xyz", dtype=np.float64).reshape(-1, 3)
    assert same_bytes(otswap.to_cartesian(sky, table, angle_unit="deg"), reference)


@needs_cpp
def test_to_sky_matches_cpp(tmp_path, table, lightcone):
    xyz = otswap.to_cartesian(lightcone[1], table, angle_unit="deg") * 0.999
    xyz[7] = np.nan
    out = run_cpp(tmp_path, "sky", {"cartesian": xyz}, **TABLE_ARGS)
    reference = np.fromfile(f"{out}.sky", dtype=np.float64).reshape(-1, 3)
    assert same_bytes(otswap.to_sky(xyz, table, angle_unit="rad"), reference)
    assert same_bytes(otswap.to_sky(xyz, table, angle_unit="deg"), to_degrees(reference))


# --------------------------------------------------------------------------
# io

INT64_MIN, INT64_MAX = -2 ** 63, 2 ** 63 - 1


def sample_columns():
    ids = np.array([INT64_MIN, INT64_MIN + 1, -1, 0, 2 ** 53 + 1, INT64_MAX - 1, INT64_MAX],
                   dtype=np.int64)
    x = np.array([0.5, -1.25, np.nan, 3.0, 1e-300, -0.0, 7.123456789012345])
    n = np.arange(7, dtype=np.float64) - 3
    return x, n, ids, [otswap.io.Column("x", x, description="a value", unit="Mpc/h"),
                       otswap.io.Column("n", n, type="J"),
                       otswap.io.Column("id", ids, type="K")]


@pytest.mark.parametrize("name", ["table.dat", "table.fits"])
def test_io_round_trip(tmp_path, name):
    x, n, ids, columns = sample_columns()
    path = tmp_path / name
    otswap.io.write(path, columns, precision=17)
    back = otswap.io.read(path, ["x", "n"], integer_columns=["id"])
    assert back.n_rows == 7 and back.n_columns == 2 and back.n_integer_columns == 1
    assert back.values.shape == (7, 2) and back.integers.shape == (7, 1)
    assert back.integers.dtype == np.int64 and same_bytes(back.integers[:, 0], ids)
    assert same_bytes(back.values[:, 0], x) or (
        np.array_equal(back.values[:, 0], x, equal_nan=True))
    assert np.signbit(back.values[5, 0])
    assert same_bytes(back.values[:, 1], n)
    with pytest.raises(ValueError):
        back.values[0, 0] = 1.0


def test_io_ascii_layout(tmp_path):
    path = tmp_path / "t.dat"
    otswap.io.write(str(path), [otswap.io.Column("tracX", [1.0, 2.0], description="position",
                                                 unit="Mpc/h"),
                                otswap.io.Column("n", [3, 4], type="J"),
                                otswap.io.Column("id", [5, 6], type="K")],
                    keywords=[("PRODUCT", "test", "what it is"), ("SEED", "12345", "")])
    assert path.read_text() == ("## PRODUCT = test / what it is\n## SEED = 12345\n"
                                "# tracX   position [Mpc/h]\n#\n###   tracX   n   id\n"
                                "1 3 5\n2 4 6\n")
    np.testing.assert_array_equal(np.loadtxt(path), [[1, 3, 5], [2, 4, 6]])
    assert same_bytes(otswap.io.read(path, [0, "2"]).values, np.array([[1.0, 5.0], [2.0, 6.0]]))


def test_io_precision(tmp_path):
    rng = np.random.default_rng(4)
    x = rng.standard_normal(500) * 10.0 ** rng.integers(-30, 30, 500)
    path = tmp_path / "p.dat"
    otswap.io.write(path, [otswap.io.Column("x", x)], precision=17)
    assert same_bytes(otswap.io.read(path, ["x"]).values[:, 0], x)
    otswap.io.write(path, [otswap.io.Column("x", [1 / 3])])
    assert path.read_text().endswith("0.333333333\n")
    for bad in (0, 18, -1, 1000, 5000, 2 ** 32, 2 ** 70, np.int64(-3)):
        with pytest.raises(otswap.Error, match=re.escape(f"the precision is {bad}; it must lie in [1, 17]")):
            otswap.io.write(path, [otswap.io.Column("x", [1.0])], precision=bad)
    for bad in (1.5, "9", None):
        with pytest.raises(otswap.Error, match=re.escape(f"precision must be an integer; got {bad!r}")):
            otswap.io.write(path, [otswap.io.Column("x", [1.0])], precision=bad)


def test_io_column(tmp_path):
    c = otswap.io.Column("id", np.array([1.0, -2.0, 2.0 ** 62]), type="K")
    assert c.data.dtype == np.int64 and c.data.tolist() == [1, -2, 2 ** 62]
    assert (c.name, c.type, c.description, c.unit) == ("id", "K", "", "")
    assert otswap.io.Column("b", [True, False], type="K").data.tolist() == [1, 0]
    assert otswap.io.Column("u", np.array([2 ** 63 - 1], dtype=np.uint64), type="K").data[0] == INT64_MAX
    d = otswap.io.Column("x", [1, 2], type="D", description="d", unit="u")
    assert d.data.dtype == np.float64 and (d.description, d.unit) == ("d", "u")
    for data, kind in (([1.5], "K"), ([2.0 ** 63], "K"), (np.array([2 ** 63], dtype=np.uint64), "K"),
                       (["a"], "K"), ([np.nan], "K"), ([[1, 2]], "D"), ([[1, 2]], "K"), ("abc", "D")):
        with pytest.raises(otswap.Error):
            otswap.io.Column("bad", data, type=kind)
    for kwargs in (dict(type="X"), dict(type="DD"), dict(type=None), dict(description=1), dict(unit=None)):
        with pytest.raises(otswap.Error):
            otswap.io.Column("bad", [1.0], **kwargs)
    with pytest.raises(otswap.Error):
        otswap.io.Column(3, [1.0])
    with pytest.raises(TypeError):
        otswap.io.Column("x", [1.0], "K")


@pytest.mark.parametrize("name", ["limits.dat", "limits.fits"])
def test_io_write_comment_and_description_limits(tmp_path, name):
    path = tmp_path / name
    column = otswap.io.Column("a", [1.0, 2.0])
    otswap.io.write(path, [column], keywords=[("KEY", "abc", "c" * 47)])
    otswap.io.write(path, [column], keywords=[("KEY", "m" * 33, "c" * 32)])
    with pytest.raises(otswap.Error) as caught:
        otswap.io.write(path, [column], keywords=[("KEY", "abc", "c" * 48)])
    assert str(caught.value) == ("the comment of the keyword KEY holds 48 characters; after a value 10 columns "
                                 "wide a FITS card leaves room for 47")
    with pytest.raises(otswap.Error) as caught:
        otswap.io.write(path, [column], keywords=[("KEY", "m" * 33, "c" * 33)])
    assert str(caught.value) == ("the comment of the keyword KEY holds 33 characters; after a value 35 columns "
                                 "wide a FITS card leaves room for 32")
    otswap.io.write(path, [otswap.io.Column("a", [1.0], description="d" * 64 + "''")])
    with pytest.raises(otswap.Error) as caught:
        otswap.io.write(path, [otswap.io.Column("a", [1.0], description="d" * 67 + "'")])
    assert str(caught.value) == ("the description of the column 'a' takes 69 characters, an apostrophe counting "
                                 "twice; at most 68 fit a FITS card")


def test_io_errors(tmp_path):
    path = tmp_path / "e.dat"
    for value in (np.nan, 1.5, 2.0 ** 31):
        with pytest.raises(otswap.Error, match=r"'J' column 'n' holds .* at row 1 \(from 0\); "):
            otswap.io.write(path, [otswap.io.Column("n", [1.0, value], type="J")])
    with pytest.raises(otswap.Error, match="holds 1 entries"):
        otswap.io.write(path, [otswap.io.Column("a", [1.0, 2.0]), otswap.io.Column("b", [1.0])])
    for columns in ([], "abc", [1.0], None):
        with pytest.raises(otswap.Error):
            otswap.io.write(path, columns)
    for keywords in ([("A", "1")], [("a", "1", "")], ["A"], [("A", 1, "")], 3):
        with pytest.raises(otswap.Error):
            otswap.io.write(path, [otswap.io.Column("a", [1.0])], keywords=keywords)
    otswap.io.write(path, [otswap.io.Column("a", [1.0])])
    for kwargs in (dict(columns="a"), dict(columns=["b"]), dict(columns=[-1]), dict(columns=[True]),
                   dict(columns=["a"], delimiter=",,"), dict(columns=["a"], comment=""),
                   dict(columns=["a"], integer_columns=["a"]), dict(columns=[])):
        with pytest.raises(otswap.Error):
            otswap.io.read(path, **kwargs)
    with pytest.raises(otswap.Error):
        otswap.io.read(3, ["a"])
    with pytest.raises(otswap.Error, match="cannot open"):
        otswap.io.read(tmp_path / "missing.fits", ["a"])
    path.write_text("1 2.5\n")
    with pytest.raises(otswap.Error, match=re.escape("holds 2.5 at line 1 (from 1), which is not an integer")):
        otswap.io.read(path, [0], integer_columns=[1])
    path.write_text("% c\n1;2\n  % indented\n")
    assert otswap.io.read(path, [1], delimiter=";", comment="%").values.tolist() == [[2.0]]


@pytest.mark.parametrize("line, field, token, hint", [
    ("4 NA 6 7", 2, "NA", False),
    ("x12 5 6", 1, "x12", True),
    ("1,5 2 3", 1, "1,5", True),
    ("4.5abc 6 7", 1, "4.5abc", True),
    ("1e 2 3", 1, "1e", True),
    ("foo", 1, "foo", True),
    ("RA DEC Z", 1, "RA", True),
])
def test_io_read_ascii_fields_must_be_numbers(tmp_path, line, field, token, hint):
    path = tmp_path / "strict.dat"
    path.write_text("# c\n\n1 2 3\n" + line + "\n")
    expected = (f"line 4 (from 1) of {path}: field {field} (from 1) is '{token}', which is not a number"
                + ("; a line that is not data must start with the comment character '#'" if hint else ""))
    with pytest.raises(otswap.Error) as caught:
        otswap.io.read(path, [0, 1, 2])
    assert str(caught.value) == expected


def test_io_read_ascii_accepted_values(tmp_path):
    path = tmp_path / "values.dat"
    path.write_text("0x10 2 3\nnan inf -infinity\n\n# c\n4 NA 6 junk\n")
    t = otswap.io.read(path, [0, 2]).values
    assert t[0].tolist() == [16.0, 3.0] and np.isnan(t[1, 0]) and t[1, 1] == -np.inf
    assert t[2].tolist() == [4.0, 6.0]
    path.write_text("1 2 3\n4 5\n")
    with pytest.raises(otswap.Error) as caught:
        otswap.io.read(path, [0, 1, 2])
    assert str(caught.value) == f"line 2 (from 1) of {path} holds 2 field(s), but column index 2 (from 0) was requested"


def test_io_table_keeps_its_arrays(tmp_path):
    path = tmp_path / "k.fits"
    otswap.io.write(path, [otswap.io.Column("a", [1.0, 2.0]), otswap.io.Column("b", [3, 4], type="K")])
    values = otswap.io.read(path, ["a"], integer_columns=["b"]).integers
    gc.collect()
    assert values.tolist() == [[3], [4]]


def test_bias_table(tmp_path):
    b = otswap.BiasTable([0.5, 1.0, 1.5], [1.2, 1.6, 2.1])
    assert b.redshift.tolist() == [0.5, 1.0, 1.5] and b.bias.tolist() == [1.2, 1.6, 2.1]
    with pytest.raises(ValueError):
        b.bias[0] = 2.0
    for redshift, bias in (([0.5], [1.0]), ([0.5, 0.4], [1.0, 1.0]), ([0.5, 1.0], [1.0, -1.0]),
                           ([0.5, 1.0], [1.0]), ([0.5, np.nan], [1.0, 1.0]), ([[0.5, 1.0]], [1.0, 1.0])):
        with pytest.raises(otswap.Error):
            otswap.BiasTable(redshift, bias)
    path = tmp_path / "bias.dat"
    path.write_text("# z b\n0.5 1.2\n1.0 1.6\n")
    read = otswap.io.read_bias_table(path)
    assert isinstance(read, otswap.BiasTable)
    assert read.redshift.tolist() == [0.5, 1.0] and read.bias.tolist() == [1.2, 1.6]
    fits = tmp_path / "bias.fits"
    otswap.io.write(fits, [otswap.io.Column("REDSHIFT", [0.5, 1.0]), otswap.io.Column("BIAS", [1.2, 1.6])])
    assert otswap.io.read_bias_table(str(fits)).bias.tolist() == [1.2, 1.6]
    path.write_text("# z b\n0.5 1.2\n0.4 1.6\n")
    with pytest.raises(otswap.Error, match=re.escape("the redshift of line 3 (from 1), 0.400000, is not greater")):
        otswap.io.read_bias_table(path)
    otswap.io.write(fits, [otswap.io.Column("REDSHIFT", [0.5, 1.0]), otswap.io.Column("BIAS", [1.2, -1.0])])
    with pytest.raises(otswap.Error, match=re.escape("the bias of row 2 (from 1) is -1.000000")):
        otswap.io.read_bias_table(fits)


def test_io_stub_lists_the_module():
    stub = os.path.join(os.path.dirname(otswap.__file__), "io.pyi")
    with open(stub) as f:
        text = f.read()
    for line in ("class Column:", "class Table:", "class TablePart:", "def read(", "def write(",
                 "def read_keywords(", "def write_parts(", "def read_part(", "def has_part(", "def twin_file(",
                 "def read_bias_table(", "def write_displacement_mean(", "def write_displacement_complete(",
                 "def read_displacement_complete(", "def read_displacement_mean(", "def column_names(",
                 "def write_real_space_catalog(", "def write_mps_profile("):
        assert line in text, line
    assert sorted(otswap.io.__all__) == ["Column", "Table", "TablePart", "column_names", "has_part", "read",
                                         "read_bias_table", "read_displacement_complete",
                                         "read_displacement_mean", "read_keywords", "read_part",
                                         "twin_file", "write", "write_displacement_complete",
                                         "write_displacement_mean", "write_mps_profile", "write_parts",
                                         "write_real_space_catalog"]


@needs_cpp
@pytest.mark.parametrize("name", ["table.dat", "table.fits"])
@pytest.mark.parametrize("precision", [9, 17])
def test_io_write_matches_cpp(tmp_path, name, precision):
    x, n, ids, _ = sample_columns()
    np.ascontiguousarray(x).tofile(tmp_path / "x.in")
    np.ascontiguousarray(n).tofile(tmp_path / "n.in")
    np.ascontiguousarray(ids).tofile(tmp_path / "id.in")
    cpp = tmp_path / ("cpp_" + name)
    subprocess.run([CPP_REFERENCE, "table", f"x={tmp_path / 'x.in'}", f"n={tmp_path / 'n.in'}",
                    f"id={tmp_path / 'id.in'}", f"precision={precision}", f"out={cpp}"],
                   check=True, capture_output=True, text=True)
    py = tmp_path / ("py_" + name)
    otswap.io.write(py, [otswap.io.Column("x", x, description="a value", unit="Mpc/h"),
                         otswap.io.Column("n", n, type="J", description="a count"),
                         otswap.io.Column("id", ids, type="K")],
                    precision=precision,
                    keywords=[("PRODUCT", "test table", "written by cpp_reference"), ("SEED", "12345", "")])
    assert py.read_bytes() == cpp.read_bytes()


@needs_cpp
@pytest.mark.parametrize("name", ["parts.dat", "parts.fits"])
def test_write_parts_matches_cpp(tmp_path, name):
    x, n, ids, _ = sample_columns()
    np.ascontiguousarray(x).tofile(tmp_path / "x.in")
    np.ascontiguousarray(n).tofile(tmp_path / "n.in")
    np.ascontiguousarray(ids).tofile(tmp_path / "id.in")
    cpp = tmp_path / ("cpp_" + name)
    subprocess.run([CPP_REFERENCE, "parts", f"x={tmp_path / 'x.in'}", f"n={tmp_path / 'n.in'}",
                    f"id={tmp_path / 'id.in'}", "precision=17", f"out={cpp}"],
                   check=True, capture_output=True, text=True)
    py = tmp_path / ("py_" + name)
    otswap.io.write_parts(py, [
        otswap.io.TablePart([otswap.io.Column("x", x, description="a value", unit="Mpc/h"),
                             otswap.io.Column("id", ids, type="K")],
                            extname="MAIN", precision=17, keywords=[("PRODUCT", "test parts", "")]),
        otswap.io.TablePart([otswap.io.Column("n", n, type="J", description="a count")],
                            extname="SECOND", twin="second", keywords=[("SEED", "12345", "")])])
    assert py.read_bytes() == cpp.read_bytes()
    if name.endswith(".dat"):
        twins = [tmp_path / os.path.basename(otswap.io.twin_file(f, "second")) for f in (py, cpp)]
        assert twins[0].read_bytes() == twins[1].read_bytes()


# read_keywords returns the keywords write wrote, as the tuples write takes,
# with empty comments; extname is a keyword-only str.
@pytest.mark.parametrize("name", ["keywords.dat", "keywords.fits"])
def test_read_keywords(tmp_path, name):
    path = tmp_path / name
    written = [("PRODUCT", "test table", "what the file holds"), ("SEED", "12345", "")]
    otswap.io.write(path, [otswap.io.Column("x", np.array([1.0, 2.0]))], keywords=written)
    read = otswap.io.read_keywords(path)
    assert isinstance(read, list) and all(isinstance(k, tuple) and len(k) == 3 for k in read)
    ours = [k for k in read if k[0] in ("PRODUCT", "SEED")]
    assert ours == [("PRODUCT", "test table", ""), ("SEED", "12345", "")]
    if name.endswith(".dat"):
        assert read == ours
    else:
        assert read[0][0] == "XTENSION"
    assert otswap.io.read_keywords(str(path), extname="") == read
    with pytest.raises(TypeError):
        otswap.io.read_keywords(path, "")
    with pytest.raises(otswap.Error, match="extname must be a str"):
        otswap.io.read_keywords(path, extname=None)
    with pytest.raises(otswap.Error, match="absent"):
        otswap.io.read_keywords(tmp_path / ("absent" + path.suffix))


# write_parts writes several tables; read_part reads each back, the first
# included, from its extname and twin, in both formats.
@pytest.mark.parametrize("name", ["parts.dat", "parts.fits"])
def test_write_and_read_parts(tmp_path, name):
    path = tmp_path / name
    x, n, ids, _ = sample_columns()
    parts = [otswap.io.TablePart([otswap.io.Column("x", x), otswap.io.Column("id", ids, type="K")],
                                 extname="MAIN", precision=17, keywords=[("PRODUCT", "main", "")]),
             otswap.io.TablePart([otswap.io.Column("n", n[:3], type="J")], extname="Second", twin="second")]
    otswap.io.write_parts(path, parts)
    first = otswap.io.read_part(path, extname="", twin="", columns=["x"], integer_columns=["id"])
    assert same_bytes(first.values[:, 0], x) and np.array_equal(first.integers[:, 0], ids)
    second = otswap.io.read_part(path, extname="SECOND", twin="second", columns=["n"])
    assert np.array_equal(second.values[:, 0], n[:3])
    assert otswap.io.has_part(path, extname="", twin="") and otswap.io.has_part(path, extname="MAIN", twin="")
    assert otswap.io.has_part(path, extname="second", twin="second")
    assert not otswap.io.has_part(path, extname="THIRD", twin="third")
    assert otswap.io.twin_file(path, "second") == str(tmp_path / "parts.second") + path.suffix
    assert otswap.io.twin_file("out/field.dat", "mps") == "out/field.mps.dat"
    if name.endswith(".dat"):
        assert (tmp_path / ("parts.second" + path.suffix)).exists()
        assert ("PRODUCT", "main", "") in otswap.io.read_keywords(path)
    else:
        assert ("PRODUCT", "main", "") in otswap.io.read_keywords(path, extname="MAIN")
    with pytest.raises(TypeError):
        otswap.io.read_part(path, "", "", ["x"])


def test_table_part_and_write_parts_refusals(tmp_path):
    column = otswap.io.Column("a", np.array([1.0]))
    part = otswap.io.TablePart([column], extname="A", twin="a", keywords=[("SEED", "1", "")])
    assert part.columns == (column,) and part.extname == "A" and part.twin == "a"
    assert part.precision == 9 and part.keywords == (("SEED", "1", ""),)
    assert repr(part) == "TablePart([a], extname='A', twin='a')"
    with pytest.raises(AttributeError):
        part.extname = "B"
    with pytest.raises(otswap.Error, match="columns must be a sequence of otswap.io.Column"):
        otswap.io.TablePart([1.0])
    with pytest.raises(otswap.Error, match="extname must be a str"):
        otswap.io.TablePart([column], extname=None)
    with pytest.raises(otswap.Error, match="twin must be a str"):
        otswap.io.TablePart([column], twin=3)
    first = otswap.io.TablePart([column])
    path = tmp_path / "refused.fits"
    for parts, match in (([], "no table was given"),
                         ([column], "parts must be a sequence of otswap.io.TablePart"),
                         ([first, otswap.io.TablePart([column], extname="B")], "has no twin"),
                         ([part], "the first part is written to the file itself"),
                         ([first, part, otswap.io.TablePart([column], extname="a", twin="b")],
                          "repeats that of parts\\[1\\], ignoring case"),
                         ([first, otswap.io.TablePart([column], extname="A", twin="a",
                                                      keywords=[("EXTNAME", "A", "")])], "keyword EXTNAME"),
                         ([first, otswap.io.TablePart([column], extname="A", twin="a", precision=0)],
                          "the precision is 0")):
        with pytest.raises(otswap.Error, match=match):
            otswap.io.write_parts(path, parts)
        assert not path.exists()


# --------------------------------------------------------------------------
# what a result and a catalogue store


def test_result_fields_box():
    tracers = box_catalogue()
    r = otswap.reconstruct_box(tracers, mps=10.0, config=otswap.Config(n_realizations=2, seed=7))
    assert r.geometry == "box" and r.angle_unit is None and r.distances is None
    assert isinstance(r.config, otswap.Config) and r.config == otswap.Config(n_realizations=2, seed=7)
    copy = r.config
    copy.seed = 8
    assert r.config.seed == 7 and r.config is not r.config, "a new copy on each access"
    assert not hasattr(r, "seed")
    with pytest.raises(AttributeError):
        r.config = copy
    assert same_bytes(r.tracers, tracers) and not r.tracers.flags.writeable
    assert same_bytes(r.lagrangian, tracers + r.mean_displacement)
    assert r.tracers_sky is None and r.lagrangian_sky is None and r.mps_profile is None
    assert r.mps == 10.0 and r.elapsed_seconds > 0
    drawn = otswap.reconstruct_box(tracers, mps=10.0, config=otswap.Config(n_realizations=2))
    assert drawn.config.seed != 0
    again = otswap.reconstruct_box(tracers, mps=10.0, config=drawn.config)
    assert same_bytes(again.displacement, drawn.displacement)


@pytest.mark.parametrize("unit", ["deg", "rad"])
def test_result_fields_lightcone(table, lightcone, unit):
    tracers_sky, randoms_sky = lightcone
    given = tracers_sky if unit == "deg" else to_radians(tracers_sky)
    randoms = randoms_sky if unit == "deg" else to_radians(randoms_sky)
    r = otswap.reconstruct_lightcone(given, randoms, sky_area_deg2=patch_area_deg2(), n_bins=2,
                                     distances=table, angle_unit=unit,
                                     redshift_cut=(0.35, 0.55),
                                     config=otswap.Config(n_realizations=2, seed=5, verbosity="silent"))
    assert r.geometry == "lightcone_sky" and r.angle_unit == unit and r.mps is None
    assert r.config == otswap.Config(n_realizations=2, seed=5, verbosity="silent")
    distances = r.distances
    assert isinstance(distances, otswap.DistanceTable) and distances is not r.distances
    for name in ("redshift", "distance", "growth_rate"):
        assert same_bytes(getattr(distances, name), getattr(table, name)), name
    assert same_bytes(r.tracers, otswap.to_cartesian(given, table, angle_unit=unit))
    sky = r.tracers_sky
    assert not sky.flags.writeable and r.tracers_sky is sky or unit == "rad"
    if unit == "rad":
        assert same_bytes(sky, given)
    else:
        np.testing.assert_allclose(sky, given, rtol=1e-15, atol=0)
        assert same_bytes(sky, to_degrees(to_radians(given)))
    assert same_bytes(r.lagrangian, r.tracers + r.mean_displacement)
    p = r.mps_profile
    kept = given[~r.outside_redshift_cut, 2]
    assert p.redshift.shape == (2,) and p.count.dtype == np.uint64 and p.count.sum() == kept.size
    assert p.redshift_min == kept.min() and p.redshift_max == kept.max()
    assert p.representative in p.mps
    assert same_bytes(p.at(p.redshift), p.mps)
    assert p.at([[0.4, 0.5]]).shape == (1, 2)
    with pytest.raises(ValueError):
        p.mps[0] = 1.0
    assert r.elapsed_seconds > 0


def test_selection_follows_a_later_filter(table, lightcone, holes_mask):
    result = lightcone_result(table, lightcone)
    assert result.selection.max_unobserved_pixels_crossed is None
    before = int(result.valid.sum())
    otswap.reject_mask_crossings(result, otswap.Mask(holes_mask), max_unobserved_pixels_crossed=3)
    after3 = int(result.valid.sum())
    otswap.reject_mask_crossings(result, otswap.Mask(holes_mask))
    after0 = int(result.valid.sum())
    s = result.selection
    assert s.max_unobserved_pixels_crossed == 0 and s.displacements == before
    assert s.displacements_crossing_mask == before - after0 and after0 < after3 < before
    assert repr(s) == (f"otswap: rejected {before - after0} of {before} displacements crossing "
                       "more than 0 unobserved pixels in a row")


def test_result_from_arrays(table, lightcone, sieve_mask):
    r = lightcone_result(table, lightcone, n_bins=2, redshift_cut=(0.35, 0.55),
                         config=otswap.Config(n_realizations=2, seed=5, verbosity="silent"))
    otswap.reject_mask_crossings(r, otswap.Mask(sieve_mask))
    rebuilt = otswap.Result.from_arrays(r.displacement, r.valid, r.tracers,
                                        tracers_sky=r.tracers_sky, angle_unit="deg", distances=table,
                                        outside_redshift_cut=r.outside_redshift_cut, config=r.config, geometry="lightcone_sky")
    for name in ("mean_displacement", "valid_realizations", "lagrangian", "lagrangian_sky",
                 "displacement", "valid", "tracers", "outside_redshift_cut",
                 "outside_mask"):
        assert same_bytes(getattr(rebuilt, name), getattr(r, name)), name
    assert rebuilt.geometry == "lightcone_sky" and rebuilt.config == r.config and rebuilt.angle_unit == "deg"
    assert same_bytes(rebuilt.distances.distance, table.distance)
    assert rebuilt.n_realizations == 2 and rebuilt.n_objects == 1600 and rebuilt.mps_profile is None

    box = otswap.reconstruct_box(box_catalogue(), mps=10.0, config=otswap.Config(n_realizations=3, seed=2))
    valid = box.valid.copy()
    valid[1, :20] = False
    valid[:, 5] = False
    partial = otswap.Result.from_arrays(box.displacement, valid, box.tracers, geometry="box")
    assert partial.geometry == "box" and partial.lagrangian_sky is None
    expected = (box.displacement * valid[..., None]).sum(axis=0)
    some = partial.valid_realizations > 0
    np.testing.assert_allclose(partial.mean_displacement[some],
                               expected[some] / partial.valid_realizations[some, None], rtol=1e-12)
    assert np.isnan(partial.mean_displacement[5]).all() and np.isnan(partial.lagrangian[5]).all()
    assert otswap.recompute_means(partial) is None
    assert partial.box is None and not partial.outside_box.any()
    assert same_bytes(partial.mean_displacement, partial.mean_displacement.copy())

    d, v, t = box.displacement, box.valid, box.tracers
    for args, kwargs in (((d[0], v, t), {}), ((d, v[:, :-1], t), {}),
                         ((d, v.astype(float) * 2, t), {}), ((d, v, t[:-1]), {}),
                         ((d, v, t), dict(angle_unit="deg")), ((d, v, t), dict(distances=table)),
                         ((d, v, t), dict(tracers_sky=t, angle_unit="deg")),
                         ((d, v, t), dict(tracers_sky=t, distances=table)),
                         ((d, v, t), dict(outside_mask=np.zeros(3))),
                         ((d, v, t), dict(outside_box=np.zeros(3))),
                         ((d, v, t), dict(tracers_sky=t, angle_unit="deg", distances=table,
                                          outside_box=np.zeros(len(t)))),
                         ((d[:, :0], v[:, :0], t[:0]), {})):
        with pytest.raises(otswap.Error):
            otswap.Result.from_arrays(*args, **kwargs, geometry="box")
    with pytest.raises(otswap.Error):
        otswap.recompute_means("result")

    limited = otswap.reconstruct_box(box_catalogue(), box=LIMITS,
                                     config=otswap.Config(n_realizations=2, seed=2, verbosity="silent"))
    back = otswap.Result.from_arrays(limited.displacement, limited.valid,
                                     limited.tracers, outside_box=limited.outside_box.astype(np.uint8), geometry="box")
    for name in ("mean_displacement", "valid_realizations", "lagrangian", "outside_box"):
        assert same_bytes(getattr(back, name), getattr(limited, name)), name
    assert back.box is None and back.selection.box_limits is None

    # config: without it, the defaults with the arrays' n_realizations; given,
    # stored as is, and its n_realizations must be the arrays'
    arrays = (limited.displacement, limited.valid, limited.tracers)
    assert back.config == otswap.Config(n_realizations=2) and back.distances is None
    given = otswap.Config(n_realizations=2, seed=11, cell_size=2.0, reject_crossings=False, verbosity="silent")
    assert otswap.Result.from_arrays(*arrays, config=given, geometry="box").config == given
    with pytest.raises(otswap.Error, match=r"^config\.n_realizations is 3 and the arrays hold 2 realizations; "
                                           "they must be equal$"):
        otswap.Result.from_arrays(*arrays, config=otswap.Config(n_realizations=3), geometry="box")
    with pytest.raises(otswap.Error, match="config must be an otswap.Config"):
        otswap.Result.from_arrays(*arrays, config=dict(seed=1), geometry="box")
    with pytest.raises(TypeError):
        otswap.Result.from_arrays(*arrays, seed=3, geometry="box")


def test_catalogue_stores_shift_factor_and_valid_realizations(table, lightcone):
    tracers_sky = lightcone[0]
    r = lightcone_result(table, lightcone, n_bins=2, redshift_cut=(0.35, 0.55),
                         config=otswap.Config(n_realizations=2, seed=5, verbosity="silent"))
    with __import__("warnings").catch_warnings():
        __import__("warnings").simplefilter("ignore", otswap.ExtrapolationWarning)
        bias = otswap.BiasTable([0.3, 0.6], [1.2, 1.6])
        c = otswap.real_space_lightcone(r, distances=table, bias=bias, sigma=10.0,
                                        correction=otswap.CorrectionConfig(verbosity="silent"))
        factor = otswap.rsd_factor(tracers_sky[:, 2], table, bias=bias)
    out = r.outside_redshift_cut
    assert c.geometry == "lightcone_sky" and c.elapsed_seconds >= 0
    assert same_bytes(c.valid_realizations, r.valid_realizations)
    assert np.isnan(c.factor[out]).all() and same_bytes(c.factor[~out], factor[~out])
    moved = ~np.isnan(c.sky[:, 2])
    assert np.isnan(c.shift[~moved]).all() and np.isfinite(c.shift[moved]).all()
    np.testing.assert_allclose(table.distance_at(c.sky[moved, 2]) - table.distance_at(tracers_sky[moved, 2]),
                               c.shift[moved], atol=1e-6)
    np.testing.assert_allclose(np.linalg.norm(c.cartesian[moved], axis=1),
                               np.linalg.norm(r.tracers[moved], axis=1) + c.shift[moved], rtol=1e-13)
    tracers = box_catalogue()
    box = otswap.reconstruct_box(tracers, mps=10.0, config=otswap.Config(n_realizations=2, seed=1))
    b = otswap.real_space_box(box, axis=2, redshift=0.5, distances=table, bias=1.5, sigma=8.0,
                              correction=otswap.CorrectionConfig(verbosity="silent"))
    assert b.geometry == "box" and (b.factor == otswap.rsd_factor_box(0.5, table, bias=1.5)).all()
    np.testing.assert_allclose(b.cartesian[:, 2] - tracers[:, 2], b.shift, atol=1e-12)


# --------------------------------------------------------------------------
# the writers


def test_write_displacement_mean(tmp_path, table, lightcone, sieve_mask):
    r = lightcone_result(table, lightcone, n_bins=2, redshift_cut=(0.35, 0.55),
                         config=otswap.Config(n_realizations=2, seed=5, verbosity="silent"))
    path = tmp_path / "d.dat"
    otswap.io.write_displacement_mean(path, r)
    text = path.read_text()
    assert text.startswith("## PRODUCT = displacements / what the file holds\n## OTSWAPV = 0.5.0")
    assert "## SEED = 5 /" in text and "## ZCUTMIN = 0.35 /" in text
    names = ["tracRA", "tracDec", "tracRed", "lagrRA", "lagrDec", "lagrRed", "tracX", "tracY", "tracZ",
             "lagrX", "lagrY", "lagrZ", "displX", "displY", "displZ"]
    t = otswap.io.read(path, names, integer_columns=["nValidRec", "outsideRedshiftCut", "outsideMask"])
    assert t.n_rows == r.n_objects
    np.testing.assert_allclose(t.values[:, :3], lightcone[0], rtol=1e-8)
    np.testing.assert_allclose(t.values[:, 3:6], r.lagrangian_sky, rtol=1e-8)
    np.testing.assert_allclose(t.values[:, 9:12], r.lagrangian, rtol=1e-8)
    assert np.array_equal(t.integers[:, 0], r.valid_realizations)
    assert np.array_equal(t.integers[:, 1], r.outside_redshift_cut)

    otswap.io.write_displacement_mean(path, r, groups=["id", "displacement"])
    assert otswap.io.read(path, ["displZ"], integer_columns=["id"]).integers[:, 0].tolist() == \
        list(range(r.n_objects))
    box = otswap.reconstruct_box(box_catalogue(),
                                 config=otswap.Config(n_realizations=2, seed=1, verbosity="silent"))
    for groups, match in ((["tracer_sky"], "describes a lightcone"), (["tracer", "tracer"], "twice"),
                          (["nothing"], "unknown group"), ([], "empty"), ("tracer", "sequence")):
        with pytest.raises(otswap.Error, match=match):
            otswap.io.write_displacement_mean(path, box, groups=groups)
    with pytest.raises(otswap.Error):
        otswap.io.write_displacement_mean(path, "result")

    otswap.io.write_displacement_mean(path, box, groups=["id", "outside_box"])
    assert not otswap.io.read(path, ["outsideBox"]).values.any(), "written on request, all 0, without limits"
    with pytest.raises(otswap.Error, match="OutsideBox describes a box"):
        otswap.io.write_displacement_mean(path, r, groups=["outside_box"])
    limited = otswap.reconstruct_box(box_catalogue(), box=LIMITS,
                                     config=otswap.Config(n_realizations=2, seed=1, verbosity="silent"))
    otswap.io.write_displacement_mean(path, limited)
    t = otswap.io.read(path, ["tracX"], integer_columns=["nValidRec", "outsideBox"])
    assert np.array_equal(t.integers[:, 1], limited.outside_box), "the default of a box with limits"


@pytest.mark.parametrize("name", ["complete.dat", "complete.fits"])
def test_write_displacement_complete_round_trip(tmp_path, table, lightcone, sieve_mask, name):
    r = lightcone_result(table, lightcone, n_bins=2, redshift_cut=(0.35, 0.55),
                         config=otswap.Config(n_realizations=2, seed=5, verbosity="silent"))
    otswap.reject_mask_crossings(r, otswap.Mask(sieve_mask))
    path = tmp_path / name
    otswap.io.write_displacement_complete(path, r)
    if name.endswith(".dat"):
        assert path.read_text().startswith("## PRODUCT = complete displacements / what the file holds\n")
    cols = ["tracX", "tracY", "tracZ", "displX", "displY", "displZ", "tracRA", "tracDec", "tracRed"]
    t = otswap.io.read(path, cols, integer_columns=["realization", "id", "valid",
                                                    "outsideRedshiftCut", "outsideMask", "outsideBox"])
    nrec, n = r.n_realizations, r.n_objects
    v = t.values.reshape(nrec, n, 9)
    k = t.integers.reshape(nrec, n, 6)
    assert (k[:, :, 0] == np.arange(nrec)[:, None]).all() and (k[:, :, 1] == np.arange(n)).all()
    assert not k[:, :, 5].any(), "outsideBox, 0 in a lightcone"
    np.testing.assert_allclose(v[0, :, 6:9], r.tracers_sky, rtol=1e-15, atol=0)
    back = otswap.Result.from_arrays(v[:, :, 3:6], k[:, :, 2], v[0, :, 0:3],
                                     tracers_sky=v[0, :, 6:9], angle_unit="deg", distances=table,
                                     outside_redshift_cut=k[0, :, 3], outside_mask=k[0, :, 4], config=r.config, geometry="lightcone_sky")
    for field in ("displacement", "valid", "tracers", "mean_displacement",
                  "valid_realizations", "lagrangian", "lagrangian_sky"):
        assert same_bytes(getattr(back, field), getattr(r, field)), field
    with pytest.raises(otswap.Error, match="lagrX"):
        otswap.io.read(path, ["lagrX"])


# The parts of a lightcone's complete file: twin files in ASCII, HDUs in FITS,
# each declared and with its own PRODUCT; lightcone_tables=False leaves them
# out; the keywords of the reconstruction, in both displacement files.
def test_write_displacement_complete_parts(tmp_path, table, lightcone):
    r = lightcone_result(table, lightcone, n_bins=2,
                         config=otswap.Config(n_realizations=2, seed=5, verbosity="silent"))
    path = tmp_path / "run.dat"
    otswap.io.write_displacement_complete(path, r)
    text = path.read_text()
    assert "## MPSPART = 1 /" in text and "## DISTPART = 1 /" in text
    assert "## CELLSIZE = 3 /" in text and "## VERBOSE = silent /" in text and "## NTRAC = " in text
    mps, distances = tmp_path / "run.mps.dat", tmp_path / "run.distances.dat"
    assert mps.read_text().startswith("## PRODUCT = complete displacements mps profile /")
    assert distances.read_text().startswith("## PRODUCT = complete displacements distance table /")
    t = otswap.io.read(mps, ["redshift", "MPS"], integer_columns=["nTracers"])
    assert same_bytes(t.values[:, 0], r.mps_profile.redshift) and same_bytes(t.values[:, 1], r.mps_profile.mps)
    t = otswap.io.read(distances, ["redshift", "distance", "growthRate"])
    assert same_bytes(t.values[:, 0], table.redshift) and same_bytes(t.values[:, 2], table.growth_rate)

    mps.unlink()
    distances.unlink()
    otswap.io.write_displacement_complete(path, r, lightcone_tables=False)
    assert not mps.exists() and not distances.exists() and "MPSPART" not in path.read_text()
    with pytest.raises(TypeError):
        otswap.io.write_displacement_complete(path, r, False)
    with pytest.raises(otswap.Error, match="lightcone_tables"):
        otswap.io.write_displacement_complete(path, r, lightcone_tables=1)

    fits = tmp_path / "run.fits"
    otswap.io.write_displacement_complete(fits, r)
    header = fits.read_bytes()
    assert header.count(b"EXTNAME = 'MPSPROF ") == 1 and header.count(b"EXTNAME = 'DISTANCE'") == 1
    back = otswap.Result.from_arrays(r.displacement, r.valid, r.tracers,
                                     tracers_sky=r.tracers_sky, angle_unit="deg", distances=table, geometry="lightcone_sky")
    otswap.io.write_displacement_complete(path, back)
    assert not mps.exists() and distances.exists(), "from_arrays: a table, no profile"

    mean = tmp_path / "mean.dat"
    otswap.io.write_displacement_mean(mean, r)
    def shared(lines):
        return [line for line in lines.splitlines() if line.startswith("## ")
                and not line.startswith(("## PRODUCT", "## MPSPART", "## DISTPART"))]
    assert shared(mean.read_text()) == shared(text), "the same keywords in both files"


DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")

SELECTION_FIELDS = ("redshift_cut", "mask_applied", "tracers", "tracers_outside_redshift_cut",
                    "tracers_outside_mask", "tracers_outside_both", "tracers_outside_box", "randoms",
                    "randoms_outside_redshift_cut", "randoms_outside_mask", "randoms_outside_both",
                    "randoms_outside_box", "max_unobserved_pixels_crossed", "displacements",
                    "displacements_crossing_mask")


def same_values(a, b):
    """Equal bit for bit, a NaN equal to any NaN: ASCII keeps neither the
    sign nor the payload of a NaN."""
    a, b = np.asarray(a), np.asarray(b)
    if a.dtype != b.dtype or a.shape != b.shape:
        return False
    if a.dtype.kind != "f":
        return a.tobytes() == b.tobytes()
    nan = np.isnan(a)
    return np.array_equal(nan, np.isnan(b)) and a[~nan].tobytes() == b[~nan].tobytes()


def same_result(back, r, exact):
    """The members a Python Result shows, back as written: bit for bit (NaN
    with its sign in FITS, exact=True), but the sky angles."""
    same = same_bytes if exact else same_values
    for field in ("ids", "tracers", "displacement", "valid", "valid_realizations",
                  "mean_displacement", "lagrangian", "outside_redshift_cut", "outside_mask", "outside_box"):
        assert same(getattr(back, field), getattr(r, field)), field
    for field in ("n_objects", "n_realizations", "geometry", "angle_unit", "config", "filtered_nside"):
        assert getattr(back, field) == getattr(r, field), field
    for field in SELECTION_FIELDS:
        assert getattr(back.selection, field) == getattr(r.selection, field), field
    assert repr(back.box) == repr(r.box) and same_values(back.mps or np.nan, r.mps or np.nan)
    assert (back.lagrangian_sky is None) == (r.lagrangian_sky is None)
    if r.lagrangian_sky is not None:
        assert same(back.lagrangian_sky, r.lagrangian_sky)
    assert (back.tracers_sky is None) == (r.tracers_sky is None)
    if r.tracers_sky is not None:
        np.testing.assert_allclose(back.tracers_sky, r.tracers_sky, rtol=4e-16, atol=0)
        assert same_bytes(back.tracers_sky[:, 2], r.tracers_sky[:, 2])
    assert (back.mps_profile is None) == (r.mps_profile is None)
    if r.mps_profile is not None:
        p, q = back.mps_profile, r.mps_profile
        assert same_bytes(p.redshift, q.redshift) and same_bytes(p.mps, q.mps) and same_bytes(p.count, q.count)
    assert back.elapsed_seconds == 0.0


# The reader gives back the Result written, in both formats: every member bit
# for bit but the sky angles, within the rounding of the degree conversion;
# the correction of the Result read is the direct run's.
@pytest.mark.parametrize("name", ["complete.dat", "complete.fits"])
def test_read_displacement_complete_round_trip(tmp_path, table, lightcone, sieve_mask, name):
    r = lightcone_result(table, lightcone, n_bins=2, redshift_cut=(0.35, 0.55),
                         config=otswap.Config(n_realizations=2, seed=5, verbosity="silent"))
    otswap.reject_mask_crossings(r, otswap.Mask(sieve_mask))
    r.ids = np.arange(r.n_objects)[::-1] * 7 + 3
    path = tmp_path / name
    otswap.io.write_displacement_complete(path, r)
    back = otswap.io.read_displacement_complete(path, angle_unit="deg")
    same_result(back, r, name.endswith(".fits"))
    assert r.outside_redshift_cut.any() and r.selection.displacements_crossing_mask > 0

    radians = otswap.io.read_displacement_complete(path, angle_unit="rad")
    assert radians.angle_unit == "rad"
    np.testing.assert_allclose(radians.tracers_sky[:, :2], np.deg2rad(r.tracers_sky[:, :2]), rtol=4e-16)

    bias = otswap.BiasTable([0.3, 0.6], [1.2, 1.6])
    direct = otswap.real_space_lightcone(r, distances=table, bias=bias, sigma=10.0,
                                         correction=otswap.CorrectionConfig(verbosity="silent"))
    moved = otswap.real_space_lightcone(back, distances=table, bias=bias, sigma=10.0,
                                        correction=otswap.CorrectionConfig(verbosity="silent"))
    for field in ("cartesian", "shift", "factor", "status", "ids"):
        assert same_values(getattr(moved, field), getattr(direct, field)), field
    np.testing.assert_allclose(moved.sky, direct.sky, rtol=4e-16, atol=0)

    otswap.io.write_displacement_complete(path, r, lightcone_tables=False)
    bare = otswap.io.read_displacement_complete(path, angle_unit="deg")
    assert bare.mps_profile is None and bare.lagrangian_sky is None
    assert same_values(bare.mean_displacement, r.mean_displacement)


@pytest.mark.parametrize("name", ["box.dat", "box.fits"])
def test_read_displacement_complete_box(tmp_path, name):
    r = otswap.reconstruct_box(box_catalogue(), box=LIMITS,
                               config=otswap.Config(n_realizations=2, seed=1, verbosity="silent"))
    path = tmp_path / name
    otswap.io.write_displacement_complete(path, r)
    back = otswap.io.read_displacement_complete(path)
    same_result(back, r, name.endswith(".fits"))
    assert back.angle_unit is None and back.outside_box.any() and back.selection.box_limits is not None


# The files of otswap 0.1.0: the index column read as the IDs, no sky, profile
# or table, and for a box the bounding box of its tracers.
@pytest.mark.parametrize("ext", [".dat", ".fits"])
def test_read_displacement_complete_v010(ext):
    box = otswap.io.read_displacement_complete(os.path.join(DATA, "v0.1.0_box" + ext))
    assert box.geometry == "box" and box.n_objects == 500 and box.n_realizations == 2 and box.config.seed == 2026
    assert np.array_equal(box.ids, np.arange(500)) and not box.outside_box.any()
    t = box.tracers
    assert repr(box.box) == repr(otswap.BoxLimits(t.min(axis=0), t.max(axis=0)))
    lc = otswap.io.read_displacement_complete(os.path.join(DATA, "v0.1.0_lightcone" + ext), angle_unit="deg")
    assert lc.geometry == "lightcone_sky" and lc.tracers_sky is None and lc.lagrangian_sky is None
    assert lc.mps_profile is None and lc.filtered_nside == 16 and lc.selection.redshift_cut == otswap.RedshiftCut(0.25, 0.65)
    assert lc.outside_mask.any() and lc.outside_redshift_cut.any() and lc.selection.tracers == 0


def test_read_displacement_complete_errors(tmp_path, table, lightcone):
    r = lightcone_result(table, lightcone, n_bins=2,
                         config=otswap.Config(n_realizations=2, seed=5, verbosity="silent"))
    path = tmp_path / "run.dat"
    otswap.io.write_displacement_complete(path, r)
    with pytest.raises(otswap.Error, match="holds a lightcone_sky result; give angle_unit"):
        otswap.io.read_displacement_complete(path)
    with pytest.raises(otswap.Error, match="angle_unit"):
        otswap.io.read_displacement_complete(path, angle_unit="degrees")
    (tmp_path / "run.mps.dat").unlink()
    with pytest.raises(otswap.Error, match="MPSPART = 1, and .*run.mps.dat does not exist"):
        otswap.io.read_displacement_complete(path, angle_unit="deg")
    otswap.io.write_displacement_mean(path, r)
    with pytest.raises(otswap.Error, match="its PRODUCT is 'displacements'"):
        otswap.io.read_displacement_complete(path, angle_unit="deg")


# A result built from arrays records no selection counts: its flags are read
# back without a check against them.
def test_read_displacement_complete_from_arrays(tmp_path, table, lightcone):
    r = lightcone_result(table, lightcone, n_bins=2, redshift_cut=(0.35, 0.55),
                         config=otswap.Config(n_realizations=2, seed=5, verbosity="silent"))
    built = otswap.Result.from_arrays(r.displacement, r.valid, r.tracers,
                                      tracers_sky=r.tracers_sky, angle_unit="deg", distances=table,
                                      outside_redshift_cut=r.outside_redshift_cut, config=r.config, geometry="lightcone_sky")
    path = tmp_path / "built.fits"
    otswap.io.write_displacement_complete(path, built)
    back = otswap.io.read_displacement_complete(path, angle_unit="deg")
    assert built.outside_redshift_cut.any() and back.selection.tracers == 0
    assert same_bytes(back.outside_redshift_cut, built.outside_redshift_cut)
    assert same_bytes(back.mean_displacement, built.mean_displacement)


# The mean file read back: one realization holding the mean, valid where a
# tracer has a valid realization, the counts and the realizations averaged;
# FITS exactly, ASCII within its 9 digits; the profile and the table of a
# lightcone, as the complete file gives them.
@pytest.mark.parametrize("name", ["mean.dat", "mean.fits"])
def test_read_displacement_mean_round_trip(tmp_path, table, lightcone, name):
    exact = name.endswith(".fits")
    r = lightcone_result(table, lightcone, n_bins=2, redshift_cut=(0.35, 0.55),
                         config=otswap.Config(n_realizations=2, seed=5, verbosity="silent"))
    r.ids = np.arange(r.n_objects) * 2 + 7
    path = tmp_path / name
    otswap.io.write_displacement_mean(path, r)
    back = otswap.io.read_displacement_mean(path, angle_unit="deg")
    assert back.n_realizations == 1 and back.config.n_realizations == 1 and back.n_realizations_mean == 2
    assert r.n_realizations_mean == 1 and back.angle_unit == "deg" and back.geometry == "lightcone_sky"
    assert np.array_equal(back.ids, r.ids) and np.array_equal(back.valid_realizations, r.valid_realizations)
    assert np.array_equal(back.valid[0], r.valid_realizations > 0)
    for field in ("outside_redshift_cut", "outside_mask"):
        assert np.array_equal(getattr(back, field), getattr(r, field)), field
    for field in ("tracers", "mean_displacement", "lagrangian"):
        if exact:
            assert same_bytes(getattr(back, field), getattr(r, field)), field
        else:
            np.testing.assert_allclose(getattr(back, field), getattr(r, field), rtol=1e-8, atol=0)
    if exact:
        assert same_bytes(back.displacement[0], r.mean_displacement)
    np.testing.assert_allclose(back.tracers_sky, r.tracers_sky, rtol=1e-8 if not exact else 4e-16, atol=0)
    np.testing.assert_allclose(back.lagrangian_sky, r.lagrangian_sky, rtol=1e-8 if not exact else 4e-16, atol=0)
    for field in SELECTION_FIELDS:
        assert getattr(back.selection, field) == getattr(r.selection, field), field
    p, q = back.mps_profile, r.mps_profile
    assert same_bytes(p.redshift, q.redshift) and same_bytes(p.mps, q.mps) and same_bytes(p.count, q.count)
    assert same_bytes(back.distances.distance, table.distance)

    otswap.io.write_displacement_mean(path, r, lightcone_tables=False)
    off = otswap.io.read_displacement_mean(path, angle_unit="rad")
    assert off.mps_profile is None and off.distances is None and off.angle_unit == "rad"
    with pytest.raises(otswap.Error, match="lightcone_tables"):
        otswap.io.write_displacement_mean(path, r, lightcone_tables="yes")
    with pytest.raises(otswap.Error, match="holds a lightcone_sky result; give angle_unit"):
        otswap.io.read_displacement_mean(path)

    otswap.io.write_displacement_mean(path, back)
    keywords = dict((k, v) for k, v, _ in otswap.io.read_keywords(path))
    assert keywords["NREC"] == "1" and keywords["NRECMEAN"] == "2"
    assert otswap.io.read_displacement_mean(path, angle_unit="deg").n_realizations_mean == 2


@pytest.mark.parametrize("ext", [".dat", ".fits"])
def test_read_displacement_mean_box_and_v021(tmp_path, ext):
    limited = otswap.reconstruct_box(box_catalogue(), box=LIMITS,
                                     config=otswap.Config(n_realizations=2, seed=1, verbosity="silent"))
    path = tmp_path / ("mean" + ext)
    otswap.io.write_displacement_mean(path, limited)
    back = otswap.io.read_displacement_mean(path)
    assert back.geometry == "box" and back.n_realizations_mean == 2 and back.angle_unit is None
    assert np.array_equal(back.outside_box, limited.outside_box) and back.outside_box.any()
    assert repr(back.box) == repr(limited.box) and back.mps == limited.mps
    assert back.mps_profile is None and back.distances is None and back.tracers_sky is None

    old = otswap.io.read_displacement_mean(os.path.join(DATA, "v0.2.1_mean_lightcone" + ext), angle_unit="deg")
    assert old.n_objects == 500 and old.n_realizations_mean == 2 and old.mps_profile is None
    assert old.ids[0] == 1000 and old.ids[-1] == 1000 + 3 * 499 and old.lagrangian_sky is not None
    box = otswap.io.read_displacement_mean(os.path.join(DATA, "v0.2.1_mean_box" + ext))
    assert box.geometry == "box" and box.n_objects == 500 and box.config.seed == 2026


def test_read_displacement_mean_errors(tmp_path, table, lightcone):
    r = lightcone_result(table, lightcone, n_bins=2,
                         config=otswap.Config(n_realizations=2, seed=5, verbosity="silent"))
    path = tmp_path / "run.dat"
    otswap.io.write_displacement_mean(path, r, groups=["tracer", "displacement", "valid_realizations"])
    with pytest.raises(otswap.Error, match=re.escape(
            f"cannot read the mean displacement file {path}: it has no column tracRA, which a mean "
            "displacement file holds")):
        otswap.io.read_displacement_mean(path, angle_unit="deg")
    otswap.io.write_displacement_complete(path, r)
    with pytest.raises(otswap.Error, match="its PRODUCT is 'complete displacements', where a mean displacement "
                                           "file holds 'displacements'"):
        otswap.io.read_displacement_mean(path, angle_unit="deg")
    otswap.io.write_displacement_mean(path, r)
    (tmp_path / "run.distances.dat").unlink()
    with pytest.raises(otswap.Error, match="DISTPART = 1, and .*run.distances.dat does not exist"):
        otswap.io.read_displacement_mean(path, angle_unit="deg")


# Both readers: a box file takes no angle_unit, a lightcone file of either
# geometry requires one.
@pytest.mark.parametrize("ext", [".dat", ".fits"])
@pytest.mark.parametrize("reader", ["read_displacement_complete", "read_displacement_mean"])
def test_readers_angle_unit_rule(tmp_path, table, lightcone, ext, reader):
    read = getattr(otswap.io, reader)
    write = getattr(otswap.io, reader.replace("read", "write"))
    config = otswap.Config(n_realizations=2, seed=5, verbosity="silent")
    box = otswap.reconstruct_box(box_catalogue(), box=LIMITS, config=config)
    path = str(tmp_path / ("box" + ext))
    write(path, box)
    assert read(path).geometry == "box"
    for unit in ("deg", "rad"):
        with pytest.raises(otswap.Error, match="holds a box result, which has no angles; give no angle_unit"):
            read(path, angle_unit=unit)
    sky = lightcone_result(table, lightcone, n_bins=2, config=config)
    cart = lightcone_result(table, lightcone, n_bins=2, config=config,
                            tracers=otswap.to_cartesian(lightcone[0], table, angle_unit="deg"),
                            randoms=otswap.to_cartesian(lightcone[1], table, angle_unit="deg"))
    for result, name in ((sky, "lightcone_sky"), (cart, "lightcone_cartesian")):
        path = str(tmp_path / (name + ext))
        write(path, result)
        with pytest.raises(otswap.Error, match=f"holds a {name} result; give angle_unit"):
            read(path)
        assert read(path, angle_unit="deg").angle_unit == "deg"
        assert read(path, angle_unit="rad").angle_unit == "rad"


# column_names gives the names read finds: each reads, another is refused.
def test_column_names(tmp_path):
    fits = tmp_path / "t.fits"
    otswap.io.write_parts(fits, [
        otswap.io.TablePart([otswap.io.Column("alpha", [1.0, 2.0]), otswap.io.Column("BetaCase", [3.0, 4.0])],
                            extname="MAIN"),
        otswap.io.TablePart([otswap.io.Column("z", [5.0])], extname="Second", twin="second")])
    assert otswap.io.column_names(fits) == ["alpha", "BetaCase"]
    assert otswap.io.column_names(fits, extname="second") == ["z"]
    for name in otswap.io.column_names(fits):
        otswap.io.read(fits, [name])
    with pytest.raises(otswap.Error, match="not found"):
        otswap.io.read(fits, ["gamma"])
    with pytest.raises(otswap.Error, match=re.escape(f"no extension of EXTNAME THIRD in: {fits}")):
        otswap.io.column_names(fits, extname="THIRD")

    ascii_file = tmp_path / "t.dat"
    ascii_file.write_text("### old\n# note\n###a,b\tc\n1,2,3\n### late\n")
    assert otswap.io.column_names(ascii_file, delimiter=",") == ["a", "b", "c"]
    assert otswap.io.read(ascii_file, ["c"], delimiter=",").values[0, 0] == 3.0
    ascii_file.write_text("% note\n###a b c\n1 2 3\n")
    assert otswap.io.column_names(ascii_file, comment="%") == ["a", "b", "c"]
    assert otswap.io.read(ascii_file, ["c", "a"], comment="%").values.tolist() == [[3.0, 1.0]]
    ascii_file.write_text("1 2 3\n")
    with pytest.raises(otswap.Error, match=re.escape(
            f"the ASCII file {ascii_file} has no line starting with ### before its first data row; that line "
            "names the columns")):
        otswap.io.column_names(ascii_file)
    with pytest.raises(otswap.Error, match="cannot open the input file"):
        otswap.io.column_names(tmp_path / "missing.dat")
    with pytest.raises(otswap.Error, match="delimiter"):
        otswap.io.column_names(ascii_file, delimiter=",,")


def test_write_catalogue_and_profile(tmp_path, table, lightcone):
    r = lightcone_result(table, lightcone, n_bins=2,
                         config=otswap.Config(n_realizations=2, seed=5, verbosity="silent"))
    c = otswap.real_space_lightcone(r, distances=table, bias=otswap.BiasTable([0.3, 0.6], [1.2, 1.6]),
                                    sigma=10.0, correction=otswap.CorrectionConfig(verbosity="silent"))
    path = tmp_path / "c.fits"
    otswap.io.write_real_space_catalog(path, c, groups=["id", "sky", "shift", "status"])
    t = otswap.io.read(path, ["tracRA", "tracDec", "tracRed", "shift", "rsdFactor"],
                       integer_columns=["id", "status"])
    np.testing.assert_allclose(t.values[:, :3], c.sky, rtol=1e-15)
    assert same_bytes(t.values[:, 3], c.shift) and same_bytes(t.values[:, 4], c.factor)
    assert np.array_equal(t.integers[:, 1], c.status)
    assert c.sigma == 10.0 and c.weight_by_realizations is False and c.axis is None
    otswap.io.write_real_space_catalog(path.with_suffix(".dat"), c)
    assert "## SIGMA = 10 /" in path.with_suffix(".dat").read_text()
    with pytest.raises(otswap.Error, match="unknown group"):
        otswap.io.write_real_space_catalog(path, c, groups=["positions"])

    profile = tmp_path / "mps.dat"
    otswap.io.write_mps_profile(profile, r.mps_profile)
    t = otswap.io.read(profile, ["redshift", "MPS"], integer_columns=["nTracers"])
    np.testing.assert_allclose(t.values[:, 1], r.mps_profile.mps, rtol=1e-8)
    assert np.array_equal(t.integers[:, 0], r.mps_profile.count)
    with pytest.raises(otswap.Error):
        otswap.io.write_mps_profile(profile, r)

    box = otswap.reconstruct_box(box_catalogue(),
                                 config=otswap.Config(n_realizations=2, seed=1, verbosity="silent"))
    b = otswap.real_space_box(box, axis=1, redshift=0.5, distances=table, bias=1.5, sigma=8.0,
                              correction=otswap.CorrectionConfig(verbosity="silent"))
    assert (b.axis, b.box_redshift, b.box_bias) == (1, 0.5, 1.5)
    otswap.io.write_real_space_catalog(tmp_path / "b.dat", b)
    text = (tmp_path / "b.dat").read_text()
    assert "## AXIS = 1 /" in text and "###   tracX   tracY   tracZ   nValidRec   nNeighbours" in text


# Result.ids: 0..n-1 without IDs, a new read-only copy on each access; the
# setter's conversion, checks and messages; None, empty and 0..n-1 store none.
def test_result_ids():
    r = otswap.reconstruct_box(box_catalogue(),
                               config=otswap.Config(n_realizations=2, seed=1, verbosity="silent"))
    n = r.n_objects
    ids = r.ids
    assert ids.dtype == np.int64 and np.array_equal(ids, np.arange(n)), "the reconstruction sets none"
    assert not ids.flags.writeable and r.ids is not ids
    with pytest.raises(ValueError):
        ids[0] = 5

    given = (np.arange(n, dtype=np.int64) - n // 2) * 3_000_000_000_000_000
    given[0], given[1] = np.iinfo(np.int64).min, np.iinfo(np.int64).max
    r.ids = given
    first = r.ids
    assert np.array_equal(first, given) and not first.flags.writeable
    given[2] = 77
    assert first[2] != 77 and r.ids[2] == first[2], "the setter stores a copy"

    r.ids = np.arange(n, dtype=float) + 10.0
    assert np.array_equal(r.ids, np.arange(n) + 10), "a float array of integers is accepted"
    with pytest.raises(otswap.Error, match=r"ids holds 0\.500000 at entry 0 \(from 0\); every entry must be a 64-bit integer"):
        r.ids = np.arange(n) + 0.5
    with pytest.raises(otswap.Error, match="ids must hold integers"):
        r.ids = ["a"] * n
    with pytest.raises(otswap.Error, match="ids must be one-dimensional"):
        r.ids = np.arange(n).reshape(1, n)
    with pytest.raises(otswap.Error,
                       match=f"^ids holds 3 entries for {n} objects; give one per object, or none$"):
        r.ids = [1, 2, 3]
    twice = np.arange(n) + 100
    twice[300], twice[200] = twice[10], twice[50]
    with pytest.raises(otswap.Error,
                       match="^ids holds 150 twice, at entries 50 and 200; each object needs its own ID$"):
        r.ids = twice
    assert np.array_equal(r.ids, np.arange(n) + 10), "a refused value leaves the IDs unchanged"

    for none in (None, [], np.arange(n), np.arange(n, dtype=np.int32)):
        r.ids = np.arange(n) + 10
        r.ids = none
        assert np.array_equal(r.ids, np.arange(n))
    r.ids = [n - 1 - i for i in range(n)]
    assert np.array_equal(r.ids, np.arange(n)[::-1]), "a permutation of 0..n-1 is kept"


# The id column: the IDs set, or the rows; among the default columns only
# when IDs are set; the real-space catalogue copies them, read-only.
def test_ids_in_files_and_catalogues(tmp_path, table):
    r = otswap.reconstruct_box(box_catalogue(),
                               config=otswap.Config(n_realizations=2, seed=1, verbosity="silent"))
    n = r.n_objects
    path = tmp_path / "d.dat"
    otswap.io.write_displacement_mean(path, r)
    default = path.read_text()
    assert "###   tracX" in default and " id\n" not in default, "no IDs: the 0.1.0 default"
    r.ids = np.arange(n)
    otswap.io.write_displacement_mean(path, r)
    assert path.read_text() == default, "0..n-1 stores no IDs: the same file"

    ids = -(np.arange(n, dtype=np.int64) * 7 + 2**53 + 1)
    r.ids = ids
    for suffix in (".dat", ".fits"):
        out = path.with_suffix(suffix)
        otswap.io.write_displacement_mean(out, r)
        assert np.array_equal(otswap.io.read(out, ["tracX"], integer_columns=["id"]).integers[:, 0], ids)
        otswap.io.write_displacement_complete(out, r)
        assert np.array_equal(otswap.io.read(out, ["tracX"], integer_columns=["id"]).integers[:, 0],
                              np.tile(ids, r.n_realizations))
    otswap.io.write_displacement_mean(path, r)
    assert "###   id   tracX" in path.read_text(), "with IDs, id first in the default"
    otswap.io.write_displacement_mean(path, r, groups=["displacement"])
    assert " id" not in path.read_text().split("###")[-1].splitlines()[0], "groups given, as given"

    c = otswap.real_space_box(r, axis=2, redshift=0.5, distances=table, bias=1.5, sigma=8.0,
                              correction=otswap.CorrectionConfig(verbosity="silent"))
    assert np.array_equal(c.ids, ids) and not c.ids.flags.writeable and c.ids is not c.ids
    with pytest.raises(AttributeError):
        c.ids = ids
    otswap.io.write_real_space_catalog(path, c)
    t = otswap.io.read(path, ["tracX"], integer_columns=["status", "id"])
    assert np.array_equal(t.integers[:, 1], ids), "with IDs, id first in the catalogue default"
    assert "###   id   tracX" in path.read_text()
    otswap.io.write_displacement_mean(path, r, groups=["displacement", "id"])
    assert "###   displX   displY   displZ   id\n" in path.read_text(), "id requested goes where it is given"
    r.ids = None
    c = otswap.real_space_box(r, axis=2, redshift=0.5, distances=table, bias=1.5, sigma=8.0,
                              correction=otswap.CorrectionConfig(verbosity="silent"))
    assert np.array_equal(c.ids, np.arange(n))
    otswap.io.write_real_space_catalog(path, c, groups=["id", "cartesian"])
    assert np.array_equal(otswap.io.read(path, ["tracX"], integer_columns=["id"]).integers[:, 0], np.arange(n))

    for writer, value in ((otswap.io.write_displacement_mean, r), (otswap.io.write_real_space_catalog, c)):
        with pytest.raises(otswap.Error, match="unknown group 'index'; the groups are id, "):
            writer(path, value, groups=["index"])


# Result.from_arrays(ids=, geometry="box"): the setter's conversion, checks and storage.
def test_from_arrays_ids():
    r = otswap.reconstruct_box(box_catalogue(),
                               config=otswap.Config(n_realizations=2, seed=1, verbosity="silent"))
    n = r.n_objects
    arrays = (r.displacement, r.valid, r.tracers)
    assert np.array_equal(otswap.Result.from_arrays(*arrays, geometry="box").ids, np.arange(n))
    assert np.array_equal(otswap.Result.from_arrays(*arrays, ids=None, geometry="box").ids, np.arange(n))
    ids = np.arange(n) * -5 - 1
    back = otswap.Result.from_arrays(*arrays, ids=ids.astype(float), config=otswap.Config(n_realizations=2, seed=3), geometry="box")
    assert np.array_equal(back.ids, ids) and back.config.seed == 3
    with pytest.raises(otswap.Error, match=f"^ids holds 2 entries for {n} objects; give one per object, or none$"):
        otswap.Result.from_arrays(*arrays, ids=[1, 2], geometry="box")
    with pytest.raises(otswap.Error, match="^ids holds -1 twice, at entries 0 and 4; each object needs its own ID$"):
        otswap.Result.from_arrays(*arrays, ids=np.r_[-1, 1, 2, 3, -1, np.arange(5, n)], geometry="box")


@needs_cpp
def test_writers_match_cpp(tmp_path, table, lightcone, sieve_mask):
    tracers_sky, randoms_sky = lightcone
    arrays = {"tracers_sky": to_radians(tracers_sky), "randoms_sky": to_radians(randoms_sky)}
    config = dict(n_realizations=2, convergence=1e-3, seed=5, cell_size=4.0)
    out = run_cpp(tmp_path, "lightcone", arrays, n_bins=3, **TABLE_ARGS, **config,
                  mask=sieve_mask, max_unobserved_pixels_crossed=1, write=1)
    result = otswap.reconstruct_lightcone(tracers_sky, randoms_sky, mask=otswap.Mask(sieve_mask),
                                          n_bins=3, distances=table, angle_unit="deg",
                                          config=otswap.Config(max_unobserved_pixels_crossed=1,
                                                               verbosity="silent", **config))
    otswap.io.write_displacement_mean(tmp_path / "py.displacements.dat", result)
    otswap.io.write_displacement_complete(tmp_path / "py.complete.fits", result)
    otswap.io.write_displacement_complete(tmp_path / "py.complete.dat", result)
    otswap.io.write_mps_profile(tmp_path / "py.mps.dat", result.mps_profile)
    for suffix in ("displacements.dat", "displacements.mps.dat", "displacements.distances.dat", "complete.fits",
                   "complete.dat", "complete.mps.dat", "complete.distances.dat", "mps.dat"):
        assert (tmp_path / f"py.{suffix}").read_bytes() == open(f"{out}.{suffix}", "rb").read(), suffix


# Result.from_arrays(geometry=): required, never inferred; the Cartesian lightcone form computes
# tracers_sky, and its lagrangian_sky and outsideDistanceCut survive a file without tables.
def test_from_arrays_geometry(table, lightcone, tmp_path):
    tracers_sky, randoms_sky = lightcone
    tracers = otswap.to_cartesian(tracers_sky, table, angle_unit="deg")
    randoms = otswap.to_cartesian(randoms_sky, table, angle_unit="deg")
    quiet = otswap.Config(n_realizations=2, seed=5, verbosity="silent")
    r = lightcone_result(table, lightcone, tracers=tracers, randoms=randoms, n_bins=2, config=quiet)
    arrays = (r.displacement, r.valid, r.tracers)
    with pytest.raises(TypeError):
        otswap.Result.from_arrays(*arrays)
    for kind in ("box", "lightcone_sky", "lightcone_cartesian", None, "Box"):
        if kind in ("box", "lightcone_sky", "lightcone_cartesian"):
            continue
        with pytest.raises((otswap.Error, TypeError)):
            otswap.Result.from_arrays(*arrays, geometry=kind)

    def same(a, b, sky=True):
        for name in ("mean_displacement", "valid_realizations", "lagrangian", "lagrangian_sky",
                     "lagrangian_distance", "valid", "displacement") + (("tracers_sky",) if sky else ()):
            assert same_bytes(getattr(a, name), getattr(b, name)), name
        assert a.geometry == b.geometry and a.angle_unit == b.angle_unit

    for degrees in ("deg", "rad"):
        rebuilt = otswap.Result.from_arrays(*arrays, geometry="lightcone_cartesian", angle_unit=degrees,
                                            distances=table, config=r.config)
        assert rebuilt.geometry == "lightcone_cartesian" and rebuilt.angle_unit == degrees
        if degrees == "deg":
            same(rebuilt, r)
    given = otswap.Result.from_arrays(*arrays, geometry="lightcone_cartesian", angle_unit="deg",
                                      distances=table, tracers_sky=r.tracers_sky, config=r.config)
    same(given, r, sky=False)
    assert np.allclose(given.tracers_sky, r.tracers_sky, rtol=1e-14, atol=0)

    bare = lightcone_result(table, lightcone, tracers=tracers, randoms=randoms, n_bins=2, config=quiet)
    without = otswap.Result.from_arrays(*arrays, geometry="lightcone_cartesian", angle_unit="deg")
    assert without.distances is None and np.isnan(without.tracers_sky[:, 2]).all()
    assert same_bytes(without.tracers_sky[:, :2], bare.tracers_sky[:, :2])
    assert without.lagrangian_sky.shape == (r.n_objects, 3)
    assert same_bytes(without.lagrangian_sky[:, :2], bare.lagrangian_sky[:, :2])

    with pytest.raises(otswap.Error, match="angle_unit"):
        otswap.Result.from_arrays(*arrays, geometry="lightcone_cartesian")
    with pytest.raises(otswap.Error, match="lightcone_sky"):
        otswap.Result.from_arrays(*arrays, geometry="lightcone_sky", angle_unit="deg", distances=table)
    with pytest.raises(otswap.Error, match="geometry"):
        otswap.Result.from_arrays(*arrays, geometry="lightcone")
    with pytest.raises(otswap.Error, match="describe a lightcone"):
        otswap.Result.from_arrays(*arrays, geometry="box", angle_unit="deg")
    cube = ((0, 0, 0), (1, 1, 1))
    for extra in (dict(outside_box=np.zeros(r.n_objects)), dict(periodic=True, box=cube), dict(box=cube)):
        for kind in ("lightcone_sky", "lightcone_cartesian"):
            with pytest.raises(otswap.Error, match="box result"):
                otswap.Result.from_arrays(*arrays, geometry=kind, angle_unit="deg", distances=table,
                                          tracers_sky=r.tracers_sky, **extra)

    path = tmp_path / "cart.dat"
    otswap.io.write_displacement_complete(path, without, lightcone_tables=False)
    back = otswap.io.read_displacement_complete(path, angle_unit="deg")
    assert back.geometry == "lightcone_cartesian" and same_bytes(back.lagrangian_sky[:, :2], without.lagrangian_sky[:, :2])
    assert "outsideDistanceCut" in path.read_text()
    again = tmp_path / "again.dat"
    otswap.io.write_displacement_complete(again, back, lightcone_tables=False)
    assert "outsideDistanceCut" in again.read_text()

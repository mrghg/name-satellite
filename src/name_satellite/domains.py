"""Domains and satellite sites: where NAME runs and which soundings it uses.

Where this sits (see docs/workflow.md)
--------------------------------------
Configuration only (no files read or written), used by step 1 (which soundings: ``Site``), step
2 (which soundings share releases: ``Site.release_cell``; release box: ``Site.footprint_km``),
step 3 (the NAME grids: ``Domain``) and step 6 (``processing`` looks the site up by the name in
``day.json``). The command-line SITE argument of ``prepare`` is a key of ``SITES``.

A ``Domain`` is the NAME output grid (where footprints are reported) and the dispersion domain
(where particles are followed; they stop when they leave it). A ``Site`` is a satellite selection
for one domain: the lat/lon box of soundings to use and, optionally, legacy binning.

Values are those of the legacy 2013 GOSAT-BRAZIL runs unless noted; each cites where it came from.
Add new domains and sites here rather than in scripts.
"""

from dataclasses import dataclass

from name_satellite.name_input import DispersionDomain, OutputGrid


@dataclass(frozen=True)
class Domain:
    """A NAME domain: output grid and dispersion domain (degrees; domain top in m agl)."""

    name: str
    grid: OutputGrid
    dispersion: DispersionDomain


@dataclass(frozen=True)
class Site:
    """A satellite selection within a domain.

    Attributes:
        name: site name as used in file names (legacy "GOSAT-BRAZIL").
        domain: the ``Domain`` its NAME runs use.
        lat_bounds, lon_bounds: soundings with lower <= value < upper are used (degrees).
        bin_size: (lat, lon) degrees for the legacy averaging ``observations.legacy_bin``, or
            None (default) for none. Legacy track only (X23).
        footprint_km: diameter of a sounding's ground footprint, for the release box.
        release_cell: which soundings share NAME releases (D20, ``release_groups``): "grid"
            (default) = soundings in the same NAME output grid cell; (dlat, dlon) = in the same
            cell of that size (degrees); None = every sounding has its own releases.
        release_group_seconds: members of a group are within this many seconds of its first
            sounding (default 60: times are whole minutes rounded down, X22).
        em27_code: for a ground-based EM27/SUN site, its code in the file names (``em27``);
            None for satellite sites.
        ground_based: the column starts at an instrument (on the ground, a roof or a hill),
            not at the Earth's surface. Its release layers then start at the instrument's
            measured pressure, unless that is below the model ground (D31;
            ``releases.release_surface_hpa``).
    """

    name: str
    domain: Domain
    lat_bounds: tuple
    lon_bounds: tuple
    bin_size: tuple | None = None
    footprint_km: float = 10.5
    release_cell: object = "grid"
    release_group_seconds: float = 60.0
    em27_code: str | None = None
    ground_based: bool = False


# South America: output grid of the 2019 mixing-ratio run (legacy input file
# BackRun_SOUTHAMERICA_GOSAT-BRAZIL_column_20130101.txt, "Horizontal Grids" HGrid1: 190 x 357 cells
# of 0.352 x 0.234 degrees, first cell centre -91.329, -60.981) and its dispersion domain (same
# file, "Domains", copied verbatim apart from the top): 4.0-5.4 degrees beyond the outer cell
# centres (W 5.0, E 5.35, S 4.0, N 5.23). Legacy top 19 km agl (``LEGACY.domain_top_m``).
SOUTHAMERICA = Domain(
    name="SOUTHAMERICA",
    grid=OutputGrid(nx=190, ny=357, dx=0.352, dy=0.234, x_min=-91.329, y_min=-60.981),
    # Top 20 km agl (legacy 19 km): the 16 modelled GOSAT levels then lie wholly inside (D21).
    dispersion=DispersionDomain(
        x_min=-96.329, x_max=-19.449, y_min=-64.981, y_max=27.557, z_max_m_agl=20000.0
    ),
)

# GOSAT over Brazil: lat/lon box from the 2013 legacy observation file's "bins" attribute.
# Legacy averaged the soundings in bins of the NAME grid's spacing (0.234 x 0.352, anchored at
# this box's corner); new runs keep every sounding and let soundings in the same grid cell and
# minute share releases instead (D20).
GOSAT_BRAZIL = Site(
    name="GOSAT-BRAZIL",
    domain=SOUTHAMERICA,
    lat_bounds=(-35.753, 7.251),
    lon_bounds=(-75.984, -32.793),
    bin_size=None,
)

# Europe: the ACRG EUROPE output grid of the legacy site runs (NAME_scripts
# inputs/DomainDefn/EUROPE.txt: 391 x 293 cells of 0.352 x 0.234 degrees, first cell centre
# -97.9, 10.729), as in the group's EUROPE footprint files. Dispersion domain: the grid's outer
# edges (half a cell beyond the outer centres), as the legacy satellite script computes it when
# none is given (NAME_scripts satellite/BackRuns_satellite.scr); top 20 km agl as SOUTHAMERICA.
EUROPE = Domain(
    name="EUROPE",
    grid=OutputGrid(nx=391, ny=293, dx=0.352, dy=0.234, x_min=-97.9, y_min=10.729),
    dispersion=DispersionDomain(
        x_min=-98.076, x_max=39.556, y_min=10.612, y_max=79.174, z_max_m_agl=20000.0
    ),
)


def em27_site(code, lat, lon):
    """An EM27/SUN site (D31): soundings within 0.01 degrees of the instrument, released from a
    1 km box (legacy TCCON ``coord_bin`` 0.01 degrees), in the EUROPE domain. Hourly soundings
    never share releases (they are an hour apart; release_group_seconds 60)."""
    return Site(
        name=f"EM27-{code}",
        domain=EUROPE,
        lat_bounds=(lat - 0.01, lat + 0.01),
        lon_bounds=(lon - 0.01, lon + 0.01),
        footprint_km=1.0,
        em27_code=code,
        ground_based=True,
    )


# UK EM27/SUN network (NCEO / University of Leicester; files under em27.EM27_ROOT). Positions
# from the files (latitude, longitude; the same in every file of a site, checked 1 Dec 2026).
EM27_SITES = tuple(
    em27_site(code, lat, lon)
    for code, lat, lon in (
        ("BEL", 54.585, -5.939),
        ("BIR", 52.452, -1.933),
        ("CAR", 51.486, -3.183),
        ("GUE", 49.457, -2.540),
        ("HAR", 51.572, -1.315),
        ("LEI", 52.656, -1.130),
        ("NEW", 54.977, -1.607),
        ("UCL", 51.522, -0.135),
        ("WEY", 52.951, 1.123),
        ("YOR", 53.948, -1.046),
    )
)

# The whole globe, for the future method's GATES training runs (``future.training``), whose
# particles have no side boundaries: only the top (20 km agl, D21) is used there. The met-only
# surface-pressure run uses these bounds (NAME wants a bounded domain under 360 degrees wide). The
# grid is the future method's 0.1 degree one.
GLOBAL = Domain(
    name="GLOBAL",
    grid=OutputGrid(nx=3600, ny=1800, dx=0.1, dy=0.1, x_min=-179.95, y_min=-89.95),
    dispersion=DispersionDomain(
        x_min=-179.9999, x_max=179.9999, y_min=-90.0, y_max=90.0, z_max_m_agl=20000.0
    ),
)
GATES_TRAINING = Site(
    name="GATES-TRAINING",
    domain=GLOBAL,
    lat_bounds=(-90.0, 90.0),
    lon_bounds=(-180.0, 180.0),
)

SITES = {site.name: site for site in (GOSAT_BRAZIL, *EM27_SITES, GATES_TRAINING)}

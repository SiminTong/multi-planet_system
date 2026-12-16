# Planetary Systems Atlas

An interactive atlas of every exoplanet host star in the
[NASA Exoplanet Archive Planetary Systems (PS) table](https://exoplanetarchive.ipac.caltech.edu/cgi-bin/TblView/nph-tblView?app=ExoTbls&config=PS).

For each system the page draws:

- **Planets to scale**: the star's limb and its planets in a row, all on one size scale.
- **Orbital architecture**: a top-down view of the orbits, drawn as ellipses from the semi-major axis and
  eccentricity with the star at the focus, and planet sizes to scale with each other. Planets move
  according to Kepler's equation.

The **Overview · sky map** button shows every host star on an all-sky Mollweide map (equatorial
coordinates), coloured by number of planets, discovery method, distance or number of stars, with summary
counts; click a star there to open its system.

A **Colours** menu in the top bar switches between the default colours and a colour-blind-safe scheme
(Paul Tol's "bright" palette, with ordered cividis-like scales on the sky map, and tilted orbits marked by
line width and an angle label as well as colour). The choice is remembered in the browser.

For multi-star hosts the star panel lists projected separations of stellar companions from the
Washington Double Star Catalog (WDS, VizieR `B/wds/wds`, queried on a VizieR mirror while CDS Strasbourg is
offline): the WDS system nearest the host within 20″ is matched and all its pairs out to 120″ are shown
(last measured angle × distance). Close spectroscopic/eclipsing binaries and companions further than 2′
away (e.g. Proxima Cen ↔ α Cen AB) are not covered.

Click the star, a planet or an orbit to see its parameters. In the sidebar, hosts are labelled
"binary", "triple" or "quadruple" from the number of stars in the system (`sy_snum`, which includes wide
companions), "e ≥ 0.1" if any of their planets has an eccentricity of at least 0.1, and "inclined" if a planet's
orbit is clearly inclined relative to all the others (see below); each can be filtered. Systems whose
first planet was added to the archive in the last 183 days are labelled "new" (from each planet's earliest
`releasedate`), and the list can be sorted by when systems were added. Search by host-star name, and link to a
system with `#<host name>`, for example `#TRAPPIST-1`.

## Automatic updates

`.github/workflows/update.yml` runs every Monday (and when you press **Run workflow** in the Actions tab).
It:

1. queries the archive's TAP service (`select … from ps`) with `scripts/build_systems.py`;
2. rebuilds `site/systems.json` and commits it if the data changed;
3. deploys `site/` to GitHub Pages.

The script stops without overwriting the data if the download fails or returns under 80% as many systems
as the current file.

## Setup

1. Push this folder to a new GitHub repository (branch `main`).
2. In the repository, go to **Settings → Pages → Build and deployment → Source** and choose **GitHub Actions**.
3. Go to **Actions → Update data and deploy → Run workflow** to run it the first time.

## How values are chosen

- Each planet uses its archive default parameter set (`default_flag = 1`).
- A missing value is filled from the most recent other solution for the same planet or star. The page
  tags these "alt. solution".
- A missing semi-major axis comes from the period and stellar mass (Kepler's third law). A missing radius
  or mass comes from the Chen & Kipping (2017) mass–radius relation. Both are tagged on the page.
- A missing eccentricity is drawn as a circular, dashed orbit.
- Positions on the orbit are computed for the date shown (default: now) with Kepler's equation, from one
  ephemeris per planet: transit mid-time (`pl_tranmid`) or time of periastron (`pl_orbtper`) together with
  the period of the same solution. The argument of periastron (`pl_orblper`, read in the radial-velocity
  convention, i.e. conjunction at true anomaly 90° − ω) orients the orbit so that Earth is straight down.
  Planets with no usable ephemeris, or with an eccentric orbit and no ω, are drawn faded at an arbitrary
  position. Ephemerides are linear, so transit-timing variations and period uncertainty grow with time;
  the planet panel shows the propagated timing uncertainty for the date shown.
- All orbits are drawn in one plane. The table gives each orbit's inclination to the line of sight
  (`pl_orbincl`) but not the longitude of the ascending node, so mutual inclinations are unknown; they are
  at least |i₁ − i₂|. An orbit is coloured (pink ≥ 5°, red ≥ 15°) when its inclination differs from every
  other planet's in the system by at least 5° and by more than 2σ. Only inclinations quoted with an
  uncertainty are used, since values without one are often fixed or assumed.

To rebuild the data locally from a downloaded CSV:

```bash
pip install pandas numpy
python scripts/build_systems.py --csv PS_table.csv
python -m http.server -d site   # then open http://localhost:8000
```

Data: NASA Exoplanet Archive, operated by Caltech under contract with NASA.

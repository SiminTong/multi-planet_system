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

Click the star, a planet or an orbit to see its parameters. In the sidebar, hosts are labelled
"binary", "triple" or "quadruple" from the number of stars in the system (`sy_snum`, which includes wide
companions), and "e ≥ 0.1" if any of their planets has an eccentricity of at least 0.1; both can be filtered. Search by host-star name, and link to a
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
- A missing eccentricity is drawn as a circular, dashed orbit. Orbit orientation (ω) and starting phases
  are not in the table and are set arbitrarily.

To rebuild the data locally from a downloaded CSV:

```bash
pip install pandas numpy
python scripts/build_systems.py --csv PS_table.csv
python -m http.server -d site   # then open http://localhost:8000
```

Data: NASA Exoplanet Archive, operated by Caltech under contract with NASA.

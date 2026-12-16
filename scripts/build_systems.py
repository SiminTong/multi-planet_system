#!/usr/bin/env python3
"""Build site/systems.json for the Planetary Systems Atlas.

Downloads the NASA Exoplanet Archive Planetary Systems (PS) table through its
TAP service, keeps every host with at least one planet, and writes one record per
system for the web page.

Usage:
    python scripts/build_systems.py                 # query the archive (TAP)
    python scripts/build_systems.py --csv file.csv  # use a downloaded PS table

Rules (same as the first version of the page):
  * Each planet uses its default parameter set (default_flag = 1).
  * A value missing there is filled from the most recent other solution for the
    same planet (planetary values) or host (stellar values); flagged "other".
  * Missing semi-major axis: Kepler's third law from period and stellar mass
    ("kepler"; "kepler_m1" if stellar mass is missing and 1 Msun is assumed).
  * Missing radius or mass: Chen & Kipping (2017) mean mass-radius relation
    ("mr"). Mass is not estimated from radius for R above the giant break.
  * Missing eccentricity is left missing; the page draws such orbits as circles.
  * "added": the earliest release date of any of a planet's rows, i.e. when it first appeared in
    the archive; a system's is that of its first planet.
  * Orbital phase: one ephemeris per planet, taken from a single solution so that
    the reference time and the period belong together. Preference: the default
    row's transit mid-time (pl_tranmid), else the most recent row with a transit
    mid-time and period, else the default row's time of periastron (pl_orbtper),
    else the most recent row with one. The argument of periastron (pl_orblper)
    and eccentricity of that same row are kept with it when given.
"""
import argparse, io, json, re, sys, time, urllib.parse, urllib.request
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
COLS = ("pl_name,hostname,default_flag,sy_snum,sy_pnum,discoverymethod,disc_year,disc_facility,soltype,"
        "pl_controv_flag,pl_refname,pl_orbper,pl_orbpererr1,pl_orbpererr2,pl_orbsmax,pl_orbsmaxerr1,"
        "pl_orbsmaxerr2,pl_rade,pl_radeerr1,pl_radeerr2,pl_bmasse,pl_bmasseerr1,pl_bmasseerr2,pl_bmassprov,"
        "pl_orbeccen,pl_orbeccenerr1,pl_orbeccenerr2,pl_insol,pl_insolerr1,pl_insolerr2,pl_eqt,pl_eqterr1,"
        "pl_eqterr2,pl_tranmid,pl_tranmiderr1,pl_tranmiderr2,pl_orbtper,pl_orbtpererr1,pl_orbtpererr2,"
        "pl_orblper,pl_orblpererr1,pl_orblpererr2,pl_orbincl,pl_orbinclerr1,pl_orbinclerr2,ttv_flag,st_refname,st_spectype,st_teff,st_tefferr1,st_tefferr2,st_rad,st_raderr1,"
        "st_raderr2,st_mass,st_masserr1,st_masserr2,st_met,st_meterr1,st_meterr2,st_metratio,st_logg,"
        "st_loggerr1,st_loggerr2,sy_refname,rastr,ra,decstr,dec,sy_dist,sy_disterr1,sy_disterr2,sy_vmag,"
        "sy_kmag,sy_gaiamag,rowupdate,pl_pubdate,releasedate")
PLF = ["pl_orbper", "pl_orbsmax", "pl_rade", "pl_bmasse", "pl_orbeccen", "pl_orblper", "pl_orbincl", "pl_insol", "pl_eqt"]
STF = ["st_teff", "st_rad", "st_mass", "st_met", "st_logg"]
SYS = ["sy_dist", "sy_disterr1", "sy_disterr2", "sy_vmag", "sy_kmag", "sy_gaiamag", "ra", "dec",
       "rastr", "decstr", "st_metratio", "st_refname", "sy_refname"]


def fetch_tap(retries=4):
    q = f"select {COLS} from ps"
    url = TAP + "?" + urllib.parse.urlencode({"query": q, "format": "csv"})
    for i in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "multiplanet-atlas/1.0 (GitHub Actions)"})
            with urllib.request.urlopen(req, timeout=600) as r:
                raw = r.read()
            return pd.read_csv(io.BytesIO(raw), low_memory=False)
        except Exception as e:  # network hiccup: wait and retry
            print(f"TAP attempt {i + 1} failed: {e}", file=sys.stderr)
            time.sleep(30 * (i + 1))
    raise SystemExit("Could not download the PS table from the archive.")


# Chen & Kipping (2017) mean relation, R and M in Earth units
R1 = 2.04 ** 0.279
R2 = R1 * (132 / 2.04) ** 0.589

def m2r(M):
    if M < 2.04: return M ** 0.279
    if M < 132: return R1 * (M / 2.04) ** 0.589
    return R2 * (M / 132) ** -0.044

def r2m(R):
    if R < R1: return R ** (1 / 0.279)
    if R < R2: return 2.04 * (R / R1) ** (1 / 0.589)
    return np.nan  # degenerate for giants


def ref(s):
    if not isinstance(s, str): return None
    m = re.search(r"href=(\S+?)\s.*?>(.*?)</a>", s)
    return [m.group(2).strip(), m.group(1)] if m else [re.sub("<.*?>", "", s).strip(), None]

def v(x, nd=5):
    if x is None or pd.isna(x): return None
    return float(f"{float(x):.{nd}g}")

def ve(r, c, nd=5):
    a = v(r.get(c), nd)
    if a is None: return None
    return [a, v(r.get(c + "err1"), 3), v(r.get(c + "err2"), 3)]

def txt(x):
    return x if isinstance(x, str) and x.strip() else None


def build(df):
    df = df[df.hostname.notna() & df.pl_name.notna()].copy()
    d = df[df.default_flag == 1]
    cnt = d.groupby("hostname").pl_name.nunique()
    hosts = cnt[cnt >= 1].index
    D = d[d.hostname.isin(hosts)].drop_duplicates("pl_name").set_index("pl_name").copy()
    allp = df[df.hostname.isin(hosts)].copy()
    allp["_pub"] = pd.to_datetime(allp.pl_pubdate, errors="coerce")
    allp = allp.sort_values("_pub", ascending=False)
    src = {}

    for c in PLF:
        fill = allp.dropna(subset=[c]).groupby("pl_name").first()
        for n in D.index[D[c].isna()]:
            if n in fill.index:
                for k in (c, c + "err1", c + "err2"):
                    D.loc[n, k] = fill.loc[n, k]
                if c == "pl_bmasse": D.loc[n, "pl_bmassprov"] = fill.loc[n, "pl_bmassprov"]
                src[(n, c)] = "other"
    for c in STF + ["st_spectype"]:
        fill = allp.dropna(subset=[c]).groupby("hostname").first()
        for n in D.index[D[c].isna()]:
            h = D.loc[n, "hostname"]
            if h in fill.index:
                D.loc[n, c] = fill.loc[h, c]
                for k in (c + "err1", c + "err2"):
                    if k in D.columns: D.loc[n, k] = fill.loc[h, k]
                src[(n, c)] = "other"
    # one set of stellar/system values per host
    for c in STF + [s + e for s in STF for e in ("err1", "err2")] + ["st_spectype"] + SYS:
        if c in D.columns:
            D[c] = D.groupby("hostname")[c].transform(lambda s: s.dropna().iloc[0] if s.notna().any() else np.nan)

    for n in D.index[D.pl_orbsmax.isna()]:
        P, M = D.loc[n, "pl_orbper"], D.loc[n, "st_mass"]
        if pd.notna(P):
            D.loc[n, "pl_orbsmax"] = ((M if pd.notna(M) else 1.0) * (P / 365.25) ** 2) ** (1 / 3)
            src[(n, "pl_orbsmax")] = "kepler" if pd.notna(M) else "kepler_m1"
    for n in D.index:
        R, M = D.loc[n, "pl_rade"], D.loc[n, "pl_bmasse"]
        if pd.isna(R) and pd.notna(M):
            D.loc[n, "pl_rade"] = m2r(M); src[(n, "pl_rade")] = "mr"
        elif pd.isna(M) and pd.notna(R) and pd.notna(r2m(R)):
            D.loc[n, "pl_bmasse"] = r2m(R); src[(n, "pl_bmasse")] = "mr"

    # ---- ephemerides (reference time + period from one solution) ----
    eph = {}
    rows = allp.copy()
    rows["_def"] = rows.default_flag == 1
    rows = rows.sort_values(["_def", "_pub"], ascending=[False, False])  # default row first, then newest
    for kind, col in (("tran", "pl_tranmid"), ("peri", "pl_orbtper")):
        ok = rows[rows[col].notna() & rows.pl_orbper.notna() & (rows.pl_orbper > 0)]
        for n, r in ok.groupby("pl_name").first().iterrows():
            if n in eph or n not in D.index: continue
            eph[n] = dict(kind=kind, t0=round(float(r[col]), 6),
                          t0e=v(np.nanmax([abs(r.get(col + "err1", np.nan)), abs(r.get(col + "err2", np.nan))]), 3)
                              if pd.notna(r.get(col + "err1")) or pd.notna(r.get(col + "err2")) else None,
                          p=float(f"{float(r.pl_orbper):.10g}"),
                          pe=v(np.nanmax([abs(r.get("pl_orbpererr1", np.nan)), abs(r.get("pl_orbpererr2", np.nan))]), 3)
                              if pd.notna(r.get("pl_orbpererr1")) or pd.notna(r.get("pl_orbpererr2")) else None,
                          w=v(r.pl_orblper, 5), e=v(r.pl_orbeccen, 4),
                          src="default" if r._def else "other",
                          ref=None if r._def else ref(r.pl_refname))

    # first date each planet appeared in the archive (earliest release date of any of its rows)
    rel = pd.to_datetime(allp.releasedate, errors="coerce")
    first = rel.groupby(allp.pl_name).min()

    systems = []
    for h, g in D.reset_index().groupby("hostname"):
        r0 = g.iloc[0]
        star = dict(name=h, teff=ve(r0, "st_teff"), rad=ve(r0, "st_rad"), mass=ve(r0, "st_mass"),
                    met=ve(r0, "st_met"), metratio=txt(r0.st_metratio), logg=ve(r0, "st_logg"),
                    spt=txt(r0.st_spectype), dist=ve(r0, "sy_dist"), vmag=v(r0.sy_vmag), kmag=v(r0.sy_kmag),
                    gmag=v(r0.sy_gaiamag), ra=txt(r0.rastr), dec=txt(r0.decstr),
                    radeg=v(r0.ra, 8), decdeg=v(r0.dec, 8),
                    snum=int(r0.sy_snum) if pd.notna(r0.sy_snum) else None,
                    pnum=int(r0.sy_pnum) if pd.notna(r0.sy_pnum) else None,
                    ref=ref(r0.st_refname), sysref=ref(r0.sy_refname),
                    est=[c for c in STF if (r0.pl_name, c) in src])
        pls = []
        for _, r in g.iterrows():
            n = r.pl_name
            pls.append(dict(
                name=n, per=ve(r, "pl_orbper"), a=ve(r, "pl_orbsmax"), r=ve(r, "pl_rade"), m=ve(r, "pl_bmasse"),
                mprov=txt(r.pl_bmassprov), e=ve(r, "pl_orbeccen"), insol=ve(r, "pl_insol"), eqt=ve(r, "pl_eqt"),
                method=txt(r.discoverymethod), year=int(r.disc_year) if pd.notna(r.disc_year) else None,
                fac=txt(r.disc_facility), sol=txt(r.soltype),
                ttv=int(r.ttv_flag) if pd.notna(r.ttv_flag) else 0,
                controv=int(r.pl_controv_flag) if pd.notna(r.pl_controv_flag) else 0,
                w=ve(r, "pl_orblper"), inc=ve(r, "pl_orbincl"), eph=eph.get(n),
                added=first[n].strftime("%Y-%m-%d") if n in first.index and pd.notna(first[n]) else None,
                ref=ref(r.pl_refname), upd=txt(str(r.rowupdate)) if pd.notna(r.rowupdate) else None,
                src={c.replace("pl_", ""): src[(n, c)] for c in PLF if (n, c) in src}))
        pls.sort(key=lambda p: p["a"][0] if p["a"] else 1e9)
        ad = [p["added"] for p in pls if p["added"]]
        star["added"] = min(ad) if ad else None
        systems.append(dict(star=star, planets=pls))
    return systems, len(df)


def add_companions(systems, old):
    """Projected separations of stellar companions for multi-star hosts, from the
    Washington Double Star Catalog (WDS, VizieR B/wds/wds). For each host with
    sy_snum >= 2, the nearest WDS system within 20 arcsec of the host is taken and
    all its listed pairs within 120 arcsec are kept (a pair is filed at its primary's position): last measured separation (arcsec), position angle,
    epoch, and projected separation in AU (= arcsec x distance in pc).
    If the query fails, the previous file's values are kept."""
    prev = {}
    if isinstance(old, dict):
        for s_ in old.get("systems", []):
            if s_["star"].get("comp") is not None:
                prev[s_["star"]["name"]] = s_["star"]["comp"]
    targets = [s_ for s_ in systems if (s_["star"].get("snum") or 1) >= 2
               and s_["star"].get("radeg") is not None and s_["star"].get("decdeg") is not None]
    # CDS Strasbourg has been offline since Nov 2026 (security incident); its official
    # mirrors serve the same catalogues. Try them in turn.
    servers = ["vizier.cfa.harvard.edu", "vizier.idia.ac.za", "vizier.nao.ac.jp", "vizier.cds.unistra.fr"]
    tab = None
    try:
        from astroquery.vizier import Vizier
        from astropy.coordinates import SkyCoord
        import astropy.units as u
        coords = SkyCoord(ra=[float(t["star"]["radeg"]) for t in targets] * u.deg,
                          dec=[float(t["star"]["decdeg"]) for t in targets] * u.deg)
    except Exception as e:
        print(f"astroquery unavailable ({e})", file=sys.stderr); servers = []
    for srv in servers:
        try:
            viz = Vizier(columns=["**", "+_r"], row_limit=-1, timeout=300, vizier_server=srv)
            res = viz.query_region(coords, radius=120 * u.arcsec, catalog="B/wds/wds")
            tab = res[0].to_pandas() if len(res) else pd.DataFrame()
            print(f"WDS from {srv}: {len(tab)} rows; columns: {list(tab.columns)}")
            break
        except Exception as e:
            print(f"WDS query on {srv} failed: {e}", file=sys.stderr)
    if tab is None:
        print("WDS unavailable; keeping previous companions", file=sys.stderr)
        for t in targets:
            if t["star"]["name"] in prev: t["star"]["comp"] = prev[t["star"]["name"]]
        return
    for c in tab.columns:
        if tab[c].dtype == object:
            tab[c] = tab[c].map(lambda x: x.decode() if isinstance(x, bytes) else x)
    col = lambda *names: next((c for c in names if c in tab.columns), None)
    cq, cr, cid, ccomp = col("_q"), col("_r"), col("WDS"), col("Comp")
    csep, cpa, cyr, cdisc = col("sep2", "sep"), col("pa2", "pa"), col("Obs2", "obs2"), col("Disc")
    if tab.empty or cq is None or csep is None:
        print("WDS result lacks expected columns; no companions added", file=sys.stderr)
        return
    n = 0
    for qi, t in enumerate(targets, start=1):
        rows = tab[tab[cq] == qi]
        if rows.empty:
            t["star"]["comp"] = []
            continue
        near = rows[rows[cr] <= 20] if cr else rows
        if near.empty:
            t["star"]["comp"] = []
            continue
        best = near.sort_values(cr).iloc[0][cid] if cr else near.iloc[0][cid]
        sysrows = rows[rows[cid] == best]
        dist = (t["star"].get("dist") or [None])[0]
        comps = []
        for _, r in sysrows.iterrows():
            sep = r[csep]
            if pd.isna(sep): continue
            comps.append(dict(pair=(str(r[ccomp]).strip() if ccomp and pd.notna(r[ccomp]) and str(r[ccomp]).strip() else "AB"),
                              sep=v(sep, 4), pa=v(r[cpa], 3) if cpa else None,
                              yr=int(r[cyr]) if cyr and pd.notna(r[cyr]) else None,
                              au=v(sep * dist, 3) if dist else None,
                              disc=str(r[cdisc]).strip() if cdisc and pd.notna(r[cdisc]) else None))
        comps.sort(key=lambda c: c["sep"])
        t["star"]["comp"] = comps
        t["star"]["wds"] = str(best).strip()
        n += bool(comps)
    print(f"WDS: separations for {n} of {len(targets)} multi-star hosts")


# ---------------------------------------------------------------------------
# Close (spectroscopic / astrometric / eclipsing) companions with orbital periods
# ---------------------------------------------------------------------------
def _m2_min(f, m1):
    """Minimum companion mass (sin i = 1) from the mass function f and primary mass m1 (Msun)."""
    if not (f and f > 0 and m1 and m1 > 0): return None
    lo, hi = 0.0, 100.0
    for _ in range(80):
        mid = (lo + hi) / 2
        if mid ** 3 / (m1 + mid) ** 2 < f: lo = mid
        else: hi = mid
    return (lo + hi) / 2


def _orbit(src, kind, P, e, K1, K2, m1, planets):
    """One close-companion record: period, eccentricity and semi-major axis of the relative
    orbit from Kepler's third law, a = (M_tot P^2)^(1/3) [AU, Msun, yr]. M_tot uses the
    host mass plus the companion mass from K2/K1 (double-lined), its minimum from the
    mass function (single-lined), or the host mass alone (companion mass unknown)."""
    if P is None or not np.isfinite(P) or P <= 0: return None
    e = float(e) if e is not None and np.isfinite(e) else None
    m2, how = None, "host mass only"
    if m1:
        if K1 and K2 and np.isfinite(K1) and np.isfinite(K2) and K2 > 0:
            m2, how = m1 * K1 / K2, "mass ratio K1/K2"
        elif K1 and np.isfinite(K1) and K1 > 0:
            f = 1.0361e-7 * (1 - (e or 0) ** 2) ** 1.5 * K1 ** 3 * P
            m2, how = _m2_min(f, m1), "minimum companion mass"
    mt = (m1 or 1.0) + (m2 or 0)
    a = (mt * (P / 365.25) ** 2) ** (1 / 3)
    pl = next((q["name"] for q in planets if q.get("per") and q["per"][0] and abs(q["per"][0] / P - 1) < 0.05), None)
    return dict(src=src, kind=kind, P=v(P, 5), e=v(e, 3) if e is not None else None,
                K1=v(K1, 4) if K1 and np.isfinite(K1) else None,
                m2=v(m2, 3) if m2 else None, m2how=how if m2 else None,
                a=v(a, 3), aHow=how if m1 else "1 Msun assumed", planet=pl)


def add_close_binaries(systems, old):
    """Gaia DR3 two-body orbits (gaiadr3.nss_two_body_orbit, ESA archive) and SB9
    (VizieR B/sb9, on a mirror) for every host. Hosts are matched to Gaia DR3 by
    position (within 3 arcsec at J2000 or J2016, from a 10 arcsec cone) and
    G magnitude (|dG| < 0.5 when the archive gives one); to SB9 within 10 arcsec.
    Keeps the previous file's values for a source that cannot be reached."""
    prev = {}
    if isinstance(old, dict):
        for s_ in old.get("systems", []):
            if s_["star"].get("close") is not None:
                prev[s_["star"]["name"]] = s_["star"]["close"]
    T = [s_ for s_ in systems if s_["star"].get("radeg") is not None and s_["star"].get("decdeg") is not None]
    got = {s_["star"]["name"]: [] for s_ in T}
    ok_gaia = ok_sb9 = False

    # ---- Gaia DR3 ----
    try:
        from astropy.table import Table
        from astroquery.gaia import Gaia
        import tempfile
        Gaia.ROW_LIMIT = -1
        up = Table(dict(hid=np.arange(len(T), dtype=np.int32),
                        hra=np.array([float(t["star"]["radeg"]) for t in T]),
                        hdec=np.array([float(t["star"]["decdeg"]) for t in T]),
                        hg=np.array([float(t["star"]["gmag"]) if t["star"].get("gmag") is not None else -99.0 for t in T])))
        q = ("SELECT h.hid, s.source_id, s.ra, s.dec, s.pmra, s.pmdec, s.phot_g_mean_mag, s.non_single_star "
             "FROM tap_upload.hosts AS h JOIN gaiadr3.gaia_source AS s ON 1=CONTAINS(POINT('ICRS', s.ra, s.dec), "
             "CIRCLE('ICRS', h.hra, h.hdec, 0.0027778))")
        parts = []
        for b in range(0, len(up), 1000):
            vot = tempfile.NamedTemporaryFile(suffix=".xml", delete=False).name
            up[b:b + 1000].write(vot, format="votable", overwrite=True)
            parts.append(Gaia.launch_job_async(q, upload_resource=vot, upload_table_name="hosts").get_results().to_pandas())
            print(f"Gaia batch {b // 1000 + 1}: {len(parts[-1])} rows")
        cand = pd.concat(parts, ignore_index=True)
        print("Gaia candidates:", len(cand))
        cand = cand.rename(columns={"hid": "q"}).merge(
            up.to_pandas().rename(columns={"hid": "q", "hra": "ra_t", "hdec": "dec_t"}), on="q")
        cand = cand[(cand.hg < -50) | ((cand.phot_g_mean_mag - cand.hg).abs() < 0.5)]
        cosd = np.cos(np.radians(cand.dec))
        pmra, pmde = cand.pmra.fillna(0), cand.pmdec.fillna(0)
        r16 = np.hypot((cand.ra - cand.ra_t) * cosd, cand.dec - cand.dec_t) * 3600
        r00 = np.hypot((cand.ra - pmra * 16 / 3.6e6 / cosd - cand.ra_t) * cosd,
                       cand.dec - pmde * 16 / 3.6e6 - cand.dec_t) * 3600
        cand["r"] = np.minimum(r16, r00)
        cand = cand[cand.r < 3].sort_values(["q", "r"]).drop_duplicates("q")
        ids = cand[cand.non_single_star > 0].source_id.astype("int64").tolist()
        print("Gaia matches:", len(cand), "flagged non-single:", len(ids))
        orb = pd.DataFrame()
        if ids:
            orb = Gaia.launch_job_async("SELECT * FROM gaiadr3.nss_two_body_orbit WHERE source_id IN (" +
                                        ",".join(map(str, ids)) + ")").get_results().to_pandas()
        print("Gaia NSS orbits:", len(orb), list(orb.columns)[:40])
        for c in orb.columns:
            if orb[c].dtype == object: orb[c] = orb[c].map(lambda x: x.decode() if isinstance(x, bytes) else x)
        q2sid = dict(zip(cand.q, cand.source_id.astype("int64")))
        for qi, t in enumerate(T):
            sid = q2sid.get(qi)
            if sid is None: continue
            t["star"]["gaia"] = str(sid)
            for _, r in orb[orb.source_id == sid].iterrows():
                kind = str(r.get("nss_solution_type", "")).strip()
                fl = lambda x: float(x) if x is not None and pd.notna(x) else None
                rec = _orbit("Gaia DR3", kind, fl(r.get("period")), fl(r.get("eccentricity")),
                             fl(r.get("semi_amplitude_primary")), fl(r.get("semi_amplitude_secondary")),
                             (t["star"].get("mass") or [None])[0], t["planets"])
                if rec: got[t["star"]["name"]].append(rec)
        ok_gaia = True
    except Exception as e:
        import traceback; traceback.print_exc(); print(f"Gaia DR3 query failed: {e}", file=sys.stderr)

    # ---- SB9 ----
    try:
        from astroquery.vizier import Vizier
        main = orbs = None
        for srv in ["vizier.cfa.harvard.edu", "vizier.idia.ac.za", "vizier.nao.ac.jp", "vizier.cds.unistra.fr"]:
            try:
                viz = Vizier(columns=["**"], row_limit=-1, timeout=300, vizier_server=srv)
                cats = viz.get_catalogs("B/sb9")
                names = [c.meta.get("name", "") for c in cats]
                print(f"SB9 from {srv}: tables {names}")
                for c in cats:
                    df = c.to_pandas()
                    if "Per" in df.columns: orbs = df
                    elif "RAJ2000" in df.columns or "_RA" in df.columns: main = df
                if main is not None and orbs is not None: break
            except Exception as e:
                print(f"SB9 on {srv} failed: {e}", file=sys.stderr)
        if main is None or orbs is None: raise RuntimeError("SB9 tables not found")
        print("SB9 main", len(main), list(main.columns), "orbits", len(orbs), list(orbs.columns))
        for df in (main, orbs):
            for c in df.columns:
                if df[c].dtype == object: df[c] = df[c].map(lambda x: x.decode() if isinstance(x, bytes) else x)
        from astropy.coordinates import SkyCoord
        import astropy.units as u
        rc = "RAJ2000" if "RAJ2000" in main.columns else "_RA"; dc = "DEJ2000" if "DEJ2000" in main.columns else "_DE"
        print("SB9 coord sample:", repr(main[rc].iloc[0]), repr(main[dc].iloc[0]))
        main = main[main[rc].notna() & main[dc].notna()].reset_index(drop=True)
        rnum, dnum = pd.to_numeric(main[rc], errors="coerce"), pd.to_numeric(main[dc], errors="coerce")
        if rnum.notna().all():
            sc = SkyCoord(rnum.values.astype(float) * u.deg, dnum.values.astype(float) * u.deg)
        else:
            sc = SkyCoord([f"{a} {b}" for a, b in zip(main[rc], main[dc])], unit=(u.hourangle, u.deg))
        hc = SkyCoord(np.array([float(t["star"]["radeg"]) for t in T]) * u.deg,
                      np.array([float(t["star"]["decdeg"]) for t in T]) * u.deg)
        idx, sep, _ = hc.match_to_catalog_sky(sc)
        col = lambda *n: next((c for c in n if c in orbs.columns), None)
        cP, ce, cK1, cK2 = col("Per"), col("e"), col("K1"), col("K2")
        n = 0
        for qi, t in enumerate(T):
            if sep[qi].arcsec > 10: continue
            seq = main.iloc[idx[qi]]["Seq"]
            rows = orbs[orbs.Seq == seq]
            if rows.empty: continue
            r = rows.iloc[-1]  # latest orbit for this system
            fl = lambda x: float(x) if x is not None and pd.notna(x) else None
            rec = _orbit("SB9", "SB2" if cK2 and pd.notna(r[cK2]) else "SB1", fl(r[cP]),
                         fl(r[ce]) if ce else None, fl(r[cK1]) if cK1 else None, fl(r[cK2]) if cK2 else None,
                         (t["star"].get("mass") or [None])[0], t["planets"])
            if rec:
                rec["sb9"] = int(seq); got[t["star"]["name"]].append(rec); n += 1
        print("SB9 matches with orbits:", n)
        ok_sb9 = True
    except Exception as e:
        import traceback; traceback.print_exc(); print(f"SB9 query failed: {e}", file=sys.stderr)

    for t in T:
        nm = t["star"]["name"]
        recs = got[nm]
        if not ok_gaia: recs += [r for r in prev.get(nm, []) if r.get("src") == "Gaia DR3"]
        if not ok_sb9: recs += [r for r in prev.get(nm, []) if r.get("src") == "SB9"]
        t["star"]["close"] = sorted(recs, key=lambda r: r["P"]) if (ok_gaia or ok_sb9 or nm in prev) else None
    multi = [t for t in T if (t["star"].get("snum") or 1) >= 2]
    stellar = lambda t: any(not r.get("planet") for r in (t["star"].get("close") or []))
    print(f"Close orbits: {sum(stellar(t) for t in T)} hosts with a non-planet orbit "
          f"({sum(stellar(t) for t in multi)} of {len(multi)} multi-star hosts; "
          f"{sum(stellar(t) for t in multi if not t['star'].get('comp'))} of those without a WDS pair)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", help="use a downloaded PS table instead of querying TAP")
    ap.add_argument("--out", default="site/systems.json")
    ap.add_argument("--no-wds", action="store_true", help="skip the WDS companion lookup")
    ap.add_argument("--min-fraction", type=float, default=0.8,
                    help="refuse to write if fewer systems than this fraction of the current file")
    a = ap.parse_args()

    df = pd.read_csv(a.csv, comment="#", low_memory=False) if a.csv else fetch_tap()
    systems, nrows = build(df)
    out = Path(a.out)
    old = json.loads(out.read_text()) if out.exists() else None
    if not a.no_wds:
        add_companions(systems, old)
        add_close_binaries(systems, old)
    nplan = sum(len(s["planets"]) for s in systems)
    print(f"{nrows} rows -> {len(systems)} systems, {nplan} planets")

    out = Path(a.out)
    if out.exists():
        old = json.loads(out.read_text())
        old_n = len(old["systems"] if isinstance(old, dict) else old)
        if len(systems) < a.min_fraction * old_n:
            raise SystemExit(f"Only {len(systems)} systems vs {old_n} before; not overwriting.")
        if isinstance(old, dict) and old.get("systems") == systems:
            print("No change in the data."); return
    payload = dict(updated=datetime.now(timezone.utc).strftime("%Y-%m-%d"),
                   source="NASA Exoplanet Archive, Planetary Systems (PS) table" + (" (TAP)" if not a.csv else " (CSV)"),
                   rows=nrows, systems=systems)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, separators=(",", ":"), allow_nan=False))
    print(f"Wrote {out} ({out.stat().st_size / 1e6:.2f} MB)")


if __name__ == "__main__":
    main()

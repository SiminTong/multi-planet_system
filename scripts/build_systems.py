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
    all its listed pairs are kept: last measured separation (arcsec), position angle,
    epoch, and projected separation in AU (= arcsec x distance in pc).
    If the query fails, the previous file's values are kept."""
    prev = {}
    if isinstance(old, dict):
        for s_ in old.get("systems", []):
            if s_["star"].get("comp") is not None:
                prev[s_["star"]["name"]] = s_["star"]["comp"]
    targets = [s_ for s_ in systems if (s_["star"].get("snum") or 1) >= 2
               and s_["star"].get("radeg") is not None and s_["star"].get("decdeg") is not None]
    try:
        import pyvo
        from astropy.table import Table
        svc = pyvo.dal.TAPService("https://tapvizier.cds.unistra.fr/TAPVizieR/tap")
        try:
            cols = svc.run_sync('SELECT TOP 1 * FROM "B/wds/wds"').to_table().colnames
            print("WDS columns:", cols)
        except Exception as e:
            print("WDS column probe failed:", e, file=sys.stderr); cols = []
        ra_c = next((c for c in ("RAJ2000", "_RAJ2000", "RAdeg", "ra") if c in cols), "RAJ2000")
        de_c = next((c for c in ("DEJ2000", "_DEJ2000", "DEdeg", "dec") if c in cols), "DEJ2000")
        up = Table(dict(q=list(range(1, len(targets) + 1)),
                        ra=[float(t["star"]["radeg"]) for t in targets],
                        dec=[float(t["star"]["decdeg"]) for t in targets]))
        q = (f'SELECT t.q AS "_q", w.*, DISTANCE(POINT(\'ICRS\', w."{ra_c}", w."{de_c}"), '
             f'POINT(\'ICRS\', t.ra, t.dec))*3600 AS "_r" '
             f'FROM "B/wds/wds" AS w JOIN TAP_UPLOAD.t AS t ON 1=CONTAINS('
             f'POINT(\'ICRS\', w."{ra_c}", w."{de_c}"), CIRCLE(\'ICRS\', t.ra, t.dec, 20.0/3600.0))')
        tab = svc.run_sync(q, uploads={"t": up}, maxrec=200000).to_table().to_pandas()
        print("WDS rows:", len(tab), "columns:", list(tab.columns))
    except Exception as e:
        print(f"WDS query failed ({e}); keeping previous companions", file=sys.stderr)
        for t in targets:
            if t["star"]["name"] in prev: t["star"]["comp"] = prev[t["star"]["name"]]
        return
    tab.columns = [c.decode() if isinstance(c, bytes) else c for c in tab.columns]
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
        best = rows.sort_values(cr).iloc[0][cid] if cr else rows.iloc[0][cid]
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

"""Construye nisleg_2022/index.html: un visualizador animado de la cadena de procesamiento (Nisleg 2022).

Lee los resultados de runs/ del repositorio airborne-survey-explorer (solo lectura) y escribe
nisleg_2022/index.html (autocontenido: datos e imágenes incrustados; abre con doble clic).

El repositorio airborne-survey-explorer se busca al lado de esta carpeta; para otra ubicación:
    set EXPLORER_REPO=D:/ruta/airborne-survey-explorer      (PowerShell: $env:EXPLORER_REPO = "...")

Uso:
    python build_viewer.py
    python build_viewer.py --flights 00427 00428

El mapa base se baja una vez de teselas públicas (Sentinel-2 cloudless 2016 de EOX, licencia CC BY 4.0)
y queda en cache/ (no va a git). Después funciona sin internet.
Atribución obligatoria: EOX IT Services GmbH, contains modified Copernicus Sentinel data 2016.
"""
import argparse, base64, io, json, math, os, sys, urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image
from scipy import ndimage

HERE = Path(__file__).resolve().parent
REPO = Path(os.environ.get("EXPLORER_REPO", HERE.parent / "airborne-survey-explorer"))
RUN = REPO / "runs/Nisleg_2022/test_001 - default line selection"
NAV = REPO / "data/raw/Mongolia_2022/Daten_Nisleg_2022/TestSurveyNav.csv"
OUT = HERE / "nisleg_2022" / "index.html"
Z = 12                                   # nivel de zoom de la rejilla de píxeles (1 px = ~26 m)
CELL = 2                                 # celda de los mapas de puntos de cada paso, en píxeles (~52 m)
FILL_CELL = 4                            # celda del mapa final rellenado (~100 m)
BBOX = (107.0, 47.2, 108.25, 48.1)    # lon0, lat0, lon1, lat1 del mapa base

STAGES = [  # columns for sensor 1 and 2 (None: shared), name, what it does, M2 step number
    (("Mag1C", "Mag2C"), "Compensated field (start)", "What each sensor measured after the aircraft compensation: still has the time of day and the Earth's field.", 0),
    (("Mag1_Diurnal", "Mag2_Diurnal"), "Diurnal correction", "The daily variation of the field, measured by a base station on the ground, is removed.", 3),
    (("Mag1_IGRF", "Mag2_IGRF"), "IGRF removal", "The main field of the Earth (IGRF model) is subtracted: what remains is the anomaly.", 4),
    (("Mag1_IGRF_head", "Mag2_IGRF_head"), "Heading correction", "The offset that depends on the flight direction is removed.", 5),
    (("Mag_IGRF_head", None), "Sensor average", "The two magnetometers are combined into one value.", 6),
    (("Mag_IGRF_head_level", None), "Tie-line levelling", "Each line is adjusted by a constant so that it agrees with the tie lines at the crossings.", 7),
    (("Mag_Final", None), "Micro-levelling", "The stripes parallel to the lines are removed. This is the final anomaly.", 8),
]


def merc(lon, lat):
    n = 2 ** Z * 256
    x = (np.asarray(lon) + 180) / 360 * n
    y = (1 - np.arcsinh(np.tan(np.radians(lat))) / math.pi) / 2 * n
    return x, y


def tile_range():
    x0, y1 = merc(BBOX[0], BBOX[1]); x1, y0 = merc(BBOX[2], BBOX[3])
    return int(x0 // 256), int(y0 // 256), int(x1 // 256), int(y1 // 256)


def get_tile(z, x, y):
    f = HERE / "cache" / f"s2_{z}_{x}_{y}.jpg"
    if not f.exists():
        f.parent.mkdir(exist_ok=True)
        req = urllib.request.Request(
            f"https://tiles.maps.eox.at/wmts/1.0.0/s2cloudless_3857/default/g/{z}/{y}/{x}.jpg",
            headers={"User-Agent": "survey-viewer"})
        f.write_bytes(urllib.request.urlopen(req, timeout=30).read())
    return Image.open(f).convert("RGB")


def basemap():
    """Mosaico satelital (Sentinel-2 cloudless 2016, EOX), algo oscurecido para que resalten los datos."""
    tx0, ty0, tx1, ty1 = tile_range()
    print(f"teselas {tx1 - tx0 + 1} x {ty1 - ty0 + 1}")
    img = Image.new("RGB", ((tx1 - tx0 + 1) * 256, (ty1 - ty0 + 1) * 256))
    for ty in range(ty0, ty1 + 1):
        for tx in range(tx0, tx1 + 1):
            img.paste(get_tile(Z, tx, ty), ((tx - tx0) * 256, (ty - ty0) * 256))
    arr = np.asarray(img).astype(float) * 0.72
    img = Image.fromarray(np.clip(arr, 0, 255).astype(np.uint8))
    buf = io.BytesIO(); img.save(buf, "JPEG", quality=78)
    return img.size, "data:image/jpeg;base64," + base64.b64encode(buf.getvalue()).decode(), (tx0 * 256, ty0 * 256)


def turbo(v):
    import matplotlib
    return matplotlib.colormaps["turbo"](v)


def survey_polygon(nav, origin):
    """Contorno de la zona del nav survey: envolvente convexa de los extremos de todas las líneas planificadas."""
    import pyproj
    from scipy.spatial import ConvexHull
    pts = np.concatenate([nav[['E_start', 'N_start']].values, nav[['E_end', 'N_end']].values])
    hull = pts[ConvexHull(pts).vertices]
    tr = pyproj.Transformer.from_crs('EPSG:32648', 'EPSG:4326', always_xy=True)
    lo, la = tr.transform(hull[:, 0], hull[:, 1])
    x, y = merc(lo, la)
    return [[round(float(a - origin[0]), 1), round(float(c - origin[1]), 1)] for a, c in zip(x, y)]


def stage_images(size, origin, poly):
    """Por paso y por sensor: mapa de PUNTOS en escala relativa y absoluta, y mapa de DIFERENCIA con el paso anterior.
    Final: mapa rellenado fino y envolvente de las lineas de produccion (area cubierta)."""
    global DATA_BBOX
    from scipy.spatial import ConvexHull
    import matplotlib
    sel = pd.read_csv(RUN / "m00_preparation/step_4_line_selection/line_selection.csv", dtype={"flight_id": str})
    sel = sel[sel.selected]
    keep = set(zip(sel.flight_id, sel.line_id.astype(int)))
    cols = sorted({c for st in STAGES for c in st[0] if c})
    parts = []
    for f in sorted((RUN / "m02_magnetics/data").glob("*/*.parquet")):
        d = pd.read_parquet(f, columns=["flight_id", "line_id", "line_valid", "Xgps", "Ygps"] + cols)
        d = d[d.line_id.notna() & d.line_valid.astype(bool)]
        d = d[[(a, int(b)) in keep for a, b in zip(d.flight_id, d.line_id)]]
        parts.append(d)
    d = pd.concat(parts, ignore_index=True)
    print("puntos de los mapas:", len(d))
    x, y = merc(d.Xgps.values, d.Ygps.values)
    DATA_BBOX = [float(x.min()) - origin[0], float(y.min()) - origin[1], float(x.max()) - origin[0], float(y.max()) - origin[1]]
    is_prod = d.line_id.astype(int).astype(str).str[0].eq("1").values
    pp = np.column_stack([x[is_prod] - origin[0], y[is_prod] - origin[1]])
    cov = [[round(float(a), 1), round(float(c), 1)] for a, c in pp[ConvexHull(pp).vertices]]
    pool = np.concatenate([d[c].values.astype(float) for k in range(2, len(STAGES)) for c in STAGES[k][0][:1] if c]); pool = pool[np.isfinite(pool)]
    common = (float(np.percentile(pool, 2)), float(np.percentile(pool, 98)))
    div = matplotlib.colormaps["RdBu_r"]

    def png(grid, lo, hi, alpha=.95, cmap=None):
        rgba = (cmap or turbo)(np.clip((grid - lo) / (hi - lo), 0, 1)); rgba[..., 3] = np.where(np.isnan(grid), 0, alpha)
        buf = io.BytesIO(); Image.fromarray((rgba * 255).astype(np.uint8)).save(buf, "PNG", optimize=True)
        return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode()

    gw, gh = size[0] // CELL + 1, size[1] // CELL + 1
    ix = ((x - origin[0]) / CELL).astype(int); iy = ((y - origin[1]) / CELL).astype(int)
    inb = (ix >= 0) & (ix < gw) & (iy >= 0) & (iy < gh)

    def cellmean(vals, okm):
        s_ = np.zeros((gh, gw)); n_ = np.zeros((gh, gw))
        np.add.at(s_, (iy[okm], ix[okm]), vals[okm]); np.add.at(n_, (iy[okm], ix[okm]), 1)
        with np.errstate(invalid="ignore", divide="ignore"):
            return s_ / n_

    def thick(g):          # engrosa los puntos a ~2 celdas conservando el valor de mayor modulo
        sh = [g, np.roll(g, 1, 0), np.roll(g, 1, 1), np.roll(np.roll(g, 1, 0), 1, 1)]
        st_ = np.stack(sh); mag = np.where(np.isnan(st_), -1, np.abs(st_)); idx = mag.argmax(0)
        out_ = np.take_along_axis(st_, idx[None], 0)[0]
        return np.where(mag.max(0) < 0, np.nan, out_)

    def variant(col, prev, abs_range):
        v = d[col].values.astype(float); ok = np.isfinite(v) & inb
        med = np.nanmedian(v[ok]); v0 = v - med
        lo, hi = float(np.nanpercentile(v0[ok], 2)), float(np.nanpercentile(v0[ok], 98))
        lo_a, hi_a = abs_range if abs_range else (float(np.nanpercentile(v[ok], 2)), float(np.nanpercentile(v[ok], 98)))
        r = dict(lo=lo, hi=hi, lo_abs=lo_a, hi_abs=hi_a, src=png(thick(cellmean(v0, ok)), lo, hi), src_abs=png(thick(cellmean(v, ok)), lo_a, hi_a))
        if prev is not None:
            dv = v - prev; okd = np.isfinite(dv) & inb; dv0 = dv - np.nanmedian(dv[okd])
            lim = max(float(np.nanpercentile(np.abs(dv0[okd]), 98)), 0.05)
            r.update(corr=float(np.nanpercentile(np.abs(dv0[okd]), 95)), dlim=lim, dsrc=png(thick(cellmean(dv0, okd)), -lim, lim, .95, div))
        return v, r

    out, filled = [], None
    prev = [None, None]; v_last = None
    for k, (cs, name, what, step_no) in enumerate(STAGES):
        arange = common if k >= 2 else None
        vs, vars_ = [], []
        for si in range(2):
            col = cs[si] if si < len(cs) else None
            if col is None:
                if si == 1 and k == 4:                     # promedio: la diferencia depende del sensor del que se viene
                    pass
                vars_.append(None); vs.append(None); continue
            v, r = variant(col, prev[si], arange); vs.append(v); vars_.append(r)
        if cs[1] is None:                                    # paso compartido: una sola imagen, pero la diferencia puede venir de cada sensor
            base_v = vs[0]
            if k == 4:
                dv = base_v - prev[1]; okd = np.isfinite(dv) & inb; dv0 = dv - np.nanmedian(dv[okd]); lim = max(float(np.nanpercentile(np.abs(dv0[okd]), 98)), 0.05)
                vars_[1] = dict(corr=float(np.nanpercentile(np.abs(dv0[okd]), 95)), dlim=lim, dsrc=png(thick(cellmean(dv0, okd)), -lim, lim, .95, div))
            prev = [base_v, base_v]
        else:
            prev = vs
        out.append(dict(name=name, what=what, step=step_no, common=k >= 2, w=gw * CELL, h=gh * CELL, var=vars_))
        r0 = vars_[0]; print(f"  step {k + 1} {name}: {r0['lo']:.1f} to {r0['hi']:.1f} nT (abs {r0['lo_abs']:.0f} to {r0['hi_abs']:.0f})")
        if k == len(STAGES) - 1:
            v, v0 = vs[0], vs[0] - np.nanmedian(vs[0][np.isfinite(vs[0])])
            lo, hi, lo_a, hi_a = r0["lo"], r0["hi"], r0["lo_abs"], r0["hi_abs"]
            m = 110; bx0, by0 = int(DATA_BBOX[0]) - m, int(DATA_BBOX[1]) - m; bx1, by1 = int(DATA_BBOX[2]) + m, int(DATA_BBOX[3]) + m
            wc, hc = bx1 - bx0, by1 - by0
            jx = (x - origin[0] - bx0).astype(int); jy = (y - origin[1] - by0).astype(int)
            okf = np.isfinite(v) & (jx >= 0) & (jx < wc) & (jy >= 0) & (jy < hc)
            sf = np.zeros((hc, wc)); nf = np.zeros((hc, wc)); sa = np.zeros((hc, wc))
            np.add.at(sf, (jy[okf], jx[okf]), v0[okf]); np.add.at(nf, (jy[okf], jx[okf]), 1); np.add.at(sa, (jy[okf], jx[okf]), v[okf])
            sig = (5.5, 1.3); nn = ndimage.gaussian_filter(nf, sig)

            def fillimg(sv):
                with np.errstate(invalid="ignore", divide="ignore"):
                    g = ndimage.gaussian_filter(sv, sig) / nn
                g[nn < 0.035] = np.nan
                return np.where(np.isnan(g), np.nan, ndimage.gaussian_filter(np.nan_to_num(g), 0.7))

            def webp(g, a_, b_):
                rgba = turbo(np.clip((g - a_) / (b_ - a_), 0, 1)); rgba[..., 3] = np.where(np.isnan(g), 0, 1.0)
                bf = io.BytesIO(); Image.fromarray((rgba * 255).astype(np.uint8)).save(bf, "WEBP", quality=92, method=4)
                return "data:image/webp;base64," + base64.b64encode(bf.getvalue()).decode()
            filled = dict(w=wc, h=hc, x0=bx0, y0=by0, src=webp(fillimg(sf), lo, hi), src_abs=webp(fillimg(sa), lo_a, hi_a))
            print(f"  relleno final {wc}x{hc}px, {len(filled['src']) / 1e6:.2f} MB")
    return out, filled, cov


def flight_data(fid, origin, nav):
    sel = pd.read_csv(RUN / "m00_preparation/step_4_line_selection/line_selection.csv", dtype={"flight_id": str})
    sel = sel[sel.flight_id == fid]
    date = sel.date.iloc[0]
    qc = pd.read_csv(RUN / "m01_qc/step_1_scan/qc_report.csv", dtype={"flight_id": str})
    qc = qc[qc.flight_id == fid].set_index("line_id")
    f = next((RUN / "m02_magnetics/data" / date).glob(f"flight_{fid}_m02.parquet"))
    d = pd.read_parquet(f, columns=["M3clk", "Xdgps", "Ydgps", "Xgps", "Ygps", "Zgps", "Ralt", "Mag1", "Mag2", "Mag1D", "Mag2D", "Sk", "BaseMag", "Diurnal", "Mag1_Diurnal", "IGRF", "line_id", "line_valid"])
    d = d[np.isfinite(d.Xgps) & np.isfinite(d.Ygps)].reset_index(drop=True)
    from pyproj import Transformer
    from src.m00_preparation.read_survey_nav import RALT_TO_M
    from src.m01_qc.metrics import _cross_track_signed_m, _ground_speed_kmh
    tr = Transformer.from_crs("EPSG:4326", "EPSG:32648", always_xy=True)
    spd = _ground_speed_kmh(d); spd = np.append(spd, spd[-1])          # mismas funciones que el QC (M1)
    xt = np.full(len(d), np.nan)
    for lid_ in d.line_id.dropna().unique():
        n_ = nav[nav.line_id == int(lid_)]
        if not len(n_):
            continue
        n_ = n_.iloc[0]; A = np.array([n_.E_start, n_.N_start]); B = np.array([n_.E_end, n_.N_end])
        m_ = (d.line_id == lid_).to_numpy(dtype=bool, na_value=False)
        xt[m_] = _cross_track_signed_m(d[m_], A, (B - A) / np.linalg.norm(B - A), tr)
    d["spd"] = spd; d["xt"] = xt; d["ralt_m"] = d.Ralt * RALT_TO_M
    for k_, c_ in (("n1", "Mag1D"), ("n2", "Mag2D")):          # sensor noise: rms of the 4th difference over 5 s (50 samples), spikes clipped
        v_ = d[c_].clip(-5, 5)
        d[k_] = (v_ ** 2).rolling(50, min_periods=10, center=True).mean() ** 0.5
    m0_ = float(d.M3clk.iloc[0]); d = d.iloc[::5]
    x, y = merc(d.Xgps.values, d.Ygps.values)
    lid = d.line_id.fillna(0).astype(int).values
    ok = d.line_valid.fillna(False).astype(bool).values.astype(int)
    lines = []
    for _, r in sel.iterrows():
        lid_ = int(r.line_id)
        nrow = nav[nav.line_id == lid_]
        pl = None
        if len(nrow):
            n = nrow.iloc[0]
            import pyproj
            tr = pyproj.Transformer.from_crs("EPSG:32648", "EPSG:4326", always_xy=True)
            lo, la = tr.transform([n.E_start, n.E_end], [n.N_start, n.N_end])
            px, py = merc(lo, la)
            pl = [round(float(px[0] - origin[0]), 1), round(float(py[0] - origin[1]), 1),
                  round(float(px[1] - origin[0]), 1), round(float(py[1] - origin[1]), 1)]
        q = qc.loc[lid_] if lid_ in qc.index else None
        m = lid == lid_
        lines.append(dict(id=lid_, selected=bool(r.selected), n_valid=int(r.n_valid_points), planned=pl,
                          pct_valid=float(ok[m].mean() * 100) if m.any() else None,
                          pass_all=None if q is None else bool(q.pass_all),
                          ralt=None if q is None else float(q.ralt_mean_m),
                          xt=None if q is None else float(q.cross_track_max_m),
                          speed=None if q is None else float(q.speed_mean_kmh)))
    return dict(id=fid, date=date, n=len(d),
                x=[round(float(v - origin[0]), 1) for v in x], y=[round(float(v - origin[1]), 1) for v in y],
                z=[int(v) if np.isfinite(v) else 0 for v in d.Zgps.values], lid=lid.tolist(), ok=ok.tolist(),
                ralt=[round(float(v), 1) if np.isfinite(v) else None for v in d.ralt_m.values],
                xt=[round(float(v), 1) if np.isfinite(v) else None for v in d.xt.values],
                spd=[round(float(v), 1) if np.isfinite(v) else None for v in d.spd.values],
                t=[round((float(v) - m0_) / 1000, 1) for v in d.M3clk.values], sk=[int(v) if np.isfinite(v) else None for v in d.Sk.values],
                bm=[round(float(v), 1) if np.isfinite(v) else None for v in d.BaseMag.values], dd=[round(float(v), 2) if np.isfinite(v) else None for v in d.Diurnal.values],
                md=[round(float(v), 1) if np.isfinite(v) else None for v in d.Mag1_Diurnal.values], ig=[round(float(v), 1) if np.isfinite(v) else None for v in d.IGRF.values],
                m1=[round(float(v), 1) if np.isfinite(v) else None for v in d.Mag1.values], m2=[round(float(v), 1) if np.isfinite(v) else None for v in d.Mag2.values],
                n1=[round(float(v), 3) if np.isfinite(v) else None for v in d.n1.values], n2=[round(float(v), 3) if np.isfinite(v) else None for v in d.n2.values], lines=lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--flights", nargs="+", default=["00428", "00434"])
    a = ap.parse_args()
    sys.path.insert(0, str(REPO))
    from src.m00_preparation.read_survey_nav import read_survey_nav
    nav = read_survey_nav(NAV)
    size, base, origin = basemap()
    poly = survey_polygon(nav, origin)
    stages, filled, cov = stage_images(size, origin, poly)
    from src.m00_preparation.read_survey_nav import read_survey_thresholds
    thr = {k: float(v) for k, v in read_survey_thresholds(NAV).items() if isinstance(v, (int, float))}
    flights = [flight_data(f, origin, nav) for f in a.flights]
    import yaml, re
    c = yaml.safe_load((RUN / "config.yaml").read_text(encoding="utf-8"))
    lag = (RUN / "m02_magnetics/step_01_02_lag/lag_summary.txt").read_text(encoding="utf-8")
    hs = (RUN / "m02_magnetics/step_05_heading/heading_summary.txt").read_text(encoding="utf-8")
    head = {}
    for sn in (1, 2):
        mm = re.search(rf"Mag{sn}_IGRF\s+\(bias = ([+-]?[\d.]+) nT.*?before: mean E = ([+-]?[\d.]+)\s+mean W = ([+-]?[\d.]+).*?after : mean E = ([+-]?[\d.]+)\s+mean W = ([+-]?[\d.]+)", hs, re.S)
        head[f"s{sn}"] = dict(bias=float(mm.group(1)), eb=float(mm.group(2)), wb=float(mm.group(3)), ea=float(mm.group(4)), wa=float(mm.group(5)))
    cfg = dict(head=head, turn=c["line_editing"]["turn_filter_m"], overrides=list((c["line_editing"].get("line_id_overrides") or {}).keys()),
               qc=c["qc"]["max_outside_pct"], ref=c["magnetics"]["diurnal_reference_nT"], base_use=c["magnetics"]["base_station_use"],
               base_win=c["magnetics"]["base_filter_window_s"], igrf=c["magnetics"]["igrf_model"], avg=c["magnetics"].get("sensor_average", "auto"),
               line_sp=c["survey_design"]["line_spacing_m"], tie_sp=c["survey_design"]["tieline_spacing_m"],
               lag_s=float(re.search(r"Measured lag\s*:\s*\+?([\d.]+) s", lag).group(1)), lag_tol=float(re.search(r"Tolerance\s*:\s*([\d.]+) s", lag).group(1)))
    # GPS lag (steps 1 and 2): measured value, tolerance, size of the effect and the top panel of the diagnosis figure
    ldir = RUN / "m02_magnetics/step_01_02_lag"
    lrep = json.loads((ldir / "lag_report.json").read_text(encoding="utf-8"))
    dpng = sorted(ldir.glob("lag_diagnosis_*.png"))[0]
    im = Image.open(dpng).convert("RGB"); im = im.crop((0, 55, im.width, int(im.height * 0.485)))
    im = im.resize((1000, int(im.height * 1000 / im.width)), Image.LANCZOS); bf = io.BytesIO(); im.save(bf, "JPEG", quality=88)
    cfg["lag"] = dict(n=int(lrep["n_pairs"]), std=lrep["lag_std_s"], vel=lrep["velocity_median_ms"], k=lrep["effect_k_samples"],
                      med=lrep["effect_nT"]["Mag1C"]["median_nT"], p95=lrep["effect_nT"]["Mag1C"]["p95_nT"], mx=lrep["effect_nT"]["Mag1C"]["max_nT"],
                      line=dpng.stem.split("_")[2].replace("line", ""), img="data:image/jpeg;base64," + base64.b64encode(bf.getvalue()).decode())
    # extract of the survey-nav file shown beside the flight charts: thresholds as written + one row per line
    raw = [l.rstrip("\n") for l in open(NAV, encoding="utf-8", errors="ignore")]
    keys = ("UTMZone", "RadarHeight", "RadarMin", "RadarMax", "CrossTrack", "GroundSpeedMin", "GroundSpeedMax")
    head = [",".join(c for c in l.split(",") if c != "") for l in raw if l.split(",")[0] in keys]
    ids = {str(l["id"]) for f in flights for l in f["lines"]}
    coords = {l.split(",")[2]: ",".join(c for c in l.split(",") if c != "") for l in raw if l.startswith("Coord,") and len(l.split(",")) > 2 and l.split(",")[2] in ids}
    samp = [",".join(c for c in l.split(",") if c != "") for l in raw if l.startswith("Coord,1,")][:6]
    navtxt = dict(head=head, coords=coords, sample=samp)
    # every planned line of the survey file, and whether it ends up selected (flown) in line_selection.csv
    import pyproj
    sel_all = pd.read_csv(RUN / "m00_preparation/step_4_line_selection/line_selection.csv")
    chosen = set(sel_all[sel_all.selected].line_id.astype(int))
    tr2 = pyproj.Transformer.from_crs("EPSG:32648", "EPSG:4326", always_xy=True)
    ties = sel_all[sel_all.selected & sel_all.line_id.astype(str).str.startswith("3")].groupby("line_id").n_valid_points.sum()
    partial_ties = set(int(i) for i in ties[ties < 0.5 * ties.median()].index)     # seleccionadas pero casi sin volar (ej. 30120)
    survey = []
    for _, n in nav.iterrows():
        lo, la = tr2.transform([n.E_start, n.E_end], [n.N_start, n.N_end]); px, py = merc(lo, la)
        survey.append(dict(id=int(n.line_id), p=[round(float(px[0] - origin[0]), 1), round(float(py[0] - origin[1]), 1), round(float(px[1] - origin[0]), 1), round(float(py[1] - origin[1]), 1)], flown=int(n.line_id) in chosen, partial=bool(int(n.line_id) in partial_ties)))
    data = dict(w=size[0], h=size[1], bbox=[round(v) for v in DATA_BBOX], base=base, stages=stages, filled=filled, cov=cov, poly=poly, thr=thr, navtxt=navtxt, survey=survey, cfg=cfg, flights=flights, cell=CELL)
    html = (HERE / "template.html").read_text(encoding="utf-8").replace("/*DATA*/", "const DATA = " + json.dumps(data, separators=(",", ":")) + ";")
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text(html, encoding="utf-8")
    print("escrito", OUT, f"{len(html) / 1e6:.1f} MB")


if __name__ == "__main__":
    main()

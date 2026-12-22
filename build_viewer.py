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
Z = 12                                   # nivel de zoom de la rejilla de píxeles del mundo (1 px = ~26 m)
TIE_MARGIN_PX = 3                        # las tie lines se dibujan hasta este margen (px, ~80 m) fuera de la envolvente de la producción

# Una entrada por campaña; la clave es el nombre de la carpeta de salida (<clave>/index.html).
#   bbox        lon0, lat0, lon1, lat1 del mapa base
#   cell        celda de los mapas de puntos de cada paso, en píxeles del mundo (puede ser decimal)
#   ss          supermuestreo (1 o 2): las imágenes se generan con ss veces más píxeles y se muestran
#               al mismo tamaño. Con líneas muy juntas hace falta más detalle que el de la escala base.
#   line_spacing_m  separación de las líneas de producción: fija el alcance y la celda del mapa final rellenado
#   margin      margen (píxeles del mundo) alrededor de los datos en las vistas generales
CAMPAIGNS = {
    "nisleg_2022": dict(
        title="Nisleg 2022", place="Mongolia", epsg="EPSG:32648",
        run="runs/Nisleg_2022/test_001 - default line selection",
        nav="data/raw/Mongolia_2022/Daten_Nisleg_2022/TestSurveyNav.csv",
        flights=["00428", "00434"],
        bbox=(107.0, 47.2, 108.25, 48.1), cell=2, ss=1, line_spacing_m=250, margin=300),
    "mandalgobi_2019": dict(
        title="Mandalgobi 2019", place="Mongolia", epsg="EPSG:32648",
        run="runs/Mandalgobi_2019/test_002 - matching specialist line selection",
        nav="data/raw/Mongolia Mandalgobi/TestSurveyNav.csv",
        flights=["00383", "00400"],      # comparten la línea 10170 (la repetición se ve en la escena 5)
        bbox=(105.0, 45.55, 106.45, 45.97), cell=0.5, ss=2, line_spacing_m=100, margin=80),
}


def use_campaign(key):
    """Fija las variables globales (corrida, nav, área, celda...) de la campaña elegida."""
    global CAMP, RUN, NAV, OUT, BBOX, CELL, SS, MARGIN, EPSG
    CAMP = CAMPAIGNS[key]
    RUN, NAV = REPO / CAMP["run"], REPO / CAMP["nav"]
    OUT = HERE / key / "index.html"
    BBOX, CELL, SS, MARGIN, EPSG = CAMP["bbox"], CAMP["cell"], CAMP["ss"], CAMP["margin"], CAMP["epsg"]

STAGES = [  # columns for sensor 1 and 2 (None: shared), name, what it does, M2 step number
    (("Mag1C", "Mag2C"), "Compensated field (start)", "What each sensor measured after the aircraft compensation: still has the time of day and the Earth's field.", 0),
    (("Mag1_Diurnal", "Mag2_Diurnal"), "Diurnal correction", "The daily variation of the field, measured by a base station on the ground, is removed.", 3),
    (("Mag1_IGRF", "Mag2_IGRF"), "IGRF removal", "The main field of the Earth (IGRF model) is subtracted: what remains is the anomaly.", 4),
    (("Mag1_IGRF_head", "Mag2_IGRF_head"), "Heading correction", "The offset that depends on the flight direction is removed.", 5),
    (("Mag_IGRF_head", None), "Sensor average", "The two magnetometers are combined into one value.", 6),
    (("Mag_IGRF_head_level", None), "Tie-line levelling", "Each line is adjusted by a constant so that it agrees with the tie lines at the crossings.", 7),
    (("Mag_Final", None), "Micro-levelling", "The stripes parallel to the lines are removed. This is the final anomaly.", 8),
]

HEIGHT_CALM, HEIGHT_RED = ["#2f6f80", "#8fbdbd", "#eef4ea"], "#ff3524"     # mapa de distancia al suelo: bajo el límite y por encima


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
    print(f"teselas {tx1 - tx0 + 1} x {ty1 - ty0 + 1}" + (f" (x{SS} de detalle)" if SS > 1 else ""))
    zt = Z + int(math.log2(SS))                      # con SS=2 se usan las 4 teselas hijas (zoom Z+1) de cada una
    img = Image.new("RGB", ((tx1 - tx0 + 1) * 256 * SS, (ty1 - ty0 + 1) * 256 * SS))
    for ty in range(ty0, ty1 + 1):
        for tx in range(tx0, tx1 + 1):
            for sy in range(SS):
                for sx in range(SS):
                    img.paste(get_tile(zt, tx * SS + sx, ty * SS + sy), (((tx - tx0) * SS + sx) * 256, ((ty - ty0) * SS + sy) * 256))
    arr = np.asarray(img).astype(float) * 0.72
    img = Image.fromarray(np.clip(arr, 0, 255).astype(np.uint8))
    buf = io.BytesIO(); img.save(buf, "JPEG", quality=78)
    size_world = (img.size[0] // SS, img.size[1] // SS)   # tamaño en píxeles del mundo (la imagen se muestra a este tamaño)
    return size_world, "data:image/jpeg;base64," + base64.b64encode(buf.getvalue()).decode(), (tx0 * 256, ty0 * 256)


def turbo(v):
    import matplotlib
    return matplotlib.colormaps["turbo"](v)


def survey_polygon(nav, origin):
    """Contorno de la zona del nav survey: envolvente convexa de los extremos de todas las líneas planificadas."""
    import pyproj
    from scipy.spatial import ConvexHull
    pts = np.concatenate([nav[['E_start', 'N_start']].values, nav[['E_end', 'N_end']].values])
    hull = pts[ConvexHull(pts).vertices]
    tr = pyproj.Transformer.from_crs(EPSG, 'EPSG:4326', always_xy=True)
    lo, la = tr.transform(hull[:, 0], hull[:, 1])
    x, y = merc(lo, la)
    return [[round(float(a - origin[0]), 1), round(float(c - origin[1]), 1)] for a, c in zip(x, y)]


FILL_OUT = 2        # píxeles de la imagen final por píxel del mundo (la imagen se muestra al tamaño del mundo)
FILL_NEIGHBORS = 100    # puntos vecinos que usa el spline en cada punto de la grilla
FILL_SMOOTH = 4.0   # suavizado del spline: absorbe el ruido de nivelación entre líneas en vez de dibujar escalones


def fill_grid(px, py, v, wc, hc, line_spacing_m, origin):
    """Mapa final continuo entre las líneas de vuelo: spline de placa delgada (thin-plate spline).

    Idea geofísica: entre dos líneas de producción no hay datos; hay que estimar el campo. El spline de placa
    delgada es la superficie de mínima curvatura que pasa por los datos (la misma idea del método "minimum
    curvature" de Oasis Montaj): suave, sin picos inventados y sin rayas en la dirección de las líneas.
        f(p) = a0 + a1*x + a2*y + sum_i w_i * r_i^2 * ln(r_i),    r_i = |p - p_i|
    Pasos: 1) promedio de los datos por celdas (~1/5 de la separación de líneas), 2) spline con los vecinos más
    cercanos, evaluado en una grilla gruesa y solo hasta 0,7 veces la separación de líneas del dato más
    cercano, 3) aumento a resolución final con interpolación cúbica.
    px, py: puntos en píxeles del mundo, relativos a la esquina de la imagen; devuelve la imagen (NaN = sin dato)
    de (hc*FILL_OUT, wc*FILL_OUT).
    """
    import time
    from scipy.interpolate import RBFInterpolator
    lat = math.degrees(math.atan(math.sinh(math.pi * (1 - 2 * origin[1] / (2 ** Z * 256)))))
    m_per_px = 40075016.686 * math.cos(math.radians(lat)) / (2 ** Z * 256)
    spacing_px = line_spacing_m / m_per_px
    step = max(1, int(round(spacing_px / 5)))                       # celda de promedio y de evaluación (px del mundo)
    reach = 0.7 * spacing_px                                         # distancia máxima al dato más cercano (px)
    nx, ny = int(math.ceil(wc / step)), int(math.ceil(hc / step))
    ci = np.clip((px / step).astype(int), 0, nx - 1); cj = np.clip((py / step).astype(int), 0, ny - 1)
    s_ = np.zeros((ny, nx)); n_ = np.zeros((ny, nx)); np.add.at(s_, (cj, ci), v); np.add.at(n_, (cj, ci), 1)
    occ = n_ > 0
    jj, ii = np.nonzero(occ)
    pts = np.column_stack([(ii + .5) * step, (jj + .5) * step]); vals = s_[jj, ii] / n_[jj, ii]
    near = ndimage.distance_transform_edt(~occ) * step <= reach     # donde se rellena
    ey, ex = np.nonzero(near)
    print(f"  relleno: {len(vals)} celdas con dato (celda {step} px = {step * m_per_px:.0f} m), {len(ey)} puntos a interpolar")
    rbf = RBFInterpolator(pts, vals, kernel="thin_plate_spline", neighbors=FILL_NEIGHBORS, smoothing=FILL_SMOOTH)
    q = np.column_stack([(ex + .5) * step, (ey + .5) * step]); out = np.empty(len(q)); t0 = time.time()
    for a in range(0, len(q), 20000):
        out[a:a + 20000] = rbf(q[a:a + 20000])
        print(f"    {min(a + 20000, len(q))}/{len(q)} ({time.time() - t0:.0f} s)", end="\r")
    print()
    g = np.full((ny, nx), np.nan); g[ey, ex] = out
    idx = ndimage.distance_transform_edt(np.isnan(g), return_distances=False, return_indices=True)
    f = step * FILL_OUT
    up = ndimage.zoom(g[tuple(idx)], f, order=3, grid_mode=True, mode="nearest")
    msk = ndimage.zoom(ndimage.gaussian_filter(near.astype(float), 1.0), f, order=1, grid_mode=True, mode="nearest") > 0.5   # borde redondeado
    up = np.where(msk, up, np.nan)[:hc * FILL_OUT, :wc * FILL_OUT]
    return up


def to_webp(g, lo, hi):
    """Grilla (NaN = sin dato) -> imagen WebP con la escala turbo entre lo y hi."""
    rgba = turbo(np.clip((g - lo) / (hi - lo), 0, 1)); rgba[..., 3] = np.where(np.isnan(g), 0, 1.0)
    bf = io.BytesIO(); Image.fromarray((rgba * 255).astype(np.uint8)).save(bf, "WEBP", quality=92, method=4)
    return "data:image/webp;base64," + base64.b64encode(bf.getvalue()).decode()


# Productos del módulo 4: (archivo, carpeta de la corrida, nombre corto, nombre, unidad, qué es, cómo leerlo)
M4_PRODUCTS = [
    ("Mag_Final", "step_1_grid", "Anomaly", "Gridded anomaly", "nT",
     "The final anomaly of M2, interpolated between the lines onto a regular grid (minimum curvature).",
     "Warm colors: the field is above its surroundings. Cold colors: below."),
    ("rtp", "step_2_products", "RTP", "Reduction to the pole", "nT",
     "The map the survey would give at the magnetic pole, where the field is vertical. Here the field is inclined, so every anomaly has a positive and a negative side.",
     "Anomalies move over their sources and lose the positive-negative pair. Compare with the gridded anomaly."),
    ("analytic_signal", "step_2_products", "Analytic signal", "Analytic signal", "nT/m",
     "Amplitude of the three gradients of the field, sqrt(dB/dx² + dB/dy² + dB/dz²). It does not depend on the direction of magnetisation.",
     "High values sit over the magnetic bodies and their edges."),
    ("horizontal_gradient", "step_2_products", "Horizontal gradient", "Horizontal gradient", "nT/m",
     "How fast the field changes along the ground, sqrt(dB/dx² + dB/dy²).",
     "Peaks follow steep contacts and faults."),
    ("vertical_derivative", "step_2_products", "Vertical derivative", "First vertical derivative", "nT/m",
     "How fast the field changes with height, dB/dz. It sharpens shallow sources and separates close anomalies; the broad trends disappear.",
     "Warm: above a source. Cold: next to it. The map looks crisper than the anomaly."),
    ("tilt_derivative", "step_2_products", "Tilt", "Tilt derivative", "°",
     "Angle atan((dB/dz) / horizontal gradient), from -90 to +90 degrees. Weak and strong anomalies get a similar contrast.",
     "Positive over the source, near zero at its edge, negative outside."),
]


def m4_products(origin, filled):
    """Mapas del módulo 4 (GeoTIFF en UTM) llevados al marco del mapa final rellenado: mismo origen, mismo tamaño
    y FILL_OUT píxeles por píxel del mundo. Cada producto con su propia escala real (percentiles 2 a 98).
    Devuelve None si la corrida no tiene M4."""
    import pyproj, rasterio
    m4 = RUN / "m04_gridding"
    info_f = m4 / "step_1_grid" / "grid_info.json"
    if not info_f.exists():
        print("  (la corrida no tiene M4: no se agrega la escena)")
        return None
    info = json.loads(info_f.read_text(encoding="utf-8"))
    n = 2 ** Z * 256
    h, w = filled["h"] * FILL_OUT, filled["w"] * FILL_OUT
    jj, ii = np.mgrid[0:h, 0:w]
    xw = origin[0] + filled["x0"] + (ii + .5) / FILL_OUT; yw = origin[1] + filled["y0"] + (jj + .5) / FILL_OUT
    lon = xw / n * 360 - 180; lat = np.degrees(np.arctan(np.sinh(np.pi * (1 - 2 * yw / n))))
    E, N = pyproj.Transformer.from_crs("EPSG:4326", info["crs"], always_xy=True).transform(lon, lat)
    out = []
    for key, folder, short, name, unit, what, read in M4_PRODUCTS:
        with rasterio.open(m4 / folder / f"{key}.tif") as ds:
            a = ds.read(1).astype(float); tr = ds.transform; a[a == ds.nodata] = np.nan
        col = (E - tr.c) / tr.a - .5; row = (N - tr.f) / tr.e - .5       # fila 0 = norte
        valid = np.isfinite(a)
        near = a[tuple(ndimage.distance_transform_edt(~valid, return_distances=False, return_indices=True))]
        v = ndimage.map_coordinates(near, [row, col], order=1, mode="nearest")
        m = ndimage.map_coordinates(valid.astype(float), [row, col], order=1, mode="constant", cval=0) > 0.5
        v = np.where(m, v, np.nan)
        lo, hi = (float(q) for q in np.nanpercentile(a, [2, 98])); hi = max(hi, lo + 1e-9)
        out.append(dict(key=key, short=short, name=name, unit=unit, what=what, read=read, lo=lo, hi=hi, src=to_webp(v, lo, hi)))
        print(f"  M4 {name}: scale {lo:.4g} to {hi:.4g} {unit}")
    return dict(products=out, info=dict(cell=info["cell_size_m"], method=info["method"], spacing=info["line_spacing_m"],
                                         inc=info["inclination_deg"], dec=info["declination_deg"],
                                         smooth=info.get("derivative_smoothing_sigma_m", 0)))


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
    is_prod = d.line_id.astype(int).astype(str).str[0].eq("1").values
    pp = np.column_stack([x[is_prod] - origin[0], y[is_prod] - origin[1]])
    hull = ConvexHull(pp)
    cov = [[round(float(a), 1), round(float(c), 1)] for a, c in pp[hull.vertices]]
    # Las tie lines se vuelan más allá de la última línea de producción: ese tramo no cruza datos de producción,
    # así que no se dibuja en los mapas magnéticos. Se conservan los puntos dentro de la envolvente de la producción.
    pts_all = np.column_stack([x - origin[0], y - origin[1]])
    inside = np.all(pts_all @ hull.equations[:, :2].T + hull.equations[:, 2] <= TIE_MARGIN_PX, axis=1)
    keep_pts = is_prod | inside
    print(f"puntos de tie lines fuera del area de produccion (no se dibujan): {int((~keep_pts).sum())}")
    d = d[keep_pts].reset_index(drop=True); x, y = x[keep_pts], y[keep_pts]
    DATA_BBOX = [float(x.min()) - origin[0], float(y.min()) - origin[1], float(x.max()) - origin[0], float(y.max()) - origin[1]]

    def png(grid, lo, hi, alpha=.95, cmap=None):
        rgba = (cmap or turbo)(np.clip((grid - lo) / (hi - lo), 0, 1)); rgba[..., 3] = np.where(np.isnan(grid), 0, alpha)
        buf = io.BytesIO(); Image.fromarray((rgba * 255).astype(np.uint8)).save(buf, "PNG", optimize=True)
        return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode()

    gw, gh = int(size[0] // CELL) + 1, int(size[1] // CELL) + 1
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

    def span(a):           # rango de color: percentiles 2 a 98 de los valores reales (sin restar mediana ni media)
        lo, hi = float(np.nanpercentile(a, 2)), float(np.nanpercentile(a, 98))
        return lo, max(hi, lo + 1e-6)

    def diff_info(dv):     # mapa del cambio real de un paso (salida menos entrada), en nT, con su propio rango
        okd = np.isfinite(dv) & inb; dlo, dhi = span(dv[okd])
        return dict(corr=float(np.nanmedian(dv[okd])), dlo=dlo, dhi=dhi, dsrc=png(thick(cellmean(dv, okd)), dlo, dhi, .95))

    def variant(col, prev):
        v = d[col].values.astype(float); ok = np.isfinite(v) & inb
        lo_a, hi_a = span(v[ok])
        r = dict(lo_abs=lo_a, hi_abs=hi_a, src_abs=png(thick(cellmean(v, ok)), lo_a, hi_a))
        if prev is not None:
            r.update(diff_info(v - prev))
        return v, r

    out, filled = [], None
    prev = [None, None]; v_last = None
    for k, (cs, name, what, step_no) in enumerate(STAGES):
        vs, vars_ = [], []
        for si in range(2):
            col = cs[si] if si < len(cs) else None
            if col is None:
                if si == 1 and k == 4:                     # promedio: la diferencia depende del sensor del que se viene
                    pass
                vars_.append(None); vs.append(None); continue
            v, r = variant(col, prev[si]); vs.append(v); vars_.append(r)
        if cs[1] is None:                                    # paso compartido: una sola imagen, pero la diferencia puede venir de cada sensor
            base_v = vs[0]
            if k == 4:
                vars_[1] = diff_info(base_v - prev[1])
            prev = [base_v, base_v]
        else:
            prev = vs
        out.append(dict(name=name, what=what, step=step_no, w=gw * CELL, h=gh * CELL, var=vars_))
        r0 = vars_[0]; print(f"  step {k + 1} {name}: scale {r0['lo_abs']:.1f} to {r0['hi_abs']:.1f} nT")
        if k == len(STAGES) - 1:
            v = vs[0]
            lo_a, hi_a = r0["lo_abs"], r0["hi_abs"]
            m = 110; bx0, by0 = int(DATA_BBOX[0]) - m, int(DATA_BBOX[1]) - m; bx1, by1 = int(DATA_BBOX[2]) + m, int(DATA_BBOX[3]) + m
            wc, hc = bx1 - bx0, by1 - by0
            okf = np.isfinite(v)
            grid_fill = fill_grid(x[okf] - origin[0] - bx0, y[okf] - origin[1] - by0, v[okf], wc, hc, CAMP["line_spacing_m"], origin)

            def webp(g, a_, b_):
                rgba = turbo(np.clip((g - a_) / (b_ - a_), 0, 1)); rgba[..., 3] = np.where(np.isnan(g), 0, 1.0)
                bf = io.BytesIO(); Image.fromarray((rgba * 255).astype(np.uint8)).save(bf, "WEBP", quality=92, method=4)
                return "data:image/webp;base64," + base64.b64encode(bf.getvalue()).decode()
            filled = dict(w=wc, h=hc, x0=bx0, y0=by0, src_abs=webp(grid_fill, lo_a, hi_a))
            print(f"  relleno final {wc}x{hc}px, {len(filled['src_abs']) / 1e6:.2f} MB")
    return out, filled, cov


def height_maps(origin, limit_m):
    """Mapas de altura de toda la campaña (M1): altitud del avión, distancia al suelo y diferencia en los cruces.

    Usa los mismos puntos que height_map.png de airborne-survey-explorer (líneas seleccionadas, puntos válidos, sin
    cortes del GPS). limit_m: límite informativo de altura (radiometry.max_altitude_m); por encima se pinta de rojo.
    """
    fc = RUN / "m01_qc/step_1_scan/height_crossings.csv"
    if limit_m is None or not fc.exists():
        print("sin mapas de altura (falta height_crossings.csv o radiometry.max_altitude_m)")
        return None
    import matplotlib
    from matplotlib.colors import LinearSegmentedColormap
    from PIL import ImageDraw
    from pyproj import Transformer
    from src.m01_qc.flying_height import _load_segments
    sel = pd.read_csv(RUN / "m00_preparation/step_4_line_selection/line_selection.csv", dtype={"flight_id": str})
    segs = _load_segments(sel[sel.selected], RUN / "m00_preparation/step_1_prepare", Transformer.from_crs("EPSG:4326", EPSG, always_xy=True))
    p = pd.concat(segs.values(), ignore_index=True)
    back = Transformer.from_crs(EPSG, "EPSG:4326", always_xy=True)

    def world(e, n):
        x, y = merc(*back.transform(np.asarray(e), np.asarray(n))); return x - origin[0], y - origin[1]
    x, y = world(p.e, p.n)
    m = 12; x0, y0 = int(x.min()) - m, int(y.min()) - m
    gw, gh = int((x.max() + m - x0) / CELL) + 1, int((y.max() + m - y0) / CELL) + 1
    cell = ((y - y0) / CELL).astype(int) * gw + ((x - x0) / CELL).astype(int)

    def mean(v):
        ok = np.isfinite(v); c = np.bincount(cell[ok], minlength=gw * gh); s = np.bincount(cell[ok], v[ok], minlength=gw * gh)
        return np.where(c > 0, s / np.maximum(c, 1), np.nan).reshape(gh, gw)

    def thick(g):          # engrosa los puntos a 2 celdas (donde se tocan, queda el valor mayor)
        s = np.stack([np.roll(np.roll(g, i, 0), j, 1) for i in (0, 1) for j in (0, 1)])
        return np.where(np.isnan(s).all(0), np.nan, np.where(np.isnan(s), -np.inf, s).max(0))

    def png(rgba):
        buf = io.BytesIO(); Image.fromarray((rgba * 255).astype(np.uint8)).save(buf, "PNG", optimize=True)
        return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode()

    def paint(g, lo, hi, cmap):
        rgba = cmap(np.clip((np.nan_to_num(g, nan=lo) - lo) / (hi - lo), 0, 1)); rgba[..., 3] = np.where(np.isnan(g), 0, .95); return rgba

    h = p.h.to_numpy(float); hlo, hhi = np.percentile(h, [2, 98])
    fly = png(paint(thick(mean(h)), hlo, hhi, turbo))
    cl = p.clear.to_numpy(float); cl = np.where((cl > 0) & (cl < 1000), cl, np.nan); good = np.isfinite(cl)
    clo = float(np.nanpercentile(cl, 2)); chi = float(np.nanpercentile(cl, 99.9))
    rgba = paint(thick(mean(cl)), clo, limit_m, LinearSegmentedColormap.from_list("calm", HEIGHT_CALM))
    over = np.isfinite(thick(mean(np.where(good & (cl > limit_m), cl, np.nan))))        # rojo si algún punto de la celda supera el límite
    rgba[over] = (*[int(HEIGHT_RED[i:i + 2], 16) / 255 for i in (1, 3, 5)], 1)
    pct = 100 * float((cl[good] > limit_m).mean())

    # cruces: un círculo por cruce sobre la traza en gris (imagen con el triple de detalle)
    c = pd.read_csv(fc); a = c.height_diff_m.to_numpy(float); v = max(float(np.nanpercentile(np.abs(a), 98)), 1.0)
    cx, cy = world(c.easting, c.northing); k = 3; W_, H_ = int(gw * CELL), int(gh * CELL)
    im = Image.new("RGBA", (W_ * k, H_ * k)); dr = ImageDraw.Draw(im)
    tr = thick(mean(np.ones(len(p)))); g = np.zeros((*tr.shape, 4)); g[...] = (.88, .92, .90, 0); g[..., 3] = np.where(np.isnan(tr), 0, .30)
    im.paste(Image.fromarray((g * 255).astype(np.uint8)).resize(im.size, Image.NEAREST))
    r = .6 * CAMP["line_spacing_m"] / (40075016.686 * math.cos(math.radians((BBOX[1] + BBOX[3]) / 2)) / (2 ** Z * 256)) * k
    col = (matplotlib.colormaps["RdBu_r"](np.clip((a + v) / (2 * v), 0, 1)) * 255).astype(int)
    for i in np.argsort(np.abs(a)):          # los mayores, encima
        q = ((cx[i] - x0) * k, (cy[i] - y0) * k); dr.ellipse([q[0] - r, q[1] - r, q[0] + r, q[1] + r], fill=tuple(col[i]), outline=(10, 20, 24, 255))
    buf = io.BytesIO(); im.save(buf, "PNG", optimize=True)
    print(f"mapas de altura: {len(p)} puntos, {pct:.2f} % sobre {limit_m:g} m, {len(a)} cruces")
    return dict(x0=x0, y0=y0, w=gw * CELL, h=gh * CELL, limit=limit_m, pct=pct, calm=HEIGHT_CALM, red=HEIGHT_RED, n=int(good.sum()), ncross=len(a),
                med=float(np.median(np.abs(a))), flying=dict(lo=float(hlo), hi=float(hhi), src=fly), clear=dict(lo=clo, hi=chi, p50=float(np.nanmedian(cl)), src=png(rgba)),
                cross=dict(lo=-v, hi=v, src="data:image/png;base64," + base64.b64encode(buf.getvalue()).decode()))


def aircraft_motion(d, ralt_m, spd_kmh):
    """Altura sobre el terreno, alabeo y cabeceo para animar el avión (10 Hz, solo para dibujar).

    La altura es el radar sin negativos ni saltos aislados (más de 30 m respecto de la mediana de 10 s) y suavizada (1 s).
    Alabeo y cabeceo son los medidos por el sensor inercial (Roll, Pitch de los archivos MAG). El sensor da el cabeceo
    positivo con la nariz hacia abajo: se cambia el signo. A los dos se les resta el sesgo de montaje (mediana en vuelo).
    Salida: metros; grados, positivo = ala derecha abajo; grados, positivo = nariz arriba.
    """
    h = np.asarray(ralt_m, float); idx = np.arange(len(h))
    med = pd.Series(h).rolling(101, center=True, min_periods=1).median().to_numpy()
    good = np.isfinite(h) & (h >= 0) & (np.abs(h - med) <= 30)
    h = ndimage.gaussian_filter1d(np.interp(idx, idx[good], h[good]), 10) if good.any() else np.zeros(len(h))
    flying = np.nan_to_num(np.asarray(spd_kmh, float)) > 70

    def angle(col, sign, lim):
        v = sign * d[col].astype(float).interpolate(limit_direction="both").fillna(0).to_numpy()
        if flying.any():
            v = v - np.median(v[flying])
        return np.clip(ndimage.gaussian_filter1d(v, 5), -lim, lim)
    return h, angle("Roll", 1, 35), angle("Pitch", -1, 20)


def merge_sample(fid, date):
    """Cuatro filas seguidas (10 Hz) del archivo unido de M0, para la tarjeta de la escena 2.

    Se eligen sobre una línea y donde cambia la lectura del espectrómetro (1 Hz) entre la 2.ª y la 3.ª fila.
    """
    from src.m00_preparation.read_survey_nav import RALT_TO_M
    cols = ["M3clk", "Xdgps", "Ydgps", "Mag1", "Mag2", "Ralt", "Sk", "Su", "Sth"]
    d = pd.read_parquet(RUN / f"m00_preparation/step_1_prepare/{date}/flight_{fid}_prepared.parquet", columns=cols + ["M1clk", "M2clk", "line_valid"])
    t0 = float(d.M3clk.iloc[0]); full = np.isfinite(d[cols + ["M1clk", "M2clk"]].astype(float)).all(axis=1).to_numpy() & d.line_valid.fillna(False).to_numpy(bool)
    clk, m1, m2, spc = d.M3clk.to_numpy(float), d.M1clk.to_numpy(float), d.M2clk.to_numpy(float), d[["Sk", "Su", "Sth"]].to_numpy(float)
    for i in range(int(len(d) * .4), len(d) - 4):
        if (full[i:i + 4].all() and (np.abs(np.diff(clk[i:i + 4]) - 100) < 20).all() and (np.diff(m1[i:i + 4]) > 0).all()
                and m2[i] == m2[i + 1] != m2[i + 2] == m2[i + 3] and (spc[i + 1] != spc[i + 2]).all()):
            return [[round((v.M3clk - t0) / 1000, 1), round(v.Ydgps, 5), round(v.Xdgps, 5), round(v.Mag1, 1), round(v.Mag2, 1),
                     round(v.Ralt * RALT_TO_M), int(v.Sk), int(v.Su), int(v.Sth)] for v in d.iloc[i:i + 4].itertuples()]
    return []


def flight_data(fid, origin, nav):
    sel = pd.read_csv(RUN / "m00_preparation/step_4_line_selection/line_selection.csv", dtype={"flight_id": str})
    sel = sel[sel.flight_id == fid]
    date = sel.date.iloc[0]
    qc = pd.read_csv(RUN / "m01_qc/step_1_scan/qc_report.csv", dtype={"flight_id": str})
    qc = qc[qc.flight_id == fid].set_index("line_id")
    f = next((RUN / "m02_magnetics/data" / date).glob(f"flight_{fid}_m02.parquet"))
    d = pd.read_parquet(f, columns=["M3clk", "Xdgps", "Ydgps", "Xgps", "Ygps", "Zgps", "Ralt", "Mag1", "Mag2", "Mag1D", "Mag2D", "Sk", "BaseMag", "Diurnal", "Mag1_Diurnal", "IGRF", "Roll", "Pitch", "line_id", "line_valid"])
    d = d[np.isfinite(d.Xgps) & np.isfinite(d.Ygps)].reset_index(drop=True)
    from pyproj import Transformer
    from src.m00_preparation.read_survey_nav import RALT_TO_M
    from src.m01_qc.metrics import _cross_track_signed_m, _ground_speed_kmh
    tr = Transformer.from_crs("EPSG:4326", EPSG, always_xy=True)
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
    d["hgt"], d["rol"], d["pit"] = aircraft_motion(d, d.ralt_m, spd)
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
            tr = pyproj.Transformer.from_crs(EPSG, "EPSG:4326", always_xy=True)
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
    return dict(id=fid, date=date, n=len(d), merge=merge_sample(fid, date),
                x=[round(float(v - origin[0]), 1) for v in x], y=[round(float(v - origin[1]), 1) for v in y],
                z=[int(v) if np.isfinite(v) else 0 for v in d.Zgps.values], lid=lid.tolist(), ok=ok.tolist(),
                ralt=[round(float(v), 1) if np.isfinite(v) else None for v in d.ralt_m.values],
                xt=[round(float(v), 1) if np.isfinite(v) else None for v in d.xt.values],
                hgt=[round(float(v), 1) for v in d.hgt.values], rol=[round(float(v), 1) for v in d.rol.values],
                pit=[round(float(v), 1) for v in d.pit.values],
                spd=[round(float(v), 1) if np.isfinite(v) else None for v in d.spd.values],
                t=[round((float(v) - m0_) / 1000, 1) for v in d.M3clk.values], sk=[int(v) if np.isfinite(v) else None for v in d.Sk.values],
                bm=[round(float(v), 1) if np.isfinite(v) else None for v in d.BaseMag.values], dd=[round(float(v), 2) if np.isfinite(v) else None for v in d.Diurnal.values],
                md=[round(float(v), 1) if np.isfinite(v) else None for v in d.Mag1_Diurnal.values], ig=[round(float(v), 1) if np.isfinite(v) else None for v in d.IGRF.values],
                m1=[round(float(v), 1) if np.isfinite(v) else None for v in d.Mag1.values], m2=[round(float(v), 1) if np.isfinite(v) else None for v in d.Mag2.values],
                n1=[round(float(v), 3) if np.isfinite(v) else None for v in d.n1.values], n2=[round(float(v), 3) if np.isfinite(v) else None for v in d.n2.values], lines=lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--campaign", default="nisleg_2022", choices=sorted(CAMPAIGNS), help="entrada de CAMPAIGNS")
    ap.add_argument("--flights", nargs="+", default=None, help="dos vuelos para las escenas 2 a 7 (por defecto, los de la campaña)")
    ap.add_argument("--out", default=None, help="archivo de salida (por defecto <campaña>/index.html)")
    a = ap.parse_args()
    use_campaign(a.campaign)
    if a.out:
        global OUT
        OUT = Path(a.out)
    a.flights = a.flights or CAMP["flights"]
    print(f"campaña {a.campaign}: {RUN}")
    sys.path.insert(0, str(REPO))
    from src.m00_preparation.read_survey_nav import read_survey_nav
    nav = read_survey_nav(NAV)
    size, base, origin = basemap()
    poly = survey_polygon(nav, origin)
    stages, filled, cov = stage_images(size, origin, poly)
    m4 = m4_products(origin, filled)
    from src.m00_preparation.read_survey_nav import read_survey_thresholds
    thr = {k: float(v) for k, v in read_survey_thresholds(NAV).items() if isinstance(v, (int, float))}
    flights = [flight_data(f, origin, nav) for f in a.flights]
    import yaml, re
    c = yaml.safe_load((RUN / "config.yaml").read_text(encoding="utf-8"))
    heights = height_maps(origin, (c.get("radiometry") or {}).get("max_altitude_m"))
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
    tr2 = pyproj.Transformer.from_crs(EPSG, "EPSG:4326", always_xy=True)
    ties = sel_all[sel_all.selected & sel_all.line_id.astype(str).str.startswith("3")].groupby("line_id").n_valid_points.sum()
    partial_ties = set(int(i) for i in ties[ties < 0.5 * ties.median()].index)     # seleccionadas pero casi sin volar (ej. 30120)
    survey = []
    for _, n in nav.iterrows():
        lo, la = tr2.transform([n.E_start, n.E_end], [n.N_start, n.N_end]); px, py = merc(lo, la)
        survey.append(dict(id=int(n.line_id), p=[round(float(px[0] - origin[0]), 1), round(float(py[0] - origin[1]), 1), round(float(px[1] - origin[0]), 1), round(float(py[1] - origin[1]), 1)], flown=int(n.line_id) in chosen, partial=bool(int(n.line_id) in partial_ties)))
    mpp = 40075016.686 * math.cos(math.radians((BBOX[1] + BBOX[3]) / 2)) / (2 ** Z * 256)      # metros por píxel del mundo
    data = dict(w=size[0], h=size[1], mpp=round(mpp, 4), bbox=[round(v) for v in DATA_BBOX], base=base, stages=stages, filled=filled, cov=cov, poly=poly, thr=thr, navtxt=navtxt, survey=survey, cfg=cfg, flights=flights, cell=CELL, margin=MARGIN, m4=m4, heights=heights)
    html = (HERE / "template.html").read_text(encoding="utf-8").replace("/*DATA*/", "const DATA = " + json.dumps(data, separators=(",", ":")) + ";")
    html = (html.replace("__TITLE__", CAMP["title"]).replace("__CAMPAIGN_UP__", CAMP["title"].upper())
            .replace("__CAMPAIGN__", f'{CAMP["title"]}, {CAMP["place"]}'))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(html, encoding="utf-8")
    print("escrito", OUT, f"{len(html) / 1e6:.1f} MB")


if __name__ == "__main__":
    main()

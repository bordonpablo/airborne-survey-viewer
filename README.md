# Airborne Survey Viewer

Watch an airborne magnetic survey get processed, step by step.

Each campaign is one self-contained HTML page that walks through the processing chain: the flight,
line assignment and trimming, line selection, quality control, each magnetic correction as a map,
and the final anomaly, over a satellite base map.

**Live:** https://bordonpablo.github.io/airborne-survey-viewer/

| Campaign | Page |
|---|---|
| Mongolia 2022 (Nisleg) | [nisleg_2022/](https://bordonpablo.github.io/airborne-survey-viewer/nisleg_2022/) |

Mandalgobi 2019 is built locally only (`mandalgobi_2019/` is in `.gitignore`), not published.

The processing itself is done by [airborne-survey-explorer](https://github.com/bordonpablo/airborne-survey-explorer).
This repository only visualises its results.

## Scenes (Mongolia 2022)

0 Intro · 1 M0 survey plan (all planned lines and the survey outline from `TestSurveyNav.csv`) ·
2 M0 flight track · 3 M0 line numbers · 4 M0 trim · 5 M0 line selection (repeated lines compared) ·
6 M0 result: lines flown · 7 M1 quality control (live charts of height, cross-track, speed, GPS altitude,
magnetic field and noise of both sensors) ·
8 M1 height maps of the whole campaign (flying height, ground clearance, height difference at the crossings) ·
9 M2 corrections (one map per step) ·
10 M2 final anomaly (fill, clip, stack) ·
11 M4 gridding and products (gridded anomaly, RTP, analytic signal, horizontal gradient, vertical derivative,
tilt; one button each, with its own real-value scale). Scene 11 appears only if the run has `m04_gridding/`.
`#11,p=3` opens scene 11 on the fourth product, `#8,p=1` scene 8 on the ground clearance.

The "Settings used" card shows the parameters of the run, read from the run's `config.yaml` at build time.
Speed selector (0.25x to 2x, 0.5x by default, 2x in scene 7) at the bottom left.

Scene 2 shows the aircraft as a flat symbol. In scene 7 (quality control) it flies at its radar height above a flat ground, with a shadow and a
vertical line below it. The height is exaggerated (x20 by default; x1, x10, x20, x40). Roll and pitch are the ones
measured by the inertial sensor (`Roll`, `Pitch` of the MAG files) without their median offset; the heading comes from
the track. For drawing only, isolated radar jumps are removed and the values are smoothed; the text next to the slider
and the QC charts keep the original radar height.
*Height bars* leaves the flown height drawn as vertical bars: red above `radiometry.max_altitude_m`
(160 m), violet where the cross-track is outside its limit, red with a violet top for both, blue otherwise, grey off the
lines. The charts use the same colours; orange there is outside the band of the survey file but not above 160 m.
*Slow flight* (on by default in scene 7, except in *Play all*) plays at about 25 times real speed (the normal playback shows the whole flight in up to 26 s), both with the speed at 1x.
*Follow* puts the camera behind the aircraft and turns on Slow flight; drag the map to release it, scroll to zoom.

The height maps use the same points as `height_map.png` of airborne-survey-explorer (M1). In the ground clearance map,
red marks where the radar height is above `radiometry.max_altitude_m` (160 m). That limit is for information only; the
quality control uses the band of the survey file. Scene 8 appears only if the run has `m01_qc/step_1_scan/height_crossings.csv`.

URL shortcuts for checking a view: `#7` opens scene 7, `#10,stack` the stacked view,
`#9,k=7` the corrections scene at tie-line levelling,
`#10,fill=3` the final scene clipped to the covered area.
Map scale: always real nT, with the range of each step taken from its own values (2nd to 98th percentile).
The corrections scene shows only the map after each step (no change maps). No median or mean is subtracted.
Tie-line points outside the area covered by production lines are not drawn in the magnetic maps.
The filled final map is a thin-plate spline (minimum curvature) over cell means of the final anomaly,
evaluated only within 0.7 line spacings of the data and upsampled with a cubic interpolation.

## Rebuilding a page

The pages are built locally, because they read `runs/` of airborne-survey-explorer, which is not in git.

```
python build_viewer.py                                  # Nisleg 2022 (default)
python build_viewer.py --campaign mandalgobi_2019
python build_viewer.py --campaign nisleg_2022 --flights 00427 00428
```

- `template.html` is the page (HTML, CSS and JS), shared by all campaigns. `build_viewer.py` builds the
  data and embeds it, and writes `<campaign>/index.html`. A change in the template shows up in a
  campaign only when that campaign is rebuilt.
- Each campaign is one entry of `CAMPAIGNS` in `build_viewer.py` (run folder, survey file, flights for the
  scenes, map area, cell size). To add a campaign, add an entry and a card in `index.html`.
- airborne-survey-explorer is looked up next to this folder. For another location, set the
  `EXPLORER_REPO` environment variable.
- `cache/` holds the base-map tiles, downloaded on the first build (not in git).

## Credits

- Base map: [Sentinel-2 cloudless 2016](https://cloudless.eox.at) by EOX IT Services GmbH,
  contains modified Copernicus Sentinel data 2016, CC BY 4.0.

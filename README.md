# Kathmandu SAR Analysis, 2019–2025

Sentinel-1 radar analysis of Kathmandu Metropolitan City, Nepal, built in Google Earth Engine.

**Author:** Charan Bhattarai, 2026

## What it does

- Annual VV, VH and VV−VH composites for 2019–2025
- Backscatter change against 2019 and a seven-year VV trend
- Annual, seasonal and monthly statistics, including VV by land cover
- Candidate monsoon water/flood screening and a September 2024 event check
- Interactive explorer with legends, swipe comparison and an analysis panel

## Method

- Data: Sentinel-1 GRD, IW mode, descending pass, a single relative orbit
- Pre-processing: incidence-angle edge mask and 30 m focal mean in linear power
- Composites: temporal median, reported in dB
- Water screening: Random Forest on VV and VH, trained on JRC Global Surface Water labels, with slope and recurrence masks
- Ancillary data: ESA WorldCover 2021, SRTM

## Files

| Path | Purpose |
|---|---|
| `scripts/KTM_S1_explorer_app.js` | Interactive Earth Engine app |
| `scripts/KTM_S1_analysis_2019_2025.js` | Console, map and export script |
| `index.html`, `style.css`, `script.js` | Website for viewing and copying the code |

## Usage

1. Paste a script into the Earth Engine Code Editor.
2. Set the `ktm` boundary asset to one your account can read.
3. Click **Run**.

## Limitations

- Flood layers are unverified candidates, especially in built-up areas.
- Classifier accuracy measures agreement with JRC labels, not field accuracy.
- Backscatter change alone does not identify its cause.

## Acknowledgement

The water screening idea follows [Sentinel1-Flood-Finder](https://github.com/cordmaur/Sentinel1-Flood-Finder) by cordmaur, rewritten for Earth Engine. Contains Copernicus Sentinel data.

## License

MIT. See `LICENSE`.

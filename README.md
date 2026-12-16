# plot-alarm-budget

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25295624.svg)](https://doi.org/10.5281/zenodo.25295624)

Archived release v1.0.0: https://doi.org/10.5281/zenodo.25295624

Code, analysis plans, derived data and result files for the article

> Cao Vu Bui, Thien-Nhat-Quang Le. *Calibrating plot alerts against neighbouring plots: budget-capped near-real-time
> Sentinel-2 monitoring of tree crops.* Submitted to PeerJ Computer Science.

The proposed monitor (K4) calibrates each plot against the other plots of its site on the same dates and raises at most
`floor(alpha * n)` alarms per site and season. It is implemented in `src/monitors.py` (`drop_cusum`, `robust_z`,
`capped`). Every number, table and figure of the article is generated from `results/` by the scripts in `paper/`.

## Layout

| Path | Content |
|---|---|
| `src/monitors.py` | Drop score (common shock, standardisation, one-sided CUSUM, cross-sectional z), rules K0, K1, K2, K4, K4b, `nrt` wrappers |
| `src/rules_extra.py` | Label-free alternatives PD and NQ, and the Mondrian group labels |
| `src/build_series.py` | Coffee plot series from ViCoffee-S2 |
| `src/olive_select.py`, `src/vine_select.py` | Olive and vineyard parcel sets from the Portuguese LPIS declarations |
| `src/pt_prepare.py`, `src/pt_fetch.py`, `src/pt_series.py` | Olive cells, image selection from STAC metadata, parcel NDVI from the Planetary Computer, series |
| `src/vine_prepare.py`, `src/vine_fetch.py`, `src/vine_series.py` | The same for vineyards |
| `src/pilot.py`, `src/main.py`, `src/summarize_inject.py` | Pilot, main study (coffee, olives, injection) |
| `src/main_vine.py` | Confirmatory vineyard replication |
| `src/addendum_a1.py` ... `src/addendum_a4.py`, `src/diagnostics.py`, `src/selftest.py`, `src/design_sim.py`, `src/describe_baselines.py` | Post hoc and exploratory analyses, code checks and the design simulation |
| `paper/make_numbers.py`, `paper/make_fig_*.py`, `paper/figsrc/` | Numbers, tables and figures of the article |
| `results/` | All result files (`*.json`) and per-plot series and scores (`*.npz`) |
| `data_pt/`, `data_vine/` | Olive and vineyard cells, image jobs and parcels (geometry in EPSG:3763) |
| `plans/` | Analysis plans and addenda with their SHA-256 files, English translations of the plans written in Vietnamese, deviation log |

## Analysis plans

The plans in `plans/` were frozen before the corresponding data were analysed: the pilot plan (15 December 2026,
23:22:34 UTC+7), the main plan (23:38:20), the addenda A1-A4 and the vineyard plan (16 December 2026, 06:50:58). The
copies in `plans/` are for readers: sentences about the authors' internal working process were removed from a few of
them (marked at the top of each such file), so their hashes differ from the `.sha256` files, which refer to the
originals kept by the authors. The deviation log lists every change after freezing (D1-D8).

## Reproducing the results

Python 3.12; exact package versions in `requirements.lock.txt`. CPU only.

```
pip install -r requirements.lock.txt
export VICOFFEE_DIR=/path/to/ViCoffee-S2        # https://doi.org/10.17632/x72bs74bg6.3
export LPIS_DIR=/path/to/lpis_portugal          # fiboa PT declarations pt-2021/2022/2023/2025.parquet
python src/build_series.py                      # coffee series
python src/pilot.py && python src/main.py coffee
python src/olive_select.py && python src/pt_prepare.py && python src/pt_fetch.py 16 && python src/pt_series.py
python src/main.py pt && python src/main.py inject_coffee && python src/main.py inject_pt
python src/summarize_inject.py coffee && python src/summarize_inject.py pt
python src/vine_select.py && python src/vine_prepare.py && python src/vine_fetch.py 16 && python src/vine_series.py
python src/main_vine.py
python src/diagnostics.py; python src/addendum_a1.py; python src/addendum_a2.py; python src/addendum_a3.py; python src/addendum_a4.py
python src/selftest.py; python src/design_sim.py; python src/describe_baselines.py
cd paper && python make_numbers.py && python make_fig_results.py && python make_fig_map.py && python make_fig_examples.py
```

The per-plot series in `results/` allow the analyses to be rerun without reading any image. `pt_prepare.py` and
`vine_prepare.py` expect a STAC listing of Sentinel-2 L2A items for mainland Portugal (2021-2024, cloud cover below
70%) in `data_pt/items_2021_2024.json`; it is not included because of its size and can be rebuilt with
`pystac-client` from the Planetary Computer. In this archive the absolute paths of the authors' machine were replaced
by the environment variables above in `build_series.py`, `pt_prepare.py`, `vine_select.py`, `olive_select.py`,
`make_fig_map.py` and `make_fig_examples.py`; the analysis modules whose hashes are recorded in the plans
(`monitors.py`, `main.py`, `rules_extra.py`, `main_vine.py`) are unchanged.

## Data sources and licences

- ViCoffee-S2 (coffee polygons, Sentinel-2 series, blind visual check): Mendeley Data, CC BY 4.0,
  https://doi.org/10.17632/x72bs74bg6.3.
- Portuguese parcel declarations (IFAP), harmonised by fiboa: https://source.coop/fiboa/pt.
- Sentinel-2 Level-2A, Microsoft Planetary Computer; contains modified Copernicus Sentinel data (2021-2025).

Code: MIT licence (`LICENSE`). Derived data and result files: CC BY 4.0.

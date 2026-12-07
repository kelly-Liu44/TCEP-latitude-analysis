# TCEP latitude analysis

This project provides code to construct a global tropical cyclone-associated extreme precipitation (TCEP) dataset using the tropical cyclone precipitation feature (TCPF) approach. It applies frequency-weighted latitude-band decomposition to quantify how within-band intensity changes and latitudinal redistribution contribute to changes in mean TCEP intensity. The package includes processing and analysis scripts, plotting code, and derived source data for reproducing the manuscript results.

Version 1.2.0 adds latitude-band and percentile comparisons, event-weighted land–ocean decomposition, and a Figure 4 calculation entry point. [Revision workflow](docs/REVISION_WORKFLOW.md) gives commands and verified numerical anchors. The [Zenodo concept record](https://doi.org/10.5281/zenodo.22857799) identifies the software family; an archive for this version is not assumed to exist until independently verified.

## Start here

Python 3.10 or newer is required; the local validation uses Python 3.11.
Create and activate a virtual environment, then run from the repository root:

```bash
python -m pip install -e ".[figures,test]"
python -m pytest -q
python scripts/verify_release.py
python figures/run_all_figures.py
python scripts/06_build_supplementary_tables.py
python scripts/09_build_sensitivity_tables.py
python scripts/verify_revision.py
```

These commands use the included, full-precision CSV inputs. They do not require
the raw precipitation archive. Figures are regenerated in their numbered
`figures/` folders, and tables in `tables/`. The package contains one image per
manuscript figure; the default commands replace these outputs in place.
Cartopy may download public Natural Earth coastline files on first use.

Figure S1 is an author-supplied JPEG illustration; its original drawing code is
unavailable. The other eleven figures are supplied and regenerated as 600-dpi
PNGs using the bundled Lato fonts and the manuscript's plotting parameters.
To keep a separate output set or export other formats, specify these options:

```bash
python figures/run_all_figures.py --output-dir /path/to/figure-exports --formats pdf svg tif
python scripts/06_build_supplementary_tables.py --output-dir /path/to/table-exports
```

To render one figure:

```bash
python figures/run_all_figures.py --only Fig02
```

## Repository structure

```text
src/tcep/          reusable geometry, attribution, events and statistical methods
scripts/           numbered processing stages, audits and release verification
figures/           one image per figure, plotting scripts, captions, CSVs and fonts
tables/            full-precision table sources and readable reference tables
tests/             scientific unit tests and numerical regression checks
docs/              methods, data dictionary and reproduction workflow
metadata/          source hashes, expected numerical anchors and file checksums
.github/workflows/  automated tests for future pushes and pull requests
```

## Figures and tables

| Manuscript item | Folder | Content |
|---|---|---|
| Figure 1 | `figures/Fig01_global_trends` | Global/hemispheric intensity and mapped trends |
| Figure 2 | `figures/Fig02_latitude_decomposition` | Hemispheric latitude-band contributions |
| Figure 3 | `figures/Fig03_basin_intensity_trends` | Six basin intensity trends |
| Figure 4 | `figures/Fig04_basin_decomposition` | Basin latitude-band contributions |
| Figure S1 | `figures/FigS01_TCEP_definition` | Conceptual definition, original image |
| Figure S2 | `figures/FigS02_TCEP_identification` | MSWEP V2.8 Walaka identification example |
| Figure S3 | `figures/FigS03_poleward_shifts` | Track/event mean absolute latitude |
| Figure S4 | `figures/FigS04_intensity_distributions` | Conditional intensity distributions |
| Figure S5 | `figures/FigS05_land_ocean` | Land–ocean trends and decomposition |
| Figure S6 | `figures/FigS06_latitude_sensitivity` | Hemisphere comparison of Original, Uniform 5° and Uniform 10° bands |
| Figure S7 | `figures/FigS07_basin_sensitivity` | Basin component comparison with 95% intervals |
| Figure S8 | `figures/FigS08_bandwise_sensitivity` | Latitude-band contributions across all configurations |
| Table S1 | `tables/TableS01_latitude_decomposition` | Hemispheric contributions by latitude band |
| Table S2 | `tables/TableS02_basin_decomposition` | Basin-band components |
| Table S3 | `tables/TableS03_land_ocean` | Event-weighted surface contributions |
| Tables S4–S6 | `tables/TableS04_*` through `tables/TableS06_*` | P99/P95 climatology, hemispheric trends and band contributions |

## Reproduce from the input datasets

Obtain the historical **MSWEP V2.8** three-hourly 0.1° product and **IBTrACS V4**
from their providers. A newer MSWEP version or a revised track archive does not
constitute the same input dataset. The original analysis uses the IBTrACS
`v04r01` CSV. Raw archives, complete TCPF/extreme-cell catalogues and global
threshold fields are not redistributed in this repository.

[Full workflow](docs/WORKFLOW.md) gives the exact stage commands, input filename
conventions, nine documented replacement fields, intermediate filenames,
resource requirements and instructions for rendering independently generated
inputs. The processing entry point is:

```bash
python scripts/run_workflow.py --help
```

The complete raw-field calculation is storage- and computation-intensive.
It does not run as part of the quick start or automated tests. The included tests and `scripts/verify_release.py` check the supplied
inputs and numerical anchors without running the raw-field workflow.

## Data access, licenses and citation

- MSWEP V2.8: <https://www.gloh2o.org/mswep/>.
- IBTrACS V4: NOAA/NCEI,
  <https://doi.org/10.25921/82ty-9e16>.
- Original source code: [MIT](LICENSE).
- Precipitation-derived CSVs and figure products: see
  [DATA_LICENSE.md](DATA_LICENSE.md). The code license does not override MSWEP's
  non-commercial data terms.

Use [CITATION.cff](CITATION.cff) for software authorship and version information.

To build a ZIP of the public source tree, run `python scripts/build_release.py`.
The archive and its SHA256 digest are written to `dist/`; generated results,
raw archives, caches and local environment files are excluded. Creating this
archive does not publish it.

See [METHODS.md](docs/METHODS.md) and [DATA_DICTIONARY.md](docs/DATA_DICTIONARY.md)
for the implemented methods and source-data fields.

# Raw INMET data (not included)

`preprocess_inmet.py` rebuilds the daily series from the raw INMET archives. The archives are not distributed here. To rebuild the series:

1. Download the yearly archives (`2000.zip`, ..., `2025.zip`) from <https://portal.inmet.gov.br/dadoshistoricos> into this folder.
2. Run `python3 preprocess_inmet.py diario A002` (requires `numpy` and `pandas`). The result is written to `diario/vento_diario_A002.csv`.

Without the archives, `reproducibility/run_all.sh` skips this step automatically and uses the series stored in `application/goiania/data/`.

# Daily mean wind speed, station A002 (Goiânia, Goiás, Brazil)

Files (columns `date`, `wind_speed_daily_mean` in m/s, `n_hours` = number of hourly records used for the day):

* `goiania_daily_2021_2025.csv` - period used in the application of the paper;
* `goiania_daily_2016_2020.csv` - preceding five years, used in the sensitivity analysis;
* `goiania_daily_2001_2025_full.csv` - the whole record available for the station, used in the exploratory analysis.

## Provenance and processing

The series are daily means of the hourly wind speed recorded by the automatic weather station A002 (Goiânia) of the Brazilian National Institute of Meteorology (INMET), downloaded from <https://portal.inmet.gov.br/dadoshistoricos> (one compressed archive per year). The hourly records (UTC) were converted to local time (UTC-3) and averaged within each calendar day, using `Dados_INMET/preprocess_inmet.py` (days with too few hourly records are set to missing; see the script and its `--min_horas` option). Missing values are empty.

Source and access date: INMET, Banco de Dados Meteorológicos, station A002, accessed in November 2026.

## Terms of use

These files are derived data (daily aggregates), released under CC BY 4.0 (`LICENSE-DATA.md`). The raw hourly data are the property of INMET; when using these files please also acknowledge INMET as the source. The INMET pages do not state a license for the raw data, and the raw files are therefore not redistributed in this repository.

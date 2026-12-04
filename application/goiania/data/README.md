# Daily mean wind speed, station A002 (Goiânia, Goiás, Brazil)

Files (columns `date`, `wind_speed_daily_mean` in m/s, `n_hours` = number of hourly records used for the day):

* `goiania_daily_2021_2025.csv` - period used in the application of the paper;
* `goiania_daily_2016_2020.csv` - preceding five years, used in the sensitivity analysis;
* `goiania_daily_2001_2025_full.csv` - the whole record available for the station, used in the exploratory analysis.

## Provenance and processing

The series are daily means of the hourly wind speed recorded by the automatic weather station A002 (Goiânia) of the Brazilian National Institute of Meteorology (INMET), downloaded from <https://portal.inmet.gov.br/dadoshistoricos> (one compressed archive per year). The hourly records (UTC) were converted to local time (UTC-3) and averaged within each calendar day, using `Dados_INMET/preprocess_inmet.py` (days with too few hourly records are set to missing; see the script and its `--min_horas` option). Missing values are empty.

Source: Instituto Nacional de Meteorologia (INMET). Dados meteorologicos das estacoes de superficie. Available at: <https://portal.inmet.gov.br/>. Accessed in November 2026.

## Terms of use

The historical data published by INMET are public and may be used in academic research (INMET asks only that INMET be clearly identified as the source of the original data). In a written reply to the authors, INMET stated that the daily-mean series computed by the authors from the hourly records of station A002 is a derived product and that it found no restriction on its dissemination for scientific research, provided that the origin of the data is correctly indicated.

The derived files in this folder are therefore released under CC BY 4.0 (`LICENSE-DATA.md`). When using them, please cite the paper, this repository and the original source above. The raw hourly files are not redistributed here; they can be downloaded from the INMET portal (see `Dados_INMET/README.md`).

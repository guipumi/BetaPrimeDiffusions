#!/usr/bin/env python3
"""
preprocess_inmet.py -- le os zips do INMET (varios CSVs por zip, 8 linhas de cabecalho
descritivo), resume a qualidade da velocidade do vento por estacao/ano e gera medias diarias.

Uso (na pasta Dados_INMET):
  python3 preprocess_inmet.py resumo                  # tabelas de cobertura (resumo_estacao_ano.csv, resumo_estacao.csv)
  python3 preprocess_inmet.py diario A701 A801 ...    # series diarias por estacao -> diario/vento_diario_<COD>.csv
Opcoes: --shift=-3 (UTC -> hora local; 0 = dia UTC)  --min_horas=20
"""
import sys, os, io, re, glob, zipfile
import numpy as np, pandas as pd

SHIFT = -3
MIN_H = 20
args = [a for a in sys.argv[1:] if not a.startswith("--")]
for a in sys.argv[1:]:
    if a.startswith("--shift="): SHIFT = int(a.split("=")[1])
    if a.startswith("--min_horas="): MIN_H = int(a.split("=")[1])


def num(s):
    return pd.to_numeric(s.astype(str).str.strip().str.replace(",", ".", regex=False), errors="coerce")


def read_csv_bytes(raw):
    txt = raw.decode("latin1")
    lines = txt.splitlines()
    meta = {}
    for l in lines[:8]:
        parts = re.split(r"[;\t]", l)
        key = parts[0].strip().rstrip(":")
        val = next((p.strip() for p in parts[1:] if p.strip() != ""), "")
        meta[key] = val
    body = lines[8:]
    sep = ";" if body[0].count(";") >= body[0].count("\t") else "\t"
    df = pd.read_csv(io.StringIO("\n".join(body)), sep=sep, dtype=str, engine="c", on_bad_lines="skip")
    cols = list(df.columns)
    iw = [i for i, c in enumerate(cols) if re.search(r"VENTO.*VELOCIDADE", c, re.I)]
    if not iw:
        return meta, None
    d = df.iloc[:, 0].astype(str).str.replace("/", "-", regex=False)
    h = pd.to_numeric(df.iloc[:, 1].astype(str).str.replace(":", "", regex=False).str.slice(0, 2), errors="coerce")
    t = pd.to_datetime(d, format="%Y-%m-%d", errors="coerce") + pd.to_timedelta(h + SHIFT, unit="h")
    w = num(df.iloc[:, iw[0]])
    w[(w < 0)] = np.nan
    out = pd.DataFrame({"t": t, "w": w}).dropna(subset=["t"])
    return meta, out


def iter_files():
    for z in sorted(glob.glob("*.zip")):
        yr = int(re.search(r"(\d{4})", z).group(1))
        with zipfile.ZipFile(z) as zf:
            for n in zf.namelist():
                if n.lower().endswith(".csv"):
                    yield yr, n, zf.read(n)


def code_of(meta, name):
    c = meta.get("CODIGO (WMO)", "")
    return c if c else re.search(r"_([A-Z]\d{3})_", name).group(1)


if args and args[0] == "resumo":
    import time, pickle
    t0 = time.time(); BUDGET = 140
    os.makedirs("cache", exist_ok=True)
    for z in sorted(glob.glob("*.zip")):
        yr = int(re.search(r"(\d{4})", z).group(1))
        cf = f"cache/resumo_{yr}.csv"
        if os.path.exists(cf): continue
        if time.time() - t0 > BUDGET:
            print("tempo esgotado; rode novamente para continuar (pendente a partir de", yr, ")"); sys.exit(0)
        rows = []
        with zipfile.ZipFile(z) as zf:
            for n in zf.namelist():
                if not n.lower().endswith(".csv"): continue
                meta, d = read_csv_bytes(zf.read(n))
                if d is None: print("sem coluna de vento:", yr, n); continue
                dd = d.assign(day=d.t.dt.floor("D")).groupby("day").w.count()
                valid_days = int((dd >= MIN_H).sum())
                yr_days = 366 if yr % 4 == 0 else 365
                rows.append(dict(ano=yr, codigo=code_of(meta, n), estacao=meta.get("ESTAÇÃO", meta.get("ESTACAO", "")), uf=meta.get("UF", ""),
                    lat=meta.get("LATITUDE", ""), lon=meta.get("LONGITUDE", ""), inicio=d.t.min().date(), fim=d.t.max().date(),
                    horas_validas=int(d.w.notna().sum()), frac_horas=round(d.w.notna().sum() / (24 * yr_days), 3), dias_validos=valid_days,
                    frac_dias_ano=round(valid_days / yr_days, 3), media=round(d.w.mean(), 3), dp=round(d.w.std(), 3)))
        pd.DataFrame(rows).to_csv(cf, index=False)
        print(yr, "ok", len(rows), "estacoes", round(time.time() - t0), "s", flush=True)
    R = pd.concat([pd.read_csv(f, dtype={"lat": str, "lon": str}) for f in sorted(glob.glob("cache/resumo_*.csv"))]).sort_values(["codigo", "ano"])
    R.to_csv("resumo_estacao_ano.csv", index=False)
    S = R.groupby("codigo").agg(estacao=("estacao", "last"), uf=("uf", "last"), lat=("lat", "last"), lon=("lon", "last"),
                                anos=("ano", "nunique"), primeiro=("ano", "min"), ultimo=("ano", "max"),
                                dias_validos=("dias_validos", "sum"), media_frac_dias=("frac_dias_ano", "mean"),
                                min_frac_dias=("frac_dias_ano", "min"), media_vento=("media", "mean"), dp_vento=("dp", "mean")).reset_index()
    S["span_anos"] = S.ultimo - S.primeiro + 1
    S["cobertura_total"] = (S.dias_validos / (S.span_anos * 365.25)).round(3)
    S["cv"] = (S.dp_vento / S.media_vento).round(2)
    S = S.sort_values("cobertura_total", ascending=False)
    S.to_csv("resumo_estacao.csv", index=False)
    print("RESUMO COMPLETO:", len(S), "estacoes")
elif args and args[0] == "diario":
    codes = args[1:]
    os.makedirs("diario", exist_ok=True)
    acc = {c: [] for c in codes}
    for z in sorted(glob.glob("*.zip")):
        with zipfile.ZipFile(z) as zf:
            for n in zf.namelist():
                m_ = re.search(r"_([A-Z]\d{3})_", os.path.basename(n))
                if n.lower().endswith(".csv") and m_ and m_.group(1) in acc:
                    meta, d = read_csv_bytes(zf.read(n))
                    if d is not None:
                        acc[m_.group(1)].append(d)
    for c, lst in acc.items():
        if not lst:
            print(c, "nao encontrado"); continue
        d = pd.concat(lst).dropna(subset=["w"])
        d = d.assign(day=d.t.dt.floor("D")).groupby("day").w.agg(["mean", "count"])
        d.loc[d["count"] < MIN_H, "mean"] = np.nan
        cal = pd.date_range(d.index.min(), d.index.max(), freq="D")
        d = d.reindex(cal)
        out = pd.DataFrame({"date": cal.strftime("%Y-%m-%d"), "wind_speed_daily_mean": d["mean"].values, "n_hours": d["count"].fillna(0).astype(int).values})
        out.to_csv(f"diario/vento_diario_{c}.csv", index=False)
        print(c, "dias:", len(out), "validos:", int(out.wind_speed_daily_mean.notna().sum()), out.date.iloc[0], "->", out.date.iloc[-1])
else:
    print(__doc__)

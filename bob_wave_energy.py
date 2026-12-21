"""
Long-term wave-energy resource of the Bangladesh coast (northern Bay of Bengal)
from ERA5 (1980-2025), with a finite-depth correction of the wave-power formula.

Data sources (no API key needed):
  * ERA5 wave parameters (significant wave height of combined wind waves and
    swell, mean wave period, peak wave period, mean wave direction), hourly,
    0.5 deg grid, served by the Open-Meteo Historical Marine API
    (model "era5_ocean"):  https://marine-api.open-meteo.com/v1/marine
    Original data: Copernicus Climate Change Service, ERA5 hourly data on single
    levels, doi:10.24381/cds.adbb2d47.
  * Depth: NOAA ETOPO 2022 15 arc-second global relief model
    (doi:10.25921/fd45-gt74), via NOAA CoastWatch ERDDAP, dataset
    ETOPO_2022_v1_15s.

Usage:
    pip install numpy pandas scipy matplotlib
    python bob_wave_energy.py            # downloads (cached) and analyses
Outputs go to ./data (raw downloads) and ./results (CSV tables and PNG figures).
Every number in the paper comes from the CSV files written here.
"""
import os, json, time, urllib.request
import numpy as np
import pandas as pd
from scipy import stats

RHO, G = 1025.0, 9.81
YEARS = (1980, 2025)
DATA, OUT = "data", "results"
os.makedirs(DATA, exist_ok=True); os.makedirs(OUT, exist_ok=True)

# ERA5 0.5-deg grid nodes along the Bangladesh coast, west to east, nearshore
# to offshore. Names give the nearest coastal landmark.
SITES = {
    "S1":  ("Sundarbans shelf",        21.5, 89.5),
    "S2":  ("Kuakata nearshore",       21.5, 90.0),
    "S3":  ("Meghna estuary mouth",    21.5, 90.5),
    "S4":  ("Kutubdia nearshore",      21.5, 91.5),
    "S5":  ("Cox's Bazar nearshore",   21.0, 92.0),
    "S6":  ("Teknaf / St Martin's",    20.5, 92.0),
    "S7":  ("Kuakata mid-shelf",       21.0, 90.0),
    "S8":  ("Chattogram mid-shelf",    21.0, 91.5),
    "S9":  ("Outer shelf",             20.5, 90.5),
    "S10": ("Deep-water reference",    19.0, 90.5),
}
MONSOON = [6, 7, 8, 9]          # June-September (south-west monsoon)


# ----------------------------------------------------------------- download
def fetch(url, path, tries=5):
    if os.path.exists(path):
        return open(path, "rb").read()
    for t in range(tries):
        try:
            b = urllib.request.urlopen(url, timeout=300).read()
            open(path, "wb").write(b)
            return b
        except Exception as e:                       # rate limit / network
            print("retry", url[:80], e); time.sleep(30 * (t + 1))
    raise RuntimeError("download failed: " + url)


def load_site(key, lat, lon):
    frames = []
    for y0 in range(YEARS[0], YEARS[1] + 1, 10):
        y1 = min(y0 + 9, YEARS[1])
        url = ("https://marine-api.open-meteo.com/v1/marine?"
               f"latitude={lat}&longitude={lon}&start_date={y0}-01-01&end_date={y1}-12-31"
               "&hourly=wave_height,wave_period,wave_peak_period,wave_direction"
               "&models=era5_ocean&timezone=GMT")
        d = json.loads(fetch(url, f"{DATA}/{key}_{y0}.json"))
        assert abs(d["latitude"] - lat) < 0.01 and abs(d["longitude"] - lon) < 0.01
        h = d["hourly"]
        frames.append(pd.DataFrame({
            "hs": h["wave_height"], "te": h["wave_period"], "tp": h["wave_peak_period"],
            "dir": h["wave_direction"]}, index=pd.to_datetime(h["time"])))
    df = pd.concat(frames).astype(float)
    return df[~df.index.duplicated()]


def load_depths():
    url = ("https://coastwatch.pfeg.noaa.gov/erddap/griddap/ETOPO_2022_v1_15s.csv?"
           "z%5B(17.75):4:(22.75)%5D%5B(87.75):4:(92.75)%5D")
    fetch(url, f"{DATA}/etopo2022_1min.csv")
    return pd.read_csv(f"{DATA}/etopo2022_1min.csv", skiprows=[1])


# ------------------------------------------------------------------ physics
def wavenumber(T, h):
    """Solve the linear dispersion relation w^2 = g k tanh(k h) (Newton)."""
    w = 2 * np.pi / np.asarray(T, float)
    h = np.asarray(h, float)
    k = w**2 / G / np.sqrt(np.tanh(w**2 * h / G))   # Eckart-type start
    for _ in range(50):
        f = G * k * np.tanh(k * h) - w**2
        df = G * np.tanh(k * h) + G * k * h / np.cosh(k * h)**2
        k = k - f / df
    return k


def group_velocity(T, h):
    np.seterr(over="ignore")
    k = wavenumber(T, h)
    w = 2 * np.pi / np.asarray(T, float)
    c = w / k
    kh = k * h
    return 0.5 * c * (1 + 2 * kh / np.sinh(2 * kh))


def power_deep(hs, te):
    """Deep-water wave power, kW/m:  rho g^2 Hs^2 Te / (64 pi)."""
    return RHO * G**2 * hs**2 * te / (64 * np.pi) / 1000


def power_finite(hs, te, h):
    """Finite-depth wave power, kW/m:  (rho g Hs^2 / 16) * cg(Te, h)."""
    return RHO * G * hs**2 / 16 * group_velocity(te, h) / 1000


# -------------------------------------------------------------- statistics
def mann_kendall(y):
    """Mann-Kendall test (no ties correction needed for continuous data).
    Returns Sen's slope (units/yr), Z and two-sided p."""
    y = np.asarray(y, float); n = len(y)
    s = sum(np.sign(y[j] - y[i]) for i in range(n - 1) for j in range(i + 1, n))
    var = n * (n - 1) * (2 * n + 5) / 18
    z = (s - np.sign(s)) / np.sqrt(var) if s != 0 else 0.0
    p = 2 * (1 - stats.norm.cdf(abs(z)))
    slopes = [(y[j] - y[i]) / (j - i) for i in range(n - 1) for j in range(i + 1, n)]
    return np.median(slopes), z, p


def main():
    etopo = load_depths()
    rows, monthly, annual, hourly = [], {}, {}, {}
    for key, (name, lat, lon) in SITES.items():
        df = load_site(key, lat, lon).loc[f"{YEARS[0]}":f"{YEARS[1]}"]
        df = df.dropna(subset=["hs", "te"])
        node = etopo[(abs(etopo.latitude - lat) < 0.01) & (abs(etopo.longitude - lon) < 0.01)].z.iloc[0]
        box = etopo[(abs(etopo.latitude - lat) <= 0.25) & (abs(etopo.longitude - lon) <= 0.25)].z
        sea = box[box < 0]
        h = -node if node < 0 else -sea.median()        # depth at node (m)
        h_lo, h_hi = -sea.quantile(0.75), -sea.quantile(0.25)   # interquartile depth in cell
        df["p_dw"] = power_deep(df.hs, df.te)
        df["p_fd"] = power_finite(df.hs, df.te, h)
        p_lo = power_finite(df.hs, df.te, h_lo).mean()
        p_hi = power_finite(df.hs, df.te, h_hi).mean()
        hourly[key] = df
        mon = df.p_fd.groupby(df.index.month).mean()
        monthly[key] = mon
        ann = df.groupby(df.index.year).agg(hs=("hs", "mean"), te=("te", "mean"),
                                            p_fd=("p_fd", "mean"), p_dw=("p_dw", "mean"))
        annual[key] = ann
        e_total = df.p_fd.sum()
        mons = df.index.month.isin(MONSOON)
        seas = {s: df.p_fd[df.index.month.isin(m)].mean() for s, m in
                {"DJF": [12, 1, 2], "MAM": [3, 4, 5], "JJA": [6, 7, 8], "SON": [9, 10, 11]}.items()}
        s_hs, z_hs, p_hs = mann_kendall(ann.hs.values)
        s_p, z_p, p_p = mann_kendall(ann.p_fd.values)
        s_p2, _, p_p2 = mann_kendall(ann.p_fd.loc[1992:].values)
        s_h2, _, p_h2 = mann_kendall(ann.hs.loc[1992:].values)
        lin = stats.linregress(ann.index.values, ann.p_fd.values)
        rows.append(dict(
            site=key, name=name, lat=lat, lon=lon, depth_m=round(h, 1),
            depth_iqr_m=f"{h_lo:.0f}-{h_hi:.0f}", sea_frac_cell=round(len(sea) / len(box), 2),
            n_hours=len(df), hs_mean=df.hs.mean(), hs_p99=df.hs.quantile(0.99), hs_max=df.hs.max(),
            te_mean=df.te.mean(), tp_mean=df.tp.mean(),
            P_deep=df.p_dw.mean(), P_finite=df.p_fd.mean(),
            corr_pct=100 * (df.p_dw.mean() / df.p_fd.mean() - 1),       # deep-water over/under-estimate
            P_finite_cellIQR=f"{min(p_lo, p_hi):.2f}-{max(p_lo, p_hi):.2f}",
            P_monsoon=df.p_fd[mons].mean(), P_dry=df.p_fd[~mons].mean(),
            monsoon_energy_share=100 * df.p_fd[mons].sum() / e_total,
            P_p50=df.p_fd.quantile(0.5), P_p90=df.p_fd.quantile(0.9),
            frac_P_gt_5=100 * (df.p_fd > 5).mean(),
            COV=df.p_fd.std() / df.p_fd.mean(),
            MVI=(mon.max() - mon.min()) / df.p_fd.mean(),
            SVI=(max(seas.values()) - min(seas.values())) / df.p_fd.mean(),
            AVI_cov_annual=ann.p_fd.std() / ann.p_fd.mean(),
            hs_sen_cm_dec=100 * 10 * s_hs, hs_mk_p=p_hs,
            P_sen_kW_dec=10 * s_p, P_sen_pct_dec=100 * 10 * s_p / ann.p_fd.mean(), P_mk_p=p_p,
            P_ols_kW_dec=10 * lin.slope,
            P_sen_pct_dec_1992=100 * 10 * s_p2 / ann.p_fd.loc[1992:].mean(), P_mk_p_1992=p_p2,
            hs_sen_cm_dec_1992=100 * 10 * s_h2, hs_mk_p_1992=p_h2,
            P_step_pct=100 * (ann.p_fd.loc[1992:].mean() / ann.p_fd.loc[:1990].mean() - 1),
            dir_monsoon=float(np.degrees(np.angle(np.mean(np.exp(1j * np.radians(df.dir[mons].dropna()))))) % 360),
        ))
    res = pd.DataFrame(rows)
    res.to_csv(f"{OUT}/site_summary.csv", index=False, float_format="%.4g")
    pd.DataFrame(monthly).to_csv(f"{OUT}/monthly_mean_power_kWm.csv", float_format="%.4g")
    pd.concat(annual, axis=1).to_csv(f"{OUT}/annual_means.csv", float_format="%.4g")

    # Correction table vs depth and Te for Hs-independent ratio (deep / finite)
    Ts = np.array([5, 6, 7, 8, 9, 10, 12]); hs_ = np.array([5, 10, 15, 20, 30, 50, 100])
    tab = pd.DataFrame(100 * (power_deep(1, Ts[None, :]) /
                              power_finite(1, Ts[None, :], hs_[:, None]) - 1),
                       index=pd.Index(hs_, name="depth_m"), columns=[f"Te={t}s" for t in Ts])
    tab.to_csv(f"{OUT}/deepwater_error_table_pct.csv", float_format="%.1f")

    # Hourly-level error statistics: how often the deep-water formula is off by >10 %
    err = []
    for key, df in hourly.items():
        e = 100 * (df.p_dw / df.p_fd - 1)
        err.append(dict(site=key, err_median=e.median(), err_p10=e.quantile(0.1),
                        err_p90=e.quantile(0.9), pct_hours_absErr_gt10=100 * (e.abs() > 10).mean(),
                        err_monsoon_energy_weighted=100 * (df.p_dw[df.index.month.isin(MONSOON)].sum() /
                                                           df.p_fd[df.index.month.isin(MONSOON)].sum() - 1)))
    pd.DataFrame(err).to_csv(f"{OUT}/hourly_error_stats.csv", index=False, float_format="%.3g")

    # Joint Hs-Te energy distribution at one representative nearshore site
    df = hourly["S5"]
    hb = np.arange(0, df.hs.max() + 0.5, 0.5); tb = np.arange(np.floor(df.te.min()), df.te.max() + 1, 1)
    occ, _, _ = np.histogram2d(df.hs, df.te, [hb, tb])
    en, _, _ = np.histogram2d(df.hs, df.te, [hb, tb], weights=df.p_fd)
    pd.DataFrame(100 * occ / occ.sum(), index=hb[:-1], columns=tb[:-1]).to_csv(f"{OUT}/S5_occurrence_pct.csv", float_format="%.3f")
    pd.DataFrame(100 * en / en.sum(), index=hb[:-1], columns=tb[:-1]).to_csv(f"{OUT}/S5_energy_pct.csv", float_format="%.3f")

    import pickle; pickle.dump((hourly, monthly, annual, res, tab), open(f"{OUT}/cache.pkl", "wb"))
    print(res.to_string())


if __name__ == "__main__":
    main()

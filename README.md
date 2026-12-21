# Wave Energy Resource Assessment for the Bangladesh Coast

**Independent study, December 2026 · Md. Mahamudul Hasan Rabby** (B.Sc. Naval Architecture & Marine Engineering, BUET) · ORCID [0009-0009-3074-9163](https://orcid.org/0009-0009-3074-9163)

How much wave power reaches the Bangladesh coast, how does it change through the year and over 46 years, and how wrong is the simple "deep-water" formula that most earlier Bangladesh studies used on this shallow shelf?

This repository has the Python code, the result tables and the figures. A short summary report is in [`docs/summary_report.pdf`](docs/summary_report.pdf).

---

## The question in plain words

Wave power (kW per metre of wave front) is usually estimated with a shortcut formula, **P ≈ 0.49 · Hs² · Te**, where Hs is the wave height and Te is the wave period. That shortcut assumes **deep water**. Much of the Bangladesh shelf is only 5–30 m deep. In shallow water the wave energy travels at a different speed, so the shortcut can give the wrong answer.

I used 46 years of hourly wave data (1980–2025) at 10 points from the Sundarbans to Teknaf, worked out the wave power both ways, and compared them.

## Data (all free and public)

| Data | Source | Used for |
|---|---|---|
| Hourly wave height, period, direction, 1980–2025 | ERA5 reanalysis (ECMWF), through the [Open-Meteo Marine API](https://open-meteo.com/en/docs/marine-weather-api) | wave power |
| Seabed depth | NOAA [ETOPO 2022](https://www.ncei.noaa.gov/products/etopo-global-relief-model) (15 arc-second), through NOAA CoastWatch ERDDAP | depth at each point |

That gives 403,248 hours of data at each of the 10 points.

## Method (short version)

1. **Deep-water power:** P_deep = ρg²Hs²Te / (64π) ≈ 0.49 Hs²Te.
2. **Depth-aware power:** P = (ρgHs²/16) · cg. The energy speed cg comes from the linear-wave dispersion relation ω² = gk·tanh(kh), solved for every hour with Newton's method.
3. **Error of the shortcut:** ε = 100 · (P_deep / P_finite − 1).
4. **Year-round and long-term behaviour:** monthly means, monsoon share, variability indices (COV, MVI), and Mann–Kendall trend tests with Sen's slope.

## Key results

![Depth and error of the deep-water formula](figures/fig2_depth_error.png)

- At 14–20 m depth (Kutubdia, Cox's Bazar), the deep-water shortcut gives **about 15% too little power**. At these two points the error is above 10% in about 89% of all hours.
- At the very shallow river-mouth points (5–6 m), the error flips sign: the shortcut gives 4–7% too much. In deep water (1,779 m) the two methods agree exactly, which is a useful check on the code.
- Mean wave power on the shelf is **6–10 kW/m** (12 kW/m in deep water). That is lower than the 10–30 kW/m often quoted in reviews.

![Monthly wave power](figures/fig3_monthly.png)

- About **60–63% of the year's wave energy arrives in the monsoon (June–September)**. Power varies strongly from month to month (MVI ≈ 1.8–1.9), so a device would need storage or a backup supply.

![Long-term trends](figures/fig4_trends.png)

- Over 1980–2025 there is **no significant trend**. But the record has a step of +7 to +12% around 1991, which is most likely when ERA5 began to use satellite wave data. For 1992–2025 alone, wave power falls by about **4–5% per decade** at every point (p < 0.001).

## How to rerun it

```bash
git clone https://github.com/mahamudhasan09/bay-of-bengal-wave-energy-assessment.git
cd bay-of-bengal-wave-energy-assessment
pip install -r requirements.txt
python bob_wave_energy.py     # downloads the data into data/ (about 45 MB) and writes results/
python make_figures.py        # makes the figures in figures/
```

The first run takes some minutes because it downloads 46 years of hourly data. Later runs use the saved copy in `data/`. It also runs in Google Colab.

`find_grid_points.py` is the small helper I used to pick the 10 points (it checks the depth and whether each ERA5 grid cell is sea).

## Files

| File | What it does |
|---|---|
| `bob_wave_energy.py` | downloads the data, computes wave power both ways, statistics and trends |
| `make_figures.py` | makes Figures 1–5 |
| `find_grid_points.py` | helper for choosing the grid points |
| `results/*.csv` | result tables (site summary, monthly means, annual means, error tables) |
| `figures/*.png` | figures |
| `docs/summary_report.pdf` | 3-page summary |

## Limitations

- ERA5 has a coarse grid (0.5°, about 55 km), so it smooths the coast and cannot see small bays or islands.
- The calculation uses one period to stand for a mix of waves (the standard bulk method), not a full spectrum.
- The results are not yet checked against buoy measurements, because there are no long public buoy records on the Bangladesh shelf.
- Next steps: a detailed coastal wave model (SWAN) and checks against satellite or buoy data.

## Main references

- Hersbach et al. (2020), *The ERA5 global reanalysis*, Q. J. R. Meteorol. Soc. 146, 1999–2049.
- Dean & Dalrymple (1991), *Water Wave Mechanics for Engineers and Scientists*, World Scientific.
- IEC TS 62600-101 (2015), *Wave energy resource assessment and characterization*.
- Cornett (2008), A global wave energy resource assessment, ISOPE.
- Das, Islam & Shazeeb (2021), J. Marine Science and Application 20, 248–267.
- NOAA NCEI (2022), ETOPO 2022 15 Arc-Second Global Relief Model.

## Use of AI tools

I used Claude (Anthropic) to help write the data-processing code and the text. I checked the code and results and take responsibility for them.

## License

Code: MIT License (see `LICENSE`). ERA5 data © ECMWF / Copernicus (CC-BY 4.0); ETOPO 2022 is public domain.

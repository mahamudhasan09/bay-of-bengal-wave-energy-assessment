"""Figures for the paper. Run after bob_wave_energy.py (reads results/cache.pkl)."""
import pickle, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys; sys.path.insert(0, ".")
from bob_wave_energy import power_deep, power_finite, mann_kendall, SITES, OUT, DATA

C = ["#257de0", "#f47230", "#00b894", "#f2a600"]
INK, INK2, GRID = "#191919", "#666666", "#e3e3e3"
plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.edgecolor": INK2,
                     "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
                     "lines.linewidth": 2, "savefig.dpi": 300, "legend.frameon": False})
hourly, monthly, annual, res, tab = pickle.load(open(f"{OUT}/cache.pkl", "rb"))
REP = ["S3", "S5", "S7", "S10"]

# Fig 1: site map on ETOPO 2022 bathymetry
et = pd.read_csv(f"{DATA}/etopo2022_1min.csv", skiprows=[1])
Z = et.pivot(index="latitude", columns="longitude", values="z")
fig, ax = plt.subplots(figsize=(6.3, 4.6))
depth = (-Z).clip(lower=0)
lv = [0, 10, 20, 50, 100, 200, 500, 1000, 2000, 3000]
cf = ax.contourf(Z.columns, Z.index, depth.where(Z < 0), levels=lv, cmap="Blues",
                 norm=matplotlib.colors.BoundaryNorm(lv, 256))
ax.contourf(Z.columns, Z.index, Z.where(Z >= 0), levels=[0, 1e4], colors=["#ebe6dc"])
ax.contour(Z.columns, Z.index, Z, levels=[0], colors=INK2, linewidths=0.6)
cs = ax.contour(Z.columns, Z.index, -Z, levels=[20, 50, 200], colors="#ffffff", linewidths=0.6)
ax.clabel(cs, fmt="%d m", fontsize=6)
for k, (n, la, lo) in SITES.items():
    ax.plot(lo, la, "o", ms=6, mfc="#f47230", mec="white", mew=1.2)
    ax.annotate(k, (lo, la), xytext=(4, 3), textcoords="offset points", fontsize=8, color=INK,
                fontweight="bold")
cb = fig.colorbar(cf, ax=ax, shrink=0.85); cb.set_label("Water depth (m)")
ax.set_xlabel("Longitude (°E)"); ax.set_ylabel("Latitude (°N)"); ax.grid(False)
ax.set_xlim(88, 92.75); ax.set_ylim(18, 22.75); ax.set_aspect("equal")
fig.tight_layout(); fig.savefig(f"{OUT}/fig1_sites.png"); plt.close(fig)

# Fig 2: deep-water formula error vs depth for several Te, with site means
h = np.logspace(np.log10(2), np.log10(200), 300)
fig, ax = plt.subplots(figsize=(6.3, 3.4))
for i, T in enumerate([6, 8, 10, 12]):
    e = 100 * (power_deep(1, T) / power_finite(1, T, h) - 1)
    ax.plot(h, e, color=C[i], label=f"$T_e$ = {T} s")
for _, r in res[res.site != "S10"].iterrows():
    ax.plot(r.depth_m, r.corr_pct, "D", ms=7, mfc=INK, mec="white", mew=1.2, zorder=5)
    off = {"S6": (-4, -14), "S7": (-16, 6), "S8": (4, 6), "S9": (4, -12), "S3": (-14, 6), "S1": (4, 5)}.get(r.site, (5, -10))
    ax.annotate(r.site, (r.depth_m, r.corr_pct), xytext=off, textcoords="offset points", fontsize=7, color=INK)
ax.plot([], [], "D", ms=6, mfc=INK, mec="white", label="Site, 46-yr mean (ERA5)")
ax.axhline(0, color=INK2, lw=0.8)
ax.set_xscale("log"); ax.set_xlabel("Water depth h (m)")
ax.set_xlim(3, 200); ax.set_ylim(-25, 60)
ax.set_xticks([3, 5, 10, 20, 50, 100, 200]); ax.set_xticklabels(["3", "5", "10", "20", "50", "100", "200"])
ax.set_ylabel("Deep-water formula error (%)\n$100(P_{deep}/P_{finite}-1)$")
ax.legend(loc="upper right", fontsize=7, ncol=1)
fig.tight_layout(); fig.savefig(f"{OUT}/fig2_depth_error.png"); plt.close(fig)

# Fig 3: monthly mean finite-depth power at representative sites
fig, ax = plt.subplots(figsize=(6.3, 3.2))
m = np.arange(1, 13)
for i, k in enumerate(REP):
    ax.plot(m, monthly[k].values, "-o", ms=4, color=C[i], label=f"{k} {SITES[k][0]}")
ax.set_xticks(m); ax.set_xticklabels(list("JFMAMJJASOND"))
ax.set_ylabel("Mean wave power $P$ (kW/m)"); ax.set_xlim(0.7, 12.8)
ax.legend(loc="upper left", fontsize=7)
fig.tight_layout(); fig.savefig(f"{OUT}/fig3_monthly.png"); plt.close(fig)

# Fig 4: annual means 1980-2025 with Sen slope
fig, axs = plt.subplots(2, 2, figsize=(6.3, 5.0), sharex=True)
for i, (k, ax) in enumerate(zip(REP, axs.flat)):
    a = annual[k]; y = a.index.values; p = a.p_fd.values
    s, z, pv = mann_kendall(p)
    ax.plot(y, p, color=C[i], lw=1.5)
    icpt = np.median(p - s * (y - y[0]))
    ax.plot(y, icpt + s * (y - y[0]), "--", color=INK2, lw=1)
    y2 = y[y >= 1992]; p2 = p[y >= 1992]
    s2, _, pv2 = mann_kendall(p2)
    i2 = np.median(p2 - s2 * (y2 - y2[0]))
    ax.plot(y2, i2 + s2 * (y2 - y2[0]), "-", color=INK, lw=1.2)
    ax.set_title(f"{k} {SITES[k][0]}\n- - 1980-2025: {100*10*s/p.mean():+.1f}% per decade (p = {pv:.2f})\n"
                 f"— 1992-2025: {100*10*s2/p2.mean():+.1f}% per decade (p {'< 0.001' if pv2 < 0.001 else '= %.3f' % pv2})", fontsize=7, color=INK)
    ax.axvspan(1980, 1991.5, color="#f2f2f2", zorder=0)
    ax.set_ylim(0, p.max() * 1.25)
for ax in axs[:, 0]: ax.set_ylabel("Annual mean P (kW/m)")
fig.tight_layout(); fig.savefig(f"{OUT}/fig4_trends.png"); plt.close(fig)

# Fig 5: Hs-Te energy distribution at S5 with power isolines
df = hourly["S5"]
e = pd.read_csv(f"{OUT}/S5_energy_pct.csv", index_col=0)
fig, ax = plt.subplots(figsize=(6.3, 3.6))
hb = e.index.values.astype(float); tb = e.columns.values.astype(float)
E = e.values; E = np.where(E > 0, E, np.nan)
pc = ax.pcolormesh(np.append(tb, tb[-1] + 1), np.append(hb, hb[-1] + 0.5), E, cmap="Blues", vmin=0)
for i in range(len(hb)):
    for j in range(len(tb)):
        if E[i, j] >= 1:
            ax.text(tb[j] + 0.5, hb[i] + 0.25, f"{E[i,j]:.0f}", ha="center", va="center", fontsize=6,
                    color="white" if E[i, j] > np.nanmax(E) * 0.55 else INK)
TT, HH = np.meshgrid(np.linspace(tb[0], tb[-1] + 1, 100), np.linspace(0.05, 6, 100))
cs = ax.contour(TT, HH, power_finite(HH, TT, res.set_index("site").loc["S5", "depth_m"]),
                levels=[5, 10, 20, 50, 100], colors=INK2, linewidths=0.6, linestyles="--")
ax.clabel(cs, fmt="%d kW/m", fontsize=6)
ax.set_xlim(4, 14); ax.set_ylim(0, 6); ax.grid(False)
ax.set_xlabel("Energy period $T_e$ (s)"); ax.set_ylabel("Significant wave height $H_s$ (m)")
cb = fig.colorbar(pc, ax=ax); cb.set_label("Share of annual energy (%)")
fig.tight_layout(); fig.savefig(f"{OUT}/fig5_S5_energy_matrix.png"); plt.close(fig)
print("figures done")

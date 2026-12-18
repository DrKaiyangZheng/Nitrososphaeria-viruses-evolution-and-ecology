#!/usr/bin/env python3
"""
Ecological analysis of virus-to-host ratios (VHR) for Nitrososphaeria-associated viruses.

This script reproduces every statistic and the composite figure reported in the
virus-host ecology section of the manuscript, starting from three input files:

  1. vhr_pair.tsv                     pair-level VHR table produced by the upstream
                                      read-recruitment and depth pipeline (one row per
                                      vOTU x host taxon x sample)
  2. MGX_stat.txt                     per-sample metadata (library size, habitat,
                                      coordinates, sampling site, temperature, pH)
  3. 03_filtered_vOTU_metadata.csv    vOTU taxonomy and clustering

The upstream pipeline that produces vhr_pair.tsv (minimap2 recruitment against a single
combined virus+host index, post-alignment identity filtering at 0.90, per-base median
depth over MCP and USCG intervals with mosdepth, and the host aggregation rule) is
deposited separately; see the repository README.

Usage
-----
    python vhr_ecology_analysis.py --pair vhr_pair.tsv \
                                   --meta MGX_stat.txt \
                                   --tax  03_filtered_vOTU_metadata.csv \
                                   --out  results/

Requires Python >= 3.10 with pandas, numpy, scipy, statsmodels, matplotlib and cartopy.
Tested with Python 3.13, pandas 2.x, statsmodels 0.15, matplotlib 3.x, cartopy 0.26.
"""

from __future__ import annotations

import argparse
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats

warnings.filterwarnings("ignore")

EARTH_RADIUS_KM = 6371.0
RNG_SEED = 20261207

# Host-depth span (log10 units) a pair must cover across samples before it can
# contribute to the within-pair slope. Pairs with less variation carry no
# information about the slope but would inflate the denominator.
MIN_SPAN_LOG10 = 0.3
MIN_SAMPLES_PER_PAIR = 3
MIN_SAMPLES_FOR_RANGE = 5


# --------------------------------------------------------------------------------------
# input
# --------------------------------------------------------------------------------------
def load_inputs(pair_path: Path, meta_path: Path, tax_path: Path):
    """Read the three input files and derive the per-sample and per-vOTU covariates."""
    pair = pd.read_csv(pair_path, sep="\t")

    meta = pd.read_csv(meta_path, sep="\t")
    meta = meta[meta.sample_id.isin(pair.sample_id.unique())].copy()
    # Library size actually used for recruitment; enters every model as a covariate so
    # that "deeper sequencing detects more of everything" cannot masquerade as coupling.
    meta["logreads"] = np.log10(meta["VHR_input_reads"])
    # Habitat class. Only the two curated labels define the spring and vent strata; the
    # four samples carrying a free-text habitat description form a third level, which
    # enters the models as a covariate but is not pooled with either stratum, because
    # their descriptions mix terrestrial and marine terms.
    meta["hab2"] = meta["habitat"].map({"Geothermal springs": "springs",
                                        "Hydrothermal vents": "vents"}).fillna("other")
    meta["site"] = meta["sampling_site"]
    meta["country"] = meta["country_region"].astype(str).str.split(":").str[0].str.strip()

    tax = pd.read_csv(tax_path)
    fields = tax["Taxonomy"].astype(str).str.split(";")
    tax["realm"] = fields.str[0].replace("", np.nan)
    tax["vclass"] = fields.str[3].replace("", np.nan)
    tax["family"] = fields.str[5].str.strip().replace("", np.nan)
    tax = tax.rename(columns={"vOTU": "votu_id"})
    # The metadata table carries one row per source contig, so a vOTU assembled from
    # several contigs appears more than once. Without de-duplication the merge below
    # would duplicate observations and roughly double the apparent sample size of the
    # within-pair analysis. Rows of one vOTU never disagree on taxonomy, but some leave
    # it blank, so the most completely annotated row is the one kept.
    tax = (tax.assign(_rank=tax["Taxonomy"].astype(str).str.replace(";", "", regex=False)
                                           .str.strip().str.len())
              .sort_values("_rank", ascending=False)
              .drop_duplicates(subset="votu_id", keep="first")
              .drop(columns="_rank"))

    # The viral-class contrast is the only result that depends on this table, and it is
    # sensitive to which version of it is supplied: a vOTU without a class is dropped
    # from the interaction model. Fail loudly rather than silently shrinking that model.
    unannotated = sorted(set(pair.votu_id.unique()) - set(tax.votu_id))
    if unannotated:
        print(f"WARNING: {len(unannotated)} of {pair.votu_id.nunique()} vOTUs in the pair "
              f"table have no row in {tax_path.name} and will be excluded from the viral-"
              f"class contrast. First few: {unannotated[:8]}")

    keep = ["sample_id", "logreads", "hab2", "site", "country",
            "latitude", "longitude", "temperature_C", "pH"]
    return pair, meta[keep], tax[["votu_id", "realm", "vclass", "family", "Length"]]


# --------------------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------------------
def max_separation_km(frame: pd.DataFrame) -> float:
    """Greatest great-circle distance between any two samples in `frame` (haversine)."""
    pts = frame.drop_duplicates("sample_id").dropna(subset=["latitude", "longitude"])
    if len(pts) < 2:
        return 0.0
    lat = np.radians(pts.latitude.to_numpy())
    lon = np.radians(pts.longitude.to_numpy())
    dlat = lat[:, None] - lat[None, :]
    dlon = lon[:, None] - lon[None, :]
    a = np.sin(dlat / 2) ** 2 + np.cos(lat)[:, None] * np.cos(lat)[None, :] * np.sin(dlon / 2) ** 2
    return float((EARTH_RADIUS_KM * 2 * np.arcsin(np.sqrt(a))).max())


def jeffreys_interval(successes: int, n: int) -> tuple[float, float]:
    """Equal-tailed 95% Jeffreys interval for a binomial proportion.

    Preferred over the Wald interval because the lowest host-depth bin has a proportion
    near 0.03, where Wald coverage is badly below nominal (Brown, Cai & DasGupta 2001).
    """
    lo, hi = stats.beta.ppf([0.025, 0.975], successes + 0.5, n - successes + 0.5)
    return (0.0 if successes == 0 else float(lo), 1.0 if successes == n else float(hi))


def cluster_ols(data: pd.DataFrame, formula: str, cluster: str):
    """OLS with cluster-robust standard errors (Liang & Zeger 1986)."""
    return smf.ols(formula, data=data).fit(
        cov_type="cluster", cov_kwds={"groups": data[cluster].to_numpy()})


def cluster_logit(data: pd.DataFrame, formula: str, cluster: str):
    """Logistic regression with cluster-robust standard errors."""
    return smf.glm(formula, data=data, family=sm.families.Binomial()).fit(
        cov_type="cluster", cov_kwds={"groups": data[cluster].to_numpy()})


# --------------------------------------------------------------------------------------
# analysis units
# --------------------------------------------------------------------------------------
def build_host_sample_units(pair: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    """One unit = one host taxon in one sample in which that host was detected.

    The response is whether any vOTU assigned to that host was detected in the same
    sample. Units where the host is absent are excluded: there, virus presence is not
    interpretable.
    """
    present = pair[pair.H_depth > 0]
    units = (present.groupby(["sample_id", "host_taxon"], as_index=False)
                    .agg(H=("H_depth", "max"),
                         anyV=("V_depth", lambda s: int((s > 0).any())),
                         N=("N_host", "max")))
    units["logH"] = np.log10(units.H)
    units["rank"] = units.host_taxon.str[0]
    return units.merge(meta, on="sample_id", how="left")


def build_scaling_set(pair: pd.DataFrame, meta: pd.DataFrame, tax: pd.DataFrame) -> pd.DataFrame:
    """Observations contributing to the within-pair abundance slope.

    A pair is one vOTU combined with one host taxon. Only samples in which both were
    detected enter, and a pair is kept when it occurs in at least MIN_SAMPLES_PER_PAIR
    samples whose host depth spans more than MIN_SPAN_LOG10 log10 units.
    """
    both = pair[(pair.V_depth > 0) & (pair.H_depth > 0)].copy()
    both["pair"] = both.votu_id + "|" + both.host_taxon
    both["logV"] = np.log10(both.V_depth)
    both["logH"] = np.log10(both.H_depth)
    both["rank"] = both.host_taxon.str[0]

    counts = both.groupby("pair").sample_id.nunique()
    span = both.groupby("pair").logH.agg(lambda s: s.max() - s.min())
    keep = counts[(counts >= MIN_SAMPLES_PER_PAIR) & (span > MIN_SPAN_LOG10)].index
    out = both[both.pair.isin(keep)].copy()

    # Centre both depths within pair. Equivalent to the pair fixed effect, and the form
    # used for plotting.
    out["logH_n"] = out.logH - out.groupby("pair").logH.transform("mean")
    out["logV_n"] = out.logV - out.groupby("pair").logV.transform("mean")
    out = out.merge(meta, on="sample_id", how="left").merge(tax, on="votu_id", how="left")
    # A pair whose host depth does not vary cannot identify the slope.
    return out[out.groupby("pair").logH.transform("nunique") > 1].copy()


# --------------------------------------------------------------------------------------
# analyses
# --------------------------------------------------------------------------------------
def biogeography(pair: pd.DataFrame, meta: pd.DataFrame) -> dict:
    """Occupancy and geographic range of host taxa and of vOTUs.

    Host taxa and vOTUs are compared only among units detected in at least
    MIN_SAMPLES_FOR_RANGE samples. Without this restriction the comparison would
    confound geographic range with detection frequency, because vOTUs are detected in
    systematically fewer samples than their hosts.
    """
    geo = pair.merge(meta[["sample_id", "latitude", "longitude", "site", "country"]],
                     on="sample_id", how="left")

    def ranges(frame, key):
        rows = []
        for unit, grp in frame.groupby(key):
            pts = grp.drop_duplicates("sample_id")
            rows.append((unit, len(pts), max_separation_km(pts)))
        return pd.DataFrame(rows, columns=[key, "n_samples", "max_km"])

    host_rng = ranges(geo[geo.H_depth > 0], "host_taxon")
    virus_rng = ranges(geo[geo.V_depth > 0], "votu_id")
    h5 = host_rng[host_rng.n_samples >= MIN_SAMPLES_FOR_RANGE]
    v5 = virus_rng[virus_rng.n_samples >= MIN_SAMPLES_FOR_RANGE]
    u, p = stats.mannwhitneyu(h5.max_km, v5.max_km, alternative="two-sided")

    host_pos = geo[geo.H_depth > 0]
    virus_pos = geo[geo.V_depth > 0]
    return {
        "n_samples": int(geo.sample_id.nunique()),
        "n_sites": int(geo.site.nunique()),
        "host_samples": int(host_pos.sample_id.nunique()),
        "host_sites": int(host_pos.site.nunique()),
        "host_countries": int(host_pos.country.nunique()),
        "virus_samples": int(virus_pos.sample_id.nunique()),
        "virus_sites": int(virus_pos.site.nunique()),
        "virus_countries": int(virus_pos.country.nunique()),
        "host_only_countries": int(len(set(host_pos.country) - set(virus_pos.country))),
        "n_host_taxa_ge5": int(len(h5)), "n_votu_ge5": int(len(v5)),
        "host_median_km": float(h5.max_km.median()),
        "votu_median_km": float(v5.max_km.median()),
        "mannwhitney_U": float(u), "mannwhitney_p": float(p),
        "lat_min": float(host_pos.latitude.min()), "lat_max": float(host_pos.latitude.max()),
    }


def vhr_distribution(pair: pd.DataFrame) -> dict:
    """Distribution of the virus-to-host ratio over pairs in which both were detected."""
    v = pair.loc[pair.status == "detected", "VHR"].dropna()
    return {"n": int(len(v)), "median": float(v.median()),
            "q25": float(v.quantile(0.25)), "q75": float(v.quantile(0.75)),
            "frac_above_1": float((v > 1).mean())}


def detection_model(units: pd.DataFrame) -> dict:
    """Probability that a host detected in a sample also contains a virus.

    Standard errors are clustered by sampling site, so that several samples from one
    spring or vent field are not counted as independent. The model without temperature
    uses all units and is the one plotted; adding temperature restricts the analysis to
    the units for which a temperature is recorded.
    """
    base = cluster_logit(units, "anyV ~ logH + logreads + C(hab2)", "site")
    with_temp_data = units.dropna(subset=["temperature_C"])
    with_temp = cluster_logit(with_temp_data,
                              "anyV ~ logH + logreads + C(hab2) + temperature_C", "site")

    bins = pd.qcut(units.logH, 4)
    rows = []
    for interval, grp in units.groupby(bins, observed=True):
        k, n = int(grp.anyV.sum()), len(grp)
        lo, hi = jeffreys_interval(k, n)
        rows.append(dict(lo_depth=10 ** interval.left, hi_depth=10 ** interval.right,
                         mid_logH=float(grp.logH.mean()), n=n, k=k,
                         rate=k / n, ci_lo=lo, ci_hi=hi))

    def summarise(model):
        b, se = model.params["logH"], model.bse["logH"]
        return {"odds_ratio": float(np.exp(b)),
                "ci_lo": float(np.exp(b - 1.96 * se)), "ci_hi": float(np.exp(b + 1.96 * se)),
                "p": float(model.pvalues["logH"]), "n": int(model.nobs)}

    return {"all_units": summarise(base), "temperature_adjusted": summarise(with_temp),
            "bins": rows, "model": base, "n_units": len(units),
            "n_with_virus": int(units.anyV.sum())}


def scaling_model(scaling: pd.DataFrame) -> dict:
    """Within-pair scaling of viral on host abundance.

    A fixed effect per pair absorbs every difference between pairs, so the slope is
    identified only by variation between samples of the same pair. This holds the
    species composition of the comparison constant, which a correlation between bulk
    virus-to-microbe ratios and total microbial abundance cannot do.
    """
    main = cluster_ols(scaling, "logV ~ logH + logreads + C(pair)", "pair")
    b, se = main.params["logH"], main.bse["logH"]

    classes = scaling[scaling.vclass.isin(["Tokiviricetes", "Caudoviricetes"])]
    inter = cluster_ols(
        classes,
        "logV ~ logH * C(vclass, Treatment('Tokiviricetes')) + logreads + C(pair)", "pair")
    term = next(k for k in inter.params.index if k.startswith("logH:"))
    b_toki = float(inter.params["logH"])
    b_caudo = float(inter.params["logH"] + inter.params[term])

    # Partial residual (component-plus-residual) of log10 viral depth for host depth.
    # Regressing this on the centred host depth returns the model coefficient exactly,
    # so the plotted points and the plotted line cannot disagree
    # (Frisch & Waugh 1933; Lovell 1963; Larsen & McCleary 1972).
    slope_by_class = classes.vclass.map({"Tokiviricetes": b_toki, "Caudoviricetes": b_caudo})
    partial = pd.DataFrame({
        "sample_id": classes.sample_id, "votu_id": classes.votu_id, "pair": classes.pair,
        "vclass": classes.vclass, "logH_n": classes.logH_n,
        "pres": inter.resid + slope_by_class * classes.logH_n})

    sensitivity = {
        "cluster_by_site": cluster_ols(scaling, "logV ~ logH + logreads + C(pair)", "site"),
        "no_library_size": cluster_ols(scaling, "logV ~ logH + C(pair)", "pair"),
        "proviruses_excluded": cluster_ols(scaling[scaling.is_provirus != True],
                                           "logV ~ logH + logreads + C(pair)", "pair"),
        "plus_sample_fixed_effects": cluster_ols(
            scaling, "logV ~ logH + C(pair) + C(sample_id)", "pair"),
    }
    # The slope varies with the taxonomic rank at which the host is reported: pairs
    # defined at order level aggregate an entire order and behave differently from
    # pairs defined at genus or species level. Reported, not corrected.
    by_rank = {}
    for rank in ["o", "f", "g", "s"]:
        sub = scaling[scaling["rank"] == rank]
        sub = sub[sub.groupby("pair").logH.transform("nunique") > 1]
        if sub.pair.nunique() >= 3 and len(sub) >= 10:
            m = cluster_ols(sub, "logV ~ logH + logreads + C(pair)", "pair")
            by_rank[rank] = {"b": float(m.params["logH"]), "se": float(m.bse["logH"]),
                             "n": int(m.nobs), "pairs": int(sub.pair.nunique())}

    return {
        "b": float(b), "se": float(se),
        "ci_lo": float(b - 1.96 * se), "ci_hi": float(b + 1.96 * se),
        "p": float(main.pvalues["logH"]),
        "fold_per_10x_host": float(10 ** b),
        "n_obs": int(main.nobs), "n_pairs": int(scaling.pair.nunique()),
        "n_sites": int(scaling.site.nunique()),
        "median_within_pair_span": float(
            scaling.groupby("pair").logH.agg(lambda s: s.max() - s.min()).median()),
        "b_tokiviricetes": b_toki, "b_caudoviricetes": b_caudo,
        "fold_tokiviricetes": float(10 ** b_toki), "fold_caudoviricetes": float(10 ** b_caudo),
        "interaction_p": float(inter.pvalues[term]),
        "sensitivity": {k: {"b": float(m.params["logH"]), "se": float(m.bse["logH"]),
                            "p": float(m.pvalues["logH"]), "n": int(m.nobs)}
                        for k, m in sensitivity.items()},
        "by_host_rank": by_rank,
        "partial_residuals": partial,
    }


def temperature_models(units: pd.DataFrame, scaling: pd.DataFrame, meta: pd.DataFrame,
                       pair: pd.DataFrame) -> dict:
    """Temperature acting on host occurrence and on local viral abundance.

    Host occurrence is modelled at sample level on geothermal springs, where the
    recorded temperature refers to the sampled water. Viral abundance is modelled
    within pairs, so that the estimate is not confounded by the change in host
    community composition along the gradient.
    """
    samples = (pair.groupby("sample_id", as_index=False)
                   .agg(has_host=("H_depth", lambda s: int((s > 0).any())))
                   .merge(meta, on="sample_id", how="left"))
    springs = samples[(samples.hab2 == "springs") & samples.temperature_C.notna()].copy()

    quad = smf.glm("has_host ~ temperature_C + I(temperature_C ** 2)",
                   data=springs, family=sm.families.Binomial()).fit()
    linear = smf.glm("has_host ~ temperature_C",
                     data=springs, family=sm.families.Binomial()).fit()
    lr_stat = 2 * (quad.llf - linear.llf)
    lr_p = float(stats.chi2.sf(lr_stat, 1))
    b1 = quad.params["temperature_C"]
    b2 = quad.params["I(temperature_C ** 2)"]
    optimum = float(-b1 / (2 * b2))

    edges = [0, 50, 60, 70, 80, 90, 200]
    binned = []
    for interval, grp in springs.groupby(pd.cut(springs.temperature_C, edges, right=False),
                                         observed=True):
        k, n = int(grp.has_host.sum()), len(grp)
        lo, hi = jeffreys_interval(k, n)
        binned.append(dict(lo_edge=interval.left, hi_edge=interval.right,
                           mid=float(grp.temperature_C.mean()), n=n, k=k,
                           rate=k / n, ci_lo=lo, ci_hi=hi))

    temp_set = scaling.dropna(subset=["temperature_C"]).copy()
    temp_set = temp_set[temp_set.groupby("pair").logH.transform("nunique") > 1]
    within = cluster_ols(temp_set, "logV ~ logH + temperature_C + logreads + C(pair)", "pair")
    bt, set_ = within.params["temperature_C"], within.bse["temperature_C"]
    temp_set["pres"] = within.resid + bt * (temp_set.temperature_C - temp_set.temperature_C.mean())

    return {
        "springs_n": len(springs), "springs_with_host": int(springs.has_host.sum()),
        "quadratic_lr_p": lr_p, "optimum_C": optimum, "bins": binned,
        "curve": pd.DataFrame({"temperature_C": np.linspace(
            springs.temperature_C.min(), springs.temperature_C.max(), 200)}).pipe(
            lambda g: g.assign(**quad.get_prediction(g).summary_frame()
                               .rename(columns={"mean": "fit", "mean_ci_lower": "lo",
                                                "mean_ci_upper": "hi"})[["fit", "lo", "hi"]])),
        "viral_fold_per_10C": float(10 ** (10 * bt)),
        "viral_ci_lo": float(10 ** (10 * (bt - 1.96 * set_))),
        "viral_ci_hi": float(10 ** (10 * (bt + 1.96 * set_))),
        "viral_p": float(within.pvalues["temperature_C"]),
        "viral_n": int(within.nobs), "viral_pairs": int(temp_set.pair.nunique()),
        "partial_residuals": temp_set[["sample_id", "votu_id", "pair", "temperature_C",
                                       "pres", "vclass", "hab2"]],
    }


def site_level_abundance(pair: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    """Per-site host and viral abundance for the maps.

    The 42 host taxa are nested across four taxonomic ranks, so depths cannot simply be
    summed over taxa. Within each of the three mutually exclusive host orders the
    largest depth among that order's taxa is taken, and these are then summed across
    orders. vOTUs do not nest, so their depths are summed directly.
    """
    host = (pair.groupby(["sample_id", "host_order", "host_taxon"], as_index=False).H_depth.max()
                .groupby(["sample_id", "host_order"], as_index=False).H_depth.max()
                .groupby("sample_id", as_index=False).H_depth.sum()
                .rename(columns={"H_depth": "H_samp"}))
    virus = (pair.groupby(["sample_id", "votu_id"], as_index=False).V_depth.max()
                 .groupby("sample_id", as_index=False).V_depth.sum()
                 .rename(columns={"V_depth": "V_samp"}))
    per_sample = (meta.merge(host, on="sample_id", how="left")
                      .merge(virus, on="sample_id", how="left")
                      .dropna(subset=["latitude", "longitude"]))
    return (per_sample.groupby("site", as_index=False)
                      .agg(lat=("latitude", "median"), lon=("longitude", "median"),
                           n=("sample_id", "size"),
                           H=("H_samp", "max"), V=("V_samp", "max")))


# --------------------------------------------------------------------------------------
# figure
# --------------------------------------------------------------------------------------
def draw_figure(sites, detection, scaling_res, temperature, out_path: Path) -> None:
    """Composite figure: maps, detection, within-pair scaling, and the two temperature panels."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.gridspec as gridspec
    from matplotlib.lines import Line2D
    from matplotlib.ticker import FuncFormatter
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature

    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
                         "xtick.labelsize": 7, "ytick.labelsize": 7,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "xtick.direction": "out", "ytick.direction": "out",
                         "savefig.dpi": 400, "pdf.fonttype": 42, "ps.fonttype": 42,
                         "axes.titlelocation": "left", "axes.titleweight": "normal"})
    ann = 7
    HOST, VIR, TOKI, CAUD = "#0072B2", "#D55E00", "#009E73", "#CC79A7"
    pct = FuncFormatter(lambda v, _: f"{v * 100:.0f}%")
    # One shared bubble-area scale, so a bubble of a given size means the same depth
    # in both maps.
    bubble = lambda d: 5 + 58 * np.clip(np.log10(np.maximum(np.asarray(d, float), 1.0)) / 4.3, 0, 1)

    fig = plt.figure(figsize=(7.2, 7.3))
    outer = gridspec.GridSpec(3, 1, height_ratios=[1.12, 1.28, 1.28], hspace=0.50,
                              left=0.115, right=0.985, top=0.930, bottom=0.068)
    gmap = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], wspace=0.10)
    gmid = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], wspace=0.34)
    gbot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[2], wspace=0.34)

    for j, (col, colour, title, refs) in enumerate(
            [("H", HOST, "Host", [1, 100, 10000]), ("V", VIR, "Viruses", None)]):
        ax = fig.add_subplot(gmap[j], projection=ccrs.Robinson())
        ax.set_global()
        ax.add_feature(cfeature.LAND, fc="0.91", ec="none", zorder=0)
        ax.coastlines(lw=0.25, color="0.60", zorder=1)
        gl = ax.gridlines(draw_labels=False, lw=0.3, color="0.80", alpha=0.7, zorder=2)
        ax.spines["geo"].set_linewidth(0.6)
        ax.spines["geo"].set_edgecolor("0.45")
        absent, present = sites[sites[col] <= 0], sites[sites[col] > 0].sort_values(col)
        ax.scatter(absent.lon, absent.lat, s=4.5, facecolors="none", edgecolors="0.38",
                   lw=0.4, transform=ccrs.PlateCarree(), zorder=4)
        ax.scatter(present.lon, present.lat, s=bubble(present[col]), facecolors=colour,
                   alpha=0.65, edgecolors="white", lw=0.3,
                   transform=ccrs.PlateCarree(), zorder=5)
        ax.set_title(f"{title}  ({len(present)}/{len(sites)} sites)", x=0.0, pad=4)
        if refs:
            handles = [Line2D([], [], marker="o", ls="none", mfc=colour, mec="white",
                              mew=0.3, alpha=0.65, ms=np.sqrt(bubble([r])[0]), label=f"{r:,}x")
                       for r in refs]
            ax.legend(handles=handles, loc="upper left", ncol=3, columnspacing=1.0,
                      handletextpad=0.6, borderpad=0.0, fontsize=ann, frameon=False,
                      bbox_to_anchor=(-0.02, -0.17))
        else:
            ax.legend(handles=[Line2D([], [], marker="o", ls="none", mfc="none",
                                      mec="0.38", mew=0.4, ms=2.8, label="site, not detected")],
                      loc="upper left", frameon=False, borderpad=0.0, fontsize=ann,
                      handletextpad=0.6, bbox_to_anchor=(-0.02, -0.17))

    curve = detection["curve"]
    bins = pd.DataFrame(detection["bins"])
    axb = fig.add_subplot(gmid[0])
    axb.fill_between(curve.logH, curve.lo, curve.hi, color=VIR, alpha=0.15, lw=0)
    axb.plot(curve.logH, curve.fit, color=VIR, lw=1.6, zorder=4)
    axb.errorbar(bins.mid_logH, bins.rate,
                 yerr=[bins.rate - bins.ci_lo, bins.ci_hi - bins.rate],
                 fmt="o", ms=3.6, color="0.15", lw=0.8, capsize=1.6, zorder=5)
    axb.set_xlim(-0.65, 4.45)
    axb.set_ylim(0, 1.02)
    axb.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    axb.yaxis.set_major_formatter(pct)
    axb.set_xlabel("Host depth (log$_{10}$)")
    axb.set_ylabel("Host-sample units\nwith a virus")
    stat = detection["all_units"]
    axb.text(0.03, 0.97, f"{detection['n_units']} host-sample units\n"
                         f"OR = {stat['odds_ratio']:.1f} per 10x host "
                         f"({stat['ci_lo']:.1f}-{stat['ci_hi']:.1f})",
             transform=axb.transAxes, ha="left", va="top", fontsize=ann, color="0.35",
             linespacing=1.45)

    partial = scaling_res["partial_residuals"]
    axc = fig.add_subplot(gmid[1])
    for cls, colour in [("Tokiviricetes", TOKI), ("Caudoviricetes", CAUD)]:
        grp = partial[partial.vclass == cls]
        axc.scatter(grp.logH_n, grp.pres, s=8, color=colour, alpha=0.55, lw=0, zorder=2)
    xs = np.array([-1.30, 3.55])
    axc.plot(np.clip(xs, -2.60, 3.70), np.clip(xs, -2.60, 3.70),
             ls=(0, (4, 2)), color="0.62", lw=0.9, zorder=1)
    axc.plot(xs, scaling_res["b_tokiviricetes"] * xs, color=TOKI, lw=1.2, zorder=4)
    axc.plot(xs, scaling_res["b_caudoviricetes"] * xs, color=CAUD, lw=1.2, zorder=4)
    axc.set_xlim(*xs)
    axc.set_ylim(-2.60, 3.70)
    axc.set_xlabel("Host depth, centred within pair (log$_{10}$)")
    axc.set_ylabel("Viral depth, partial\nresidual (log$_{10}$)")
    axc.legend(handles=[
        Line2D([], [], color=CAUD, lw=1.2,
               label=f"Caudoviricetes, {scaling_res['fold_caudoviricetes']:.1f}x"),
        Line2D([], [], color=TOKI, lw=1.2,
               label=f"Tokiviricetes, {scaling_res['fold_tokiviricetes']:.1f}x")],
        loc="upper left", fontsize=ann, frameon=False, handlelength=1.5,
        handletextpad=0.4, labelspacing=0.26, borderpad=0.1, bbox_to_anchor=(-0.015, 1.005))
    axc.text(0.98, 0.015,
             f"b = {scaling_res['b']:.2f} ({scaling_res['ci_lo']:.2f}-{scaling_res['ci_hi']:.2f}), "
             f"p = {scaling_res['p']:.3f}\nclass interaction p = {scaling_res['interaction_p']:.3f} "
             f"\u00b7 {scaling_res['n_pairs']} pairs, {scaling_res['n_obs']} obs.",
             transform=axc.transAxes, ha="right", va="bottom", fontsize=ann, color="0.35",
             linespacing=1.45)

    res = temperature["partial_residuals"]
    axd = fig.add_subplot(gbot[0])
    fit = cluster_ols(res, "pres ~ temperature_C", "pair")
    grid = pd.DataFrame({"temperature_C": np.linspace(res.temperature_C.min(),
                                                      res.temperature_C.max(), 100)})
    pred = fit.get_prediction(grid).summary_frame()
    axd.axhline(0, color="0.85", lw=0.6, zorder=1)
    axd.fill_between(grid.temperature_C, pred["mean_ci_lower"], pred["mean_ci_upper"],
                     color=VIR, alpha=0.15, lw=0)
    axd.plot(grid.temperature_C, pred["mean"], color=VIR, lw=1.6, zorder=4)
    spr, vnt = res[res.hab2 == "springs"], res[res.hab2 != "springs"]
    axd.scatter(spr.temperature_C, spr.pres, s=8, color="0.30", alpha=0.45, lw=0, zorder=3)
    axd.scatter(vnt.temperature_C, vnt.pres, s=11, facecolors="none", edgecolors="0.30",
                lw=0.5, zorder=3)
    axd.set_xlim(24, 102)
    axd.set_ylim(-1.6, 3.0)
    axd.set_yticks([-1, 0, 1, 2])
    axd.set_xlabel("Temperature (\u00b0C)")
    axd.set_ylabel("Viral depth, partial\nresidual (log$_{10}$)")
    axd.text(0.03, 0.97,
             f"{temperature['viral_fold_per_10C']:.2f} x per 10 \u00b0C "
             f"({temperature['viral_ci_lo']:.2f}-{temperature['viral_ci_hi']:.2f})\n"
             f"p = {temperature['viral_p']:.2f} \u00b7 {temperature['viral_pairs']} pairs, "
             f"{temperature['viral_n']} obs.",
             transform=axd.transAxes, ha="left", va="top", fontsize=ann, color="0.35",
             linespacing=1.45)

    tbins = pd.DataFrame(temperature["bins"])
    tcurve = temperature["curve"]
    axe = fig.add_subplot(gbot[1])
    axe.fill_between(tcurve.temperature_C, tcurve.lo, tcurve.hi, color=HOST, alpha=0.15, lw=0)
    axe.plot(tcurve.temperature_C, tcurve.fit, color=HOST, lw=1.6)
    axe.errorbar(tbins["mid"], tbins.rate,
                 yerr=[tbins.rate - tbins.ci_lo, tbins.ci_hi - tbins.rate],
                 fmt="o", ms=3.6, color="0.15", lw=0.8, capsize=1.6, zorder=5)
    axe.axvline(temperature["optimum_C"], ls=":", color="0.45", lw=0.8, zorder=1)
    axe.text(temperature["optimum_C"] + 1.8, 1.21, f"{temperature['optimum_C']:.0f} \u00b0C",
             fontsize=ann, color="0.35", ha="left", va="top")
    axe.set_xlim(24, 102)
    axe.set_ylim(0, 1.25)
    axe.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    axe.yaxis.set_major_formatter(pct)
    axe.set_xlabel("Temperature (\u00b0C)")
    axe.set_ylabel("Samples with\na host detected")
    axe.text(0.03, 0.97, f"geothermal springs, n = {temperature['springs_n']}\n"
                         f"quadratic term p = {temperature['quadratic_lr_p']:.1e}",
             transform=axe.transAxes, ha="left", va="top", fontsize=ann, color="0.35",
             linespacing=1.45)

    for ax, letter in [(fig.axes[0], "a"), (axb, "b"), (axc, "c"), (axd, "d"), (axe, "e")]:
        ax.text(-0.09 if letter == "a" else -0.185, 1.17 if letter == "a" else 1.07,
                letter, transform=ax.transAxes, fontsize=10, fontweight="bold",
                va="bottom", ha="right")

    fig.savefig(out_path.with_suffix(".png"))
    fig.savefig(out_path.with_suffix(".pdf"))
    plt.close(fig)


# --------------------------------------------------------------------------------------
# entry point
# --------------------------------------------------------------------------------------
def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pair", type=Path, default=Path("vhr_pair.tsv"))
    ap.add_argument("--meta", type=Path, default=Path("MGX_stat.txt"))
    ap.add_argument("--tax", type=Path, default=Path("03_filtered_vOTU_metadata.csv"))
    ap.add_argument("--out", type=Path, default=Path("."))
    ap.add_argument("--no-figure", action="store_true", help="skip the figure")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    np.random.seed(RNG_SEED)

    pair, meta, tax = load_inputs(args.pair, args.meta, args.tax)
    units = build_host_sample_units(pair, meta)
    scaling = build_scaling_set(pair, meta, tax)

    results = {
        "biogeography": biogeography(pair, meta),
        "vhr_distribution": vhr_distribution(pair),
        "detection": detection_model(units),
        "scaling": scaling_model(scaling),
        "temperature": temperature_models(units, scaling, meta, pair),
    }

    # Fitted detection curve, covariates held at typical values, for the figure.
    detection = results["detection"]
    grid = pd.DataFrame({"logH": np.linspace(units.logH.min(), units.logH.max(), 200),
                         "logreads": units.logreads.mean(),
                         "hab2": units.hab2.mode().iat[0]})
    pred = detection["model"].get_prediction(grid).summary_frame()
    detection["curve"] = grid.assign(fit=pred["mean"], lo=pred["mean_ci_lower"],
                                     hi=pred["mean_ci_upper"])

    units.to_csv(args.out / "host_sample_units.csv", index=False)
    scaling.to_csv(args.out / "within_pair_observations.csv", index=False)
    sites = site_level_abundance(pair, meta)
    sites.to_csv(args.out / "site_abundance.csv", index=False)

    printable = {k: {kk: vv for kk, vv in v.items()
                     if not isinstance(vv, (pd.DataFrame, pd.Series))
                     and not hasattr(vv, "params")}
                 for k, v in results.items()}
    (args.out / "statistics.json").write_text(json.dumps(printable, indent=2, default=str))

    bio, vhr = results["biogeography"], results["vhr_distribution"]
    det, sca, tem = results["detection"], results["scaling"], results["temperature"]
    print(f"samples {bio['n_samples']}, sites {bio['n_sites']}")
    print(f"host in {bio['host_samples']} samples / {bio['host_sites']} sites / "
          f"{bio['host_countries']} regions; viruses in {bio['virus_samples']} / "
          f"{bio['virus_sites']} / {bio['virus_countries']}")
    print(f"range: host {bio['host_median_km']:,.0f} km vs vOTU {bio['votu_median_km']:,.0f} km, "
          f"P = {bio['mannwhitney_p']:.1e}")
    print(f"VHR median {vhr['median']:.3f} (IQR {vhr['q25']:.3f}-{vhr['q75']:.3f}), "
          f"{vhr['frac_above_1']:.1%} above 1")
    print(f"detection OR {det['all_units']['odds_ratio']:.2f} "
          f"({det['all_units']['ci_lo']:.2f}-{det['all_units']['ci_hi']:.2f}), "
          f"P = {det['all_units']['p']:.1e}, n = {det['all_units']['n']}; "
          f"temperature-adjusted OR {det['temperature_adjusted']['odds_ratio']:.2f}")
    print(f"scaling b = {sca['b']:.3f} ({sca['ci_lo']:.2f}-{sca['ci_hi']:.2f}), "
          f"P = {sca['p']:.3f}, {sca['n_pairs']} pairs, {sca['n_obs']} obs")
    print(f"classes: Tokiviricetes {sca['fold_tokiviricetes']:.2f}x vs "
          f"Caudoviricetes {sca['fold_caudoviricetes']:.2f}x, interaction P = {sca['interaction_p']:.3f}")
    print(f"temperature on viral abundance {tem['viral_fold_per_10C']:.2f}x per 10 C "
          f"({tem['viral_ci_lo']:.2f}-{tem['viral_ci_hi']:.2f}), P = {tem['viral_p']:.2f}")
    print(f"host occurrence: springs n = {tem['springs_n']}, quadratic LR P = "
          f"{tem['quadratic_lr_p']:.1e}, optimum {tem['optimum_C']:.1f} C")

    if not args.no_figure:
        draw_figure(sites, detection, sca, tem, args.out / "virus_host_ecology")


if __name__ == "__main__":
    main()

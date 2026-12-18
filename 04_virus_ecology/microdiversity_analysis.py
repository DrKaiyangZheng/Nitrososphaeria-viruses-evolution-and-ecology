#!/usr/bin/env python3
"""
Microdiversity and selective constraint in Nitrososphaeria-associated viruses.

Reproduces the population-genetic analyses and the main figure:
  (a) nucleotide diversity, Tokiviricetes vs Caudoviricetes
  (b) pN/pS, same populations, with bootstrap effect size and controls
  (c) selective constraint by functional category against sample temperature
      (Tokiviricetes only)
  (d) the same correlations with samples and with vOTUs as units of replication

Inputs (inStrain v1.12.2 profile output plus a sample metadata table):
  instrain_genome_info.tsv   genome-level output
  instrain_gene_info.txt     gene-level output, with functional annotation columns
  votu_microdiversity.tsv    per vOTU and sample, carries habitat, temperature,
                             full taxonomy string and host lineage

Usage:
  python microdiversity_analysis.py --genome instrain_genome_info.tsv \
      --gene instrain_gene_info.txt --meta votu_microdiversity.tsv --outdir results

Requires python >= 3.8, numpy, pandas, scipy, matplotlib.
"""

import argparse
import os

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import rankdata, false_discovery_control
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# --------------------------------------------------------------------------
# parameters
# --------------------------------------------------------------------------

MIN_GENOME_COVERAGE = 5.0        # genome-level, both analyses
MIN_GENOME_BREADTH = 0.5

# gene filters for the comparison between viral classes (panels a, b)
CLASS_GENE_BREADTH = 0.7
CLASS_GENE_CALLABLE = 300
CLASS_GENE_SNV = 4
CLASS_MIN_GENES = 5              # genes per genome-sample for a stable median

# gene filters for the temperature analysis (panels c, d)
TEMP_GENE_BREADTH = 0.5
TEMP_GENE_CALLABLE = 150
TEMP_GENE_SNV = 2
TEMP_MIN_GENES = 8               # qualifying genes per genome-sample

MIN_SNV_PER_SIDE = 10            # each side of an odds ratio
MAX_TEMPERATURE = 110.0          # excludes one vent-fluid reading of 370 C
N_BOOTSTRAP = 2000
N_PERMUTATION = 20000
SEED = 11

NAMED_CATEGORIES = [
    "Virion structure and morphogenesis",
    "DNA replication, repair, transcription or translation",
    "Metabolism / auxiliary metabolic gene",
    "Integration/recombination",
    "Host-virus interactions",
]
METABOLISM = "Metabolism / auxiliary metabolic gene"
GLYCO_RE = r"glycosyl|Glyco_trans|GT4_|glycosidase"
GLYCO_METHYL_RE = GLYCO_RE + r"|ethyltransferase|Methyltransf|fkbM"

# the two realms of this dataset map one to one onto these classes
CLASS_OF_REALM = {"Adnaviria": "Tokiviricetes", "Duplodnaviria": "Caudoviricetes"}
FOCAL, COMPARATOR = "Tokiviricetes", "Caudoviricetes"

COL_FOCAL, COL_COMP = "#C2423C", "#4A6E8A"
COL_GLYCO, COL_GREY, COL_DNA = "#2F6F4E", "#6E7B8B", "#B5651D"


# --------------------------------------------------------------------------
# loading
# --------------------------------------------------------------------------

def load_tables(genome_path, gene_path, meta_path):
    genome = pd.read_csv(genome_path, sep="\t")
    gene = pd.read_csv(gene_path, sep="\t")
    meta = pd.read_csv(meta_path, sep="\t")

    gene["key"] = gene.sample_id + "|" + gene.genome
    gene["gs"] = gene.sample_id + "|" + gene.genome
    gene["fc"] = gene["functional category"]

    realm = gene.groupby("genome").Realm_taxonomy.first()
    genome["realm"] = genome.genome.map(realm)
    genome["vclass"] = genome.realm.map(CLASS_OF_REALM)
    gene["vclass"] = gene.Realm_taxonomy.map(CLASS_OF_REALM)

    # genomes assembled from the samples themselves carry no PUB__ prefix
    is_public = gene.groupby("genome").scaffold.first().str.contains("PUB__")
    genome["is_public"] = genome.genome.map(is_public)
    gene["is_public"] = gene.genome.map(is_public)

    return genome, gene, meta[["sample_id", "habitat", "temperature", "votu_id"]]


def passing_genomes(genome):
    """Genome-samples above the coverage and breadth thresholds."""
    keep = genome[(genome.coverage >= MIN_GENOME_COVERAGE)
                  & (genome.breadth_minCov >= MIN_GENOME_BREADTH)].copy()
    keep["key"] = keep.sample_id + "|" + keep.genome
    return keep


# --------------------------------------------------------------------------
# panels a and b, comparison between the two viral classes
# --------------------------------------------------------------------------

def nucleotide_diversity(genome):
    """One median nucleotide diversity per genome in a sample."""
    sel = genome[(genome.coverage >= MIN_GENOME_COVERAGE)
                 & (genome.breadth_minCov >= MIN_GENOME_BREADTH)
                 & genome.nucl_diversity.notna()
                 & genome.vclass.notna()]
    return (sel.groupby(["vclass", "sample_id", "genome"])
               .nucl_diversity.median().reset_index())


def genome_level_pnps(genome, gene):
    """One median pN/pS per genome in a sample, over at least CLASS_MIN_GENES genes."""
    ok = passing_genomes(genome)
    sel = gene[gene.key.isin(ok.key)
               & (gene.coverage >= MIN_GENOME_COVERAGE)
               & (gene.breadth_minCov >= CLASS_GENE_BREADTH)
               & gene.pNpS_variants.notna()
               & gene.vclass.notna()
               & (gene.callable_sites >= CLASS_GENE_CALLABLE)
               & (gene.SNV_count >= CLASS_GENE_SNV)]
    out = (sel.groupby(["vclass", "sample_id", "genome"])
              .agg(pnps=("pNpS_variants", "median"),
                   n_genes=("gene", "size"),
                   coverage=("coverage", "median"),
                   snv_n=("SNV_N_count", "sum"),
                   snv_s=("SNV_S_count", "sum"),
                   callable_sites=("callable_sites", "sum"))
              .reset_index())
    return out[out.n_genes >= CLASS_MIN_GENES]


def bootstrap_median_ratio(frame, value_col, n=N_BOOTSTRAP, seed=42):
    """Ratio of class medians, resampling vOTUs with replacement."""
    rng = np.random.default_rng(seed)
    draws = {}
    for vclass in (FOCAL, COMPARATOR):
        sub = frame[frame.vclass == vclass]
        groups = [sub.loc[sub.genome == v, value_col].values
                  for v in sub.genome.unique()]
        idx = rng.integers(0, len(groups), size=(n, len(groups)))
        draws[vclass] = np.array(
            [np.median(np.concatenate([groups[j] for j in row])) for row in idx])
    return draws[FOCAL] / draws[COMPARATOR]


def paired_within_sample(frame, value_col):
    """Compare the two classes inside the samples that carry both."""
    wide = (frame.groupby(["sample_id", "vclass"])[value_col].median()
                 .unstack("vclass").dropna())
    if len(wide) < 3:
        return None
    stat = stats.wilcoxon(wide[FOCAL], wide[COMPARATOR])
    return dict(n_samples=len(wide),
                median_focal=wide[FOCAL].median(),
                median_comparator=wide[COMPARATOR].median(),
                ratio=float((wide[FOCAL] / wide[COMPARATOR]).median()),
                n_higher=int((wide[FOCAL] > wide[COMPARATOR]).sum()),
                p=stat.pvalue)


def class_comparison(genome, gene):
    pi = nucleotide_diversity(genome)
    pnps = genome_level_pnps(genome, gene)

    res = {}
    for name, frame, col in (("pi", pi, "nucl_diversity"), ("pnps", pnps, "pnps")):
        a = frame.loc[frame.vclass == FOCAL, col].values
        b = frame.loc[frame.vclass == COMPARATOR, col].values
        boot = bootstrap_median_ratio(frame, col)
        res[name] = dict(
            n_focal=len(a), n_comparator=len(b),
            median_focal=float(np.median(a)), median_comparator=float(np.median(b)),
            mannwhitney_p=stats.mannwhitneyu(a, b, alternative="two-sided").pvalue,
            ratio=float(np.median(boot)),
            ci=(float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))),
            paired=paired_within_sample(frame, col))

    # the amount of variation against its composition
    pnps = pnps.assign(pn_per_kb=pnps.snv_n / pnps.callable_sites * 1000,
                       ps_per_kb=pnps.snv_s / pnps.callable_sites * 1000)
    for col in ("pn_per_kb", "ps_per_kb"):
        a = pnps.loc[pnps.vclass == FOCAL, col]
        b = pnps.loc[pnps.vclass == COMPARATOR, col]
        res[col] = dict(median_focal=float(a.median()),
                        median_comparator=float(b.median()),
                        ratio=float(a.median() / b.median()),
                        mannwhitney_p=stats.mannwhitneyu(
                            a, b, alternative="two-sided").pvalue)
    return pi, pnps, res


def reference_bias_controls(genome, pnps):
    """The class difference under three restrictions that remove mapping bias."""
    conani = (genome.assign(key=genome.sample_id + "|" + genome.genome)
                    .set_index("key")[["conANI_reference", "is_public"]])
    merged = pnps.assign(key=pnps.sample_id + "|" + pnps.genome).join(conani, on="key")

    out = {}
    subsets = {
        "coverage matched 10 to 60x": merged[(merged.coverage >= 10)
                                             & (merged.coverage <= 60)],
        "conANI >= 0.99": merged[merged.conANI_reference >= 0.99],
        "genomes assembled from these samples": merged[~merged.is_public.fillna(False)],
    }
    for label, sub in subsets.items():
        a = sub.loc[sub.vclass == FOCAL, "pnps"]
        b = sub.loc[sub.vclass == COMPARATOR, "pnps"]
        if len(a) < 5 or len(b) < 5:
            continue
        out[label] = dict(n_focal=len(a), n_comparator=len(b),
                          median_focal=float(a.median()),
                          median_comparator=float(b.median()),
                          ratio=float(a.median() / b.median()),
                          mannwhitney_p=stats.mannwhitneyu(
                              a, b, alternative="two-sided").pvalue)
    return out


def linkage_comparison(genome):
    """Mean r2 between the classes, to ask whether recombination explains the gap."""
    sel = genome[(genome.coverage >= MIN_GENOME_COVERAGE)
                 & (genome.breadth_minCov >= MIN_GENOME_BREADTH)
                 & genome.r2_mean.notna() & genome.vclass.notna()]
    a = sel.loc[sel.vclass == FOCAL, "r2_mean"]
    b = sel.loc[sel.vclass == COMPARATOR, "r2_mean"]
    return dict(n_focal=len(a), n_comparator=len(b),
                median_focal=float(a.median()), median_comparator=float(b.median()),
                mannwhitney_p=stats.mannwhitneyu(a, b, alternative="two-sided").pvalue)


# --------------------------------------------------------------------------
# panels c and d, selective constraint against temperature
# --------------------------------------------------------------------------

def temperature_gene_set(genome, gene, meta, vclass=FOCAL):
    """Genes of one viral class, relaxed filters, joined to sample temperature."""
    ok = passing_genomes(genome)
    sel = gene[gene.key.isin(ok.key)
               & (gene.coverage >= MIN_GENOME_COVERAGE)
               & (gene.breadth_minCov >= TEMP_GENE_BREADTH)
               & gene.pNpS_variants.notna()
               & gene.vclass.notna()
               & (gene.callable_sites >= TEMP_GENE_CALLABLE)
               & (gene.SNV_count >= TEMP_GENE_SNV)].copy()

    counts = sel.groupby("gs").size()
    sel = sel[sel.gs.isin(counts[counts >= TEMP_MIN_GENES].index)]

    sel = sel.merge(meta.drop_duplicates(["sample_id", "votu_id"]),
                    left_on=["sample_id", "genome"],
                    right_on=["sample_id", "votu_id"], how="left")
    sel = sel[sel.temperature.notna() & (sel.temperature <= MAX_TEMPERATURE)]

    sel = sel[sel.fc.isin(NAMED_CATEGORIES)]          # drop unassigned genes
    annotation = sel.annotation.fillna("")
    sel["is_glyco"] = (sel.fc == METABOLISM) & annotation.str.contains(
        GLYCO_RE, case=False, regex=True)
    sel["is_glyco_methyl"] = (sel.fc == METABOLISM) & annotation.str.contains(
        GLYCO_METHYL_RE, case=False, regex=True)
    return sel[sel.vclass == vclass].copy()


def category_odds_ratio(frame, mask):
    """
    Haldane-corrected odds ratio of nonsynonymous to synonymous SNVs for the
    focal category against the remaining named categories of the same genome,
    reduced to one value per sample and separately to one value per vOTU.
    """
    work = frame.assign(side=np.where(mask(frame), "focal", "rest"))
    counts = (work.groupby(["gs", "side"])[["SNV_N_count", "SNV_S_count"]]
                  .sum().unstack("side"))
    counts.columns = ["_".join(c) for c in counts.columns]
    needed = ["SNV_N_count_focal", "SNV_S_count_focal",
              "SNV_N_count_rest", "SNV_S_count_rest"]
    if not set(needed).issubset(counts.columns):
        return None, None
    counts = counts.join(frame.groupby("gs").agg(
        temperature=("temperature", "first"),
        sample_id=("sample_id", "first"),
        votu=("genome", "first"))).dropna()

    enough = ((counts.SNV_N_count_focal + counts.SNV_S_count_focal >= MIN_SNV_PER_SIDE)
              & (counts.SNV_N_count_rest + counts.SNV_S_count_rest >= MIN_SNV_PER_SIDE))
    counts = counts[enough].copy()
    if counts.empty:
        return None, None

    counts["log_or"] = np.log(
        ((counts.SNV_N_count_focal + 0.5) * (counts.SNV_S_count_rest + 0.5))
        / ((counts.SNV_S_count_focal + 0.5) * (counts.SNV_N_count_rest + 0.5)))

    per_sample = counts.groupby("sample_id").agg(
        log_or=("log_or", "median"), temperature=("temperature", "median"))
    per_votu = counts.groupby("votu").agg(
        log_or=("log_or", "median"), temperature=("temperature", "median"))
    return per_sample, per_votu


def permutation_spearman(x, y, n=N_PERMUTATION, seed=SEED):
    """Spearman rho with a P value from permuting x across the units."""
    rx, ry = rankdata(x), rankdata(y)
    rx = (rx - rx.mean()) / rx.std()
    ry = (ry - ry.mean()) / ry.std()
    observed = float((rx * ry).mean())
    rng = np.random.default_rng(seed)
    perms = np.argsort(rng.random((n, len(x))), axis=1)
    null = (rx[perms] * ry).mean(axis=1)
    return observed, float((np.abs(null) >= abs(observed) - 1e-12).mean())


def temperature_analysis(frame):
    """Four categories tested, Benjamini-Hochberg correction across them."""
    categories = [
        ("Glycosyltransferases", lambda d: d.is_glyco),
        ("Metabolism and modification class",
         lambda d: d.fc == METABOLISM),
        ("Virion structure",
         lambda d: d.fc == "Virion structure and morphogenesis"),
        ("DNA replication and repair",
         lambda d: d.fc == "DNA replication, repair, transcription or translation"),
    ]
    rows, points = [], {}
    for label, mask in categories:
        per_sample, per_votu = category_odds_ratio(frame, mask)
        if per_sample is None or len(per_sample) < 8:
            rows.append(dict(category=label, n_samples=0, n_votu=0))
            continue
        rho_s, p_s = permutation_spearman(per_sample.temperature.values,
                                          per_sample.log_or.values)
        rho_v, p_v = permutation_spearman(per_votu.temperature.values,
                                          per_votu.log_or.values)
        points[label] = (per_sample, per_votu)
        rows.append(dict(category=label, n_samples=len(per_sample),
                         n_votu=len(per_votu), rho_sample=rho_s, p_sample=p_s,
                         rho_votu=rho_v, p_votu=p_v))

    table = pd.DataFrame(rows)
    tested = table.p_sample.notna()
    table.loc[tested, "q_sample"] = false_discovery_control(
        table.loc[tested, "p_sample"].values, method="bh")
    return table, points


def diversity_against_temperature(genome, meta):
    """Nucleotide diversity of the focal class against sample temperature."""
    sel = genome[(genome.coverage >= MIN_GENOME_COVERAGE)
                 & (genome.breadth_minCov >= MIN_GENOME_BREADTH)
                 & genome.nucl_diversity.notna()
                 & (genome.vclass == FOCAL)]
    sel = sel.merge(meta.drop_duplicates(["sample_id", "votu_id"]),
                    left_on=["sample_id", "genome"],
                    right_on=["sample_id", "votu_id"], how="left")
    sel = sel[sel.temperature.notna() & (sel.temperature <= MAX_TEMPERATURE)]
    per_sample = sel.groupby("sample_id").agg(
        pi=("nucl_diversity", "median"), temperature=("temperature", "first"))
    rho, p = stats.spearmanr(per_sample.temperature, per_sample.pi)
    return dict(n_samples=len(per_sample), rho=float(rho), p=float(p))


# --------------------------------------------------------------------------
# figure
# --------------------------------------------------------------------------

def style():
    plt.rcParams.update({
        "figure.dpi": 400, "savefig.dpi": 400, "savefig.bbox": "tight",
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.size": 9, "axes.labelsize": 8, "axes.titlesize": 9,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 8,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlelocation": "left", "axes.titleweight": "regular",
        "xtick.direction": "out", "ytick.direction": "out",
    })


def box_with_points(ax, values, position, colour, width=0.30, jitter=0.085, rng=None):
    q1, median, q3 = np.percentile(values, [25, 50, 75])
    iqr = q3 - q1
    low = values[values >= q1 - 1.5 * iqr].min()
    high = values[values <= q3 + 1.5 * iqr].max()
    ax.plot([position, position], [low, q1], color=colour, lw=0.9, zorder=2)
    ax.plot([position, position], [q3, high], color=colour, lw=0.9, zorder=2)
    for y in (low, high):
        ax.plot([position - width * 0.3, position + width * 0.3], [y, y],
                color=colour, lw=0.9, zorder=2)
    ax.add_patch(plt.Rectangle((position - width / 2, q1), width, iqr,
                               facecolor="white", edgecolor=colour, lw=1.0, zorder=3))
    ax.plot(position + rng.uniform(-jitter, jitter, len(values)), values, "o",
            color=colour, ms=2.6, alpha=0.45, mew=0, zorder=4)
    ax.plot([position - width / 2, position + width / 2], [median, median],
            color=colour, lw=2.0, zorder=5, solid_capstyle="butt")


def panel_letter(ax, letter, dx=-0.26):
    ax.annotate(letter, xy=(dx, 1.02), xycoords="axes fraction",
                fontsize=10, fontweight="bold", va="bottom", ha="left")


def make_figure(pi, pnps, class_stats, temp_table, temp_points, outdir):
    style()
    rng = np.random.default_rng(5)
    fig, axes = plt.subplots(2, 2, figsize=(7.45, 5.45))

    specs = [
        (axes[0, 0], pi, "nucl_diversity", 100.0,
         "Nucleotide diversity, $\\pi$ (%)", "Same standing diversity", "pi"),
        (axes[0, 1], pnps, "pnps", 1.0,
         "$p_{N}/p_{S}$ per genome\n(higher = weaker constraint)",
         "Different protein constraint", "pnps"),
    ]
    for ax, frame, col, scale, ylabel, title, key in specs:
        a = frame.loc[frame.vclass == FOCAL, col].values * scale
        b = frame.loc[frame.vclass == COMPARATOR, col].values * scale
        box_with_points(ax, a, 0, COL_FOCAL, rng=rng)
        box_with_points(ax, b, 1, COL_COMP, rng=rng)
        ax.set_xticks([0, 1])
        ax.set_xticklabels([f"$\\it{{{FOCAL}}}$\n({len(a)})",
                            f"$\\it{{{COMPARATOR}}}$\n({len(b)})"])
        for label, colour in zip(ax.get_xticklabels(), [COL_FOCAL, COL_COMP]):
            label.set_color(colour)
        ax.set_xlim(-0.6, 1.6)
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        ax.margins(y=0.20)
        s = class_stats[key]
        note = f"$P$ = {s['mannwhitney_p']:.2g}"
        if key == "pnps":
            note = (f"{s['ratio']:.2f}$\\times$ "
                    f"[{s['ci'][0]:.2f}\u2013{s['ci'][1]:.2f}]\n" + note)
        ax.annotate(note, xy=(0.5, 1.0), xycoords="axes fraction",
                    ha="center", va="top", fontsize=7, linespacing=1.3)

    series = [("Glycosyltransferases", COL_GLYCO, "o", "-", 1.5, 1.0),
              ("Virion structure", COL_GREY, "s", "--", 1.0, 0.3),
              ("DNA replication and repair", COL_DNA, "^", "-.", 1.0, 0.3)]
    stats_by_category = temp_table.set_index("category")

    ax = axes[1, 0]
    for label, colour, marker, linestyle, lw, alpha in series:
        if label not in temp_points:
            continue
        per_sample, _ = temp_points[label]
        filled = alpha == 1.0
        ax.plot(per_sample.temperature, per_sample.log_or, marker,
                color=colour if filled else "none", mec=colour,
                mew=0.6 if filled else 1.0, ms=5.0 if filled else 4.2,
                alpha=alpha, zorder=3)
        slope, intercept = np.polyfit(per_sample.temperature.values,
                                      per_sample.log_or.values, 1)
        xs = np.linspace(per_sample.temperature.min(),
                         per_sample.temperature.max(), 50)
        ax.plot(xs, slope * xs + intercept, linestyle, color=colour, lw=lw,
                alpha=alpha, zorder=1)
    ax.axhline(0, color="0.75", lw=0.8, ls=":", zorder=0)
    ax.set_xlabel("Temperature (\u00b0C)")
    ax.set_ylabel("Focal class vs other named\nclasses, log odds ratio ($N$:$S$)")
    ax.set_title(f"Relative constraint with temperature ($\\it{{{FOCAL}}}$)")
    ax.margins(0.17, 0.22)
    y = 0.175
    for label, colour, _, _, _, alpha in series:
        if label not in stats_by_category.index:
            continue
        row = stats_by_category.loc[label]
        if pd.isna(row.get("rho_sample")):
            continue
        ax.annotate(
            f"{label.lower()}  $\\rho$ = {row.rho_sample:+.2f} "
            f"($P$ = {row.p_sample:.3f})".replace("-", "\u2212"),
            xy=(0.03, y), xycoords="axes fraction", ha="left", va="bottom",
            fontsize=7, color=colour, alpha=1.0 if alpha == 1.0 else 0.65)
        y -= 0.075

    ax = axes[1, 1]
    shown = [s for s in series if s[0] in stats_by_category.index][::-1]
    positions = np.arange(len(shown))
    for i, (label, colour, _, _, _, _) in enumerate(shown):
        row = stats_by_category.loc[label]
        if pd.isna(row.get("rho_sample")):
            continue
        ax.plot([row.rho_votu, row.rho_sample], [positions[i]] * 2, "-",
                color="0.82", lw=1.0, zorder=1)
        ax.plot(row.rho_sample, positions[i], "o", color=colour, ms=5.5,
                mec="white", mew=0.5, zorder=3)
        ax.plot(row.rho_votu, positions[i], "o", mfc="white", mec=colour,
                mew=1.2, ms=5.0, zorder=3)
    ax.axvline(0, color="0.75", lw=0.8, ls=":", zorder=0)
    ax.set_yticks(positions)
    ax.set_yticklabels([
        f"{label}\n({int(stats_by_category.loc[label].n_samples)} samples)"
        for label, *_ in shown])
    ax.set_xlabel("Spearman $\\rho$ with temperature")
    ax.set_title("Unit of replication")
    ax.margins(x=0.20, y=0.22)
    ax.annotate("filled: per sample\nopen: per vOTU", xy=(0.03, 0.03),
                xycoords="axes fraction", ha="left", va="bottom",
                fontsize=7, color="0.35", linespacing=1.3)

    for ax, letter, dx in ((axes[0, 0], "a", -0.26), (axes[0, 1], "b", -0.26),
                           (axes[1, 0], "c", -0.34), (axes[1, 1], "d", -0.26)):
        panel_letter(ax, letter, dx)
    fig.subplots_adjust(wspace=0.78, hspace=0.55, bottom=0.10, top=0.93,
                        left=0.12, right=0.97)
    path = os.path.join(outdir, "main_figure_microdiversity.pdf")
    fig.savefig(path)
    plt.close(fig)
    return path


# --------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--gene", required=True)
    parser.add_argument("--meta", required=True)
    parser.add_argument("--outdir", default="results")
    args = parser.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    genome, gene, meta = load_tables(args.genome, args.gene, args.meta)

    pi, pnps, class_stats = class_comparison(genome, gene)
    controls = reference_bias_controls(genome, pnps)
    linkage = linkage_comparison(genome)

    focal_genes = temperature_gene_set(genome, gene, meta, vclass=FOCAL)
    temp_table, temp_points = temperature_analysis(focal_genes)
    pi_vs_temperature = diversity_against_temperature(genome, meta)

    print("== comparison between viral classes ==")
    for key in ("pi", "pnps", "pn_per_kb", "ps_per_kb"):
        print(key, {k: v for k, v in class_stats[key].items() if k != "paired"})
    print("paired within sample, pi  ", class_stats["pi"]["paired"])
    print("paired within sample, pNpS", class_stats["pnps"]["paired"])
    print("\n== reference bias controls ==")
    for label, values in controls.items():
        print(label, values)
    print("\n== linkage ==\n", linkage)
    print("\n== temperature, by functional category ==")
    print(temp_table.to_string(index=False))
    print("\n== nucleotide diversity against temperature ==\n", pi_vs_temperature)

    temp_table.to_csv(os.path.join(args.outdir,
                                   "temperature_by_category.csv"), index=False)
    path = make_figure(pi, pnps, class_stats, temp_table, temp_points, args.outdir)
    print("\nfigure written to", path)


if __name__ == "__main__":
    main()

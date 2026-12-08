"""Generate four publication-grade 300-DPI figures for the GAA (Pompe disease) preprint strictly from tracked CSVs."""

from __future__ import annotations

from decimal import Decimal
from primary import fmt_dec as rhu
from textwrap import fill
from io import BytesIO
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from PIL import Image
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(exist_ok=True)

NAVY = "#163a52"
TEAL = "#1b7874"
CRIMSON = "#b52b3b"
GOLD = "#c7851c"
STEEL = "#54748c"
PLUM = "#7a3b69"
GRAY = "#6c7a86"
INK = "#1b2832"
LIGHT = "#eef3f5"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.edgecolor": "#4a5c68",
    "axes.linewidth": 0.85,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.titlesize": 10.8,
    "axes.titleweight": "bold",
    "axes.titlecolor": NAVY,
    "xtick.color": INK,
    "ytick.color": INK,
    "savefig.dpi": 300,
})


def scientific(value, places):
    number = Decimal(str(value))
    exponent = number.adjusted()
    mantissa = Decimal(rhu(number.scaleb(-exponent), places))
    if mantissa == 10:
        mantissa /= 10
        exponent += 1
    return f"{rhu(mantissa, places)}e{exponent:+d}"


def make_fig1():
    ot = pd.read_csv(ROOT / "gaa_open_targets.csv")
    cv = pd.read_csv(ROOT / "gaa_genetic_variants.csv")
    bl = pd.read_csv(ROOT / "gaa_genetic_baselines.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.15, 5.4), gridspec_kw={"width_ratios": [1.02, 1.25]})
    fig.subplots_adjust(left=0.075, right=0.985, top=0.90, bottom=0.34, wspace=0.26)

    # Panel A: Open Targets 26.09 direct association scores (top 14 by GSD II)
    gsd = ot[ot.disease_id == "MONDO_0009290"].sort_values("overall_score", ascending=False).head(14)
    genes = list(gsd["gene"])
    d_gly = ot[ot.disease_id == "MONDO_0002412"].set_index("gene")["overall_score"]
    d_gau = ot[ot.disease_id == "MONDO_0018150"].set_index("gene")["overall_score"]
    d_gsd = gsd.set_index("gene")["overall_score"]
    gaa_ga = float(gsd.set_index("gene").loc["GAA", "genetic_association_score"])
    gaa_ov = float(d_gsd.loc["GAA"])
    ugcg_ov = float(d_gsd.loc["UGCG"])
    ugcg_ga = float(gsd.set_index("gene").loc["UGCG", "genetic_association_score"])
    ugcg = gsd.set_index("gene").loc["UGCG"]
    release = ot["release"].iloc[0]
    tractability = gsd.set_index("gene").loc["GAA", "tractability_SM"].replace("|", ", ")
    n_dir = int(ot["has_direct_association"].sum())
    n_tot = int(len(ot))

    y = np.arange(len(genes))
    h = 0.27
    ax1.barh(y - h, [d_gsd.get(g, 0.0) for g in genes], height=h, color=NAVY, label="GSD II / Pompe")
    ax1.barh(y, [d_gly.get(g, 0.0) for g in genes], height=h, color=TEAL, alpha=0.85, label="Glycogen metabolism")
    ax1.barh(y + h, [d_gau.get(g, 0.0) for g in genes], height=h, color=GOLD, alpha=0.88, label="Gaucher comparator")
    ax1.set_yticks(y, genes, fontsize=8.8)
    ax1.invert_yaxis()
    ax1.set_xlim(0.0, 1.04)
    ax1.set_xlabel(f"Open Targets {release} direct association score", fontsize=9.2)
    ax1.set_title(f"A.  Target–disease associations ({n_dir}/{n_tot} direct pairs)", loc="left", pad=8)
    ax1.grid(axis="x", alpha=0.18)

    # Clear, non-overlapping callout box in lower-right white space
    ax1.text(
        0, -0.28,
        f"GAA overall {rhu(gaa_ov, 3)}, genetic {rhu(gaa_ga, 3)}.\n"
        f"SM: {fill(tractability, 52)}\n"
        f"UGCG overall {rhu(ugcg_ov, 3)}, clinical {rhu(ugcg.clinical_score, 3)}, genetic {rhu(ugcg_ga, 3)}.\n"
        f"{int(ugcg.miglustat_clinical_precedence_rows)} clinical_precedence records name miglustat.",
        transform=ax1.transAxes, ha="left", va="top", fontsize=8.8, color=INK, linespacing=1.16,
        bbox={"boxstyle": "round,pad=0.30", "facecolor": "#f5f8fa", "edgecolor": "#c2d0d8"},
    )
    ax1.legend(loc="center right", bbox_to_anchor=(1.0, 0.35), ncol=1, fontsize=7.8, frameon=False)

    # Panel B: ClinVar strict P/LP variant density across UniProt P10253 (1-952 aa)
    max_pos = int(bl.loc[bl["region"].str.startswith("Full length"), "end_aa"].iloc[0])
    mapped = cv[cv["audit_status"].isin(["mapped_missense", "mapped_truncating", "mapped_inframe_indel", "mapped_synonymous"])].copy()
    mapped["pos_int"] = pd.to_numeric(mapped["position"], errors="coerce")
    mapped = mapped.dropna(subset=["pos_int"])
    miss = mapped[mapped["audit_status"] == "mapped_missense"]["pos_int"].astype(int)
    other = mapped[mapped["audit_status"] != "mapped_missense"]["pos_int"].astype(int)

    bins = np.arange(1, max_pos + 21, 20)
    ax2.hist([miss, other], bins=bins, stacked=True, color=[CRIMSON, STEEL], alpha=0.88,
             label=[f"Missense ({len(miss)} records, {miss.nunique()} pos.)",
                    f"Truncating / in-frame / syn. ({len(other)} records)"])

    # Domain shading bands
    domains = [
        (1, 80, "#f0f2f4", "Pro"),
        (81, 136, "#e8f2f4", "P-dom"),
        (137, 346, "#f4f6f8", "N-β"),
        (347, 726, "#e5f3ef", "GH31 Catalytic Barrel (347–726)"),
        (727, 820, "#f5f0f5", "Prox C-β"),
        (821, max_pos, "#f7f4ec", "Dist C-β"),
    ]
    ymax = max(np.histogram(mapped["pos_int"].astype(int), bins=bins)[0]) * 1.24
    ax2.set_ylim(0, ymax)
    for s, e, col, lbl in domains:
        ax2.axvspan(s, e, color=col, alpha=0.42, zorder=0)
        ax2.text((s + e) / 2, ymax * 0.955, lbl, ha="center", va="top", fontsize=7.4,
                 color=NAVY if "GH31" in lbl else GRAY, fontweight="bold" if "GH31" in lbl else "normal")

    # Mark catalytic triad & +1 shelf markers along top margin
    cat_res = [404, 518, 600, 616, 674]
    ax2.scatter(cat_res, [ymax * 0.865] * len(cat_res), marker="v", s=34, color=CRIMSON, zorder=5,
                label="−1 catalytic core (Asp404/518/616, Arg600, His674)")
    nac_res = [432, 437, 742, 757]
    ax2.scatter(nac_res, [ymax * level for level in (0.80, 0.865, 0.80, 0.865)], marker="s", s=26, color=PLUM, zorder=5,
                label="5NN4 NAC allosteric sites")

    ax2.set_xlim(1, max_pos + 12)
    ax2.set_xticks([1, 80, 136, 347, 518, 616, 726, 820, max_pos])
    ax2.set_xlabel(f"Human GAA residue position (UniProt P10253, 1–{max_pos} aa)", fontsize=9.2)
    ax2.set_ylabel("Verified ClinVar strict P/LP records / 20 aa", fontsize=9.2)
    n_mapped = len(mapped)
    ax2.set_title(f"B.  ClinVar strict P/LP ({n_mapped} mapped)", loc="left", pad=8)
    ax2.grid(axis="y", alpha=0.18)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.50, -0.22), ncol=1, fontsize=8.3, frameon=False)

    fig.savefig(FIG_DIR / "figure1_associations.png", dpi=300)
    plt.close(fig)


def make_fig2():
    ct = pd.read_csv(ROOT / "geo_gaa_contrasts.csv").set_index("contrast_id")
    hl = pd.read_csv(ROOT / "geo_gaa_panel_results.csv")
    sa = pd.read_csv(ROOT / "geo_gaa_sensitivity_audit.csv")

    fig, axes = plt.subplots(2, 2, figsize=(11.15, 9.5))
    fig.subplots_adjust(left=0.09, right=0.975, top=0.94, bottom=0.205, wspace=0.27, hspace=0.94)
    a, b, c, d = axes.flat

    # Panel A: GSE38680 IOPD biopsies (Biceps 9v10 vs Quadriceps 11v7)
    genes_a = ["CTSD", "HSPA5", "CTSB", "GYS1", "LAMP1", "SQSTM1", "IGF2R", "LAMP2", "GAA", "TFEB"]
    sb = hl[hl.contrast_id == "GSE38680_biceps_pompe_vs_ctrl"].set_index("gene")
    sq = hl[hl.contrast_id == "GSE38680_quad_pompe0w_vs_ctrl"].set_index("gene")
    genes_a = [g for g in genes_a if g in sb.index and g in sq.index]
    ya = np.arange(len(genes_a), dtype=float)
    a.axvline(0.0, color=GRAY, ls="--", lw=0.9)
    for i, g in enumerate(genes_a):
        rb, rq = sb.loc[g], sq.loc[g]
        a.plot([rb.welch_ci_lo, rb.welch_ci_hi], [i - 0.16, i - 0.16], color=CRIMSON, lw=2.0)
        a.scatter([rb.log2fc], [i - 0.16], color=CRIMSON, s=34, zorder=3)
        a.plot([rq.welch_ci_lo, rq.welch_ci_hi], [i + 0.16, i + 0.16], color=NAVY, lw=1.7)
        a.scatter([rq.log2fc], [i + 0.16], facecolors="white", edgecolors=NAVY, linewidths=1.3, s=34, zorder=3)
    a.set_yticks(ya, genes_a, fontsize=9.0)
    a.invert_yaxis()
    a.set_xlim(-1.15, 2.35)
    a.set_xlabel("log₂FC vs Control (95% Welch CI)", fontsize=9.4)
    nb_c, nb_k = int(ct.loc["GSE38680_biceps_pompe_vs_ctrl", "n_case"]), int(ct.loc["GSE38680_biceps_pompe_vs_ctrl", "n_ctrl"])
    nq_c, nq_k = int(ct.loc["GSE38680_quad_pompe0w_vs_ctrl", "n_case"]), int(ct.loc["GSE38680_quad_pompe0w_vs_ctrl", "n_ctrl"])
    nb_q = int(ct.loc["GSE38680_biceps_pompe_vs_ctrl", "n_sig_qfull_005"])
    nq_q = int(ct.loc["GSE38680_quad_pompe0w_vs_ctrl", "n_sig_qfull_005"])
    pb_p = float(ct.loc["GSE38680_biceps_pompe_vs_ctrl", "perm_p_signed_two_sided"])
    pq_p = float(ct.loc["GSE38680_quad_pompe0w_vs_ctrl", "perm_p_signed_two_sided"])
    a.set_title("A.  GSE38680 baseline muscle", loc="left", pad=7)
    a.grid(axis="x", alpha=0.16)
    a.text(
        0, -0.39,
        f"Biceps ({nb_c}v{nb_k}): {nb_q:,} q < 0.05\n"
        f"  Pathway perm p = {rhu(pb_p, 4)}\n"
        f"Quad ({nq_c}v{nq_k}): {nq_q:,} q < 0.05\n"
        f"  Pathway perm p = {rhu(pq_p, 4)}",
        transform=a.transAxes, ha="left", va="top", fontsize=8.8, color=INK, linespacing=1.20,
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "#f7f9fa", "edgecolor": "#cbd6dc"},
    )
    a.legend(
        handles=[
            Line2D([0], [0], color=CRIMSON, marker="o", lw=2.0, markersize=5.5, label=f"Biceps IOPD vs Ctrl ({nb_c}v{nb_k})"),
            Line2D([0], [0], color=NAVY, marker="o", mfc="white", lw=1.7, markersize=5.5, label=f"Quadriceps 0w vs Ctrl ({nq_c}v{nq_k})"),
        ],
        loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=2, fontsize=8.0, frameon=False,
    )

    # Panel B: Paired ERT responses (GSE38680 52w rhGAA vs 0w paired 10v10; GSE159062 3D muscle paired 3v3)
    genes_b = ["IGF2R", "CTSB", "GYS1", "HSPA5", "LAMP2", "SQSTM1", "LAMP1", "CTSD", "TFEB", "GAA"]
    s52 = hl[hl.contrast_id == "GSE38680_quad_rhgaa52w_vs_0w_paired"].set_index("gene")
    s3d = hl[hl.contrast_id == "GSE159062_muscle3d_rhgaa_vs_untreated_paired"].set_index("gene")
    genes_b = [g for g in genes_b if g in s52.index and g in s3d.index]
    yb = np.arange(len(genes_b), dtype=float)
    b.axvline(0.0, color=GRAY, ls="--", lw=0.9)
    for i, g in enumerate(genes_b):
        r1, r2 = s52.loc[g], s3d.loc[g]
        b.plot([r1.paired_ci_lo, r1.paired_ci_hi], [i - 0.16, i - 0.16], color=TEAL, lw=2.0)
        b.scatter([r1.log2fc], [i - 0.16], color=TEAL, s=34, zorder=3)
        b.plot([r2.paired_ci_lo, r2.paired_ci_hi], [i + 0.16, i + 0.16], color=GOLD, lw=1.7)
        b.scatter([r2.log2fc], [i + 0.16], facecolors="white", edgecolors=GOLD, linewidths=1.3, s=34, zorder=3)
    b.set_yticks(yb, genes_b, fontsize=9.0)
    b.invert_yaxis()
    b.set_xlim(-1.18, 0.92)
    b.set_xlabel("Paired rhGAA log₂FC (95% paired t CI)", fontsize=9.4)
    n52 = int(ct.loc["GSE38680_quad_rhgaa52w_vs_0w_paired", "n_case"])
    q52 = int(ct.loc["GSE38680_quad_rhgaa52w_vs_0w_paired", "n_sig_qfull_005"])
    n3d = int(ct.loc["GSE159062_muscle3d_rhgaa_vs_untreated_paired", "n_case"])
    q3d = int(ct.loc["GSE159062_muscle3d_rhgaa_vs_untreated_paired", "n_sig_qfull_005"])
    igf_q = float(s52.loc["IGF2R", "q_full"])
    b.set_title("B.  Paired rhGAA ERT transcriptional response", loc="left", pad=7)
    b.grid(axis="x", alpha=0.16)
    b.text(
        0, -0.39,
        f"GSE38680 52w vs 0w ({n52} paired):\n"
        f"  {q52:,} paired q < 0.05\n"
        f"  IGF2R {rhu(s52.loc['IGF2R', 'log2fc'], 3).replace('-', '−')} (q = {rhu(igf_q, 3)})\n"
        f"GSE159062 3D muscle ({n3d} paired):\n"
        f"  {q3d} q < 0.05 (IGF2R p = {rhu(float(s3d.loc['IGF2R', 'primary_p']), 3)})",
        transform=b.transAxes, ha="left", va="top", fontsize=8.8, color=INK, linespacing=1.18,
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "#f3f9f8", "edgecolor": "#bcd6d2"},
    )
    b.legend(
        handles=[
            Line2D([0], [0], color=TEAL, marker="o", lw=2.0, markersize=5.5, label=f"GSE38680 52w rhGAA ({n52} paired)"),
            Line2D([0], [0], color=GOLD, marker="o", mfc="white", lw=1.7, markersize=5.5, label=f"GSE159062 3D rhGAA ({n3d} paired)"),
        ],
        loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=2, fontsize=8.0, frameon=False,
    )

    # Panel C: GSE155637 Deferoxamine splicing rescue in c.-32-13T>G fibroblasts (3v3, DESeq2)
    genes_c = ["GYS1", "GAA", "CTSB", "IGF2R", "LAMP1", "SQSTM1", "CTSD", "TFEB", "HSPA5", "ACE"]
    sdfx = hl[hl.contrast_id == "GSE155637_fibro_dfx_vs_dmso"].set_index("gene")
    genes_c = [g for g in genes_c if g in sdfx.index]
    yc = np.arange(len(genes_c), dtype=float)
    c.axvline(0.0, color=GRAY, ls="--", lw=0.9)
    for i, g in enumerate(genes_c):
        r = sdfx.loc[g]
        col = CRIMSON if g in ("GAA", "GYS1") else NAVY
        c.plot([r.welch_ci_lo, r.welch_ci_hi], [i, i], color=col, lw=2.0)
        c.scatter([r.log2fc], [i], color=col, s=38, zorder=3)
    c.set_yticks(yc, genes_c, fontsize=9.0)
    c.invert_yaxis()
    c.set_xlim(-2.65, 3.65)
    c.set_xlabel("Size-factor normalized log₂FC (95% Welch CI)", fontsize=9.4)
    nd_a = int(ct.loc["GSE155637_fibro_dfx_vs_dmso", "n_case"])
    nd_b = int(ct.loc["GSE155637_fibro_dfx_vs_dmso", "n_ctrl"])
    nd_qp = int(ct.loc["GSE155637_fibro_dfx_vs_dmso", "n_panel_qpanel_005"])
    gaa_fc = float(sdfx.loc["GAA", "log2fc"])
    gaa_p = float(sdfx.loc["GAA", "primary_p"])
    c.set_title(f"C.  GSE155637 fibroblast line: DFX vs DMSO ({nd_a}v{nd_b})", loc="left", pad=7)
    c.grid(axis="x", alpha=0.16)
    c.text(
        0, -0.39,
        f"{int(ct.loc['GSE155637_fibro_dfx_vs_dmso', 'n_sig_qfull_005'])} full-matrix q < 0.05; {nd_qp} q_panel < 0.05\n"
        f"GAA: +{rhu(gaa_fc, 3)} log₂ (p = {rhu(gaa_p, 4)})\n"
        f"q_panel = {rhu(sdfx.loc['GAA', 'q_panel'], 3)}, q_full = {rhu(sdfx.loc['GAA', 'q_full'], 3)}",
        transform=c.transAxes, ha="left", va="top", fontsize=8.8, color=INK, linespacing=1.22,
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "#fdf5f5", "edgecolor": "#e6c3c3"},
    )

    # Panel D: GSE316968 (Mar 2026) Pompe fibroblasts Palmitate vs BSA (dedup 3v2 vs naive 3v3)
    genes_d = ["GAA", "GYS1", "CTSD", "LAMP2", "ACE", "LAMP1", "CTSB", "TFEB", "SQSTM1", "HSPA5"]
    sdd = hl[hl.contrast_id == "GSE316968_fibro_palm_vs_bsa_dedup"].set_index("gene")
    sna = hl[hl.contrast_id == "GSE316968_fibro_palm_vs_bsa_naive6col"].set_index("gene")
    genes_d = [g for g in genes_d if g in sdd.index and g in sna.index]
    yd = np.arange(len(genes_d), dtype=float)
    d.axvline(0.0, color=GRAY, ls="--", lw=0.9)
    for i, g in enumerate(genes_d):
        r1, r2 = sdd.loc[g], sna.loc[g]
        d.plot([r1.welch_ci_lo, r1.welch_ci_hi], [i - 0.16, i - 0.16], color=PLUM, lw=2.0)
        d.scatter([r1.log2fc], [i - 0.16], color=PLUM, s=34, zorder=3)
        d.plot([r2.welch_ci_lo, r2.welch_ci_hi], [i + 0.16, i + 0.16], color=STEEL, lw=1.5, alpha=0.82)
        d.scatter([r2.log2fc], [i + 0.16], facecolors="white", edgecolors=STEEL, linewidths=1.2, s=32, zorder=3)
    d.set_yticks(yd, genes_d, fontsize=9.0)
    d.invert_yaxis()
    d.set_xlim(-1.45, 1.72)
    d.set_xlabel("TMM log₂FC Palmitate vs BSA (95% Welch CI)", fontsize=9.4)
    n31_a = int(ct.loc["GSE316968_fibro_palm_vs_bsa_dedup", "n_case"])
    n31_b = int(ct.loc["GSE316968_fibro_palm_vs_bsa_dedup", "n_ctrl"])
    q31_d = int(ct.loc["GSE316968_fibro_palm_vs_bsa_dedup", "n_sig_qfull_005"])
    q31_n = int(ct.loc["GSE316968_fibro_palm_vs_bsa_naive6col", "n_sig_qfull_005"])
    dup_rows = int(sa.loc[sa.metric == "duplicate_control_column_audit", "value"].iloc[0])
    dup_tot = int(sa.loc[sa.metric == "duplicate_control_column_audit", "n_genes"].iloc[0])
    six = ct.loc["GSE316968_fibro_palm_vs_bsa_naive6col"]
    six_n = f"{int(six.n_case)}v{int(six.n_ctrl)}"
    dup_r = sa.loc[sa.metric == "duplicate_control_column_audit", "pearson_r"].iloc[0]
    d.set_title(f"D.  GSE316968 palmitate sensitivity analysis", loc="left", pad=7)
    d.grid(axis="x", alpha=0.16)
    d.text(
        0, -0.39,
        f"GAA_bsa_1 and GAA_bsa_2 agree on\n"
        f"{dup_rows:,}/{dup_tot:,} rows; r = {rhu(dup_r, 6)}\n"
        f"Dedup ({n31_a}v{n31_b}): {q31_d} q < 0.05\n"
        f"All columns ({six_n}): {q31_n} hit ({six.full_fdr_hit_genes_if_sparse})",
        transform=d.transAxes, ha="left", va="top", fontsize=8.8, color=INK, linespacing=1.20,
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "#f7f3f8", "edgecolor": "#d4c3d9"},
    )
    d.legend(
        handles=[
            Line2D([0], [0], color=PLUM, marker="o", lw=2.0, markersize=5.5, label=f"BSA columns 1, 3 ({n31_a}v{n31_b})"),
            Line2D([0], [0], color=STEEL, marker="o", mfc="white", lw=1.5, markersize=5.5, label=f"All columns ({six_n})"),
        ],
        loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=2, fontsize=8.0, frameon=False,
    )

    fig.savefig(FIG_DIR / "figure2_transcriptomics.png", dpi=300)
    plt.close(fig)


def make_fig3():
    ss = pd.read_csv(ROOT / "gaa_pdb_sasa_summary.csv")
    ce = pd.read_csv(ROOT / "gaa_pdb_clinvar_enrichment.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.15, 5.8), gridspec_kw={"width_ratios": [1.14, 1.02]})
    fig.subplots_adjust(left=0.145, right=0.99, top=0.90, bottom=0.22, wspace=0.52)

    # Panel A: Stacked -1 catalytic core vs +1 aglycone shelf burial across all 11 catalytic complexes
    cat = ss[ss.site_class == "catalytic_active_site"].copy()
    cat["other_buried"] = np.maximum(0.0, cat["prot_buried_sasa_960_A2"] - cat["minus1_buried_960_A2"] - cat["plus1_buried_960_A2"])
    cat = cat.sort_values("plus1_buried_960_A2", ascending=True)
    labels_a = [f"{r.pdb} {r.compound.split(' (')[0]} ({rhu(r.resolution_A, 2)} Å)"
                for r in cat.itertuples()]
    labels_a = [v.replace("1-Deoxynojirimycin", "1-DNJ").replace("N-hydroxyethyl-DNJ", "Miglitol") for v in labels_a]
    y1 = np.arange(len(cat))
    m1 = cat["minus1_buried_960_A2"].to_numpy()
    p1 = cat["plus1_buried_960_A2"].to_numpy()
    oth = cat["other_buried"].to_numpy()
    tot = cat["prot_buried_sasa_960_A2"].to_numpy()

    ax1.barh(y1, m1, color=NAVY, label="−1 catalytic core ΔSASA (Å²)")
    ax1.barh(y1, p1, left=m1, color=TEAL, label="+1 aglycone selectivity shelf ΔSASA (Å²)")
    ax1.barh(y1, oth, left=m1 + p1, color=GOLD, alpha=0.85, label="Other active-site / rim ΔSASA (Å²)")

    dnj_tot = float(cat.loc[cat["pdb"] == "5NN5", "prot_buried_sasa_960_A2"].iloc[0])
    ax1.axvline(dnj_tot, color=CRIMSON, ls="--", lw=1.1, zorder=2, label=f"5NN5 1-DNJ baseline ({rhu(dnj_tot, 1)} Å²)")

    for i, (t, pl, pct) in enumerate(zip(tot, p1, cat["lig_pct_buried_960"].to_numpy())):
        ax1.text(
            t + 4.5, i,
            f"{rhu(t, 1)} / {rhu(pl, 1)}",
            va="center", ha="left", fontsize=8.8, color=INK, fontweight="bold" if pl >= 20 else "normal",
            bbox={"boxstyle": "round,pad=0.14", "facecolor": "white", "edgecolor": "none", "alpha": 0.92},
            zorder=5,
        )
    ax1.set_yticks(y1, labels_a, fontsize=8.3)
    ax1.set_xlim(0, 392)
    ax1.set_xlabel("Protein active-site ΔSASA at 960 points (Å²)", fontsize=9.3)
    ax1.set_title(f"A.  Subsite burial ({len(cat)} catalytic complexes)", loc="left", pad=8)
    ax1.grid(axis="x", alpha=0.16)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.15), ncol=2, fontsize=7.6, frameon=False)

    # Panel B: Matched-denominator ClinVar missense enrichment (Full-length P10253 = 952 aa)
    ce_fl = ce[ce["denominator"].str.startswith("Full length")].copy()
    keep_sites = [
        ("5NN5 (1-DNJ) -1 catalytic core (<=4.5 A)", "5NN5 1-DNJ (−1 core)"),
        ("5NN8 acarbose catalytic -1..+3 pocket (<=4.5 A)", "5NN8 Acarbose (−1..+3)"),
        ("9GSV (4c,", "9GSV 4c pocket"),
        ("C-branched iminosugar pocket union (9GTW-9GTC, <=4.5 A)", "9GTW–9GTC union"),
        ("9GTW (3g,", "9GTW 3g pocket"),
        ("Catalytic active site union (all complexes, <=4.5 A)", "All catalytic union"),
        ("5NN4 allosteric NAC Site 1 (His432-Arg437/Thr834)", "5NN4 NAC Site 1"),
        ("5NN8 secondary trefoil carbohydrate site (Chain H)", "5NN8 Trefoil site"),
        ("5NN4 allosteric NAC union (Site 1 + Site 2, <=4.5 A)", "5NN4 NAC union"),
        ("+1 aglycone selectivity shelf (Leu650/Ser676-678/Phe525/Trp618/Asp282)", "+1 aglycone shelf"),
    ]
    rows_b = []
    for raw_name, disp in keep_sites:
        m = ce_fl[ce_fl["site_name"].str.startswith(raw_name)]
        if not m.empty:
            r = m.iloc[0]
            rows_b.append((disp, float(r["missense_site_pct"]), int(r["missense_k"]), int(r["site_N_in_denom"]),
                           float(r["missense_hypergeom_p"]), float(r["missense_bg_pct"])))

    y2 = np.arange(len(rows_b))
    bg_pct = rows_b[0][5]
    colors_b = [CRIMSON if p < 0.005 else (TEAL if "shelf" in nm else STEEL) for nm, _, _, _, p, _ in rows_b]
    ax2.barh(y2, [x[1] for x in rows_b], color=colors_b, alpha=0.90)
    ax2.axvline(bg_pct, color=NAVY, ls="--", lw=1.2, zorder=2, label=f"Full-length P10253 baseline ({rhu(bg_pct, 1)}%)")

    for i, (nm, pct, k, n, pv, _) in enumerate(rows_b):
        p_txt = f"p={scientific(pv, 1)}" if pv < 0.001 else f"p={rhu(pv, 3)}"
        ax2.text(
            max(pct, 0.5) + 1.4, i,
            f"{k}/{n} ({rhu(pct, 1)}%, {p_txt})",
            va="center", ha="left", fontsize=8.8, color=INK, fontweight="bold" if (pv < 0.005 or k == 0) else "normal",
            bbox={"boxstyle": "round,pad=0.14", "facecolor": "white", "edgecolor": "none", "alpha": 0.92},
            zorder=5,
        )
    ax2.set_yticks(y2, [x[0] for x in rows_b], fontsize=8.4)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 120)
    ax2.set_xticks(range(0, 101, 20))
    ax2.set_xlabel("ClinVar strict P/LP missense-bearing residues (%)", fontsize=9.3)
    ax2.set_title(f"B.  ClinVar missense enrichment ({int(ce_fl.denom_M.iloc[0])} aa)", loc="left", pad=8)
    ax2.grid(axis="x", alpha=0.16)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.48, -0.15), ncol=1, fontsize=7.8, frameon=False)

    fig.savefig(FIG_DIR / "figure3_structures.png", dpi=300)
    plt.close(fig)


def render_mol_grid(df_sub: pd.DataFrame) -> np.ndarray:
    mols = []
    legends = []
    for r in df_sub.itertuples():
        m = Chem.MolFromSmiles(r.canonical_smiles)
        AllChem.Compute2DCoords(m)
        mols.append(m)
        short = {"9GTW_3g": f"9GTW 3g (Brenk {r.brenk_count})", "9GSV_4c": "9GSV 4c (Parent)",
                 "CLIN_MIGLUSTAT": "Miglustat (Opfolda)"}.get(r.compound_id, r.compound_id)
        if r.compound_id.startswith("GAA-OPT"):
            short = f"{r.compound_id} (MW {rhu(r.mw, 1)}, TPSA {rhu(r.tpsa, 1)})"
        legends.append(short)

    ncols = 3
    nrows = 3
    cw, ch = 640, 300
    drawer = rdMolDraw2D.MolDraw2DCairo(cw * ncols, ch * nrows, cw, ch)
    opts = drawer.drawOptions()
    opts.minFontSize = 38
    opts.maxFontSize = 46
    opts.bondLineWidth = 4.6
    opts.legendFontSize = 48
    opts.legendFraction = 0.22
    opts.padding = 0.08
    drawer.DrawMolecules(mols, legends=legends)
    drawer.FinishDrawing()
    img = Image.open(BytesIO(drawer.GetDrawingText()))
    return np.asarray(img)


def make_fig4():
    ch = pd.read_csv(ROOT / "gaa_compound_candidates.csv")
    ex = pd.read_csv(ROOT / "gaa_pdb_exit_rays.csv")

    fig = plt.figure(figsize=(11.15, 9.5))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.32], left=0.075, right=0.975, top=0.94, bottom=0.015, wspace=0.40, hspace=0.75)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[1, :])

    # Panel A: cLogP vs TPSA chemical space (excluding off-scale Acarbose, noted dynamically in callout)
    acar = ch[ch.compound_id == "5NN8_ACARBOSE"].iloc[0]
    plot_df = ch[ch.compound_id != "5NN8_ACARBOSE"].copy()
    ax1.axvspan(60, 130, color="#edf7f5", alpha=0.55, zorder=0)
    ax1.axhline(0.0, color=GRAY, ls=":", lw=0.8)

    for r in plot_df.itertuples():
        if r.compound_id.startswith("GAA-OPT"):
            col, mk, sz, zo, lw = TEAL, "D", 62, 4, 0.5
        elif r.compound_id == "CLIN_MIGLUSTAT":
            col, mk, sz, zo, lw = GOLD, "*", 155, 9, 0.7
        elif int(r.brenk_count) > 0:
            col, mk, sz, zo, lw = CRIMSON, "X", 58, 6, 0.7
        else:
            col, mk, sz, zo, lw = NAVY, "o", 56, 4, 0.6
        if r.compound_id == "9GSV_4c":
            ax1.scatter([r.tpsa], [r.clogp], facecolors="white", edgecolors=NAVY, marker="o", s=86, zorder=5, linewidths=1.8)
        else:
            ax1.scatter([r.tpsa], [r.clogp], color=col, marker=mk, s=sz, zorder=zo, edgecolors="white", linewidths=lw)

    pidx = plot_df.set_index("compound_id")
    designs = ch[ch.compound_id.str.startswith("GAA-OPT")]
    ann_pts = {
        "9GTW_3g": (-8, 13, "center", CRIMSON, f"9GTW 3g (Brenk {pidx.loc['9GTW_3g', 'brenk_count']})"),
        "9GSV_4c": (-14, -2, "right", NAVY, "9GSV 4c"),
        "9GSW_4d": (16, 16, "left", CRIMSON, "9GSW 4d"),
        "9GTC_4g": (14, -22, "left", CRIMSON, "9GTC 4g"),
        "9GTT_4l": (5, 6, "left", NAVY, "9GTT 4l"),
        "9GTN_4k": (5, 4, "left", NAVY, f"9GTN 4k (HBD {pidx.loc['9GTN_4k', 'hbd']})"),
        "5NN5_DNJ": (-5, 7, "right", NAVY, "5NN5 1-DNJ"),
        "CLIN_MIGLUSTAT": (-8, -14, "right", GOLD, "Miglustat"),
        "5NN4_NAC": (-3, -15, "center", CRIMSON, "5NN4 NAC (thiol)"),
        "GAA-OPT-1": (-7, 7, "right", TEAL, "OPT-1"),
        "GAA-OPT-2": (-7, 6, "right", TEAL, "OPT-2"),
        "GAA-OPT-3": (-6, -12, "right", TEAL, "OPT-3"),
        "GAA-OPT-4": (6, 8, "left", TEAL, "OPT-4"),
        "GAA-OPT-5": (6, 8, "left", TEAL, "OPT-5"),
        "GAA-OPT-6": (0, -15, "center", TEAL, "OPT-6"),
    }
    for cid, (dx, dy, ha, col, lbl) in ann_pts.items():
        if cid in pidx.index:
            rr = pidx.loc[cid]
            use_arrow = cid in ("9GSW_4d", "9GSV_4c", "9GTC_4g")
            ax1.annotate(
                lbl, (float(rr.tpsa), float(rr.clogp)), xytext=(dx, dy), textcoords="offset points",
                fontsize=8.4 if use_arrow else 8.8, fontweight="bold" if cid.startswith("GAA-OPT") or cid == "CLIN_MIGLUSTAT" else "normal",
                color=col, ha=ha, va="center",
                arrowprops={"arrowstyle": "-", "color": col, "lw": 0.7, "alpha": 0.75} if use_arrow else None,
                bbox={"boxstyle": "round,pad=0.11", "facecolor": "white", "edgecolor": "none", "alpha": 0.88},
                zorder=7,
            )

    ax1.set_xlim(55, 142)
    ax1.set_ylim(-3.8, 1.05)
    ax1.set_xlabel("Topological polar surface area, TPSA (Å²)", fontsize=9.3)
    ax1.set_ylabel("RDKit Crippen cLogP", fontsize=9.3)
    ax1.set_title(f"A.  Chemical space ({len(plot_df)} molecules shown)", loc="left", pad=7)
    ax1.grid(alpha=0.16)
    ax1.text(
        0, -0.33,
        f"Off-scale: 5NN8 Acarbose\n"
        f"(MW {acar['mw_disp']}, TPSA {acar['tpsa_disp']} Å², cLogP {str(acar['clogp_disp']).replace('-', '−')},\n"
        f"Lipinski {int(acar['lipinski_violations'])}, Brenk {int(acar['brenk_count'])})",
        transform=ax1.transAxes, ha="left", va="top", fontsize=8.8, color=GRAY, linespacing=1.18,
        bbox={"boxstyle": "round,pad=0.20", "facecolor": "#f7f9fa", "edgecolor": "#d0dae0"},
    )
    ax1.legend(
        handles=[
            Line2D([0], [0], marker="D", color="w", markerfacecolor=TEAL, markersize=7, label=f"{len(designs)} designs ({int(designs.pains_count.sum()+designs.brenk_count.sum())} alerts, {int(designs.lipinski_violations.sum())} Lip.)"),
            Line2D([0], [0], marker="*", color="w", markerfacecolor=GOLD, markersize=10, label="Miglustat (approved ERT stabilizer)"),
            Line2D([0], [0], marker="o", color="w", markerfacecolor=NAVY, markersize=7, label="Alert-free crystal ligands"),
            Line2D([0], [0], marker="X", color="w", markerfacecolor=CRIMSON, markersize=7, label="Brenk-flagged ligands"),
        ],
        loc="upper left", bbox_to_anchor=(0, -0.52), ncol=2, fontsize=7.4, frameon=False,
    )

    # Panel B: 3-step exit-ray clearance on 9GTW (3g) & 9GSV (4c) + dual-pH dimorphite-dl caveat
    passing = ex[ex["passes_3step_ray"] == True].copy()
    # Include top passing rays plus 2 tight -1 reference rays from 9GTW for contrast
    tight = ex[(ex["pdb"] == "9GTW") & (ex["atom"].isin(["O2", "C3", "N5"]))].copy()
    show_r = pd.concat([passing, tight], ignore_index=True)
    y_r = np.arange(len(show_r))
    w = 0.25
    ax2.barh(y_r - w, show_r["clear_2p0A"], height=w, color=NAVY, label="2.0 Å step clearance")
    ax2.barh(y_r, show_r["clear_3p5A"], height=w, color=TEAL, label="3.5 Å step clearance")
    ax2.barh(y_r + w, show_r["clear_5p0A"], height=w, color=GOLD, label="5.0 Å step clearance")
    ext = ex.external_cutoff_A.iloc[0]
    self_cut = ex.self_cutoff_A.iloc[0]
    ax2.axvline(ext, color=CRIMSON, ls="--", lw=1.1, label=f"{rhu(ext,2)} Å external cutoff ({rhu(self_cut,2)} Å self)")

    rlbls = [f"{r.pdb} {r.atom}" + ({"C11": " meta", "C12": " para"}.get(r.atom, "")) + (" ✓" if r.passes_3step_ray else "") for r in show_r.itertuples()]
    ax2.text(0.98, 1.0, "5.0 Å step obstacle:", transform=ax2.transAxes, ha="right", va="bottom", fontsize=8.8)
    for i, r in enumerate(show_r.itertuples()):
        lim = str(r.limiting_res_5p0A)
        if lim.startswith("SYMMATE_"):
            lim = "mate " + lim.split(":")[1].split()[0]
        ax2.text(
            10.8, i,
            f"{rhu(r.clear_5p0A, 2)}  {lim}", va="center", ha="right", fontsize=8.8, color=INK,
            bbox={"boxstyle": "round,pad=0.10", "facecolor": "white", "edgecolor": "none", "alpha": 0.88},
        )
    ax2.set_yticks(y_r, rlbls, fontsize=8.4)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 11)
    ax2.set_xticks(range(0, 7, 2))
    ax2.set_xlabel("External heavy-atom clearance (Å)", fontsize=9.3)
    ax2.set_title("B.  Parent-ligand exit rays", loc="left", pad=7)
    ax2.grid(axis="x", alpha=0.16)
    amines = ch[ch.amine_rule.notna()]
    rule = amines.iloc[0]
    ax2.text(
        0, -0.33,
        f"dimorphite-dl {rule.dimorphite_version} · {len(amines)} amines\n"
        f"pKa {rhu(rule.rule_mean_pka, 2)} ± {rhu(rule.rule_sd_pka, 2)} · pH 7.4 → 4.5\n"
        f"precision=0: {int(rule.dimorphite_q_pH74):+}/{int(rule.dimorphite_q_pH45):+}   "
        f"precision=1: {{{rule.dimorphite_range_pH74}}}→{rule.dimorphite_range_pH45}",
        transform=ax2.transAxes, ha="left", va="top", fontsize=8.8, color=INK, linespacing=1.18,
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "#fdf6ec", "edgecolor": "#e3cfa8"},
    )
    ax2.legend(loc="upper left", bbox_to_anchor=(0, -0.52), ncol=2, fontsize=7.4, frameon=False)

    # Panel C: Crisp RDKit 2D chemical structures (3x3 grid at high print legibility)
    panel_ids = ["9GTW_3g", "9GSV_4c", "CLIN_MIGLUSTAT", *designs.compound_id]
    df_c = ch.set_index("compound_id").loc[panel_ids].reset_index()
    grid_img = render_mol_grid(df_c)
    ax3.imshow(grid_img)
    ax3.axis("off")
    ax3.set_title("C.  Crystal parents, Miglustat (Opfolda), and alert-free C-branched analogs (GAA-OPT-1–6)",
                  loc="center", pad=6, fontsize=10.4)

    fig.savefig(FIG_DIR / "figure4_chemistry.png", dpi=300)
    plt.close(fig)


def main():
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("Generated all four 300-DPI figures in figures/.")


if __name__ == "__main__":
    main()

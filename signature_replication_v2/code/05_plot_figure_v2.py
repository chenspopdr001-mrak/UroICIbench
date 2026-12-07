#!/usr/bin/env python3
"""
05_plot_figure_v2.py
Version 2 of 4-panel publication figure (addresses Codex V04):
- Panel D x-axis uses exact relative-ratio wording (no absolute superiority inference)
- Panel D explicitly marks PH interaction diagnostic († PH int P = 0.038) on JAVELIN_Angio IMmotion150 external row
- Approximate preprocessing tags remain clearly visible
Outputs: Figure_signature_replication_v2_Gemini-Antigravity.{svg,pdf,png}
"""
import os
import pathlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.9,
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

RES_DIR = pathlib.Path(os.path.expanduser("~/UroICIbench/signature_replication_v1/run_v2/results"))
inter = pd.read_csv(RES_DIR / "interactions.tsv", sep="\t")
agree = pd.read_csv(RES_DIR / "score_agreement.tsv", sep="\t")
pc_df = pd.read_csv(RES_DIR / "panel_c_jav_angio_anon_z.tsv", sep="\t")

fig = plt.figure(figsize=(18.4, 11.9), dpi=300, facecolor="white")
gs = fig.add_gridspec(
    2, 2,
    height_ratios=[0.92, 1.38],
    width_ratios=[0.96, 1.28],
    left=0.052, right=0.985, top=0.925, bottom=0.088,
    wspace=0.36, hspace=0.34,
)

axA = fig.add_subplot(gs[0, 0])
axB = fig.add_subplot(gs[0, 1])
axC = fig.add_subplot(gs[1, 0])
axD = fig.add_subplot(gs[1, 1])

# ==============================================================================
# PANEL A: Full-bleed schematic of fixed 3-signature cross-trial design
# ==============================================================================
axA.set_xlim(0, 10)
axA.set_ylim(0, 10)
axA.axis("off")
axA.set_title("Cross-Trial Replication Design\n& Fixed Trial Denominators", fontsize=11.5, fontweight="bold", pad=12, color="#0F172A")

outer = FancyBboxPatch((0.05, 0.1), 9.9, 9.75, boxstyle="round,pad=0.08,rounding_size=0.25",
                       facecolor="#F8FAFC", edgecolor="#CBD5E1", linewidth=1.1)
axA.add_patch(outer)

box_im = FancyBboxPatch((0.35, 6.45), 4.25, 3.05, boxstyle="round,pad=0.08,rounding_size=0.2",
                        facecolor="#EFF6FF", edgecolor="#2563EB", linewidth=1.3)
axA.add_patch(box_im)
axA.text(2.475, 9.08, "IMmotion150 (Phase 2, 1L ccRCC)", ha="center", va="center", fontsize=9.2, fontweight="bold", color="#1E3A8A")
axA.text(2.475, 8.38, "Atezo + Bev (n = 88) vs Sunitinib (n = 89)", ha="center", va="center", fontsize=8.1, color="#1E40AF")
axA.text(2.475, 7.68, "Primary 2-arm: N = 177 (113 PFS events)", ha="center", va="center", fontsize=8.0, color="#334155")
axA.text(2.475, 7.00, "3-arm cutpoint ref: N = 263 (164 events)", ha="center", va="center", fontsize=7.8, color="#475569")

box_jav = FancyBboxPatch((5.40, 6.45), 4.25, 3.05, boxstyle="round,pad=0.08,rounding_size=0.2",
                         facecolor="#FEF3C7", edgecolor="#D97706", linewidth=1.3)
axA.add_patch(box_jav)
axA.text(7.525, 9.08, "JAVELIN Renal 101 (Phase 3, 1L ccRCC)", ha="center", va="center", fontsize=9.2, fontweight="bold", color="#92400E")
axA.text(7.525, 8.38, "Avelumab + Axitinib (n = 354) vs Sun (n = 372)", ha="center", va="center", fontsize=8.1, color="#92400E")
axA.text(7.525, 7.68, "Workbook S11∩S13: N = 726 (358 PFS events)", ha="center", va="center", fontsize=8.0, color="#334155")
axA.text(7.525, 7.00, "Paper text RNA-seq: N = 720 (350 + 370)", ha="center", va="center", fontsize=7.8, color="#475569")

transfers = [
    (5.15, "IMmotion_Teff (5 genes)", "Effector T-cell", "right", "#2563EB", "#DBEAFE"),
    (3.60, "IMmotion_Angio (6 genes)", "Angiogenesis", "right", "#0D9488", "#CCFBF1"),
    (2.05, "JAVELIN_Angio (26 genes)", "Angio (S8 vs S2)", "left", "#DC2626", "#FEE2E2"),
]
for yc, name, axis_lbl, direction, col, bg in transfers:
    pill = FancyBboxPatch((2.65, yc - 0.55), 4.70, 1.10, boxstyle="round,pad=0.05,rounding_size=0.18",
                          facecolor=bg, edgecolor=col, linewidth=1.1)
    axA.add_patch(pill)
    axA.text(5.00, yc + 0.16, name, ha="center", va="center", fontsize=8.7, fontweight="bold", color="#0F172A")
    axA.text(5.00, yc - 0.25, axis_lbl, ha="center", va="center", fontsize=7.7, color="#334155")
    if direction == "right":
        axA.text(1.45, yc, "Source", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#1E40AF")
        axA.text(8.55, yc, "External", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#92400E")
        axA.add_patch(FancyArrowPatch((2.00, yc), (2.60, yc), arrowstyle="-|>", mutation_scale=11, lw=1.6, color=col))
        axA.add_patch(FancyArrowPatch((7.40, yc), (8.00, yc), arrowstyle="-|>", mutation_scale=11, lw=1.6, color=col))
    else:
        axA.text(1.45, yc, "External", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#1E40AF")
        axA.text(8.55, yc, "Source", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#92400E")
        axA.add_patch(FancyArrowPatch((8.00, yc), (7.40, yc), arrowstyle="-|>", mutation_scale=11, lw=1.6, color=col))
        axA.add_patch(FancyArrowPatch((2.60, yc), (2.00, yc), arrowstyle="-|>", mutation_scale=11, lw=1.6, color=col))

foot = FancyBboxPatch((0.35, 0.38), 9.30, 0.92, boxstyle="round,pad=0.05,rounding_size=0.15",
                      facecolor="#F1F5F9", edgecolor="#94A3B8", linewidth=0.9)
axA.add_patch(foot)
axA.text(5.00, 0.98, "Unified Model: Surv(PFS, event) ~ T + Z + T:Z (per 1 SD in 2-arm cases)",
         ha="center", va="center", fontsize=7.3, fontweight="bold", color="#0F172A")
axA.text(5.00, 0.60, "Primary External BH: m = 3 (orig list + source rule) | S4A Erratum: 255-test BH",
         ha="center", va="center", fontsize=7.1, color="#475569")

# ==============================================================================
# PANEL B: Gene-list audit & scoring method provenance
# ==============================================================================
axB.set_title("Gene-List Verification (Original vs Legacy S2)\n& Scoring Method Provenance", fontsize=11.5, fontweight="bold", pad=12, color="#0F172A")

sigs_b = ["JAVELIN_Angio\n(26 orig / 26 legacy)", "IMmotion_Angio\n(6 genes)", "IMmotion_Teff\n(5 genes)"]
y_b = np.arange(len(sigs_b))
shared_n = np.array([8, 6, 5])
orig_only_n = np.array([18, 0, 0])
leg_only_n = np.array([18, 0, 0])

bar_h = 0.50
axB.barh(y_b, shared_n, height=bar_h, color="#2563EB", edgecolor="white", linewidth=0.8, label="Shared genes")
axB.barh(y_b, orig_only_n, left=shared_n, height=bar_h, color="#D97706", edgecolor="white", linewidth=0.8, label="Original S8 only")
axB.barh(y_b, leg_only_n, left=shared_n + orig_only_n, height=bar_h, color="#DC2626", edgecolor="white", linewidth=0.8, label="Legacy S2 only")

for i in range(len(sigs_b)):
    axB.text(shared_n[i] / 2, y_b[i], str(shared_n[i]), ha="center", va="center", color="white", fontsize=9.0, fontweight="bold")
    if orig_only_n[i] > 0:
        axB.text(shared_n[i] + orig_only_n[i] / 2, y_b[i], str(orig_only_n[i]), ha="center", va="center", color="white", fontsize=9.0, fontweight="bold")
    if leg_only_n[i] > 0:
        axB.text(shared_n[i] + orig_only_n[i] + leg_only_n[i] / 2, y_b[i], str(leg_only_n[i]), ha="center", va="center", color="white", fontsize=9.0, fontweight="bold")

notes_b = [
    "8/26 shared (18 orig + 18 legacy)\nSource: exact S16 rc3 z-mean\nExternal (IM150): approx S8 z-mean",
    "6/6 exact match (0 mismatch)\nSource/Ext: approx log2 TPM mean\n(S16 MCDERMOTT_ANGIO = z-mean)",
    "5/5 exact match (0 mismatch)\nSource/Ext: approx log2 TPM mean\n(S16 MCDERMOTT_TEFF = z-mean)",
]
totals_b = shared_n + orig_only_n + leg_only_n
for i, txt in enumerate(notes_b):
    axB.text(totals_b[i] + 1.4, y_b[i], txt, ha="left", va="center", fontsize=8.0, color="#1E293B", linespacing=1.3)

axB.set_yticks(y_b)
axB.set_yticklabels(sigs_b, fontsize=9.2, fontweight="bold", color="#0F172A")
axB.set_xlabel("Number of unique gene symbols (union of original & legacy S2)", fontsize=9.2, color="#1E293B")
axB.set_xlim(0, 74)
axB.set_ylim(-0.55, 2.75)
axB.spines["top"].set_visible(False)
axB.spines["right"].set_visible(False)
axB.grid(axis="x", linestyle="--", alpha=0.35, color="#94A3B8")
axB.set_axisbelow(True)
axB.legend(loc="upper center", bbox_to_anchor=(0.48, 1.01), ncol=3, frameon=False, fontsize=8.4)

# ==============================================================================
# PANEL C: Patient-level score agreement in JAVELIN 101 (JAVELIN_Angio, N=726)
# ==============================================================================
axC.set_title("Patient-Level Score Agreement in JAVELIN 101 (N = 726)\n(JAVELIN_Angio: Published S16 rc3 vs Legacy S2 ssGSEA)",
              fontsize=11.5, fontweight="bold", pad=12, color="#0F172A")

x_c = pc_df["z_orig_S8_S16"].values
y_c = pc_df["z_legacy_S2_ssgsea"].values
med_x = np.median(x_c)
med_y = np.median(y_c)
concordant = (x_c >= med_x) == (y_c >= med_y)
n_conc = int(concordant.sum())
n_disc = int((~concordant).sum())

axC.scatter(x_c[concordant], y_c[concordant], s=18, alpha=0.48, color="#2563EB", edgecolors="none",
            label=f"Concordant median stratum (n = {n_conc}, {100*n_conc/len(x_c):.1f}%)")
axC.scatter(x_c[~concordant], y_c[~concordant], s=26, alpha=0.88, color="#DC2626", edgecolors="white", linewidths=0.35,
            label=f"Jointly reclassified (n = {n_disc}, {100*n_disc/len(x_c):.1f}%)")

lims = [-3.6, 3.3]
axC.plot(lims, lims, linestyle=":", color="#64748B", linewidth=1.0, zorder=1)
axC.axvline(med_x, linestyle="--", color="#475569", linewidth=0.95, zorder=2)
axC.axhline(med_y, linestyle="--", color="#475569", linewidth=0.95, zorder=2)

def get_agr(decomp):
    row = agree[(agree["trial"] == "JAVELIN101") & (agree["signature_id"] == "JAVELIN_Angio") & (agree["decomposition_type"] == decomp)].iloc[0]
    return row["spearman_rho"], 100 * row["median_split_agreement"]

rho_tot, agr_tot = get_agr("total (gene_list + algorithm)")
rho_lst, agr_lst = get_agr("gene_list_only (zmean formula)")
rho_alg, agr_alg = get_agr("algorithm_only (orig S8 list)")

callout = (
    f"Joint vs Single-Factor Decomposition (N = 726)\n"
    f"Joint (List + Algo): ρ = {rho_tot:.3f}, Agr = {agr_tot:.1f}%\n"
    f"Gene-list only (S8 vs S2): ρ = {rho_lst:.3f}, Agr = {agr_lst:.1f}%\n"
    f"Algo only (z vs ssGSEA): ρ = {rho_alg:.3f}, Agr = {agr_alg:.1f}%"
)
axC.text(0.97, 0.035, callout, transform=axC.transAxes, ha="right", va="bottom",
         fontsize=7.4, color="#0F172A", linespacing=1.35,
         bbox=dict(boxstyle="round,pad=0.40", facecolor="white", edgecolor="#94A3B8", alpha=0.95, linewidth=0.9))

axC.set_xlim(lims)
axC.set_ylim(lims)
axC.set_xlabel("Published S16 B9991003_rc3_Angiogenesis (Original S8, 26g, z-score)", fontsize=9.0, color="#1E293B")
axC.set_ylabel("Legacy v0.2.2 ssGSEA (S2 list, 26g, z-score)", fontsize=9.0, color="#1E293B")
axC.spines["top"].set_visible(False)
axC.spines["right"].set_visible(False)
axC.grid(True, linestyle="--", alpha=0.25, color="#94A3B8")
axC.set_axisbelow(True)
axC.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8.1)

# ==============================================================================
# PANEL D: Continuous PFS Treatment-by-Score Interaction Forest Plot (V04 fixed)
# ==============================================================================
axD.set_title("Continuous PFS Treatment-by-Score Interaction\n(Interaction HR per 1 SD; Combination vs Sunitinib)",
              fontsize=11.5, fontweight="bold", pad=12, color="#0F172A")

spec_rows = [
    ("IMmotion_Teff",  "IMmotion150", "source_logmean", "IM150 (Src) · Source approx", "source_approx"),
    ("IMmotion_Teff",  "IMmotion150", "legacy_ssgsea",  "IM150 (Src) · Legacy ssGSEA", "legacy"),
    ("IMmotion_Teff",  "JAVELIN101",  "source_logmean", "JAV101 (Ext*) · Source approx", "ext_primary"),
    ("IMmotion_Teff",  "JAVELIN101",  "legacy_ssgsea",  "JAV101 (Ext) · Legacy ssGSEA", "legacy"),
    ("SEP", None, None, None, None),
    ("IMmotion_Angio", "IMmotion150", "source_logmean", "IM150 (Src) · Source approx", "source_approx"),
    ("IMmotion_Angio", "IMmotion150", "legacy_ssgsea",  "IM150 (Src) · Legacy ssGSEA", "legacy"),
    ("IMmotion_Angio", "JAVELIN101",  "source_logmean", "JAV101 (Ext*) · Source approx", "ext_primary"),
    ("IMmotion_Angio", "JAVELIN101",  "legacy_ssgsea",  "JAV101 (Ext) · Legacy ssGSEA", "legacy"),
    ("SEP", None, None, None, None),
    ("JAVELIN_Angio",  "JAVELIN101",  "S16_rc3_zmean",  "JAV101 (Src) · Published S16", "source_exact"),
    ("JAVELIN_Angio",  "JAVELIN101",  "orig_S8_ssgsea", "JAV101 (Src) · Erratum S8 ssGSEA", "erratum"),
    ("JAVELIN_Angio",  "JAVELIN101",  "legacy_ssgsea",  "JAV101 (Src) · Legacy S2 ssGSEA", "legacy"),
    ("JAVELIN_Angio",  "IMmotion150", "source_zmean",   "IM150 (Ext*†) · S8 z-mean", "ext_primary"),
    ("JAVELIN_Angio",  "IMmotion150", "orig_S8_ssgsea", "IM150 (Ext†) · Erratum S8 ssGSEA", "erratum"),
    ("JAVELIN_Angio",  "IMmotion150", "legacy_ssgsea",  "IM150 (Ext) · Legacy S2 ssGSEA", "legacy"),
]

styles = {
    "source_exact":  dict(color="#1E3A8A", marker="s", mfc="#1E3A8A", ms=6.8, lw=1.8),
    "source_approx": dict(color="#2563EB", marker="o", mfc="#2563EB", ms=6.4, lw=1.6),
    "ext_primary":   dict(color="#DC2626", marker="D", mfc="#DC2626", ms=6.8, lw=1.9),
    "erratum":       dict(color="#0D9488", marker="^", mfc="#0D9488", ms=6.3, lw=1.5),
    "legacy":        dict(color="#64748B", marker="o", mfc="white",   ms=5.8, lw=1.3),
}

cur_y = 0.0
plot_items = []
group_headers = []
seen_sigs = set()
for sig, tr, meth, lbl, sk in spec_rows:
    if sig == "SEP":
        cur_y -= 0.55
        continue
    if sig not in seen_sigs:
        seen_sigs.add(sig)
        group_headers.append((cur_y, sig))
        cur_y -= 0.78
    row = inter[(inter["signature_id"] == sig) & (inter["trial"] == tr) & (inter["scoring_method"] == meth)].iloc[0]
    plot_items.append((cur_y, lbl, sk, row))
    cur_y -= 0.82

axD.axvline(1.0, linestyle="--", color="#334155", linewidth=1.0, zorder=1)

top_y = 0.85
axD.text(1.0, top_y, "Interaction HR (log scale)", ha="center", va="bottom", fontsize=8.3, fontweight="bold", color="#334155")
axD.text(2.45, top_y, "HR (95% CI)", ha="left", va="bottom", fontsize=8.3, fontweight="bold", color="#0F172A")
axD.text(5.15, top_y, "P (Wald)", ha="left", va="bottom", fontsize=8.3, fontweight="bold", color="#0F172A")
axD.text(7.70, top_y, "Ext q (m=3)", ha="left", va="bottom", fontsize=8.3, fontweight="bold", color="#DC2626")
axD.axhline(top_y - 0.20, color="#CBD5E1", linewidth=0.9)

for gy, gname in group_headers:
    pretty_g = {"IMmotion_Teff": "IMmotion_Teff (5 genes; IM150 → JAV101)",
                "IMmotion_Angio": "IMmotion_Angio (6 genes; IM150 → JAV101)",
                "JAVELIN_Angio": "JAVELIN_Angio (26 genes; JAV101 → IM150)"}[gname]
    axD.axhspan(gy - 0.34, gy + 0.34, facecolor="#F1F5F9", edgecolor="none", zorder=0)
    axD.text(0.31, gy, pretty_g, ha="left", va="center", fontsize=8.5, fontweight="bold", color="#0F172A")

yticks_d = []
ylabels_d = []
for yc, lbl, sk, row in plot_items:
    st = styles[sk]
    hr, lo, hi, pv = float(row["HR_int"]), float(row["CI_lo"]), float(row["CI_hi"]), float(row["p_wald"])
    qv = row["q_ext_m3"]
    axD.plot([lo, hi], [yc, yc], color=st["color"], linewidth=st["lw"], zorder=3)
    axD.plot(hr, yc, marker=st["marker"], color=st["color"], markerfacecolor=st["mfc"],
             markersize=st["ms"], markeredgewidth=1.2, zorder=4)
    yticks_d.append(yc)
    ylabels_d.append(lbl)

    hr_txt = f"{hr:.2f} ({lo:.2f}–{hi:.2f})"
    p_txt = f"{pv:.4f}" if pv >= 0.001 else f"{pv:.2e}"
    q_txt = (f"{float(qv):.4f}" if pd.notna(qv) else "—")
    fw = "bold" if sk in ("ext_primary", "source_exact") else "normal"
    tcol = "#991B1B" if sk == "ext_primary" else ("#1E3A8A" if sk == "source_exact" else "#334155")
    axD.text(2.45, yc, hr_txt, ha="left", va="center", fontsize=7.9, fontweight=fw, color=tcol)
    axD.text(5.15, yc, p_txt,  ha="left", va="center", fontsize=7.9, fontweight=fw, color=tcol)
    axD.text(7.70, yc, q_txt,  ha="left", va="center", fontsize=7.9, fontweight=fw, color="#DC2626" if pd.notna(qv) else "#94A3B8")

axD.set_xscale("log")
axD.set_xlim(0.30, 12.2)
axD.set_xticks([0.35, 0.5, 0.7, 1.0, 1.4, 2.0])
axD.set_xticklabels(["0.35", "0.5", "0.7", "1.0", "1.4", "2.0"], fontsize=8.5)
axD.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
axD.set_yticks(yticks_d)
axD.set_yticklabels(ylabels_d, fontsize=8.0, color="#1E293B")
axD.set_ylim(cur_y + 0.25, top_y + 0.55)
axD.set_xlabel("← Relative Combo-vs-Sun HR decreases   |   Relative Combo-vs-Sun HR increases →",
               fontsize=8.2, color="#334155", labelpad=5)
axD.spines["top"].set_visible(False)
axD.spines["right"].set_visible(False)
axD.grid(axis="x", which="major", linestyle=":", alpha=0.35, color="#94A3B8")
axD.set_axisbelow(True)

leg_handles = [
    plt.Line2D([0], [0], marker="s", color="#1E3A8A", markerfacecolor="#1E3A8A", markersize=6.2, lw=1.6, label="Published exact (Source)"),
    plt.Line2D([0], [0], marker="o", color="#2563EB", markerfacecolor="#2563EB", markersize=6.0, lw=1.5, label="Source approx (Source)"),
    plt.Line2D([0], [0], marker="D", color="#DC2626", markerfacecolor="#DC2626", markersize=6.2, lw=1.7, label="Primary External* (BH m=3; approx)"),
    plt.Line2D([0], [0], marker="^", color="#0D9488", markerfacecolor="#0D9488", markersize=6.0, lw=1.4, label="Erratum S8 ssGSEA"),
    plt.Line2D([0], [0], marker="o", color="#64748B", markerfacecolor="white",   markersize=5.6, lw=1.3, label="Legacy v0.2.2 ssGSEA"),
]
axD.legend(handles=leg_handles, loc="upper center", bbox_to_anchor=(0.45, -0.100),
           ncol=3, frameon=False, fontsize=7.7, columnspacing=1.0, handletextpad=0.4)
axD.text(0.45, -0.188, "† PH interaction diagnostic P < 0.05 (IM150 JAVELIN_Angio: S8 z-mean P = 0.038; S8 ssGSEA P = 0.042).",
         transform=axD.transAxes, ha="center", va="top", fontsize=7.4, style="italic", color="#475569")

# Aligned panel labels A / B / C / D
posA = axA.get_position()
posB = axB.get_position()
posC = axC.get_position()
posD = axD.get_position()

x_col1 = min(posA.x0, posC.x0) - 0.036
x_col2 = min(posB.x0, posD.x0) - 0.105
y_row1 = max(posA.y1, posB.y1) + 0.026
y_row2 = max(posC.y1, posD.y1) + 0.026

for letter, xp, yp in [("A", x_col1, y_row1), ("B", x_col2, y_row1), ("C", x_col1, y_row2), ("D", x_col2, y_row2)]:
    fig.text(xp, yp, letter, fontsize=15, fontweight="bold", ha="left", va="bottom", color="#0F172A")

out_stem = RES_DIR / "Figure_signature_replication_v2_Gemini-Antigravity"
fig.savefig(f"{out_stem}.svg", format="svg", bbox_inches="tight", pad_inches=0.14)
fig.savefig(f"{out_stem}.pdf", format="pdf", bbox_inches="tight", pad_inches=0.14)
fig.savefig(f"{out_stem}.png", format="png", dpi=300, bbox_inches="tight", pad_inches=0.14)
print("Saved v2 figure files:", f"{out_stem}.svg/.pdf/.png")

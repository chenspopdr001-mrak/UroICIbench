# UroICIbench Three-Signature Cross-Trial Replication (`run_v2_Gemini-Antigravity`)

## Overview & Revision History

This directory is the **v2 revision** addressing all six Codex verification findings (`V01`–`V06` in `协作主文档.md` v5; `run_v1_Gemini-Antigravity/` is preserved unchanged as an audit archive). Executed under the frozen Codex-approved plan (`plan_sha256: 7dc5bf3e986c4bc0901654e6545f476873eddcdef52356cb069333e0d701397b`, approved at `2026-12-07T08:06:41Z`, `revision=2`).

### Pre-Specification & Locking Note (V01)
- Analysis rules, cohort definitions, scoring formulas, and the `m=3` external BH family were frozen in `协作主文档.md` (`revision=2`, `2026-12-07T08:06:41Z`) prior to executing `run_v1` (`08:25Z`) and `run_v2` (`09:09Z`).
- No separate pre-execution cohort/score lock artifact was exported prior to `run_v1`; all output TSV files in this directory carry post-execution timestamps and are NOT represented as pre-analysis lock files.

### Data Governance & Local-Only Derived File Disclosure (V04)
- Raw and harmonized patient-level expression/clinical datasets remain exclusively on the authorized compute server (`biotree:~/UroICIbench/data/{raw,harmonized}/`).
- **`panel_c_jav_angio_anon_z.tsv`** is a **local patient-level derived plotting file** (one shuffled row per JAVELIN Renal 101 participant with standardized z-scores and treatment arm, no direct patient IDs) retained here solely for local plotting and Codex verification. **It must NOT be included in public supplementary archives**; public supplementary releases should include aggregate summary tables only, per the frozen plan.

## Required Inputs (on `biotree`)

All input paths and SHA-256 hashes are recorded in `sources.tsv`, including the required Phase 3 legacy score cache:
- `~/UroICIbench/data/raw/javelin101_motzer2020/41591_2020_1044_MOESM3_ESM.xlsx` (`673c5fd66813e3267b3a514074ac22d090a258b1094b45119d592405d5f663ed`)
- `~/UroICIbench/data/raw/rcc_iatlas_immotion150_2018/{data_mrna_seq_tpm,data_clinical_patient,data_clinical_sample}.txt`
- `~/UroICIbench/data/raw/blca_iatlas_imvigor210_2017/data_clinical_patient.txt` (`293b80f4d0e8fe5ceeb32098ea8f6542aa26fbb2b6171f7aefecc8bbd0f3c14a`)
- `~/UroICIbench/data/raw/blca_iatlas_imvigor210_2017/data_clinical_sample.txt` (`e21ff3efb00ecf583a90a804551cf0122aff0dc5819d9d8f6af6c2d9af064eb1`)
- `~/UroICIbench/data/harmonized/{IMmotion150,JAVELIN101,CheckMate025,IMvigor210}.rds`
- `~/UroICIbench/data/signatures/signature_bundle.rds` (`29f662cfb6a46dc22ab816060cde210af0f84577be69fb7951172887d74d24ed`)
- `~/UroICIbench/results/phase3/all_cohort_signature_scores.rds` (`78341561cabc83a963c74eddaecd25fd3cc81906998e888f78ab93e8c2eecb27`)

## One-Command Reproduction

On `biotree`:
```bash
set -o pipefail
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 \
  /usr/local/bin/Rscript ~/UroICIbench/signature_replication_v1/run_v2/code/03_run_full_replication_v2.R \
  2>&1 | tee ~/UroICIbench/signature_replication_v1/run_v2/logs/run.log && \
~/miniforge3/envs/ccrcc_pathomics/bin/python \
  ~/UroICIbench/signature_replication_v1/run_v2/code/05_plot_figure_v2.py
```

Local strict automated assertion suite (exits non-zero on any failure):
```powershell
C:\Users\Qiang\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe `
  D:\soft\gemini_file\UroICIbench_web\signature_replication_v1\run_v2_Gemini-Antigravity\code\04_verify_regression_and_summarize_v2.py
```

## Deliverables

| File | Description |
|---|---|
| `sources.tsv`, `s11_s13_s16_audit.tsv` | Input paths, SHA-256 hashes (including phase3 cache), direct `S13` vs `JAVELIN101.rds` & `S16` scientific-notation diffs (`1.27e-14`–`2.31e-14`), and field-by-field `S11` audit (`N=726`) |
| `signature_genes.tsv`, `cohort_flow.tsv` | Gene-by-gene audit (`5/5`, `6/6`, `8/26`) and patient/event/censoring flow (including explicit data-cutoff notes & 720 vs 726 denominators) |
| `source_reproduction.tsv` | Separate-estimand anchor audit with exact Motzer et al. Fig. 2c 95% CIs (`0.420-0.741`; `0.711-1.340`) and method-specific notes |
| `score_agreement.tsv`, `interactions.tsv` | Patient-level concordance/decomposition and 22 unified interaction rows with `coxph_warning` & `converged_no_warning` |
| `S4A_legacy_repro_255.tsv`, `S4A_erratum_candidate_255.tsv`, `S4A_JAVELIN_Angio_5contrasts_diff.tsv` | Full 255-row regression reproduction and erratum candidate |
| `erratum_S3_S5D_audit.tsv` | Empirical erratum audit of `S3` (153 exact-size random controls + global BH) and `S5D` (4-method rank correlations for PFS & OS) |
| `Figure_signature_replication_v2_Gemini-Antigravity.{svg,pdf,png}` | Revised 4-panel figure (exact relative-HR axis label, explicit PH diagnostic footnote, visual QC passed) |
| `manuscript_delta.md`, `run.log`, `sessionInfo.txt` | Revised v2.6 Methods/Results/Discussion/Figure 7 legend with strict single-factor attribution (V05) and full S1–S6C erratum boundary audit (V06) |

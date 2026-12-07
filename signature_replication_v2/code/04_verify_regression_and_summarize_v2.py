#!/usr/bin/env python3
"""
04_verify_regression_and_summarize_v2.py
Strict automated regression & integrity assertions (Codex V02):
- Physical line counts (256 lines = 1 header + 255 data rows)
- Unique composite keys (no silent dict overwrite)
- Exact key-set match against UroICIbench_0.2.2.tar.gz S4A.csv
- Exact n and events match across all 255 rows
- Numerical tolerance <= 1e-5 on beta, se, HR, lo, hi, p, q_global, q_contrast (legacy)
- Independent BH recomputation <= 1e-12 on both legacy and erratum 255-row tables
- Exact invariance (<= 1e-15) for the 250 non-JAVELIN_Angio rows' beta/HR/p
- Explicit check of interactions.tsv (22 rows, BH m=3, converged_no_warning)
Exits with code 0 ONLY if all assertions pass.
"""
import csv
import io
import math
import pathlib
import sys
import tarfile

TOL_REPRO = 1e-5
TOL_BH = 1e-12
TOL_INVAR = 1e-15

tar_path = pathlib.Path(r"D:\soft\gemini_file\UroICIbench_web\submission_BIB_Codex_v2_6\01_Submission\Supplementary\UroICIbench_0.2.2.tar.gz")
base = pathlib.Path(r"D:\soft\gemini_file\UroICIbench_web\signature_replication_v1\run_v2_Gemini-Antigravity")


def bh_adjust(pvals):
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    q = [0.0] * m
    running = 1.0
    for rank_rev in range(m - 1, -1, -1):
        idx = order[rank_rev]
        val = pvals[idx] * m / (rank_rev + 1)
        running = min(running, val)
        q[idx] = min(1.0, running)
    return q


def load_255_strict(path, delimiter="\t"):
    raw_lines = path.read_text(encoding="utf-8-sig").splitlines()
    assert len(raw_lines) == 256, f"{path.name}: expected 256 physical lines, got {len(raw_lines)}"
    rows = list(csv.DictReader(io.StringIO("\n".join(raw_lines)), delimiter=delimiter))
    assert len(rows) == 255, f"{path.name}: expected 255 data rows, got {len(rows)}"
    out = {}
    for r in rows:
        key = (r["trial"], r["endpoint"], r["numerator"], r["reference"], r["signature"])
        assert key not in out, f"{path.name}: duplicate composite key {key}"
        out[key] = r
    assert len(out) == 255
    return out


with tarfile.open(tar_path) as t:
    ref_text = t.extractfile("UroICIbench/inst/extdata/S4A.csv").read().decode("utf-8-sig")
ref_lines = ref_text.splitlines()
assert len(ref_lines) == 256, f"Ref S4A.csv expected 256 lines, got {len(ref_lines)}"
s4a_ref = {}
for r in csv.DictReader(io.StringIO(ref_text)):
    k = (r["trial"], r["endpoint"], r["numerator"], r["reference"], r["signature"])
    assert k not in s4a_ref, f"Ref duplicate key {k}"
    s4a_ref[k] = r

s4a_rep = load_255_strict(base / "S4A_legacy_repro_255.tsv")
s4a_err = load_255_strict(base / "S4A_erratum_candidate_255.tsv")

assert set(s4a_rep.keys()) == set(s4a_ref.keys()), "Legacy repro key set mismatch vs S4A.csv"
assert set(s4a_err.keys()) == set(s4a_ref.keys()), "Erratum key set mismatch vs S4A.csv"

# 1. Exact n, events, and numerical tolerance checks on BOTH legacy and erratum 255 rows
max_errs = {}
for k, r_ref in s4a_ref.items():
    r_rep = s4a_rep[k]
    r_err = s4a_err[k]
    assert int(r_ref["n"]) == int(r_rep["n"]), f"Legacy n mismatch at {k}"
    assert int(r_ref["events"]) == int(r_rep["events"]), f"Legacy events mismatch at {k}"
    assert int(r_ref["n"]) == int(r_err["n"]), f"Erratum n mismatch at {k}"
    assert int(r_ref["events"]) == int(r_err["events"]), f"Erratum events mismatch at {k}"
for col in ("beta", "se", "HR", "lo", "hi", "p", "q_global", "q_contrast"):
    m_rel = 0.0
    for k, r_ref in s4a_ref.items():
        r_rep = s4a_rep[k]
        v_ref = float(r_ref[col])
        v_rep = float(r_rep[col])
        rel = abs(v_ref - v_rep) / max(abs(v_ref), 1e-12)
        m_rel = max(m_rel, rel)
    assert m_rel <= TOL_REPRO, f"Legacy repro {col} max rel error {m_rel:.3e} > {TOL_REPRO}"
    max_errs[col] = m_rel

# 2. Independent BH recomputation on BOTH legacy and erratum 255-row tables
for label, tbl in [("legacy_255", s4a_rep), ("erratum_255", s4a_err)]:
    keys = list(tbl.keys())
    pvals = [float(tbl[k]["p"]) for k in keys]
    q_glob_calc = bh_adjust(pvals)
    max_qg_diff = max(abs(q_glob_calc[i] - float(tbl[keys[i]]["q_global"])) for i in range(len(keys)))
    assert max_qg_diff <= TOL_BH, f"{label} q_global BH mismatch: {max_qg_diff:.3e}"

    by_c = {}
    for k in keys:
        c_key = (k[0], k[1], k[2], k[3])
        by_c.setdefault(c_key, []).append(k)
    max_qc_diff = 0.0
    for c_key, c_keys in by_c.items():
        assert len(c_keys) == 51, f"{label} contrast {c_key} has {len(c_keys)} != 51 rows"
        qc_calc = bh_adjust([float(tbl[k]["p"]) for k in c_keys])
        for i, k in enumerate(c_keys):
            max_qc_diff = max(max_qc_diff, abs(qc_calc[i] - float(tbl[k]["q_contrast"])))
    assert max_qc_diff <= TOL_BH, f"{label} q_contrast BH mismatch: {max_qc_diff:.3e}"
    print(f"[PASS] {label}: 256 lines, 255 unique keys, BH max_diff q_global={max_qg_diff:.3e}, q_contrast={max_qc_diff:.3e}")

# 3. Exact invariance of the 250 non-JAVELIN_Angio rows
other_keys = [k for k in s4a_ref if k[4] != "JAVELIN_Angio"]
assert len(other_keys) == 250
for col in ("beta", "HR", "p"):
    d_max = max(abs(float(s4a_rep[k][col]) - float(s4a_err[k][col])) for k in other_keys)
    assert d_max <= TOL_INVAR, f"Non-JAVELIN_Angio {col} changed: {d_max:.3e}"
print("[PASS] 250 non-JAVELIN_Angio rows invariant (max_abs_diff <= 1e-15 on beta, HR, p)")

# 4. Interactions table check (22 rows, BH m=3, converged_no_warning)
inter_rows = list(csv.DictReader(open(base / "interactions.tsv", encoding="utf-8"), delimiter="\t"))
assert len(inter_rows) == 22, f"Expected 22 interaction rows, got {len(inter_rows)}"
ext_rows = [r for r in inter_rows if r["is_primary_external"] == "TRUE"]
assert len(ext_rows) == 3, f"Expected 3 primary external rows, got {len(ext_rows)}"
q3_calc = bh_adjust([float(r["p_wald"]) for r in ext_rows])
for i, r in enumerate(ext_rows):
    assert abs(q3_calc[i] - float(r["q_ext_m3"])) <= TOL_BH
for r in inter_rows:
    assert r["converged_no_warning"] == "TRUE" and r["coxph_warning"] == "none", f"Warning/non-convergence in {r}"
print("[PASS] interactions.tsv: 22 rows, 3 primary external BH verified, 22/22 converged with zero coxph warnings")

print("Legacy 255-row max relative errors vs S4A.csv:", ", ".join(f"{k}={v:.3e}" for k, v in max_errs.items()))
print(f"Erratum 255-row summary: min_q_global={min(float(r['q_global']) for r in s4a_err.values()):.6f}, "
      f"q<0.05={sum(float(r['q_global']) < 0.05 for r in s4a_err.values())}/255, "
      f"p<0.05={sum(float(r['p']) < 0.05 for r in s4a_err.values())}")
sys.exit(0)

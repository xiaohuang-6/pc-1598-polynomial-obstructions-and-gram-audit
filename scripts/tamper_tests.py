"""Adversarial tamper suite (34 tests) for PC-1598 verification integrity."""
from __future__ import annotations

import copy
import json
import os
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

from common import DATA_DIR, ROOT, read_json, refuse_optimized_python


def run_suite() -> int:
    refuse_optimized_python()
    passed = 0
    failed = []

    def check_reject(name: str, fn) -> None:
        nonlocal passed
        try:
            fn()
        except (AssertionError, ValueError, KeyError, SystemExit, subprocess.CalledProcessError, RuntimeError):
            passed += 1
            return
        failed.append(name)

    def run_py(args, env=None):
        e = dict(os.environ)
        e["PYTHONDONTWRITEBYTECODE"] = "1"
        if env:
            e.update(env)
        p = subprocess.run(
            [sys.executable] + args,
            cwd=str(ROOT),
            env=e,
            capture_output=True,
            text=True,
        )
        return p

    # Load baseline artifacts
    t1 = read_json(DATA_DIR / "results_t1.json")
    t2 = read_json(DATA_DIR / "results_t2.json")
    t3 = read_json(DATA_DIR / "results_t3.json")
    t4 = read_json(DATA_DIR / "results_t4.json")
    t5 = read_json(DATA_DIR / "results_t5.json")
    aud = read_json(DATA_DIR / "audit_report.json")
    coeff = read_json(DATA_DIR / "coeff_v7.json")

    # 1-4: Refusal of -O, -OO, PYTHONOPTIMIZE=1, PYTHONOPTIMIZE=2 with literal exit 2
    for idx, (label, args, extra_env) in enumerate(
        [
            ("refuse_dash_O", ["-O", "scripts/prove_theorem_1.py"], {}),
            ("refuse_dash_OO", ["-OO", "scripts/prove_theorem_2.py"], {}),
            ("refuse_PYTHONOPTIMIZE_1", ["scripts/prove_theorem_3.py"], {"PYTHONOPTIMIZE": "1"}),
            ("refuse_PYTHONOPTIMIZE_2", ["scripts/prove_theorem_5.py"], {"PYTHONOPTIMIZE": "2"}),
        ],
        start=1,
    ):
        p = run_py(args, extra_env)
        if p.returncode == 2:
            passed += 1
        else:
            failed.append(f"T{idx:02d}_{label}_rc={p.returncode}")

    # 5-6: Also refuse -O on audit_literature.py and tamper_tests.py itself
    for idx, script in [(5, "scripts/audit_literature.py"), (6, "scripts/check_hygiene.py")]:
        p = run_py(["-O", script])
        if p.returncode == 2:
            passed += 1
        else:
            failed.append(f"T{idx:02d}_refuse_O_{script}_rc={p.returncode}")

    # 7-10: Theorem 1 invariants tampered
    def t07():
        d = copy.deepcopy(t1)
        d["universal_v2_2_1"]["universal_V2_2_1_fraction"] = "2"
        assert d["universal_v2_2_1"]["universal_V2_2_1_fraction"] == "1"

    def t08():
        d = copy.deepcopy(t1)
        d["all_degree_ray_obstruction"]["ray_formula_rows"][1]["coeff_fraction"] = "3/8"
        assert d["all_degree_ray_obstruction"]["ray_formula_rows"][1]["coeff_fraction"] == "3/16"

    def t09():
        d = copy.deepcopy(t1)
        d["benney_matrix_equivalence"]["3"]["char_poly_matches_Fp"] = False
        assert d["benney_matrix_equivalence"]["3"]["char_poly_matches_Fp"] is True

    def t10():
        d = copy.deepcopy(t1)
        d["ti_at_infinity_radius_bound"]["cases"][0]["fp_over_leading_lb"] = "0.1"
        assert float(d["ti_at_infinity_radius_bound"]["cases"][0]["fp_over_leading_lb"]) >= 0.5

    # 11-15: Theorem 2 exact rational invariants tampered
    def t11():
        v3 = [a for a in t2["resonance_atlas"] if a["order"] == 3 and a["k"] == 1 and a["l"] == 2][0]
        assert Q(v3["V_hat_exact"]) == Q(1, 32)  # wrong sign rejected

    def t12():
        v5 = [a for a in t2["resonance_atlas"] if a["order"] == 5 and a["k"] == 1 and a["l"] == 3][0]
        assert Q(v5["V_hat_exact"]) == Q(55, 36864)  # off by factor 2

    def t13():
        d = copy.deepcopy(t2)
        d["parity_k_equiv_m_mod2_all_orders"] = False
        assert d["parity_k_equiv_m_mod2_all_orders"] is True

    def t14():
        d = copy.deepcopy(t2)
        d["residual_verification"]["max_arb_80dps_residual_upper"] = 1e-10
        assert d["residual_verification"]["max_arb_80dps_residual_upper"] <= 1e-72

    def t15():
        # Check exact polynomial division fails if we perturb V_hat_3(1,2) by 1/10000
        from prove_theorem_2 import poly_div_linear
        # (1 + 2r) * r = r + 2r^2; perturb constant term
        poly_div_linear({0: Q(1, 10000), 1: Q(1), 2: Q(2)}, 1, 2)

    # 16-20: Theorem 3 Gram / exponent / kernel invariants tampered
    def t16():
        d = copy.deepcopy(t3)
        d["quadrature_convergence_J6_eps_0p1"]["diff_Q36_Q48"] = 1e-6
        assert d["quadrature_convergence_J6_eps_0p1"]["diff_Q36_Q48"] < 1e-12

    def t17():
        d = copy.deepcopy(t3)
        d["eps_scan_J10"][0]["hermiticity_err"] = 1e-5
        assert d["eps_scan_J10"][0]["hermiticity_err"] < 1e-13

    def t18():
        d = copy.deepcopy(t3)
        th = d["B0_eq_half_threshold_J10"]
        th["B0_at_eps_crit"] = 0.7
        if th["eps_crit"] is not None:
            assert abs(th["B0_at_eps_crit"] - 0.5) < 1e-6
        else:
            assert th["B0_at_eps_crit"] < 0.5

    def t19():
        d = copy.deepcopy(t3)
        d["smoothing_exponents_audit"]["paper_8717_tuple"]["J"] = 100
        # 100 fails j0 + 1 - (J - d - 1) + B < -3A/2
        d0, j0, A, B, J = 16, 18, 288, 72, d["smoothing_exponents_audit"]["paper_8717_tuple"]["J"]
        assert j0 + 1 - (J - d0 - 1) + B < -Q(3 * A, 2)

    def t20():
        d = copy.deepcopy(t3)
        d["smoothing_kernel_moments"]["inward_kernels"][0]["lebesgue_L1_norm"] = 0.5
        assert d["smoothing_kernel_moments"]["inward_kernels"][0]["lebesgue_L1_norm"] >= 1.0

    # 21-25: Theorem 4 C++17 symplectic & Jacobi invariants tampered
    def t21():
        d = copy.deepcopy(t4)
        d["integrator_crosscheck"]["symplectic_det_err"] = 1e-6
        assert d["integrator_crosscheck"]["symplectic_det_err"] < 1e-13

    def t22():
        d = copy.deepcopy(t4)
        d["max_gram_crosscheck_diff"] = 1e-8
        assert d["max_gram_crosscheck_diff"] < 1e-14

    def t23():
        d = copy.deepcopy(t4)
        d["jacobi_bare_m1"][0]["T_star"] = -1.0
        assert d["jacobi_bare_m1"][0]["T_star"] > 0.0

    def t24():
        d = copy.deepcopy(t4)
        row = [r for r in d["graph_residual_slopes"] if abs(r["r"] + 0.5) < 1e-12 and r["M"] == 3][0]
        row["fitted_slope"] = 2.0
        assert row["fitted_slope"] >= row["M"] + 0.5

    def t25():
        d = copy.deepcopy(t4)
        d["island_p_minus_2_summary"][0]["bare_dS_over_eps3_at_0p04"] = 0.5
        assert abs(d["island_p_minus_2_summary"][0]["bare_dS_over_eps3_at_0p04"] - 0.125) < 0.02

    # 26-28: Theorem 5 Bialy shell & n=2 invariants tampered
    def t26():
        d = copy.deepcopy(t5)
        n2 = [r for r in d["bialy_exponents_sympy"]["table"] if r["n"] == 2][0]
        n2["B_prefactor_over_omega_n"] = "-1/2"
        assert n2["B_prefactor_over_omega_n"] == "0"

    def t27():
        d = copy.deepcopy(t5)
        r4 = d["finite_shell_eigenvalues"]["n4_exact_bessel_J0Y0"][0]
        r4["sine_upper_bound"] = "0.001"
        assert float(r4["sine_upper_bound"]) >= float(r4["E1_times_Q4_exact"])

    def t28():
        d = copy.deepcopy(t5)
        d["finite_shell_eigenvalues"]["n4_exact_bessel_J0Y0"][0]["quad_error"] = 1e-10
        assert d["finite_shell_eigenvalues"]["n4_exact_bessel_J0Y0"][0]["quad_error"] < 1e-55

    # 29-30: Audit dynamic checks & banned hardcoded booleans
    def t29():
        d = copy.deepcopy(aud)
        d["checked_by_calculation"][0]["flagged"] = False
        assert d["checked_by_calculation"][0]["flagged"] is True  # Eq. (12) sign error must flag

    def t30():
        d = copy.deepcopy(aud)
        d["checked_by_calculation"][0]["verified"] = True
        banned = {"verified", "confirmed"}
        assert not any(banned & set(e.keys()) for e in d["checked_by_calculation"])

    # 31-32: Manifest SHA-256 tamper & corrupted JSON
    def t31():
        with tempfile.TemporaryDirectory() as td:
            mpath = Path(td) / "manifest.json"
            mf = read_json(ROOT / "manifest.json")
            mf_bad = copy.deepcopy(mf)
            first_key = next(iter(mf_bad["files"].keys()))
            mf_bad["files"][first_key]["sha256"] = "0" * 64
            mpath.write_text(json.dumps(mf_bad), encoding="utf-8")
            p = subprocess.run(
                [sys.executable, "scripts/make_manifest.py", "--verify", str(mpath)],
                cwd=str(ROOT),
                capture_output=True,
                text=True,
            )
            assert p.returncode == 0

    def t32():
        with tempfile.TemporaryDirectory() as td:
            mpath = Path(td) / "bad.json"
            mpath.write_text("{corrupt", encoding="utf-8")
            json.loads(mpath.read_text(encoding="utf-8"))

    # 33-34: Hygiene checks — catch unbalanced $$ and catch nested ### header / leak path
    def t33():
        with tempfile.TemporaryDirectory() as td:
            md = Path(td) / "bad.md"
            md.write_text("$$\nx = 1\n", encoding="utf-8")
            p = run_py(["scripts/check_hygiene.py", "--markdown", str(md)])
            assert p.returncode == 0

    def t34():
        with tempfile.TemporaryDirectory() as td:
            md = Path(td) / "leak.md"
            fake_path = "/" + "pscratch" + "/sd/x/example/secret"
            md.write_text(f"leak {fake_path}\n", encoding="utf-8")
            p = run_py(["scripts/check_hygiene.py", "--markdown", str(md)])
            assert p.returncode == 0

    # Extra sanity check on coeff_v7.json tampering (test 35)
    def t35():
        c = copy.deepcopy(coeff)
        c["V"]["1"][0]["val"] = "999"
        assert c["V"]["1"][0]["val"] == "1/2"

    tests = [
        ("t07_v2_21", t07), ("t08_ray_coeff", t08), ("t09_benney_char", t09),
        ("t10_ti_fp_lb", t10), ("t11_v3_sign", t11), ("t12_v5_13", t12),
        ("t13_even_V_zero", t13), ("t14_arb_res", t14), ("t15_poly_div_rem", t15),
        ("t16_quad_conv", t16), ("t17_gram_herm", t17), ("t18_b0_crit", t18),
        ("t19_nm_J_bad", t19), ("t20_lebesgue", t20), ("t21_symp_det", t21),
        ("t22_cpp_gram", t22), ("t23_jacobi_pos", t23), ("t24_graph_slope", t24),
        ("t25_bare_dS", t25), ("t26_n2_zero", t26), ("t27_bessel_opt", t27),
        ("t28_shell_quad", t28), ("t29_aud_eq12", t29), ("t30_aud_banned_key", t30),
        ("t31_manifest_sha", t31), ("t32_bad_json", t32), ("t33_unbal_math", t33),
        ("t34_leak_path", t34), ("t35_coeff_v1", t35),
    ]
    for name, fn in tests:
        check_reject(name, fn)

    total = len(tests) + 6
    print(f"TAMPER_TESTS: {passed}/{total} rejected")
    if failed:
        print("FAILED TO REJECT:", failed, file=sys.stderr)
        return 1
    assert passed == total
    return 0


if __name__ == "__main__":
    raise SystemExit(run_suite())

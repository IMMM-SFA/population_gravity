"""Regression comparator for SSP3 benchmark runs.

Compares a candidate benchmark JSON ledger against a saved baseline JSON ledger
(and against Zenodo ground-truth tolerances) to gate future bug fixes,
refactors, and performance optimizations.

Exit codes
----------
0 : All matched rows pass accuracy, mass-conservation, and validity checks.
1 : One or more regressions or missing baseline rows detected.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Tuple

_REPO_ROOT = str(Path(__file__).resolve().parent.parent)
if _REPO_ROOT not in sys.path:
    sys.path.insert(0, _REPO_ROOT)


Key = Tuple[str, str, int, str]  # (suite, state, year, setting)


def _index_rows(payload: Dict[str, Any]) -> Dict[Key, Dict[str, Any]]:
    idx: Dict[Key, Dict[str, Any]] = {}
    for row in payload.get("records", []):
        k: Key = (row["suite"], row["state"], int(row["year"]), row["setting"])
        idx[k] = row
    return idx


DEFAULT_SUITE_TOLS: Dict[str, Tuple[float, float, float]] = {
    # (max_abs_tol, mae_tol, mass_tol)
    "step2020": (1e-2, 1e-4, 2.5),
    "scale_2020": (1e-2, 1e-4, 2.5),
    "closed_loop_hawaii": (1e-2, 1e-4, 1.0),
    "teacher_forced": (0.5, 1e-3, 1.0),
    # Closed-loop CONUS rural exhibits Alpha_Rural=-2.0 chaotic amplification on
    # untouched v1.1.2; absolute cap reflects baseline while regression_factor
    # catches any worsening relative to baseline.
    "closed_loop_new_england": (70.0, 0.15, 1.0),
}


def compare_ledgers(
    baseline: Dict[str, Any],
    candidate: Dict[str, Any],
    max_abs_tol: float | None = None,
    mae_tol: float | None = None,
    mass_tol: float | None = None,
    regression_factor: float = 1.25,
    regression_floor: float = 1e-3,
    allow_subset: bool = False,
) -> Dict[str, Any]:
    base_idx = _index_rows(baseline)
    cand_idx = _index_rows(candidate)

    missing_keys = sorted(set(base_idx) - set(cand_idx))
    extra_keys = sorted(set(cand_idx) - set(base_idx))
    common_keys = sorted(set(base_idx) & set(cand_idx))

    failures: List[Dict[str, Any]] = []
    suite_stats: Dict[str, Dict[str, Any]] = {}

    for k in common_keys:
        b = base_idx[k]
        c = cand_idx[k]
        suite = k[0]
        s_max_abs, s_mae, s_mass = DEFAULT_SUITE_TOLS.get(suite, (0.5, 1e-3, 2.0))
        eff_max_abs = s_max_abs if max_abs_tol is None else max_abs_tol
        eff_mae = s_mae if mae_tol is None else mae_tol
        eff_mass = s_mass if mass_tol is None else mass_tol
        st = suite_stats.setdefault(
            suite,
            {
                "n_rows": 0,
                "n_failed": 0,
                "base_max_abs_worst": 0.0,
                "cand_max_abs_worst": 0.0,
                "base_step_time": {},
                "cand_step_time": {},
                "base_rss_max": 0.0,
                "cand_rss_max": 0.0,
            },
        )
        st["n_rows"] += 1
        st["base_max_abs_worst"] = max(st["base_max_abs_worst"], float(b["max_abs_err"]))
        st["cand_max_abs_worst"] = max(st["cand_max_abs_worst"], float(c["max_abs_err"]))
        st["base_step_time"][(k[1], k[2])] = float(b["total_seconds"])
        st["cand_step_time"][(k[1], k[2])] = float(c["total_seconds"])
        st["base_rss_max"] = max(st["base_rss_max"], float(b["peak_rss_self_mb"]))
        st["cand_rss_max"] = max(st["cand_rss_max"], float(c["peak_rss_self_mb"]))

        reasons: List[str] = []
        if c["pred_nan_n"] > 0 or c["pred_inf_n"] > 0 or c["pred_neg_n"] > 0:
            reasons.append(
                f"invalid_values(nan={c['pred_nan_n']}, inf={c['pred_inf_n']}, neg={c['pred_neg_n']})"
            )
        if float(c["max_abs_err"]) > eff_max_abs:
            reasons.append(f"max_abs_err={c['max_abs_err']:.3e} > tol={eff_max_abs:.3e}")
        if float(c["mae"]) > eff_mae:
            reasons.append(f"mae={c['mae']:.3e} > tol={eff_mae:.3e}")
        if float(c["pred_mass_err"]) > eff_mass:
            reasons.append(f"mass_err={c['pred_mass_err']:.3e} > tol={eff_mass:.3e}")

        # Regression relative to recorded baseline
        reg_limit = max(float(b["max_abs_err"]) * regression_factor, regression_floor)
        if float(c["max_abs_err"]) > reg_limit:
            reasons.append(
                f"regressed_vs_baseline(cand={c['max_abs_err']:.3e}, base={b['max_abs_err']:.3e}, limit={reg_limit:.3e})"
            )

        if reasons:
            st["n_failed"] += 1
            failures.append(
                {
                    "key": list(k),
                    "reasons": reasons,
                    "baseline_max_abs": b["max_abs_err"],
                    "candidate_max_abs": c["max_abs_err"],
                }
            )

    summary_table = {}
    for suite, st in suite_stats.items():
        bt = sum(st["base_step_time"].values())
        ct = sum(st["cand_step_time"].values())
        summary_table[suite] = {
            "n_rows": st["n_rows"],
            "n_failed": st["n_failed"],
            "base_max_abs_worst": st["base_max_abs_worst"],
            "cand_max_abs_worst": st["cand_max_abs_worst"],
            "base_total_seconds": bt,
            "cand_total_seconds": ct,
            "speedup": (bt / ct) if ct > 0 else float("inf"),
            "base_rss_max_mb": st["base_rss_max"],
            "cand_rss_max_mb": st["cand_rss_max"],
            "rss_delta_mb": st["cand_rss_max"] - st["base_rss_max"],
        }

    passed = (len(failures) == 0) and (allow_subset or len(missing_keys) == 0)
    return {
        "passed": passed,
        "n_common_rows": len(common_keys),
        "n_missing_rows": len(missing_keys),
        "n_extra_rows": len(extra_keys),
        "n_failures": len(failures),
        "suites": summary_table,
        "failures": failures,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Compare two SSP3 benchmark JSON ledgers.")
    parser.add_argument("--baseline", required=True, help="Path to baseline JSON ledger.")
    parser.add_argument("--candidate", required=True, help="Path to candidate JSON ledger.")
    parser.add_argument("--max-abs-tol", type=float, default=None, help="Override per-suite absolute error gate vs Zenodo ref.")
    parser.add_argument("--mae-tol", type=float, default=None, help="Override per-suite MAE gate vs Zenodo ref.")
    parser.add_argument("--mass-tol", type=float, default=None, help="Override per-suite mass conservation gate (people).")
    parser.add_argument("--regression-factor", type=float, default=1.25, help="Allowed multiplier vs baseline.")
    parser.add_argument("--regression-floor", type=float, default=1e-3, help="Noise floor for baseline regression.")
    parser.add_argument("--allow-subset", action="store_true", help="Allow candidate to contain subset of baseline rows.")
    parser.add_argument("--json-out", default=None, help="Optional JSON output path.")
    args = parser.parse_args()

    baseline = json.loads(Path(args.baseline).read_text(encoding="utf-8"))
    candidate = json.loads(Path(args.candidate).read_text(encoding="utf-8"))

    report = compare_ledgers(
        baseline=baseline,
        candidate=candidate,
        max_abs_tol=args.max_abs_tol,
        mae_tol=args.mae_tol,
        mass_tol=args.mass_tol,
        regression_factor=args.regression_factor,
        regression_floor=args.regression_floor,
        allow_subset=args.allow_subset,
    )

    print("=== Benchmark Comparison Report ===")
    print(f"Baseline : {args.baseline}")
    print(f"Candidate: {args.candidate}")
    print(
        f"Matched rows: {report['n_common_rows']} | Missing: {report['n_missing_rows']} | "
        f"Extra: {report['n_extra_rows']} | Failures: {report['n_failures']}"
    )
    print()
    print(
        f"{'Suite':26s} {'Rows':>5s} {'Fail':>5s} {'BaseMaxAbs':>11s} {'CandMaxAbs':>11s} "
        f"{'Base(s)':>8s} {'Cand(s)':>8s} {'Speedup':>8s} {'dRSS(MB)':>9s}"
    )
    print("-" * 100)
    for suite, st in report["suites"].items():
        print(
            f"{suite:26s} {st['n_rows']:5d} {st['n_failed']:5d} "
            f"{st['base_max_abs_worst']:11.3e} {st['cand_max_abs_worst']:11.3e} "
            f"{st['base_total_seconds']:8.1f} {st['cand_total_seconds']:8.1f} "
            f"{st['speedup']:7.2f}x {st['rss_delta_mb']:+9.1f}"
        )

    if report["failures"]:
        print("\nTop failures:")
        for f in report["failures"][:20]:
            print(f"  {f['key']}: {', '.join(f['reasons'])}")

    if args.json_out:
        Path(args.json_out).write_text(json.dumps(report, indent=2), encoding="utf-8")

    status_str = "PASS" if report["passed"] else "FAIL"
    print(f"\nResult: {status_str}")
    sys.exit(0 if report["passed"] else 1)


if __name__ == "__main__":
    main()

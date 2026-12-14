"""Command-line interface for ldbound (2-SNP check and KxK Frechet-PSD matrix projection)."""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path
import numpy as np
from .core import PairInput, evaluate_pair
from .matrix import frechet_psd_project


def _opt_float(val):
    if val is None or str(val).strip() in ("", "NA", "NaN", "nan", "None"):
        return None
    f = float(val)
    return None if math.isnan(f) else f


def cmd_check(args: argparse.Namespace) -> None:
    in_path = Path(args.input)
    out_path = Path(args.output)
    with in_path.open("r", newline="", encoding="utf-8") as fin:
        reader = csv.DictReader(fin, delimiter="\t")
        rows_out = []
        for row in reader:
            inp = PairInput(
                beta1=float(row["beta1"]),
                se1=float(row["se1"]),
                eaf1=float(row["eaf1"]),
                beta2=float(row["beta2"]),
                se2=float(row["se2"]),
                eaf2=float(row["eaf2"]),
                r_ref=_opt_float(row.get("r_ref")),
                s_ref=_opt_float(row.get("s_ref")),
            )
            res = evaluate_pair(inp, alpha=args.alpha, n_tests=args.n_tests, s_ratio_tol=args.s_ratio_tol)
            out = dict(row)
            out.update({
                "r_min": f"{res.r_min:.6f}",
                "r_max": f"{res.r_max:.6f}",
                "s_raw": f"{res.s_raw:.6f}",
                "stable1": int(res.stable1),
                "sign1": res.sign1,
                "r_point1": "" if res.r_point1 is None else f"{res.r_point1:.6f}",
                "gate_status1": res.gate_status1,
                "stable2": int(res.stable2),
                "sign2": res.sign2,
                "r_point2": "" if res.r_point2 is None else f"{res.r_point2:.6f}",
                "gate_status2": res.gate_status2,
                "external_ld_status": "" if res.ref_oob is None else ("FAIL_OUT_OF_BOUNDS" if res.ref_oob else "IN_BOUNDS"),
                "ref_oob": "" if res.ref_oob is None else int(res.ref_oob),
                "ref_s_mismatch": "" if res.ref_s_mismatch is None else int(res.ref_s_mismatch),
            })
            rows_out.append(out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="", encoding="utf-8") as fout:
        writer = csv.DictWriter(fout, fieldnames=list(rows_out[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows_out)
    print(f"Processed {len(rows_out)} pairs -> {out_path}")


def cmd_project(args: argparse.Namespace) -> None:
    R_ref = np.loadtxt(args.ld_matrix)
    eaf = np.loadtxt(args.eaf)
    R_proj, res = frechet_psd_project(R_ref, eaf, eps=args.eps, max_iter=args.max_iter)
    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(out_path, R_proj, fmt="%.8f", delimiter="\t")
    print(
        f"Projected {res.n_variants}x{res.n_variants} LD matrix | "
        f"OOB pairs: {res.n_oob_pairs}/{res.n_pairs} ({100*res.oob_fraction:.1f}%) | "
        f"min_eig: {res.min_eig_raw:.4g} -> {res.min_eig_proj:.4g} | "
        f"final box residual: {res.final_max_box_violation:.3g} | "
        f"Frobenius shift: {res.proj_frobenius_shift:.4f} -> {out_path}"
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        prog="ldbound",
        description="OLS claim screening, frequency-based direction bounds and LD projection.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_chk = sub.add_parser("check", help="Evaluate a TSV of harmonized 2-SNP variant pairs.")
    p_chk.add_argument("-i", "--input", required=True, help="Input TSV with beta1,se1,eaf1,beta2,se2,eaf2[,r_ref,s_ref].")
    p_chk.add_argument("-o", "--output", required=True, help="Output TSV with bounds and gate classifications.")
    p_chk.add_argument("--alpha", type=float, default=0.05, help="Simultaneous Bonferroni-Wald alpha (default: 0.05).")
    p_chk.add_argument("--n-tests", type=int, default=2, help="Number of simultaneous marginal intervals (default: 2).")
    p_chk.add_argument("--s-ratio-tol", type=float, default=1.25, help="Allowed s_ref/s_raw fold deviation (default: 1.25).")
    p_chk.set_defaults(func=cmd_check)

    p_prj = sub.add_parser("project", help="Project a KxK external LD matrix onto Frechet(eaf) intersect PSD cone.")
    p_prj.add_argument("-r", "--ld-matrix", required=True, help="Whitespace/tab-delimited KxK external LD matrix.")
    p_prj.add_argument("-f", "--eaf", required=True, help="Single-column file of K discovery effect-allele frequencies.")
    p_prj.add_argument("-o", "--output", required=True, help="Output path for projected KxK LD matrix.")
    p_prj.add_argument("--eps", type=float, default=1e-4, help="Minimum eigenvalue floor (default: 1e-4).")
    p_prj.add_argument("--max-iter", type=int, default=200, help="Maximum Dykstra iterations (default: 200).")
    p_prj.set_defaults(func=cmd_project)

    from .decision import command
    screen = sub.add_parser("screen", help="Screen OLS claims without the study correlation.")
    screen.add_argument("-i", "--input", required=True, help="JSON array of fixed pairs")
    screen.add_argument("-o", "--output", help="Decision JSON (default stdout)")
    screen.set_defaults(func=command)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()

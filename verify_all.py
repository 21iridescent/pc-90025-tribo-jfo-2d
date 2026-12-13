"""One-command verification suite for PC-90025 (TRIBO-JFO-2D)."""
import argparse
import hashlib
import json
import math
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bounds

EXPECTED_SHA256 = {
    "lift.json": "a0e625f397e483e2b53af924ced30042d786ed41308ef3ea43b8d896c7f797a8",
    "friction.json": "a787dbf7c4ed396a6b7c7e9a3bee500fae62df554dd890b8fca763b9e7737d4b",
    "multipliers.json": "9b7a965cd52c77911385e1e56b91b4027d6d8c011ea7c27632222efaf8fa60d3",
}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def audit_szego_and_schema(name: str) -> None:
    sub = json.loads((HERE / name).read_text())
    assert sub["schema_version"] == "tribo-jfo-v1"
    assert sub["K"] == 6 and len(sub["modes"]) == 35
    xs = np.linspace(0.0, 1.0, 513)
    ys = np.linspace(0.0, 1.0, 257)
    h = np.zeros((len(xs), len(ys)))
    hx = np.zeros_like(h)
    seen = set()
    for item in sub["modes"]:
        m, n, c = item["m"], item["n"], item["c"]
        assert m >= 0 and n >= 0 and m * m + n * n <= 36 and (m, n) not in seen
        seen.add((m, n))
        h += c * np.outer(np.cos(2.0 * math.pi * m * xs), np.cos(2.0 * math.pi * n * ys))
        hx += -c * 2.0 * math.pi * m * np.outer(np.sin(2.0 * math.pi * m * xs), np.cos(2.0 * math.pi * n * ys))
    assert h.min() >= 1.0 and h.max() <= 2.5
    rhs = 12.0 * math.pi * np.sqrt(np.maximum(0.0, (h - 1.0) * (2.5 - h)))
    ratio = float(np.max(np.abs(hx) / np.maximum(rhs, 1e-12)))
    assert ratio <= 1.0, f"Szego bound exceeded: {ratio}"
    print(f"[PASS] {name}: 35 modes valid, h in [{h.min():.6f}, {h.max():.6f}], max(|h_x|/Szego) = {ratio:.6f} <= 1")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bench", type=Path, default=None,
                        help="Optional path to pinned xallace/physics-commons-tribo-jfo-2d checkout")
    args = parser.parse_args()

    print("=== Step 1: Artifact SHA-256 checks ===")
    for fname, expected in EXPECTED_SHA256.items():
        actual = sha256(HERE / fname)
        assert actual == expected, f"SHA-256 mismatch on {fname}: {actual} != {expected}"
        print(f"[PASS] {fname}: {actual}")

    print("\n=== Step 2: Independent schema, thickness & Szego audit ===")
    audit_szego_and_schema("lift.json")
    audit_szego_and_schema("friction.json")

    print("\n=== Step 3: Exact-rational Part (b) continuum bounds + negative control ===")
    table = json.loads((HERE / "multipliers.json").read_text())
    load_ub = bounds.bound(table["load"], 0)
    fric_cert = bounds.bound(table["friction"], Q(183, 500))
    neg_ctrl = bounds.bound(table["friction"], Q(184, 500))
    assert load_ub == Q(78715761401849028759, 50000000000000000000)
    assert load_ub < Q(1574316, 10**6)
    assert fric_cert == Q(-19820660762454831, 25000000000000000000)
    assert fric_cert < 0
    assert neg_ctrl > 0, f"Negative control mu=0.368 unexpectedly passed: {neg_ctrl}"
    print(f"[PASS] Exact Load UB: W_net <= {load_ub} = {float(load_ub):.12f} < 1.574316")
    print(f"[PASS] Exact Friction Cert: W_net - (500/183) F <= {fric_cert} < 0  =>  mu_eff > 183/500 = 0.366")
    print(f"[PASS] Negative control (mu = 184/500 = 0.368): {float(neg_ctrl):+.8f} > 0 (correctly rejected)")

    if args.bench is not None:
        print("\n=== Step 4: Pinned upstream check.py + independent 128/256/512 crosscheck ===")
        chk = args.bench / "check.py"
        chk_sha = sha256(chk)
        assert chk_sha == "63f66fad02c45ac40fec3e89720c02512a3a95eb64a4de143b4d8d31fea2d03a", f"check.py SHA mismatch: {chk_sha}"
        print(f"[PASS] Upstream check.py SHA-256 verified: {chk_sha}")
        env = dict(**__import__("os").environ)
        for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
            env[k] = "1"
        subprocess.run([sys.executable, "-I", str(chk), "--selftest"], check=True, env=env)
        for name, expected_score in [("lift.json", 0.54283), ("friction.json", 1.20997)]:
            out = subprocess.check_output(
                [sys.executable, "-I", str(chk), str(HERE / name), "--refine"], env=env, text=True
            )
            v = json.loads(out)
            assert v["valid"] and v["beats_record_cutoff"] and v["refine_256"]["pde_ok"]
            assert abs(v["score_pinned"] - expected_score) < 1e-12
            print(f"[PASS] Official check.py --refine {name}: score_pinned={v['score_pinned']:.6f}, refine_256={v['refine_256']['W_net'] if name=='lift.json' else v['refine_256']['mu_eff']:.8f}")
        subprocess.run([sys.executable, "-I", str(HERE / "crosscheck.py")], cwd=str(args.bench), check=True, env=env)
        print("[PASS] Independent sparse-LU 128/256/512 crosscheck passed.")
    else:
        print("\n[INFO] Pass --bench /path/to/physics-commons-tribo-jfo-2d to replay official check.py and 128/256/512 crosscheck.")

    print("\nALL PC-90025 CHECKS PASSED.")


if __name__ == "__main__":
    main()

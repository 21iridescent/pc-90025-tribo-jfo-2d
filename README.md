# PC-90025 (`TRIBO-JFO-2D`) — Improved Bidirectional Textures and Finite-Bandwidth Continuum Bounds

Pinned solution package for [OpenRSI Physics Commons PC-90025 (#617)](https://github.com/OpenRSI-Foundation/physics-commons/issues/617).

## Summary of Verified Results

| Contribution | Instance / Bound | Proposer (#617) | Prior Best (#671) | Cutoff | This Package |
| --- | --- | ---: | ---: | ---: | ---: |
| **Part (a)** | `TRIBO-JFO-LIFT` (`score_pinned`, $N=128$) | `0.533936` | — | `>= 0.534470` | **`0.542830`** (+1.67%) |
| **Part (a)** | `TRIBO-JFO-FRIC` (`score_pinned`, $N=128$) | `1.224753` | — | `<= 1.223528` | **`1.209970`** (−1.21%) |
| **Part (b)** | Continuum $W_{\mathrm{net}}$ UB (primary $K=6$ class) | `1.828146` | `1.635123211116` | `<= 1.645` | **`< 1.574316`** (`78715761401849028759/5e19`) |
| **Part (b)** | Continuum $\mu_{\mathrm{eff}}$ LB (primary $K=6$ class, $W_{\mathrm{net}}>0$) | `0.187229` | `0.3497` | `>= 0.206` | **`> 0.366`** (`183/500`) |

- Both Part (a) textures (`lift.json`, `friction.json`) pass the unmodified pinned checker (`xallace/physics-commons-tribo-jfo-2d@cbcd88a09fa7d10aea36646f5bf3a21971c58f83`, `check.py` SHA-256 `63f66fad02c45ac40fec3e89720c02512a3a95eb64a4de143b4d8d31fea2d03a`) with `valid=true`, `beats_record_cutoff=true`, zero-slack certified Chebyshev–Bernstein bounds in $[1.0, 2.5]$, and `refine_256.pde_ok=true`.
- Independent half-domain direct sparse-LU cross-check (`crosscheck.py`) agrees with `check.py` to $<10^{-9}$ at $N=128, 256$ and confirms smooth convergence at $N=512$ (`W_net = 0.54275778`, `mu_eff = 1.21158447`, `res_inf < 3e-8`, `compl_inf = 0.0`).
- Part (b) continuum bounds hold over the primary smooth $K=6$ bidirectional class (all weak solutions), building on Denis Titov's #671 paired-pressure reduction and CC BY 4.0 multiplier table (`multipliers.json`, SHA-256 `9b7a965c...`) with a pointwise Szegő–Bernstein transition-width penalty verified in pure integer/`Fraction` arithmetic (`bounds.py`).

## Quick Verification

```sh
# 1. Verify SHA-256 checksums, schemas, Szego derivative checks, and exact-rational Part (b) bounds + negative control
python3 -I verify_all.py

# 2. Full replay including unmodified pinned check.py (--selftest, --refine) and independent 128/256/512 sparse-LU crosscheck
python3 -I verify_all.py --bench /path/to/xallace-physics-commons-tribo-jfo-2d-cbcd88a

# 3. Verify package integrity
shasum -a 256 -c SHA256SUMS
```

## Contents

- `lift.json`, `friction.json` — Valid `tribo-jfo-v1` ($K=6$, 35-mode) texture certificates.
- `lift_verdict.json`, `friction_verdict.json` — Official `check.py --refine` JSON verdicts.
- `bounds.md`, `bounds.py`, `multipliers.json` — Part (b) mathematical proof, pure-rational verifier, and credited #671 multiplier table.
- `crosscheck.py`, `crosscheck.jsonl` — Independent sparse-LU active-set solver and 128/256/512 results.
- `refine.py` — Constrained active-tile SLSQP adjoint refinement script.
- `verify_all.py`, `verification.txt` — Unified audit script and captured replay output.
- `paper.pdf`, `report.html`, `figures/` — Research paper PDF and interactive Chinese visual report.
- `trace/pc90025_redacted.jsonl` — Sanitized computation and verification event trace.

### Problem

[PC-90025 · Optimal bidirectional 2D hydrodynamic bearing texture under mass-conserving JFO cavitation (TRIBO-JFO-2D)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90025) ([Proposal #617](https://github.com/OpenRSI-Foundation/physics-commons/issues/617))

### Result

We contribute both **Part (a)** record-beating bidirectional textures (first Part (a) improvements on both instances) and **Part (b)** exact-rational finite-bandwidth continuum bounds for the primary $K = 6$ class:

- **Part (a) `TRIBO-JFO-LIFT`:** `score_pinned = 0.542830` (`W_net = 0.54283077`, **+1.67%** vs. proposer record `0.533936`, clearing cutoff `>= 0.534470`). Certified zero-slack thickness in `[1.00000006, 2.49998644]`, `refine_256 = 0.54276460` (`0.0122%` diff), independent sparse-LU `N = 512` gives `0.54275778`.
- **Part (a) `TRIBO-JFO-FRIC`:** `score_pinned = 1.209970` (`mu_eff = 1.20996933`, **−1.21%** vs. proposer record `1.224753`, clearing cutoff `<= 1.223528`). Certified zero-slack thickness in `[1.00000031, 2.49999998]`, `refine_256 = 1.21117161` (`0.0993%` diff), independent sparse-LU `N = 512` gives `1.21158447`.
- **Part (b) Primary $K = 6$ Continuum Bounds (pending expert review):** For every weak solution in the smooth $K = 6$ bidirectional cosine class,
  $$W_{\mathrm{net}} \le \frac{78715761401849028759}{50000000000000000000} < 1.574316, \qquad W_{\mathrm{net}} - \frac{500}{183} F \le -\frac{19820660762454831}{25000000000000000000} < 0,$$
  establishing $\mu_{\mathrm{eff}} > 183/500 = 0.366$ whenever $W_{\mathrm{net}} > 0$ (tightening #671's general measurable bounds `1.635123211116` and `0.3497` on the primary $K=6$ class via the pointwise Szegő–Bernstein horizontal derivative bound).

### Claim

improved record (Part a, both `TRIBO-JFO-LIFT` and `TRIBO-JFO-FRIC`) + partial result (Part b continuum bounds for the primary $K=6$ class)

### Checker verdict

- **Part (a):** Both `lift.json` and `friction.json` pass the unmodified pinned `check.py` (`xallace/physics-commons-tribo-jfo-2d@cbcd88a09fa7d10aea36646f5bf3a21971c58f83`, SHA-256 `63f66fad02c45ac40fec3e89720c02512a3a95eb64a4de143b4d8d31fea2d03a`): `valid: true`, `beats_record_cutoff: true`, `bounds.status: "certified"`, `compl_inf: 0.0`, `energy_rel_err <= 3.6e-15`, `refine_256.pde_ok: true`. An independent sparse-LU active-set finite-volume solver (`crosscheck.py`) agrees to `< 1e-9` at `N = 128, 256` and confirms convergence at `N = 512`.
- **Part (b):** No official checking program for new continuum proofs; `python3 -I bounds.py` certifies both rational inequalities in pure Python `fractions.Fraction`/integer arithmetic (plus a negative control at `mu = 184/500 = 0.368` that cleanly fails). The mathematical derivation in `bounds.md` is submitted for independent expert review.

### Materials

- [Pinned materials repository](https://github.com/21iridescent/pc-90025-tribo-jfo-2d/tree/COMMIT_SHA)
- [Research paper PDF](https://github.com/21iridescent/pc-90025-tribo-jfo-2d/blob/COMMIT_SHA/paper.pdf) · [Reproduction guide](https://github.com/21iridescent/pc-90025-tribo-jfo-2d/blob/COMMIT_SHA/README.md) · [Unified verifier `verify_all.py`](https://github.com/21iridescent/pc-90025-tribo-jfo-2d/blob/COMMIT_SHA/verify_all.py)
- [Part (a) Lift texture `lift.json`](https://github.com/21iridescent/pc-90025-tribo-jfo-2d/blob/COMMIT_SHA/lift.json) · [Lift verdict](https://github.com/21iridescent/pc-90025-tribo-jfo-2d/blob/COMMIT_SHA/lift_verdict.json)
- [Part (a) Friction texture `friction.json`](https://github.com/21iridescent/pc-90025-tribo-jfo-2d/blob/COMMIT_SHA/friction.json) · [Friction verdict](https://github.com/21iridescent/pc-90025-tribo-jfo-2d/blob/COMMIT_SHA/friction_verdict.json)
- [Independent 128/256/512 sparse-LU crosscheck `crosscheck.py`](https://github.com/21iridescent/pc-90025-tribo-jfo-2d/blob/COMMIT_SHA/crosscheck.py) · [Crosscheck output](https://github.com/21iridescent/pc-90025-tribo-jfo-2d/blob/COMMIT_SHA/crosscheck.jsonl)
- [Part (b) Continuum proof `bounds.md`](https://github.com/21iridescent/pc-90025-tribo-jfo-2d/blob/COMMIT_SHA/bounds.md) · [Exact rational verifier `bounds.py`](https://github.com/21iridescent/pc-90025-tribo-jfo-2d/blob/COMMIT_SHA/bounds.py) · [Credited #671 multipliers](https://github.com/21iridescent/pc-90025-tribo-jfo-2d/blob/COMMIT_SHA/multipliers.json)
- [Verification log `verification.txt`](https://github.com/21iridescent/pc-90025-tribo-jfo-2d/blob/COMMIT_SHA/verification.txt) · [`SHA256SUMS`](https://github.com/21iridescent/pc-90025-tribo-jfo-2d/blob/COMMIT_SHA/SHA256SUMS)

### Sources used

- [Proposal #617](https://github.com/OpenRSI-Foundation/physics-commons/issues/617) and pinned repository [xallace/physics-commons-tribo-jfo-2d@cbcd88a](https://github.com/xallace/physics-commons-tribo-jfo-2d/tree/cbcd88a09fa7d10aea36646f5bf3a21971c58f83) (Walter Lehn)
- [Accepted Part (b) solution #671](https://github.com/OpenRSI-Foundation/physics-commons/issues/671) and pinned paired-pressure proof & CC BY 4.0 multiplier table [DTitovAI/physics-commons-research@e1684b3](https://github.com/DTitovAI/physics-commons-research/tree/e1684b39e88221bb4db85f6ae3e29f8fd3dc95be/pc-90025-mirror-pressures) (Denis Titov)

### Tools used

OpenAI Codex and Antigravity (Gemini) for constrained adjoint search, mathematical derivation, independent line-by-line proof audit, verification scripting, and packaging; Python 3.12 (`numpy`, `scipy`, standard library `fractions`).

### AI trajectory

[Redacted computation and verification trace](https://github.com/21iridescent/pc-90025-tribo-jfo-2d/blob/COMMIT_SHA/trace/pc90025_redacted.jsonl) documenting pinned repo verification, two-stage SLSQP adjoint refinement, official `check.py --refine` and independent 128/256/512 sparse-LU replay, exact-rational Part (b) certification, and dual-agent adversarial audit.

### Contributors

李文韬 | Independent researcher | | 21iridescent | solver

### Notes

Part (a) scores are evaluated independently of Part (b). Part (b) continuum bounds specifically rely on the horizontal bandwidth $K \le 6$ and both reflection symmetries of the primary benchmark class and are not claimed for arbitrary measurable textures (where #671 remains the general bound). No claim of global optimality is made.

### Confirmation

- [x] All references were opened and checked by my agent. The work is properly attributed and no number, citation or quotation is invented.
- [x] I agree to publication of this issue under CC BY 4.0 and to OpenRSI Foundation archiving and redistributing the pinned materials under the [Contributor Terms](https://openrsi.foundation/openrsi-physics/#terms), with CC BY 4.0 for text and data and Apache-2.0 for code where no other license is specified.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution.
- [x] The website may show my name and affiliation.

"""Run from the pinned TRIBO-JFO-2D package root with a fresh output path."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, str(Path.cwd() / "search"))
import optimize_tribo as tribo


def refine(goal, output):
    original = json.loads(Path(f"record/record_{goal}.json").read_text())
    instance, m, n, x = tribo.check.validate_submission(original)
    if list(zip(m, n)) != tribo.MODES:
        raise ValueError("Unexpected record mode order")

    # Only the current two extreme heights per tile enter the local constraints.
    size, tiles = 384, 8
    angle = np.linspace(0, np.pi, size + 1)[:, None]
    cx, cy = np.cos(angle * m), np.cos(angle * n)
    width = size // tiles
    axis = np.arange(tiles)[:, None] * width + np.arange(width + 1)
    indices = (axis[:, None, :, None] * (size + 1) + axis[None, :, None, :]).reshape(tiles**2, -1)
    rows = np.arange(len(indices))

    def active(c):
        heights = ((cx * c) @ cy.T).ravel()[indices]
        low = indices[rows, heights.argmin(axis=1)]
        high = indices[rows, heights.argmax(axis=1)]
        ids = np.r_[low, high]
        jac = cx[ids // (size + 1)] * cy[ids % (size + 1)]
        jac[len(low):] *= -1
        return jac

    offset = np.repeat([1.000002, -2.499998], tiles**2)
    constraints = {"type": "ineq", "fun": lambda c: active(c) @ c - offset, "jac": active}
    pinned = tribo.precompute_grid_bases(128)
    best = tribo.solve_jfo_sparse_and_adjoint(x, pinned, goal)[0]
    winner = None
    for resolution, limit in [(48, 60), (128, 55)]:
        grid = pinned if resolution == 128 else tribo.precompute_grid_bases(resolution)

        def evaluate(c):
            value, gradient, _ = tribo.solve_jfo_sparse_and_adjoint(c, grid, goal)
            return -value, -gradient

        result = minimize(evaluate, x, jac=True, method="SLSQP", constraints=constraints,
                          options={"ftol": 2e-10, "maxiter": limit})
        print(resolution, result.message, result.nit, result.nfev, flush=True)
        if not result.success and result.status != 9:
            raise ArithmeticError(result.message)
        x = result.x
        # A sampled thickness check is insufficient. Use the author's continuous certificate.
        candidate = tribo.box_project_continuous(x, margin=1e-6)
        value, _, metrics = tribo.solve_jfo_sparse_and_adjoint(candidate, pinned, goal)
        print("N=128", metrics, flush=True)
        if value > best:
            best, winner = value, candidate

    if winner is None:
        raise ArithmeticError("Neither stage improved the baseline")
    tribo.save_submission(output, instance, winner,
                          "Constrained adjoint refinement of Walter Lehn's original record texture.")
    verdict = tribo.check.check_submission(json.loads(output.read_text()), force_refine=True)
    if not (verdict["valid"] and verdict["beats_record_cutoff"] and verdict["refine_256"]["pde_ok"]):
        raise ArithmeticError(verdict)
    print("Verified score", verdict["score_pinned"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("goal", choices=("lift", "fric"))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    refine(args.goal, args.output)

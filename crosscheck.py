"""Independent finite-volume solve. Run from the pinned TRIBO-JFO-2D root."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

sys.path.insert(0, str(Path.cwd()))
import check

ROOT = Path(__file__).resolve().parent


def solve(modes, n):
    m, l, c = modes
    pa, speed = check.P_AMBIENT, check.LAMBDA_PARAM
    rows = n // 2
    centers = (np.arange(n) + 0.5) / n

    def height(x, y):
        return (np.cos(2*np.pi*np.outer(x, m))*c) @ np.cos(2*np.pi*np.outer(l, y))

    east = height(centers + 0.5/n, centers)
    faces = height(centers, np.arange(n+1)/n)
    # Reflection symmetry gives zero normal flux at y=1/2. Assemble edge differences.
    index = np.arange(n*rows).reshape(n, rows)
    eye = sparse.eye(index.size, format="csr")
    dx = eye[np.roll(index, -1, axis=0).ravel()] - eye
    dy = eye - sparse.diags((index.ravel() % rows != 0).astype(float)[1:], -1)
    ex = east[:, :rows].ravel()
    sy = faces[:, :rows]**3
    sy[:, 0] *= 2  # half a cell from the pressure boundary
    diffusion = dx.T @ sparse.diags(ex**3) @ dx + dy.T @ sparse.diags(sy.ravel()) @ dy
    transport = dx.T @ sparse.diags(ex*speed/n)
    rhs = transport @ np.ones(index.size)
    rhs[::rows] += pa*sy[:, 0]
    active = np.ones(index.size, dtype=bool)
    for step in range(1, 51):
        system = diffusion.multiply(active) + transport.multiply(~active)
        state = spsolve(system.tocsc(), rhs)
        updated = np.where(active, state >= -1e-13, state < -1e-13)
        if np.array_equal(active, updated):
            break
        active = updated
    else:
        raise ArithmeticError("active set did not settle")

    # Reconstruct both halves and check the conservative fluxes on the full domain.
    def reflect(flat):
        half = flat.reshape(n, rows)
        return np.column_stack((half, half[:, ::-1]))

    p = reflect(state*active)
    theta = 1 - reflect(state*~active)
    gx = n*(np.roll(p, -1, axis=0) - p)
    gy = n*np.diff(p, axis=1, prepend=pa, append=pa)
    gy[:, [0, -1]] *= 2
    fx, fy = speed*east*theta - east**3*gx, -faces**3*gy
    residual = n*np.max(np.abs(fx - np.roll(fx, 1, axis=0) + np.diff(fy, axis=1)))
    dissipation = np.mean(east**3*gx**2) + np.trapezoid(-fy*gy, axis=1).mean()/n
    error = abs(dissipation - speed*np.mean(east*theta*gx))/dissipation
    load = np.mean(p-pa)
    friction = np.mean(theta/height(centers, centers)) + 3*dissipation/speed**2
    comp = np.max(np.abs(p*(1-theta)))
    if not (residual <= check.RES_TOL and error <= check.ENERGY_REL_TOL and
            comp <= check.COMPL_TOL and p.min() >= -1e-11 and load > 0 and
            theta.min() >= -1e-11 and theta.max() <= 1+1e-11):
        raise ArithmeticError((n, residual, error, comp, p.min(), theta.min(), theta.max()))
    return dict(N=n, steps=step, W_net=load, mu_eff=friction/load,
                res_inf=residual, energy_rel_err=error, compl_inf=comp)


if __name__ == "__main__":
    for name in ("lift", "friction"):
        raw = (ROOT / f"{name}.json").read_bytes()
        verdict = json.loads((ROOT / f"{name}_verdict.json").read_text())
        if hashlib.sha256(raw).hexdigest() != verdict["sha256"]:
            raise ValueError("input differs from pinned verdict")
        _, *modes = check.validate_submission(json.loads(raw))
        for size in (128, 256, 512):
            result = solve(modes, size)
            if size <= 256:
                reference = verdict if size == 128 else verdict["refine_256"]
                for key in ("W_net", "mu_eff"):
                    if abs(result[key]-reference[key]) > 1e-9:
                        raise ArithmeticError((name, size, key, result[key], reference[key]))
            print(json.dumps(dict(name=name, **result)), flush=True)

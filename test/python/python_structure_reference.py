#!/usr/bin/env python3
"""Independent NumPy reference for the structure-analysis comparison cases.

The same hard-coded systems are evaluated by cmd/structure_compare and the
outputs are diffed by test/python/structure_compare.sh.
"""

import json
import math

import numpy as np


COORDS = np.array(
    [
        [0.0, 0.0, 0.0],
        [1.0, 0.5, 0.0],
        [2.5, 1.0, 0.5],
        [4.0, 0.0, 1.0],
        [5.5, 2.0, 0.0],
        [7.0, 1.0, 2.0],
        [0.0, 4.0, 0.0],
        [3.0, 4.0, 1.0],
        [6.0, 4.5, 0.5],
        [2.0, 6.0, 2.0],
    ]
)


def rdf_g_r(coords, r_max=8.0, n_bins=16):
    n = len(coords)
    dr = r_max / n_bins
    counts = np.zeros(n_bins, dtype=np.int64)
    for i in range(n):
        for j in range(i + 1, n):
            dist = float(np.linalg.norm(coords[i] - coords[j]))
            if dist < r_max:
                bin_idx = int(dist / dr)
                if 0 <= bin_idx < n_bins:
                    counts[bin_idx] += 2
    span = coords.max(axis=0) - coords.min(axis=0) + 2.0
    volume = float(span[0] * span[1] * span[2])
    density = n / volume
    g_r = []
    for b in range(n_bins):
        r = (b + 0.5) * dr
        shell_vol = 4.0 * math.pi * r * r * dr
        expected = density * shell_vol * n
        g_r.append(float(counts[b]) / expected if expected > 0.0 else 0.0)
    return g_r


def kabsch_rmsd(reference, mobile):
    ref = np.asarray(reference, dtype=float)
    mob = np.asarray(mobile, dtype=float)
    ref_center = ref.mean(axis=0)
    mob_center = mob.mean(axis=0)
    ref_c = ref - ref_center
    mob_c = mob - mob_center
    covariance = mob_c.T @ ref_c
    u, _s, vt = np.linalg.svd(covariance)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    rot = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    mob_rot = (rot @ mob_c.T).T
    diff = ref_c - mob_rot
    return float(np.sqrt((diff * diff).sum() / len(ref)))


REFERENCE = np.array(
    [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.5, 0.5, 1.0],
    ]
)
MOBILE = np.array(
    [
        [2.0, 3.0, 4.0],
        [2.866, 3.5, 4.0],
        [1.134, 3.5, 4.0],
        [2.0, 4.0, 4.0],
        [2.0, 3.5, 5.0],
    ]
)


def basepair_wc():
    donors = {"N1", "N2", "N6", "N7", "O2", "O4"}
    acceptors = {"O2", "O4", "O6", "N1", "N3", "N7"}
    residue_a = {
        "N9": np.array([0.0, 0.0, 0.0]),
        "N1": np.array([1.0, 0.0, 0.0]),
        "N6": np.array([2.0, 0.0, 0.0]),
    }
    residue_u = {
        "N1": np.array([4.0, 0.0, 0.0]),
        "O2": np.array([3.0, 0.0, 0.0]),
        "O4": np.array([5.0, 0.0, 0.0]),
    }
    hbonds = 0
    for a_name, a_coord in residue_a.items():
        if a_name not in donors:
            continue
        for u_name, u_coord in residue_u.items():
            if u_name not in acceptors:
                continue
            dist = float(np.linalg.norm(a_coord - u_coord))
            if 2.5 <= dist <= 3.5:
                hbonds += 1
    distance = float(np.linalg.norm(residue_a["N9"] - residue_u["N1"]))
    return [distance, 1.0 if hbonds >= 2 else 0.0]


def fmt(values):
    return ",".join(f"{v:.6f}" for v in values)


def main():
    cases = [
        {"name": "rdf_g_r", "result": fmt(rdf_g_r(COORDS))},
        {"name": "rmsd_sup", "result": fmt([kabsch_rmsd(REFERENCE, MOBILE)])},
        {"name": "basepair_wc", "result": fmt(basepair_wc())},
    ]
    print(json.dumps(cases, indent=2))


if __name__ == "__main__":
    main()
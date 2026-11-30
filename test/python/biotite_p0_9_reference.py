#!/usr/bin/env python3
"""Reference values for BioSeqs P0-9 acceptance checks (stdlib only).

Run: python3 test/python/biotite_p0_9_reference.py

The values mirror the MoonBit tests:
- ``p0_7_rigid_transformation_from_alignment`` (90 deg rotation + translation)
- ``p0_8_evalue_matrix_table`` (BLOSUM62 bit score)
- ``p0_9_evalue_more_matrices`` (BLOSUM45 bit score)
"""

import json
import math


def rigid_transform_known_rotation():
    mobile = [
        (0.0, 0.0, 0.0),
        (1.0, 0.0, 0.0),
        (0.0, 1.0, 0.0),
        (1.0, 1.0, 0.0),
    ]
    # 90 deg about z followed by translation (2, 3, 0): (x, y) -> (-y, x).
    fixed = [(-y + 2.0, x + 3.0, z) for (x, y, z) in mobile]
    return {
        "mobile_flat": [value for point in mobile for value in point],
        "fixed_flat": [value for point in fixed for value in point],
        "expected_rmsd": 0.0,
    }


def bit_score(score, lam, k):
    return (lam * score - math.log(k)) / math.log(2.0)


def main():
    reference = {
        "rigid_transform": rigid_transform_known_rotation(),
        "blosum62_bit_score_s10": bit_score(10.0, 0.3176, 0.134),
        "blosum45_bit_score_s10": bit_score(10.0, 0.229, 0.029),
        "pam30_bit_score_s10": bit_score(10.0, 0.340, 0.130),
    }
    print(json.dumps(reference, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
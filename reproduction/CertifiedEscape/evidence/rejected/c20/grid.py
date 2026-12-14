"""Recheck case 319 from the supplied witness, using C++17 outward-rounded Taylor intervals."""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import time

if not __debug__:
    raise RuntimeError("Run the certificate verifier with Python assertions enabled.")


HERE = Path(__file__).resolve().parent
ROOT = HERE
DIGEST = "3ee48af8a2be0b887d118162129c6c21f06d72299cb1989dcdcfd2d15eb24aa9"
MU = Q("398600.44")
R0 = Q("6578.137")
RSOI = R0 * Q("140.56362666731277")
TARGET_BOUND_MM_S = 1735461


def lagrange(v):
    return [(v - 1) * (2 * v - 1), 4 * v * (1 - v), v * (2 * v - 1)]


def evaluate(mat, i, j, a, t):
    return sum(
        mat[2 * i + k][2 * j + l] * wa * wz
        for k, wa in enumerate(lagrange(a))
        for l, wz in enumerate(lagrange(t))
    )


def bernstein_from_three(values):
    left, middle, right = values
    return left, 2 * middle - (left + right) / 2, right


def terminal_upper(mat, x, z):
    i = len(x) - 2
    lo, hi = Q(".999999"), Q("1.000001")
    assert x[i] < lo < hi < x[-1]
    us = [(lo + k * (hi - lo) / 2 - x[i]) / (x[i + 1] - x[i]) for k in range(3)]
    high = None
    for j in range(len(z) - 1):
        for sub in range(16):
            vs = [(Q(sub) + Q(k, 2)) / 16 for k in range(3)]
            grid = [bernstein_from_three([evaluate(mat, i, j, u, v) for v in vs]) for u in us]
            upper = max(b for column in zip(*grid) for b in bernstein_from_three(column))
            high = upper if high is None else max(high, upper)
    return high



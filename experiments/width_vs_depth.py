"""Does a wider state make up for fewer rounds?

Scaled field q = 8191 (alpha = 11). For each state width, find how many rounds stay distinguishable
from random by the degree (zero-sum) test.

Run:  python experiments/width_vs_depth.py
"""
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from poseidon_like_sponge import Params, permute

q = 8191
for width in (4, 8, 12, 16, 24):
    t0 = time.time()
    row = []
    for r in range(1, 7):
        p = Params(q=q, rate_lanes=width - 1, capacity_lanes=1, lane_bytes=1, rounds=r)
        p.check_shape()
        sums = [0] * width
        for x in range(q):
            out = permute([x] + list(range(5, 4 + width)), p)
            sums = [(a + b) % q for a, b in zip(sums, out)]
        row.append(not any(sums))
    broken = max(r for r, v in zip(range(1, 7), row) if v)
    print(f"width {width:2d}: layers 1..6 distinguishable = {row}  -> weak up to {broken} layers   [{time.time()-t0:.0f} s]")

"""Do parallel copies make up for fewer rounds?

P independent copies ("sheets") of the round structure run side by side, each with its own constants,
and their outputs are added at the end. Scaled field q = 8191, alpha = 11, 4 lanes per sheet.
Test: degree (zero-sum) distinguisher.

Run:  python experiments/parallel_sheets.py
"""
import hashlib, time
q, alpha, n = 8191, 11, 4
M = [[pow(i + j + n + 2, -1, q) for j in range(n)] for i in range(n)]

def const(sheet, layer, lane):
    return int(hashlib.sha256(f"sheet|{sheet}|{layer}|{lane}".encode()).hexdigest(), 16) % q

def sheet_fn(sheet, layers):
    C = [[const(sheet, l, i) for i in range(n)] for l in range(layers)]
    def f(state):
        x = list(state)
        for c in C:
            x = [pow((x[i] + c[i]) % q, alpha, q) for i in range(n)]
            x = [sum(M[i][j] * x[j] for j in range(n)) % q for i in range(n)]
        return x
    return f

for sheets in (1, 2, 4, 8, 16):
    t0, row = time.time(), []
    for layers in range(1, 7):
        fs = [sheet_fn(s, layers) for s in range(sheets)]
        sums = [0] * n
        for x in range(q):
            outs = [f([x, 5, 6, 7]) for f in fs]
            combined = [sum(o[i] for o in outs) % q for i in range(n)]      # sheets added together
            sums = [(a + b) % q for a, b in zip(sums, combined)]
        row.append(not any(sums))
    weak = max(l for l, v in zip(range(1, 7), row) if v)
    print(f"{sheets:2d} sheet(s): layers 1..6 distinguishable = {row} -> weak up to {weak} layers   [{time.time()-t0:.0f} s]")

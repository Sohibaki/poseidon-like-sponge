"""A feed-forward (MLP-shaped) function over Z_q, q = 2^61 - 1, and a preimage attack on it.

    6 inputs -> k hidden layers of 30 neurons -> 1 output
    neuron = (weights . previous layer + bias) ^ 17      (x^17 plays the role of the activation)
    weights and biases: fixed public constants derived from SHA-256

This shape looks like a natural way to build a one-way function, and it is not one. With five of the
six inputs fixed, the output is a single polynomial of degree 17^k in the remaining input; the attack
builds that polynomial and finds its roots for the target output.

Build the helper library first (Linux / macOS, gcc or clang):
    cc -O3 -shared -fPIC -o libpoly.so polylib.c
Run:
    python experiments/mlp_attack.py 1 2 3      number of hidden layers (4 takes a few minutes)
Needs numpy.
"""
import ctypes
import hashlib
import os
import random
import sys
import time

import numpy as np

Q = (1 << 61) - 1
ALPHA, N_IN, WIDTH = 17, 6, 30
lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), "libpoly.so"))
U64P = ctypes.POINTER(ctypes.c_uint64)
lib.poly_eval.restype = ctypes.c_uint64
lib.poly_gcd.restype = ctypes.c_int
MULS = [0]


def ptr(a):
    return a.ctypes.data_as(U64P)


def arr(x):
    return np.ascontiguousarray(x, dtype=np.uint64)


def pmul(a, b):
    MULS[0] += 1
    out = np.zeros(len(a) + len(b) - 1, dtype=np.uint64)
    lib.poly_mul(ptr(a), len(a), ptr(b), len(b), ptr(out))
    return out


def const(*tag):
    return int(hashlib.sha256("|".join(map(str, ("mlp-hash",) + tag)).encode()).hexdigest(), 16) % Q


def network(k):
    w = [[[const("w", 0, i, j) for j in range(N_IN)] for i in range(WIDTH)]]
    w += [[[const("w", l, i, j) for j in range(WIDTH)] for i in range(WIDTH)] for l in range(1, k)]
    b = [[const("b", l, i) for i in range(WIDTH)] for l in range(k)]
    return w, b, [const("out", i) for i in range(WIDTH)], const("outb")


def forward(net, x):
    w, b, wout, bout = net
    h = list(x)
    for wl, bl in zip(w, b):
        h = [pow((sum(wi[j] * h[j] for j in range(len(h))) + bi) % Q, ALPHA, Q) for wi, bi in zip(wl, bl)]
    return (sum(a * v for a, v in zip(wout, h)) + bout) % Q


def pow17(p):
    p2 = pmul(p, p); p4 = pmul(p2, p2); p8 = pmul(p4, p4); p16 = pmul(p8, p8)
    return pmul(p16, p)


def output_polynomial(net, fixed):
    """Output as a polynomial in X = input 0, with inputs 1..5 set to `fixed`."""
    w, b, wout, bout = net
    h = []
    for i in range(WIDTH):
        c = (sum(w[0][i][j] * fixed[j - 1] for j in range(1, N_IN)) + b[0][i]) % Q
        h.append(pow17(arr([c, w[0][i][0]])))
    for l in range(1, len(w)):
        n, nxt = len(h[0]), []
        for i in range(WIDTH):
            lin = np.zeros(n, dtype=np.uint64)
            lin[0] = b[l][i]
            for m in range(WIDTH):
                lib.poly_addmul(ptr(lin), ptr(h[m]), n, ctypes.c_uint64(w[l][i][m]))
            nxt.append(pow17(lin))
        h = nxt
    n = len(h[0])
    out = np.zeros(n, dtype=np.uint64)
    out[0] = bout
    for m in range(WIDTH):
        lib.poly_addmul(ptr(out), ptr(h[m]), n, ctypes.c_uint64(wout[m]))
    return out


def inv_series(f, n):
    g, prec = arr([pow(int(f[0]), -1, Q)]), 1
    while prec < n:
        prec = min(2 * prec, n)
        t = pmul(arr(f[:prec]), g)[:prec]
        t = np.where(t == 0, np.uint64(0), np.uint64(Q) - t)
        t[0] = (int(t[0]) + 2) % Q
        g = arr(pmul(g, arr(t))[:prec])
    return g


def reduce_mod(a, f, inv_rev, d):
    if len(a) <= d:
        return arr(np.concatenate([a, np.zeros(d - len(a), dtype=np.uint64)]))
    m = len(a) - d
    quo_rev = pmul(arr(a[::-1][:m]), arr(inv_rev[:m]))[:m]
    prod = pmul(arr(quo_rev[::-1]), f)[:d]
    return arr((a[:d] + np.uint64(Q) - prod) % np.uint64(Q))


def small_roots(g):
    """All roots of a small monic polynomial that splits into distinct linear factors."""
    def trim(p):
        while p and p[-1] == 0:
            p.pop()
        return p

    def rem(a, b):
        a = a[:]
        inv = pow(b[-1], -1, Q)
        while len(a) >= len(b):
            f = a[-1] * inv % Q
            off = len(a) - len(b)
            for j, bj in enumerate(b):
                a[off + j] = (a[off + j] - f * bj) % Q
            trim(a)
        return a

    def gcd(a, b):
        while b:
            a, b = b, rem(a, b)
        inv = pow(a[-1], -1, Q)
        return [v * inv % Q for v in a]

    def mulmod(a, b, f):
        out = [0] * (len(a) + len(b) - 1)
        for i, ai in enumerate(a):
            for j, bj in enumerate(b):
                out[i + j] = (out[i + j] + ai * bj) % Q
        return rem(trim(out), f)

    if len(g) == 1:
        return []
    if len(g) == 2:
        return [(-g[0]) % Q]
    rng = random.Random(len(g))
    while True:
        base, acc, e = [rng.randrange(Q), 1], [1], (Q - 1) // 2
        while e:
            if e & 1:
                acc = mulmod(acc, base, g)
            base = mulmod(base, base, g)
            e >>= 1
        acc = acc + [0] * (1 - len(acc)) if acc else [0]
        acc[0] = (acc[0] - 1) % Q
        part = gcd(g, trim(acc)) if trim(acc[:]) else g
        if 1 < len(part) < len(g):
            other, r = g[:], []
            # divide g by part
            quo = [0] * (len(g) - len(part) + 1)
            for i in range(len(quo) - 1, -1, -1):
                quo[i] = other[i + len(part) - 1]
                for j, pj in enumerate(part):
                    other[i + j] = (other[i + j] - quo[i] * pj) % Q
            return small_roots(part) + small_roots(quo)


def roots_of(poly):
    """Roots in Z_q of `poly` (numpy array), via gcd(X^q - X, poly)."""
    d = len(poly) - 1
    f = poly.copy()
    lib.poly_scale(ptr(f), d + 1, ctypes.c_uint64(pow(int(f[d]), -1, Q)))
    inv_rev = inv_series(arr(f[::-1]), d)
    h = np.zeros(d, dtype=np.uint64)
    h[1] = 1
    for _ in range(60):                                   # q = 2^61 - 1: square, then multiply by X
        h = reduce_mod(pmul(h, h), f, inv_rev, d)
        top = int(h[d - 1])
        h = arr(np.concatenate([np.zeros(1, dtype=np.uint64), h[:d - 1]]))
        lib.poly_addmul(ptr(h), ptr(f), d, ctypes.c_uint64((Q - top) % Q))
    h[1] = (int(h[1]) + Q - 1) % Q                        # h = X^q - X  (mod f)
    out = np.zeros(d + 1, dtype=np.uint64)
    deg = lib.poly_gcd(ptr(h), d, ptr(f.copy()), d + 1, ptr(out))
    return small_roots([int(v) for v in out[:deg + 1]]) if deg >= 1 else []


def attack(k, seed=1):
    net = network(k)
    rng = random.Random(seed)
    secret = [rng.randrange(Q) for _ in range(N_IN)]
    target = forward(net, secret)
    print(f"\n{k} hidden layer(s): output polynomial has degree 17^{k} = {17 ** k:,}")
    print(f"  secret input (not used by the attack): {[hex(v)[:8] + '..' for v in secret]}")
    print(f"  target output: {target:#x}")
    t0, attempts = time.time(), 0
    MULS[0] = 0
    while True:
        attempts += 1
        fixed = [rng.randrange(Q) for _ in range(N_IN - 1)]
        poly = output_polynomial(net, fixed)
        assert len(poly) == 17 ** k + 1
        probe = rng.randrange(Q)                           # the polynomial really is the network
        assert lib.poly_eval(ptr(poly), len(poly), ctypes.c_uint64(probe)) == forward(net, [probe] + fixed)
        poly[0] = (int(poly[0]) - target) % Q
        roots = roots_of(poly)
        print(f"  attempt {attempts}: {len(roots)} root(s)   [{time.time() - t0:.1f} s so far]")
        if roots:
            break
    found = [roots[0]] + fixed
    ok = forward(net, found) == target and found != secret
    print(f"  found input: {[hex(v)[:8] + '..' for v in found]}")
    print(f"  network(found input) == target: {forward(net, found) == target};  differs from the secret input: {found != secret}")
    print(f"  total {time.time() - t0:.1f} s, {attempts} attempt(s), {MULS[0]} polynomial multiplications")
    return ok, time.time() - t0, attempts


if __name__ == "__main__":
    for k in [int(a) for a in sys.argv[1:]] or [1, 2, 3]:
        ok, _, _ = attack(k)
        assert ok

"""Tests for PoseidonLikeSponge.

Run:    python test_poseidon_like_sponge.py            all tests, a few seconds
        python test_poseidon_like_sponge.py --full     adds the exhaustive MDS check
                                                       (all 2,704,155 submatrices, about two minutes)
        python test_poseidon_like_sponge.py --quick    skips test 8
        python test_poseidon_like_sponge.py --phrase word1 word2 ...
                                                       demo with a BIP-39 test phrase (quotes optional)

These tests check that the implementation and the construction behave as specified.
They do not prove that the permutation is secure.
"""
import argparse
import hashlib
import itertools
import math
import random
import sys
import time
import unicodedata

import poseidon_like_sponge as sp
from poseidon_like_sponge import Params, PoseidonLikeSponge, digest, permute, absorb_block

Q = sp.STANDARD_Q
results = []


def check(name, ok, detail=""):
    results.append(ok)
    print(f"    {'PASS' if ok else 'FAIL'}  {name}" + (f"  ({detail})" if detail else ""))


def raises(exc, fn):
    try:
        fn()
    except exc:
        return True
    except Exception:
        return False
    return False


# ------------------------------------------------------------------ 1. fixed test vectors
KAT = [
    (b"", b"", 32, "9187d1ff5decd6dec8a855bbb937451414c99927838d07c3d4c2ee5bbfff8118"),
    (b"abc", b"", 32, "8631601599336b243619192f13ba09e6c20ddc7e60fb36c747aff8956d61d931"),
    (bytes(range(64)), b"", 32, "4aa6340d018d1e2ffd1c2e8abf96dede4be2844e8243548f9a1f483b480ca5ba"),
    (b"abc", b"test-domain", 16, "3aa4efd12a7bd76e5e112518d04b2424"),
    (b"abc", b"", 64, "b0953dd1490ae93e1f2526e2d445f6a73679a5eb5705a9e849ee748436af3369"
                      "6a1429cd589aa1f6693de36c8a4f2fa9c0c8637b7215486519e5e0c560beb0c0"),
    (b"a" * 1000, b"", 32, "0c797776dd7347965475a67e535f48b1d71e84abf87a565d89cf1430fa65140e"),
]


def test_kat():
    print("\n[1] Fixed test vectors")
    for data, dom, n, want in KAT:
        check(f"{len(data):4d} bytes, domain {dom!r}, {n}-byte digest", digest(data, dom, n).hex() == want)


# ------------------------------------------------------------------ 2. second implementation
def ref_digest(data, domain, nbytes):
    """Independent one-shot implementation written from the description of the algorithm.
    It does not use the core module."""
    q, n, rate_lanes, w, rounds, alpha = Q, 12, 7, 7, 20, 17
    block = rate_lanes * w                                   # 49
    mat = [[pow(i + j + 14, q - 2, q) for j in range(n)] for i in range(n)]
    tag = f"PoseidonLikeSponge-v4|q={q}|n={n}|rounds={rounds}|alpha={alpha}|const"
    rc = [[int(hashlib.sha256(f"{tag}|{r}|{l}".encode()).hexdigest(), 16) % q for l in range(n)]
          for r in range(rounds)]

    def perm(s):
        for r in range(rounds):
            t = []
            for l in range(n):
                v = (s[l] + rc[r][l]) % q
                v2 = v * v % q; v4 = v2 * v2 % q; v8 = v4 * v4 % q; v16 = v8 * v8 % q
                t.append(v16 * v % q)
            s = [sum(mat[i][j] * t[j] for j in range(n)) % q for i in range(n)]
        return s

    msg = bytearray([4, rounds, rate_lanes, n - rate_lanes, w])
    msg += nbytes.to_bytes(4, "big") + len(domain).to_bytes(2, "big") + domain + data
    msg.append(1)
    while len(msg) % block != block - 1:
        msg.append(0)
    msg.append(0x80)
    s = [0] * n
    for off in range(0, len(msg), block):
        for l in range(rate_lanes):
            s[l] = (s[l] + int.from_bytes(msg[off + 7 * l:off + 7 * l + 7], "big")) % q
        s = perm(s)
    out = b""
    while len(out) < nbytes:
        for l in range(rate_lanes):
            out += (s[l] * (1 << 56) // q).to_bytes(7, "big")
        if len(out) < nbytes:
            s = perm(s)
    return out[:nbytes]


def test_reference():
    print("\n[2] Core against a second, independently written implementation")
    rng = random.Random(3)
    ok = True
    for _ in range(40):
        data = rng.randbytes(rng.randrange(0, 160))
        dom = rng.randbytes(rng.randrange(0, 30))
        n = rng.choice([1, 7, 32, 48, 49, 50, 64, 98, 99, 120])
        ok &= digest(data, dom, n) == ref_digest(data, dom, n)
    check("40 random (data, domain, length) cases agree", ok)


# ------------------------------------------------------------------ 3. construction
def test_structure():
    print("\n[3] Framing, padding, streaming")
    pairs = [("\ufb01", "fi"), ("\u2460", "1"), ("x\u00b2", "x2"), ("\uff21", "A"), ("\u00e9", "e\u0301")]
    check("Unicode look-alikes hash differently in the core",
          all(digest(a.encode()) != digest(b.encode()) for a, b in pairs))
    check("domain/data boundary is unambiguous", digest(b"BC", b"A") != digest(b"C", b"AB"))
    d = {n: digest(b"test", b"", n) for n in (16, 32, 49, 64)}
    check("a shorter digest is not a prefix of a longer one",
          not d[32].startswith(d[16]) and not d[64].startswith(d[32]) and not d[49].startswith(d[32]))
    seen = {digest(b"\x00" * k) for k in range(0, 111)} | {digest(b"a" * k) for k in range(1, 111)}
    check("every length 0..110 gives a distinct digest (two fillers, crosses two block boundaries)", len(seen) == 111 + 110)
    tricky = [b"", b"\x00", b"\x01", b"\x80", b"\x01\x80", b"\x01" + b"\x00" * 47 + b"\x80", b"\x00" * 49,
              b"\x00" * 36, b"\x00" * 36 + b"\x01", b"\x00" * 35 + b"\x01\x80"]
    check("inputs that imitate padding stay distinct", len({digest(t) for t in tricky}) == len(tricky))
    msg = random.Random(5).randbytes(150)
    one = digest(msg)
    ok = all(PoseidonLikeSponge().update(msg[:i]).update(msg[i:]).digest() == one for i in range(151))
    check("streaming: all 151 split points equal the one-shot digest", ok)
    h = PoseidonLikeSponge().update(msg[:40])
    first = h.digest()
    fork = h.copy().update(b"x")
    check("digest() does not change the object; copy() is independent",
          h.digest() == first == digest(msg[:40]) and h.update(msg[40:]).digest() == one
          and fork.digest() == digest(msg[:40] + b"x"))


# ------------------------------------------------------------------ 4. guards
def test_guards():
    print("\n[4] Weak or malformed parameters are refused")
    mk = lambda **kw: (lambda: PoseidonLikeSponge(params=Params(**kw)))
    check("rounds = 19 (below the minimum of 20 for width 12)", raises(ValueError, mk(rounds=19)))
    check("width 18 with 20 rounds (that width needs 22)", raises(ValueError, mk(rate_lanes=13, rounds=20))
          and not raises(Exception, mk(rate_lanes=13, rounds=22)))
    check("rounds = 0, even in test mode",
          raises(ValueError, lambda: PoseidonLikeSponge(params=Params(rounds=0), unsafe_for_tests=True)))
    check("4 capacity lanes (244 bits)", raises(ValueError, mk(rate_lanes=8, capacity_lanes=4)))
    check("1 capacity lane", raises(ValueError, mk(rate_lanes=11, capacity_lanes=1)))
    check("another field", raises(ValueError, mk(q=8191, lane_bytes=1)))
    check("8 bytes per 61-bit lane", raises(ValueError, mk(lane_bytes=8)))
    check("digest_bytes = 0", raises(ValueError, lambda: PoseidonLikeSponge(digest_bytes=0)))
    check("text instead of bytes", raises(TypeError, lambda: PoseidonLikeSponge().update("abc"))
          and raises(TypeError, lambda: PoseidonLikeSponge(domain="abc")))
    check("rounds = 20 and rounds = 36 are accepted",
          not raises(Exception, mk(rounds=20)) and not raises(Exception, mk(rounds=36)))


# ------------------------------------------------------------------ 5. invertibility
def mat_inverse(m, q):
    n = len(m)
    a = [row[:] + [int(i == j) for j in range(n)] for i, row in enumerate(m)]
    for c in range(n):
        piv = next(r for r in range(c, n) if a[r][c] % q)
        a[c], a[piv] = a[piv], a[c]
        inv = pow(a[c][c], -1, q)
        a[c] = [v * inv % q for v in a[c]]
        for r in range(n):
            if r != c and a[r][c]:
                f = a[r][c]
                a[r] = [(x - f * y) % q for x, y in zip(a[r], a[c])]
    return [row[n:] for row in a]


def test_bijection():
    print("\n[5] The 20-round, 12-lane permutation is a bijection (explicit inverse)")
    p = sp.STANDARD
    alpha, m, consts = sp.tables(p)
    minv = mat_inverse(m, p.q)
    d = pow(alpha, -1, p.q - 1)

    def inverse(y):
        for c in reversed(consts):
            y = [sum(minv[i][j] * y[j] for j in range(p.n)) % p.q for i in range(p.n)]
            y = [(pow(v, d, p.q) - c[i]) % p.q for i, v in enumerate(y)]
        return y

    rng = random.Random(9)
    ok = True
    for _ in range(20):
        x = [rng.randrange(p.q) for _ in range(p.n)]
        ok &= inverse(permute(x, p)) == x
    check("inverse(permute(x)) == x for 20 random states and for the zero state",
          ok and inverse(permute([0] * p.n, p)) == [0] * p.n)


# ------------------------------------------------------------------ 6. MDS
def det_mod(m, q):
    a = [r[:] for r in m]
    n, det = len(a), 1
    for c in range(n):
        piv = next((r for r in range(c, n) if a[r][c] % q), None)
        if piv is None:
            return 0
        if piv != c:
            a[c], a[piv] = a[piv], a[c]
            det = -det
        det = det * a[c][c] % q
        inv = pow(a[c][c], -1, q)
        for r in range(c + 1, n):
            f = a[r][c] * inv % q
            if f:
                a[r] = [(x - f * y) % q for x, y in zip(a[r], a[c])]
    return det % q


def test_mds(full=False):
    print("\n[6] The 12x12 diffusion matrix is MDS (every square submatrix is invertible)")
    n = sp.STANDARD.n
    m = sp.tables(sp.STANDARD)[1]
    xs, ys = list(range(1, n + 1)), list(range(n + 1, 2 * n + 1))
    # every square submatrix of a Cauchy matrix is itself Cauchy; its determinant is non-zero
    # when the following three conditions hold
    cond = (len(set(xs)) == n and len(set(ys)) == n and all((x + y) % Q for x in xs for y in ys)
            and all(m[i][j] == pow(xs[i] + ys[j], -1, Q) for i in range(n) for j in range(n)))
    check("matrix is Cauchy with distinct x_i, distinct y_j and x_i + y_j != 0 (this implies MDS)", cond)
    if full:
        count = bad = 0
        t0 = time.time()
        for k in range(1, n + 1):
            for rows in itertools.combinations(range(n), k):
                for cols in itertools.combinations(range(n), k):
                    count += 1
                    bad += det_mod([[m[r][c] for c in cols] for r in rows], Q) == 0
        check(f"exhaustive: {count} submatrices checked, {bad} singular ({time.time() - t0:.0f} s)",
              bad == 0 and count == math.comb(2 * n, n) - 1)
    else:
        rng = random.Random(6)
        count = bad = 0
        for k in (1, 2):                                   # all 1x1 and 2x2 submatrices
            for rows in itertools.combinations(range(n), k):
                for cols in itertools.combinations(range(n), k):
                    count += 1
                    bad += det_mod([[m[r][c] for c in cols] for r in rows], Q) == 0
        for _ in range(20000):                             # and 20,000 random submatrices of every size
            k = rng.randint(3, n)
            rows, cols = sorted(rng.sample(range(n), k)), sorted(rng.sample(range(n), k))
            count += 1
            bad += det_mod([[m[r][c] for c in cols] for r in rows], Q) == 0
        check(f"direct check: {count} submatrices (all 1x1 and 2x2, 20000 random larger), {bad} singular", bad == 0)
        print(f"    (all {math.comb(2 * n, n) - 1:,} submatrices: run with --full)")


# ------------------------------------------------------------------ 7. reduced rounds
def test_reduced_rounds():
    print("\n[7] Reduced rounds: where does the degree argument stop working?")
    print("    scaled field q = 8191 (alpha = 11): sum of the outputs over all q values of one input lane")
    print("    the first S-box is a bijection of that lane, so it costs the attacker nothing: degree is 11^(r-1)")
    q = 8191
    verdicts = {}
    for r in range(1, 8):
        p = Params(q=q, rate_lanes=3, capacity_lanes=1, lane_bytes=1, rounds=r)
        p.check_shape()
        sums = [0] * p.n
        for x in range(q):
            out = permute([x, 5, 6, 7], p)
            sums = [(a + b) % q for a, b in zip(sums, out)]
        verdicts[r] = not any(sums)
        print(f"      {r} round(s): degree bound 11^{r - 1} = {11 ** (r - 1):>7}  -> sums all zero: {verdicts[r]}"
              + ("   (distinguishable from random)" if verdicts[r] else ""))
    check("1-4 rounds are distinguishable, 5-7 are not (11^4 > q - 1)",
          all(verdicts[r] for r in (1, 2, 3, 4)) and not any(verdicts[r] for r in (5, 6, 7)))
    r_full = next(r for r in range(1, 99) if 17 ** (r - 1) >= Q - 1)
    print(f"    full size: 17^(r-1) reaches q - 1 at r = {r_full}, so this simple test alone needs {r_full} rounds;")
    need = sp.required_rounds(sp.STANDARD.n)
    print(f"    the designers' formulas ask for {need - 2} at width {sp.STANDARD.n}, the enforced minimum is {need}, this version uses {sp.STANDARD.rounds}")
    check("full-size degree saturation for this test is at round 16", r_full == 16)


# ------------------------------------------------------------------ 8. state-merge attack
def test_merge_attack():
    print("\n[8] State-merge attack on scaled copies (q = 8191, 3 rate lanes x 1 byte, 8 rounds)")
    q, nbytes = 8191, 6
    ok = True
    for cap in (0, 1):
        p = Params(q=q, rate_lanes=3, capacity_lanes=cap, lane_bytes=1, rounds=8)
        base = PoseidonLikeSponge(b"", nbytes, params=p, unsafe_for_tests=True).update(b"\x00")
        assert base._buf == b""                       # header (11) + 1 byte = 4 full blocks
        s0 = base._state
        rng = random.Random(21 + cap)
        costs = []
        for _ in range(3):
            seen, calls, found = {}, 0, None
            while found is None:
                r = rng.randbytes(3)
                s = permute(absorb_block(s0, r, p), p)
                calls += 1
                key = tuple(v >> 8 for v in s[:3]) + tuple(s[3:])
                o = seen.get(key)
                if o is not None and o[0] != r:
                    found = (o, (r, s))
                seen[key] = (r, s)
            (ra, sa), (rb, sb) = found
            fa = bytes(max(0, y - x) for x, y in zip(sa[:3], sb[:3]))
            fb = bytes(max(0, x - y) for x, y in zip(sa[:3], sb[:3]))
            ma, mb = b"\x00" + ra + fa, b"\x00" + rb + fb
            mk = lambda m: PoseidonLikeSponge(b"", nbytes, params=p, unsafe_for_tests=True).update(m).digest()
            assert ma != mb and mk(ma) == mk(mb)
            costs.append(calls)
        bits = cap * math.log2(q) + 3 * (math.log2(q) - 8)
        pred = math.sqrt(math.pi / 2 * 2 ** bits)
        mean = sum(costs) / len(costs)
        print(f"      {cap} capacity lane(s): collisions after {costs} calls, mean 2^{math.log2(mean):.1f}, model 2^{math.log2(pred):.1f}")
        ok &= pred / 4 < mean < pred * 4
    check("cost follows the capacity model (each capacity lane costs sqrt(q) more)", ok)
    exact = 5 * math.log2(Q) + 7 * (math.log2(Q) - 57)
    print(f"    same model at full size (5 capacity lanes): about 2^{exact / 2:.0f} work, above the 2^128 output bound")


# ------------------------------------------------------------------ 9. cost
def report_cost():
    print("\n[9] Cost and claims (information, not a test)")
    c, k = sp.security_claims(32), sp.cost()
    print(f"    generic bounds, 32-byte digest: collision 2^{c['collision_bits']}, preimage >= 2^{c['preimage_bits_at_least']}"
          f" (capacity {c['capacity_bits']} bits) -- valid only if the permutation behaves ideally")
    print(f"    {k['mults_per_permutation']} multiplications mod q per permutation, {k['mults_per_byte']:.0f} per input byte")
    print(f"    layers: {sp.STANDARD.rounds} = the minimum for width {sp.STANDARD.n}; no extra margin. Params(rounds=36) costs "
          f"{sp.cost(Params(rounds=36))['mults_per_byte']:.0f} per byte")
    for size in (0, 32, 1024):
        t0 = time.time()
        digest(b"a" * size)
        dt = time.time() - t0
        rate = sp.STANDARD.rate_bytes
        perms = len(sp.pad(sp.header(sp.STANDARD, b"", 32) + b"a" * size, rate)) // rate + math.ceil(32 / rate) - 1
        print(f"    {size:5d}-byte input: {perms:3d} permutation calls, {dt * 1000:6.1f} ms in pure Python")


# ------------------------------------------------------------------ BIP-39 demo
def bip39_demo(phrase, passphrase=""):
    print("\n[demo] BIP-39 phrase -> standard BIP-39 seed (PBKDF2) -> v4 digest")
    print("    WARNING: test phrases only -- never a phrase that protects real funds.")
    norm = lambda s: unicodedata.normalize("NFKD", s)
    words = " ".join(norm(phrase).split())
    seed = hashlib.pbkdf2_hmac("sha512", words.encode(), ("mnemonic" + norm(passphrase)).encode(), 2048)
    print(f"    words       : {len(words.split())}")
    print(f"    BIP-39 seed : {seed.hex()[:16]}...{seed.hex()[-16:]}")
    print(f"    v4 digest   : {digest(seed, b'BIP39-Demo|v4').hex()}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--phrase", nargs="+", help="BIP-39 test phrase, with or without quotes")
    ap.add_argument("--passphrase", default="")
    args = ap.parse_args()
    t0 = time.time()
    test_kat()
    test_reference()
    test_structure()
    test_guards()
    test_bijection()
    test_mds(full=args.full)
    test_reduced_rounds()
    if not args.quick:
        test_merge_attack()
    report_cost()
    bip39_demo(" ".join(args.phrase) if args.phrase else
               "abandon abandon abandon abandon abandon abandon abandon abandon abandon abandon abandon about",
               args.passphrase)
    print(f"\n{sum(results)}/{len(results)} checks passed in {time.time() - t0:.0f} s")
    sys.exit(0 if all(results) else 1)

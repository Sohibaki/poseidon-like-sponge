"""PoseidonLikeSponge -- an experimental sponge hash over Z_q, q = 2^61 - 1.

Status: research design. The permutation has had no external cryptanalysis and this
implementation is not constant time. Do not use it for real assets or secret data.

Shape (the optimum found by tools/param_search.py):
    12 lanes = 7 rate lanes (message) + 5 capacity lanes (hidden), 20 full rounds
    one round: add constants -> x^17 -> 12x12 Cauchy matrix
    rate: 7 lanes x 7 bytes = 49 bytes per permutation

Notes:
  * 20 rounds is the minimum that the round-number formulas allow for this width; there
    is no extra margin. For more margin use Params(rounds=36).
  * The minimum number of rounds depends on the state width (see required_rounds).
  * The format version (4) is part of the framing and of the round-constant derivation,
    so digests differ from those of earlier drafts.

security_claims() returns the generic sponge bounds, which assume an ideal permutation.
"""
from __future__ import annotations

import hashlib
import math
from dataclasses import dataclass
from functools import lru_cache
from typing import Dict, List, Tuple

VERSION = 4
STANDARD_Q = (1 << 61) - 1

SECURITY_BITS = 128
MIN_CAPACITY_BITS = 2 * SECURITY_BITS


def select_exponent(q: int) -> int:
    """Smallest odd exponent >= 3 that is coprime to q - 1 (so the S-box is a bijection)."""
    alpha = 3
    while math.gcd(alpha, q - 1) != 1:
        alpha += 2
    return alpha


def required_rounds(t: int, q: int = STANDARD_Q, m: int = SECURITY_BITS) -> int:
    """Minimum number of full rounds for a state of t lanes: the formulas of the Poseidon
    designers' script (hadeshash, calc_round_numbers.py) with R_P = 0, the additional check
    from ePrint 2023/537, and the customary +2 margin.
    alpha = 17 is outside the published tables, so this is an estimate, not a guarantee."""
    alpha = select_exponent(q)
    lg = math.log2(q)
    la2 = math.log(2, alpha)
    statistical = 6 if m <= math.floor(lg - (alpha - 1) / 2.0) * (t + 1) else 10
    interpolation = 1 + math.ceil(la2 * min(m, math.ceil(lg))) + math.ceil(math.log(t, alpha))
    groebner1 = la2 * min(m, lg)
    groebner2 = t - 1 + la2 * min(m / (t + 1), lg / 2)
    groebner3 = (t - 2 + m / (2 * math.log2(alpha))) / (t - 1)
    r = math.ceil(max(statistical, interpolation, groebner1, groebner2, groebner3))
    r += r % 2
    r_temp = t // 3
    while True:
        over = (r - 1) * t + r_temp + r_temp * (r / 2) + alpha
        under = r_temp * (r / 2) + alpha
        if math.ceil(2 * math.log2(math.comb(int(over), int(under)))) >= m:
            return r + 2
        r += 2


@dataclass(frozen=True)
class Params:
    q: int = STANDARD_Q
    rate_lanes: int = 7
    capacity_lanes: int = 5
    lane_bytes: int = 7      # bytes absorbed / squeezed per rate lane
    rounds: int = 20

    @property
    def n(self) -> int:
        return self.rate_lanes + self.capacity_lanes

    @property
    def rate_bytes(self) -> int:
        return self.rate_lanes * self.lane_bytes

    @property
    def capacity_bits(self) -> int:
        return self.capacity_lanes * self.q.bit_length()

    def check_shape(self) -> None:
        """Conditions without which the construction is not well defined."""
        if self.rate_lanes < 1 or self.capacity_lanes < 0:
            raise ValueError("rate_lanes must be >= 1 and capacity_lanes >= 0.")
        if not 1 <= self.rounds <= 255 or self.n > 255 or not 1 <= self.lane_bytes <= 255:
            raise ValueError("rounds, lane count and lane_bytes must fit in one byte each.")
        if (1 << (8 * self.lane_bytes)) > self.q:
            raise ValueError("lane_bytes is too large for this field.")
        if 2 * self.n >= self.q:
            raise ValueError("field too small for the Cauchy matrix.")

    def check_security(self) -> None:
        """Conditions of the standard parameter set; only the tests may bypass them."""
        if self.q != STANDARD_Q:
            raise ValueError("only q = 2^61 - 1 is accepted outside tests.")
        need = required_rounds(self.n)
        if self.rounds < need:
            raise ValueError(f"rounds must be >= {need} for a state of {self.n} lanes.")
        if self.capacity_bits < MIN_CAPACITY_BITS:
            raise ValueError(f"capacity must be >= {MIN_CAPACITY_BITS} bits (5 lanes).")


STANDARD = Params()


def build_cauchy_matrix(n: int, q: int) -> List[List[int]]:
    """Cauchy matrix 1 / (x_i + y_j) with x_i = 1..n and y_j = n+1..2n."""
    return [[pow((i + 1) + (n + 1 + j), -1, q) for j in range(n)] for i in range(n)]


def derive_round_constants(p: Params, alpha: int) -> List[List[int]]:
    """Deterministic (nothing-up-my-sleeve) constants, bound to every parameter."""
    tag = f"PoseidonLikeSponge-v{VERSION}|q={p.q}|n={p.n}|rounds={p.rounds}|alpha={alpha}|const"
    return [
        [
            int.from_bytes(hashlib.sha256(f"{tag}|{layer}|{lane}".encode()).digest(), "big") % p.q
            for lane in range(p.n)
        ]
        for layer in range(p.rounds)
    ]


@lru_cache(maxsize=None)
def tables(p: Params) -> Tuple[int, List[List[int]], List[List[int]]]:
    alpha = select_exponent(p.q)
    return alpha, build_cauchy_matrix(p.n, p.q), derive_round_constants(p, alpha)


def permute(state: List[int], p: Params = STANDARD) -> List[int]:
    """The permutation: in each round, add constants -> x^alpha -> Cauchy matrix."""
    alpha, m, consts = tables(p)
    q, n = p.q, p.n
    x = list(state)
    for c in consts:
        x = [pow((x[i] + c[i]) % q, alpha, q) for i in range(n)]
        x = [sum(m[i][j] * x[j] for j in range(n)) % q for i in range(n)]
    return x


def absorb_block(state: List[int], block: bytes, p: Params = STANDARD) -> List[int]:
    """Add one block into the rate lanes only (0 .. rate_lanes - 1)."""
    s, w = list(state), p.lane_bytes
    for lane in range(p.rate_lanes):
        s[lane] = (s[lane] + int.from_bytes(block[lane * w:(lane + 1) * w], "big")) % p.q
    return s


def pad(data: bytes, rate: int) -> bytes:
    """Injective byte-level pad10*1 padding."""
    out = bytearray(data)
    out.append(0x01)
    while len(out) % rate != rate - 1:
        out.append(0x00)
    out.append(0x80)
    return bytes(out)


def header(p: Params, domain: bytes, digest_bytes: int) -> bytes:
    """Initial frame: version and parameters, digest length, domain length, domain."""
    return (
        bytes([VERSION, p.rounds, p.rate_lanes, p.capacity_lanes, p.lane_bytes])
        + digest_bytes.to_bytes(4, "big")
        + len(domain).to_bytes(2, "big")
        + domain
    )


class PoseidonLikeSponge:
    """Streaming interface in the style of hashlib: update() any number of times, then digest()."""

    def __init__(
        self,
        domain: bytes = b"",
        digest_bytes: int = 32,
        *,
        params: Params = STANDARD,
        unsafe_for_tests: bool = False,
    ) -> None:
        if not isinstance(domain, (bytes, bytearray, memoryview)):
            raise TypeError("domain must be bytes-like.")
        if isinstance(digest_bytes, bool) or not isinstance(digest_bytes, int):
            raise TypeError("digest_bytes must be an int.")
        if not 1 <= digest_bytes < (1 << 32):
            raise ValueError("digest_bytes must be in 1 .. 2^32 - 1.")
        domain = bytes(domain)
        if len(domain) > 0xFFFF:
            raise ValueError("domain is limited to 65535 bytes.")
        params.check_shape()
        if not unsafe_for_tests:
            params.check_security()
        self.params = params
        self.digest_bytes = digest_bytes
        self._state = [0] * params.n
        self._buf = b""
        self._feed(header(params, domain, digest_bytes))

    def _feed(self, data: bytes) -> None:
        p, rate = self.params, self.params.rate_bytes
        buf = self._buf + data
        full = len(buf) - len(buf) % rate
        for off in range(0, full, rate):
            self._state = permute(absorb_block(self._state, buf[off:off + rate], p), p)
        self._buf = buf[full:]

    def update(self, data: bytes) -> "PoseidonLikeSponge":
        if not isinstance(data, (bytes, bytearray, memoryview)):
            raise TypeError("data must be bytes-like (normalise text outside the hash).")
        self._feed(bytes(data))
        return self

    def copy(self) -> "PoseidonLikeSponge":
        other = object.__new__(PoseidonLikeSponge)
        other.params, other.digest_bytes = self.params, self.digest_bytes
        other._state, other._buf = list(self._state), self._buf
        return other

    def digest(self) -> bytes:
        """Return the digest without changing the object (update() may continue afterwards)."""
        p, rate = self.params, self.params.rate_bytes
        state = list(self._state)
        tail = pad(self._buf, rate)
        for off in range(0, len(tail), rate):
            state = permute(absorb_block(state, tail[off:off + rate], p), p)
        bits = 8 * p.lane_bytes
        out = bytearray()
        while True:
            for lane in range(p.rate_lanes):
                # the top lane_bytes bytes of each rate lane; capacity lanes are never read
                out += ((state[lane] << bits) // p.q).to_bytes(p.lane_bytes, "big")
            if len(out) >= self.digest_bytes:
                return bytes(out[:self.digest_bytes])
            state = permute(state, p)

    def hexdigest(self) -> str:
        return self.digest().hex()


def digest(data: bytes, domain: bytes = b"", digest_bytes: int = 32) -> bytes:
    """One-shot hash with the standard parameters."""
    return PoseidonLikeSponge(domain, digest_bytes).update(data).digest()


def security_claims(digest_bytes: int = 32, p: Params = STANDARD) -> Dict[str, int]:
    """Generic sponge bounds. Assumption: the permutation behaves ideally (not proven)."""
    n_bits, half_c = 8 * digest_bytes, p.capacity_bits // 2
    return {
        "capacity_bits": p.capacity_bits,
        "collision_bits": min(n_bits // 2, half_c),
        "preimage_bits_at_least": min(n_bits, half_c),
    }


def cost(p: Params = STANDARD) -> Dict[str, float]:
    """Language-independent cost: modular multiplications per permutation and per byte."""
    alpha = tables(p)[0]
    sbox = alpha.bit_length() - 1 + bin(alpha).count("1") - 1   # squarings + multiplications
    mults = p.rounds * (p.n * sbox + p.n * p.n)
    return {"mults_per_permutation": mults, "mults_per_byte": mults / p.rate_bytes}


if __name__ == "__main__":
    p = STANDARD
    c = security_claims(32)
    k = cost()
    print(f"PoseidonLikeSponge v{VERSION}: q = 2^61 - 1, lanes {p.rate_lanes}+{p.capacity_lanes}, "
          f"rounds {p.rounds}, alpha {tables(p)[0]}, rate {p.rate_bytes} bytes")
    print(f"generic bounds for a 32-byte digest: collision 2^{c['collision_bits']}, "
          f"preimage >= 2^{c['preimage_bits_at_least']} (capacity {c['capacity_bits']} bits)")
    print(f"cost: {k['mults_per_permutation']} multiplications per permutation, {k['mults_per_byte']:.0f} per byte")
    print(f"minimum layers for this width: {required_rounds(p.n)} (this instance uses {p.rounds})")
    print("digest(b'')    =", digest(b"").hex())
    print("digest(b'abc') =", digest(b"abc").hex())

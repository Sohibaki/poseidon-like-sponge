# PoseidonLikeSponge: specification and design notes

Format version 4. This document describes exactly what `poseidon_like_sponge.py` computes and
why each choice was made. Where the two disagree, the code and its test vectors are normative.

## 1. Parameters

| Symbol | Value | Meaning |
|---|---|---|
| q | 2^61 − 1 | prime modulus (Mersenne) |
| r | 7 | rate lanes |
| c | 5 | capacity lanes |
| t | r + c = 12 | state width in lanes |
| b | 7 | bytes absorbed or squeezed per rate lane |
| R | 20 | rounds (all full) |
| α | 17 | S-box exponent: the smallest odd integer ≥ 3 coprime to q − 1 |

The state is a vector of t elements of Z_q. Lanes 0..r−1 are the rate; lanes r..t−1 are the
capacity. The rate is r·b = 49 bytes per permutation call.

## 2. Permutation

For each round ℓ = 0..R−1, applied to the whole state x:

1. x_i ← x_i + C[ℓ][i] (mod q)
2. x_i ← x_i^α (mod q)
3. x ← M·x (mod q)

**Matrix.** M[i][j] = 1 / (x_i + y_j) mod q with x_i = i + 1 and y_j = t + 1 + j, for
i, j = 0..t−1. This is a Cauchy matrix; the x_i are distinct, the y_j are distinct and no
x_i + y_j is zero, so every square submatrix is invertible (MDS). The test suite also checks
all 2,704,155 submatrices directly.

**Round constants.** C[ℓ][i] is the SHA-256 digest, read as a big-endian integer and reduced
mod q, of the ASCII string

```
PoseidonLikeSponge-v4|q=<q>|n=<t>|rounds=<R>|alpha=<α>|const|<ℓ>|<i>
```

with all numbers in decimal. The constants depend on every parameter, so two parameter sets
never share a permutation.

**Order of operations.** Constants are added before the S-box, as in Poseidon, so that the
round-number formulas apply as stated. Note that the first S-box layer is a bijection on each
lane and therefore costs an attacker nothing; the degree argument starts at round 2 (test 7).

## 3. Sponge

**Frame.** The byte string that is absorbed is

```
header ‖ data ‖ padding
header = version(1) ‖ R(1) ‖ r(1) ‖ c(1) ‖ b(1) ‖ digest_bytes(4, big-endian)
         ‖ len(domain)(2, big-endian) ‖ domain
```

with version = 4. The digest length and the domain are bound into the first block, so a shorter
digest is not a prefix of a longer one and (domain, data) pairs cannot be confused. The data
length is not needed, which allows streaming.

**Padding.** Byte-level pad10*1: append 0x01, then 0x00 bytes until the length is one less than
a multiple of the rate, then 0x80. The padding is injective.

**Absorb.** The state starts as all zeros. For each 49-byte block, lane j of the rate
(j = 0..6) is increased by the big-endian integer formed by bytes 7j..7j+6 of the block,
mod q; then the permutation is applied. Capacity lanes are never written.

**Squeeze.** From each rate lane j in order, output the 7-byte big-endian encoding of
⌊state_j · 2^56 / q⌋. If more output is needed, apply the permutation and repeat. Capacity
lanes are never read. The digest is the first `digest_bytes` bytes.

Each output value has 31 or 32 preimages in Z_q, so the output bias is negligible.

## 4. Security claims

All claims are generic sponge bounds and assume that the permutation is indistinguishable from
a random permutation. That assumption is not proven.

| Digest | Collision | Preimage |
|---|---|---|
| 32 bytes | 2^128 | ≥ 2^152 |
| d bytes | min(2^(4d), 2^152) | ≥ min(2^(8d), 2^152) |

The capacity is 5 × 61 = 305 bits. A 256-bit hash is normally expected to offer 256-bit
preimage resistance; this design does not.

## 5. Why these numbers

**Five capacity lanes.** A 128-bit target needs at least 256 bits of capacity; four lanes give
244. Message bytes are never added to, and digest bytes never taken from, the capacity lanes.
The state-merge experiment (test 8) shows on a scaled copy what happens otherwise: with no
capacity lane, full collisions cost 2^8.1 permutation calls; one capacity lane raises the cost
to 2^14.1, as the model predicts.

**Seven bytes per lane.** A lane holds 61 bits, so 7 bytes (56 bits) is the largest whole
number of bytes that fits. A smaller value only lowers the rate.

**Twenty rounds.** `required_rounds(t)` evaluates the formulas of the Poseidon designers'
script with no partial rounds, the additional check of ePrint 2023/537 and the +2 margin:

| Width t | 6–16 | 18 | 20 | 24 | 30 |
|---|---|---|---|---|---|
| Minimum rounds | 20 | 22 | 24 | 28 | 34 |

For t = 12 the binding constraint is the interpolation bound (17 rounds before rounding and
margin). The simple degree test of the test suite needs 16 rounds at full size:
17^(r−1) ≥ q − 1 first holds at r = 16.

**Seven rate lanes.** With the capacity fixed at five lanes and the rounds fixed at their
minimum, cost per byte is R·t·(t + 5) / (7·(t − 5)) multiplications, which is smallest at
t = 12. `tools/param_search.py` confirms this by exhaustive search.

**Guards.** The constructor refuses parameter sets with fewer rounds than `required_rounds(t)`,
with less than 256 bits of capacity, or over another field. Tests may bypass the guards
explicitly to build scaled copies.

## 6. Cost

One S-box is 5 multiplications (four squarings and one multiplication); one round is
12·5 + 12·12 = 204; one permutation is 20·204 = 4,080 multiplications mod q. A 32-byte input
with an empty domain fits in one block and needs one permutation call.

## 7. Known limitations

See the README. In short: no external cryptanalysis, minimum round count, preimage bound of
152 bits, no constant-time implementation, slow in software, not a KDF.

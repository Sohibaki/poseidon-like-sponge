# Security

## Status

PoseidonLikeSponge is an experimental design. It has not been reviewed by anyone outside this
project, and the implementation is a pure Python reference that is not constant time.
It must not be used to protect real assets or secret data.

## Reporting a problem

Attacks, mistakes in the analysis and bugs are all welcome. Because nothing depends on this
code, there is no need for private disclosure: please open an issue, or write to
info@dipistan.org .

Useful reports include a distinguisher or collision for the permutation or the sponge at any
number of rounds, a disagreement between the code and `docs/DESIGN.md`, a parameter set that the
guards accept and should not, and an error in the round-number or cost calculations.

# Divisor Sum Sprint — Fastest Python

[![make.fun](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/cocolats18-svg/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3-entry/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/cocolats18-svg/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3-entry/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Prints sigma(X), the sum of all positive divisors, for up to 128 integers
below 2^62. Small factors are stripped with a single gcd against the
primorial of the primes below 1000, squares are unwound directly, primes
are certified by tiered deterministic Miller-Rabin (the seven-base set for
integers below 2^64), and remaining composites are split with Brent's
Pollard rho using batched gcds. Run as `python3 -P -s main.py`; it reads
the `.in` file in `$MAKEFUN_INPUT_DIR` (default `/input`) and writes the
matching `.out` file in `$MAKEFUN_OUTPUT_DIR` (default `/output`).

# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun bounty](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Vins1206/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Vins1206/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Pure-stdlib Python prime factorer for up to 128 integers below 2^62.
It reads the single `/input/<id>.in` file (via `MAKEFUN_INPUT_DIR` when
set) and writes prime factors, non-decreasing, one line per number, to
`/output/<id>.out` (via `MAKEFUN_OUTPUT_DIR` when set).

Method: strip factors of two by bit tricks, trial-divide by every prime
below 1000 with a single gcd against their primorial, split perfect
squares and cubes directly, test primality with deterministic
Miller-Rabin (bases 2, 7, 61 below 2^32; the seven proven bases for
below 2^64 above that), try a few Fermat steps for close prime pairs,
and split the rest with Pollard's rho (Brent cycle search, batched gcd
every 128 steps, unrolled inner loops). Duplicate inputs are cached.

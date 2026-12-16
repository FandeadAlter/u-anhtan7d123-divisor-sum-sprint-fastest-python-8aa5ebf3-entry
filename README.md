# u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3-entry

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/FandeadAlter/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3-entry/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/FandeadAlter/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3-entry/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Sigma(X) for up to 128 integers below 2^62, built for least CPU time: small factors are stripped with one primorial gcd (primes up to 1000), squares and cubes are shortcut with isqrt and a float cube root, primality is deterministic Miller-Rabin for below 2^64 (Sinclair's 7 bases, so strong pseudoprimes and Carmichael numbers are judged correctly), close-prime products fall to a few Fermat steps, and hard composites go to Pollard-Brent rho with batched gcd — with one Pollard p-1 stage (exponent lcm(1..5000), a single C-level pow) interleaved once rho has run long enough that the smallest factor is probably large. On the public examples it runs the full 128-number case in about 0.10 s including interpreter start on the build machine, and 128 worst-case semiprimes with both factors near 2^31 in about 2.0 s.

## Run it

```sh
python3 -P -s main.py
```

It reads `/input/<id>.in` and writes `/output/<id>.out` (or `$MAKEFUN_INPUT_DIR` / `$MAKEFUN_OUTPUT_DIR`); with no such directory it reads stdin and writes stdout: first line N, then N integers, one divisor sum per line.

---

<sub>Entered on [make.fun](https://make.fun/?ref=me6ajgxn&utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>

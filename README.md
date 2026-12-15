# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/ponorogo/crack-128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/ponorogo/crack-128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Factors batches of up to 128 integers below 2^62 into primes in pure
Python (standard library only), least CPU time wins. `main.py` reads
`/input/<id>.in` — line 1 is N, then N integers — and writes each
number's prime factors in non-decreasing order to `/output/<id>.out`.
Piped through stdin/stdout it works locally too:

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

## How it is fast

- **Small factors in one gcd.** Instead of trial-dividing by all 168
  primes below 1000 in Python, one `math.gcd` against their primorial
  (a C loop) names every distinct small factor at once; the squarefree
  gcd remainder is then factored by trial primes only up to its own
  square root.
- **Primality: tiered Miller-Rabin, then Baillie-PSW.** Residuals
  below 1009^2 are prime outright; mid-size residuals use the
  published 3/4/5/6-base thresholds; large ones use Baillie-PSW
  (strong base-2 test + strong Lucas test with Selfridge
  parameters), deterministic below 2^64 and cheaper in Python than
  seven modular exponentiations.
- **Mid-size factors in one more gcd.** A composite residual gets one
  `math.gcd` against the primorial of the primes in [1009, 10000]
  before any rho search, so a factor in that range is found in C.
- **A measured portfolio for hard composites.** Pollard-Brent rho
  (batch product accumulated eight differences at a time, gcd batch
  growing 64 → 256 as the search lengthens, advance phase unrolled)
  runs capped at a few thousand steps first; then chunked Pollard
  p-1 stages (exponent lcm(1..2000) → lcm(1..5000) → lcm(1..10000),
  one C-level `pow` per chunk) and a Williams p+1 Lucas chain win
  whenever p−1 or p+1 is smooth — often enough at these sizes to
  beat rho's remaining search — with rho resumed exactly where it
  left off between stages.
- **Nearly free shortcuts first:** perfect-square and perfect-cube
  checks, a few Fermat steps for very close prime pairs, trailing
  zeros counted in one step for smooth inputs, and a cache for
  duplicate inputs.

## License

MIT — see [LICENSE](LICENSE).

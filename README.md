# Crack 128 Big Numbers

Prime factorization for integers in the range `2 <= X <= 2^62 - 1` (Python 3.13, standard library only).

## Overview

The program factors each input number using a layered approach:

- **Trial division by small primes**: divides out primes below 1000 first. This quickly removes small factors and handles small inputs.
- **Deterministic Miller-Rabin**: primality is tested with Miller-Rabin using bases `2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37`, which is deterministic for all `n < 2^64`.
- **Perfect-power check**: detects exact powers (`n = b^e`) so prime powers are factored directly instead of stressing rho.
- **Pollard's rho with Brent cycle finding**: composites are split using Pollard-Brent (`f(x)=x^2+c mod n`) with batched GCD updates and backtracking when a batch overshoots. Several parameterizations and a Floyd fallback provide robustness. Factors are recursed until prime.

The implementation depends only on `os`, `sys`, and `math` (CPython `pow(a, d, n)` / `math.gcd` for speed).

## Usage

Input is read from the single `.in` file in `MAKEFUN_INPUT_DIR` (fallback: `/input`).
Line 1 is `N`, followed by `N` integers (one per line).

Output is written to `MAKEFUN_OUTPUT_DIR` (fallback: `/output`) as `<id>.out` for `<id>.in`.
Each output line contains the prime factors of the corresponding number in non-decreasing order, separated by single spaces (factors repeated by multiplicity).

```bash
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 -P -s main.py
```

## License

This repository includes an MIT `LICENSE` file. The code in this workspace is provided under those MIT terms.

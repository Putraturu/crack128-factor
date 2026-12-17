import os
import sys
import math
from math import gcd

# Small-prime sieve and deterministic Miller-Rabin bases for n < 2^64
_MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)

_SMALL_PRIMES = []
def _build_small_primes():
    sieve = bytearray(b"\x01") * 1001
    sieve[0:2] = bytearray(b"\x00\x00")
    for i in range(2, 33):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:1001:step] = bytearray(len(range(start, 1001, step)))
    return [i for i in range(2, 1001) if sieve[i]]

_SMALL_PRIMES = _build_small_primes()
_SMALL_PRIME_SET = set(_SMALL_PRIMES)


# Primality test (trial division + deterministic Miller-Rabin)
def is_prime(n: int) -> bool:
    """Deterministic Miller-Rabin for 64-bit integers (bases valid for n < 2^64)."""
    if n < 2:
        return False
    if n < 1001:
        return n in _SMALL_PRIME_SET
    # trial division by small primes
    for p in _SMALL_PRIMES:
        if n % p == 0:
            return False
        if p * p > n:
            return True
    # Miller-Rabin
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _MR_BASES:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        composite = True
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                composite = False
                break
        if composite:
            return False
    return True


# Perfect-power detection (returns (base, exp) for n == base^exp)
def perfect_power(n: int):
    # returns (base, exp) if n == base^exp, else None
    if n < 4:
        return None
    max_b = n.bit_length()
    # check prime exponents only; include 4? no, prime exponents suffice
    # primes up to 61
    exps = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61]
    for b in exps:
        if b > max_b:
            break
        if b == 2:
            r = math.isqrt(n)
            if r * r == n:
                return (r, 2)
            continue
        r = round(n ** (1.0 / b))
        if r < 2:
            continue
        p = pow(r, b)
        if p < n:
            r1 = r + 1
            p1 = pow(r1, b)
            if p1 == n:
                return (r1, b)
            # sometimes need +2 due to float? rare
            if p1 < n:
                r2 = r1 + 1
                if pow(r2, b) == n:
                    return (r2, b)
        elif p > n:
            r1 = r - 1
            if r1 < 2:
                continue
            p1 = pow(r1, b)
            if p1 == n:
                return (r1, b)
            if p1 > n:
                r2 = r1 - 1
                if r2 >= 2 and pow(r2, b) == n:
                    return (r2, b)
        else:
            return (r, b)
    return None


# Pollard-Brent rho core (one parameterization)
def _brent(n: int, x0: int = 2, c: int = 1) -> int:
    """Attempt to find a nontrivial factor of n via Pollard's rho (Brent's cycle search).

    Uses polynomial f(x) = x^2 + c (mod n), Brent's doubling cycle detection, and
    batched gcd of accumulated differences for speed. If a batch gcd collapses to n,
    it backtracks element-by-element to recover the exact factor.
    Returns a factor (possibly n) for this parameterization.
    """
    x = x0
    g = 1
    q = 1
    xs = 0
    y = 0
    m = 128  # gcd batch size
    l = 1    # Brent range length
    while g == 1:
        y = x
        # Advance x by l steps to define the current cycle range.
        for _ in range(l):
            x = (x * x + c) % n
        k = 0
        while k < l and g == 1:
            xs = x
            # Multiply differences in a batch, then take one gcd.
            lim = min(m, l - k)
            for _ in range(lim):
                x = (x * x + c) % n
                q = (q * abs(y - x)) % n
            g = gcd(q, n)
            k += m
        l <<= 1
    # Backtrack inside a bad batch where the product became 0 mod n.
    if g == n:
        xs2 = xs
        while True:
            xs2 = (xs2 * xs2 + c) % n
            g2 = gcd(abs(y - xs2), n)
            if g2 > 1:
                if g2 != n:
                    g = g2
                break
    return g


# Pollard-Brent rho factor finder with fallbacks
def pollard_brent(n: int) -> int:
    """Find a nontrivial factor of odd composite n using Pollard-Brent rho.

    Tries several (c, x0) parameterizations. Falls back to Floyd's rho for rare
    stubborn cases. Returns d with 1 < d <= n (caller handles the n case).
    """
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    if n % 5 == 0:
        return 5
    # Brent rho attempts with varied polynomial/seed.
    for c in (1, 2, 3, 5, 7, 11, 13):
        for x0 in (2, 3, 5, 7, 11, 13, 17):
            g = _brent(n, x0=x0, c=c)
            if 1 < g < n:
                return g
    # Floyd fallback for rare stubborn cases.
    for c in range(1, 200):
        x = 2
        y = 2
        d = 1
        while d == 1:
            x = (x * x + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            d = gcd(abs(x - y), n)
            if d == n:
                break
        if 1 < d < n:
            return d
    return n


# Recursive factorization into prime factors
def factor(n: int, out: list) -> None:
    if n == 1:
        return
    # Trial division by small primes; early-exit when p*p > remaining cofactor.
    for p in _SMALL_PRIMES:
        if p * p > n:
            break
        while n % p == 0:
            out.append(p)
            n //= p
            if n == 1:
                return
    if n == 1:
        return
    if n < 1001 or is_prime(n):
        out.append(n)
        return
    # perfect power check
    pp = perfect_power(n)
    if pp is not None:
        base, exp = pp
        sub = []
        factor(base, sub)
        for _ in range(exp):
            out.extend(sub)
        return
    # pollard rho
    d = pollard_brent(n)
    if d == n or d == 1:
        out.append(n)
        return
    if d < 0:
        d = -d
    # factor both sides
    a, b = d, n // d
    if a > b:
        a, b = b, a
    factor(a, out)
    factor(b, out)


# Factor one integer and return sorted prime factors
def factor_number(n: int) -> list:
    """Return the prime factors of n in non-decreasing order."""
    out = []
    if n < 2:
        return [n]
    factor(n, out)
    out.sort()
    return out


# Input discovery (MAKEFUN_INPUT_DIR or /input)
def _find_input_file() -> str:
    """Locate the .in test file from MAKEFUN_INPUT_DIR (fallback: /input)."""
    input_dir = os.environ.get('MAKEFUN_INPUT_DIR') or '/input'
    if os.path.isfile(input_dir):
        return input_dir
    # directory: pick the single .in file (or first .in if multiple)
    try:
        names = os.listdir(input_dir)
    except FileNotFoundError:
        return input_dir
    ins = [n for n in names if n.endswith('.in')]
    if ins:
        ins.sort()
        return os.path.join(input_dir, ins[0])
    # fallback: any single file
    names.sort()
    for n in names:
        p = os.path.join(input_dir, n)
        if os.path.isfile(p):
            return p
    raise FileNotFoundError('no input file found in ' + input_dir)


# Output path mapping (MAKEFUN_OUTPUT_DIR or /output)
def _output_path(input_path: str) -> str:
    """Map an input file to the output path under MAKEFUN_OUTPUT_DIR (fallback: /output)."""
    out_dir = os.environ.get('MAKEFUN_OUTPUT_DIR') or '/output'
    base = os.path.basename(input_path)
    name = base[:-3] + '.out' if base.endswith('.in') else base + '.out'
    return os.path.join(out_dir, name)


# Main I/O and per-number factoring loop
def main() -> None:
    in_path = _find_input_file()
    with open(in_path, 'r') as f:
        # read all
        data = f.read()
    # parse integers
    parts = data.replace('\r', ' ').replace('\n', ' ').replace('\t', ' ').split()
    if not parts:
        return
    # first is N
    # but be robust: sometimes N is given, sometimes not? follow spec.
    it = iter(parts)
    try:
        n_count = int(next(it))
    except StopIteration:
        return
    nums = []
    for tok in it:
        if tok:
            nums.append(int(tok))
    # The format is: line 1 = N, then N integers
    # But be defensive: if count matches n_count, good. If nums has n_count+? no.
    # Sometimes the file might include N as first and also exactly N numbers follow.
    if len(nums) == n_count:
        pass
    elif len(nums) == n_count - 1:
        # maybe first number was actually the first X and N was something else? unlikely
        # or maybe N was included in count differently; stick with nums
        pass
    else:
        # if there are more numbers than n_count, take first n_count
        # if fewer, take what we have
        if len(nums) > n_count:
            nums = nums[:n_count]
    # compute (memoize duplicates to avoid repeated factorization work)
    cache = {}
    out_lines = []
    for x in nums:
        line = cache.get(x)
        if line is None:
            line = ' '.join(map(str, factor_number(x)))  # non-decreasing factors
            cache[x] = line
        out_lines.append(line)
    out_path = _output_path(in_path)
    os.makedirs(os.path.dirname(out_path) or '.', exist_ok=True)
    # single buffered write
    with open(out_path, 'w') as f:
        f.write(('\n'.join(out_lines) + '\n') if out_lines else '')


if __name__ == '__main__':
    main()

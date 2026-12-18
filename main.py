import os
from math import gcd, isqrt

# Sieve the primes below 1000 once; their product lets one C-level gcd
# strip every small factor instead of 168 Python trial divisions.
def _small_primes(limit=1000):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit:step] = b"\x00" * ((limit - 1 - start) // step + 1)
    return [i for i in range(limit) if sieve[i]]

_SMALL = _small_primes()
_PRIMORIAL = 1
for _p in _SMALL:
    _PRIMORIAL *= _p

# Pollard p-1 stage-1 exponent: lcm(1..3000), built as the product over
# primes p <= 3000 of the largest power of p not exceeding 3000. The
# checkpoint below feeds it to pow(), which runs entirely in C, so the
# probe costs a fraction of the equivalent rho steps. Roughly a quarter
# of hard semiprimes have a factor whose p-1 is 3000-smooth, and for
# those this single gcd splits n outright.
_PM1_E = 1
for _p in _small_primes(3001):
    _q = _p
    while _q * _p <= 3000:
        _q *= _p
    _PM1_E *= _q

# Deterministic Miller-Rabin base sets, chosen by size tier.
_BASES_32 = (2, 7, 61)
_BASES_MID = (2, 3, 5, 7, 11)
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

def is_prime(n):
    if n < 2:
        return False
    if n < 4294967296:
        bases = _BASES_32
    elif n < 2152302898747:
        bases = _BASES_MID
    else:
        bases = _BASES_64
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True

def rho(n):
    # Pollard's rho with Brent's cycle search; gcd batched every 128 steps
    # so the inner loop is one mulmod and one multiply per step.
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    tried_pm1 = False
    while True:
        y = c + 1
        r = 1
        q = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            if r == 2048 and not tried_pm1:
                # One-shot p-1 checkpoint, taken only once rho has run
                # long enough to prove n is genuinely hard: if neither
                # base splits n, fall through and keep the rho walk
                # exactly where it was instead of restarting.
                tried_pm1 = True
                g = gcd(pow(2, _PM1_E, n) - 1, n)
                if g == n:
                    g = gcd(pow(3, _PM1_E, n) - 1, n)
                if 1 < g < n:
                    return g
                g = 1
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                take = r - k
                if take > 128:
                    take = 128
                for _ in range(take):
                    y = (y * y + c) % n
                    q = (q * (x - y if x >= y else y - x)) % n
                g = gcd(q, n)
                k += take
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys if x >= ys else ys - x, n)
        if g != n:
            return g
        c += 1

_cache = {}

def factor(n):
    hit = _cache.get(n)
    if hit is not None:
        return hit
    out = []
    m = n
    g = gcd(m, _PRIMORIAL)
    if g > 1:
        for p in _SMALL:
            if g % p == 0:
                while m % p == 0:
                    out.append(p)
                    m //= p
                if m == 1:
                    break
    stack = [m] if m > 1 else []
    while stack:
        v = stack.pop()
        if v == 1:
            continue
        if v < 1000000:
            # Every stack value divides the remainder after all prime
            # factors below 1000 were stripped, so a value under
            # 1000**2 cannot be composite: it must itself be prime.
            out.append(v)
            continue
        r = isqrt(v)
        if r * r == v:
            stack.append(r)
            stack.append(r)
            continue
        if is_prime(v):
            out.append(v)
            continue
        d = rho(v)
        stack.append(d)
        stack.append(v // d)
    out.sort()
    _cache[n] = out
    return out

def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    count = nums[0]
    lines = []
    for x in nums[1:1 + count]:
        lines.append(" ".join(map(str, factor(x))))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name.rsplit(".", 1)[0] + ".out"), "w") as fh:
        fh.write("\n".join(lines))
        if lines:
            fh.write("\n")

main()

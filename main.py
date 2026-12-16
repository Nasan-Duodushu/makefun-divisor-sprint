import os
import sys
from math import gcd, isqrt

# One gcd against the primorial of the primes up to 1000 strips every
# small factor in a single C-level call -- cheaper than walking a prime
# table in Python, and it leaves rho only genuinely large factors.
_sieve = bytearray(b"\x01") * 1001
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i:1001:_i] = b"\x00" * ((1000 - _i * _i) // _i + 1)
PRIMES = tuple(i for i in range(1001) if _sieve[i])
PRIMORIAL = 1
for _p in PRIMES:
    PRIMORIAL *= _p
del _sieve, _i, _p

# Deterministic Miller-Rabin bases: the seven-base set that decides every
# integer below 2**64, plus the cheaper triple that decides below 2**32.
BASES_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
BASES_SMALL = (2, 7, 61)


def is_prime(m):
    if m < 2:
        return False
    if m % 2 == 0:
        return m == 2
    d = m - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    top = m - 1
    for a in BASES_SMALL if m < 4294967296 else BASES_BIG:
        a %= m
        if a == 0:
            continue
        x = pow(a, d, m)
        if x == 1 or x == top:
            continue
        for _ in range(s - 1):
            x = x * x % m
            if x == top:
                break
        else:
            return False
    return True


def brent(m):
    """One proper factor of composite m, via Brent's rho search.

    The inner loops are unrolled eight steps at a time and the batch
    product is only reduced modulo m once per unrolled block; both
    measurably cut interpreter overhead in the hot path.  A constant
    whose cycle closes without exposing a factor is abandoned for the
    next one, so numbers crafted against x*x+1 from 2 still split.
    """
    for c in (1, 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        y = 2
        q = 1
        g = 1
        r = 1
        x = ys = 0
        while g == 1 and r <= 1048576:
            x = y
            rem = r
            while rem >= 8:
                y = (y * y + c) % m
                y = (y * y + c) % m
                y = (y * y + c) % m
                y = (y * y + c) % m
                y = (y * y + c) % m
                y = (y * y + c) % m
                y = (y * y + c) % m
                y = (y * y + c) % m
                rem -= 8
            for _ in range(rem):
                y = (y * y + c) % m
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 256 if r - k > 256 else r - k
                rem = lim
                while rem >= 8:
                    y = (y * y + c) % m
                    q *= x - y
                    y = (y * y + c) % m
                    q *= x - y
                    y = (y * y + c) % m
                    q *= x - y
                    y = (y * y + c) % m
                    q *= x - y
                    y = (y * y + c) % m
                    q *= x - y
                    y = (y * y + c) % m
                    q *= x - y
                    y = (y * y + c) % m
                    q *= x - y
                    y = (y * y + c) % m
                    q *= x - y
                    q %= m
                    rem -= 8
                for _ in range(rem):
                    y = (y * y + c) % m
                    q = q * (x - y) % m
                g = gcd(q, m)
                k += 256
            r <<= 1
        if g == m:
            # The batch swallowed both factors (or the cycle closed):
            # replay it one step at a time to isolate a single factor.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % m
                g = gcd(x - ys, m)
        if 1 < g < m:
            return g
    raise ArithmeticError("could not split %d" % m)


def sigma_of(x):
    """Sum of all positive divisors of x, from its prime factorisation."""
    result = 1
    m = x
    g = gcd(m, PRIMORIAL)
    if g > 1:
        # g is the squarefree kernel of m's small factors.  Peel its
        # prime factors off in order; once p*p passes what is left of
        # g, that remainder is itself prime.
        rem = g
        for p in PRIMES:
            if p * p > rem:
                break
            if rem % p == 0:
                rem //= p
                term = 1
                power = 1
                while m % p == 0:
                    m //= p
                    power *= p
                    term += power
                result *= term
                if rem == 1:
                    break
        if rem > 1:
            term = 1
            power = 1
            while m % rem == 0:
                m //= rem
                power *= rem
                term += power
            result *= term
        if m == 1:
            return result
    if m < 1018081:
        # No prime factor up to 1000 and m < 1009**2: m is prime.
        return result * (m + 1)

    factors = {}
    stack = [m]
    while stack:
        v = stack.pop()
        if v == 1:
            continue
        root = isqrt(v)
        if root * root == v:
            stack.append(root)
            stack.append(root)
            continue
        if is_prime(v):
            factors[v] = factors.get(v, 0) + 1
            continue
        # A prime cube would make rho walk sqrt(p) steps; the float
        # cube root is within a couple of units at this size, and the
        # exact check below keeps the shortcut honest.
        cand = round(v ** (1.0 / 3.0))
        split = None
        for t in (cand - 2, cand - 1, cand, cand + 1, cand + 2):
            if t > 1 and t * t * t == v:
                split = t
                break
        if split is not None:
            stack.append(split)
            stack.append(split * split)
            continue
        d = brent(v)
        stack.append(d)
        stack.append(v // d)
    for prime, exp in factors.items():
        if exp == 1:
            result *= prime + 1
        else:
            result *= (prime ** (exp + 1) - 1) // (prime - 1)
    return result


def main():
    in_path = None
    try:
        for name in os.listdir("/input"):
            if name.endswith(".in"):
                in_path = "/input/" + name
                break
    except OSError:
        in_path = None
    if in_path is not None:
        with open(in_path, "rb") as fh:
            data = fh.read()
    else:
        data = sys.stdin.buffer.read()
    nums = data.split()
    if not nums:
        return
    count = int(nums[0])
    cache = {}
    out = []
    append = out.append
    for token in nums[1:1 + count]:
        x = int(token)
        ans = cache.get(x)
        if ans is None:
            ans = sigma_of(x)
            cache[x] = ans
        append(str(ans))
    text = "\n".join(out) + "\n"
    if in_path is not None:
        out_path = "/output/" + os.path.basename(in_path)[:-3] + ".out"
        try:
            os.makedirs("/output", exist_ok=True)
        except OSError:
            pass
        with open(out_path, "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()

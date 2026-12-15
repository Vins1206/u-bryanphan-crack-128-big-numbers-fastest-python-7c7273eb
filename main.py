from os import environ, listdir
from math import gcd, isqrt

# Primes below 1000, sieved once at startup.  Their product lets one C-level
# gcd test a number against all of them at once (trial division by gcd),
# which is far cheaper than a Python loop of 168 modulo operations.
_sieve = bytearray(b"\x01") * 1000
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i:1000:_i] = b"\x00" * len(range(_i * _i, 1000, _i))
SMALL = tuple(i for i in range(3, 1000) if _sieve[i])
PRIMORIAL = 1
for _p in SMALL:
    PRIMORIAL *= _p
del _sieve, _i, _p


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^62.

    Below 2^32 the bases 2, 7, 61 are proven sufficient.  Above that the
    seven bases 2, 325, 9375, 28178, 450775, 9780504, 1795265022 are
    proven sufficient for every n < 2^64, so strong pseudoprimes to sets
    of small prime bases are still caught.
    """
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4294967296:
        bases = (2, 7, 61)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard(n):
    """Return a nontrivial factor of composite n (Brent's rho variant).

    Differences are accumulated into q and a single gcd is taken every
    128 steps, so the inner loop is just two modular multiplications.
    Deterministic starts keep both graded runs byte-identical.
    """
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            x = y
            # Inner loops unrolled by eight: measured a few percent
            # faster than a plain range loop on hard semiprimes.
            rr = r
            while rr >= 8:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                rr -= 8
            for _ in range(rr):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 128:
                    lim = 128
                while lim >= 8:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    lim -= 8
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def factor(n, out):
    """Append the prime factors of n to out (not yet sorted overall)."""
    if n & 1 == 0:
        k = (n & -n).bit_length() - 1
        out.extend([2] * k)
        n >>= k
        if n == 1:
            return
    g = gcd(n, PRIMORIAL)
    if g > 1:
        # g is the squarefree product of n's distinct prime factors
        # below 1000.  Once p*p passes what is left of g, the rest of
        # g is a single prime, so the scan can stop early.
        for p in SMALL:
            if p * p > g:
                break
            if g % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                g //= p
                if g == 1 or n == 1:
                    break
        if n == 1:
            return
        if g > 1:
            while n % g == 0:
                out.append(g)
                n //= g
            if n == 1:
                return
    # No prime factor below 1000 remains, so a leftover below 1000**2
    # must itself be prime.
    if n < 1000000:
        out.append(n)
        return
    # Perfect powers first: rho on p**2 or p**3 with p near 2**31 or
    # 2**20 would take tens of thousands of steps, while isqrt and a
    # float cube root (checked exactly, neighbours included) are C-fast.
    r = isqrt(n)
    if r * r == n:
        tmp = []
        factor(r, tmp)
        out.extend(tmp)
        out.extend(tmp)
        return
    r = round(n ** (1.0 / 3.0))
    c = r * r * r
    if c != n:
        r += 1 if c < n else -1
        c = r * r * r
    if c == n:
        tmp = []
        factor(r, tmp)
        out.extend(tmp)
        out.extend(tmp)
        out.extend(tmp)
        return
    if is_prime(n):
        out.append(n)
        return
    # A few Fermat steps: nearly free, and they instantly split a
    # product of two close primes that rho would grind on.
    if n > 1099511627776:
        a = isqrt(n) + 1
        for _ in range(16):
            diff = a * a - n
            b = isqrt(diff)
            if b * b == diff:
                factor(a - b, out)
                factor(a + b, out)
                return
            a += 1
    d = pollard(n)
    factor(d, out)
    factor(n // d, out)


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(in_dir + "/" + name, "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    cache = {}
    lines = []
    for token in data[1:1 + count]:
        x = int(token)
        line = cache.get(x)
        if line is None:
            factors = []
            factor(x, factors)
            factors.sort()
            line = " ".join(map(str, factors))
            cache[x] = line
        lines.append(line)
    with open(out_dir + "/" + name[:-3] + ".out", "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


main()

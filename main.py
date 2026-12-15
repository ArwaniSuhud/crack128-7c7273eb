import os
from math import gcd, isqrt, prod

# Sieve the primes up to 5000 once.  The product of those up to 1000
# lets one C-level gcd strip every small prime factor of a number at
# a stroke; the rest feed the smooth-exponent attempts in rho().
_sieve = bytearray(b"\x01") * 5001
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 71):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\x00" * len(_sieve[_i * _i :: _i])
PRIMES_5000 = [i for i in range(2, 5001) if _sieve[i]]
PRIMES = PRIMES_5000[:168]
PRIMORIAL = prod(PRIMES)
del _sieve, _i

_SMOOTH = {}


def smooth_exponent(limit):
    """lcm(1..limit): a multiple of every limit-smooth integer."""
    value = _SMOOTH.get(limit)
    if value is None:
        value = 1
        for q in PRIMES_5000:
            if q > limit:
                break
            power = q
            while power * q <= limit:
                power *= q
            value *= power
        _SMOOTH[limit] = value
    return value


def algebraic_factor(n):
    """Staged Pollard p-1 attempt, exponentiating in C through pow().

    The exponent grows through lcm(1..1000), lcm(1..3000) and
    lcm(1..5000), each stage raising the previous value by the ratio
    of the exponents, so a factor whose p - 1 is smooth at an early
    stage is caught without paying for the later stages.  A gcd of n
    means both factors qualified at that stage; other bases may then
    still separate them.
    """
    a = 2
    previous = 1
    for limit in (1000, 3000, 5000):
        exponent = smooth_exponent(limit)
        a = pow(a, exponent // previous, n)
        previous = exponent
        g = gcd(a - 1, n)
        if 1 < g < n:
            return g
        if g == n:
            for base in (3, 5, 7):
                g = gcd(pow(base, exponent, n) - 1, n)
                if 1 < g < n:
                    return g
            return None
    return None


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2**64.

    Small n use the first prime bases (proven thresholds); larger n use
    the known seven-base set that decides every n below 2**64.
    """
    if n < 2:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 2047:
        bases = (2,)
    elif n < 1373653:
        bases = (2, 3)
    elif n < 9080191:
        bases = (31, 73)
    elif n < 25326001:
        bases = (2, 3, 5)
    elif n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
        a %= n
        if a == 0:
            continue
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


def rho(n):
    """Pollard's rho with Brent's cycle search; n odd composite.

    The tortoise teleports to the hare at each power-of-two block and
    differences against it are batched 64 at a time into one product,
    so a single gcd tests the whole batch.  The inner loop is
    unrolled by eight and the product reduced after each block.
    """
    c = 1
    tried_algebraic = False
    while True:
        y = 2
        r = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            if r == 8192 and not tried_algebraic:
                # No factor in the first 16383 steps: the smallest
                # factor is probably large, so a smooth p - 1 attempt
                # is worth its C-level exponentiations before the
                # remaining rho steps.
                tried_algebraic = True
                d = algebraic_factor(n)
                if d is not None:
                    return d
            x = y
            k = 0
            while k < r and g == 1:
                ys = y
                batch = r - k
                if batch > 64:
                    batch = 64
                q = 1
                i = batch
                while i >= 8:
                    y = (y * y + c) % n
                    q *= y - x
                    y = (y * y + c) % n
                    q *= y - x
                    y = (y * y + c) % n
                    q *= y - x
                    y = (y * y + c) % n
                    q *= y - x
                    y = (y * y + c) % n
                    q *= y - x
                    y = (y * y + c) % n
                    q *= y - x
                    y = (y * y + c) % n
                    q *= y - x
                    y = (y * y + c) % n
                    q = q * (y - x) % n
                    i -= 8
                while i:
                    y = (y * y + c) % n
                    q = q * (y - x) % n
                    i -= 1
                g = gcd(q, n)
                k += batch
            r <<= 1
        if g == n:
            # The batch caught both factors (or a repeat): replay it
            # one step at a time to isolate a single factor.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(ys - x, n)
        if g != n:
            return g
        c += 1


def factor(n):
    out = []
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in PRIMES:
            if g == 1:
                break
            if p * p > g:
                # What is left of g is a single prime.
                while n % g == 0:
                    out.append(g)
                    n //= g
                g = 1
                break
            if g % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                g //= p
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if m <= 1000000:
            # No prime factor at most 1000 survives the strip above,
            # and 1009 * 1009 > 1000000, so m itself is prime.
            out.append(m)
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        c = round(m ** (1 / 3))
        if c > 1 and c * c * c == m:
            stack.append(c)
            stack.append(c)
            stack.append(c)
            continue
        if (c + 1) * (c + 1) * (c + 1) == m:
            c += 1
            stack.append(c)
            stack.append(c)
            stack.append(c)
            continue
        if is_prime(m):
            out.append(m)
            continue
        d = rho(m)
        stack.append(d)
        stack.append(m // d)
    out.sort()
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = [name for name in os.listdir(in_dir) if name.endswith(".in")]
    if not names:
        names = os.listdir(in_dir)
    name = names[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    numbers = []
    if data:
        count = int(data[0])
        numbers = [int(tok) for tok in data[1 : 1 + count]]
    cache = {}
    lines = []
    for value in numbers:
        line = cache.get(value)
        if line is None:
            line = " ".join(map(str, factor(value)))
            cache[value] = line
        lines.append(line)
    stem = name[:-3] if name.endswith(".in") else name
    out_path = os.path.join(out_dir, stem + ".out")
    with open(out_path, "w") as fh:
        if lines:
            fh.write("\n".join(lines))
            fh.write("\n")
    os.chmod(out_path, 0o644)


if __name__ == "__main__":
    main()

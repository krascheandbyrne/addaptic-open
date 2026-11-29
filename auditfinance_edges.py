#!/usr/bin/env python3
"""The finance audit's hard cases: near rounding boundaries, other bases, every mode.

Where auditfinance.py throws random cases at the engine, most of which lie
nowhere near a place their rounding changes, this builds cases that do, and
asks of each answer whether it is the correctly rounded value -- in bases 2,
7, 10, 12 and 16, and in every rounding mode a host can set.

**Near a boundary, by construction.** Choose the answer first -- half a unit
past a value, or a whole unit, give or take b^-(places+k) for depths k from 3
to 60, or exactly on it -- then work out an operand that makes it the answer
exactly. With a whole number of periods and a rate that ends in the base,
every value in the annuity's equation ends too, so the operand is a number
the engine can be given:

  pv       from the future value, which is linear in it
  pmt      the same
  fv       from the present value, when 1 + i is a ratio of the base's primes,
           so that dividing by (1 + i)^n ends as well
  rate     the future value from a chosen rate (base ten, where a percent ends)
  npv      the flow at time nought, at such a rate
  accrued  the coupon, with settlement half way through the period

**Exact references.** Those answers, and the annuity's and the NPV's in the
random cases of other bases, are fractions, worked exactly with Python's
Fraction and rounded exactly in the base and mode -- ties too. The rest (the
number of periods, a rate, a bond's price and yield) are worked in decimal
far past the answer's places and set aside when too close to call.

    python3 auditfinance_edges.py build/auditfinance [--cases 3000] [--seed 1]
"""

import argparse
import math
import random
import subprocess
import sys
from decimal import Decimal, localcontext
from fractions import Fraction

import auditfinance as af

BASES = [2, 7, 10, 12, 16]
PRIMES = {2: [2], 7: [7], 10: [2, 5], 12: [2, 3], 16: [2]}
HALF_MODES = ["half_up", "half_even", "half_down", "half_odd"]
# truncate is the engine's own: SetRoundingMode takes it for the default, half-even
DIRECTED_MODES = ["down", "up", "ceiling", "floor"]
MODES = HALF_MODES + DIRECTED_MODES


# ---------------------------------------------------------------- numbers in a base

def digit_char(d, base):
    if d < 10:
        return str(d)
    if base == 12:
        return "D" if d == 10 else "E"
    return "ABCDEF"[d - 10]


def digit_value(c, base):
    if c.isdigit():
        return int(c)
    if base == 12 and c in "DE":
        return 10 if c == "D" else 11
    return "ABCDEF".index(c.upper()) + 10


def to_base(x, base):
    """A fraction that ends in the base, written out exactly."""
    x = Fraction(x)
    sign = "-" if x < 0 else ""
    x = abs(x)
    whole = x.numerator // x.denominator
    rest = x - whole
    digits = ""
    while whole:
        whole, d = divmod(whole, base)
        digits = digit_char(d, base) + digits
    digits = digits or "0"
    places = ""
    count = 0
    while rest:
        rest *= base
        d = rest.numerator // rest.denominator
        places += digit_char(d, base)
        rest -= d
        count += 1
        if count > 20000:
            raise ValueError("does not end in base %d" % base)
    return sign + digits + ("." + places if places else "")


def from_base(text, base):
    text = text.strip()
    sign = -1 if text.startswith("-") else 1
    text = text.lstrip("-")
    whole, _, frac = text.partition(".")
    value = Fraction(0)
    for c in whole:
        value = value * base + digit_value(c, base)
    scale = Fraction(1)
    for c in frac:
        scale /= base
        value += digit_value(c, base) * scale
    return sign * value


def as_decimal(x):
    x = Fraction(x)
    return Decimal(x.numerator) / Decimal(x.denominator)


# ---------------------------------------------------------------- rounding

def round_exact(x, places, base, mode):
    """x rounded at places of the base in the mode, exactly. Ties are broken as the engine
    breaks them, on the size: half-even and half-odd by the last digit's parity, which in an
    odd base is not the parity of the number of units."""
    x = Fraction(x)
    scale = Fraction(base) ** places
    n = x * scale
    if mode in HALF_MODES:
        a = abs(n)
        m = math.floor(a)
        frac = a - m
        if frac > Fraction(1, 2):
            m += 1
        elif frac == Fraction(1, 2):
            odd = (m % base) % 2 == 1
            if mode == "half_up" or (mode == "half_even" and odd) or (mode == "half_odd" and not odd):
                m += 1
        return (m if n >= 0 else -m) / scale
    low = math.floor(n)
    if n == low:
        k = low
    elif mode == "floor":
        k = low
    elif mode == "ceiling":
        k = low + 1
    elif mode in ("down", "truncate"):
        k = low if x > 0 else low + 1
    else:  # up
        k = low + 1 if x > 0 else low
    return Fraction(k) / scale


def too_close(x, places, base, mode, margin):
    """Whether an approximate x lies within margin units of where its rounding changes."""
    n = Fraction(x) * Fraction(base) ** places
    frac = n - math.floor(n)
    if mode in HALF_MODES:
        return abs(frac - Fraction(1, 2)) < margin
    return min(frac, 1 - frac) < margin


# ---------------------------------------------------------------- making values

def terminating(rng, base, whole_digits, places, sign=None):
    value = Fraction(rng.randint(0, base ** (whole_digits + places)), base ** places)
    sign = sign if sign is not None else rng.choice([1, -1])
    return sign * value


def ratio_of_primes(rng, base):
    """u / v near one, u and v products of the base's primes: its reciprocal ends too."""
    while True:
        u = v = 1
        for p in PRIMES[base]:
            u *= p ** rng.randint(0, 3)
            v *= p ** rng.randint(0, 3)
        r = Fraction(u, v)
        # Base 7 has one prime, so its only choices near one are 7 and 1/7...
        if Fraction(1, 8) <= r <= 8 and r != 1:
            return r


def small_rate(rng, base):
    """i = j / b^k: a rate per period that ends, so its powers end."""
    k = rng.randint(1, 3)
    j = rng.randint(1, max(1, int(base ** k * 0.2)))
    return Fraction(j, base ** k) * rng.choice([1, 1, 1, -1])


def near(rng, places, base, mode, depth):
    """A value of a few whole digits within b^-(places+depth) of where rounding in the mode
    changes -- a half for the half modes, a place for the directed ones -- or exactly on it."""
    unit = Fraction(1, base ** places)
    y = terminating(rng, base, 3, places)
    edge = y + (unit / 2 if mode in HALF_MODES else 0)
    nudge = rng.choice([-1, 0, 1]) * Fraction(1, base ** (places + depth))
    target = edge + nudge
    # Cut to an ending value, b^-(places+depth+2) below: an odd base's half
    #   does not end, and so is approached rather than met...
    fine = Fraction(1, base ** (places + depth + 2))
    return math.floor(target / fine) * fine


def growth(i, n):
    return (1 + i) ** n


def annuity(i, n):
    """((1 + i)^n - 1) / i, exactly: n at a rate of nought."""
    return Fraction(n) if i == 0 else (growth(i, n) - 1) / i


# ---------------------------------------------------------------- cases

class Case:
    def __init__(self, kind, line, check):
        self.kind, self.line, self.check = kind, line, check


def exact_check(want, base, parts=1):
    def check(got):
        if got.startswith("ERR"):
            return False, "want %s" % (" ".join(to_base(w, base) for w in want))
        pieces = got.split()
        if len(pieces) != len(want):
            return False, "want %s" % (" ".join(to_base(w, base) for w in want))
        ok = all(from_base(g, base) == w for g, w in zip(pieces, want))
        return ok, "want %s" % (" ".join(to_base(w, base) for w in want))
    return check


def prefix(base, mode):
    return "b=%d m=%s" % (base, mode)


def near_tvm(rng):
    base = rng.choice(BASES)
    mode = rng.choice(MODES)
    places = rng.choice([0, 1, 2, 3, 6, 12])
    depth = rng.choice([3, 5, 10, 20, 40, 60])
    timing = rng.choice(["end", "begin"])
    s = 1 if timing == "begin" else 0
    n = rng.randint(1, 24)
    kind = rng.choice(["pv", "pmt", "fv"])
    if kind == "fv":
        i = ratio_of_primes(rng, base) - 1
    else:
        i = small_rate(rng, base)
    rate = 100 * i
    factor = 1 + i * s
    P = growth(i, n)
    S = annuity(i, n)
    target = near(rng, places, base, mode, depth)
    if kind == "pv":
        pmt = terminating(rng, base, 3, 2)
        fv = -(target * P + pmt * factor * S)
        ops = (n, rate, pmt, fv)
    elif kind == "pmt":
        pv = terminating(rng, base, 4, 2)
        fv = -(pv * P + target * factor * S)
        ops = (n, rate, pv, fv)
    else:
        pmt = terminating(rng, base, 3, 2)
        pv = -(target + pmt * factor * S) / P
        ops = (n, rate, pv, pmt)
    line = "%s %s %d %s %s" % (prefix(base, mode), kind, places, timing, " ".join(to_base(x, base) for x in ops))
    want = round_exact(target, places, base, mode)
    return Case("near %s" % kind, line, exact_check([want], base))


def near_rate(rng):
    base, mode = 10, rng.choice(MODES)
    places = rng.choice([0, 1, 2, 4, 8])
    depth = rng.choice([3, 5, 10, 20, 40])
    timing = rng.choice(["end", "begin"])
    s = 1 if timing == "begin" else 0
    n = rng.randint(1, 30)
    while True:
        target = near(rng, places, base, mode, depth)
        target = Fraction(abs(target.numerator) % (40 * target.denominator), target.denominator)
        if target <= 0:
            continue
        i = target / 100
        pv = terminating(rng, base, 4, 2, 1)
        pmt = -terminating(rng, base, 3, 2, 1) - pv * i
        fv = -(pv * growth(i, n) + pmt * (1 + i * s) * annuity(i, n))
        if fv <= 0:
            break
    line = "%s rate %d %s %s" % (prefix(base, mode), places, timing, " ".join(to_base(x, base) for x in (n, pv, pmt, fv)))
    return Case("near rate", line, exact_check([round_exact(target, places, base, mode)], base))


def near_npv(rng):
    base = rng.choice(BASES)
    mode = rng.choice(MODES)
    places = rng.choice([0, 1, 2, 4, 8])
    depth = rng.choice([3, 5, 10, 20, 40])
    one_plus_i = ratio_of_primes(rng, base)
    rate = 100 * (one_plus_i - 1)
    d = 1 / one_plus_i
    flows, t, total = [], 1, Fraction(0)
    for _ in range(rng.randint(1, 4)):
        cf = terminating(rng, base, 3, 2)
        count = rng.randint(1, 5)
        flows.append((cf, count))
        for _ in range(count):
            total += cf * d ** t
            t += 1
    target = near(rng, places, base, mode, depth)
    cf0 = target - total
    text = ",".join([to_base(cf0, base)] + ["%s*%d" % (to_base(cf, base), count) for cf, count in flows])
    line = "%s npv %d %s %s" % (prefix(base, mode), places, to_base(rate, base), text)
    return Case("near npv", line, exact_check([round_exact(target, places, base, mode)], base))


def near_npv_open(rng):
    """NPV on a boundary at a rate whose discount does not end: each flow c (1 + i)^t, worth
    exactly c at time nought, so the value ends while every term of its sum does not."""
    base = rng.choice(BASES)
    mode = rng.choice(MODES)
    places = rng.choice([0, 1, 2, 4, 8])
    depth = rng.choice([3, 5, 10, 20, 40])
    i = abs(small_rate(rng, base))
    target = near(rng, places, base, mode, depth)
    worths = [terminating(rng, base, 3, 2) for _ in range(rng.randint(1, 8))]
    cf0 = target - sum(worths)
    flows = [to_base(cf0, base)] + [to_base(c * (1 + i) ** (t + 1), base) for t, c in enumerate(worths)]
    line = "%s npv %d %s %s" % (prefix(base, mode), places, to_base(100 * i, base), ",".join(flows))
    return Case("near npv open", line, exact_check([round_exact(target, places, base, mode)], base))


def near_irr(rng):
    """A rate of return on a boundary, the flows built from it exactly (base ten, where a percent ends)."""
    base, mode = 10, rng.choice(MODES)
    places = rng.choice([0, 1, 2, 4, 8])
    depth = rng.choice([3, 5, 10, 20, 40])
    target = near(rng, places, base, mode, depth)
    target = Fraction(abs(target.numerator) % (40 * target.denominator), target.denominator)
    if target <= 0:
        return None
    i = target / 100
    worths = [terminating(rng, base, 3, 2, 1) for _ in range(rng.randint(1, 6))]
    flows = [-sum(worths)] + [c * (1 + i) ** (t + 1) for t, c in enumerate(worths)]
    line = "%s irr %d %s" % (prefix(base, mode), places, ",".join(to_base(f, base) for f in flows))
    return Case("near irr", line, exact_check([round_exact(target, places, base, mode)], base))


# Rates of return whose discount 1 / (1 + r) ends, and so whose flows do...
SEVERAL = [Fraction(-50), Fraction(-75, 2), Fraction(-20), Fraction(25), Fraction(225, 4), Fraction(60),
           Fraction(100), Fraction(150), Fraction(300)]


def several_irr(rng):
    """Flows c (d - d1)(d - d2)..., with two or three rates of return, and a guess clearly nearer
    one of them -- at least half as far again from every other -- which is the answer."""
    mode = rng.choice(MODES)
    places = rng.choice([0, 1, 2, 4, 8])
    rates = rng.sample(SEVERAL, rng.choice([2, 2, 3]))
    guess = Fraction(rng.randint(-950, 3500), 10)
    by_distance = sorted(rates, key=lambda r: abs(r - guess))
    if abs(by_distance[1] - guess) < Fraction(3, 2) * abs(by_distance[0] - guess):
        return None
    poly = [terminating(rng, 10, 2, 0) or Fraction(1)]       # coefficients of d^0, d^1, ...
    for r in rates:
        d = 1 / (1 + r / 100)
        poly = [(poly[k - 1] if k > 0 else 0) - d * (poly[k] if k < len(poly) else 0) for k in range(len(poly) + 1)]
    line = "%s irr %d %s %s" % (prefix(10, mode), places, ",".join(to_base(c, 10) for c in poly), to_base(guess, 10))
    return Case("several irr", line, exact_check([round_exact(by_distance[0], places, 10, mode)], 10))


def near_accrued(rng):
    base = rng.choice(BASES)
    mode = rng.choice(MODES)
    places = rng.choice([0, 1, 2, 4, 8])
    depth = rng.choice([3, 5, 10, 20])
    frequency = rng.choice([1, 2, 4, 12])
    e = 2 * rng.randint(14, 183)
    dsc = e // 2
    target = abs(near(rng, places, base, mode, depth))
    coupon = target * 2 * frequency
    yld = terminating(rng, base, 1, 2, 1)
    periods = rng.randint(1, 40)
    line = "%s bond %d %s %s %s %d %d %s %s" % (prefix(base, mode), places, to_base(yld, base), to_base(coupon, base),
                                               to_base(100, base), frequency, periods, to_base(dsc, base), to_base(e, base))
    want = round_exact(target, places, base, mode)

    def check(got):
        pieces = got.split()
        if len(pieces) != 2 or got.startswith("ERR"):
            return False, "want accrued %s" % to_base(want, base)
        return from_base(pieces[1], base) == want, "want accrued %s" % to_base(want, base)
    return Case("near accrued", line, check)


def random_exact(rng):
    """The annuity's closed forms and NPV in any base and mode, referenced exactly."""
    base = rng.choice(BASES)
    mode = rng.choice(MODES)
    places = rng.choice([0, 1, 2, 4, 8, 16])
    kind = rng.choice(["pv", "pmt", "fv", "npv", "irr", "amort"])
    timing = rng.choice(["end", "begin"])
    s = 1 if timing == "begin" else 0
    if kind in ("pv", "pmt", "fv"):
        n = rng.randint(1, 24)
        i = small_rate(rng, base)
        P, S, factor = growth(i, n), annuity(i, n), 1 + i * s
        a, b = terminating(rng, base, 4, 2), terminating(rng, base, 4, 2)
        if kind == "pv":
            want = -(b + a * factor * S) / P            # a = pmt, b = fv
        elif kind == "fv":
            want = -(a * P + b * factor * S)            # a = pv, b = pmt
        else:
            want = -(a * P + b) / (factor * S)          # a = pv, b = fv
        line = "%s %s %d %s %s" % (prefix(base, mode), kind, places, timing,
                                   " ".join(to_base(x, base) for x in (n, 100 * i, a, b)))
        return Case("exact %s" % kind, line, exact_check([round_exact(want, places, base, mode)], base))
    if kind in ("npv", "irr"):
        one_plus_i = ratio_of_primes(rng, base)
        d = 1 / one_plus_i
        flows, t, total = [], 1, Fraction(0)
        for _ in range(rng.randint(1, 4)):
            cf = terminating(rng, base, 3, 2, 1) or Fraction(1)   # all noughts have every rate
            count = rng.randint(1, 5)
            flows.append((cf, count))
            for _ in range(count):
                total += cf * d ** t
                t += 1
        rate = 100 * (one_plus_i - 1)
        if kind == "npv":
            cf0 = terminating(rng, base, 4, 2)
            text = ",".join([to_base(cf0, base)] + ["%s*%d" % (to_base(cf, base), c) for cf, c in flows])
            line = "%s npv %d %s %s" % (prefix(base, mode), places, to_base(rate, base), text)
            return Case("exact npv", line, exact_check([round_exact(cf0 + total, places, base, mode)], base))
        cf0 = -total                                     # the rate of return is exactly rate
        text = ",".join([to_base(cf0, base)] + ["%s*%d" % (to_base(cf, base), c) for cf, c in flows])
        line = "%s irr %d %s" % (prefix(base, mode), places, text)
        return Case("exact irr", line, exact_check([round_exact(rate, places, base, mode)], base))
    # Amortisation: each period's interest rounded in the mode, at the quantum's places.
    i = abs(small_rate(rng, base))
    q = rng.choice([0, 1, 2, 3])
    balance = terminating(rng, base, 5, q, 1)
    pmt = -terminating(rng, base, 4, q, 1)
    first = rng.choice([1, 1, rng.randint(1, 40)])
    payments = rng.randint(0, 30)
    owed, paid_i, paid_p = balance, Fraction(0), Fraction(0)
    for k in range(first, first + payments):
        interest = Fraction(0) if (timing == "begin" and k == 1) else round_exact(-owed * i, q, base, mode)
        principal = pmt - interest
        owed += principal
        paid_i += interest
        paid_p += principal
    quantum = to_base(Fraction(1, base ** q), base)
    line = "%s amort %d %s %s %s %s %d %d %s" % (prefix(base, mode), max(places, 4), timing, to_base(100 * i, base),
                                                to_base(balance, base), to_base(pmt, base), first, payments, quantum)
    return Case("exact amort", line, exact_check([paid_i, paid_p, owed], base))


def random_approximate(rng):
    """The number of periods, a rate, a bond's price and yield, in any base and mode."""
    base = rng.choice(BASES)
    mode = rng.choice(MODES)
    places = rng.choice([0, 1, 2, 4, 8, 16])
    kind = rng.choice(["n", "rate", "bond", "yield"])
    timing = rng.choice(["end", "begin"])
    if kind in ("n", "rate"):
        n = rng.randint(1, 120)
        i = abs(small_rate(rng, base))
        pv = terminating(rng, base, 4, 2, 1)
        pmt = -(terminating(rng, base, 3, 2, 1) + pv * i)
        fv = Fraction(0) if rng.random() < 0.6 else -terminating(rng, base, 3, 2, 1)
        ops = (100 * i, pv, pmt, fv) if kind == "n" else (n, pv, pmt, fv)
    else:
        frequency = rng.choice([1, 2, 4, 12])
        periods = rng.choice([1, rng.randint(2, 40)])
        e = rng.randint(28, 366)
        dsc = rng.randint(1, e)
        coupon = terminating(rng, base, 1, 2, 1)
        first = terminating(rng, base, 1, 2, 1) if kind == "bond" else Fraction(rng.randint(60, 140))
        ops = (first, coupon, Fraction(100), frequency, periods, dsc, e)
    with localcontext() as ctx:
        ctx.prec = int(places * math.log10(base)) + 160
        if kind == "n":
            ref = af.reference("n", timing, rate=as_decimal(ops[0]), pv=as_decimal(ops[1]),
                               pmt=as_decimal(ops[2]), fv=as_decimal(ops[3]))
        elif kind == "rate":
            n_, pv_, pmt_, fv_ = (as_decimal(x) for x in ops)
            ref = af.find_root(lambda r: af.equation(r, timing, n_, pv_, pmt_, fv_), ctx.prec - 100)
        else:
            first_, coupon_, rdv_ = as_decimal(ops[0]), as_decimal(ops[1]), as_decimal(ops[2])
            terms = (coupon_, rdv_, ops[3], ops[4], Decimal(ops[5]), Decimal(ops[6]))
            if kind == "bond":
                ref = af.bond_price(first_, *terms)
            else:
                ref = af.find_root(lambda y: af.bond_price(y, *terms) - first_, ctx.prec - 100,
                                   floor=Decimal(-100 * ops[3]))
        if ref is None or isinstance(ref, str):
            return None
        if too_close(Fraction(ref), places, base, mode, Fraction(1, 10 ** 40)):
            return None
        want = round_exact(Fraction(ref), places, base, mode)
    if kind in ("n", "rate"):
        line = "%s %s %d %s %s" % (prefix(base, mode), kind, places, timing, " ".join(to_base(x, base) for x in ops))
        return Case("approx %s" % kind, line, exact_check([want], base))
    line = "%s %s %d %s %s %s %d %d %s %s" % (prefix(base, mode), kind, places, to_base(ops[0], base),
                                             to_base(ops[1], base), to_base(ops[2], base), ops[3], ops[4],
                                             to_base(ops[5], base), to_base(ops[6], base))

    def check(got):
        if got.startswith("ERR"):
            return False, "want %s" % to_base(want, base)
        return from_base(got.split()[0], base) == want, "want %s" % to_base(want, base)
    return Case("approx %s" % kind, line, check)


MAKERS = [near_tvm, near_tvm, near_tvm, near_rate, near_npv, near_npv_open, near_irr, several_irr, near_accrued,
          random_exact, random_exact, random_approximate]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("engine")
    ap.add_argument("--cases", type=int, default=3000)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    rng = random.Random(args.seed)
    cases, close = [], 0
    while len(cases) < args.cases:
        case = rng.choice(MAKERS)(rng)
        if case is None:
            close += 1
            continue
        cases.append(case)

    out = subprocess.run([args.engine], input="".join(c.line + "\n" for c in cases),
                         capture_output=True, text=True, check=True).stdout.splitlines()

    failed, tally = 0, {}
    for case, got in zip(cases, out):
        ok, wanted = case.check(got)
        t = tally.setdefault(case.kind, [0, 0])
        t[0 if ok else 1] += 1
        if not ok:
            failed += 1
            if failed <= 25:
                print("FAIL %s\n     %s\n     got  %s\n     %s" % (case.kind, case.line[:300], got[:200], wanted[:200]))
    for kind, (p, f) in sorted(tally.items()):
        print("%-14s %5d passed, %d failed" % (kind, p, f))
    print("%d of %d correctly rounded, %d failed, %d set aside: too close to call, or no rate clearly nearest the guess"
          % (len(cases) - failed, len(cases), failed, close))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())

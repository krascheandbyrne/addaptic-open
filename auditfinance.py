#!/usr/bin/env python3
"""The finance audit: is each LZFinance answer the correctly rounded value?

Drives auditfinance (built from auditfinance.cpp) with cases across the
time value of money -- ordinary and extreme rates, whole and fractional
terms, both payment timings, widths from 2 to 60 places -- and works out
every reference itself in Python's decimal, far past the answer's places,
needing no other library.

    python3 auditfinance.py build/auditfinance [--cases 2000] [--seed 1]

An answer passes if it is the reference rounded half-even at its places,
or both say there is no solution. A reference within 10^-(places+40) of a
rounding half is set aside as too close to judge, and counted.
"""

import argparse
import random
import subprocess
import sys
from decimal import Decimal, getcontext, localcontext, ROUND_HALF_EVEN, InvalidOperation

NO_SOLUTION = "no solution"
UNDEFINED = "undefined"


def growth(i, n):
    """(1 + i)^n, n whole or not."""
    if n == n.to_integral_value():
        return (1 + i) ** int(n)
    return ((1 + i).ln() * n).exp()


def reference(fn, timing, n=None, rate=None, pv=None, pmt=None, fv=None):
    """The exact value at the context's precision, or a reason there is none."""
    s = 1 if timing == "begin" else 0
    if fn != "n" and fn != "rate":
        pass
    i = rate / 100 if rate is not None else None
    if i == 0:
        if fn == "pv":
            return -(fv + pmt * n)
        if fn == "fv":
            return -(pv + pmt * n)
        if fn == "pmt":
            return UNDEFINED if n == 0 else -(pv + fv) / n
        if fn == "n":
            if pmt == 0:
                return UNDEFINED if pv + fv == 0 else NO_SOLUTION
            return -(pv + fv) / pmt
    if fn == "pv":
        g = growth(i, n)
        return -(fv + pmt * (1 + i * s) * (g - 1) / i) / g
    if fn == "fv":
        g = growth(i, n)
        return -(pv * g + pmt * (1 + i * s) * (g - 1) / i)
    if fn == "pmt":
        if n == 0:
            return UNDEFINED
        g = growth(i, n)
        return -(pv * g + fv) / ((1 + i * s) * (g - 1) / i)
    if fn == "n":
        flow = pmt * (1 + i * s)
        upper = flow - fv * i
        lower = flow + pv * i
        if lower == 0 or upper == 0:
            return NO_SOLUTION
        ratio = upper / lower
        if ratio <= 0:
            return NO_SOLUTION
        return ratio.ln() / (1 + i).ln()
    raise ValueError(fn)


def equation(r, timing, n, pv, pmt, fv):
    """The annuity's equation at rate r percent, which the rate makes nought."""
    s = 1 if timing == "begin" else 0
    i = r / 100
    if i == 0:
        return pv + pmt * n + fv
    g = growth(i, n)
    return pv * g + pmt * (1 + i * s) * (g - 1) / i + fv


def npv(r, flows):
    """flows: (value, count) pairs, the first at time nought."""
    d = 1 / (1 + r / 100)
    total, t = Decimal(0), 0
    for j, (value, count) in enumerate(flows):
        for _ in range(1 if j == 0 else count):
            total += value * d ** t
            t += 1
    return total


def bond_price(yld, coupon, redemption, frequency, periods, dsc, e):
    """The clean price per hundred, every payment discounted on its own."""
    y = yld / 100 / frequency
    c = coupon / frequency
    w = dsc / e
    accrued = c * (1 - w)
    if periods == 1:
        return (redemption + c) / (1 + w * y) - accrued
    total = Decimal(0)
    for k in range(1, periods + 1):
        total += c / growth(y, k - 1 + w)
    total += redemption / growth(y, periods - 1 + w)
    return total - accrued


def amortize(rate, balance, pmt, first, payments, timing, quantum, places):
    """Interest, principal and balance, each period's interest rounded half-even."""
    q = Decimal(1).scaleb(-(len(quantum.split(".")[1]) if "." in quantum else 0)) if quantum != "-" else Decimal(1).scaleb(-places)
    paid_interest = paid_principal = Decimal(0)
    owed = balance
    for k in range(first, first + payments):
        if timing == "begin" and k == 1:
            interest = Decimal(0)
        else:
            interest = (-(owed * rate) / 100).quantize(q, rounding=ROUND_HALF_EVEN)
        principal = pmt - interest
        owed += principal
        paid_interest += interest
        paid_principal += principal
    return paid_interest, paid_principal, owed


def find_root(f, places, floor=Decimal(-100)):
    """The unique root above the floor, to 10^-(places+60), or None."""
    def sign(x):
        return (x > 0) - (x < 0)
    f0 = f(Decimal(0))
    if f0 == 0:
        return Decimal(0)
    lo = hi = None
    up, f_up = Decimal(0), f0
    down, f_down = Decimal(0), f0
    step = Decimal(1)
    for _ in range(95):
        u = step
        fu = f(u)
        if sign(fu) != sign(f_up):
            lo, hi, flo, fhi = up, u, f_up, fu
            break
        up, f_up = u, fu
        dn = -step if -step > floor else floor + (down - floor) / 2
        fd = f(dn)
        if sign(fd) != sign(f_down):
            lo, hi, flo, fhi = dn, down, fd, f_down
            break
        down, f_down = dn, fd
        step *= 2
    if lo is None:
        return None
    tol = Decimal(1).scaleb(-(places + 60))
    kept = 0
    for k in range(4000):
        if hi - lo <= tol:
            break
        if k % 4 == 3 or fhi == flo:
            c = (lo + hi) / 2
        else:
            c = hi - fhi * (hi - lo) / (fhi - flo)
            if not (lo < c < hi):
                c = (lo + hi) / 2
        fc = f(c)
        if fc == 0:
            return c
        if sign(fc) == sign(fhi):
            hi, fhi = c, fc
            if kept == 1:
                flo /= 2
            kept = 1
        else:
            lo, flo = c, fc
            if kept == -1:
                fhi /= 2
            kept = -1
    return (lo + hi) / 2


def rounded(value, places):
    return value.quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_EVEN)


def near_half(value, places, margin):
    unit = Decimal(1).scaleb(-places)
    scaled = (value / unit)
    frac = abs(scaled - scaled.to_integral_value(rounding="ROUND_FLOOR"))
    return abs(frac - Decimal("0.5")) < margin / unit


def pick_rate(rng):
    kind = rng.random()
    if kind < 0.08:
        return "0"
    if kind < 0.15:
        return "%.6g" % (10 ** rng.uniform(-14, -4))          # a tiny rate
    if kind < 0.25:
        return "-%.5g" % rng.uniform(0.01, 30)               # negative
    if kind < 0.35:
        return "%.5g" % rng.uniform(5, 80)                   # large
    return "%.5g" % rng.uniform(0.01, 3)                     # a period's ordinary rate


def pick_n(rng):
    kind = rng.random()
    if kind < 0.7:
        return str(rng.randint(1, 480))
    if kind < 0.85:
        return "%.4f" % rng.uniform(0.25, 480)
    return str(rng.randint(480, 6000))


def pick_money(rng, sign=None):
    sign = sign if sign is not None else rng.choice([1, -1])
    value = "%.2f" % (10 ** rng.uniform(0, 7))
    return value if sign > 0 else "-" + value


def pick_flows(rng):
    """An investment and its returns: one change of sign, so one rate."""
    groups = rng.randint(1, 6)
    flows = ["-%.2f" % (10 ** rng.uniform(2, 7))]
    for _ in range(groups):
        value = "%.2f" % (10 ** rng.uniform(1, 6))
        count = rng.randint(1, 12)
        flows.append("%s*%d" % (value, count))
    return ",".join(flows)


def pick_bond(rng):
    frequency = rng.choice([1, 2, 2, 4, 12])
    periods = 1 if rng.random() < 0.15 else rng.randint(2, 80)
    e = {1: rng.choice([365, 366]), 2: rng.randint(181, 184), 4: rng.randint(90, 92), 12: rng.randint(28, 31)}[frequency]
    dsc = rng.randint(1, e)
    coupon = "%.3f" % rng.uniform(0, 15)
    redemption = "100" if rng.random() < 0.7 else "%.2f" % rng.uniform(95, 110)
    return coupon, redemption, str(frequency), str(periods), str(dsc), str(e)


def make_case(rng):
    fn = rng.choice(["pv", "fv", "pmt", "n", "rate", "rate", "npv", "irr", "irr", "bond", "bond", "yield", "yield", "amort", "amort"])
    if fn == "bond":
        return fn, rng.choice([2, 4, 6, 10, 36, 60]), None, ("%.4f" % rng.uniform(-5, 30),) + pick_bond(rng)
    if fn == "yield":
        return fn, rng.choice([2, 4, 6, 10, 36, 60]), None, ("%.3f" % rng.uniform(50, 150),) + pick_bond(rng)
    if fn == "amort":
        places = rng.choice([2, 10, 36])
        timing = rng.choice(["end", "begin"])
        rate = "0" if rng.random() < 0.05 else "%.4f" % rng.uniform(0.01, 3)
        balance = "%.2f" % (10 ** rng.uniform(3, 6))
        n = rng.randint(12, 360)
        i = Decimal(rate) / 100
        with localcontext() as ctx:
            ctx.prec = 40
            pay = Decimal(balance) / n if i == 0 else Decimal(balance) * i / (1 - (1 + i) ** -n)
        pmt = "-%.2f" % pay
        first = 1 if rng.random() < 0.6 else rng.randint(1, n)
        payments = rng.randint(0, 60)
        quantum = rng.choice(["0.01", "0.01", "0.01", "1", "0.001", "-"])
        return fn, places, timing, (rate, balance, pmt, str(first), str(payments), quantum)
    if fn == "npv":
        return fn, rng.choice([2, 4, 10, 36, 60]), None, (pick_rate(rng), pick_flows(rng))
    if fn == "irr":
        return fn, rng.choice([2, 4, 10, 36, 60]), None, (pick_flows(rng),)
    if fn == "rate":
        places = rng.choice([2, 2, 4, 10, 36, 60])
        timing = rng.choice(["end", "begin"])
        n = pick_n(rng)
        if rng.random() < 0.1:
            return fn, places, timing, (n, pick_money(rng, 1), pick_money(rng, 1), pick_money(rng, 1))
        return fn, places, timing, (n, pick_money(rng, 1), pick_money(rng, -1),
                                    pick_money(rng, -1) if rng.random() < 0.4 else "0")
    places = rng.choice([2, 2, 4, 10, 36, 36, 60])
    timing = rng.choice(["end", "begin"])
    rate = pick_rate(rng)
    if fn == "n":
        # A loan and its payments: mostly solvable, sometimes not.
        pv = pick_money(rng, 1)
        pmt = pick_money(rng, -1)
        fv = pick_money(rng) if rng.random() < 0.3 else "0"
        return fn, places, timing, (rate, pv, pmt, fv)
    n = pick_n(rng)
    a, b = pick_money(rng), pick_money(rng)
    if rng.random() < 0.25:
        b = "0"
    return fn, places, timing, (n, rate, a, b)


def operands(fn, args):
    names = {"n": ("rate", "pv", "pmt", "fv"), "pv": ("n", "rate", "pmt", "fv"),
             "fv": ("n", "rate", "pv", "pmt"), "pmt": ("n", "rate", "pv", "fv"),
             "rate": ("n", "pv", "pmt", "fv")}[fn]
    return dict(zip(names, (Decimal(x) for x in args)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("engine")
    ap.add_argument("--cases", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    rng = random.Random(args.seed)
    cases = [make_case(rng) for _ in range(args.cases)]
    def line(fn, places, timing, ops):
        if fn in ("npv", "irr", "bond", "yield"):
            return "%s %d %s\n" % (fn, places, " ".join(ops))
        return "%s %d %s %s\n" % (fn, places, timing, " ".join(ops))
    lines = "".join(line(*c) for c in cases)
    out = subprocess.run([args.engine], input=lines, capture_output=True, text=True, check=True).stdout.splitlines()

    passed = failed = close = 0
    by_fn = {}
    def parse_flows(text):
        result = []
        for item in text.split(","):
            value, _, count = item.partition("*")
            result.append((Decimal(value), int(count) if count else 1))
        return result

    def tally_result(fn, ok, description, got, shown):
        nonlocal passed, failed
        t = by_fn.setdefault(fn, [0, 0])
        if ok:
            passed += 1
            t[0] += 1
        else:
            failed += 1
            t[1] += 1
            if failed <= 25:
                print("FAIL %s %s\n     got  %s\n     want %s" % (fn, description, got, shown))

    for (fn, places, timing, ops), got in zip(cases, out):
        if fn == "amort":
            rate, balance, pmt, first, payments, quantum = ops
            with localcontext() as ctx:
                ctx.prec = 400
                want = amortize(Decimal(rate), Decimal(balance), Decimal(pmt), int(first), int(payments), timing, quantum, places)
            parts = got.split()
            ok = len(parts) == 3 and all(Decimal(g) == w for g, w in zip(parts, want))
            tally_result(fn, ok, "places=%d %s %s" % (places, timing, " ".join(ops)), got, " ".join(str(w) for w in want))
            continue
        if fn in ("bond", "yield"):
            first_value, coupon, redemption, frequency, periods, dsc, e = ops
            terms = (Decimal(coupon), Decimal(redemption), int(frequency), int(periods), Decimal(dsc), Decimal(e))
            with localcontext() as ctx:
                ctx.prec = places + 140
                if fn == "bond":
                    ref = bond_price(Decimal(first_value), *terms)
                    c = Decimal(coupon) / int(frequency)
                    accrued = c * (Decimal(e) - Decimal(dsc)) / Decimal(e)
                else:
                    ref = find_root(lambda y: bond_price(y, *terms) - Decimal(first_value), places,
                                    floor=Decimal(-100 * int(frequency)))
                if ref is None:
                    tally_result(fn, got == "ERR 7", "places=%d %s" % (places, " ".join(ops)), got, "ERR 7")
                    continue
                if near_half(ref, places, Decimal(1).scaleb(-(places + 40))):
                    close += 1
                    continue
                want = rounded(ref, places)
                parts = got.split()
                if fn == "bond":
                    want_accrued = accrued if accrued == rounded(accrued, places) else rounded(accrued, places)
                    ok = len(parts) == 2 and Decimal(parts[0]) == want and Decimal(parts[1]) == want_accrued
                    shown = "%s %s" % (want, want_accrued)
                else:
                    ok = len(parts) == 1 and not got.startswith("ERR") and Decimal(parts[0]) == want
                    shown = str(want)
            tally_result(fn, ok, "places=%d %s" % (places, " ".join(ops)), got, shown)
            continue
        if fn in ("npv", "irr"):
            flows = parse_flows(ops[-1])
            rate = Decimal(ops[0]) if fn == "npv" else Decimal(0)
            with localcontext() as ctx:
                ctx.prec = places + 140 + (max(0, int(-abs(rate).adjusted())) if rate else 0)
                if fn == "npv":
                    ref = npv(rate, flows)
                else:
                    ref = find_root(lambda r: npv(r, flows), places)
                    ref = NO_SOLUTION if ref is None else ref
                if isinstance(ref, str):
                    want, ok = "ERR 7", got == "ERR 7"
                    shown = want
                elif near_half(ref, places, Decimal(1).scaleb(-(places + 40))):
                    close += 1
                    continue
                else:
                    want = rounded(ref, places)
                    ok = (not got.startswith("ERR")) and Decimal(got) == want
                    shown = str(want)
            tally = by_fn.setdefault(fn, [0, 0])
            if ok:
                passed += 1
                tally[0] += 1
            else:
                failed += 1
                tally[1] += 1
                if failed <= 25:
                    print("FAIL %s places=%d %s\n     got  %s\n     want %s" % (fn, places, " ".join(ops), got, shown))
            continue

        ops_d = operands(fn, ops)
        rate = ops_d.get("rate", Decimal(0))
        if fn == "rate":
            with localcontext() as ctx:
                ctx.prec = places + 140
                ref = find_root(lambda r: equation(r, timing, ops_d["n"], ops_d["pv"], ops_d["pmt"], ops_d["fv"]), places)
                ref = NO_SOLUTION if ref is None else ref
                if isinstance(ref, str):
                    want, ok, shown = "ERR 7", got == "ERR 7", "ERR 7"
                elif near_half(ref, places, Decimal(1).scaleb(-(places + 40))):
                    close += 1
                    continue
                else:
                    want = rounded(ref, places)
                    ok = (not got.startswith("ERR")) and Decimal(got) == want
                    shown = str(want)
            tally = by_fn.setdefault(fn, [0, 0])
            if ok:
                passed += 1
                tally[0] += 1
            else:
                failed += 1
                tally[1] += 1
                if failed <= 25:
                    print("FAIL %s places=%d %s %s\n     got  %s\n     want %s" % (fn, places, timing, " ".join(ops), got, shown))
            continue
        extra = 0
        if rate != 0:
            extra = max(0, int(-abs(rate).adjusted()))
        with localcontext() as ctx:
            # Enough digits for the answer's places past its own magnitude:
            #   worked once to find the magnitude, again if it needs more...
            ctx.prec = places + 120 + extra
            try:
                ref = reference(fn, timing, **ops_d)
                if not isinstance(ref, str) and ref != 0 and ref.adjusted() + places + 100 > ctx.prec:
                    ctx.prec = ref.adjusted() + places + 140 + extra
                    ref = reference(fn, timing, **ops_d)
            except (InvalidOperation, ZeroDivisionError):
                ref = UNDEFINED
            if isinstance(ref, str):
                want = {NO_SOLUTION: "ERR 7", UNDEFINED: "ERR 4"}[ref]
                ok = got == want
                shown = want
            else:
                if near_half(ref, places, Decimal(1).scaleb(-(places + 40))):
                    close += 1
                    continue
                want = rounded(ref, places)
                ok = (not got.startswith("ERR")) and Decimal(got) == want
                shown = str(want)
        tally = by_fn.setdefault(fn, [0, 0])
        if ok:
            passed += 1
            tally[0] += 1
        else:
            failed += 1
            tally[1] += 1
            if failed <= 25:
                print("FAIL %s places=%d %s %s\n     got  %s\n     want %s" % (fn, places, timing, " ".join(ops), got, shown))

    for fn, (p, f) in sorted(by_fn.items()):
        print("%-4s %5d passed, %d failed" % (fn, p, f))
    print("%d of %d correctly rounded, %d failed, %d too close to a half to judge"
          % (passed, passed + failed, failed, close))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())

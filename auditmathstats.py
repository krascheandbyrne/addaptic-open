#!/usr/bin/env python3
#
#	auditmathstats.py [DRIVER] [--seed N] [--cases N] [--quick]
#
#	Part of Addaptic. Copyright (c) 2026 by Krasche & Byrne LLC.
#	Released under the MIT License; see LICENSE.
#
#	The math and statistics functions' audit, against references written in
#	Python from docs/mathstats-api.md rather than from LZMathStats.cpp:
#
#	- statistics and matrices in exact fractions -- sums, Gaussian
#	  elimination with fractions, complex numbers as pairs of them -- and
#	  each answer rounded exactly, ties included, in every mode a target
#	  holds, in bases 2, 7, 10, 12 and 16. Data are built to put answers on
#	  rounding boundaries as well as at random;
#	- erf, erfc, phi, Phi and its upper tail by their alternating Taylor
#	  series in Python's decimal, far wider than the answer, the expected
#	  answer taken only when the reference's whole interval rounds one way;
#	- the inverse of Phi by its definition: the answer's rounding interval
#	  must bracket p under the reference Phi.
#
#	Answers are compared as values, so padding does not matter. The driver
#	is auditmathstats, built beside the tests. The exit status is the number
#	of mismatches, capped at 100.
#

import argparse
import decimal
import math
import os
import random
import subprocess
import sys
from fractions import Fraction

FAILED, DIVIDE_BY_ZERO, UNDEFINED = 1, 3, 4

if hasattr(sys, "set_int_max_str_digits"):
	sys.set_int_max_str_digits(0)

BASES = [2, 7, 10, 12, 16]
# RoundingMode numbers: down, half up, half even, ceiling, floor, half down,
#	half odd, up...
MODES = [0, 1, 2, 3, 4, 5, 6, 7]


class Err(Exception):
	def __init__(self, code):
		super().__init__(code)
		self.code = code



# Numbers as the engine writes them: base twelve's ten and eleven are D and
#	E, every other base's A to F...
def digit_chars(base):
	return "0123456789DE" if base == 12 else "0123456789ABCDEF"[:base]


def write(v, base):
	"""A Fraction that ends in base, written there."""
	sign = "-" if v < 0 else ""
	v = abs(v)
	d = v.denominator
	for prime in (2, 3, 5, 7):
		if base % prime == 0:
			while d % prime == 0:
				d //= prime
	if d != 1:
		raise ValueError("does not end")
	k = 0
	while (v * base ** k).denominator != 1:
		k += 1
	n = int(v * base ** k)
	chars, digits = digit_chars(base), []
	while n:
		n, d = divmod(n, base)
		digits.append(chars[d])
	while len(digits) <= k:
		digits.append("0")
	digits.reverse()
	whole, frac = "".join(digits[:len(digits) - k]), "".join(digits[len(digits) - k:])
	return sign + whole + ("." + frac if frac else "")


def read(text, base):
	chars = digit_chars(base)
	sign = -1 if text.startswith("-") else 1
	text = text.lstrip("-")
	whole, _, frac = text.partition(".")
	n = 0
	for ch in whole + frac:
		n = n * base + chars.index(ch.upper() if base != 12 else ch)
	return sign * Fraction(n, base ** len(frac))



# ---------------------------------------------------------------
#	Rounding, as the engine rounds: the magnitude at R places, a tie to
#	the kept last digit's parity in the even and odd modes.
# ---------------------------------------------------------------

def round_parts(F, tail, neg, base, mode):
	"""F the whole part of |v| b^R; tail -1 nought, 0 below a half, 1 a
	half, 2 above. Answers the rounded magnitude in units of the place."""
	inexact = tail != -1
	if mode == 0:						# down
		return F
	if mode == 7:						# up
		return F + inexact
	if mode == 3:						# ceiling
		return F if neg else F + inexact
	if mode == 4:						# floor
		return F + inexact if neg else F
	if tail in (-1, 0):
		return F
	if tail == 2:
		return F + 1
	last = F % base
	if mode == 1:						# half up
		return F + 1
	if mode == 5:						# half down
		return F
	if mode == 2:						# half even
		return F + 1 if last % 2 == 1 else F
	if mode == 6:						# half odd
		return F + 1 if last % 2 == 0 else F
	raise ValueError(mode)


def round_fraction(v, base, R, mode):
	neg = v < 0
	q = abs(v) * base ** R
	F = q.numerator // q.denominator
	rem = q - F
	tail = -1 if rem == 0 else (0 if rem < Fraction(1, 2) else (1 if rem == Fraction(1, 2) else 2))
	m = round_parts(F, tail, neg, base, mode)
	return (-1 if neg else 1) * Fraction(m, base ** R)


def isqrt(n):
	return math.isqrt(n)


def round_root(v, neg, base, R, mode):
	"""sqrt(v), v a Fraction not negative, signed by neg, rounded."""
	m_num = v.numerator * base ** (2 * R)
	m_den = v.denominator
	F = isqrt(m_num // m_den)
	if F * F * m_den == m_num:
		tail = -1
	else:
		c = 4 * m_num - m_den * (2 * F + 1) ** 2
		tail = 0 if c < 0 else (1 if c == 0 else 2)
	neg = neg and not (F == 0 and tail == -1)
	m = round_parts(F, tail, neg, base, mode)
	return (-1 if neg else 1) * Fraction(m, base ** R)


def round_interval(lo, hi, base, R, mode):
	"""The rounding of every value in [lo, hi], or None when they differ
	or an end sits on a boundary."""
	a, b = round_fraction(lo, base, R, mode), round_fraction(hi, base, R, mode)
	if a != b:
		return None
	# An end exactly on a place or a half could go either way...
	for e in (lo, hi):
		q = abs(e) * base ** R * 2
		if q.denominator == 1:
			return None
	return a


# ---------------------------------------------------------------
#	Statistics
# ---------------------------------------------------------------

def stats_reference(fn, sample, ys, xs, given, base, R, mode):
	n = len(xs)
	if fn == "wmean":
		sw = sum(ys)
		if sw == 0:
			raise Err(UNDEFINED)
		return [round_fraction(sum(w * x for w, x in zip(ys, xs)) / sw, base, R, mode)]
	if fn == "mean":
		if n < 1:
			raise Err(UNDEFINED)
		return [round_fraction(sum(xs) / n, base, R, mode)]
	if fn in ("var", "sd"):
		if n < 1 or (sample and n < 2):
			raise Err(UNDEFINED)
		m = sum(xs) / n
		ss = sum((x - m) ** 2 for x in xs)
		var = ss / (n - 1 if sample else n)
		return [round_fraction(var, base, R, mode) if fn == "var" else round_root(var, False, base, R, mode)]
	mx = sum(xs) / n if n else 0
	my = sum(ys) / n if n else 0
	sxx = sum((x - mx) ** 2 for x in xs)
	syy = sum((y - my) ** 2 for y in ys)
	sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
	if fn == "cov":
		if n < 1 or (sample and n < 2):
			raise Err(UNDEFINED)
		return [round_fraction(sxy / (n - 1 if sample else n), base, R, mode)]
	if n < 1 or sxx == 0:
		raise Err(UNDEFINED)
	slope = sxy / sxx
	icept = my - slope * mx
	if fn == "reg":
		return [round_fraction(slope, base, R, mode), round_fraction(icept, base, R, mode)]
	if fn == "esty":
		return [round_fraction(slope * given + icept, base, R, mode)]
	if fn == "estx":
		if slope == 0:
			raise Err(UNDEFINED)
		return [round_fraction((given - icept) / slope, base, R, mode)]
	if fn == "corr":
		if syy == 0:
			raise Err(UNDEFINED)
		return [round_root(sxy * sxy / (sxx * syy), sxy < 0, base, R, mode)]
	raise ValueError(fn)


# ---------------------------------------------------------------
#	Matrices, in fractions; complex values as (re, im) pairs
# ---------------------------------------------------------------

def c_add(a, b): return (a[0] + b[0], a[1] + b[1])
def c_sub(a, b): return (a[0] - b[0], a[1] - b[1])
def c_mul(a, b): return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])
def c_div(a, b):
	d = b[0] * b[0] + b[1] * b[1]
	return ((a[0] * b[0] + a[1] * b[1]) / d, (a[1] * b[0] - a[0] * b[1]) / d)
def c_zero(a): return a[0] == 0 and a[1] == 0


class Ring:
	def __init__(self, complex_):
		self.c = complex_
	def zero(self): return (Fraction(0), Fraction(0)) if self.c else Fraction(0)
	def one(self): return (Fraction(1), Fraction(0)) if self.c else Fraction(1)
	def add(self, a, b): return c_add(a, b) if self.c else a + b
	def sub(self, a, b): return c_sub(a, b) if self.c else a - b
	def mul(self, a, b): return c_mul(a, b) if self.c else a * b
	def div(self, a, b): return c_div(a, b) if self.c else a / b
	def is_zero(self, a): return c_zero(a) if self.c else a == 0


def determinant(M, ring):
	M = [row[:] for row in M]
	n = len(M)
	d = ring.one()
	for k in range(n):
		p = next((r for r in range(k, n) if not ring.is_zero(M[r][k])), None)
		if p is None:
			return ring.zero()
		if p != k:
			M[k], M[p] = M[p], M[k]
			d = ring.sub(ring.zero(), d)
		d = ring.mul(d, M[k][k])
		for i in range(k + 1, n):
			f = ring.div(M[i][k], M[k][k])
			for j in range(k, n):
				M[i][j] = ring.sub(M[i][j], ring.mul(f, M[k][j]))
	return d


def solve(A, B, ring):
	n, m = len(A), len(B[0])
	M = [A[i][:] + B[i][:] for i in range(n)]
	for k in range(n):
		p = next((r for r in range(k, n) if not ring.is_zero(M[r][k])), None)
		if p is None:
			raise Err(DIVIDE_BY_ZERO)
		M[k], M[p] = M[p], M[k]
		piv = M[k][k]
		M[k] = [ring.div(v, piv) for v in M[k]]
		for i in range(n):
			if i != k and not ring.is_zero(M[i][k]):
				f = M[i][k]
				M[i] = [ring.sub(v, ring.mul(f, w)) for v, w in zip(M[i], M[k])]
	return [row[n:] for row in M]


def matrix_reference(fn, A, B, x, base, R, mode):
	ring = Ring(fn.startswith("c"))
	f = fn[1:] if ring.c else fn
	rnd = lambda v: round_fraction(v, base, R, mode)
	out = lambda M: [(rnd(v[0]), rnd(v[1])) if ring.c else rnd(v) for row in M for v in row]
	rows, cols = len(A), len(A[0])
	if f == "det":
		d = determinant(A, ring)
		return [(rnd(d[0]), rnd(d[1]))] if ring.c else [rnd(d)]
	if f == "inv":
		I = [[ring.one() if i == j else ring.zero() for j in range(rows)] for i in range(rows)]
		return out(solve(A, I, ring))
	if f == "solve":
		return out(solve(A, B, ring))
	if f in ("tr", "trc"):
		conj = (lambda v: (v[0], -v[1])) if f == "trc" else (lambda v: v)
		return out([[conj(A[i][j]) for i in range(rows)] for j in range(cols)])
	if f in ("add", "sub"):
		op = ring.add if f == "add" else ring.sub
		return out([[op(A[i][j], B[i][j]) for j in range(cols)] for i in range(rows)])
	if f == "mul":
		return out([[sum_ring(ring, [ring.mul(A[i][k], B[k][j]) for k in range(cols)]) for j in range(len(B[0]))] for i in range(rows)])
	if f == "scale":
		return out([[ring.mul(x, A[i][j]) for j in range(cols)] for i in range(rows)])
	if f == "frob":
		s = sum((v[0] ** 2 + v[1] ** 2) if ring.c else v * v for row in A for v in row)
		return [round_root(s, False, base, R, mode)]
	if f == "rown":
		if not ring.c:
			return [rnd(max(sum(abs(v) for v in row) for row in A))]
		# A sum of square roots: each to K bits each way...
		K = int(R * math.log2(base)) + 300
		lo = max(sum(isqrt(int((v[0] ** 2 + v[1] ** 2) * 4 ** K)) for v in row) for row in A)
		hi = max(sum(isqrt(int((v[0] ** 2 + v[1] ** 2) * 4 ** K)) + 1 for v in row) for row in A)
		got = round_interval(Fraction(lo, 2 ** K), Fraction(hi, 2 ** K), base, R, mode)
		if got is None:
			raise Skip()
		return [got]
	raise ValueError(fn)


def sum_ring(ring, values):
	total = ring.zero()
	for v in values:
		total = ring.add(total, v)
	return total


class Skip(Exception):
	pass


# ---------------------------------------------------------------
#	Probability, in decimal: the alternating Taylor series of erf
# ---------------------------------------------------------------

def d_pi(prec):
	"""pi by Machin's formula, in decimal at prec digits."""
	with decimal.localcontext() as ctx:
		ctx.prec = prec + 10
		def arctan_inv(m):
			x = decimal.Decimal(1) / m
			x2 = decimal.Decimal(m * m)
			total, term, k, sign = x, x, 1, -1
			eps = decimal.Decimal(10) ** -(prec + 8)
			while True:
				term /= x2
				t = term / (2 * k + 1)
				if t < eps:
					break
				total += sign * t
				sign, k = -sign, k + 1
			return total
		return 16 * arctan_inv(5) - 4 * arctan_inv(239)


def d_erf(x, prec):
	"""erf(x) by sum (-1)^n x^(2n+1) / (n! (2n+1)), worked wide enough that
	the terms' growth costs nothing."""
	extra = int(float(x) ** 2 / 2.3) + 20
	with decimal.localcontext() as ctx:
		ctx.prec = prec + extra
		x2 = x * x
		term, total, n = x, x, 0
		eps = decimal.Decimal(10) ** -(prec + extra)
		while True:
			n += 1
			term = -term * x2 / n
			t = term / (2 * n + 1)
			total += t
			if abs(t) < eps and n > float(x2):
				break
		return total * 2 / d_pi(prec + extra).sqrt()


def to_decimal(v, prec):
	with decimal.localcontext() as ctx:
		ctx.prec = prec + 20
		return decimal.Decimal(v.numerator) / decimal.Decimal(v.denominator)


def prob_value(fn, x, prec):
	"""The function's value at the Fraction x, as a Decimal good to about
	10^-prec."""
	with decimal.localcontext() as ctx:
		ctx.prec = prec + 30
		dx = to_decimal(x, prec + 30)
		if fn == "erf":
			return d_erf(dx, prec)
		if fn == "erfc":
			return 1 - d_erf(dx, prec)
		root2 = decimal.Decimal(2).sqrt()
		if fn == "Phi":
			return (1 + d_erf(dx / root2, prec)) / 2
		if fn == "Q":
			return (1 - d_erf(dx / root2, prec)) / 2
		if fn == "phi":
			return (-(dx * dx) / 2).exp() / (2 * d_pi(prec)).sqrt()
	raise ValueError(fn)


def prob_reference(fn, x, base, R, mode):
	# At nought the answers are exact...
	if x == 0 and fn != "phi":
		exact = {"erf": Fraction(0), "erfc": Fraction(1), "Phi": Fraction(1, 2), "Q": Fraction(1, 2)}[fn]
		return [round_fraction(exact, base, R, mode)]
	# Wide enough that a tail's tiny value is well clear of the error...
	prec = int(R * math.log10(base)) + 40 + int(float(x) ** 2 / 2.3)
	v = prob_value(fn, x, prec)
	vf = Fraction(v)
	eps = Fraction(1, 10 ** (prec - 5))
	got = round_interval(vf - eps, vf + eps, base, R, mode)
	if got is None:
		raise Skip()
	return [got]


def inverse_ok(r, p, base, R, mode):
	"""Whether r is Phi^-1(p) rounded: the values rounding to r form an
	interval, and Phi over it must reach p."""
	u = Fraction(1, base ** R)
	if mode in (1, 2, 5, 6):
		lo, hi = r - u / 2, r + u / 2
	elif mode == 0:
		lo, hi = (r, r + u) if r > 0 else ((r - u, r) if r < 0 else (-u, u))
	elif mode == 7:
		lo, hi = (r - u, r) if r > 0 else ((r, r + u) if r < 0 else (r, r))
	elif mode == 3:
		lo, hi = r - u, r
	else:
		lo, hi = r, r + u
	prec = int(R * math.log10(base)) + 40 + int(2 * abs(float(r)) ** 2)
	at = lambda t: Fraction(prob_value("Phi", t, prec))
	eps = Fraction(1, 10 ** (prec - 5))
	return at(lo) - eps <= p <= at(hi) + eps


# ---------------------------------------------------------------
#	Cases
# ---------------------------------------------------------------

def value(rng, base, digits=6, places=4, scale=1):
	n = rng.randrange(base ** digits)
	k = rng.randrange(places + 1)
	v = Fraction(n, base ** k) * scale
	return -v if rng.random() < 0.4 else v


def cvalue(rng, base):
	return (value(rng, base, 3, 2), value(rng, base, 3, 2))


def wc(v, base):
	return f"{write(v[0], base)};{write(v[1], base)}"


def stat_case(rng):
	base, mode = rng.choice(BASES), rng.choice(MODES)
	R = rng.choice([0, 1, 2, 5, 10, 20, 36, 50])
	fn = rng.choice(["mean", "wmean", "var", "sd", "cov", "reg", "esty", "estx", "corr"])
	n = rng.choice([1, 2, 2, 3, 5, 8, 20])
	if rng.random() < 0.2:
		xs = [Fraction(rng.randrange(-3, 4), base ** rng.randrange(0, 3)) for _ in range(n)]
	else:
		xs = [value(rng, base) for _ in range(n)]
	if rng.random() < 0.15:
		ys = [3 * x - 1 for x in xs]			# on a line
	else:
		ys = [value(rng, base) for _ in range(n)]
	if fn == "mean" and rng.random() < 0.3:
		# The mean exactly half a place past a place: the last value makes it
		#	so, where that value ends in the base...
		u = Fraction(1, base ** R)
		others = [rng.randrange(-100, 100) * u for _ in range(n - 1)]
		last = n * (rng.randrange(-100, 100) * u + u / 2) - sum(others)
		try:
			write(last, base)
			xs = others + [last]
		except ValueError:
			pass
	sample = rng.random() < 0.6
	given = value(rng, base)
	ws = ys
	parts = [fn, str(base), str(R), str(mode)]
	if fn in ("var", "sd", "cov"):
		parts.append("1" if sample else "0")
	parts.append(str(n))
	if fn == "mean":
		parts += [write(x, base) for x in xs]
	elif fn == "wmean":
		parts += [write(x, base) for x in xs] + [write(w, base) for w in ws]
	elif fn in ("var", "sd"):
		parts += [write(x, base) for x in xs]
	else:
		parts += [write(y, base) for y in ys] + [write(x, base) for x in xs]
		if fn in ("esty", "estx"):
			parts.append(write(given, base))
	return " ".join(parts), (lambda: stats_reference(fn, sample, ys, xs, given, base, R, mode)), base, None


def matrix_case(rng, complex_):
	base, mode = rng.choice(BASES), rng.choice(MODES)
	R = rng.choice([0, 1, 3, 10, 20, 36])
	fns = ["det", "inv", "solve", "tr", "add", "sub", "mul", "scale", "rown", "frob"]
	if complex_:
		fns.append("trc")
	f = rng.choice(fns)
	n = rng.choice([1, 2, 2, 3, 3, 4, 5, 8] + ([16] if R <= 10 else []))
	c = n if f in ("det", "inv", "solve") else rng.choice([1, 2, 3, n])
	mk = (lambda: cvalue(rng, base)) if complex_ else (lambda: value(rng, base, 3, 2))
	A = [[mk() for _ in range(c)] for _ in range(n)]
	if f in ("det", "inv", "solve") and rng.random() < 0.15 and n > 1:
		A[n - 1] = A[0][:]						# singular
	if f in ("det", "inv") and rng.random() < 0.2:
		# Unimodular-ish: identity plus a strictly upper part
		one = (Fraction(1), Fraction(0)) if complex_ else Fraction(1)
		zero = (Fraction(0), Fraction(0)) if complex_ else Fraction(0)
		A = [[one if i == j else (mk() if j > i else zero) for j in range(n)] for i in range(n)]
	B = None
	width = rng.choice([1, 2, 3])
	if f == "solve":
		B = [[mk() for _ in range(width)] for _ in range(n)]
	elif f in ("add", "sub"):
		B = [[mk() for _ in range(c)] for _ in range(n)]
	elif f == "mul":
		B = [[mk() for _ in range(width)] for _ in range(c)]
	x = mk()
	w = (lambda v: wc(v, base)) if complex_ else (lambda v: write(v, base))
	def m_text(M):
		return [str(len(M)), str(len(M[0]))] + [w(v) for row in M for v in row]
	name = ("c" + f) if complex_ else f
	if complex_ and f == "rown":
		name = "crown"
	if complex_ and f == "frob":
		name = "cfrob"
	if complex_ and f == "trc":
		name = "ctrc"
	parts = [name, str(base), str(R), str(mode)] + m_text(A)
	if B is not None:
		parts += m_text(B)
	if f == "scale":
		parts.append(w(x))
	fn_ref = ("c" + f) if complex_ else f
	return " ".join(parts), (lambda: matrix_reference(fn_ref, A, B, x, base, R, mode)), base, None


def prob_case(rng):
	base, mode = rng.choice(BASES), rng.choice(MODES)
	R = rng.choice([0, 1, 5, 10, 20, 36, 50])
	fn = rng.choice(["erf", "erfc", "phi", "Phi", "Q", "Phiinv"])
	if fn == "Phiinv":
		kind = rng.random()
		if kind < 0.6:
			p = Fraction(rng.randrange(1, base ** 6), base ** 6)
		elif kind < 0.8:
			p = Fraction(1, base ** rng.randrange(6, 30))
		else:
			p = 1 - Fraction(1, base ** rng.randrange(6, 30))
		return f"{fn} {base} {R} {mode} {write(p, base)}", None, base, ("inv", p, R, mode)
	# |x| below size, with a few digits...
	size = rng.choice([1, 1, 3, 6, 12])
	k = rng.randrange(1, 5)
	x = Fraction(rng.randrange(-size * base ** k, size * base ** k + 1), base ** k)
	if rng.random() < 0.05:
		x = Fraction(0)
	return f"{fn} {base} {R} {mode} {write(x, base)}", (lambda: prob_reference(fn, x, base, R, mode)), base, None


def bad_cases():
	"""Refusals, each with the code it must give."""
	return [
		("mean 10 6 2 0", UNDEFINED),
		("var 10 6 2 1 1 5", UNDEFINED),
		("sd 10 6 2 0 0", UNDEFINED),
		("reg 10 6 2 3 1 2 3 4 4 4", UNDEFINED),
		("corr 10 6 2 3 5 5 5 1 2 3", UNDEFINED),
		("estx 10 6 2 3 5 5 5 1 2 3 7", UNDEFINED),
		("wmean 10 6 2 2 1 2 1 -1", UNDEFINED),
		("inv 10 6 2 2 2 1 2 2 4", DIVIDE_BY_ZERO),
		("solve 10 6 2 2 2 1 2 2 4 2 1 1 1", DIVIDE_BY_ZERO),
		("det 10 6 2 2 3 1 2 3 4 5 6", FAILED),
		("mul 10 6 2 2 2 1 2 3 4 3 1 1 1 1", FAILED),
		("add 10 6 2 1 2 1 2 2 1 1 2", FAILED),
		("inv 10 6 2 17 17 " + " ".join(["1"] * 289), FAILED),
		("Phiinv 10 6 2 0", FAILED),
		("Phiinv 10 6 2 1", FAILED),
		("Phiinv 10 6 2 -0.5", FAILED),
		("Phiinv 10 6 2 1.5", FAILED),
		("cinv 10 6 2 2 2 1;1 2;2 1;1 2;2", DIVIDE_BY_ZERO),
	]


def main():
	ap = argparse.ArgumentParser()
	here = os.path.dirname(os.path.abspath(__file__))
	ap.add_argument("driver", nargs="?", default=os.path.join(here, "build", "auditmathstats"))
	ap.add_argument("--seed", type=int, default=20261130)
	ap.add_argument("--cases", type=int, default=6000)
	ap.add_argument("--quick", action="store_true")
	opts = ap.parse_args()

	rng = random.Random(opts.seed)
	count = 1200 if opts.quick else opts.cases
	cases = []
	for i in range(count):
		kind = i % 6
		if kind in (0, 1):
			cases.append(stat_case(rng))
		elif kind == 2:
			cases.append(matrix_case(rng, False))
		elif kind == 3:
			cases.append(matrix_case(rng, True))
		else:
			cases.append(prob_case(rng))

	lines = [c[0] for c in cases] + [b[0] for b in bad_cases()]
	proc = subprocess.run([opts.driver], input="\n".join(lines) + "\n", capture_output=True, text=True)
	answers = proc.stdout.splitlines()
	if len(answers) != len(lines):
		print(f"{len(answers)} answers to {len(lines)} cases")
		print(proc.stderr[-2000:])
		return 100

	bad = skipped = 0

	def mismatch(line, want, got):
		nonlocal bad
		bad += 1
		if bad <= 20:
			short = line if len(line) < 300 else line[:300] + "..."
			print(f"MISMATCH {short}\n   want {str(want)[:300]}\n   got  {got[:300]}")

	for (line, ref, base, special), answer in zip(cases, answers):
		if special is not None:
			_, p, R, mode = special
			if answer.startswith("ERR"):
				mismatch(line, "a value", answer)
			elif not inverse_ok(read(answer, base), p, base, R, mode):
				mismatch(line, "Phi^-1(p) rounded", answer)
			continue
		try:
			want = ref()
		except Err as e:
			if answer != f"ERR {e.code}":
				mismatch(line, f"ERR {e.code}", answer)
			continue
		except Skip:
			skipped += 1
			continue
		if answer.startswith("ERR"):
			mismatch(line, want, answer)
			continue
		got = []
		for t in answer.split():
			if ";" in t:
				re_, im_ = t.split(";")
				got.append((read(re_, base), read(im_, base)))
			else:
				got.append(read(t, base))
		if got != want:
			mismatch(line, [write(w, base) if isinstance(w, Fraction) else (write(w[0], base), write(w[1], base)) for w in want], answer)

	for (line, code), answer in zip(bad_cases(), answers[len(cases):]):
		if answer != f"ERR {code}":
			mismatch(line, f"ERR {code}", answer)

	print(f"{len(cases) + len(bad_cases())} cases, {skipped} too near a boundary to judge, {bad} mismatches")
	return min(bad, 100)


if __name__ == "__main__":
	sys.exit(main())

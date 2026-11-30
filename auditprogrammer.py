#!/usr/bin/env python3
#
#	auditprogrammer.py [DRIVER] [--seed N] [--cases N] [--quick]
#
#	Part of Addaptic. Copyright (c) 2000-2026 by Krasche & Byrne LLC.
#	Released under the MIT License; see LICENSE.
#
#	The programmer functions' audit: every function of LZProgrammer, at the
#	edges and at random, in each complement mode, at word sizes from one
#	bit to the widest, in five bases, against a reference written in
#	Python's integers from docs/programmer-api.md. The reference works the
#	way the HP-16C handbook describes rather than the way LZProgrammer.cpp
#	does: shifts and rotates a bit at a time, one's complement by its
#	end-around carry, ranges from the values. Nothing rounds, so every
#	answer and every flag must match exactly, the flags left alone where
#	the HP-16C leaves them.
#
#	The driver is auditprogrammer, built beside the tests. The exit status
#	is the number of mismatches, capped at 100.
#

import argparse
import os
import random
import subprocess
import sys

FAILED, DIVIDE_BY_ZERO, UNDEFINED, TOO_LARGE = 1, 3, 4, 6

# Python 3.11 and later refuse to write an integer of more than 4,300
#	digits as text unless told to, and a word here has nearly 10,000...
if hasattr(sys, "set_int_max_str_digits"):
	sys.set_int_max_str_digits(0)

WIDTHS = [1, 2, 3, 4, 5, 7, 8, 12, 15, 16, 31, 32, 33, 63, 64, 65, 100, 128, 1000, 4096, 32768]
QUICK_WIDTHS = [1, 2, 3, 4, 8, 16, 32, 63, 64, 65, 128, 1000]
BASES = [2, 7, 10, 12, 16]
MODES = ["u", "1", "2"]


# Numbers as the engine writes them: base twelve's digits ten and eleven are
#	D and E, every other base's A to F...
def digit_chars(base):
	return "0123456789DE" if base == 12 else "0123456789ABCDEF"[:base]


def write(v, base):
	if v == 0:
		return "0"
	chars, sign, s = digit_chars(base), "-" if v < 0 else "", []
	v = abs(v)
	while v:
		v, d = divmod(v, base)
		s.append(chars[d])
	return sign + "".join(reversed(s))


def read(text, base):
	sign = -1 if text.startswith("-") else 1
	text = text.lstrip("-")
	chars, v = digit_chars(base), 0
	for c in text:
		d = chars.find(c)
		if d < 0:
			raise ValueError(text)
		v = v * base + d
	return sign * v


# The reference: a word is (bits, mode)...
class Err(Exception):
	def __init__(self, code):
		self.code = code


def mask_of(n):
	return (1 << n) - 1


def top(p, n):
	return (p >> (n - 1)) & 1


def value(p, n, mode):
	if mode == "u" or not top(p, n):
		return p
	return p - (1 << n) if mode == "2" else p - mask_of(n)


def lowest(n, mode):
	return 0 if mode == "u" else -(1 << (n - 1)) if mode == "2" else -((1 << (n - 1)) - 1)


def highest(n, mode):
	return mask_of(n) if mode == "u" else (1 << (n - 1)) - 1


def in_range(v, n, mode):
	return lowest(n, mode) <= v <= highest(n, mode)


def encode(v, n, mode):
	if v < 0 and mode == "1":
		return (v - 1) & mask_of(n)		# the inverted bits of |v|
	return v & mask_of(n)


# A product's or quotient's answer and its out-of-range flag: the handbook's
#	page 40, low bits, the sign bit the true sign in the signed modes...
def fitted(v, n, mode):
	r = encode(v, n, mode)
	out = not in_range(v, n, mode)
	if out and mode != "u":
		r = (r | (1 << (n - 1))) if v < 0 else (r & ~(1 << (n - 1)))
	return r, out


def truncated(a, b):
	q = abs(a) // abs(b)
	r = abs(a) % abs(b)
	return (q if (a < 0) == (b < 0) else -q), (r if a >= 0 else -r)


def isqrt(v):
	if v < 2:
		return v
	x = 1 << ((v.bit_length() + 1) // 2)
	while True:
		y = (x + v // x) // 2
		if y >= x:
			return x
		x = y


def check_pattern(p, n):
	if p < 0 or p.bit_length() > n:
		raise Err(FAILED)


# Each answers (results, carry, range), None for a flag left alone...
def reference(fn, n, mode, carry, args):
	if n < 1 or n > 32768:
		raise Err(FAILED)
	m = mask_of(n)

	def pat(i):
		check_pattern(args[i], n)
		return args[i]

	if fn == "pattern":
		return [encode(args[0], n, mode)], None, None
	if fn == "value":
		p = pat(0)
		v = value(p, n, mode)
		return [v, 1 if (mode == "1" and p == m) else 0], None, None
	if fn in ("add", "sub", "mul", "div", "rem", "and", "or", "xor", "dmul"):
		a, b = pat(0), pat(1)
		va, vb = value(a, n, mode), value(b, n, mode)
		if fn == "add":
			s = a + b
			c = (s >> n) & 1
			r = s & m
			if c and mode == "1":
				r += 1
			return [r], bool(c), not in_range(va + vb, n, mode)
		if fn == "sub":
			c = a < b
			r = (a - b) & m
			if c and mode == "1":
				r = (r - 1) & m
			return [r], c, not in_range(va - vb, n, mode)
		if fn == "mul":
			r, out = fitted(va * vb, n, mode)
			return [r], None, out
		if fn in ("div", "rem"):
			if vb == 0:
				raise Err(DIVIDE_BY_ZERO)
			q, rest = truncated(va, vb)
			if fn == "rem":
				return [encode(rest, n, mode)], None, None
			r, out = fitted(q, n, mode)
			return [r], rest != 0, out
		if fn == "and":
			return [a & b], None, None
		if fn == "or":
			return [a | b], None, None
		if fn == "xor":
			return [a ^ b], None, None
		e = encode(va * vb, 2 * n, mode)
		return [e >> n, e & m], None, False
	if fn in ("ddiv", "drem"):
		h, l, b = pat(0), pat(1), pat(2)
		d, vb = value((h << n) | l, 2 * n, mode), value(b, n, mode)
		if vb == 0:
			raise Err(DIVIDE_BY_ZERO)
		q, rest = truncated(d, vb)
		if fn == "drem":
			return [encode(rest, n, mode)], None, None
		if not in_range(q, n, mode):
			raise Err(TOO_LARGE)
		return [encode(q, n, mode)], rest != 0, False
	if fn == "neg":
		p = pat(0)
		if mode == "1":
			return [~p & m], None, False
		if mode == "2" and p == 1 << (n - 1):
			return [p], None, True
		return [(-p) & m], None, mode == "u" and p != 0
	if fn == "abs":
		p = pat(0)
		if mode == "u" or not top(p, n):
			return [p], None, False
		if mode == "1":
			return [~p & m], None, False
		if p == 1 << (n - 1):
			return [p], None, True
		return [(-p) & m], None, False
	if fn == "sqrt":
		v = value(pat(0), n, mode)
		if v < 0:
			raise Err(UNDEFINED)
		r = isqrt(v)
		return [r], r * r != v, None
	if fn == "not":
		return [~pat(0) & m], None, None
	if fn in ("shl", "shr", "asr", "rl", "rr", "rlc", "rrc"):
		p, k = pat(0), args[1]
		through = fn in ("rlc", "rrc")
		if k < 0 or k > (n + 1 if through else n):
			raise Err(FAILED)
		c = carry
		if k == 0:
			return [p], None, None
		for _ in range(k):
			if fn == "shl":
				c, p = top(p, n), (p << 1) & m
			elif fn == "shr":
				c, p = p & 1, p >> 1
			elif fn == "asr":
				s = top(p, n) if mode != "u" else 0
				c, p = p & 1, (p >> 1) | (s << (n - 1))
			elif fn == "rl":
				c = top(p, n)
				p = ((p << 1) & m) | c
			elif fn == "rr":
				c = p & 1
				p = (p >> 1) | (c << (n - 1))
			elif fn == "rlc":
				c, p = top(p, n), ((p << 1) & m) | c
			else:
				c, p = p & 1, (p >> 1) | (c << (n - 1))
		return [p], bool(c), None
	if fn in ("sb", "cb", "tb"):
		p, k = pat(0), args[1]
		if k < 0 or k >= n:
			raise Err(FAILED)
		if fn == "sb":
			return [p | (1 << k)], None, None
		if fn == "cb":
			return [p & ~(1 << k)], None, None
		return [(p >> k) & 1], None, None
	if fn in ("maskl", "maskr"):
		k = args[0]
		if k < 0 or k > n:
			raise Err(FAILED)
		r = mask_of(k)
		return [r << (n - k) if fn == "maskl" else r], None, None
	if fn == "pop":
		return [bin(pat(0)).count("1")], None, None
	if fn == "lj":
		p = pat(0)
		if p == 0:
			return [0, 0], None, None
		s = n - p.bit_length()
		return [p << s, s], None, None
	raise ValueError(fn)


COUNTED = {"shl", "shr", "asr", "rl", "rr", "rlc", "rrc", "sb", "cb", "tb"}
ARITY = {"pattern": 1, "value": 1, "neg": 1, "abs": 1, "sqrt": 1, "not": 1, "pop": 1, "lj": 1,
		 "add": 2, "sub": 2, "mul": 2, "div": 2, "rem": 2, "and": 2, "or": 2, "xor": 2, "dmul": 2,
		 "ddiv": 3, "drem": 3, **{f: 1 for f in COUNTED}}


def edges(n, mode):
	m, t = mask_of(n), 1 << (n - 1)
	e = {0, 1, 2, m, m - 1, t, t - 1, t + 1, 3, m - 2}
	return sorted(x for x in e if 0 <= x <= m)


def operand(rng, n, mode):
	pick = rng.random()
	if pick < 0.35:
		return rng.choice(edges(n, mode))
	if pick < 0.55:
		return rng.getrandbits(rng.randint(1, n)) & mask_of(n)	# short ones
	return rng.getrandbits(n)


def count_for(rng, fn, n):
	limit = n + 1 if fn in ("rlc", "rrc") else n
	if fn in ("sb", "cb", "tb"):
		limit = n - 1
	return rng.choice([0, 1, 2, limit, limit - 1, limit + 1, rng.randint(0, max(limit, 0)), -1])


def make_case(rng, fn, n, mode):
	if fn == "pattern":
		v = rng.choice([rng.randint(lowest(n, mode), highest(n, mode)),
						rng.randint(-(1 << (n + 3)), 1 << (n + 3)), -1, 0, -(1 << (n - 1)), 1 << n])
		return [v]
	if fn in ("maskl", "maskr"):
		return [rng.choice([0, 1, n, n - 1, n + 1, rng.randint(0, n)])]
	args = [operand(rng, n, mode) for _ in range(ARITY[fn])]
	if fn in COUNTED:
		args.append(count_for(rng, fn, n))
	# Divisors of nought and of minus one, and double words that do and
	#	do not divide into a word...
	if fn in ("div", "rem") and rng.random() < 0.15:
		args[1] = rng.choice([0, mask_of(n), mask_of(n) if mode == "2" else 1])
	if fn in ("ddiv", "drem") and rng.random() < 0.5:
		q = rng.randint(lowest(n, mode), highest(n, mode))
		b = operand(rng, n, mode)
		vb = value(b, n, mode) or 1
		rest = rng.randint(0, abs(vb) - 1)
		d = q * vb + (rest if q * vb >= 0 else -rest)
		e = encode(d, 2 * n, mode)
		args = [e >> n, e & mask_of(n), encode(vb, n, mode)]
	return args


def bad_cases(rng):
	# Operands that are no pattern of the word...
	out = []
	for n in (1, 8, 64):
		for mode in MODES:
			out.append((10, "add", n, mode, [1 << n, 0], False))
			out.append((10, "neg", n, mode, [-1], False))
			out.append((16, "not", n, mode, [1 << (n + 4)], False))
	out.append((10, "add", 0, "u", [0, 0], False))
	out.append((10, "add", 32769, "u", [0, 0], False))
	return out


FUNCTIONS = ["pattern", "value", "add", "sub", "mul", "div", "rem", "neg", "abs", "sqrt",
			 "dmul", "ddiv", "drem", "and", "or", "xor", "not", "shl", "shr", "asr",
			 "rl", "rr", "rlc", "rrc", "sb", "cb", "tb", "maskl", "maskr", "pop", "lj"]


def main():
	ap = argparse.ArgumentParser()
	here = os.path.dirname(os.path.abspath(__file__))
	ap.add_argument("driver", nargs="?", default=os.path.join(here, "build", "auditprogrammer"))
	ap.add_argument("--seed", type=int, default=16)
	ap.add_argument("--cases", type=int, default=6)
	ap.add_argument("--quick", action="store_true")
	opts = ap.parse_args()

	rng = random.Random(opts.seed)
	cases = []
	widths = QUICK_WIDTHS if opts.quick else WIDTHS

	for n in widths:
		per = opts.cases if n <= 4096 else 1
		for mode in MODES:
			for base in BASES:
				for fn in FUNCTIONS:
					for _ in range(per):
						cases.append((base, fn, n, mode, make_case(rng, fn, n, mode), rng.random() < 0.5))

	# Every pattern of the narrow words, in every mode, through the functions
	#	of two operands and the shifts, exhaustively...
	for n in (1, 2, 3, 4):
		for mode in MODES:
			for fn in ("add", "sub", "mul", "div", "rem", "dmul"):
				for a in range(1 << n):
					for b in range(1 << n):
						cases.append((10, fn, n, mode, [a, b], (a + b) & 1 == 1))
			for fn in ("neg", "abs", "sqrt", "value"):
				for a in range(1 << n):
					cases.append((10, fn, n, mode, [a], False))
			for fn in ("shl", "shr", "asr", "rl", "rr", "rlc", "rrc"):
				for a in range(1 << n):
					for k in range(n + 2):
						for c in (False, True):
							cases.append((10, fn, n, mode, [a, k], c))

	cases.extend(bad_cases(rng))

	lines = []
	for base, fn, n, mode, args, carry in cases:
		g = (n + len(fn)) % 2 == 1
		text = [str(a) if (fn in COUNTED and i == len(args) - 1) or fn in ("maskl", "maskr")
				else write(a, base) for i, a in enumerate(args)]
		lines.append(f"{base} {fn} {n} {mode} {int(carry)} {int(g)} " + " ".join(text))

	proc = subprocess.run([opts.driver], input="\n".join(lines) + "\n", capture_output=True, text=True)
	if proc.returncode != 0:
		print(proc.stderr)
		print(f"driver exited {proc.returncode}")
		return 100
	answers = proc.stdout.splitlines()
	if len(answers) != len(lines):
		print(f"{len(answers)} answers to {len(lines)} cases")
		return 100

	bad = 0
	for (base, fn, n, mode, args, carry), line, answer in zip(cases, lines, answers):
		g = (n + len(fn)) % 2 == 1
		try:
			results, c, r = reference(fn, n, mode, carry, args)
			want = "OK " + " ".join(str(x) for x in results) + \
				f" C={int(carry if c is None else c)} G={int(g if r is None else r)}"
		except Err as e:
			want = f"ERR {e.code} C={int(carry)} G={int(g)}"

		got = answer.split()
		if got and got[0] == "OK":
			try:
				count = len(got) - 3
				values = []
				for i, t in enumerate(got[1:1 + count]):
					values.append(int(t) if (fn == "value" and i == 1) else read(t, base))
				got_text = "OK " + " ".join(str(v) for v in values) + " " + " ".join(got[-2:])
			except ValueError:
				got_text = answer
		else:
			got_text = answer

		if got_text != want:
			bad += 1
			if bad <= 20:
				short = line if len(line) < 300 else line[:300] + "..."
				print(f"MISMATCH {short}\n   want {want[:300]}\n   got  {got_text[:300]}")

	print(f"{len(cases)} cases, {bad} mismatches")
	return min(bad, 100)


if __name__ == "__main__":
	sys.exit(main())

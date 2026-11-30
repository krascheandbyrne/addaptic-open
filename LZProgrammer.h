/////////////////////////////////////////////////////////////////
//
//	LZProgrammer.h
//
//	Part of Addaptic
//
//	Copyright (c) 2000-2026 by Krasche & Byrne LLC
//	Released under the MIT License; see LICENSE.
//	SPDX-License-Identifier: MIT
//
/////////////////////////////////////////////////////////////////

#pragma once

/*
	The integer arithmetic of a computer's word, as a programmer's
	calculator has it: a fixed number of bits, read unsigned or signed in
	one's or two's complement, with a carry and an out-of-range flag; the
	bitwise operations, shifts and rotates; single bits and masks; and
	double-word products and quotients. They behave as the HP-16C's do,
	but a word may be as wide as kMaxWordBits -- see
	docs/programmer-api.md, which this follows. An optional fourth pair of
	files: a host that wants none of it compiles neither LZProgrammer file.

	**A word is a bit pattern**: every operand and answer that is a word
	is a whole number from 0 to 2^bits - 1, its bits read unsigned, whatever
	the complement mode. The mode says how arithmetic and the flags read
	those bits. lzp_value reads a pattern as the value it stands for, and
	lzp_pattern makes one from a value.

	**Nothing rounds.** Every answer is whole and exact.

	**The target is required.** A null target or operand is kFailed, as is
	an operand that is not a whole number from 0 to 2^bits - 1. Operands
	are never modified, so a target may be one of them. The answer is in
	the first operand's base.

	**The flags** are set or cleared as the HP-16C's are, and the other
	left alone; a null pointer means the caller does not want them, except
	for a rotate through the carry, which reads the carry. A refusal
	leaves them as they were.
*/

#include "LZMath.h"

enum Complement : int
{
	CM_unsigned = 0,	// 0 to 2^n - 1
	CM_ones,			// -(2^(n-1) - 1) to 2^(n-1) - 1; all ones is negative nought
	CM_twos				// -2^(n-1) to 2^(n-1) - 1
};

struct LZPWord
{
	long		bits;			// 1 to kMaxWordBits
	Complement	complement;
};

// A double word of the widest is 65,536 bits, which the default answer limit
//	holds in every base...
constexpr long	kMaxWordBits = 32768;

struct LZPFlags
{
	bool	carry;			// the HP-16C's flag 4, C
	bool	outOfRange;		// its flag 5, G
};

/*
	**Patterns and values.** lzp_pattern keeps the low bits of any whole
	value's encoding in the mode -- two's complement for unsigned and two's,
	the inverted bits of |value| for a negative value in one's -- losing any
	above the word, as a digit keyed past it does. Changing a word's size or
	mode is lzp_pattern of the old pattern: the low bits kept, noughts
	above, the sign never extended. lzp_value reads a pattern: less 2^n in
	two's complement when the top bit is set, less 2^n - 1 in one's. A
	negative nought gives nought, and *negativeZero true.
*/
long	lzp_pattern			( CLZNumber* value, LZPWord word, CLZNumber* targetNumber );
long	lzp_value			( CLZNumber* pattern, LZPWord word, CLZNumber* targetNumber,
							  bool* negativeZero = nullptr );

/*
	**Arithmetic**, y the first operand and x the second, so y - x and y / x.
	An answer whose true value is outside the mode's range is its low bits,
	and for multiply and divide in one's and two's complement its top bit
	is the true sign. Add: C the carry out of the top bit, added back in
	one's complement. Subtract: C the borrow, pattern x above pattern y,
	taken once more in one's complement. Multiply: G alone. Divide:
	truncated, C a remainder not nought. Remainder: |y| mod |x| with y's
	sign, no flags. Negate and abs: G alone. Root: truncated, C inexact, G
	untouched; a negative value is kUndefinedResult. A divisor of nought,
	negative nought included, is kDivideByZero.
*/
long	lzp_add				( CLZNumber* y, CLZNumber* x, LZPWord word, LZPFlags* flags, CLZNumber* targetNumber );
long	lzp_subtract		( CLZNumber* y, CLZNumber* x, LZPWord word, LZPFlags* flags, CLZNumber* targetNumber );
long	lzp_multiply		( CLZNumber* y, CLZNumber* x, LZPWord word, LZPFlags* flags, CLZNumber* targetNumber );
long	lzp_divide			( CLZNumber* y, CLZNumber* x, LZPWord word, LZPFlags* flags, CLZNumber* targetNumber );
long	lzp_remainder		( CLZNumber* y, CLZNumber* x, LZPWord word, CLZNumber* targetNumber );
long	lzp_negate			( CLZNumber* x, LZPWord word, LZPFlags* flags, CLZNumber* targetNumber );
long	lzp_abs				( CLZNumber* x, LZPWord word, LZPFlags* flags, CLZNumber* targetNumber );
long	lzp_root_2			( CLZNumber* x, LZPWord word, LZPFlags* flags, CLZNumber* targetNumber );

/*
	**Double words**: two patterns, high and low, read as one of 2n bits in
	the word's mode. The product clears G and leaves C. The quotient is
	truncated; one outside a word's range is kTooLarge; C a remainder not
	nought, G cleared. The remainder has the dividend's sign and no flags.
*/
long	lzp_double_multiply	( CLZNumber* y, CLZNumber* x, LZPWord word, LZPFlags* flags,
							  CLZNumber* highTarget, CLZNumber* lowTarget );
long	lzp_double_divide	( CLZNumber* high, CLZNumber* low, CLZNumber* x, LZPWord word,
							  LZPFlags* flags, CLZNumber* targetNumber );
long	lzp_double_remainder( CLZNumber* high, CLZNumber* low, CLZNumber* x, LZPWord word,
							  CLZNumber* targetNumber );

/*
	**Logic, shifts and rotates.** The logical operations take no flags. A
	shift or rotate by count is that many single-bit ones, C ending as the
	last bit moved out, so a count of nought changes nothing; G is left
	alone. Counts run 0 to n, and 0 to n + 1 through the carry, where the
	word and C make a ring of n + 1 bits.
*/
long	lzp_and				( CLZNumber* y, CLZNumber* x, LZPWord word, CLZNumber* targetNumber );
long	lzp_or				( CLZNumber* y, CLZNumber* x, LZPWord word, CLZNumber* targetNumber );
long	lzp_xor				( CLZNumber* y, CLZNumber* x, LZPWord word, CLZNumber* targetNumber );
long	lzp_not				( CLZNumber* x, LZPWord word, CLZNumber* targetNumber );

enum ShiftKind : int
{
	SK_left = 0,		// SL: noughts in at the bottom
	SK_right,			// SR: noughts in at the top
	SK_arithmetic		// ASR: the sign bit copied in at the top; SR in unsigned mode
};

long	lzp_shift			( CLZNumber* x, long count, ShiftKind kind, LZPWord word,
							  LZPFlags* flags, CLZNumber* targetNumber );
long	lzp_rotate			( CLZNumber* x, long count, bool left, bool throughCarry, LZPWord word,
							  LZPFlags* flags, CLZNumber* targetNumber );

/*
	**Bits**, numbered from 0, the least significant, to n - 1. A mask is
	count ones, 0 to n, at the top or the bottom, in the base given. The
	bit count is a plain number. Left-justifying shifts until the top bit
	is set, giving the word and the shifts; nought gives 0 and 0. None of
	these touch the flags.
*/
long	lzp_set_bit			( CLZNumber* x, long bit, LZPWord word, CLZNumber* targetNumber );
long	lzp_clear_bit		( CLZNumber* x, long bit, LZPWord word, CLZNumber* targetNumber );
long	lzp_test_bit		( CLZNumber* x, long bit, LZPWord word, bool* isSet );
long	lzp_mask			( long count, bool left, LZPWord word, long base, CLZNumber* targetNumber );
long	lzp_bit_count		( CLZNumber* x, LZPWord word, CLZNumber* targetNumber );
long	lzp_left_justify	( CLZNumber* x, LZPWord word, CLZNumber* targetNumber, CLZNumber* shiftsTarget );

# Programmer functions: the API

*Agreed 2026-11-29; built for Addaptic 1.2.0, not yet released.*

Addaptic 1.2.0 adds the integer arithmetic of a computer's word: a fixed
number of bits, read unsigned or signed in one's or two's complement, with
a carry and an out-of-range flag; the bitwise operations, shifts and
rotates; single bits and masks; and double-word products and quotients.
These are the integer functions of a programmer's calculator, and they
behave as the HP-16C's do, except that a word may be as wide as 32,768 bits
rather than 64.

Nothing here rounds. Every answer is a whole number and exact, so
"correct" means only that each answer and each flag is the one the rules
below give.

What is not arithmetic stays with the program that uses them: the stack,
registers, display and modes of a calculator, as for finance.


## Conventions

- **The prefix is `lzp_`**, as finance's is `lzf_`.
- **A word is a bit pattern.** Every operand and answer that is a word is
  a whole number from 0 to 2^bits − 1: its bits read unsigned, whatever the
  complement mode. The mode says how arithmetic and the flags read those
  bits. A pattern is not a value: on 8 bits in two's complement, 255 is −1.
  `lzp_value` reads a pattern as the value it stands for, for display in
  decimal, and `lzp_pattern` makes a pattern from a value keyed in.

  Patterns rather than values, because the HP-16C keeps patterns and three
  of its behaviours need them:
  - one's complement has a negative nought, all ones, which arithmetic
    makes and a value cannot hold;
  - changing the complement mode re-reads the same bits;
  - hexadecimal, octal and binary show the bits themselves.
- **The word** is its width and complement mode:

```cpp
enum Complement : int
{
	CM_unsigned = 0,	// 0 to 2^n - 1
	CM_ones,		// -(2^(n-1) - 1) to 2^(n-1) - 1; all ones is negative nought
	CM_twos			// -2^(n-1) to 2^(n-1) - 1
};

struct LZPWord
{
	long		bits;		// 1 to kMaxWordBits
	Complement	complement;
};

constexpr long	kMaxWordBits = 32768;
```

- **The flags** are read and written through a pointer:

```cpp
struct LZPFlags
{
	bool	carry;		// the HP-16C's flag 4, C
	bool	outOfRange;	// its flag 5, G
};
```

  Each function sets or clears exactly the flags the HP-16C's does and
  leaves the other alone (the table below). A null pointer means the caller
  doesn't want them. The exception is a rotate through the carry, which
  reads the carry and so needs the flags.
- **Counts and bit numbers are `long`**: a shift count, a bit number, a
  mask's width. The HP-16C takes |x|, so the host takes the absolute value.
  A negative count is `kFailed`.
- **The target is required**, as in finance. A null target or operand is
  `kFailed`. Operands are never modified, so a target may be one of them.
- **An answer comes back in the base of the first operand.** Bits don't
  depend on the base, and a pattern may be held in base 7 as well as 16.
- **Errors** are reported as elsewhere: the target zeroed, the code
  returned, and the flags left as they were. The HP-16C's Error 0 and
  Error 2 become:
  - `kDivideByZero`: a divisor of nought.
  - `kUndefinedResult`: the square root of a negative value.
  - `kTooLarge`: a double-word quotient that doesn't fit one word.
  - `kFailed`: a word outside 1 to `kMaxWordBits` bits, an operand that
    isn't a whole number from 0 to 2^bits − 1, or a count or bit number
    out of its range.

  No new code is needed.


## Patterns and values

```cpp
long	lzp_pattern	( CLZNumber* value, LZPWord word, CLZNumber* targetNumber );
long	lzp_value	( CLZNumber* pattern, LZPWord word, CLZNumber* targetNumber,
			  bool* negativeZero = nullptr );
```

- **`lzp_pattern`** takes any whole value, of either sign, and keeps the low
  `bits` bits of its encoding in the mode: two's complement for unsigned
  and two's, and the inverted bits of |value| for a negative value in one's.
  A value outside the mode's range loses its high bits, as a digit keyed in
  past the word does on the HP-16C, and may come out with the other sign.
  A value that is not whole is `kFailed`: truncating it is the host's
  choice.
- **`lzp_value`** gives the value: the pattern itself unsigned, less 2^n in
  two's complement when the top bit is set, less 2^n − 1 in one's. A
  negative nought gives nought, and `*negativeZero` true so a display can
  show −0. Comparisons are of values, so −0 equals 0, as on the HP-16C.
- **Changing the word size** keeps the low bits, or puts noughts above them
  when the word grows; it never extends the sign. That is
  `lzp_pattern(pattern, newWord)` with the old pattern, so it has no
  function of its own.


## Arithmetic

```cpp
long	lzp_add		( CLZNumber* y, CLZNumber* x, LZPWord word, LZPFlags* flags, CLZNumber* targetNumber );
long	lzp_subtract	( CLZNumber* y, CLZNumber* x, LZPWord word, LZPFlags* flags, CLZNumber* targetNumber );
long	lzp_multiply	( CLZNumber* y, CLZNumber* x, LZPWord word, LZPFlags* flags, CLZNumber* targetNumber );
long	lzp_divide	( CLZNumber* y, CLZNumber* x, LZPWord word, LZPFlags* flags, CLZNumber* targetNumber );
long	lzp_remainder	( CLZNumber* y, CLZNumber* x, LZPWord word, CLZNumber* targetNumber );
long	lzp_negate	( CLZNumber* x, LZPWord word, LZPFlags* flags, CLZNumber* targetNumber );
long	lzp_abs		( CLZNumber* x, LZPWord word, LZPFlags* flags, CLZNumber* targetNumber );
long	lzp_root_2	( CLZNumber* x, LZPWord word, LZPFlags* flags, CLZNumber* targetNumber );
```

Operands are named as on the stack: `y` the first, `x` the second, so `y − x`
and `y ÷ x`. With `n` the word's bits and `M = 2^n`:

- **Out of range** always means that the true answer, worked out from the
  operands' values, lies outside the mode's range. The answer is then its
  low `n` bits. For × and ÷ in one's and two's complement, the top bit is
  then set to the true answer's sign (HP-16C handbook, page 40).
- **`lzp_add`**: C is the carry out of the top bit of the unsigned sum,
  `y + x ≥ M`, in every mode. In one's complement that carry is added back
  in at the bottom (the end-around carry), so −3 + 3 is −0. In unsigned
  mode, G equals C.
- **`lzp_subtract`**: C is the borrow, the pattern `x` greater than the
  pattern `y` read unsigned, in every mode. That is not the carry of adding
  the negation, and the handbook says so. In one's complement a borrow
  takes one more away: 3 − 4 on four bits is 1111, then 1110, which is −1.
  `x − x` is +0. In unsigned mode, G is set by any negative answer, so it
  equals C.
- **`lzp_multiply`**: G only. C is left alone.
- **`lzp_divide`** truncates toward nought. C is set when the remainder is
  not nought. G is set only for the most negative two's-complement number
  divided by −1, whose answer is then 0 by the rule above.
- **`lzp_remainder`** is |y| mod |x| with the sign of y, the remainder of
  truncated division. It takes no flags; the handbook gives it none.
- **`lzp_negate`** (CHS): the two's complement in two's and in unsigned
  mode, the inverted bits in one's. It touches G only:
  - set for the most negative two's-complement number, which is left as
    it is;
  - set in unsigned mode for anything but nought;
  - cleared otherwise.

  0 negated in one's complement is −0, and −0 negated is 0.
- **`lzp_abs`** negates a negative value and leaves the rest. G is set only
  for the most negative two's-complement number, and cleared otherwise.
  In unsigned mode nothing changes. In one's complement −0 has its top
  bit set, so it is inverted too, and comes back +0.
- **`lzp_root_2`** is the square root truncated. C is set when it isn't
  exact; G is left alone. A negative value is `kUndefinedResult`. In
  unsigned mode every pattern is positive.

A negative nought is nought wherever a value is read, so dividing by it is
`kDivideByZero`, and an answer of nought from ×, ÷, the remainder or the
square root is +0.


## Double words

```cpp
long	lzp_double_multiply	( CLZNumber* y, CLZNumber* x, LZPWord word, LZPFlags* flags,
				  CLZNumber* highTarget, CLZNumber* lowTarget );
long	lzp_double_divide	( CLZNumber* high, CLZNumber* low, CLZNumber* x, LZPWord word,
				  LZPFlags* flags, CLZNumber* targetNumber );
long	lzp_double_remainder	( CLZNumber* high, CLZNumber* low, CLZNumber* x, LZPWord word,
				  CLZNumber* targetNumber );
```

A double word is two patterns, `high` and `low`, read as one of `2n` bits in
the same mode.

- **`lzp_double_multiply`** (DBL×): the full product of the two values,
  encoded in `2n` bits and split. It is signed in one's and two's
  complement. It clears G and leaves C alone.
- **`lzp_double_divide`** (DBL÷): the double word's value divided by x's,
  truncated toward nought. A quotient outside one word's range is
  `kTooLarge`. C is set when the remainder isn't nought, and G is cleared.
- **`lzp_double_remainder`** (DBLR): the remainder, with the dividend's sign.
  It takes no flags. The HP-16C refuses one whose quotient passes 64 bits;
  with wider words that limit means nothing, and a remainder always fits,
  so this refuses only a divisor of nought.


## Logic, shifts and rotates

```cpp
long	lzp_and		( CLZNumber* y, CLZNumber* x, LZPWord word, CLZNumber* targetNumber );
long	lzp_or		( CLZNumber* y, CLZNumber* x, LZPWord word, CLZNumber* targetNumber );
long	lzp_xor		( CLZNumber* y, CLZNumber* x, LZPWord word, CLZNumber* targetNumber );
long	lzp_not		( CLZNumber* x, LZPWord word, CLZNumber* targetNumber );

enum ShiftKind : int
{
	SK_left = 0,		// SL: noughts in at the bottom
	SK_right,		// SR: noughts in at the top
	SK_arithmetic		// ASR: the sign bit copied in at the top; SR in unsigned mode
};

long	lzp_shift	( CLZNumber* x, long count, ShiftKind kind, LZPWord word,
			  LZPFlags* flags, CLZNumber* targetNumber );
long	lzp_rotate	( CLZNumber* x, long count, bool left, bool throughCarry, LZPWord word,
			  LZPFlags* flags, CLZNumber* targetNumber );
```

- **The logical operations** work bit by bit and take no flags. NOT is the
  same as negating in one's complement.
- **A shift or rotate by `count`** is that many single-bit ones in turn, and
  C ends as the last bit moved out. So a count of nought changes nothing,
  C included. The HP-16C shifts one bit at a time and rotates by a count;
  a count for shifts costs nothing, and a host passes 1.
- **The arithmetic shift right** of an odd negative number in two's
  complement rounds toward minus infinity, as the handbook notes.
- **A rotate** carries the bit moved out round to the other end. Through
  the carry, the word and C make one ring of `n + 1` bits, with C coming
  in at the end the bits move toward.
- **Counts:** 0 to `n` for a shift or a plain rotate, and 0 to `n + 1`
  through the carry, as the handbook allows. Anything above is `kFailed`.
- **G is left alone** by all of these.


## Bits

```cpp
long	lzp_set_bit	( CLZNumber* x, long bit, LZPWord word, CLZNumber* targetNumber );
long	lzp_clear_bit	( CLZNumber* x, long bit, LZPWord word, CLZNumber* targetNumber );
long	lzp_test_bit	( CLZNumber* x, long bit, LZPWord word, bool* isSet );
long	lzp_mask	( long count, bool left, LZPWord word, long base, CLZNumber* targetNumber );
long	lzp_bit_count	( CLZNumber* x, LZPWord word, CLZNumber* targetNumber );
long	lzp_left_justify( CLZNumber* x, LZPWord word, CLZNumber* targetNumber, CLZNumber* shiftsTarget );
```

- **Bit numbers** run from 0, the least significant, to `n − 1`. Anything
  above is `kFailed`.
- **`lzp_mask`** (MASKL, MASKR) is `count` ones, at the top or the bottom of
  the word, for a count from 0 to `n`, in the base given, since it has no
  operand to take one from.
- **`lzp_bit_count`** (#B) is the number of ones, as a plain number rather
  than a pattern, in `x`'s base.
- **`lzp_left_justify`** (LJ) shifts left until the top bit is set, giving
  the word and the number of shifts. Nought gives nought and 0.
- **None of these touch the flags.**


## Which functions set which flags

| Function | C (carry) | G (out of range) |
|---|---|---|
| add, subtract, divide | set or cleared | set or cleared |
| multiply | left alone | set or cleared |
| negate, abs | left alone | set or cleared |
| square root | set or cleared | left alone |
| double multiply | left alone | cleared |
| double divide | set or cleared | cleared |
| shift, rotate | set or cleared | left alone |
| everything else | left alone | left alone |

This is the handbook's table (Appendix A, page 98). Remainder and double
remainder are not in it, so they leave both alone.


## Where the handbook is silent

The HP-16C's handbook doesn't settle these cases, and emulators differ on
some of them. This API decides them as follows, each by the handbook's
own general rule where it has one:

- **Remainder, double remainder and double multiply** leave the flags the
  table doesn't name alone. One emulator clears them instead.
- **The most negative number ÷ −1** gives 0 with G set, by the out-of-range
  rule. One emulator is said to report an error instead.
- **Out of range** is the true answer outside the range, worked from the
  values: including `0 − (most negative)`, which a rule based only on the
  signs misses.
- **`x − x` in one's complement** is +0, by the handbook's rule for
  subtraction, not −0 as computing `y + NOT x` would give.
- **Unsigned 0 negated** clears G: its answer, 0, fits.
- **A rotate through the carry** may count to `n + 1`, as both handbooks
  print it.
- **Left-justifying nought** gives 0 and 0.
- **The absolute value of −0** in one's complement is +0.
- **The 64-bit limits** go: words reach `kMaxWordBits`, and the double
  remainder has no quotient limit. A host that wants the HP-16C's exact
  limits imposes them itself.

These choices are the ones a check against a real HP-16C should look at
first.


## What stays out

- **A calculator's stack, registers and display**: leading noughts, the
  8-digit windows, the STATUS display, a word size of nought meaning 64,
  and what each key does to the stack. A host keeps them.
- **The floating-point mode**: that is the rest of the engine.
- **Comparisons**: `lz_compare` on two `lzp_value`s.
- **Changing the word size or complement mode**: covered under patterns
  and values above.


## The widest word

`kMaxWordBits` is 32,768. A double word is then 65,536 bits, which in base
two is 65,536 digits, inside the default answer limit of 100,000 places in
every base. A host that lowers the answer limit gets `kTooLarge` from a
word that no longer fits.

Every operation works on a binary image of each operand, 32-bit limbs:
the digits regrouped in bases two, four, eight and sixteen, and the value
taken through base sixteen in any other. The arithmetic is the schoolbook
kind, with Knuth's long division and Newton's square root, and needs
nothing of the engine's but the conversion, so no working precision
reaches it.

Measured on a Mac at the widest word, in base ten, where the conversions
cost most: an addition or a logical operation 1.7 ms, a product 3.4 ms, a
double product or quotient about 4 ms, the square root 6.4 ms. At 64 bits
each is a few microseconds.


## Files and the release

- **The code lives in `LZProgrammer.{h,cpp}`**, a fourth pair of files that
  only a host wanting it compiles, as with finance.
- **The version is 1.2.0.** Only functions are added, so this is a minor
  release.


## How it is tested

Every answer here is exact, so the question is only whether each answer
and flag is the one the rules give.

- **`auditprogrammer.py`**: random cases of every function, and every
  operand at the edges: nought, one, all ones, the top bit alone, the most
  negative number, and its neighbours. They run at word sizes 1, 2, 3, 4,
  7, 8, 15, 16, 31, 32, 63, 64, 65, 128, 1,000, 4,096 and 32,768, in each
  complement mode, in bases 2, 7, 10, 12 and 16. The reference model is
  written in Python's integers straight from this document, apart from
  the C++: shifts and rotates a bit at a time, one's complement by its
  end-around carry. Words of one to four bits are tried exhaustively: every
  pair of patterns through each operation of two operands, every pattern
  and count through each shift and rotate. About 69,000 cases in all, in
  half a minute.
- **`AddapticProgrammerTests`**: the handbook's own examples (11001110 read
  in each mode, 32767 × 2, −3 + 3 in one's complement, 7 + 6 on four bits,
  the DBL× example on five bits), every refusal, identities (negating
  twice, rotating by `n`, a double divide undoing a double multiply), and
  eight threads at once. CTest runs it as `programmer`, and `ci/checks.sh`
  runs it as `programmer` and the audit as `programmer-audit`, plainly
  and under the sanitizers.

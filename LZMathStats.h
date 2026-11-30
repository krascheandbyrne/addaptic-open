/////////////////////////////////////////////////////////////////
//
//	LZMathStats.h
//
//	Part of Addaptic
//
//	Copyright (c) 2026 by Krasche & Byrne LLC
//	Released under the MIT License; see LICENSE.
//	SPDX-License-Identifier: MIT
//
/////////////////////////////////////////////////////////////////

#pragma once

/*
	What a scientific calculator of the HP-15C's kind has and the engine
	did not: statistics on pairs of values, matrices real and complex, the
	error function and the normal distribution, and a root finder and an
	integrator for a function the host supplies -- see
	docs/mathstats-api.md, which this follows. An optional fifth pair of
	files: a host that wants none of it compiles neither LZMathStats file.

	**Statistics and matrices are exact before they are rounded.** Every
	operand is a number that ends, so every sum, product and elimination is
	worked in whole numbers exactly, and each answer -- one fraction of
	them, or its square root -- is rounded once, in the target's own mode,
	at the working precision. A tie is seen as one. Nothing needs a guard
	width or a cap.

	**erf, erfc and the normal distribution** are worked to a width that
	widens until the rounding is decided, with a bound on the error, as the
	engine's other transcendental functions are.

	**SOLVE and the integral** call a function the host supplies, so what
	they promise is bounded by that function -- see lzn_solve and
	lzn_integrate.

	**The target is required**, as in finance. A null target or operand is
	kFailed, a constant target kTargetIsConstant. Operands are never
	modified, and every operand is read before a target is written, so a
	target may be an operand. **An answer comes back in the base of the
	first operand**; others are read exactly as the fractions they are.
	**Errors** zero and flag the target and return the code.
*/

#include "LZMath.h"


/////////////////////////////////////////////////////////////////
//  Statistics
/////////////////////////////////////////////////////////////////

/*
	A list of count values, or of count points (y, x), the 15C's Σ+ order:
	y first. sample true divides by n - 1, as the 15C's s does, false by n.

	kUndefinedResult: no values; fewer than two for a sample; a regression,
	estimate or correlation whose x do not vary (or, for the correlation,
	whose y do not); x-hat of a level line; weights that sum to nought.
*/

long	lzs_mean			( CLZNumber** x, long count, CLZNumber* targetNumber );
long	lzs_weighted_mean	( CLZNumber** x, CLZNumber** weights, long count, CLZNumber* targetNumber );
long	lzs_variance		( CLZNumber** x, long count, bool sample, CLZNumber* targetNumber );
long	lzs_deviation		( CLZNumber** x, long count, bool sample, CLZNumber* targetNumber );
long	lzs_covariance		( CLZNumber** y, CLZNumber** x, long count, bool sample, CLZNumber* targetNumber );

// The least-squares line y = slope x + intercept, the 15C's L.R. The two
//	targets must differ...
long	lzs_regression		( CLZNumber** y, CLZNumber** x, long count,
							  CLZNumber* slopeTarget, CLZNumber* interceptTarget );

// y-hat at xGiven and x-hat at yGiven on that line, each worked exactly
//	from the sums, not from a rounded slope and intercept...
long	lzs_estimate_y		( CLZNumber** y, CLZNumber** x, long count, CLZNumber* xGiven, CLZNumber* targetNumber );
long	lzs_estimate_x		( CLZNumber** y, CLZNumber** x, long count, CLZNumber* yGiven, CLZNumber* targetNumber );

// r, Sxy / sqrt( Sxx Syy )...
long	lzs_correlation		( CLZNumber** y, CLZNumber** x, long count, CLZNumber* targetNumber );


/////////////////////////////////////////////////////////////////
//  Probability
/////////////////////////////////////////////////////////////////

/*
	The standard normal: for a mean mu and deviation sigma, pass
	(x - mu) / sigma, and take mu + sigma lzs_normal_inverse( p ). The upper
	tail is its own function, so a host need not take 1 - Phi. erf(0),
	erfc(0), Phi(0) and the inverse of a half are exact; a p of nought, one
	or beyond is kFailed.
*/

long	lzs_erf				( CLZNumber* x, CLZNumber* targetNumber );
long	lzs_erfc			( CLZNumber* x, CLZNumber* targetNumber );
long	lzs_normal_density	( CLZNumber* x, CLZNumber* targetNumber );	// phi(x)
long	lzs_normal			( CLZNumber* x, CLZNumber* targetNumber );	// Phi(x), the lower tail
long	lzs_normal_upper	( CLZNumber* x, CLZNumber* targetNumber );	// 1 - Phi(x)
long	lzs_normal_inverse	( CLZNumber* p, CLZNumber* targetNumber );	// Phi^-1(p), 0 < p < 1


/////////////////////////////////////////////////////////////////
//  Matrices
/////////////////////////////////////////////////////////////////

/*
	rows x columns element pointers, row by row; the host owns the
	elements, a target's too, and a target has the answer's shape already.
	A wrong shape, a dimension below one or above kMaxMatrixSize, or a
	null element is kFailed. A singular matrix inverted or solved is
	kDivideByZero: elimination is exact, so singular means exactly so.
	Every element of an answer is in the base of a's first element.
*/

struct LZMatrix
{
	long			rows;
	long			columns;
	CLZNumber**		elements;
};

struct LZCMatrix
{
	long			rows;
	long			columns;
	CLZComplex**	elements;
};

constexpr long	kMaxMatrixSize = 16;	// rows and columns, each

long	lzm_determinant		( LZMatrix* a, CLZNumber* targetNumber );
long	lzm_inverse			( LZMatrix* a, LZMatrix* target );
long	lzm_solve			( LZMatrix* a, LZMatrix* b, LZMatrix* target );		// X with AX = B
long	lzm_transpose		( LZMatrix* a, LZMatrix* target );
long	lzm_add				( LZMatrix* a, LZMatrix* b, LZMatrix* target );
long	lzm_subtract		( LZMatrix* a, LZMatrix* b, LZMatrix* target );
long	lzm_multiply		( LZMatrix* a, LZMatrix* b, LZMatrix* target );
long	lzm_scale			( LZMatrix* a, CLZNumber* x, LZMatrix* target );		// x A
long	lzm_row_norm		( LZMatrix* a, CLZNumber* targetNumber );			// max over rows of sum |aij|
long	lzm_frobenius_norm	( LZMatrix* a, CLZNumber* targetNumber );			// sqrt( sum |aij|^2 )

long	lzm_determinant_complex		( LZCMatrix* a, CLZComplex* targetNumber );
long	lzm_inverse_complex			( LZCMatrix* a, LZCMatrix* target );
long	lzm_solve_complex			( LZCMatrix* a, LZCMatrix* b, LZCMatrix* target );
long	lzm_transpose_complex		( LZCMatrix* a, LZCMatrix* target );
long	lzm_conjugate_transpose		( LZCMatrix* a, LZCMatrix* target );
long	lzm_add_complex				( LZCMatrix* a, LZCMatrix* b, LZCMatrix* target );
long	lzm_subtract_complex		( LZCMatrix* a, LZCMatrix* b, LZCMatrix* target );
long	lzm_multiply_complex		( LZCMatrix* a, LZCMatrix* b, LZCMatrix* target );
long	lzm_scale_complex			( LZCMatrix* a, CLZComplex* x, LZCMatrix* target );
long	lzm_row_norm_complex		( LZCMatrix* a, CLZNumber* targetNumber );
long	lzm_frobenius_norm_complex	( LZCMatrix* a, CLZNumber* targetNumber );


/////////////////////////////////////////////////////////////////
//  Roots and integrals
/////////////////////////////////////////////////////////////////

/*
	**f is the host's**: it writes f(x) into fx, worked to fx's precision,
	which is also the thread's working precision while it runs. The root
	finder and the integrator ask for more digits as they need them, so a
	host that records keystrokes plays them back at any width.

	f answers kNoError, or a code. In SOLVE, the engine's own refusals --
	kFailed, kDivideByZero, kUndefinedResult, kTooLarge -- mean x lies
	where f has no value, and the search turns away from it, as the 15C's
	does. Any other code stops the work and is returned: a host stops a
	long search by answering one of its own, above a hundred, say.
*/

typedef long (*LZNFunction)( void* context, CLZNumber* x, CLZNumber* fx );

/*
	A root of f, from two guesses, which may be equal. The search is the
	15C's -- a secant step, then, once the sign changes, a stretch narrowed
	until both its ends round alike at the working precision, and those
	signs checked again wider. The root is correctly rounded if f's signs
	are right at the width finally used. previousTarget gets the stretch's
	other end, valueTarget f at the root, both optional.

	kNoSolution when no sign change turns up -- a minimum that touches
	nought, or none -- and then, unlike any other refusal, the targets get
	the best x found, the one before it and f there, as the 15C shows them
	after its Error 8.
*/

long	lzn_solve			( LZNFunction f, void* context,
							  CLZNumber* guess1, CLZNumber* guess2,
							  CLZNumber* rootTarget,
							  CLZNumber* previousTarget = nullptr,
							  CLZNumber* valueTarget = nullptr );

/*
	The integral of f from lower to upper by tanh-sinh quadrature, which
	never takes f at either end and copes with a singularity there. It is
	refined until two levels agree to places places -- the 15C's display
	format -- and errorTarget, optional, gets the size of their difference,
	rounded up: the 15C's uncertainty. Equal limits give nought without
	calling f; lower above upper gives the negative of the reversed
	integral.
*/

long	lzn_integrate		( LZNFunction f, void* context,
							  CLZNumber* lower, CLZNumber* upper, long places,
							  CLZNumber* integralTarget,
							  CLZNumber* errorTarget = nullptr );

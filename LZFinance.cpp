/////////////////////////////////////////////////////////////////
//
//	LZFinance.cpp
//
//	Part of Addaptic
//
//	Copyright (c) 2000-2026 by Krasche & Byrne LLC
//	Released under the MIT License; see LICENSE.
//	SPDX-License-Identifier: MIT
//
/////////////////////////////////////////////////////////////////

#include "LZFinance.h"

#include <algorithm>
#include <cstdlib>
#include <functional>
#include <initializer_list>
#include <string>
#include <vector>

/*
	**How these answers are correctly rounded.** Each is a composition of
	the engine's own functions -- powers, logarithms, the four operations
	-- every one correctly rounded at the width it is asked for. Composed,
	their errors add and may be magnified: (P - 1) / i, for a tiny rate, by
	the reciprocal of the rate. So an answer is worked out past its places
	by guard digits, and again with the guard doubled -- Ziv's strategy, as
	the engine's own retake has it -- until the two agree and lie well
	clear of the nearest place the answer's rounding changes: a half, for
	the half modes, or a place itself for the directed ones. The guard is
	capped at the answer's own places and some more.

	**An answer still in doubt at the cap** lies on such a boundary or
	next to it -- on it, often, when it is a round number reached through
	a division that does not end, by (1 + i)^n, say, which every width
	approximates from one side or the other. There the equation decides,
	cleared of its divisions: with a whole number of periods what is left
	is products of numbers that end, worked exactly, and its sign at the
	boundary says which side the answer lies, or that it lies on it. See
	lzf_annuity_sign and lzf_npv_cleared. Past those -- a fractional term,
	a bond's fractional period, a term too long to work exactly -- the
	widest width's answer stands.

	As in the rest of the engine this is measured, not proven: the finance
	audits ask of each answer whether it is the correctly rounded value,
	against references worked out independently in Python, near the
	boundaries and exactly on them as well as at random.
*/

namespace
{

// The working precision, put back however a function leaves...
class CLZFinancePrecision
{
public:

	CLZFinancePrecision() : m_lSaved( glWorkingPrecision ) {}
	~CLZFinancePrecision() { glWorkingPrecision = m_lSaved; }

private:

	CLZFinancePrecision( const CLZFinancePrecision& );
	CLZFinancePrecision& operator=( const CLZFinancePrecision& );

	long	m_lSaved;
};

// The engine's own work, which no caller's rounding settings reach -- see
//	CLZNumber::EnterInternalWork...
class CLZFinanceWork
{
public:

	CLZFinanceWork() { CLZNumber::EnterInternalWork(); }
	~CLZFinanceWork() { CLZNumber::LeaveInternalWork(); }

private:

	CLZFinanceWork( const CLZFinanceWork& );
	CLZFinanceWork& operator=( const CLZFinanceWork& );
};

bool lzf_unusable( CLZNumber* pValue )
{
	return pValue->IsInfinity() || pValue->FlagIsOn( kfQNaN ) || pValue->FlagIsOn( kfSNaN );
}

// -1, 0 or 1...
int lzf_sign_of( CLZNumber* pValue )
{
	pValue->CheckForZero();

	if ( pValue->IsZero() )
		return 0;

	return pValue->IsNegative() ? -1 : 1;
}

// Places of lBase worth lDigits decimal digits, rounded up...
long lzf_guard( long lDigits, long lBase )
{
	return CLZNumber::EquivalentPlaces( lDigits, 10, lBase );
}

void lzf_whole( CLZNumber& value, long lValue, long lBase )
{
	value.SetBase( lBase, false );
	value.Assign( lValue );
}

// A unit in the lPlaces-th place of lBase: 0.00...1, or at no places or
//	fewer, 1 and that many noughts before the point...
void lzf_unit( CLZNumber& value, long lPlaces, long lBase )
{
	std::string	s_text;

	if ( lPlaces > 0 )
	{
		s_text = "0.";
		s_text.append( static_cast<size_t>( lPlaces - 1 ), '0' );
		s_text.push_back( '1' );
	}
	else
	{
		s_text = "1";
		s_text.append( static_cast<size_t>( -lPlaces ), '0' );
	}

	value.SetBase( lBase, false );
	value.Assign( s_text.c_str() );
}

// An operand as a working copy in lBase, brought in at the working precision.
//	Assign copies a number's own precision with its digits, and the engine's
//	functions honour it, so the copy is given the working width first...
void lzf_in_base( CLZNumber& value, CLZNumber* pFrom, long lBase )
{
	value.Assign( pFrom );
	value.SetPrecision( glWorkingPrecision );

	if ( value.m_lBase != lBase )
		value.SetBase( lBase );
}

// No answer: the target nought and flagged, as the engine's functions leave
//	one, and the code returned...
long lzf_refuse( CLZNumber* targetNumber, long lCode )
{
	if ( (targetNumber != nullptr) && !targetNumber->IsConstant() )
	{
		targetNumber->Assign( "0" );
		targetNumber->SetFlag( (lCode == kTooLarge) ? kfInfinity : kfQNaN );
	}

	return lCode;
}

bool lzf_half_mode( RoundingMode rmMode )
{
	switch ( rmMode )
	{
	case RM_round_half_up:
	case RM_round_half_even:
	case RM_round_half_down:
	case RM_round_half_odd:
	case RM_round_default:
		return true;

	default:
		return false;
	}
}

/*
	**Whether two widths' answers settle the rounding at lPlaces.** The
	later lies d from the earlier; with the guard doubled between them its
	own error is taken to be well inside d. So the rounding is settled when
	the nearest place it changes lies more than 2 d away, and a slack of
	half the guard's places more, which an answer that two widths happened
	to give alike cannot meet by accident. Every operand here has no more
	places than the working precision, which the caller has set to the
	wider width, so this arithmetic is exact.
*/

bool lzf_settled( CLZNumber* pNow, CLZNumber* pBefore, long lPlaces, long lGuard, bool bHalves )
{
	long		l_base = pNow->m_lBase;
	CLZNumber	d, nearest, distance, slack, two, four, left, right;

	lz_subtract( pNow, pBefore, &d );
	lz_abs( &d );

	// The nearest value of lPlaces places, and how far the answer is from it...
	nearest.Assign( pNow );
	nearest.Round( RM_round_half_even, lPlaces );
	lz_subtract( pNow, &nearest, &distance );
	lz_abs( &distance );

	lzf_unit( slack, lPlaces + (lGuard / 2), l_base );
	lzf_whole( two, 2, l_base );
	lzf_whole( four, 4, l_base );

	if ( bHalves )
	{
		// A half lies unit/2 - distance away: settled when that passes
		//	2 d + slack, or unit > 2 distance + 4 d + 2 slack...
		CLZNumber	twiceDistance, fourD, twiceSlack, sum;

		lzf_unit( left, lPlaces, l_base );
		lz_multiply( &two, &distance, &twiceDistance );
		lz_multiply( &four, &d, &fourD );
		lz_multiply( &two, &slack, &twiceSlack );
		lz_add( &twiceDistance, &fourD, &sum );
		lz_add( &sum, &twiceSlack, &right );
	}
	else
	{
		// A place itself lies distance away...
		CLZNumber	twiceD;

		left.Assign( &distance );
		lz_multiply( &two, &d, &twiceD );
		lz_add( &twiceD, &slack, &right );
	}

	return left.Compare( &right ) == kGreaterThan;
}

/*
	**What an evaluation reports**: its answer, worked out at the working
	precision it is given, and whether that answer is known exact -- an
	evaluation can know it only of exact arithmetic, as at a rate of nought.
	An answer that merely happens to end short is not taken for exact: a
	tiny rate's (1 - v) / i can lose the difference to cancellation at a
	narrow width and come out a round number there.
*/

typedef std::function<long( CLZNumber* pResult, bool* pExact )>	LZFinanceEvaluation;

/*
	**Which side of a boundary the answer lies**, decided exactly: *pSide
	the sign of the answer less half of pTwiceAt -- twice the boundary,
	since a half does not end in an odd base, and twice it always does.
	*pKnown false where it cannot be decided exactly, and the widths'
	answer then stands.
*/

typedef std::function<long( CLZNumber* pTwiceAt, int* pSide, bool* pKnown )>	LZFinanceBoundary;

/*
	**The boundary nearest a value**, doubled -- a place, for a directed
	mode, or the half between two, for a half mode -- and pLow the place at
	or below it. Exact, at a working precision the caller sets wide.
*/

void lzf_twice_boundary( CLZNumber* pNear, long lPlaces, bool bHalves, long lBase, CLZNumber* pTwiceAt,
						 CLZNumber* pLow )
{
	CLZNumber	nearest, two, twice, unit;

	lzf_whole( two, 2, lBase );
	lzf_unit( unit, lPlaces, lBase );
	nearest.Assign( pNear );
	nearest.Round( RM_round_half_even, lPlaces );
	lz_multiply( &two, &nearest, &twice );

	if ( !bHalves )
	{
		pTwiceAt->Assign( &twice );
		pLow->Assign( &nearest );
	}
	else if ( pNear->Compare( &nearest ) == kLessThan )
	{
		lz_subtract( &twice, &unit, pTwiceAt );
		lz_subtract( &nearest, &unit, pLow );
	}
	else
	{
		lz_add( &twice, &unit, pTwiceAt );
		pLow->Assign( &nearest );
	}
}

/*
	**A value that rounds as the answer does**, given which side of the
	boundary it lies: for a half mode the place beside the half on that
	side, which every half mode rounds to; for a directed mode a value a
	place further in, strictly between the boundary and the next place;
	on the boundary, the boundary itself. A half that the answer lies on
	is the place nearer nought, in size, and half a place more: in an even
	base the digit of half and an end, in an odd one the middle digit
	repeated, of which a few are written and RoundMiddleRepeating takes
	for all -- see *pMiddle.
*/

void lzf_rounds_as( CLZNumber* pLow, int iSide, long lPlaces, bool bHalves, long lBase, CLZNumber* pValue,
					bool* pMiddle )
{
	CLZNumber	unit, finer, high;

	*pMiddle = false;
	lzf_unit( unit, lPlaces, lBase );
	lzf_unit( finer, lPlaces + 1, lBase );
	lz_add( pLow, &unit, &high );

	if ( !bHalves )
	{
		if ( iSide > 0 )
			lz_add( pLow, &finer, pValue );
		else if ( iSide < 0 )
			lz_subtract( pLow, &finer, pValue );
		else
			pValue->Assign( pLow );

		return;
	}

	if ( iSide != 0 )
	{
		pValue->Assign( (iSide > 0) ? &high : pLow );
		return;
	}

	// The place nearer nought, in size, and the half's digits after it...
	CLZNumber	inner, digit, step, half, grown;
	CLZNumber	lowSign;

	lowSign.Assign( pLow );

	// Below nought when the place below it is: the place above is then nought or below...
	bool		b_negative = (lzf_sign_of( &lowSign ) < 0);
	long		l_count = ((lBase % 2) == 0) ? 1 : 4;

	inner.Assign( b_negative ? &high : pLow );
	lz_abs( &inner );
	lzf_whole( digit, lBase / 2, lBase );
	lzf_whole( half, 0, lBase );

	for ( long k = 1; k <= l_count; k++ )
	{
		lzf_unit( step, lPlaces + k, lBase );
		lz_multiply( &digit, &step, &grown );
		lz_add( &half, &grown, &step );
		half.Assign( &step );
	}

	lz_add( &inner, &half, pValue );

	if ( b_negative )
		lz_negate( pValue );

	*pMiddle = true;
}

/*
	**The answer, correctly rounded into the target**: evaluate works it out
	in lBase at whatever working precision it is given. One known exact is
	taken at once, and written short if it ends within the places, or else
	rounded there; any other is widened until settled -- see lzf_settled --
	then rounded in the target's own mode and written to the width. One not
	settled at the cap is placed against the boundary it lies by, where
	boundary can decide it. The caller's working precision is the answer's
	places.
*/

long lzf_answer( const LZFinanceEvaluation& evaluate, long lBase, CLZNumber* targetNumber,
				 const LZFinanceBoundary& boundary = nullptr )
{
	long			l_places = glWorkingPrecision;
	RoundingMode	rm_mode = targetNumber->m_rmMode;
	RoundingDigit	rd_digit = targetNumber->m_rdDigit;
	bool			b_halves = lzf_half_mode( targetNumber->OwnMode() );
	long			l_first = lzf_guard( 16, lBase );
	long			l_cap = l_places + lzf_guard( 64, lBase );
	long			lResult = kNoError;
	long			l_round = (rd_digit == RD_digit_zero) ? 0 : l_places;
	CLZNumber		now;
	CLZNumber		before;
	bool			b_before = false;
	bool			b_exact = false;
	bool			b_settled = false;
	bool			b_on_boundary = false;

	{
		CLZFinancePrecision	keep;
		CLZFinanceWork		work;

		for ( long l_guard = l_first; ; l_guard = std::min( 2 * l_guard, l_cap ) )
		{
			glWorkingPrecision = l_places + l_guard;
			now.SetBase( lBase, false );
			now.SetPrecision( glWorkingPrecision );

			lResult = evaluate( &now, &b_exact );

			if ( lResult != kNoError )
				break;

			if ( lzf_unusable( &now ) )
			{
				lResult = kUndefinedResult;
				break;
			}

			if ( now.m_lBase != lBase )
				now.SetBase( lBase );

			if ( b_exact )
				break;

			if ( b_before && lzf_settled( &now, &before, l_round, l_guard, b_halves ) )
			{
				b_settled = true;
				break;
			}

			if ( l_guard >= l_cap )
				break;

			before.Assign( &now );
			b_before = true;
		}

		/*
			Not settled at the cap: on a boundary or next to it, so placed
			against it exactly where that can be decided, and replaced by a
			value that rounds as it does -- see lzf_rounds_as...
		*/
		if ( (lResult == kNoError) && !b_exact && !b_settled && boundary )
		{
			CLZNumber	twiceAt, low, value;
			int			i_side = 0;
			bool		b_known = false;

			glWorkingPrecision = l_cap + lzf_guard( 8, lBase );
			lzf_twice_boundary( &now, l_round, b_halves, lBase, &twiceAt, &low );

			if ( (boundary( &twiceAt, &i_side, &b_known ) == kNoError) && b_known )
			{
				lzf_rounds_as( &low, i_side, l_round, b_halves, lBase, &value, &b_on_boundary );
				now.Assign( &value );
			}
		}
	}

	if ( lResult != kNoError )
		return lzf_refuse( targetNumber, lResult );

	targetNumber->Assign( &now );
	targetNumber->m_rmMode = rm_mode;
	targetNumber->m_rdDigit = rd_digit;
	targetNumber->SetPrecision( l_places );

	if ( b_exact && (now.m_lRadix <= l_places) && (rd_digit != RD_digit_zero) )
	{
		// Exact, and short enough to be the answer as it stands...
		targetNumber->TrimTrailing();
	}
	else
	{
		if ( b_on_boundary )
			targetNumber->RoundMiddleRepeating();
		else
			targetNumber->Round();

		if ( targetNumber->m_lRadix < l_places )
			targetNumber->PadRight( l_places - targetNumber->m_lRadix );
	}

	return kNoError;
}

// Every operand present and usable, the target writable, and the rate above
//	-100 percent: kNoError, or what to refuse with...
long lzf_check( std::initializer_list<CLZNumber*> operands, CLZNumber* rate, CLZNumber* targetNumber )
{
	if ( targetNumber == nullptr )
		return kFailed;

	if ( targetNumber->IsConstant() )
		return kTargetIsConstant;

	for ( CLZNumber* p : operands )
	{
		if ( (p == nullptr) || lzf_unusable( p ) )
			return kFailed;
	}

	if ( rate != nullptr )
	{
		CLZNumber	floor;

		floor.Assign( -100L );

		if ( rate->Compare( &floor ) != kGreaterThan )
			return kFailed;
	}

	return kNoError;
}

/*
	**An annuity's working values** at the working precision, in lBase:
	i = rate / 100, 1 + i, and the factor 1 + i S that payments at the
	start of each period carry.
*/

struct CLZAnnuity
{
	CLZNumber	one;
	CLZNumber	i;
	CLZNumber	onePlusI;
	CLZNumber	factor;
	bool		zeroRate = false;

	long Prepare( CLZNumber* rate, PaymentTiming timing, long lBase )
	{
		CLZNumber	r;
		CLZNumber	hundred;

		lzf_whole( one, 1, lBase );
		lzf_whole( hundred, 100, lBase );
		lzf_in_base( r, rate, lBase );

		zeroRate = r.IsZero();

		long	lResult = lz_divide( &r, &hundred, &i );

		if ( lResult == kNoError )
			lResult = lz_add( &one, &i, &onePlusI );

		if ( lResult == kNoError )
		{
			if ( timing == PT_begin )
				factor.Assign( &onePlusI );
			else
				factor.Assign( &one );
		}

		return lResult;
	}

	// (1 + i)^n...
	long Growth( CLZNumber* n, CLZNumber* growth )
	{
		return lz_power( &onePlusI, n, growth );
	}
};

// A working precision at which sums and products of the operands are exact:
//	their places together, past the working width...
long lzf_exact_width( std::initializer_list<CLZNumber*> operands )
{
	long	l_width = glWorkingPrecision;

	for ( CLZNumber* p : operands )
		l_width += p->m_lRadix;

	return l_width;
}

// A quotient worked at lWidth is exact when it ends before the width: the
//	engine writes an exact quotient short, any other to its width...
bool lzf_ended_before( CLZNumber* pValue, long lWidth )
{
	return pValue->m_lRadix < lWidth;
}

// Collects the first error of a run of engine calls...
struct CLZSteps
{
	long	lResult = kNoError;

	CLZSteps& operator<<( long lStep )
	{
		if ( lResult == kNoError )
			lResult = lStep;

		return *this;
	}
};


/////////////////////////////////////////////////////////////////
//  Exact signs: the equations cleared of their divisions
/////////////////////////////////////////////////////////////////

/*
	**The equations cleared**, for an answer the widths leave in doubt --
	see the note at the top. The annuity's equation times D r, and the net
	present value times (100 + r)^T, are sums of products of the operands,
	100 and 100 + r: numbers that end, whose products the engine works
	exactly at a width counting all their places. Only for a whole term,
	though, operands all in the one base -- a number that ends in one need
	not in another -- and not past kExactDigits digits worked, beyond which
	*pKnown is false and the widths' answer stands.
*/

const long	kExactDigits = 40000;

// A whole count of no more than lLimit, as a long: false for anything else...
bool lzf_count( CLZNumber* pValue, long lLimit, long* pCount )
{
	if ( !pValue->IsInteger() || pValue->IsNegative() )
		return false;

	CLZNumber	limit, decimal;

	lzf_whole( limit, lLimit, pValue->m_lBase );

	if ( pValue->Compare( &limit ) == kGreaterThan )
		return false;

	decimal.Assign( pValue );

	if ( decimal.m_lBase != 10 )
		decimal.SetBase( 10 );

	char*	s = decimal.GetStringRep();

	*pCount = std::strtol( s, nullptr, 10 );
	std::free( s );
	return true;
}

// Twice a value, exactly...
void lzf_twice( CLZNumber* pValue, CLZNumber& twice )
{
	CLZFinancePrecision	keep;
	CLZNumber			two;

	glWorkingPrecision = pValue->m_lRadix + 2;
	lzf_whole( two, 2, pValue->m_lBase );
	lz_multiply( pValue, &two, &twice );
}

/*
	**Which side of a boundary an annuity's pv, pmt or fv lies**: the
	equation is linear in each, rising with it -- by (1 + i)^n, by the
	payments' worth, by one -- so the answer lies above a value where the
	equation there is negative. Put in at twice the boundary, with twice
	the other two, which doubles the equation and leaves its sign.
*/

long lzf_annuity_sign( CLZNumber* n, CLZNumber* rate, CLZNumber* pv, CLZNumber* pmt, CLZNumber* fv,
					   PaymentTiming timing, long lBase, int* pSign, bool* pKnown );

enum AnnuitySlot { AS_pv, AS_pmt, AS_fv };

long lzf_annuity_side( CLZNumber* n, CLZNumber* rate, CLZNumber* pv, CLZNumber* pmt, CLZNumber* fv,
					   AnnuitySlot slot, CLZNumber* pTwiceAt, PaymentTiming timing, long lBase,
					   int* pSide, bool* pKnown )
{
	CLZNumber	twice[ 3 ];
	CLZNumber*	operands[ 3 ] = { pv, pmt, fv };
	int			i_sign = 0;

	for ( int k = 0; k < 3; k++ )
	{
		if ( k == slot )
			twice[ k ].Assign( pTwiceAt );
		else
			lzf_twice( operands[ k ], twice[ k ] );
	}

	long	lResult = lzf_annuity_sign( n, rate, &twice[ 0 ], &twice[ 1 ], &twice[ 2 ], timing, lBase, &i_sign, pKnown );

	*pSide = -i_sign;
	return lResult;
}

// x^k for a whole k by squaring, exact at the working precision the caller
//	has set wide enough for its places...
long lzf_exact_power( CLZNumber* pX, long lCount, long lBase, CLZNumber* pResult )
{
	CLZNumber	square, next;
	CLZSteps	steps;

	lzf_whole( *pResult, 1, lBase );
	square.Assign( pX );
	square.SetPrecision( glWorkingPrecision );

	for ( long k = lCount; k > 0; k >>= 1 )
	{
		if ( k & 1 )
		{
			steps << lz_multiply( pResult, &square, &next );
			pResult->Assign( &next );
		}

		if ( k > 1 )
		{
			steps << lz_multiply( &square, &square, &next );
			square.Assign( &next );
		}
	}

	return steps.lResult;
}

/*
	**The sign of the annuity's equation**, exactly:

		pv (1 + i)^n + pmt (1 + i S) ((1 + i)^n - 1) / i + fv

	is, times D r, with Q = (100 + r)^n and D = 100^n,

		pv Q r + pmt (100 + r S) (Q - D) + fv D r

	so its sign is that one's times the rate's -- and at a rate of nought,
	pv + pmt n + fv's.
*/

long lzf_annuity_sign( CLZNumber* n, CLZNumber* rate, CLZNumber* pv, CLZNumber* pmt, CLZNumber* fv,
					   PaymentTiming timing, long lBase, int* pSign, bool* pKnown )
{
	*pKnown = false;

	for ( CLZNumber* p : { n, rate, pv, pmt, fv } )
	{
		if ( p->m_lBase != lBase )
			return kNoError;
	}

	long	l_n = 0;

	if ( !lzf_count( n, kExactDigits, &l_n ) )
		return kNoError;

	if ( l_n * (rate->m_lDigitsLength + 3) > kExactDigits )
		return kNoError;

	CLZFinancePrecision	keep;

	glWorkingPrecision = (l_n + 2) * rate->m_lRadix + pv->m_lRadix + pmt->m_lRadix + fv->m_lRadix + 8;

	CLZNumber	r, present, payment, future, hundred, a, q, d, c, gap;
	CLZNumber	t1, t2, t3, u1, u2, u3, sum, e;
	CLZSteps	steps;

	lzf_in_base( r, rate, lBase );
	lzf_in_base( present, pv, lBase );
	lzf_in_base( payment, pmt, lBase );
	lzf_in_base( future, fv, lBase );
	lzf_whole( hundred, 100, lBase );

	if ( r.IsZero() )
	{
		steps << lz_multiply( &payment, n, &t1 )
			  << lz_add( &present, &t1, &sum )
			  << lz_add( &sum, &future, &e );

		if ( steps.lResult == kNoError )
		{
			*pSign = lzf_sign_of( &e );
			*pKnown = true;
		}

		return kNoError;
	}

	steps << lz_add( &hundred, &r, &a )
		  << lzf_exact_power( &a, l_n, lBase, &q )
		  << lzf_exact_power( &hundred, l_n, lBase, &d )
		  << lz_subtract( &q, &d, &gap );

	c.Assign( (timing == PT_begin) ? &a : &hundred );

	steps << lz_multiply( &present, &q, &t1 ) << lz_multiply( &t1, &r, &u1 )
		  << lz_multiply( &payment, &c, &t2 ) << lz_multiply( &t2, &gap, &u2 )
		  << lz_multiply( &future, &d, &t3 ) << lz_multiply( &t3, &r, &u3 )
		  << lz_add( &u1, &u2, &sum ) << lz_add( &sum, &u3, &e );

	if ( steps.lResult == kNoError )
	{
		*pSign = lzf_sign_of( &e ) * (r.IsNegative() ? -1 : 1);
		*pKnown = true;
	}

	return kNoError;
}

/*
	**The net present value cleared**: with a = 100 + r and T the last
	period, the value is Σ flow_t (100 / a)^t, which is pSum / pScale for

		pSum = Σ flow_t 100^t a^(T - t),	pScale = a^T

	both worked exactly by Horner's rule. The working precision is left
	wide enough for those and a product of either with lExtraPlaces more --
	the caller keeps its own with a CLZFinancePrecision.
*/

long lzf_npv_cleared( CLZNumber* rate, CLZNumber** flows, long* counts, long groups, long lBase, long lExtraPlaces,
					  CLZNumber* pSum, CLZNumber* pScale, bool* pKnown )
{
	*pKnown = false;

	if ( rate->m_lBase != lBase )
		return kNoError;

	long	l_periods = 0;
	long	l_flow_places = 0;

	for ( long j = 0; j < groups; j++ )
	{
		if ( flows[ j ]->m_lBase != lBase )
			return kNoError;

		l_flow_places = std::max( l_flow_places, flows[ j ]->m_lRadix );

		if ( j > 0 )
			l_periods += (counts == nullptr) ? 1 : counts[ j ];

		if ( l_periods * (rate->m_lDigitsLength + 3) > kExactDigits / 2 )
			return kNoError;
	}

	glWorkingPrecision = (l_periods + 1) * rate->m_lRadix + l_flow_places + lExtraPlaces + 8;

	CLZNumber	r, a, hundred, power, sum, next, term, scaled;
	CLZSteps	steps;

	lzf_in_base( r, rate, lBase );
	lzf_whole( hundred, 100, lBase );
	lzf_whole( power, 1, lBase );
	lzf_whole( *pScale, 1, lBase );
	steps << lz_add( &hundred, &r, &a );
	lzf_in_base( *pSum, flows[ 0 ], lBase );

	for ( long j = 1; (j < groups) && (steps.lResult == kNoError); j++ )
	{
		long	l_count = (counts == nullptr) ? 1 : counts[ j ];

		for ( long k = 0; (k < l_count) && (steps.lResult == kNoError); k++ )
		{
			steps << lz_multiply( pSum, &a, &next )
				  << lz_multiply( &power, &hundred, &scaled );
			power.Assign( &scaled );
			steps << lz_multiply( flows[ j ], &power, &term )
				  << lz_add( &next, &term, pSum )
				  << lz_multiply( pScale, &a, &scaled );
			pScale->Assign( &scaled );
		}
	}

	*pKnown = (steps.lResult == kNoError);
	return kNoError;
}


/////////////////////////////////////////////////////////////////
//  Roots: the rate, the rate of return, the yield
/////////////////////////////////////////////////////////////////

/*
	**A function whose root is the answer**: f( x, value ) works f at x out
	at the working precision it is given. The rate of an annuity, the
	internal rate of return and a bond's yield are each where such a
	function -- the annuity's equation, the net present value, the price
	less its price -- is nought.
*/

typedef std::function<long( CLZNumber* pX, CLZNumber* pValue )>	LZFinanceFunction;

/*
	**f's sign at x decided exactly**, where it can be -- see the equations
	cleared, above -- for a point the widths cannot settle: *pKnown false
	where it cannot.
*/

typedef std::function<long( CLZNumber* pX, int* pSign, bool* pKnown )>	LZFinanceExactSign;

/*
	**A bracket that holds no root**, as lzf_narrow finds one: a sign taken
	at a narrow width can be wrong where the function is small, near the
	root, and a bracket built on it is then not one. The root's search
	brackets again at the wider width. Never returned to a host...
*/

const long	kBracketLost = -1001;

// Points a bracket's step is sampled at where there may be several roots...
const long	kRootSamples = 8;

/*
	**The sign of f at x, settled**: f worked at widths doubling from the
	answer's places plus a guard, until two agree in sign and the later
	lies further from nought than twice their difference and a slack --
	as lzf_settled has it for an answer. One not settled at the cap is
	decided by exact, where that is given and can; otherwise one that stays
	within reach of nought there is nought: x is a root, exactly or past
	any width the cap reaches.
*/

long lzf_settled_sign( const LZFinanceFunction& f, CLZNumber* pX, long lPlaces, long lBase, int* pSign,
					   const LZFinanceExactSign* pExact = nullptr )
{
	CLZFinancePrecision	keep;
	long				l_first = lzf_guard( 16, lBase );
	long				l_cap = lPlaces + lzf_guard( 64, lBase );
	CLZNumber			now, before, x, two;
	bool				b_before = false;

	for ( long l_guard = l_first; ; l_guard = std::min( 2 * l_guard, l_cap ) )
	{
		glWorkingPrecision = lPlaces + l_guard;
		lzf_in_base( x, pX, lBase );
		lzf_whole( two, 2, lBase );
		now.SetBase( lBase, false );
		now.SetPrecision( glWorkingPrecision );

		long	lResult = f( &x, &now );

		if ( lResult != kNoError )
			return lResult;

		if ( lzf_unusable( &now ) )
			return kUndefinedResult;

		int			s_now = lzf_sign_of( &now );
		CLZNumber	magnitude, slack;

		magnitude.Assign( &now );
		lz_abs( &magnitude );
		lzf_unit( slack, lPlaces + (l_guard / 2), lBase );

		if ( b_before && (s_now != 0) && (s_now == lzf_sign_of( &before )) )
		{
			CLZNumber	d, twiceD, bound;

			lz_subtract( &now, &before, &d );
			lz_abs( &d );
			lz_multiply( &two, &d, &twiceD );
			lz_add( &twiceD, &slack, &bound );

			if ( magnitude.Compare( &bound ) == kGreaterThan )
			{
				*pSign = s_now;
				return kNoError;
			}
		}

		if ( l_guard >= l_cap )
		{
			bool	b_known = false;

			if ( (pExact != nullptr) && *pExact && ((*pExact)( pX, pSign, &b_known ) == kNoError) && b_known )
				return kNoError;

			*pSign = (magnitude.Compare( &slack ) == kGreaterThan) ? s_now : 0;
			return kNoError;
		}

		before.Assign( &now );
		b_before = true;
	}
}

/*
	**The sign of f at a point, a nought not taken on trust**: worked at the
	working precision, and where that gives nought, settled across widths.
	A width counted in places can lose a small value altogether -- the
	annuity's equation with payments at the start of each period goes to
	nought with 1 + i, so near -100 percent it is smaller than the width --
	and a nought that is only that is no root.
*/

long lzf_sign_at( const LZFinanceFunction& f, CLZNumber* pX, CLZNumber* pValue, long lPlaces, int* pSign )
{
	long	lResult = f( pX, pValue );

	if ( lResult != kNoError )
		return lResult;

	if ( lzf_unusable( pValue ) )
		return kUndefinedResult;

	*pSign = lzf_sign_of( pValue );

	if ( *pSign == 0 )
		lResult = lzf_settled_sign( f, pX, lPlaces, pX->m_lBase, pSign );

	return lResult;
}

// A value of the sign given and next to no size, for a point whose own value
//	the width lost: the Illinois step can interpolate through it...
void lzf_token( CLZNumber& value, int iSign, long lBase )
{
	lzf_unit( value, glWorkingPrecision, lBase );

	if ( iSign < 0 )
		lz_negate( &value );
}

/*
	**[a, b] narrowed about the root**, f of opposite signs at its ends, by
	the Illinois method -- regula falsi, the end that stays twice running
	having its value halved, so neither end sticks -- with a bisection
	every fourth step besides, which guarantees progress whatever f's
	shape. It stops when the bracket is no wider than the tolerance or f
	is nought at a point, leaving the estimate in pRoot. At the working
	precision the caller sets.
*/

long lzf_narrow( const LZFinanceFunction& f, CLZNumber& a, CLZNumber& b, CLZNumber* pTolerance, CLZNumber* pRoot,
				 long lPlaces )
{
	long		l_base = a.m_lBase;
	CLZNumber	fa, fb, two;
	long		lResult;
	int			i_kept = 0;		// +1 when b was replaced last, -1 when a was
	int			s_a = 0;
	int			s_b = 0;

	lzf_whole( two, 2, l_base );

	if ( ((lResult = lzf_sign_at( f, &a, &fa, lPlaces, &s_a )) != kNoError) ||
		 ((lResult = lzf_sign_at( f, &b, &fb, lPlaces, &s_b )) != kNoError) )
		return lResult;

	if ( s_a == 0 )
	{
		pRoot->Assign( &a );
		return kNoError;
	}

	if ( s_b == 0 )
	{
		pRoot->Assign( &b );
		return kNoError;
	}

	// Signs alike: a narrower width took a sign wrongly, so the bracket holds nothing...
	if ( s_a == s_b )
		return kBracketLost;

	if ( lzf_sign_of( &fa ) == 0 )
		lzf_token( fa, s_a, l_base );

	if ( lzf_sign_of( &fb ) == 0 )
		lzf_token( fb, s_b, l_base );

	for ( int i = 0; i < 2000; i++ )
	{
		CLZNumber	width, c, fc;

		lz_subtract( &b, &a, &width );
		lz_abs( &width );

		if ( width.Compare( pTolerance ) != kGreaterThan )
			break;

		bool	b_bisect = ((i % 4) == 3);

		if ( !b_bisect )
		{
			// c = b - fb (b - a) / (fb - fa), strictly inside or a bisection...
			CLZNumber	span, denominator, product, step;

			lz_subtract( &fb, &fa, &denominator );

			if ( lzf_sign_of( &denominator ) == 0 )
			{
				b_bisect = true;
			}
			else
			{
				lz_subtract( &b, &a, &span );
				lz_multiply( &fb, &span, &product );
				lz_divide( &product, &denominator, &step );
				lz_subtract( &b, &step, &c );

				CLZNumber&	low = (a.Compare( &b ) == kLessThan) ? a : b;
				CLZNumber&	high = (a.Compare( &b ) == kLessThan) ? b : a;

				if ( (c.Compare( &low ) != kGreaterThan) || (c.Compare( &high ) != kLessThan) )
					b_bisect = true;
			}
		}

		if ( b_bisect )
		{
			CLZNumber	sum;

			lz_add( &a, &b, &sum );
			lz_divide( &sum, &two, &c );
		}

		int	s_c = 0;

		if ( (lResult = lzf_sign_at( f, &c, &fc, lPlaces, &s_c )) != kNoError )
			return lResult;

		if ( s_c == 0 )
		{
			pRoot->Assign( &c );
			return kNoError;
		}

		if ( lzf_sign_of( &fc ) == 0 )
			lzf_token( fc, s_c, l_base );

		/*
			Each end keeps its sign throughout, so c takes the place of the end
			whose sign it shares. Not read from that end's value: the Illinois
			halving wears a value kept long enough down to nought, at a width
			counted in places, and a nought there once put c in place of the
			wrong end -- the bracket then no longer held the root. A value
			worn away is a token of its sign again...
		*/
		if ( s_c == s_b )
		{
			b.Assign( &c );
			fb.Assign( &fc );

			if ( i_kept == 1 )
			{
				CLZNumber	halved;

				lz_divide( &fa, &two, &halved );
				fa.Assign( &halved );

				if ( lzf_sign_of( &fa ) == 0 )
					lzf_token( fa, s_a, l_base );
			}

			i_kept = 1;
		}
		else
		{
			a.Assign( &c );
			fa.Assign( &fc );

			if ( i_kept == -1 )
			{
				CLZNumber	halved;

				lz_divide( &fb, &two, &halved );
				fb.Assign( &halved );

				if ( lzf_sign_of( &fb ) == 0 )
					lzf_token( fb, s_b, l_base );
			}

			i_kept = -1;
		}
	}

	CLZNumber	sum;

	lz_add( &a, &b, &sum );
	return lz_divide( &sum, &two, pRoot );
}

/*
	**A bracket about the root nearest the guess**: f is worked at points
	stepping out from the guess either side, a percentage point and then
	doubling, until its sign changes between one point and the next.
	Below, the domain's floor is approached by halving the distance to it
	rather than passed. kNoSolution if neither side changes sign in reach,
	which is past 10^27 above.

	**Where there may be several roots** -- flows that change sign more
	than once -- each step's stretch, either side, is sampled at lSamples
	points, and the points of both sides tried in order of their distance
	from the guess. Stepping alone saw no change of sign across a stretch
	holding two roots, and answered none for flows of 32, -36 and 10, whose
	rates of return are -37.5 and -50 percent; and it tried a whole step on
	one side before the other, so with roots at 25 and 100 percent and a
	guess of 60 it answered 100. The nearest is now the nearest at the
	samples' spacing, an lSamples-th of the step. One sign change means one
	root, and one sample a step is enough.
*/

long lzf_bracket( const LZFinanceFunction& f, CLZNumber* pGuess, CLZNumber* pFloor, long lBase,
				  CLZNumber& a, CLZNumber& b, long lPlaces, long lSamples = 1 )
{
	CLZNumber	guess, fGuess, upPrev, downPrev, step, two, samples;
	long		lResult;
	bool		b_upOpen = true;
	bool		b_downOpen = true;

	lzf_whole( two, 2, lBase );
	lzf_whole( step, 1, lBase );
	lzf_whole( samples, std::max( 1L, lSamples ), lBase );

	if ( pGuess != nullptr )
		lzf_in_base( guess, pGuess, lBase );
	else
		lzf_whole( guess, 0, lBase );

	int	s_guess = 0;

	if ( (lResult = lzf_sign_at( f, &guess, &fGuess, lPlaces, &s_guess )) != kNoError )
		return lResult;

	if ( s_guess == 0 )
	{
		a.Assign( &guess );
		b.Assign( &guess );
		return kNoError;
	}

	int	s_upPrev = s_guess;
	int	s_downPrev = s_guess;

	upPrev.Assign( &guess );
	downPrev.Assign( &guess );

	for ( int k = 0; (k < 92) && (b_upOpen || b_downOpen); k++ )
	{
		CLZNumber	up, down;

		lz_add( &guess, &step, &up );

		// Down by the step, or half way to the floor when that would pass it...
		lz_subtract( &guess, &step, &down );

		if ( (pFloor != nullptr) && (down.Compare( pFloor ) != kGreaterThan) )
		{
			CLZNumber	gap, half;

			lz_subtract( &downPrev, pFloor, &gap );
			lz_divide( &gap, &two, &half );
			lz_add( pFloor, &half, &down );
		}

		// This step's points either side, a sample apart, out to up and down...
		CLZNumber	upSpan, downSpan, upGap, downGap;

		lz_subtract( &up, &upPrev, &upSpan );
		lz_subtract( &downPrev, &down, &downSpan );
		lz_divide( &upSpan, &samples, &upGap );
		lz_divide( &downSpan, &samples, &downGap );

		std::vector<CLZNumber>	ups( static_cast<size_t>( std::max( 1L, lSamples ) ) );
		std::vector<CLZNumber>	downs( ups.size() );

		for ( size_t j = 0; j < ups.size(); j++ )
		{
			CLZNumber	count, offset;

			lzf_whole( count, static_cast<long>( j ) + 1, lBase );

			if ( j + 1 == ups.size() )
			{
				ups[ j ].Assign( &up );
				downs[ j ].Assign( &down );
				continue;
			}

			lz_multiply( &upGap, &count, &offset );
			lz_add( &upPrev, &offset, &ups[ j ] );
			lz_multiply( &downGap, &count, &offset );
			lz_subtract( &downPrev, &offset, &downs[ j ] );
		}

		// Both sides' points in order of distance from the guess...
		size_t	i_up = 0;
		size_t	i_down = 0;

		while ( (i_up < ups.size() && b_upOpen) || (i_down < downs.size() && b_downOpen) )
		{
			bool	b_up;

			if ( !(i_up < ups.size() && b_upOpen) )
				b_up = false;
			else if ( !(i_down < downs.size() && b_downOpen) )
				b_up = true;
			else
			{
				CLZNumber	upDistance, downDistance;

				lz_subtract( &ups[ i_up ], &guess, &upDistance );
				lz_subtract( &guess, &downs[ i_down ], &downDistance );
				b_up = (upDistance.Compare( &downDistance ) != kGreaterThan);
			}

			CLZNumber&	x = b_up ? ups[ i_up++ ] : downs[ i_down++ ];
			CLZNumber	fx;
			int			s_x = 0;

			lResult = lzf_sign_at( f, &x, &fx, lPlaces, &s_x );

			if ( lResult != kNoError )
			{
				// Past where the function can be worked...
				if ( b_up )
					b_upOpen = false;
				else
					b_downOpen = false;

				continue;
			}

			if ( s_x == 0 )
			{
				a.Assign( &x );
				b.Assign( &x );
				return kNoError;
			}

			if ( b_up )
			{
				if ( s_x != s_upPrev )
				{
					a.Assign( &upPrev );
					b.Assign( &x );
					return kNoError;
				}

				upPrev.Assign( &x );
				s_upPrev = s_x;
			}
			else
			{
				if ( s_x != s_downPrev )
				{
					a.Assign( &x );
					b.Assign( &downPrev );
					return kNoError;
				}

				downPrev.Assign( &x );
				s_downPrev = s_x;
			}
		}

		CLZNumber	doubled;

		lz_multiply( &step, &two, &doubled );
		step.Assign( &doubled );
	}

	return kNoSolution;
}

/*
	**The root of f nearest the guess, correctly rounded into the target.**
	Bracketed, then narrowed at a width that doubles each round; from each
	estimate the answer's candidate, and the stretch of values that round
	to it -- half a unit either side for the half modes, the unit above
	it for the directed ones. When f's settled signs at the stretch's ends
	differ, the root is inside it and rounds to what anything inside does;
	when one is nought, that end is the root, exactly or past the cap's
	reach, and is rounded as it stands. Otherwise the estimate was not
	near enough, and the next round narrows further. At the cap the
	estimate is rounded as it stands.

	The answer is in lBase, and written to the width: a root exact by
	coincidence is not known to be.
*/

long lzf_root( const LZFinanceFunction& f, CLZNumber* pGuess, CLZNumber* pFloor, long lBase, CLZNumber* targetNumber,
			   const LZFinanceExactSign& exact = nullptr, long lSamples = 1 )
{
	long			l_places = glWorkingPrecision;
	RoundingMode	rm_mode = targetNumber->m_rmMode;
	RoundingDigit	rd_digit = targetNumber->m_rdDigit;
	bool			b_halves = lzf_half_mode( targetNumber->OwnMode() );
	long			l_first = lzf_guard( 16, lBase );
	long			l_cap = l_places + lzf_guard( 64, lBase );
	CLZNumber		a, b, answer;
	long			lResult = kNoError;

	{
		CLZFinancePrecision	keep;
		CLZFinanceWork		work;

		glWorkingPrecision = l_places + l_first;
		lResult = lzf_bracket( f, pGuess, pFloor, lBase, a, b, l_places, lSamples );

		for ( long l_guard = l_first; lResult == kNoError; l_guard = std::min( 2 * l_guard, l_cap ) )
		{
			glWorkingPrecision = l_places + l_guard;

			CLZNumber	tolerance, estimate, candidate, unit, low, high, two;

			lzf_whole( two, 2, lBase );
			lzf_unit( tolerance, l_places + (l_guard / 2), lBase );
			lzf_unit( unit, l_places, lBase );
			a.SetPrecision( glWorkingPrecision );
			b.SetPrecision( glWorkingPrecision );

			lResult = lzf_narrow( f, a, b, &tolerance, &estimate, l_places );

			if ( lResult == kBracketLost )
			{
				lResult = lzf_bracket( f, pGuess, pFloor, lBase, a, b, l_places, lSamples );

				if ( lResult == kNoError )
					lResult = lzf_narrow( f, a, b, &tolerance, &estimate, l_places );

				if ( lResult == kBracketLost )
					lResult = kFailed;
			}

			if ( lResult != kNoError )
				break;

			candidate.Assign( &estimate );
			candidate.Round( b_halves ? RM_round_half_even : RM_round_floor, l_places );

			/*
				The stretch that rounds to the candidate, checked for the root's
				change of sign. Where the root lies past one end by less than the
				tolerance the estimate can fall short of it, and the signs at the
				two ends agree; the estimate then lies within the tolerance of
				that end, and the stretch beyond it is checked instead -- once
				each way at most...
			*/
			bool	b_done = false;

			for ( int i_step = 0; (i_step < 3) && !b_done && (lResult == kNoError); i_step++ )
			{
				if ( b_halves )
				{
					CLZNumber	half;

					lz_divide( &unit, &two, &half );
					lz_subtract( &candidate, &half, &low );
					lz_add( &candidate, &half, &high );
				}
				else
				{
					low.Assign( &candidate );
					lz_add( &candidate, &unit, &high );
				}

				/*
					A stretch reaching below the domain's floor -- a root within half
					a unit of -100 percent -- is checked from the bracket's own lower
					end instead, which lies above the floor and below the root: every
					value between the floor and the stretch's top rounds to the
					candidate as well, and the function cannot be worked below it...
				*/
				if ( (pFloor != nullptr) && (low.Compare( pFloor ) != kGreaterThan) )
					low.Assign( (a.Compare( &b ) == kLessThan) ? &a : &b );

				int	s_low = 0;
				int	s_high = 0;

				if ( ((lResult = lzf_settled_sign( f, &low, l_places, lBase, &s_low, &exact )) != kNoError) ||
					 ((lResult = lzf_settled_sign( f, &high, l_places, lBase, &s_high, &exact )) != kNoError) )
					break;

				if ( s_low == 0 )
				{
					answer.Assign( &low );
					b_done = true;
				}
				else if ( s_high == 0 )
				{
					answer.Assign( &high );
					b_done = true;
				}
				else if ( s_low != s_high )
				{
					CLZNumber	sum;

					lz_add( &low, &high, &sum );
					lz_divide( &sum, &two, &answer );
					b_done = true;
				}
				else
				{
					// Past the end the estimate lies within the tolerance of, if either...
					CLZNumber	toLow, toHigh, moved;

					lz_subtract( &estimate, &low, &toLow );
					lz_subtract( &high, &estimate, &toHigh );
					lz_abs( &toLow );
					lz_abs( &toHigh );

					if ( toHigh.Compare( &tolerance ) != kGreaterThan )
						lz_add( &candidate, &unit, &moved );
					else if ( toLow.Compare( &tolerance ) != kGreaterThan )
						lz_subtract( &candidate, &unit, &moved );
					else
						break;

					candidate.Assign( &moved );
				}
			}

			if ( b_done || (lResult != kNoError) )
				break;

			if ( l_guard >= l_cap )
			{
				answer.Assign( &estimate );
				break;
			}
		}
	}

	if ( lResult != kNoError )
		return lzf_refuse( targetNumber, lResult );

	if ( answer.m_lBase != lBase )
		answer.SetBase( lBase );

	targetNumber->Assign( &answer );
	targetNumber->m_rmMode = rm_mode;
	targetNumber->m_rdDigit = rd_digit;
	targetNumber->SetPrecision( l_places );
	targetNumber->Round();

	if ( targetNumber->m_lRadix < l_places )
		targetNumber->PadRight( l_places - targetNumber->m_lRadix );

	return kNoError;
}


/////////////////////////////////////////////////////////////////
//  Cash flows
/////////////////////////////////////////////////////////////////

// The flows present, usable and counted at least once each: kNoError, or kFailed...
long lzf_check_flows( CLZNumber** flows, long* counts, long groups )
{
	if ( (flows == nullptr) || (groups < 1) )
		return kFailed;

	for ( long j = 0; j < groups; j++ )
	{
		if ( (flows[ j ] == nullptr) || lzf_unusable( flows[ j ] ) )
			return kFailed;

		if ( (j > 0) && (counts != nullptr) && (counts[ j ] < 1) )
			return kFailed;
	}

	return kNoError;
}

/*
	**The net present value at a rate**, at the working precision, in
	lBase: Horner's scheme over the discount d = 1 / (1 + rate/100), from
	the last flow to the first -- one multiplication and one addition a
	period. At a rate of nought it is the flows' sum, worked wide enough to
	be exact, and pExact says so.
*/

long lzf_npv_at( CLZNumber* rate, CLZNumber** flows, long* counts, long groups, long lBase,
				 CLZNumber* pValue, bool* pExact )
{
	CLZAnnuity	a;
	CLZSteps	steps;

	steps << a.Prepare( rate, PT_end, lBase );

	if ( steps.lResult != kNoError )
		return steps.lResult;

	if ( a.zeroRate )
	{
		CLZFinancePrecision	keep;
		long				l_width = glWorkingPrecision;
		CLZNumber			total;

		for ( long j = 0; j < groups; j++ )
			l_width += flows[ j ]->m_lRadix;

		glWorkingPrecision = l_width + 20;
		lzf_whole( total, 0, lBase );

		for ( long j = 0; j < groups; j++ )
		{
			CLZNumber	flow, times, part;

			lzf_in_base( flow, flows[ j ], lBase );
			lzf_whole( times, ((j == 0) || (counts == nullptr)) ? 1 : counts[ j ], lBase );
			steps << lz_multiply( &flow, &times, &part )
				  << lz_add( &total, &part, &total );
		}

		pValue->Assign( &total );

		if ( pExact != nullptr )
			*pExact = true;

		return steps.lResult;
	}

	CLZNumber	d, value;

	steps << lz_reciprocal( &a.onePlusI, &d );
	lzf_whole( value, 0, lBase );

	for ( long j = groups - 1; j >= 1; j-- )
	{
		CLZNumber	flow;
		long		l_times = (counts == nullptr) ? 1 : counts[ j ];

		lzf_in_base( flow, flows[ j ], lBase );

		for ( long k = 0; k < l_times; k++ )
		{
			CLZNumber	carried;

			steps << lz_multiply( &value, &d, &carried )
				  << lz_add( &carried, &flow, &value );
		}
	}

	CLZNumber	first, carried;

	lzf_in_base( first, flows[ 0 ], lBase );
	steps << lz_multiply( &value, &d, &carried )
		  << lz_add( &carried, &first, pValue );
	return steps.lResult;
}



/////////////////////////////////////////////////////////////////
//  Bonds
/////////////////////////////////////////////////////////////////

// A bond's terms readable: frequency 1, 2, 4 or 12, at least one period, a
//	period of some days and settlement within it: kNoError, or kFailed...
long lzf_check_bond( long frequency, long periods, CLZNumber* daysToNext, CLZNumber* daysInPeriod )
{
	if ( (frequency != 1) && (frequency != 2) && (frequency != 4) && (frequency != 12) )
		return kFailed;

	if ( (periods < 1) || (daysToNext == nullptr) || (daysInPeriod == nullptr) ||
		 lzf_unusable( daysToNext ) || lzf_unusable( daysInPeriod ) )
		return kFailed;

	CLZNumber	zero;

	zero.Assign( 0L );

	if ( (daysInPeriod->Compare( &zero ) != kGreaterThan) || (daysToNext->Compare( &zero ) != kGreaterThan) ||
		 (daysToNext->Compare( daysInPeriod ) == kGreaterThan) )
		return kFailed;

	return kNoError;
}

/*
	**A bond's clean price per hundred at a yield**, at the working
	precision, in lBase: with y the yield per period, c the coupon per
	period, w the fraction of the current period still to run and v the
	discount 1 / (1 + y),

		(1 + y)^-w (redemption v^(N-1) + c (1 - v^N) / (1 - v)) - c (1 - w)

	-- each payment discounted over k - 1 + w periods, summed as the
	geometric series it is, less the interest accrued. With one period
	left, simple interest over the fraction:

		(redemption + c) / (1 + w y) - c (1 - w)
*/

long lzf_bond_price_at( CLZNumber* yield, CLZNumber* coupon, CLZNumber* redemption, long frequency, long periods,
						CLZNumber* daysToNext, CLZNumber* daysInPeriod, long lBase, CLZNumber* pPrice )
{
	CLZSteps	steps;
	CLZNumber	one, hundred, perYear, y, c, w, rdv, dsc, e, toRun, accrued, couponIn, yieldIn;

	lzf_whole( one, 1, lBase );
	lzf_whole( hundred, 100, lBase );
	lzf_whole( perYear, frequency, lBase );
	lzf_in_base( yieldIn, yield, lBase );
	lzf_in_base( couponIn, coupon, lBase );
	lzf_in_base( rdv, redemption, lBase );
	lzf_in_base( dsc, daysToNext, lBase );
	lzf_in_base( e, daysInPeriod, lBase );

	CLZNumber	yearly;

	steps << lz_divide( &yieldIn, &hundred, &yearly )
		  << lz_divide( &yearly, &perYear, &y )
		  << lz_divide( &couponIn, &perYear, &c )
		  << lz_divide( &dsc, &e, &w )
		  << lz_subtract( &one, &w, &toRun )
		  << lz_multiply( &c, &toRun, &accrued );

	if ( steps.lResult != kNoError )
		return steps.lResult;

	if ( periods == 1 )
	{
		CLZNumber	owed, wy, simple, discounted;

		steps << lz_add( &rdv, &c, &owed )
			  << lz_multiply( &w, &y, &wy )
			  << lz_add( &one, &wy, &simple )
			  << lz_divide( &owed, &simple, &discounted )
			  << lz_subtract( &discounted, &accrued, pPrice );
		return steps.lResult;
	}

	CLZNumber	n, nLess, coupons, held;

	lzf_whole( n, periods, lBase );
	lzf_whole( nLess, periods - 1, lBase );

	if ( yieldIn.IsZero() )
	{
		// No discount: the redemption and every coupon at face...
		steps << lz_multiply( &c, &n, &coupons )
			  << lz_add( &rdv, &coupons, &held )
			  << lz_subtract( &held, &accrued, pPrice );
		return steps.lResult;
	}

	CLZNumber	onePlusY, back, vLess, vN, v, oneLessVN, oneLessV, series, couponPart, redemptionPart, negW, lead, whole;

	steps << lz_add( &one, &y, &onePlusY )
		  << lz_negate( &nLess, &back )
		  << lz_power( &onePlusY, &back, &vLess )
		  << lz_reciprocal( &onePlusY, &v )
		  << lz_multiply( &vLess, &v, &vN )
		  << lz_subtract( &one, &vN, &oneLessVN )
		  << lz_subtract( &one, &v, &oneLessV )
		  << lz_divide( &oneLessVN, &oneLessV, &series )
		  << lz_multiply( &c, &series, &couponPart )
		  << lz_multiply( &rdv, &vLess, &redemptionPart )
		  << lz_add( &redemptionPart, &couponPart, &whole )
		  << lz_negate( &w, &negW )
		  << lz_power( &onePlusY, &negW, &lead )
		  << lz_multiply( &lead, &whole, &held )
		  << lz_subtract( &held, &accrued, pPrice );
	return steps.lResult;
}


/////////////////////////////////////////////////////////////////
//  Amortisation
/////////////////////////////////////////////////////////////////

/*
	**One period's interest on a balance**: -(balance × rate) / 100, the
	product exact, the quotient worked wide -- exact in base ten, where a
	hundredth ends, and 60 places past the money's in any other -- and then
	rounded once to the money's places in the interest's own rounding mode.
	With no money places given, it is rounded at lWidth instead.
*/

long lzf_period_interest( CLZNumber* balance, CLZNumber* rate, long lMoneyPlaces, long lWidth,
						  RoundingMode rmMode, long lBase, CLZNumber* pInterest )
{
	CLZFinancePrecision	keep;
	CLZNumber			product, owed, hundred;
	CLZSteps			steps;
	long				l_round = (lMoneyPlaces >= 0) ? lMoneyPlaces : lWidth;

	lzf_whole( hundred, 100, lBase );

	glWorkingPrecision = balance->m_lRadix + rate->m_lRadix + 2 + l_round + 60;
	pInterest->SetBase( lBase, false );
	pInterest->SetPrecision( glWorkingPrecision );
	steps << lz_multiply( balance, rate, &product )
		  << lz_negate( &product, &owed )
		  << lz_divide( &owed, &hundred, pInterest );

	if ( steps.lResult == kNoError )
	{
		pInterest->Round( rmMode, l_round );
		pInterest->TrimTrailing();
	}

	return steps.lResult;
}

} // namespace


/////////////////////////////////////////////////////////////////
//  The time value of money
/////////////////////////////////////////////////////////////////

long lzf_tvm_pv( CLZNumber* n, CLZNumber* rate, CLZNumber* pmt, CLZNumber* fv,
				 PaymentTiming timing, CLZNumber* targetNumber )
{
	long	lCheck = lzf_check( { n, rate, pmt, fv }, rate, targetNumber );

	if ( lCheck != kNoError )
		return lzf_refuse( targetNumber, lCheck );

	long	l_base = n->m_lBase;

	return lzf_answer( [&]( CLZNumber* pResult, bool* pExact ) -> long
	{
		CLZAnnuity	a;
		CLZNumber	periods, payment, future;
		CLZSteps	steps;

		steps << a.Prepare( rate, timing, l_base );
		lzf_in_base( periods, n, l_base );
		lzf_in_base( payment, pmt, l_base );
		lzf_in_base( future, fv, l_base );

		if ( a.zeroRate )
		{
			// pv = -(fv + pmt n), worked wide enough to be exact...
			CLZFinancePrecision	keep;
			CLZNumber			paid, sum;

			glWorkingPrecision = lzf_exact_width( { &payment, &periods, &future } );
			steps << lz_multiply( &payment, &periods, &paid )
				  << lz_add( &future, &paid, &sum )
				  << lz_negate( &sum, pResult );
			*pExact = true;
			return steps.lResult;
		}

		/*
			pv = -(fv v + pmt (1 + i S) (1 - v) / i), with v = (1 + i)^-n, the
			discount over the term: the same as dividing by (1 + i)^n, without
			the division. A negative rate over a long term makes (1 + i)^n
			smaller than the working width can hold -- 0.83^259 is about
			10^-21 -- and a quotient by its nought would fail; v, then, is
			merely large, which a width counted in places holds exactly...
		*/
		CLZNumber	back, discount, lost, annuity, flow, paid, kept, sum;

		steps << lz_negate( &periods, &back )
			  << a.Growth( &back, &discount )
			  << lz_subtract( &a.one, &discount, &lost )
			  << lz_divide( &lost, &a.i, &annuity )
			  << lz_multiply( &payment, &a.factor, &flow )
			  << lz_multiply( &flow, &annuity, &paid )
			  << lz_multiply( &future, &discount, &kept )
			  << lz_add( &kept, &paid, &sum )
			  << lz_negate( &sum, pResult );
		return steps.lResult;
	}, l_base, targetNumber, [&]( CLZNumber* pTwiceAt, int* pSide, bool* pKnown ) -> long
	{
		return lzf_annuity_side( n, rate, pTwiceAt, pmt, fv, AS_pv, pTwiceAt, timing, l_base, pSide, pKnown );
	} );
}

long lzf_tvm_fv( CLZNumber* n, CLZNumber* rate, CLZNumber* pv, CLZNumber* pmt,
				 PaymentTiming timing, CLZNumber* targetNumber )
{
	long	lCheck = lzf_check( { n, rate, pv, pmt }, rate, targetNumber );

	if ( lCheck != kNoError )
		return lzf_refuse( targetNumber, lCheck );

	long	l_base = n->m_lBase;

	return lzf_answer( [&]( CLZNumber* pResult, bool* pExact ) -> long
	{
		CLZAnnuity	a;
		CLZNumber	periods, present, payment;
		CLZSteps	steps;

		steps << a.Prepare( rate, timing, l_base );
		lzf_in_base( periods, n, l_base );
		lzf_in_base( present, pv, l_base );
		lzf_in_base( payment, pmt, l_base );

		if ( a.zeroRate )
		{
			// fv = -(pv + pmt n), worked wide enough to be exact...
			CLZFinancePrecision	keep;
			CLZNumber			paid, sum;

			glWorkingPrecision = lzf_exact_width( { &payment, &periods, &present } );
			steps << lz_multiply( &payment, &periods, &paid )
				  << lz_add( &present, &paid, &sum )
				  << lz_negate( &sum, pResult );
			*pExact = true;
			return steps.lResult;
		}

		// fv = -(pv (1 + i)^n + pmt (1 + i S) ((1 + i)^n - 1) / i)...
		CLZNumber	growth, grown, gained, annuity, flow, paid, sum;

		steps << a.Growth( &periods, &growth )
			  << lz_multiply( &present, &growth, &grown )
			  << lz_subtract( &growth, &a.one, &gained )
			  << lz_divide( &gained, &a.i, &annuity )
			  << lz_multiply( &payment, &a.factor, &flow )
			  << lz_multiply( &flow, &annuity, &paid )
			  << lz_add( &grown, &paid, &sum )
			  << lz_negate( &sum, pResult );
		return steps.lResult;
	}, l_base, targetNumber, [&]( CLZNumber* pTwiceAt, int* pSide, bool* pKnown ) -> long
	{
		return lzf_annuity_side( n, rate, pv, pmt, pTwiceAt, AS_fv, pTwiceAt, timing, l_base, pSide, pKnown );
	} );
}

long lzf_tvm_pmt( CLZNumber* n, CLZNumber* rate, CLZNumber* pv, CLZNumber* fv,
				  PaymentTiming timing, CLZNumber* targetNumber )
{
	long	lCheck = lzf_check( { n, rate, pv, fv }, rate, targetNumber );

	if ( lCheck != kNoError )
		return lzf_refuse( targetNumber, lCheck );

	// Over no periods there is nothing to pay in...
	if ( n->IsZero() )
		return lzf_refuse( targetNumber, kUndefinedResult );

	long	l_base = n->m_lBase;

	return lzf_answer( [&]( CLZNumber* pResult, bool* pExact ) -> long
	{
		CLZAnnuity	a;
		CLZNumber	periods, present, future;
		CLZSteps	steps;

		steps << a.Prepare( rate, timing, l_base );
		lzf_in_base( periods, n, l_base );
		lzf_in_base( present, pv, l_base );
		lzf_in_base( future, fv, l_base );

		if ( a.zeroRate )
		{
			// pmt = -(pv + fv) / n: the sum exact, the quotient exact if it
			//	ends, and otherwise widened as any answer is...
			long		l_width = glWorkingPrecision;
			CLZNumber	sum, share;

			{
				CLZFinancePrecision	keep;

				glWorkingPrecision = lzf_exact_width( { &present, &future } );
				steps << lz_add( &present, &future, &sum );
			}

			steps << lz_divide( &sum, &periods, &share )
				  << lz_negate( &share, pResult );
			*pExact = lzf_ended_before( pResult, l_width );
			return steps.lResult;
		}

		// pmt = -(pv (1 + i)^n + fv) / ((1 + i S) ((1 + i)^n - 1) / i)...
		CLZNumber	growth, grown, owed, gained, annuity, scaled, share;

		steps << a.Growth( &periods, &growth )
			  << lz_multiply( &present, &growth, &grown )
			  << lz_add( &grown, &future, &owed )
			  << lz_subtract( &growth, &a.one, &gained )
			  << lz_divide( &gained, &a.i, &annuity )
			  << lz_multiply( &a.factor, &annuity, &scaled )
			  << lz_divide( &owed, &scaled, &share )
			  << lz_negate( &share, pResult );
		return steps.lResult;
	}, l_base, targetNumber, [&]( CLZNumber* pTwiceAt, int* pSide, bool* pKnown ) -> long
	{
		return lzf_annuity_side( n, rate, pv, pTwiceAt, fv, AS_pmt, pTwiceAt, timing, l_base, pSide, pKnown );
	} );
}

long lzf_tvm_n( CLZNumber* rate, CLZNumber* pv, CLZNumber* pmt, CLZNumber* fv,
				PaymentTiming timing, CLZNumber* targetNumber )
{
	long	lCheck = lzf_check( { rate, pv, pmt, fv }, rate, targetNumber );

	if ( lCheck != kNoError )
		return lzf_refuse( targetNumber, lCheck );

	long	l_base = rate->m_lBase;

	return lzf_answer( [&]( CLZNumber* pResult, bool* pExact ) -> long
	{
		CLZAnnuity	a;
		CLZNumber	present, payment, future;
		CLZSteps	steps;

		steps << a.Prepare( rate, timing, l_base );
		lzf_in_base( present, pv, l_base );
		lzf_in_base( payment, pmt, l_base );
		lzf_in_base( future, fv, l_base );

		if ( steps.lResult != kNoError )
			return steps.lResult;

		if ( a.zeroRate )
		{
			// n = -(pv + fv) / pmt; no payment balances only what is balanced
			//	already, at any n...
			long		l_width = glWorkingPrecision;
			CLZNumber	sum, periods;

			{
				CLZFinancePrecision	keep;

				glWorkingPrecision = lzf_exact_width( { &present, &future } );
				steps << lz_add( &present, &future, &sum );
			}

			if ( payment.IsZero() )
				return sum.IsZero() ? kUndefinedResult : kNoSolution;

			steps << lz_divide( &sum, &payment, &periods )
				  << lz_negate( &periods, pResult );
			*pExact = lzf_ended_before( pResult, l_width );
			return steps.lResult;
		}

		// (1 + i)^n = (pmt (1 + i S) - fv i) / (pmt (1 + i S) + pv i), so
		//	n is its logarithm over ln(1 + i), where it is positive...
		CLZNumber	flow, fvI, pvI, upper, lower, ratio, logRatio, logGrowth;

		steps << lz_multiply( &payment, &a.factor, &flow )
			  << lz_multiply( &future, &a.i, &fvI )
			  << lz_multiply( &present, &a.i, &pvI )
			  << lz_subtract( &flow, &fvI, &upper )
			  << lz_add( &flow, &pvI, &lower );

		if ( steps.lResult != kNoError )
			return steps.lResult;

		if ( lower.IsZero() || upper.IsZero() )
			return kNoSolution;

		steps << lz_divide( &upper, &lower, &ratio );

		if ( (steps.lResult != kNoError) || ratio.IsNegative() || ratio.IsZero() )
			return (steps.lResult != kNoError) ? steps.lResult : kNoSolution;

		steps << lz_log_e( &ratio, &logRatio )
			  << lz_log_e( &a.onePlusI, &logGrowth )
			  << lz_divide( &logRatio, &logGrowth, pResult );
		return steps.lResult;
	}, l_base, targetNumber );
}


/////////////////////////////////////////////////////////////////
//  The rate of an annuity
/////////////////////////////////////////////////////////////////

long lzf_tvm_rate( CLZNumber* n, CLZNumber* pv, CLZNumber* pmt, CLZNumber* fv,
				   PaymentTiming timing, CLZNumber* targetNumber, CLZNumber* guess )
{
	long	lCheck = lzf_check( { n, pv, pmt, fv }, nullptr, targetNumber );

	if ( lCheck != kNoError )
		return lzf_refuse( targetNumber, lCheck );

	if ( (guess != nullptr) && lzf_unusable( guess ) )
		return lzf_refuse( targetNumber, kFailed );

	// Over no periods, or with nothing flowing, every rate balances or none does...
	if ( n->IsZero() || (pv->IsZero() && pmt->IsZero() && fv->IsZero()) )
	{
		CLZNumber	sum;

		lz_add( pv, fv, &sum );
		sum.CheckForZero();
		return lzf_refuse( targetNumber, sum.IsZero() ? kUndefinedResult : kNoSolution );
	}

	long		l_base = n->m_lBase;
	CLZNumber	floor;

	lzf_whole( floor, -100, l_base );

	// The annuity's equation at a rate, which the answer makes nought...
	LZFinanceFunction	equation = [&]( CLZNumber* pRate, CLZNumber* pValue ) -> long
	{
		CLZAnnuity	a;
		CLZNumber	periods, present, payment, future;
		CLZSteps	steps;

		steps << a.Prepare( pRate, timing, l_base );
		lzf_in_base( periods, n, l_base );
		lzf_in_base( present, pv, l_base );
		lzf_in_base( payment, pmt, l_base );
		lzf_in_base( future, fv, l_base );

		if ( a.zeroRate )
		{
			// pv + pmt n + fv, worked wide enough to be exact...
			CLZFinancePrecision	keep;
			CLZNumber			paid, sum;

			glWorkingPrecision = lzf_exact_width( { &payment, &periods, &present, &future } );
			steps << lz_multiply( &payment, &periods, &paid )
				  << lz_add( &present, &paid, &sum )
				  << lz_add( &sum, &future, pValue );
			return steps.lResult;
		}

		CLZNumber	growth, grown, gained, annuity, flow, paid, sum;

		steps << a.Growth( &periods, &growth )
			  << lz_multiply( &present, &growth, &grown )
			  << lz_subtract( &growth, &a.one, &gained )
			  << lz_divide( &gained, &a.i, &annuity )
			  << lz_multiply( &payment, &a.factor, &flow )
			  << lz_multiply( &flow, &annuity, &paid )
			  << lz_add( &grown, &paid, &sum )
			  << lz_add( &sum, &future, pValue );
		return steps.lResult;
	};

	LZFinanceExactSign	exact = [&]( CLZNumber* pRate, int* pSign, bool* pKnown ) -> long
	{
		return lzf_annuity_sign( n, pRate, pv, pmt, fv, timing, l_base, pSign, pKnown );
	};

	/*
		The flows are pv, then pmt, then pmt and fv together: they change
		sign no more often than pv, pmt and fv do, and more than once there
		may be several rates...
	*/
	long	l_changes = 0;
	int		i_last = 0;

	for ( CLZNumber* p : { pv, pmt, fv } )
	{
		CLZNumber	value;

		value.Assign( p );

		int	i_sign = lzf_sign_of( &value );

		if ( i_sign == 0 )
			continue;

		if ( (i_last != 0) && (i_sign != i_last) )
			l_changes++;

		i_last = i_sign;
	}

	return lzf_root( equation, guess, &floor, l_base, targetNumber, exact, (l_changes > 1) ? kRootSamples : 1 );
}


/////////////////////////////////////////////////////////////////
//  Net present value and internal rate of return
/////////////////////////////////////////////////////////////////

long lzf_npv( CLZNumber* rate, CLZNumber** flows, long* counts, long groups, CLZNumber* targetNumber )
{
	long	lCheck = lzf_check( { rate }, rate, targetNumber );

	if ( lCheck == kNoError )
		lCheck = lzf_check_flows( flows, counts, groups );

	if ( lCheck != kNoError )
		return lzf_refuse( targetNumber, lCheck );

	long	l_base = rate->m_lBase;

	return lzf_answer( [&]( CLZNumber* pResult, bool* pExact ) -> long
	{
		return lzf_npv_at( rate, flows, counts, groups, l_base, pResult, pExact );
	}, l_base, targetNumber, [&]( CLZNumber* pTwiceAt, int* pSide, bool* pKnown ) -> long
	{
		// The value less half the boundary has the sign of twice the sum less
		//	the boundary times the scale...
		CLZFinancePrecision	keep;
		CLZNumber			sum, scale, twiceSum, against, gap;

		lzf_npv_cleared( rate, flows, counts, groups, l_base, pTwiceAt->m_lRadix + 2, &sum, &scale, pKnown );

		if ( !*pKnown || (pTwiceAt->m_lBase != l_base) )
		{
			*pKnown = false;
			return kNoError;
		}

		CLZSteps	steps;

		steps << lz_add( &sum, &sum, &twiceSum )
			  << lz_multiply( pTwiceAt, &scale, &against )
			  << lz_subtract( &twiceSum, &against, &gap );
		*pKnown = (steps.lResult == kNoError);
		*pSide = lzf_sign_of( &gap );
		return kNoError;
	} );
}

long lzf_irr( CLZNumber** flows, long* counts, long groups, CLZNumber* targetNumber, CLZNumber* guess )
{
	long	lCheck = (targetNumber == nullptr) ? kFailed
				   : (targetNumber->IsConstant() ? kTargetIsConstant : lzf_check_flows( flows, counts, groups ));

	if ( (lCheck == kNoError) && (guess != nullptr) && lzf_unusable( guess ) )
		lCheck = kFailed;

	if ( lCheck != kNoError )
		return lzf_refuse( targetNumber, lCheck );

	// No change of sign, no rate of return; more than one, perhaps several...
	long	l_changes = lzf_sign_changes( flows, counts, groups );

	if ( l_changes < 1 )
		return lzf_refuse( targetNumber, kNoSolution );

	long		l_base = flows[ 0 ]->m_lBase;
	CLZNumber	floor;

	lzf_whole( floor, -100, l_base );

	LZFinanceFunction	npv = [&]( CLZNumber* pRate, CLZNumber* pValue ) -> long
	{
		return lzf_npv_at( pRate, flows, counts, groups, l_base, pValue, nullptr );
	};

	// The value's sign is the cleared sum's, the scale being positive...
	LZFinanceExactSign	exact = [&]( CLZNumber* pRate, int* pSign, bool* pKnown ) -> long
	{
		CLZFinancePrecision	keep;
		CLZNumber			sum, scale;

		lzf_npv_cleared( pRate, flows, counts, groups, l_base, 0, &sum, &scale, pKnown );
		*pSign = lzf_sign_of( &sum );
		return kNoError;
	};

	return lzf_root( npv, guess, &floor, l_base, targetNumber, exact, (l_changes > 1) ? kRootSamples : 1 );
}

long lzf_sign_changes( CLZNumber** flows, long* counts, long groups )
{
	if ( lzf_check_flows( flows, counts, groups ) != kNoError )
		return -1;

	long	l_changes = 0;
	int		i_last = 0;

	for ( long j = 0; j < groups; j++ )
	{
		CLZNumber	flow;

		flow.Assign( flows[ j ] );

		int	s_flow = lzf_sign_of( &flow );

		if ( s_flow == 0 )
			continue;

		if ( (i_last != 0) && (s_flow != i_last) )
			l_changes++;

		i_last = s_flow;
	}

	return l_changes;
}


/////////////////////////////////////////////////////////////////
//  Bonds
/////////////////////////////////////////////////////////////////

long lzf_bond_price( CLZNumber* yield, CLZNumber* coupon, CLZNumber* redemption, long frequency, long periods,
					 CLZNumber* daysToNext, CLZNumber* daysInPeriod,
					 CLZNumber* priceTarget, CLZNumber* accruedTarget )
{
	long	lCheck = lzf_check( { yield, coupon, redemption }, nullptr, priceTarget );

	if ( lCheck == kNoError )
		lCheck = lzf_check_bond( frequency, periods, daysToNext, daysInPeriod );

	if ( (lCheck == kNoError) && (accruedTarget != nullptr) && accruedTarget->IsConstant() )
		lCheck = kTargetIsConstant;

	// The yield per period above -100 percent...
	if ( lCheck == kNoError )
	{
		CLZNumber	floor;

		floor.Assign( -100L * frequency );

		if ( yield->Compare( &floor ) != kGreaterThan )
			lCheck = kFailed;
	}

	if ( lCheck != kNoError )
	{
		lzf_refuse( accruedTarget, lCheck );
		return lzf_refuse( priceTarget, lCheck );
	}

	long	l_base = yield->m_lBase;

	if ( accruedTarget != nullptr )
	{
		// The interest accrued, (coupon / frequency) (days - to next) / days:
		//	exact products, one quotient, exact if it ends...
		long	lResult = lzf_answer( [&]( CLZNumber* pResult, bool* pExact ) -> long
		{
			long		l_width = glWorkingPrecision;
			CLZNumber	c, perYear, couponIn, e, dsc, accrued, numerator, denominator;
			CLZSteps	steps;

			lzf_in_base( couponIn, coupon, l_base );
			lzf_in_base( e, daysInPeriod, l_base );
			lzf_in_base( dsc, daysToNext, l_base );
			lzf_whole( perYear, frequency, l_base );

			{
				CLZFinancePrecision	keep;

				glWorkingPrecision = lzf_exact_width( { &couponIn, &e, &dsc } );
				steps << lz_subtract( &e, &dsc, &accrued )
					  << lz_multiply( &couponIn, &accrued, &numerator )
					  << lz_multiply( &e, &perYear, &denominator );
			}

			steps << lz_divide( &numerator, &denominator, pResult );
			*pExact = lzf_ended_before( pResult, l_width );
			return steps.lResult;
		}, l_base, accruedTarget );

		if ( lResult != kNoError )
			return lzf_refuse( priceTarget, lResult );
	}

	return lzf_answer( [&]( CLZNumber* pResult, bool* ) -> long
	{
		return lzf_bond_price_at( yield, coupon, redemption, frequency, periods, daysToNext, daysInPeriod,
								  l_base, pResult );
	}, l_base, priceTarget );
}

long lzf_bond_yield( CLZNumber* price, CLZNumber* coupon, CLZNumber* redemption, long frequency, long periods,
					 CLZNumber* daysToNext, CLZNumber* daysInPeriod, CLZNumber* targetNumber )
{
	long	lCheck = lzf_check( { price, coupon, redemption }, nullptr, targetNumber );

	if ( lCheck == kNoError )
		lCheck = lzf_check_bond( frequency, periods, daysToNext, daysInPeriod );

	if ( lCheck != kNoError )
		return lzf_refuse( targetNumber, lCheck );

	long		l_base = price->m_lBase;
	CLZNumber	floor, guess;

	lzf_whole( floor, -100 * frequency, l_base );
	lzf_in_base( guess, coupon, l_base );

	// The price at a yield, less the price given: nought at the answer, and
	//	falling as the yield rises, so the root is unique...
	LZFinanceFunction	excess = [&]( CLZNumber* pYield, CLZNumber* pValue ) -> long
	{
		CLZNumber	atYield, given;
		long		lResult = lzf_bond_price_at( pYield, coupon, redemption, frequency, periods,
												 daysToNext, daysInPeriod, l_base, &atYield );

		if ( lResult != kNoError )
			return lResult;

		lzf_in_base( given, price, l_base );
		return lz_subtract( &atYield, &given, pValue );
	};

	return lzf_root( excess, &guess, &floor, l_base, targetNumber );
}


/////////////////////////////////////////////////////////////////
//  Amortisation
/////////////////////////////////////////////////////////////////

long lzf_amortize( CLZNumber* rate, CLZNumber* balance, CLZNumber* pmt,
				   long first, long payments, PaymentTiming timing,
				   CLZNumber* quantum,
				   CLZNumber* interestTarget, CLZNumber* principalTarget, CLZNumber* balanceTarget )
{
	CLZNumber*	targets[] = { interestTarget, principalTarget, balanceTarget };
	long		lCheck = kNoError;
	bool		b_any = false;

	for ( CLZNumber* t : targets )
	{
		if ( t != nullptr )
		{
			b_any = true;

			if ( t->IsConstant() )
				lCheck = kTargetIsConstant;
		}
	}

	if ( !b_any )
		lCheck = kFailed;

	if ( lCheck == kNoError )
		lCheck = lzf_check( { rate, balance, pmt }, rate, balanceTarget != nullptr ? balanceTarget
							: (principalTarget != nullptr ? principalTarget : interestTarget) );

	if ( (lCheck == kNoError) && ((first < 1) || (payments < 0)) )
		lCheck = kFailed;

	if ( (lCheck == kNoError) && (quantum != nullptr) && lzf_unusable( quantum ) )
		lCheck = kFailed;

	if ( lCheck != kNoError )
	{
		for ( CLZNumber* t : targets )
			lzf_refuse( t, lCheck );

		return lCheck;
	}

	long			l_base = rate->m_lBase;
	long			l_width = glWorkingPrecision;
	long			l_money = (quantum != nullptr) ? quantum->m_lRadix : -1;
	RoundingMode	rm_mode = (interestTarget != nullptr) ? interestTarget->OwnMode() : kDefaultRoundingMode;
	long			lResult = kNoError;
	CLZNumber		owed, payment, r, interestTotal, principalTotal;

	{
		CLZFinancePrecision	keep;
		CLZFinanceWork		work;

		// The sums are exact: each a run of additions of values with no more
		//	places than the money's, or the width's, wide enough to hold them...
		glWorkingPrecision = l_width + l_money + rate->m_lRadix + balance->m_lRadix + pmt->m_lRadix + 20;

		lzf_in_base( owed, balance, l_base );
		lzf_in_base( payment, pmt, l_base );
		lzf_in_base( r, rate, l_base );
		lzf_whole( interestTotal, 0, l_base );
		lzf_whole( principalTotal, 0, l_base );

		for ( long k = first; (k < first + payments) && (lResult == kNoError); k++ )
		{
			CLZNumber	interest, principal;

			// With payments at the start, the loan's first pays no interest...
			if ( (timing == PT_begin) && (k == 1) )
				lzf_whole( interest, 0, l_base );
			else
				lResult = lzf_period_interest( &owed, &r, l_money, l_width, rm_mode, l_base, &interest );

			if ( lResult != kNoError )
				break;

			CLZSteps	steps;

			// The payment covers the interest first; the rest repays principal...
			steps << lz_subtract( &payment, &interest, &principal )
				  << lz_add( &owed, &principal, &owed )
				  << lz_add( &interestTotal, &interest, &interestTotal )
				  << lz_add( &principalTotal, &principal, &principalTotal );
			lResult = steps.lResult;
		}
	}

	if ( lResult != kNoError )
	{
		for ( CLZNumber* t : targets )
			lzf_refuse( t, lResult );

		return lResult;
	}

	CLZNumber*	answers[] = { &interestTotal, &principalTotal, &owed };

	for ( int k = 0; k < 3; k++ )
	{
		CLZNumber*	t = targets[ k ];

		if ( t == nullptr )
			continue;

		RoundingMode	rm_keep = t->m_rmMode;
		RoundingDigit	rd_keep = t->m_rdDigit;

		t->Assign( answers[ k ] );
		t->m_rmMode = rm_keep;
		t->m_rdDigit = rd_keep;
		t->SetPrecision( l_width );
		t->TrimTrailing();
	}

	return kNoError;
}

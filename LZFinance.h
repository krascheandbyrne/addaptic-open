/////////////////////////////////////////////////////////////////
//
//	LZFinance.h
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
	The financial mathematics a business calculator needs, every answer
	correctly rounded as the rest of the engine's is -- see
	docs/finance-api.md, which this follows. An optional third pair of
	files: the engine is LZMath and LZNumber, and a host that wants no
	finance compiles neither LZFinance file.

	**Rates are percent per period**, as a financial calculator shows
	them: 5 is five percent. A function divides by a hundred inside, at
	its working width, which in any base but ten is a rounding a host
	dividing first would add.

	**Signs follow the cash**: money received positive, money paid out
	negative, so a loan's present value and its payments have opposite
	signs, and a problem whose signs cannot balance has no solution.

	**The target is required**, as for the means of a list: these take
	several operands and have no left one to update. A null target, or a
	null operand, is kFailed. Operands are never modified.

	**The answer is in the first operand's base**, the others brought into
	it, and correctly rounded at the working precision in the target's
	own rounding mode. One that is exact -- a rate of nought makes most of
	them so -- is written short.
*/

#include "LZMath.h"

// An equation with no root in its domain: payments that never pay a loan,
//	cash flows whose signs cannot balance...
const long	kNoSolution = 7;

enum PaymentTiming : int
{
	PT_end = 0,		// payments at the end of each period: an ordinary annuity
	PT_begin		// at the start: an annuity due
};

/*
	**The time value of money**: n periods at rate percent each, a present
	value pv, a payment pmt each period and a future value fv, bound by

		pv (1 + i)^n + pmt (1 + i S) ((1 + i)^n - 1) / i + fv = 0

	where i is rate / 100 and S is one for payments at the start of each
	period, nought at the end -- and at a rate of nought, pv + pmt n + fv = 0.
	Each function answers one of the five from the other four. The rate is
	above -100 percent, or kFailed; n need not be whole, and is compounded
	throughout.

	lzf_tvm_n is the exact number of periods, fractional or not: rounding
	it up to whole periods, as a business calculator does, is the host's
	to choose. kNoSolution where no number of periods balances -- payments
	too small ever to pay the loan. lzf_tvm_pmt is kUndefinedResult over
	no periods at all.
*/

long	lzf_tvm_n		( CLZNumber* rate, CLZNumber* pv, CLZNumber* pmt, CLZNumber* fv,
						  PaymentTiming timing, CLZNumber* targetNumber );
long	lzf_tvm_pv		( CLZNumber* n, CLZNumber* rate, CLZNumber* pmt, CLZNumber* fv,
						  PaymentTiming timing, CLZNumber* targetNumber );
long	lzf_tvm_pmt		( CLZNumber* n, CLZNumber* rate, CLZNumber* pv, CLZNumber* fv,
						  PaymentTiming timing, CLZNumber* targetNumber );
long	lzf_tvm_fv		( CLZNumber* n, CLZNumber* rate, CLZNumber* pv, CLZNumber* pmt,
						  PaymentTiming timing, CLZNumber* targetNumber );

/*
	**The rate of an annuity**: the rate percent per period at which n
	periods balance pv, pmt and fv, found and correctly rounded -- the
	answer's candidate is certified by the equation's change of sign
	across the values that round to it. When the flows (pv, then pmt n
	times, then fv) change sign once the rate above -100 percent is unique;
	when more often there may be several, and the one nearest guess is
	answered, nought percent when no guess is given -- nearest to within an
	eighth of the search's step, which doubles out from a percentage point,
	so two roots closer than that look like none. kNoSolution when there is
	none. A rate is written to the width: one exact by coincidence is not
	known to be.
*/

long	lzf_tvm_rate	( CLZNumber* n, CLZNumber* pv, CLZNumber* pmt, CLZNumber* fv,
						  PaymentTiming timing, CLZNumber* targetNumber, CLZNumber* guess = nullptr );

/*
	**Net present value and internal rate of return** of cash flows grouped
	as a calculator enters them: flows[0] at time nought, then each later
	flow repeated counts[j] times in turn. counts may be null, every flow
	then counted once; counts[0] is not read. A count below one is kFailed.

	lzf_npv is the sum of the flows each discounted at rate percent per
	period, correctly rounded as one sum. lzf_irr is the rate at which that
	sum is nought, found and certified as lzf_tvm_rate's is, nearest guess
	where there are several and kNoSolution where there are none.

	lzf_sign_changes counts the changes of sign along the flows, noughts
	passed over: none means no rate of return exists, one means exactly one
	does, more that there may be several. It answers the count, or -1 for
	flows it cannot read.
*/

long	lzf_npv			( CLZNumber* rate, CLZNumber** flows, long* counts, long groups, CLZNumber* targetNumber );
long	lzf_irr			( CLZNumber** flows, long* counts, long groups,
						  CLZNumber* targetNumber, CLZNumber* guess = nullptr );
long	lzf_sign_changes( CLZNumber** flows, long* counts, long groups );

/*
	**Bonds**: the clean price per hundred for a yield, and the yield for a
	price, on a coupon schedule. The dates are the host's: it counts the
	days by the bond's convention, actual/actual or 30/360, and passes the
	counts. yield and coupon are annual percentages; redemption per hundred
	of face, 100 at par; frequency the coupons a year, 1, 2, 4 or 12;
	periods the whole coupon periods from settlement to redemption, at
	least one; daysToNext the days from settlement to the next coupon, more
	than nought and no more than daysInPeriod, the days in the coupon period
	that holds settlement. Anything else is kFailed.

	The price is the standard formula's: the redemption and each coupon
	discounted at the yield per period over k - 1 + daysToNext / daysInPeriod
	periods, less the interest accrued, and with one period left simple
	interest over the fraction. The accrued interest, (coupon / frequency)
	(1 - daysToNext / daysInPeriod), goes to accruedTarget when one is given.
	The yield is the price's root, certified as the rate of return is; the
	price falls as the yield rises, so the root is unique.
*/

long	lzf_bond_price	( CLZNumber* yield, CLZNumber* coupon, CLZNumber* redemption, long frequency, long periods,
						  CLZNumber* daysToNext, CLZNumber* daysInPeriod,
						  CLZNumber* priceTarget, CLZNumber* accruedTarget = nullptr );
long	lzf_bond_yield	( CLZNumber* price, CLZNumber* coupon, CLZNumber* redemption, long frequency, long periods,
						  CLZNumber* daysToNext, CLZNumber* daysInPeriod, CLZNumber* targetNumber );

/*
	**Amortisation**: what a run of payments does to a loan. first is the
	number of the run's first payment, from one, and payments how many: a
	host amortising a year at a time calls it with 1 and 12, then 13 and 12.
	With payments at the start of each period the loan's first payment pays
	no interest.

	Each period's interest is -(balance × rate) / 100, rounded once to the
	places quantum has, in interestTarget's rounding mode, as money is: a
	quantum of 0.01 rounds to cents. The rest of each payment repays
	principal. The interest paid, the principal repaid and the balance after
	the run go to the targets given; any may be null, but not all three.
	Given that rounding they are exact, sums of rounded interest and of
	payments, and written short. A null quantum rounds each period's
	interest at the working precision instead.
*/

long	lzf_amortize	( CLZNumber* rate, CLZNumber* balance, CLZNumber* pmt,
						  long first, long payments, PaymentTiming timing,
						  CLZNumber* quantum,
						  CLZNumber* interestTarget, CLZNumber* principalTarget, CLZNumber* balanceTarget );

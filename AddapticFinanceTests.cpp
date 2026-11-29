/////////////////////////////////////////////////////////////////
//
//	AddapticFinanceTests.cpp
//
//	The finance functions' own suite: known values, exact answers,
//	ties, bases and modes, refusals, cash flows with several rates
//	of return, identities, and eight threads at once.
//
//	Copyright (c) 2026 by Krasche & Byrne LLC
//	Released under the MIT License; see LICENSE.
//	SPDX-License-Identifier: MIT
//
/////////////////////////////////////////////////////////////////

/*
	Why this exists, beside the audits.

	auditfinance.py and auditfinance_edges.py ask of thousands of answers,
	random and built to lie on or beside a rounding boundary, whether each
	is the correctly rounded value. They need Python and take a while.
	This needs neither, runs in a second or two, and holds the cases that
	once went wrong where a build will trip over them:

	  known values     answers worked out once, independently, in Python's
	                   decimal and fractions -- every value below came from
	                   there, not from the engine
	  exact answers    a rate of nought makes most answers exact, and an
	                   exact answer is written short
	  ties             an answer exactly on a half, reached through a
	                   division that does not end, which every width only
	                   approximates; each half mode breaks it its own way
	  bases, modes     an answer in the first operand's base, rounded in
	                   the target's mode
	  refusals         every code a host can be handed, and the target
	                   left zeroed and flagged
	  several roots    cash flows that change sign more than once, the
	                   rate nearest the guess answered
	  identities       solve for one value and back again; amortise a
	                   whole loan
	  threads          eight threads at once, every answer the one a
	                   single thread gives -- the working precision is the
	                   thread's own, and nothing else here is shared
*/

#include "LZFinance.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <initializer_list>
#include <string>
#include <thread>
#include <vector>


static long	g_passed = 0;
static long	g_failed = 0;

static void Banner( const char* szTitle )
{
	printf( "\n%s\n", szTitle );
}

static void Check( const char* szLabel, const std::string& sGot, const char* szWant )
{
	if ( sGot == szWant )
	{
		g_passed++;
		return;
	}

	g_failed++;
	printf( "  FAIL %s\n       got  %s\n       want %s\n", szLabel, sGot.c_str(), szWant );
}

static void CheckTrue( const char* szLabel, bool bCondition, const std::string& sDetail = "" )
{
	if ( bCondition )
	{
		g_passed++;
		return;
	}

	g_failed++;
	printf( "  FAIL %s %s\n", szLabel, sDetail.c_str() );
}

static std::string Text( CLZNumber* pNumber )
{
	char*		sz = pNumber->GetStringRep();
	std::string	s( (sz != nullptr) ? sz : "" );

	::free( sz );
	return s;
}

// The answers a call gives, as auditfinance writes them: ERR and the code,
//	or each answer's every digit...
static std::string Answer( long lCode, std::initializer_list<CLZNumber*> answers )
{
	if ( lCode != kNoError )
		return "ERR " + std::to_string( lCode );

	std::string	s;

	for ( CLZNumber* p : answers )
		s += (s.empty() ? "" : " ") + Text( p );

	return s;
}

static void Set( CLZNumber& number, const char* szValue, long lBase = 10 )
{
	number.SetBase( lBase, false );
	number.Assign( szValue );
}

static void Prepare( CLZNumber& target, long lBase = 10, RoundingMode rmMode = RM_round_half_even )
{
	target.SetBase( lBase, false );
	target.SetRoundingMode( rmMode );
}

/*
	**The time value of money as one call**: fn one of n, rate, pv, pmt and
	fv, the operands the other four in that order, at lPlaces in a base and
	mode.
*/

static std::string Tvm( const char* szFn, long lPlaces, PaymentTiming timing,
						const char* szA, const char* szB, const char* szC, const char* szD,
						long lBase = 10, RoundingMode rmMode = RM_round_half_even, const char* szGuess = nullptr )
{
	CLZNumber	a, b, c, d, guess, answer;
	long		lCode = kFailed;

	glWorkingPrecision = lPlaces;
	Set( a, szA, lBase );
	Set( b, szB, lBase );
	Set( c, szC, lBase );
	Set( d, szD, lBase );
	Prepare( answer, lBase, rmMode );

	if ( szGuess != nullptr )
		Set( guess, szGuess, lBase );

	if ( ::strcmp( szFn, "n" ) == 0 )
		lCode = lzf_tvm_n( &a, &b, &c, &d, timing, &answer );
	else if ( ::strcmp( szFn, "rate" ) == 0 )
		lCode = lzf_tvm_rate( &a, &b, &c, &d, timing, &answer, (szGuess != nullptr) ? &guess : nullptr );
	else if ( ::strcmp( szFn, "pv" ) == 0 )
		lCode = lzf_tvm_pv( &a, &b, &c, &d, timing, &answer );
	else if ( ::strcmp( szFn, "pmt" ) == 0 )
		lCode = lzf_tvm_pmt( &a, &b, &c, &d, timing, &answer );
	else if ( ::strcmp( szFn, "fv" ) == 0 )
		lCode = lzf_tvm_fv( &a, &b, &c, &d, timing, &answer );

	return Answer( lCode, { &answer } );
}

// Cash flows as a calculator enters them: values, and counts after the first...
struct Flows
{
	std::vector<CLZNumber>	values;
	std::vector<CLZNumber*>	pointers;
	std::vector<long>		counts;

	Flows( std::initializer_list<const char*> texts, std::initializer_list<long> repeats = {}, long lBase = 10 )
		: values( texts.size() )
	{
		size_t	k = 0;

		for ( const char* sz : texts )
		{
			Set( values[ k ], sz, lBase );
			pointers.push_back( &values[ k ] );
			k++;
		}

		counts.assign( texts.size(), 1 );
		k = 1;

		for ( long r : repeats )
		{
			if ( k < counts.size() )
				counts[ k++ ] = r;
		}
	}

	long Groups() const { return static_cast<long>( pointers.size() ); }
};

static std::string Npv( long lPlaces, const char* szRate, Flows& flows, long lBase = 10,
						RoundingMode rmMode = RM_round_half_even )
{
	CLZNumber	rate, answer;

	glWorkingPrecision = lPlaces;
	Set( rate, szRate, lBase );
	Prepare( answer, lBase, rmMode );
	return Answer( lzf_npv( &rate, flows.pointers.data(), flows.counts.data(), flows.Groups(), &answer ), { &answer } );
}

static std::string Irr( long lPlaces, Flows& flows, const char* szGuess = nullptr, long lBase = 10,
						RoundingMode rmMode = RM_round_half_even )
{
	CLZNumber	guess, answer;

	glWorkingPrecision = lPlaces;
	Prepare( answer, lBase, rmMode );

	if ( szGuess != nullptr )
		Set( guess, szGuess, lBase );

	return Answer( lzf_irr( flows.pointers.data(), flows.counts.data(), flows.Groups(), &answer,
							(szGuess != nullptr) ? &guess : nullptr ), { &answer } );
}

static std::string Bond( bool bYield, long lPlaces, const char* szFirst, const char* szCoupon, long lFrequency,
						 long lPeriods, const char* szToNext, const char* szInPeriod, long lBase = 10 )
{
	CLZNumber	first, coupon, redemption, toNext, inPeriod, answer, accrued;

	glWorkingPrecision = lPlaces;
	Set( first, szFirst, lBase );
	Set( coupon, szCoupon, lBase );
	Set( redemption, "100" );

	if ( lBase != 10 )
		redemption.SetBase( lBase );

	Set( toNext, szToNext, lBase );
	Set( inPeriod, szInPeriod, lBase );
	Prepare( answer, lBase );
	Prepare( accrued, lBase );

	if ( bYield )
		return Answer( lzf_bond_yield( &first, &coupon, &redemption, lFrequency, lPeriods, &toNext, &inPeriod, &answer ),
					   { &answer } );

	return Answer( lzf_bond_price( &first, &coupon, &redemption, lFrequency, lPeriods, &toNext, &inPeriod,
								   &answer, &accrued ), { &answer, &accrued } );
}

static std::string Amortize( long lPlaces, PaymentTiming timing, const char* szRate, const char* szBalance,
							 const char* szPmt, long lFirst, long lPayments, const char* szQuantum, long lBase = 10 )
{
	CLZNumber	rate, balance, pmt, quantum, interest, principal, after;

	glWorkingPrecision = lPlaces;
	Set( rate, szRate, lBase );
	Set( balance, szBalance, lBase );
	Set( pmt, szPmt, lBase );
	Set( quantum, szQuantum, lBase );
	Prepare( interest, lBase );
	Prepare( principal, lBase );
	Prepare( after, lBase );
	return Answer( lzf_amortize( &rate, &balance, &pmt, lFirst, lPayments, timing, &quantum,
								 &interest, &principal, &after ), { &interest, &principal, &after } );
}


/////////////////////////////////////////////////////////////////
//  The tests
/////////////////////////////////////////////////////////////////

static void TestKnownValues()
{
	Banner( "known values" );

	// 360 monthly payments at half a percent pay off 200,000...
	Check( "pmt, a mortgage", Tvm( "pmt", 2, PT_end, "360", "0.5", "200000", "0" ), "-1199.10" );
	Check( "pmt, to 30 places", Tvm( "pmt", 30, PT_end, "360", "0.5", "200000", "0" ),
		   "-1199.101050305504789182922487368952" );
	Check( "pv, a car loan", Tvm( "pv", 2, PT_end, "60", "0.75", "-450", "0" ), "21678.02" );
	Check( "fv, savings at the start of each period", Tvm( "fv", 2, PT_begin, "120", "0.4", "-5000", "-200" ),
		   "38921.94" );
	Check( "n, a fraction of a period", Tvm( "n", 10, PT_end, "1", "10000", "-250", "0" ), "51.3375516155" );
	Check( "rate", Tvm( "rate", 8, PT_end, "48", "25000", "-600", "0" ), "0.59298214" );

	Flows	flows( { "-1000", "300", "400", "500" }, { 1, 1, 2 } );

	Check( "npv, grouped flows", Npv( 4, "10", flows ), "320.4699" );
	Check( "irr, grouped flows", Irr( 6, flows ), "22.771945" );
	Check( "bond price and accrued interest", Bond( false, 6, "5.5", "4.75", 2, 17, "73", "182" ),
		   "95.094928 1.422390" );
	Check( "bond yield", Bond( true, 6, "98.375", "4.75", 2, 17, "73", "182" ), "4.992858" );
	Check( "amortise a year", Amortize( 2, PT_end, "0.5", "200000", "-1199.10", 1, 12, "0.01" ),
		   "-11933.19 -2456.01 197543.99" );
	Check( "amortise the whole loan", Amortize( 2, PT_end, "0.5", "200000", "-1199.10", 1, 360, "0.01" ),
		   "-231677.04 -199998.96 1.04" );
}

static void TestExactAnswers()
{
	Banner( "exact answers" );

	Check( "pmt at a rate of nought, short", Tvm( "pmt", 2, PT_end, "12", "0", "1200", "0" ), "-100" );
	Check( "pmt at a rate of nought, not ending", Tvm( "pmt", 2, PT_end, "7", "0", "100", "0" ), "-14.29" );
	Check( "fv at a rate of nought", Tvm( "fv", 2, PT_end, "10", "0", "-100", "-10" ), "200" );
	Check( "pv at a rate of nought", Tvm( "pv", 4, PT_begin, "10", "0", "-10", "-50" ), "150" );

	// A rate is written to the width, exact or not: five and an eighth percent...
	Check( "rate exactly 5.125, half-even", Tvm( "rate", 2, PT_end, "1", "-100", "0", "105.125" ), "5.12" );
	Check( "rate exactly 5.125, half-up",
		   Tvm( "rate", 2, PT_end, "1", "-100", "0", "105.125", 10, RM_round_half_up ), "5.13" );
	Check( "rate exactly 5, to the width", Tvm( "rate", 3, PT_end, "1", "-100", "0", "105" ), "5.000" );
}

static void TestTies()
{
	Banner( "ties: answers exactly on a half" );

	/*
		-96.9895 exactly: (3862.100544 - 4029.5984) / 1.728, a quotient by
		(1 + i)^n that every width works out a little to one side...
	*/
	const RoundingMode	modes[] = { RM_round_half_up, RM_round_half_down, RM_round_half_even, RM_round_half_odd };
	const char*			pv[] = { "-96.990", "-96.989", "-96.990", "-96.989" };

	for ( int k = 0; k < 4; k++ )
		Check( "pv on a half", Tvm( "pv", 3, PT_begin, "3", "20", "922.55", "-3862.100544", 10, modes[ k ] ), pv[ k ] );

	/*
		-12.345 exactly at 20 percent, whose discount 5/6 does not end: flows
		of 12 and 28.8 are worth 10 and 20 at time nought...
	*/
	Flows		flows( { "-42.345", "12", "28.8" } );
	const char*	npv[] = { "-12.35", "-12.34", "-12.34", "-12.35" };

	for ( int k = 0; k < 4; k++ )
		Check( "npv on a half", Npv( 2, "20", flows, 10, modes[ k ] ), npv[ k ] );

	// -1/8 in base two, on the half between -0.01 and 0.00...
	const char*	fv[] = { "-0.01", "0.00", "0.00", "-0.01" };

	for ( int k = 0; k < 4; k++ )
		Check( "fv on a half, base two",
			   Tvm( "fv", 2, PT_begin, "1011", "-1001011", "-10100101010101010101001.01", "100.01", 2, modes[ k ] ),
			   fv[ k ] );
}

static void TestBasesAndModes()
{
	Banner( "bases and modes" );

	Check( "pv in base sixteen", Tvm( "pv", 4, PT_end, "168", "0.8", "-257.8", "0", 16 ), "18697.92A5" );
	Check( "pv rounded down", Tvm( "pv", 2, PT_end, "60", "0.75", "-450", "0", 10, RM_round_floor ), "21678.01" );
	Check( "pv rounded up", Tvm( "pv", 2, PT_end, "60", "0.75", "-450", "0", 10, RM_round_ceiling ), "21678.02" );
	Check( "pv toward nought", Tvm( "pv", 2, PT_end, "60", "0.75", "-450", "0", 10, RM_round_down ), "21678.01" );
	Check( "pv away from nought", Tvm( "pv", 2, PT_end, "60", "0.75", "-450", "0", 10, RM_round_up ), "21678.02" );

	// The answer is in the first operand's base, the rest brought into it...
	CLZNumber	n, rate, pmt, fv, answer;

	glWorkingPrecision = 4;
	Set( n, "168", 16 );
	Set( rate, "0.5" );
	Set( pmt, "-600" );
	Set( fv, "0" );
	Prepare( answer );

	long	lCode = lzf_tvm_pv( &n, &rate, &pmt, &fv, PT_end, &answer );

	CheckTrue( "mixed bases answer in the first's", (lCode == kNoError) && (answer.m_lBase == 16),
			   Answer( lCode, { &answer } ) );
}

static void TestRefusals()
{
	Banner( "refusals" );

	Check( "a rate of -100 percent", Tvm( "pv", 2, PT_end, "10", "-100", "-10", "0" ), "ERR 1" );
	Check( "a rate below -100 percent", Tvm( "fv", 2, PT_end, "10", "-150", "-10", "0" ), "ERR 1" );
	Check( "pmt over no periods", Tvm( "pmt", 2, PT_end, "0", "5", "100", "0" ), "ERR 4" );
	Check( "payments that never pay the loan", Tvm( "n", 2, PT_end, "1", "10000", "-50", "0" ), "ERR 7" );
	Check( "a rate whose signs cannot balance", Tvm( "rate", 2, PT_end, "10", "100", "10", "100" ), "ERR 7" );

	CLZNumber	n, rate, pmt, fv, answer;

	glWorkingPrecision = 2;
	Set( n, "10" );
	Set( rate, "5" );
	Set( pmt, "-10" );
	Set( fv, "0" );
	CheckTrue( "a null target", lzf_tvm_pv( &n, &rate, &pmt, &fv, PT_end, nullptr ) == kFailed );
	CheckTrue( "a null operand", lzf_tvm_pv( &n, nullptr, &pmt, &fv, PT_end, &answer ) == kFailed );
	CheckTrue( "the target zeroed and flagged", answer.IsZero() && answer.FlagIsOn( kfQNaN ), Text( &answer ) );

	Flows	positive( { "100", "50" } );
	Flows	noRoot( { "1", "-3", "3" } );
	Flows	counted( { "-100", "50", "60" }, { 0, 1 } );

	Check( "irr of flows that never change sign", Irr( 2, positive ), "ERR 7" );
	Check( "irr of flows that change sign but have no root", Irr( 2, noRoot ), "ERR 7" );
	Check( "npv with a count of nought", Npv( 2, "5", counted ), "ERR 1" );
	CheckTrue( "sign changes of no flows", lzf_sign_changes( nullptr, nullptr, 1 ) == -1 );

	Check( "bond, three coupons a year", Bond( false, 2, "5", "4", 3, 10, "30", "120" ), "ERR 1" );
	Check( "bond, no periods", Bond( false, 2, "5", "4", 2, 0, "30", "182" ), "ERR 1" );
	Check( "bond, no days to the coupon", Bond( false, 2, "5", "4", 2, 10, "0", "182" ), "ERR 1" );
	Check( "bond, more days than the period", Bond( false, 2, "5", "4", 2, 10, "200", "182" ), "ERR 1" );

	CLZNumber	balance, quantum;

	Set( balance, "1000" );
	Set( quantum, "0.01" );
	CheckTrue( "amortise with no target",
			   lzf_amortize( &rate, &balance, &pmt, 1, 12, PT_end, &quantum, nullptr, nullptr, nullptr ) == kFailed );
}

static void TestSeveralRoots()
{
	Banner( "several rates of return" );

	// 10 d^2 - 13 d + 4 = 10 (d - 0.8)(d - 0.5): 25 and 100 percent...
	Flows	two( { "4", "-13", "10" } );

	CheckTrue( "two changes of sign", lzf_sign_changes( two.pointers.data(), two.counts.data(), two.Groups() ) == 2 );
	Check( "the nearer of two, no guess", Irr( 6, two ), "25.000000" );
	Check( "the nearer of two, guessed high", Irr( 6, two, "150" ), "100.000000" );

	// 40 (d - 0.8)(d - 0.5)(d - 0.25): 25, 100 and 300 percent...
	Flows	three( { "-4", "29", "-62", "40" } );

	CheckTrue( "three changes of sign",
			   lzf_sign_changes( three.pointers.data(), three.counts.data(), three.Groups() ) == 3 );
	Check( "the nearest of three, no guess", Irr( 6, three ), "25.000000" );
	Check( "the nearest of three, guessed 120", Irr( 6, three, "120" ), "100.000000" );
	Check( "the nearest of three, guessed 280", Irr( 6, three, "280" ), "300.000000" );

	/*
		Two roots within one of the search's steps, and a guess between two:
		stepping alone saw no change of sign across -37.5 and -50 and
		answered none, and from 60 it tried a whole step up before one down,
		answering 100 where 25 is nearer...
	*/
	Flows	close( { "32", "-36", "10" } );

	Check( "two rates within one step", Irr( 6, close ), "-37.500000" );
	Check( "the nearer of two from between", Irr( 6, two, "60" ), "25.000000" );
	Check( "the nearer of two from between, the other way", Irr( 6, two, "70" ), "100.000000" );

	// An annuity whose flows -- pv, then pmt, then pmt and fv -- are 4, -13 and 10...
	Check( "an annuity's rate, no guess", Tvm( "rate", 6, PT_end, "2", "4", "-13", "23" ), "25.000000" );
	Check( "an annuity's rate, guessed high",
		   Tvm( "rate", 6, PT_end, "2", "4", "-13", "23", 10, RM_round_half_even, "150" ), "100.000000" );
}

static void TestIdentities()
{
	Banner( "identities" );

	// The payment at thirty places gives the rate back at ten...
	std::string	pmt = Tvm( "pmt", 30, PT_end, "360", "0.5", "200000", "0" );

	Check( "rate from its own payment", Tvm( "rate", 10, PT_end, "360", "200000", pmt.c_str(), "0" ), "0.5000000000" );

	// The present value at the rate of return is nought, to within the rate's places...
	Flows		flows( { "-1000", "300", "400", "500" }, { 1, 1, 2 } );
	std::string	irr = Irr( 40, flows );
	std::string	npv = Npv( 20, irr.c_str(), flows );
	bool		b_nought = (npv.find_first_not_of( "-0." ) == std::string::npos);

	CheckTrue( "npv at the irr", b_nought, npv );

	// n periods from the payment, then the payment from n...
	std::string	periods = Tvm( "n", 40, PT_begin, "0.75", "15000", "-400", "-2000" );

	Check( "pmt from its own n", Tvm( "pmt", 6, PT_begin, periods.c_str(), "0.75", "15000", "-2000" ), "-400.000000" );
}

/*
	**Eight threads at once**, each working every case, every answer
	compared with the one the main thread gives after them -- the engine
	emptied of its caches between, so each phase starts cold. Only the
	working precision is a thread's own state here, and every case sets
	its own.
*/

static std::vector<std::string> WorkCases()
{
	std::vector<std::string>	answers;
	Flows						flows( { "-1000", "300", "400", "500" }, { 1, 1, 2 } );
	Flows						three( { "-4", "29", "-62", "40" } );
	Flows						hex( { "-3E8", "12C", "190", "1F4" }, { 1, 1, 2 }, 16 );

	for ( long places : { 2L, 20L, 40L } )
	{
		answers.push_back( Tvm( "pmt", places, PT_end, "360", "0.5", "200000", "0" ) );
		answers.push_back( Tvm( "pv", places, PT_begin, "3", "20", "922.55", "-3862.100544" ) );
		answers.push_back( Tvm( "fv", places, PT_begin, "120", "0.4", "-5000", "-200" ) );
		answers.push_back( Tvm( "n", places, PT_end, "1", "10000", "-250", "0" ) );
		answers.push_back( Tvm( "rate", places, PT_end, "48", "25000", "-600", "0" ) );
		answers.push_back( Tvm( "pv", places, PT_end, "168", "0.8", "-257.8", "0", 16 ) );
		answers.push_back( Tvm( "rate", places, PT_end, "30", "1000", "-5D", "0", 12 ) );
		answers.push_back( Npv( places, "10", flows ) );
		answers.push_back( Irr( places, flows ) );
		answers.push_back( Irr( places, hex, nullptr, 16 ) );
		answers.push_back( Irr( places, three, "120" ) );
		answers.push_back( Bond( false, places, "5.5", "4.75", 2, 17, "73", "182" ) );
		answers.push_back( Bond( true, places, "98.375", "4.75", 2, 17, "73", "182" ) );
	}

	answers.push_back( Amortize( 2, PT_end, "0.5", "200000", "-1199.10", 1, 360, "0.01" ) );
	return answers;
}

static void StartCold()
{
	lzu_takedown();
	lzu_setup();
}

static void TestThreads()
{
	Banner( "eight threads" );

	const size_t								kThreads = 8;
	std::vector<std::vector<std::string>>		answers( kThreads );
	std::vector<std::thread>					threads;

	StartCold();

	for ( size_t t = 0; t < kThreads; t++ )
		threads.emplace_back( [ &answers, t ]() { answers[ t ] = WorkCases(); } );

	for ( std::thread& thread : threads )
		thread.join();

	StartCold();

	std::vector<std::string>	reference = WorkCases();
	long						l_differ = 0;

	for ( size_t t = 0; t < kThreads; t++ )
	{
		if ( answers[ t ].size() != reference.size() )
		{
			l_differ++;
			continue;
		}

		for ( size_t k = 0; k < reference.size(); k++ )
		{
			if ( answers[ t ][ k ] != reference[ k ] )
			{
				l_differ++;

				if ( l_differ <= 5 )
					printf( "  thread %zu case %zu: %s, the main thread %s\n", t, k,
							answers[ t ][ k ].c_str(), reference[ k ].c_str() );
			}
		}
	}

	CheckTrue( "every thread's answers the main thread's", l_differ == 0,
			   std::to_string( l_differ ) + " answers differ" );
}


int main()
{
	lzu_setup();

	TestKnownValues();
	TestExactAnswers();
	TestTies();
	TestBasesAndModes();
	TestRefusals();
	TestSeveralRoots();
	TestIdentities();
	TestThreads();

	lzu_takedown();

	printf( "\n%ld passed, %ld failed\n%s\n", g_passed, g_failed, (g_failed == 0) ? "passed" : "FAILED" );
	return (g_failed == 0) ? 0 : 1;
}

/////////////////////////////////////////////////////////////////
//
//	auditfinance.cpp
//
//	Part of Addaptic
//
//	Copyright (c) 2000-2026 by Krasche & Byrne LLC
//	Released under the MIT License; see LICENSE.
//	SPDX-License-Identifier: MIT
//
/////////////////////////////////////////////////////////////////

/*
	The finance audit's engine side: auditfinance.py writes a case to a
	line, and this answers it as LZFinance does, one line back each.

		[b=<base>] [m=<mode>] <function> <places> <arguments...>

		n|rate|pv|pmt|fv <places> <timing> <operand> <operand> <operand> <operand> [guess]
		npv <places> <rate> <flows>
		irr <places> <flows> [guess]
		signs <flows>
		bond <places> <yield> <coupon> <redemption> <frequency> <periods> <daysToNext> <daysInPeriod>
		yield <places> <price> <coupon> <redemption> <frequency> <periods> <daysToNext> <daysInPeriod>
		amort <places> <timing> <rate> <balance> <pmt> <first> <payments> <quantum or ->

	b= writes every operand in that base, and the answer comes back in it;
	ten when not given. m= sets the answer's rounding mode: down, half_up,
	half_even, ceiling, floor, half_down, half_odd, up or truncate;
	half-even when not given. The annuity's operands are the other four of
	n, rate, pv, pmt and fv in that order; flows are written
	cf0,cf1*count,cf2*count... A bond's answer is its price and the
	interest accrued, amortisation's the interest, the principal and the
	balance; every other answer is one number, every digit the engine gives,
	or ERR and the code; for signs, the count.
*/

#include "LZFinance.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

static long			g_base = 10;
static RoundingMode	g_mode = RM_round_half_even;

// A number written in the line's base...
static void read_number( CLZNumber& value, const std::string& text )
{
	value.SetBase( g_base, false );
	value.Assign( text.c_str() );
}

// A target in the line's base, rounding in the line's mode...
static void prepare_target( CLZNumber& target )
{
	target.SetBase( g_base, false );
	target.SetRoundingMode( g_mode );
}

// Flows written cf0,cf1*count,... into numbers and counts...
static void read_flows( const std::string& text, std::vector<std::unique_ptr<CLZNumber>>& owned,
						std::vector<CLZNumber*>& flows, std::vector<long>& counts )
{
	std::stringstream	in( text );
	std::string			item;

	while ( std::getline( in, item, ',' ) )
	{
		size_t		star = item.find( '*' );
		long		count = (star == std::string::npos) ? 1 : std::atol( item.substr( star + 1 ).c_str() );
		std::string	value = (star == std::string::npos) ? item : item.substr( 0, star );

		owned.emplace_back( new CLZNumber );
		read_number( *owned.back(), value );
		flows.push_back( owned.back().get() );
		counts.push_back( count );
	}
}

static void print_numbers( long code, std::initializer_list<CLZNumber*> answers )
{
	if ( code != kNoError )
	{
		std::printf( "ERR %ld\n", code );
		return;
	}

	bool	b_first = true;

	for ( CLZNumber* a : answers )
	{
		char*	s = a->GetStringRep();
		std::printf( b_first ? "%s" : " %s", s );
		std::free( s );
		b_first = false;
	}

	std::printf( "\n" );
}

int main()
{
	const std::map<std::string, RoundingMode>	modes = {
		{ "down", RM_round_down }, { "half_up", RM_round_half_up }, { "half_even", RM_round_half_even },
		{ "ceiling", RM_round_ceiling }, { "floor", RM_round_floor }, { "half_down", RM_round_half_down },
		{ "half_odd", RM_round_half_odd }, { "up", RM_round_up }, { "truncate", RM_round_truncate } };

	lzu_setup();

	std::string	line;

	while ( std::getline( std::cin, line ) )
	{
		std::istringstream	in( line );
		std::string			fn;
		long				places = 0;

		g_base = 10;
		g_mode = RM_round_half_even;

		// The line's base and mode, then its function...
		while ( in >> fn )
		{
			if ( fn.compare( 0, 2, "b=" ) == 0 )
				g_base = std::atol( fn.c_str() + 2 );
			else if ( fn.compare( 0, 2, "m=" ) == 0 && modes.count( fn.substr( 2 ) ) )
				g_mode = modes.at( fn.substr( 2 ) );
			else
				break;
		}

		if ( fn == "signs" )
		{
			std::string								text;
			std::vector<std::unique_ptr<CLZNumber>>	owned;
			std::vector<CLZNumber*>					flows;
			std::vector<long>						counts;

			in >> text;
			read_flows( text, owned, flows, counts );
			std::printf( "%ld\n", lzf_sign_changes( flows.data(), counts.data(), static_cast<long>( flows.size() ) ) );
			std::fflush( stdout );
			continue;
		}

		in >> places;
		glWorkingPrecision = places;

		CLZNumber	answer;
		long		code = kFailed;

		prepare_target( answer );

		if ( fn == "bond" || fn == "yield" )
		{
			std::string	first, coupon, redemption, dsc, e;
			long		frequency = 0, periods = 0;
			CLZNumber	f, c, r, d, days, accrued;

			in >> first >> coupon >> redemption >> frequency >> periods >> dsc >> e;
			read_number( f, first );
			read_number( c, coupon );
			read_number( r, redemption );
			read_number( d, dsc );
			read_number( days, e );
			prepare_target( accrued );

			if ( fn == "bond" )
			{
				code = lzf_bond_price( &f, &c, &r, frequency, periods, &d, &days, &answer, &accrued );
				print_numbers( code, { &answer, &accrued } );
			}
			else
			{
				code = lzf_bond_yield( &f, &c, &r, frequency, periods, &d, &days, &answer );
				print_numbers( code, { &answer } );
			}

			std::fflush( stdout );
			continue;
		}

		if ( fn == "amort" )
		{
			std::string	timing, rate, balance, pmt, quantum;
			long		first = 0, payments = 0;
			CLZNumber	r, b, p, q, interest, principal, after;

			in >> timing >> rate >> balance >> pmt >> first >> payments >> quantum;
			read_number( r, rate );
			read_number( b, balance );
			read_number( p, pmt );

			if ( quantum != "-" )
				read_number( q, quantum );

			prepare_target( interest );
			prepare_target( principal );
			prepare_target( after );

			code = lzf_amortize( &r, &b, &p, first, payments, (timing == "begin") ? PT_begin : PT_end,
								 (quantum == "-") ? nullptr : &q, &interest, &principal, &after );
			print_numbers( code, { &interest, &principal, &after } );
			std::fflush( stdout );
			continue;
		}

		if ( fn == "npv" || fn == "irr" )
		{
			std::string								rate, text, guess;
			std::vector<std::unique_ptr<CLZNumber>>	owned;
			std::vector<CLZNumber*>					flows;
			std::vector<long>						counts;
			CLZNumber								r, g;

			if ( fn == "npv" )
				in >> rate;

			in >> text >> guess;
			read_flows( text, owned, flows, counts );

			if ( fn == "npv" )
			{
				read_number( r, rate );
				code = lzf_npv( &r, flows.data(), counts.data(), static_cast<long>( flows.size() ), &answer );
			}
			else
			{
				if ( !guess.empty() )
					read_number( g, guess );

				code = lzf_irr( flows.data(), counts.data(), static_cast<long>( flows.size() ), &answer,
								guess.empty() ? nullptr : &g );
			}

			print_numbers( code, { &answer } );
			std::fflush( stdout );
			continue;
		}

		std::string		timing, a, b, c, d, guess;

		if ( !(in >> timing >> a >> b >> c >> d) )
		{
			std::printf( "ERR bad line\n" );
			std::fflush( stdout );
			continue;
		}

		in >> guess;

		CLZNumber		w, x, y, z, g;
		PaymentTiming	t = (timing == "begin") ? PT_begin : PT_end;

		read_number( w, a );
		read_number( x, b );
		read_number( y, c );
		read_number( z, d );

		if ( !guess.empty() )
			read_number( g, guess );

		if ( fn == "n" )
			code = lzf_tvm_n( &w, &x, &y, &z, t, &answer );
		else if ( fn == "rate" )
			code = lzf_tvm_rate( &w, &x, &y, &z, t, &answer, guess.empty() ? nullptr : &g );
		else if ( fn == "pv" )
			code = lzf_tvm_pv( &w, &x, &y, &z, t, &answer );
		else if ( fn == "pmt" )
			code = lzf_tvm_pmt( &w, &x, &y, &z, t, &answer );
		else if ( fn == "fv" )
			code = lzf_tvm_fv( &w, &x, &y, &z, t, &answer );

		print_numbers( code, { &answer } );
		std::fflush( stdout );
	}

	lzu_takedown();
	return 0;
}

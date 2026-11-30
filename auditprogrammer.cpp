/////////////////////////////////////////////////////////////////
//
//	auditprogrammer.cpp
//
//	Part of Addaptic
//
//	Copyright (c) 2000-2026 by Krasche & Byrne LLC
//	Released under the MIT License; see LICENSE.
//	SPDX-License-Identifier: MIT
//
/////////////////////////////////////////////////////////////////

/*
	The programmer audit's engine side: auditprogrammer.py writes a case
	to a line, and this answers it as LZProgrammer does, one line back each.

		<base> <function> <bits> <mode> <carry> <range> <arguments...>

	mode is u, 1 or 2 (unsigned, one's, two's complement); carry and range
	are the flags going in, 0 or 1. Operands are written in the base, and
	counts and bit numbers in decimal:

		pattern|value|neg|abs|sqrt|not|pop|lj <x>
		add|sub|mul|div|rem|and|or|xor <y> <x>
		dmul <y> <x>
		ddiv|drem <high> <low> <x>
		shl|shr|asr|rl|rr|rlc|rrc <x> <count>
		sb|cb|tb <x> <bit>
		maskl|maskr <count>

	The answer is OK, the result or results as the engine writes them in
	the base (value adds 1 or 0 for a negative nought, tb gives 1 or 0),
	then the flags coming out; or ERR and the code.
*/

#include "LZProgrammer.h"

#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

static std::string text_of( CLZNumber& n )
{
	char*		cp = n.GetStringRep();
	std::string	s( (cp != nullptr) ? cp : "?" );

	::free( cp );
	return s;
}

int main()
{
	std::string	line;

	lzu_setup();

	while ( std::getline( std::cin, line ) )
	{
		std::istringstream			in( line );
		long						base = 10, bits = 0;
		std::string					fn, mode;
		int							carry = 0, range = 0;
		std::vector<std::string>	args;
		std::string					a;

		in >> base >> fn >> bits >> mode >> carry >> range;

		while ( in >> a )
			args.push_back( a );

		LZPWord		word = { bits, (mode == "u") ? CM_unsigned : (mode == "1") ? CM_ones : CM_twos };
		LZPFlags	flags = { carry != 0, range != 0 };

		CLZNumber	op[ 3 ], r1, r2;

		auto number = [&]( size_t i ) -> CLZNumber*
		{
			op[ i ].SetBase( base, false );
			op[ i ].Assign( args[ i ].c_str() );
			return &op[ i ];
		};

		auto count = [&]( size_t i ) -> long { return std::atol( args[ i ].c_str() ); };

		long		code = kFailed;
		std::string	extra;
		int			results = 1;

		r1.SetBase( base, false );
		r2.SetBase( base, false );

		if ( fn == "pattern" )		code = lzp_pattern( number( 0 ), word, &r1 );
		else if ( fn == "value" )
		{
			bool	b_nz = false;

			code = lzp_value( number( 0 ), word, &r1, &b_nz );
			extra = b_nz ? " 1" : " 0";
		}
		else if ( fn == "add" )		code = lzp_add( number( 0 ), number( 1 ), word, &flags, &r1 );
		else if ( fn == "sub" )		code = lzp_subtract( number( 0 ), number( 1 ), word, &flags, &r1 );
		else if ( fn == "mul" )		code = lzp_multiply( number( 0 ), number( 1 ), word, &flags, &r1 );
		else if ( fn == "div" )		code = lzp_divide( number( 0 ), number( 1 ), word, &flags, &r1 );
		else if ( fn == "rem" )		code = lzp_remainder( number( 0 ), number( 1 ), word, &r1 );
		else if ( fn == "neg" )		code = lzp_negate( number( 0 ), word, &flags, &r1 );
		else if ( fn == "abs" )		code = lzp_abs( number( 0 ), word, &flags, &r1 );
		else if ( fn == "sqrt" )	code = lzp_root_2( number( 0 ), word, &flags, &r1 );
		else if ( fn == "dmul" )	{ code = lzp_double_multiply( number( 0 ), number( 1 ), word, &flags, &r1, &r2 ); results = 2; }
		else if ( fn == "ddiv" )	code = lzp_double_divide( number( 0 ), number( 1 ), number( 2 ), word, &flags, &r1 );
		else if ( fn == "drem" )	code = lzp_double_remainder( number( 0 ), number( 1 ), number( 2 ), word, &r1 );
		else if ( fn == "and" )		code = lzp_and( number( 0 ), number( 1 ), word, &r1 );
		else if ( fn == "or" )		code = lzp_or( number( 0 ), number( 1 ), word, &r1 );
		else if ( fn == "xor" )		code = lzp_xor( number( 0 ), number( 1 ), word, &r1 );
		else if ( fn == "not" )		code = lzp_not( number( 0 ), word, &r1 );
		else if ( fn == "shl" )		code = lzp_shift( number( 0 ), count( 1 ), SK_left, word, &flags, &r1 );
		else if ( fn == "shr" )		code = lzp_shift( number( 0 ), count( 1 ), SK_right, word, &flags, &r1 );
		else if ( fn == "asr" )		code = lzp_shift( number( 0 ), count( 1 ), SK_arithmetic, word, &flags, &r1 );
		else if ( fn == "rl" )		code = lzp_rotate( number( 0 ), count( 1 ), true, false, word, &flags, &r1 );
		else if ( fn == "rr" )		code = lzp_rotate( number( 0 ), count( 1 ), false, false, word, &flags, &r1 );
		else if ( fn == "rlc" )		code = lzp_rotate( number( 0 ), count( 1 ), true, true, word, &flags, &r1 );
		else if ( fn == "rrc" )		code = lzp_rotate( number( 0 ), count( 1 ), false, true, word, &flags, &r1 );
		else if ( fn == "sb" )		code = lzp_set_bit( number( 0 ), count( 1 ), word, &r1 );
		else if ( fn == "cb" )		code = lzp_clear_bit( number( 0 ), count( 1 ), word, &r1 );
		else if ( fn == "tb" )
		{
			bool	b_set = false;

			code = lzp_test_bit( number( 0 ), count( 1 ), word, &b_set );
			results = 0;
			extra = b_set ? " 1" : " 0";
		}
		else if ( fn == "maskl" )	code = lzp_mask( count( 0 ), true, word, base, &r1 );
		else if ( fn == "maskr" )	code = lzp_mask( count( 0 ), false, word, base, &r1 );
		else if ( fn == "pop" )		code = lzp_bit_count( number( 0 ), word, &r1 );
		else if ( fn == "lj" )		{ code = lzp_left_justify( number( 0 ), word, &r1, &r2 ); results = 2; }

		if ( code != kNoError )
		{
			std::cout << "ERR " << code << " C=" << (flags.carry ? 1 : 0) << " G=" << (flags.outOfRange ? 1 : 0) << "\n";
			continue;
		}

		std::cout << "OK";

		if ( results >= 1 )
			std::cout << " " << text_of( r1 );

		if ( results >= 2 )
			std::cout << " " << text_of( r2 );

		std::cout << extra << " C=" << (flags.carry ? 1 : 0) << " G=" << (flags.outOfRange ? 1 : 0) << "\n";
	}

	lzu_takedown();
	return 0;
}

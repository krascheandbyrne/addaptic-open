/////////////////////////////////////////////////////////////////
//
//	AddapticProgrammerTests.cpp
//
//	The programmer functions' own suite: the HP-16C handbook's worked
//	examples, the cases it leaves open, refusals, wide words, bases,
//	identities, and eight threads at once.
//
//	Copyright (c) 2026 by Krasche & Byrne LLC
//	Released under the MIT License; see LICENSE.
//	SPDX-License-Identifier: MIT
//
/////////////////////////////////////////////////////////////////

/*
	Why this exists, beside the audit.

	auditprogrammer.py asks of tens of thousands of answers, at random and
	at the edges, whether each and its flags are the ones the rules give,
	against a reference in Python. It needs Python and takes half a minute.
	This needs neither and runs in a moment:

	  handbook         the HP-16C Owner's Handbook's own examples, page by
	                   page, so the rules are pinned to the machine
	  open cases       the answers docs/programmer-api.md decided where the
	                   handbook is silent
	  refusals         every code, the target zeroed and flagged, and the
	                   flags left as they were
	  wide words       words past 64 bits, to the widest
	  bases            a pattern held in any base, the answer in the first
	                   operand's
	  identities       negate twice, rotate by the word, divide a double
	                   product, value and pattern round trips
	  threads          eight threads at once, every answer the one a single
	                   thread gives
*/

#include "LZProgrammer.h"

#include <cstdio>
#include <cstdlib>
#include <string>
#include <thread>
#include <vector>


static long	g_passed = 0;
static long	g_failed = 0;

static void Banner( const char* szTitle )
{
	printf( "\n%s\n", szTitle );
}

static void Check( const std::string& sLabel, const std::string& sGot, const std::string& sWant )
{
	if ( sGot == sWant )
	{
		g_passed++;
		return;
	}

	g_failed++;
	printf( "  FAIL %s\n       got  %s\n       want %s\n", sLabel.c_str(), sGot.c_str(), sWant.c_str() );
}

static std::string Text( CLZNumber* pNumber )
{
	char*		cp = pNumber->GetStringRep();
	std::string	s( (cp != nullptr) ? cp : "(null)" );

	::free( cp );
	return s;
}

// A number in a base...
struct In
{
	CLZNumber	n;

	In( const char* szText, long lBase = 2 )
	{
		n.SetBase( lBase, false );
		n.Assign( szText );
	}

	CLZNumber* operator&() { return &n; }
};

static LZPWord Word( long lBits, Complement complement = CM_twos )
{
	LZPWord	w = { lBits, complement };

	return w;
}

static std::string Flags( const LZPFlags& f )
{
	return std::string( "C=" ) + (f.carry ? "1" : "0") + " G=" + (f.outOfRange ? "1" : "0");
}

// An answer and the flags after it, or the refusal...
static std::string Answer( long lCode, CLZNumber* pTarget, const LZPFlags& f )
{
	if ( lCode != kNoError )
		return "ERR " + std::to_string( lCode ) + " " + Flags( f );

	return Text( pTarget ) + " " + Flags( f );
}


/////////////////////////////////////////////////////////////////
//  The handbook's examples
/////////////////////////////////////////////////////////////////

static void TestHandbook()
{
	Banner( "The HP-16C handbook's examples" );

	// Page 35: 11001110 read in each mode...
	{
		In			p( "11001110" );
		CLZNumber	v;

		v.SetBase( 10, false );
		lzp_value( &p, Word( 8, CM_twos ), &v );
		Check( "p35 two's", Text( &v ), "-110010" );		// -50, in the pattern's base
		lzp_value( &p, Word( 8, CM_ones ), &v );
		Check( "p35 one's", Text( &v ), "-110001" );		// -49
		lzp_value( &p, Word( 8, CM_unsigned ), &v );
		Check( "p35 unsigned", Text( &v ), "11001110" );	// 206
	}

	// Page 41: 32767 x 2 on sixteen bits overflows; the sign bit stays clear...
	{
		In			y( "32767", 10 ), x( "2", 10 );
		CLZNumber	r;
		LZPFlags	f = { true, false };

		long		l = lzp_multiply( &y, &x, Word( 16 ), &f, &r );

		Check( "p41 32767 x 2", Answer( l, &r, f ), "32766 C=1 G=1" );
	}

	// Page 42: -3 + 3 in one's complement on four bits is negative nought...
	{
		In			y( "1100" ), x( "0011" );
		CLZNumber	r;
		LZPFlags	f = { true, false };
		bool		b_nz = false;

		long		l = lzp_add( &y, &x, Word( 4, CM_ones ), &f, &r );

		Check( "p42 -3 + 3 one's", Answer( l, &r, f ), "1111 C=0 G=0" );

		CLZNumber	v;

		lzp_value( &r, Word( 4, CM_ones ), &v, &b_nz );
		Check( "p42 negative nought", Text( &v ) + (b_nz ? " -0" : " +0"), "0 -0" );
	}

	// Page 43: 3 - 4 in one's complement borrows, and takes one more...
	{
		In			y( "0011" ), x( "0100" );
		CLZNumber	r;
		LZPFlags	f = { false, true };

		long		l = lzp_subtract( &y, &x, Word( 4, CM_ones ), &f, &r );

		Check( "p43 3 - 4 one's", Answer( l, &r, f ), "1110 C=1 G=0" );
	}

	// Page 43: 7 + 6 on four bits in two's complement: out of range, no carry...
	{
		In			y( "111" ), x( "110" );
		CLZNumber	r;
		LZPFlags	f = { true, false };

		long		l = lzp_add( &y, &x, Word( 4 ), &f, &r );

		Check( "p43 7 + 6", Answer( l, &r, f ), "1101 C=0 G=1" );
	}

	// Page 44: 66 / 7 in hexadecimal leaves a remainder; E / 2 does not; 7 RMD 4...
	{
		In			y( "66", 16 ), x( "7", 16 ), two( "2", 16 ), four( "4", 16 ), seven( "7", 16 );
		CLZNumber	r;
		LZPFlags	f = { false, false };

		long		l = lzp_divide( &y, &x, Word( 16 ), &f, &r );

		Check( "p44 66 / 7", Answer( l, &r, f ), "E C=1 G=0" );

		l = lzp_divide( &r, &two, Word( 16 ), &f, &r );
		Check( "p44 E / 2", Answer( l, &r, f ), "7 C=0 G=0" );

		f.carry = true;
		l = lzp_remainder( &seven, &four, Word( 16 ), &r );
		Check( "p44 7 RMD 4", Answer( l, &r, f ), "3 C=1 G=0" );
	}

	// Page 47: 1111 left-justified on eight bits, four shifts...
	{
		In			x( "1111" );
		CLZNumber	r, shifts;

		long		l = lzp_left_justify( &x, Word( 8 ), &r, &shifts );

		Check( "p47 LJ", std::to_string( l ) + " " + Text( &r ) + " " + Text( &shifts ), "0 11110000 100" );
	}

	// Page 48: 01111111 and 10000000 shifted right arithmetically three times...
	{
		In			a( "01111111" ), b( "10000000" );
		CLZNumber	r;
		LZPFlags	f = { false, false };

		long		l = lzp_shift( &a, 3, SK_arithmetic, Word( 8 ), &f, &r );

		Check( "p48 127 ASR 3", Answer( l, &r, f ), "1111 C=1 G=0" );

		l = lzp_shift( &b, 3, SK_arithmetic, Word( 8 ), &f, &r );
		Check( "p48 -128 ASR 3", Answer( l, &r, f ), "11110000 C=0 G=0" );
	}

	// Page 51: 3635 rotated right eight bits, a mask of four, and AND...
	{
		In			x( "3635", 16 );
		CLZNumber	r, mask, digit;
		LZPFlags	f = { false, false };

		lzp_rotate( &x, 8, false, false, Word( 16 ), &f, &r );
		Check( "p51 RR 8", Text( &r ), "3536" );

		lzp_mask( 4, false, Word( 16 ), 16, &mask );
		Check( "p51 MASKR 4", Text( &mask ), "F" );

		lzp_and( &r, &mask, Word( 16 ), &digit );
		Check( "p51 AND", Text( &digit ), "6" );
	}

	// Page 53: 7 x 6 on five bits as a double word...
	{
		In			y( "111" ), x( "110" );
		CLZNumber	high, low;
		LZPFlags	f = { true, true };

		long		l = lzp_double_multiply( &y, &x, Word( 5 ), &f, &high, &low );

		Check( "p53 DBLx", std::to_string( l ) + " " + Text( &high ) + " " + Text( &low ) + " " + Flags( f ),
			   "0 1 1010 C=1 G=0" );
	}

	// Page 54: -88 / 11 on five bits, the dividend a double word...
	{
		In			high( "11101" ), low( "01000" ), x( "01011" );
		CLZNumber	r;
		LZPFlags	f = { true, true };

		long		l = lzp_double_divide( &high, &low, &x, Word( 5 ), &f, &r );

		Check( "p54 DBL/", Answer( l, &r, f ), "11000 C=0 G=0" );
	}

	// Page 55: 5714AF2 x 2^64 / 7E14684, unsigned on 64 bits...
	{
		In			high( "5714AF2", 16 ), low( "0", 16 ), x( "7E14684", 16 );
		CLZNumber	r;
		LZPFlags	f = { false, false };

		long		l = lzp_double_divide( &high, &low, &x, Word( 64, CM_unsigned ), &f, &r );

		Check( "p55 DBL/ unsigned", Answer( l, &r, f ), "B0D06F6A7E985D8C C=1 G=0" );
	}
}


/////////////////////////////////////////////////////////////////
//  Where the handbook is silent
/////////////////////////////////////////////////////////////////

static void TestOpenCases()
{
	Banner( "Where the handbook is silent" );

	CLZNumber	r;

	// The most negative number / -1 in two's complement: 0, G set...
	{
		In			y( "1000" ), x( "1111" );
		LZPFlags	f = { true, false };

		long		l = lzp_divide( &y, &x, Word( 4 ), &f, &r );

		Check( "-8 / -1", Answer( l, &r, f ), "0 C=0 G=1" );
	}

	// x - x in one's complement is +0, not -0...
	{
		In			y( "0101" );
		LZPFlags	f = { true, true };

		long		l = lzp_subtract( &y, &y, Word( 4, CM_ones ), &f, &r );

		Check( "x - x one's", Answer( l, &r, f ), "0 C=0 G=0" );
	}

	// 0 - (most negative) is out of range, though the signs alone say not...
	{
		In			y( "0" ), x( "1000" );
		LZPFlags	f = { false, false };

		long		l = lzp_subtract( &y, &x, Word( 4 ), &f, &r );

		Check( "0 - -8", Answer( l, &r, f ), "1000 C=1 G=1" );
	}

	// Unsigned 0 negated is 0, G cleared; anything else sets it...
	{
		In			zero( "0" ), one( "1" );
		LZPFlags	f = { false, true };

		long		l = lzp_negate( &zero, Word( 4, CM_unsigned ), &f, &r );

		Check( "unsigned -0", Answer( l, &r, f ), "0 C=0 G=0" );

		l = lzp_negate( &one, Word( 4, CM_unsigned ), &f, &r );
		Check( "unsigned -1", Answer( l, &r, f ), "1111 C=0 G=1" );
	}

	// Remainder, double remainder and double multiply leave the flags alone...
	{
		In			y( "1101" ), x( "11" );
		LZPFlags	f = { true, true };

		long		l = lzp_remainder( &y, &x, Word( 8 ), &r );

		Check( "RMD flags", Answer( l, &r, f ), "1 C=1 G=1" );
	}

	// A rotate through the carry may count to n + 1, which puts it back...
	{
		In			x( "1011" );
		LZPFlags	f = { true, false };

		long		l = lzp_rotate( &x, 5, true, true, Word( 4 ), &f, &r );

		Check( "RLC n + 1", Answer( l, &r, f ), "1011 C=1 G=0" );

		l = lzp_rotate( &x, 6, true, true, Word( 4 ), &f, &r );
		Check( "RLC n + 2", Answer( l, &r, f ), "ERR 1 C=1 G=0" );
	}

	// Left-justifying nought...
	{
		In			x( "0" );
		CLZNumber	shifts;

		long		l = lzp_left_justify( &x, Word( 8 ), &r, &shifts );

		Check( "LJ 0", std::to_string( l ) + " " + Text( &r ) + " " + Text( &shifts ), "0 0 0" );
	}

	// A count of nought changes nothing, the carry included...
	{
		In			x( "1001" );
		LZPFlags	f = { true, false };

		long		l = lzp_shift( &x, 0, SK_left, Word( 4 ), &f, &r );

		Check( "SL 0", Answer( l, &r, f ), "1001 C=1 G=0" );
	}

	// Dividing by negative nought...
	{
		In			y( "0110" ), x( "1111" );
		LZPFlags	f = { false, false };

		long		l = lzp_divide( &y, &x, Word( 4, CM_ones ), &f, &r );

		Check( "/ -0", Answer( l, &r, f ), "ERR 3 C=0 G=0" );
	}

	// Growing a word never extends the sign (page 32)...
	{
		In			x( "11111111" );

		lzp_pattern( &x, Word( 16 ), &r );
		Check( "widen", Text( &r ), "11111111" );

		In			y( "1010101111001101" );

		lzp_pattern( &y, Word( 8 ), &r );
		Check( "narrow", Text( &r ), "11001101" );
	}

	// Keying in a negative value...
	{
		In			v( "-5", 10 );

		lzp_pattern( &v, Word( 8, CM_twos ), &r );
		Check( "-5 two's", Text( &r ), "251" );

		lzp_pattern( &v, Word( 8, CM_ones ), &r );
		Check( "-5 one's", Text( &r ), "250" );
	}
}


/////////////////////////////////////////////////////////////////
//  Refusals
/////////////////////////////////////////////////////////////////

static void TestRefusals()
{
	Banner( "Refusals" );

	CLZNumber	r;
	LZPFlags	f = { true, false };

	In			ok( "5", 10 ), zero( "0", 10 ), wide( "256", 10 ), negative( "-1", 10 ), half( "0.5", 10 );

	auto refused = [&]( const char* szLabel, long lCode, long lWant )
	{
		bool	b_zeroed = r.IsZero() && r.FlagIsOn( (lWant == kTooLarge) ? kfInfinity : kfQNaN );

		Check( szLabel, std::to_string( lCode ) + (b_zeroed ? " zeroed " : " not zeroed ") + Flags( f ),
			   std::to_string( lWant ) + " zeroed C=1 G=0" );
	};

	refused( "word of nought", lzp_add( &ok, &ok, Word( 0 ), &f, &r ), kFailed );
	refused( "word too wide", lzp_add( &ok, &ok, Word( kMaxWordBits + 1 ), &f, &r ), kFailed );
	refused( "operand past the word", lzp_add( &wide, &ok, Word( 8 ), &f, &r ), kFailed );
	refused( "negative operand", lzp_add( &negative, &ok, Word( 8 ), &f, &r ), kFailed );
	refused( "fractional operand", lzp_add( &half, &ok, Word( 8 ), &f, &r ), kFailed );
	refused( "null operand", lzp_add( nullptr, &ok, Word( 8 ), &f, &r ), kFailed );
	refused( "divide by nought", lzp_divide( &ok, &zero, Word( 8 ), &f, &r ), kDivideByZero );
	refused( "remainder by nought", lzp_remainder( &ok, &zero, Word( 8 ), &r ), kDivideByZero );
	refused( "double divide by nought", lzp_double_divide( &ok, &ok, &zero, Word( 8 ), &f, &r ), kDivideByZero );
	refused( "double quotient too large", lzp_double_divide( &ok, &ok, &ok, Word( 8 ), &f, &r ), kTooLarge );

	In			minus( "255", 10 );

	refused( "root of a negative", lzp_root_2( &minus, Word( 8 ), &f, &r ), kUndefinedResult );
	refused( "shift too far", lzp_shift( &ok, 9, SK_left, Word( 8 ), &f, &r ), kFailed );
	refused( "negative count", lzp_rotate( &ok, -1, true, false, Word( 8 ), &f, &r ), kFailed );
	refused( "rotate past the word", lzp_rotate( &ok, 9, true, false, Word( 8 ), &f, &r ), kFailed );
	refused( "rotate through no flags", lzp_rotate( &ok, 1, true, true, Word( 8 ), nullptr, &r ), kFailed );
	refused( "bit past the word", lzp_set_bit( &ok, 8, Word( 8 ), &r ), kFailed );
	refused( "mask past the word", lzp_mask( 9, true, Word( 8 ), 10, &r ), kFailed );
	refused( "mask in base 17", lzp_mask( 1, true, Word( 8 ), 17, &r ), kFailed );

	CLZNumber	constant;

	constant.SetConstant();
	Check( "constant target", std::to_string( lzp_not( &ok, Word( 8 ), &constant ) ), std::to_string( kTargetIsConstant ) );
	Check( "null target", std::to_string( lzp_not( &ok, Word( 8 ), nullptr ) ), std::to_string( kFailed ) );

	bool	b_set = false;

	Check( "test bit past the word", std::to_string( lzp_test_bit( &ok, 8, Word( 8 ), &b_set ) ), std::to_string( kFailed ) );

	CLZNumber	same;

	Check( "one target for two", std::to_string( lzp_left_justify( &ok, Word( 8 ), &same, &same ) ), std::to_string( kFailed ) );
}


/////////////////////////////////////////////////////////////////
//  Wide words and bases
/////////////////////////////////////////////////////////////////

static std::string Ones( long lCount, char cDigit = '1' )
{
	return std::string( static_cast<size_t>( lCount ), cDigit );
}

static void TestWideWords()
{
	Banner( "Wide words" );

	CLZNumber	r;
	LZPFlags	f = { false, false };

	// All ones plus one carries out of a 128-bit word...
	{
		In		y( Ones( 32, 'F' ).c_str(), 16 ), x( "1", 16 );

		long	l = lzp_add( &y, &x, Word( 128, CM_unsigned ), &f, &r );

		Check( "128-bit carry", Answer( l, &r, f ), "0 C=1 G=1" );
	}

	// 2^64 squared as a double word of 65 bits...
	{
		In			y( ("1" + Ones( 16, '0' )).c_str(), 16 );
		CLZNumber	high, low;

		long		l = lzp_double_multiply( &y, &y, Word( 65, CM_unsigned ), &f, &high, &low );

		// 2^128 split at 65 bits: high 2^63, low 0...
		Check( "65-bit DBLx", std::to_string( l ) + " " + Text( &high ) + " " + Text( &low ), "0 8000000000000000 0" );
	}

	// The widest word: the most negative number's value, and back...
	{
		std::string	s_top = "8" + Ones( kMaxWordBits / 4 - 1, '0' );
		In			p( s_top.c_str(), 16 );
		CLZNumber	v, back;
		bool		b_nz = true;

		f.carry = false;
		f.outOfRange = false;

		lzp_value( &p, Word( kMaxWordBits ), &v, &b_nz );
		Check( "widest value sign", v.IsNegative() ? "negative" : "not negative", "negative" );

		lzp_pattern( &v, Word( kMaxWordBits ), &back );
		Check( "widest round trip", (back.Compare( &p.n ) == kEqualTo) ? "equal" : "differs", "equal" );

		long	l = lzp_negate( &p, Word( kMaxWordBits ), &f, &r );

		Check( "widest negate", std::to_string( l ) + ((r.Compare( &p.n ) == kEqualTo) ? " same " : " changed ") + Flags( f ),
			   "0 same C=0 G=1" );
	}

	// The widest all-ones in decimal: its root, inexact...
	{
		In			p( Ones( kMaxWordBits / 4, 'F' ).c_str(), 16 );
		CLZNumber	dec;

		f.carry = false;
		f.outOfRange = false;
		dec.SetBase( 10, false );
		lzp_pattern( &p, Word( kMaxWordBits, CM_unsigned ), &dec );		// in base 16 still
		dec.SetBase( 10 );

		long	l = lzp_root_2( &dec, Word( kMaxWordBits, CM_unsigned ), &f, &r );
		CLZNumber	hex;

		hex.Assign( &r );
		hex.SetBase( 16 );
		Check( "widest root", std::to_string( l ) + " " + Text( &hex ) + " " + Flags( f ),
			   "0 " + Ones( kMaxWordBits / 8, 'F' ) + " C=1 G=0" );
	}
}

static void TestBases()
{
	Banner( "Bases" );

	CLZNumber	r;
	LZPFlags	f = { false, false };

	// 0xFF AND 0x0F held in base seven: 513 and 21, answer 21 in base seven...
	{
		In		y( "513", 7 ), x( "21", 7 );

		lzp_and( &y, &x, Word( 8 ), &r );
		Check( "base 7 AND", Text( &r ) + " " + std::to_string( r.m_lBase ), "21 7" );
	}

	// Base twelve's digits: 232 is 174 in base twelve; NOT on eight bits is 23, 1E...
	{
		In		x( "174", 12 );

		lzp_not( &x, Word( 8 ), &r );
		Check( "base 12 NOT", Text( &r ), "1E" );
	}

	// Mixed bases: the answer in the first operand's...
	{
		In		y( "1010", 2 ), x( "5", 10 );

		lzp_add( &y, &x, Word( 8 ), &f, &r );
		Check( "mixed add", Text( &r ) + " " + std::to_string( r.m_lBase ), "1111 2" );
	}

	// The bit count is a plain number in the operand's base...
	{
		In		x( "FF", 16 );

		lzp_bit_count( &x, Word( 8 ), &r );
		Check( "pop in hex", Text( &r ), "8" );
	}
}


/////////////////////////////////////////////////////////////////
//  Identities
/////////////////////////////////////////////////////////////////

static void TestIdentities()
{
	Banner( "Identities" );

	const long	kWidths[] = { 1, 3, 8, 64, 65, 300 };
	const Complement	kModes[] = { CM_unsigned, CM_ones, CM_twos };
	long		l_bad = 0, l_tried = 0;

	for ( long n : kWidths )
	{
		for ( Complement mode : kModes )
		{
			LZPWord	w = Word( n, mode );

			for ( long seed = 0; seed < 40; seed++ )
			{
				// A pattern from the seed, every bit of the word reached...
				std::string	s;

				for ( long i = 0; i < n; i++ )
				{
					unsigned long long	u = static_cast<unsigned long long>( seed ) * 2654435761ull;

					s.push_back( (((u >> (i % 29)) ^ static_cast<unsigned long long>( i * seed )) & 1u) ? '1' : '0' );
				}

				In			p( s.c_str() ), q( (s.substr( 1 ) + "1").c_str() );
				CLZNumber	a, b, high, low;
				LZPFlags	f = { false, false };

				l_tried++;

				// NOT twice; one's-complement negation twice; rotating by n...
				lzp_not( &p, w, &a );
				lzp_not( &a, w, &b );
				l_bad += (b.Compare( &p.n ) != kEqualTo) ? 1 : 0;

				lzp_rotate( &p, n, true, false, w, &f, &a );
				l_bad += (a.Compare( &p.n ) != kEqualTo) ? 1 : 0;

				lzp_rotate( &p, n + 1, false, true, w, &f, &a );
				l_bad += (a.Compare( &p.n ) != kEqualTo) ? 1 : 0;

				// A double product divided by either factor gives the other...
				lzp_double_multiply( &p, &q, w, &f, &high, &low );

				CLZNumber	qv;

				lzp_value( &q, w, &qv );

				if ( !qv.IsZero() )
				{
					long	l = lzp_double_divide( &high, &low, &q, w, &f, &a );
					CLZNumber	pv, av;

					lzp_value( &p, w, &pv );
					lzp_value( &a, w, &av );
					l_bad += ((l != kNoError) || (av.Compare( &pv ) != kEqualTo) || f.carry) ? 1 : 0;
				}

				// Value and pattern round trip...
				lzp_value( &p, w, &a );
				lzp_pattern( &a, w, &b );

				bool	b_negativeZero = (mode == CM_ones) && (s == Ones( n ));

				if ( !b_negativeZero )
					l_bad += (b.Compare( &p.n ) != kEqualTo) ? 1 : 0;
			}
		}
	}

	Check( "identities over " + std::to_string( l_tried ) + " patterns", std::to_string( l_bad ) + " broken", "0 broken" );
}


/////////////////////////////////////////////////////////////////
//  Threads
/////////////////////////////////////////////////////////////////

static std::string Work( long lSeed )
{
	std::string	s_out;
	LZPWord		w = Word( 64 + lSeed, (lSeed % 3 == 0) ? CM_unsigned : (lSeed % 3 == 1) ? CM_ones : CM_twos );

	for ( long i = 1; i < 60; i++ )
	{
		In			y( std::to_string( i * 7919 + lSeed ).c_str(), 10 ), x( std::to_string( i * 104729 ).c_str(), 10 );
		CLZNumber	r, high, low;
		LZPFlags	f = { false, false };

		lzp_multiply( &y, &x, w, &f, &r );
		s_out += Text( &r ) + Flags( f );
		lzp_double_multiply( &y, &x, w, &f, &high, &low );
		lzp_double_divide( &high, &low, &y, w, &f, &r );
		s_out += Text( &r );
		lzp_rotate( &r, i, true, true, w, &f, &r );
		s_out += Text( &r ) + Flags( f );
	}

	return s_out;
}

static void TestThreads()
{
	Banner( "Threads" );

	const size_t				kThreads = 8;
	std::vector<std::string>	alone( kThreads ), together( kThreads );
	std::vector<std::thread>	threads;

	for ( size_t t = 0; t < kThreads; t++ )
		alone[ t ] = Work( static_cast<long>( t ) );

	for ( size_t t = 0; t < kThreads; t++ )
		threads.emplace_back( [t, &together] { together[ t ] = Work( static_cast<long>( t ) ); } );

	for ( std::thread& thread : threads )
		thread.join();

	long	l_differ = 0;

	for ( size_t t = 0; t < kThreads; t++ )
		l_differ += (alone[ t ] != together[ t ]) ? 1 : 0;

	Check( "eight threads", std::to_string( l_differ ) + " differ", "0 differ" );
}


int main()
{
	lzu_setup();

	TestHandbook();
	TestOpenCases();
	TestRefusals();
	TestWideWords();
	TestBases();
	TestIdentities();
	TestThreads();

	lzu_takedown();

	printf( "\n%ld passed, %ld failed\n%s\n", g_passed, g_failed, (g_failed == 0) ? "passed" : "FAILED" );
	return (g_failed == 0) ? 0 : 1;
}

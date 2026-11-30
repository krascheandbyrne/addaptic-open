/////////////////////////////////////////////////////////////////
//
//	LZProgrammer.cpp
//
//	Part of Addaptic
//
//	Copyright (c) 2000-2026 by Krasche & Byrne LLC
//	Released under the MIT License; see LICENSE.
//	SPDX-License-Identifier: MIT
//
/////////////////////////////////////////////////////////////////

#include "LZProgrammer.h"

#include <cstdint>
#include <string>
#include <vector>

/*
	**How the work is done.** Every operand is read into a binary image --
	32-bit limbs, the least significant first -- and every answer worked
	out there and written back in the answer's base. In bases two, four,
	eight and sixteen the digits are the bits, regrouped; in any other the
	value goes through base sixteen by SetBase, which converts a whole
	number exactly. The arithmetic on the images is the schoolbook kind,
	with Knuth's long division, and needs nothing of the engine's: nothing
	here rounds, so nothing here depends on a working precision.

	A word is at most kMaxWordBits, and a double word twice that, so an
	image is at most 2,048 limbs and the quadratic algorithms are quick.
*/

namespace
{

typedef std::vector<uint32_t>	Limbs;

// A whole number with a sign: a value, as the modes read patterns. Nought
//	is never negative...
struct Whole
{
	bool	negative = false;
	Limbs	magnitude;
};


/////////////////////////////////////////////////////////////////
//  Binary images
/////////////////////////////////////////////////////////////////

void lzp_trim( Limbs& a )
{
	while ( !a.empty() && (a.back() == 0) )
		a.pop_back();
}

bool lzp_is_zero( const Limbs& a )
{
	for ( uint32_t limb : a )
	{
		if ( limb != 0 )
			return false;
	}

	return true;
}

long lzp_leading_zeros( uint32_t v )
{
	long	l_count = 0;

	if ( v == 0 )
		return 32;

	while ( (v & 0x80000000u) == 0 )
	{
		v <<= 1;
		l_count++;
	}

	return l_count;
}

long lzp_bit_length( const Limbs& a )
{
	for ( size_t i = a.size(); i > 0; i-- )
	{
		if ( a[ i - 1 ] != 0 )
			return static_cast<long>( 32 * i ) - lzp_leading_zeros( a[ i - 1 ] );
	}

	return 0;
}

bool lzp_bit( const Limbs& a, long lBit )
{
	size_t	i = static_cast<size_t>( lBit / 32 );

	return (i < a.size()) && (((a[ i ] >> (lBit % 32)) & 1u) != 0);
}

void lzp_put_bit( Limbs& a, long lBit, bool bSet )
{
	size_t	i = static_cast<size_t>( lBit / 32 );

	if ( i >= a.size() )
	{
		if ( !bSet )
			return;

		a.resize( i + 1, 0 );
	}

	uint32_t	mask = 1u << (lBit % 32);

	a[ i ] = bSet ? (a[ i ] | mask) : (a[ i ] & ~mask);
}

// The low lBits bits...
Limbs lzp_low( const Limbs& a, long lBits )
{
	size_t	l_limbs = static_cast<size_t>( (lBits + 31) / 32 );
	Limbs	r( a.begin(), a.begin() + static_cast<long>( (a.size() < l_limbs) ? a.size() : l_limbs ) );

	if ( (r.size() == l_limbs) && ((lBits % 32) != 0) )
		r.back() &= (1u << (lBits % 32)) - 1u;

	lzp_trim( r );
	return r;
}

// 2^lBits - 1: lBits ones...
Limbs lzp_ones( long lBits )
{
	Limbs	r( static_cast<size_t>( (lBits + 31) / 32 ), 0xFFFFFFFFu );

	if ( (lBits % 32) != 0 )
		r.back() = (1u << (lBits % 32)) - 1u;

	lzp_trim( r );
	return r;
}

Limbs lzp_power_of_two( long lBits )
{
	Limbs	r;

	lzp_put_bit( r, lBits, true );
	return r;
}

int lzp_compare( const Limbs& a, const Limbs& b )
{
	size_t	l_a = a.size(), l_b = b.size();

	while ( (l_a > 0) && (a[ l_a - 1 ] == 0) )
		l_a--;

	while ( (l_b > 0) && (b[ l_b - 1 ] == 0) )
		l_b--;

	if ( l_a != l_b )
		return (l_a < l_b) ? -1 : 1;

	for ( size_t i = l_a; i > 0; i-- )
	{
		if ( a[ i - 1 ] != b[ i - 1 ] )
			return (a[ i - 1 ] < b[ i - 1 ]) ? -1 : 1;
	}

	return 0;
}

Limbs lzp_plus( const Limbs& a, const Limbs& b )
{
	size_t		l_size = (a.size() > b.size()) ? a.size() : b.size();
	Limbs		r( l_size + 1, 0 );
	uint64_t	carry = 0;

	for ( size_t i = 0; i < l_size; i++ )
	{
		uint64_t	sum = carry + ((i < a.size()) ? a[ i ] : 0) + ((i < b.size()) ? b[ i ] : 0);

		r[ i ] = static_cast<uint32_t>( sum );
		carry = sum >> 32;
	}

	r[ l_size ] = static_cast<uint32_t>( carry );
	lzp_trim( r );
	return r;
}

// a - b, for a no less than b...
Limbs lzp_minus( const Limbs& a, const Limbs& b )
{
	Limbs		r( a.size(), 0 );
	uint64_t	borrow = 0;

	for ( size_t i = 0; i < a.size(); i++ )
	{
		uint64_t	difference = static_cast<uint64_t>( a[ i ] ) - ((i < b.size()) ? b[ i ] : 0) - borrow;

		r[ i ] = static_cast<uint32_t>( difference );
		borrow = (difference >> 63) & 1u;
	}

	lzp_trim( r );
	return r;
}

Limbs lzp_times( const Limbs& a, const Limbs& b )
{
	if ( lzp_is_zero( a ) || lzp_is_zero( b ) )
		return Limbs();

	Limbs	r( a.size() + b.size(), 0 );

	for ( size_t i = 0; i < a.size(); i++ )
	{
		uint64_t	carry = 0;

		for ( size_t j = 0; j < b.size(); j++ )
		{
			uint64_t	t = static_cast<uint64_t>( a[ i ] ) * b[ j ] + r[ i + j ] + carry;

			r[ i + j ] = static_cast<uint32_t>( t );
			carry = t >> 32;
		}

		r[ i + b.size() ] = static_cast<uint32_t>( carry );
	}

	lzp_trim( r );
	return r;
}

Limbs lzp_shift_up( const Limbs& a, long lBits )
{
	if ( lzp_is_zero( a ) )
		return Limbs();

	size_t	l_whole = static_cast<size_t>( lBits / 32 );
	long	l_part = lBits % 32;
	Limbs	r( a.size() + l_whole + 1, 0 );

	for ( size_t i = 0; i < a.size(); i++ )
	{
		r[ i + l_whole ] |= a[ i ] << l_part;

		if ( l_part != 0 )
			r[ i + l_whole + 1 ] |= a[ i ] >> (32 - l_part);
	}

	lzp_trim( r );
	return r;
}

Limbs lzp_shift_down( const Limbs& a, long lBits )
{
	size_t	l_whole = static_cast<size_t>( lBits / 32 );
	long	l_part = lBits % 32;

	if ( l_whole >= a.size() )
		return Limbs();

	Limbs	r( a.size() - l_whole, 0 );

	for ( size_t i = 0; i < r.size(); i++ )
	{
		r[ i ] = a[ i + l_whole ] >> l_part;

		if ( (l_part != 0) && (i + l_whole + 1 < a.size()) )
			r[ i ] |= a[ i + l_whole + 1 ] << (32 - l_part);
	}

	lzp_trim( r );
	return r;
}

/*
	**Long division**, a by b, b not nought: the quotient and remainder.
	Knuth's Algorithm D (The Art of Computer Programming, vol. 2, 4.3.1),
	with the divisor normalised so its top limb has its top bit set, which
	makes each trial quotient digit at most two too large.
*/

void lzp_divide_limbs( const Limbs& aIn, const Limbs& bIn, Limbs& q, Limbs& r )
{
	Limbs	a = aIn, b = bIn;

	lzp_trim( a );
	lzp_trim( b );

	if ( lzp_compare( a, b ) < 0 )
	{
		q.clear();
		r = a;
		return;
	}

	size_t	m = a.size(), n = b.size();

	if ( n == 1 )
	{
		uint64_t	rest = 0;

		q.assign( m, 0 );

		for ( size_t i = m; i > 0; i-- )
		{
			uint64_t	t = (rest << 32) | a[ i - 1 ];

			q[ i - 1 ] = static_cast<uint32_t>( t / b[ 0 ] );
			rest = t % b[ 0 ];
		}

		lzp_trim( q );
		r.assign( 1, static_cast<uint32_t>( rest ) );
		lzp_trim( r );
		return;
	}

	long	s = lzp_leading_zeros( b[ n - 1 ] );
	Limbs	v( n, 0 ), u( m + 1, 0 );

	for ( size_t i = n; i > 0; i-- )
		v[ i - 1 ] = (b[ i - 1 ] << s) | ((s != 0) && (i > 1) ? (b[ i - 2 ] >> (32 - s)) : 0);

	u[ m ] = (s != 0) ? (a[ m - 1 ] >> (32 - s)) : 0;

	for ( size_t i = m; i > 0; i-- )
		u[ i - 1 ] = (a[ i - 1 ] << s) | ((s != 0) && (i > 1) ? (a[ i - 2 ] >> (32 - s)) : 0);

	q.assign( m - n + 1, 0 );

	const uint64_t	kBase = 0x100000000ull;

	for ( size_t j = m - n + 1; j > 0; j-- )
	{
		size_t		k = j - 1;
		uint64_t	top = (static_cast<uint64_t>( u[ k + n ] ) << 32) | u[ k + n - 1 ];
		uint64_t	qhat = top / v[ n - 1 ];
		uint64_t	rhat = top % v[ n - 1 ];

		while ( (qhat >= kBase) || (qhat * v[ n - 2 ] > ((rhat << 32) | u[ k + n - 2 ])) )
		{
			qhat--;
			rhat += v[ n - 1 ];

			if ( rhat >= kBase )
				break;
		}

		// Multiply and subtract...
		uint64_t	carry = 0, borrow = 0;

		for ( size_t i = 0; i < n; i++ )
		{
			uint64_t	p = qhat * v[ i ] + carry;

			carry = p >> 32;

			uint64_t	difference = static_cast<uint64_t>( u[ i + k ] ) - static_cast<uint32_t>( p ) - borrow;

			u[ i + k ] = static_cast<uint32_t>( difference );
			borrow = (difference >> 63) & 1u;
		}

		uint64_t	difference = static_cast<uint64_t>( u[ k + n ] ) - carry - borrow;

		u[ k + n ] = static_cast<uint32_t>( difference );

		// One too many: add the divisor back...
		if ( ((difference >> 63) & 1u) != 0 )
		{
			qhat--;
			carry = 0;

			for ( size_t i = 0; i < n; i++ )
			{
				uint64_t	sum = static_cast<uint64_t>( u[ i + k ] ) + v[ i ] + carry;

				u[ i + k ] = static_cast<uint32_t>( sum );
				carry = sum >> 32;
			}

			u[ k + n ] = static_cast<uint32_t>( u[ k + n ] + carry );
		}

		q[ k ] = static_cast<uint32_t>( qhat );
	}

	lzp_trim( q );

	r.assign( n, 0 );

	for ( size_t i = 0; i < n; i++ )
		r[ i ] = (u[ i ] >> s) | ((s != 0) ? (u[ i + 1 ] << (32 - s)) : 0);

	lzp_trim( r );
}

// The square root, truncated, by Newton's method from above...
Limbs lzp_root_limbs( const Limbs& a )
{
	if ( lzp_is_zero( a ) )
		return Limbs();

	Limbs	x = lzp_power_of_two( (lzp_bit_length( a ) + 1) / 2 );

	while ( true )
	{
		Limbs	q, r;

		lzp_divide_limbs( a, x, q, r );

		Limbs	y = lzp_shift_down( lzp_plus( x, q ), 1 );

		if ( lzp_compare( y, x ) >= 0 )
			return x;

		x = y;
	}
}

long lzp_count_ones( const Limbs& a )
{
	long	l_count = 0;

	for ( uint32_t limb : a )
	{
		while ( limb != 0 )
		{
			limb &= limb - 1;
			l_count++;
		}
	}

	return l_count;
}


/////////////////////////////////////////////////////////////////
//  Values and the modes
/////////////////////////////////////////////////////////////////

Whole lzp_whole( const Limbs& magnitude, bool bNegative )
{
	Whole	w;

	w.magnitude = magnitude;
	lzp_trim( w.magnitude );
	w.negative = bNegative && !w.magnitude.empty();
	return w;
}

Whole lzp_times( const Whole& a, const Whole& b )
{
	return lzp_whole( lzp_times( a.magnitude, b.magnitude ), a.negative != b.negative );
}

Whole lzp_sum( const Whole& a, const Whole& b )
{
	if ( a.negative == b.negative )
		return lzp_whole( lzp_plus( a.magnitude, b.magnitude ), a.negative );

	if ( lzp_compare( a.magnitude, b.magnitude ) >= 0 )
		return lzp_whole( lzp_minus( a.magnitude, b.magnitude ), a.negative );

	return lzp_whole( lzp_minus( b.magnitude, a.magnitude ), b.negative );
}

Whole lzp_negated( const Whole& a )
{
	return lzp_whole( a.magnitude, !a.negative );
}

// Truncated division: the quotient toward nought, the remainder with the
//	dividend's sign...
void lzp_divide_whole( const Whole& a, const Whole& b, Whole& q, Whole& r )
{
	Limbs	l_q, l_r;

	lzp_divide_limbs( a.magnitude, b.magnitude, l_q, l_r );
	q = lzp_whole( l_q, a.negative != b.negative );
	r = lzp_whole( l_r, a.negative );
}

bool lzp_signed( LZPWord word )
{
	return word.complement != CM_unsigned;
}

// The value a pattern stands for; one's complement's negative nought is
//	nought, and said so...
Whole lzp_decode( const Limbs& pattern, LZPWord word, bool* negativeZero = nullptr )
{
	if ( negativeZero != nullptr )
		*negativeZero = false;

	if ( !lzp_signed( word ) || !lzp_bit( pattern, word.bits - 1 ) )
		return lzp_whole( pattern, false );

	if ( word.complement == CM_twos )
		return lzp_whole( lzp_minus( lzp_power_of_two( word.bits ), pattern ), true );

	Limbs	magnitude = lzp_minus( lzp_ones( word.bits ), pattern );

	if ( (negativeZero != nullptr) && magnitude.empty() )
		*negativeZero = true;

	return lzp_whole( magnitude, true );
}

// The low bits of a value's encoding in the mode: two's complement for
//	unsigned and two's, the inverted bits of |value| for a negative value in
//	one's...
Limbs lzp_encode( const Whole& value, LZPWord word )
{
	Limbs	low = lzp_low( value.magnitude, word.bits );

	if ( !value.negative )
		return low;

	if ( word.complement == CM_ones )
		return lzp_minus( lzp_ones( word.bits ), low );

	if ( low.empty() )
		return low;

	return lzp_minus( lzp_power_of_two( word.bits ), low );
}

bool lzp_in_range( const Whole& value, LZPWord word )
{
	long	l_length = lzp_bit_length( value.magnitude );

	switch ( word.complement )
	{
	case CM_unsigned:
		return !value.negative && (l_length <= word.bits);

	case CM_ones:
		return l_length <= word.bits - 1;

	case CM_twos:
	default:
		if ( !value.negative )
			return l_length <= word.bits - 1;

		return lzp_compare( value.magnitude, lzp_power_of_two( word.bits - 1 ) ) <= 0;
	}
}

// A product's or quotient's answer: the encoding when the value fits, and
//	when it does not, its low bits with the top bit the true sign in the
//	signed modes (the HP-16C handbook, page 40)...
Limbs lzp_fitted( const Whole& value, LZPWord word, bool& bOutOfRange )
{
	Limbs	r = lzp_encode( value, word );

	bOutOfRange = !lzp_in_range( value, word );

	if ( bOutOfRange && lzp_signed( word ) )
	{
		lzp_put_bit( r, word.bits - 1, value.negative );
		lzp_trim( r );
	}

	return r;
}


/////////////////////////////////////////////////////////////////
//  Numbers in and out
/////////////////////////////////////////////////////////////////

bool lzp_unusable( CLZNumber* p )
{
	return (p == nullptr) || p->IsInfinity() || p->FlagIsOn( kfQNaN ) || p->FlagIsOn( kfSNaN );
}

// Bits a digit holds in a base that is a power of two, or nought...
long lzp_digit_bits( long lBase )
{
	switch ( lBase )
	{
	case 2:		return 1;
	case 4:		return 2;
	case 8:		return 3;
	case 16:	return 4;
	default:	return 0;
	}
}

// A whole number's binary image and sign: kFailed for one that is not
//	whole, or not a number at all...
long lzp_read( CLZNumber* p, Whole& value )
{
	if ( lzp_unusable( p ) )
		return kFailed;

	CLZNumber	copy;

	copy.Assign( p );

	if ( !copy.IsInteger() )
		return kFailed;

	long	l_bits = lzp_digit_bits( copy.m_lBase );

	if ( l_bits == 0 )
	{
		copy.SetBase( 16 );
		l_bits = 4;

		if ( !copy.IsInteger() )
			return kFailed;
	}

	Limbs	magnitude;
	long	l_bit = 0;

	for ( long i = copy.m_lRadix; i < copy.m_lDigitsLength; i++ )
	{
		long	l_digit = copy.m_lpDigits[ i ];

		for ( long b = 0; b < l_bits; b++, l_bit++ )
		{
			if ( ((l_digit >> b) & 1) != 0 )
				lzp_put_bit( magnitude, l_bit, true );
		}
	}

	value = lzp_whole( magnitude, copy.m_lSign == kNegative );
	return kNoError;
}

// A pattern of the word: whole, not negative (a negative nought is
//	nought), and no wider than the word...
long lzp_read_pattern( CLZNumber* p, LZPWord word, Limbs& pattern )
{
	Whole	value;

	if ( lzp_read( p, value ) != kNoError )
		return kFailed;

	if ( value.negative || (lzp_bit_length( value.magnitude ) > word.bits) )
		return kFailed;

	pattern = value.magnitude;
	return kNoError;
}

// The value written in lBase: directly in a power of two, by way of
//	sixteen in any other base...
void lzp_write( const Whole& value, long lBase, CLZNumber* targetNumber )
{
	long	l_bits = lzp_digit_bits( lBase );
	long	l_group = (l_bits != 0) ? l_bits : 4;
	long	l_length = lzp_bit_length( value.magnitude );
	long	l_digits = (l_length + l_group - 1) / l_group;

	std::string	s_text;

	s_text.reserve( static_cast<size_t>( l_digits ) + 1 );

	for ( long d = l_digits; d > 0; d-- )
	{
		long	l_digit = 0;

		for ( long b = l_group - 1; b >= 0; b-- )
			l_digit = (l_digit << 1) | (lzp_bit( value.magnitude, (d - 1) * l_group + b ) ? 1 : 0);

		s_text.push_back( "0123456789ABCDEF"[ l_digit ] );
	}

	if ( s_text.empty() )
		s_text = "0";

	if ( l_bits != 0 )
	{
		targetNumber->SetBase( lBase, false );
		targetNumber->Assign( s_text.c_str() );
	}
	else
	{
		CLZNumber	hex;

		hex.SetBase( 16, false );
		hex.Assign( s_text.c_str() );
		hex.SetBase( lBase );
		targetNumber->Assign( &hex );
	}

	if ( value.negative )
		lz_negate( targetNumber );
}

void lzp_write_pattern( const Limbs& pattern, long lBase, CLZNumber* targetNumber )
{
	lzp_write( lzp_whole( pattern, false ), lBase, targetNumber );
}

void lzp_write_count( long lCount, long lBase, CLZNumber* targetNumber )
{
	targetNumber->SetBase( lBase, false );
	targetNumber->Assign( lCount );
}

// No answer: the target nought and flagged, as the engine leaves one...
long lzp_refuse( CLZNumber* targetNumber, long lCode )
{
	if ( (targetNumber != nullptr) && !targetNumber->IsConstant() && (lCode != kTargetIsConstant) )
	{
		targetNumber->Assign( "0" );
		targetNumber->SetFlag( (lCode == kTooLarge) ? kfInfinity : kfQNaN );
	}

	return lCode;
}

long lzp_check_word( LZPWord word )
{
	if ( (word.bits < 1) || (word.bits > kMaxWordBits) )
		return kFailed;

	if ( (word.complement != CM_unsigned) && (word.complement != CM_ones) && (word.complement != CM_twos) )
		return kFailed;

	return kNoError;
}

long lzp_check_target( CLZNumber* targetNumber )
{
	if ( targetNumber == nullptr )
		return kFailed;

	if ( targetNumber->IsConstant() )
		return kTargetIsConstant;

	return kNoError;
}

// The word and target checked, then one or two patterns read: kNoError, or
//	the refusal, the target refused with it...
long lzp_begin( LZPWord word, CLZNumber* targetNumber, CLZNumber* pFirst, Limbs& first,
				CLZNumber* pSecond = nullptr, Limbs* second = nullptr )
{
	long	l_check = lzp_check_target( targetNumber );

	if ( l_check == kNoError )
		l_check = lzp_check_word( word );

	if ( l_check == kNoError )
		l_check = lzp_read_pattern( pFirst, word, first );

	if ( (l_check == kNoError) && (second != nullptr) )
		l_check = lzp_read_pattern( pSecond, word, *second );

	if ( l_check != kNoError )
		lzp_refuse( targetNumber, l_check );

	return l_check;
}

void lzp_set_carry( LZPFlags* flags, bool bCarry )
{
	if ( flags != nullptr )
		flags->carry = bCarry;
}

void lzp_set_range( LZPFlags* flags, bool bOutOfRange )
{
	if ( flags != nullptr )
		flags->outOfRange = bOutOfRange;
}

}	// namespace


/////////////////////////////////////////////////////////////////
//  Patterns and values
/////////////////////////////////////////////////////////////////

long lzp_pattern( CLZNumber* value, LZPWord word, CLZNumber* targetNumber )
{
	long	l_check = lzp_check_target( targetNumber );

	if ( l_check == kNoError )
		l_check = lzp_check_word( word );

	Whole	w;

	if ( l_check == kNoError )
		l_check = lzp_read( value, w );

	if ( l_check != kNoError )
		return lzp_refuse( targetNumber, l_check );

	lzp_write_pattern( lzp_encode( w, word ), value->m_lBase, targetNumber );
	return kNoError;
}

long lzp_value( CLZNumber* pattern, LZPWord word, CLZNumber* targetNumber, bool* negativeZero )
{
	Limbs	p;
	long	l_check = lzp_begin( word, targetNumber, pattern, p );

	if ( l_check != kNoError )
		return l_check;

	bool	b_negativeZero = false;

	lzp_write( lzp_decode( p, word, &b_negativeZero ), pattern->m_lBase, targetNumber );

	if ( negativeZero != nullptr )
		*negativeZero = b_negativeZero;

	return kNoError;
}


/////////////////////////////////////////////////////////////////
//  Arithmetic
/////////////////////////////////////////////////////////////////

long lzp_add( CLZNumber* y, CLZNumber* x, LZPWord word, LZPFlags* flags, CLZNumber* targetNumber )
{
	Limbs	a, b;
	long	l_check = lzp_begin( word, targetNumber, y, a, x, &b );

	if ( l_check != kNoError )
		return l_check;

	Limbs	sum = lzp_plus( a, b );
	bool	b_carry = lzp_bit( sum, word.bits );
	Limbs	r = lzp_low( sum, word.bits );

	// One's complement's end-around carry, which cannot carry again: the sum
	//	is at most 2^(n+1) - 2...
	if ( b_carry && (word.complement == CM_ones) )
		r = lzp_plus( r, Limbs( 1, 1u ) );

	bool	b_out = !lzp_in_range( lzp_sum( lzp_decode( a, word ), lzp_decode( b, word ) ), word );

	lzp_write_pattern( r, y->m_lBase, targetNumber );
	lzp_set_carry( flags, b_carry );
	lzp_set_range( flags, b_out );
	return kNoError;
}

long lzp_subtract( CLZNumber* y, CLZNumber* x, LZPWord word, LZPFlags* flags, CLZNumber* targetNumber )
{
	Limbs	a, b;
	long	l_check = lzp_begin( word, targetNumber, y, a, x, &b );

	if ( l_check != kNoError )
		return l_check;

	bool	b_borrow = lzp_compare( a, b ) < 0;
	Limbs	r = b_borrow ? lzp_minus( lzp_power_of_two( word.bits ), lzp_minus( b, a ) ) : lzp_minus( a, b );

	// One's complement takes one more on a borrow...
	if ( b_borrow && (word.complement == CM_ones) )
		r = r.empty() ? lzp_ones( word.bits ) : lzp_minus( r, Limbs( 1, 1u ) );

	bool	b_out = !lzp_in_range( lzp_sum( lzp_decode( a, word ), lzp_negated( lzp_decode( b, word ) ) ), word );

	lzp_write_pattern( r, y->m_lBase, targetNumber );
	lzp_set_carry( flags, b_borrow );
	lzp_set_range( flags, b_out );
	return kNoError;
}

long lzp_multiply( CLZNumber* y, CLZNumber* x, LZPWord word, LZPFlags* flags, CLZNumber* targetNumber )
{
	Limbs	a, b;
	long	l_check = lzp_begin( word, targetNumber, y, a, x, &b );

	if ( l_check != kNoError )
		return l_check;

	bool	b_out = false;
	Limbs	r = lzp_fitted( lzp_times( lzp_decode( a, word ), lzp_decode( b, word ) ), word, b_out );

	lzp_write_pattern( r, y->m_lBase, targetNumber );
	lzp_set_range( flags, b_out );
	return kNoError;
}

long lzp_divide( CLZNumber* y, CLZNumber* x, LZPWord word, LZPFlags* flags, CLZNumber* targetNumber )
{
	Limbs	a, b;
	long	l_check = lzp_begin( word, targetNumber, y, a, x, &b );

	if ( l_check != kNoError )
		return l_check;

	Whole	divisor = lzp_decode( b, word );

	if ( divisor.magnitude.empty() )
		return lzp_refuse( targetNumber, kDivideByZero );

	Whole	q, rest;

	lzp_divide_whole( lzp_decode( a, word ), divisor, q, rest );

	bool	b_out = false;
	Limbs	r = lzp_fitted( q, word, b_out );

	lzp_write_pattern( r, y->m_lBase, targetNumber );
	lzp_set_carry( flags, !rest.magnitude.empty() );
	lzp_set_range( flags, b_out );
	return kNoError;
}

long lzp_remainder( CLZNumber* y, CLZNumber* x, LZPWord word, CLZNumber* targetNumber )
{
	Limbs	a, b;
	long	l_check = lzp_begin( word, targetNumber, y, a, x, &b );

	if ( l_check != kNoError )
		return l_check;

	Whole	divisor = lzp_decode( b, word );

	if ( divisor.magnitude.empty() )
		return lzp_refuse( targetNumber, kDivideByZero );

	Whole	q, rest;

	lzp_divide_whole( lzp_decode( a, word ), divisor, q, rest );
	lzp_write_pattern( lzp_encode( rest, word ), y->m_lBase, targetNumber );
	return kNoError;
}

long lzp_negate( CLZNumber* x, LZPWord word, LZPFlags* flags, CLZNumber* targetNumber )
{
	Limbs	p;
	long	l_check = lzp_begin( word, targetNumber, x, p );

	if ( l_check != kNoError )
		return l_check;

	Limbs	r;
	bool	b_out = false;

	switch ( word.complement )
	{
	case CM_ones:
		r = lzp_minus( lzp_ones( word.bits ), p );
		break;

	case CM_unsigned:
		r = p.empty() ? p : lzp_minus( lzp_power_of_two( word.bits ), p );
		b_out = !p.empty();
		break;

	case CM_twos:
	default:
		if ( lzp_compare( p, lzp_power_of_two( word.bits - 1 ) ) == 0 )
		{
			r = p;
			b_out = true;
		}
		else
		{
			r = p.empty() ? p : lzp_minus( lzp_power_of_two( word.bits ), p );
		}
		break;
	}

	lzp_write_pattern( r, x->m_lBase, targetNumber );
	lzp_set_range( flags, b_out );
	return kNoError;
}

long lzp_abs( CLZNumber* x, LZPWord word, LZPFlags* flags, CLZNumber* targetNumber )
{
	Limbs	p;
	long	l_check = lzp_begin( word, targetNumber, x, p );

	if ( l_check != kNoError )
		return l_check;

	Limbs	r = p;
	bool	b_out = false;

	if ( lzp_signed( word ) && lzp_bit( p, word.bits - 1 ) )
	{
		if ( word.complement == CM_ones )
			r = lzp_minus( lzp_ones( word.bits ), p );
		else if ( lzp_compare( p, lzp_power_of_two( word.bits - 1 ) ) == 0 )
			b_out = true;
		else
			r = lzp_minus( lzp_power_of_two( word.bits ), p );
	}

	lzp_write_pattern( r, x->m_lBase, targetNumber );
	lzp_set_range( flags, b_out );
	return kNoError;
}

long lzp_root_2( CLZNumber* x, LZPWord word, LZPFlags* flags, CLZNumber* targetNumber )
{
	Limbs	p;
	long	l_check = lzp_begin( word, targetNumber, x, p );

	if ( l_check != kNoError )
		return l_check;

	Whole	value = lzp_decode( p, word );

	if ( value.negative )
		return lzp_refuse( targetNumber, kUndefinedResult );

	Limbs	r = lzp_root_limbs( value.magnitude );

	lzp_write_pattern( r, x->m_lBase, targetNumber );
	lzp_set_carry( flags, lzp_compare( lzp_times( r, r ), value.magnitude ) != 0 );
	return kNoError;
}


/////////////////////////////////////////////////////////////////
//  Double words
/////////////////////////////////////////////////////////////////

namespace
{

LZPWord lzp_double( LZPWord word )
{
	LZPWord	w = word;

	w.bits = 2 * word.bits;
	return w;
}

// The double word's value, high and low read as one of 2n bits...
Whole lzp_double_value( const Limbs& high, const Limbs& low, LZPWord word )
{
	return lzp_decode( lzp_plus( lzp_shift_up( high, word.bits ), low ), lzp_double( word ) );
}

}	// namespace

long lzp_double_multiply( CLZNumber* y, CLZNumber* x, LZPWord word, LZPFlags* flags,
						  CLZNumber* highTarget, CLZNumber* lowTarget )
{
	long	l_check = lzp_check_target( lowTarget );

	if ( (l_check == kNoError) && (lowTarget == highTarget) )
		l_check = kFailed;

	Limbs	a, b;

	if ( l_check != kNoError )
	{
		lzp_refuse( highTarget, l_check );
		return lzp_refuse( lowTarget, l_check );
	}

	l_check = lzp_begin( word, highTarget, y, a, x, &b );

	if ( l_check != kNoError )
		return lzp_refuse( lowTarget, l_check );

	long	l_base = y->m_lBase;
	Limbs	product = lzp_encode( lzp_times( lzp_decode( a, word ), lzp_decode( b, word ) ), lzp_double( word ) );

	lzp_write_pattern( lzp_shift_down( product, word.bits ), l_base, highTarget );
	lzp_write_pattern( lzp_low( product, word.bits ), l_base, lowTarget );
	lzp_set_range( flags, false );
	return kNoError;
}

long lzp_double_divide( CLZNumber* high, CLZNumber* low, CLZNumber* x, LZPWord word,
						LZPFlags* flags, CLZNumber* targetNumber )
{
	Limbs	h, l, b;
	long	l_check = lzp_begin( word, targetNumber, high, h, low, &l );

	if ( l_check == kNoError )
	{
		l_check = lzp_read_pattern( x, word, b );

		if ( l_check != kNoError )
			return lzp_refuse( targetNumber, l_check );
	}
	else
	{
		return l_check;
	}

	Whole	divisor = lzp_decode( b, word );

	if ( divisor.magnitude.empty() )
		return lzp_refuse( targetNumber, kDivideByZero );

	Whole	q, rest;

	lzp_divide_whole( lzp_double_value( h, l, word ), divisor, q, rest );

	if ( !lzp_in_range( q, word ) )
		return lzp_refuse( targetNumber, kTooLarge );

	lzp_write_pattern( lzp_encode( q, word ), high->m_lBase, targetNumber );
	lzp_set_carry( flags, !rest.magnitude.empty() );
	lzp_set_range( flags, false );
	return kNoError;
}

long lzp_double_remainder( CLZNumber* high, CLZNumber* low, CLZNumber* x, LZPWord word,
						   CLZNumber* targetNumber )
{
	Limbs	h, l, b;
	long	l_check = lzp_begin( word, targetNumber, high, h, low, &l );

	if ( l_check == kNoError )
	{
		l_check = lzp_read_pattern( x, word, b );

		if ( l_check != kNoError )
			return lzp_refuse( targetNumber, l_check );
	}
	else
	{
		return l_check;
	}

	Whole	divisor = lzp_decode( b, word );

	if ( divisor.magnitude.empty() )
		return lzp_refuse( targetNumber, kDivideByZero );

	Whole	q, rest;

	lzp_divide_whole( lzp_double_value( h, l, word ), divisor, q, rest );
	lzp_write_pattern( lzp_encode( rest, word ), high->m_lBase, targetNumber );
	return kNoError;
}


/////////////////////////////////////////////////////////////////
//  Logic, shifts and rotates
/////////////////////////////////////////////////////////////////

namespace
{

enum LogicOp { LO_and, LO_or, LO_xor };

long lzp_logic( CLZNumber* y, CLZNumber* x, LZPWord word, CLZNumber* targetNumber, LogicOp op )
{
	Limbs	a, b;
	long	l_check = lzp_begin( word, targetNumber, y, a, x, &b );

	if ( l_check != kNoError )
		return l_check;

	size_t	l_size = (a.size() > b.size()) ? a.size() : b.size();

	a.resize( l_size, 0 );
	b.resize( l_size, 0 );

	Limbs	r( l_size, 0 );

	for ( size_t i = 0; i < l_size; i++ )
		r[ i ] = (op == LO_and) ? (a[ i ] & b[ i ]) : (op == LO_or) ? (a[ i ] | b[ i ]) : (a[ i ] ^ b[ i ]);

	lzp_trim( r );
	lzp_write_pattern( r, y->m_lBase, targetNumber );
	return kNoError;
}

}	// namespace

long lzp_and( CLZNumber* y, CLZNumber* x, LZPWord word, CLZNumber* targetNumber )
{
	return lzp_logic( y, x, word, targetNumber, LO_and );
}

long lzp_or( CLZNumber* y, CLZNumber* x, LZPWord word, CLZNumber* targetNumber )
{
	return lzp_logic( y, x, word, targetNumber, LO_or );
}

long lzp_xor( CLZNumber* y, CLZNumber* x, LZPWord word, CLZNumber* targetNumber )
{
	return lzp_logic( y, x, word, targetNumber, LO_xor );
}

long lzp_not( CLZNumber* x, LZPWord word, CLZNumber* targetNumber )
{
	Limbs	p;
	long	l_check = lzp_begin( word, targetNumber, x, p );

	if ( l_check != kNoError )
		return l_check;

	lzp_write_pattern( lzp_minus( lzp_ones( word.bits ), p ), x->m_lBase, targetNumber );
	return kNoError;
}

long lzp_shift( CLZNumber* x, long count, ShiftKind kind, LZPWord word,
				LZPFlags* flags, CLZNumber* targetNumber )
{
	Limbs	p;
	long	l_check = lzp_begin( word, targetNumber, x, p );

	if ( l_check != kNoError )
		return l_check;

	if ( (count < 0) || (count > word.bits) ||
		 ((kind != SK_left) && (kind != SK_right) && (kind != SK_arithmetic)) )
		return lzp_refuse( targetNumber, kFailed );

	if ( count == 0 )
	{
		lzp_write_pattern( p, x->m_lBase, targetNumber );
		return kNoError;
	}

	Limbs	r;
	bool	b_carry;

	if ( kind == SK_left )
	{
		b_carry = lzp_bit( p, word.bits - count );
		r = lzp_low( lzp_shift_up( p, count ), word.bits );
	}
	else
	{
		b_carry = lzp_bit( p, count - 1 );
		r = lzp_shift_down( p, count );

		// The sign copied in at the top...
		if ( (kind == SK_arithmetic) && lzp_signed( word ) && lzp_bit( p, word.bits - 1 ) )
		{
			for ( long i = word.bits - count; i < word.bits; i++ )
				lzp_put_bit( r, i, true );
		}
	}

	lzp_write_pattern( r, x->m_lBase, targetNumber );
	lzp_set_carry( flags, b_carry );
	return kNoError;
}

long lzp_rotate( CLZNumber* x, long count, bool left, bool throughCarry, LZPWord word,
				 LZPFlags* flags, CLZNumber* targetNumber )
{
	Limbs	p;
	long	l_check = lzp_begin( word, targetNumber, x, p );

	if ( l_check != kNoError )
		return l_check;

	long	l_ring = throughCarry ? word.bits + 1 : word.bits;

	if ( (count < 0) || (count > l_ring) || (throughCarry && (flags == nullptr)) )
		return lzp_refuse( targetNumber, kFailed );

	if ( count == 0 )
	{
		lzp_write_pattern( p, x->m_lBase, targetNumber );
		return kNoError;
	}

	// The ring: the word, and the carry above it when it takes part...
	Limbs	ring = p;

	if ( throughCarry )
		lzp_put_bit( ring, word.bits, flags->carry );

	long	l_up = left ? (count % l_ring) : ((l_ring - count % l_ring) % l_ring);

	ring = lzp_plus( lzp_low( lzp_shift_up( ring, l_up ), l_ring ), lzp_shift_down( ring, l_ring - l_up ) );

	Limbs	r = lzp_low( ring, word.bits );
	bool	b_carry;

	if ( throughCarry )
		b_carry = lzp_bit( ring, word.bits );
	else
		b_carry = left ? lzp_bit( r, 0 ) : lzp_bit( r, word.bits - 1 );

	lzp_write_pattern( r, x->m_lBase, targetNumber );
	lzp_set_carry( flags, b_carry );
	return kNoError;
}


/////////////////////////////////////////////////////////////////
//  Bits
/////////////////////////////////////////////////////////////////

namespace
{

long lzp_put( CLZNumber* x, long bit, LZPWord word, CLZNumber* targetNumber, bool bSet )
{
	Limbs	p;
	long	l_check = lzp_begin( word, targetNumber, x, p );

	if ( l_check != kNoError )
		return l_check;

	if ( (bit < 0) || (bit >= word.bits) )
		return lzp_refuse( targetNumber, kFailed );

	lzp_put_bit( p, bit, bSet );
	lzp_trim( p );
	lzp_write_pattern( p, x->m_lBase, targetNumber );
	return kNoError;
}

}	// namespace

long lzp_set_bit( CLZNumber* x, long bit, LZPWord word, CLZNumber* targetNumber )
{
	return lzp_put( x, bit, word, targetNumber, true );
}

long lzp_clear_bit( CLZNumber* x, long bit, LZPWord word, CLZNumber* targetNumber )
{
	return lzp_put( x, bit, word, targetNumber, false );
}

long lzp_test_bit( CLZNumber* x, long bit, LZPWord word, bool* isSet )
{
	Limbs	p;

	if ( (isSet == nullptr) || (lzp_check_word( word ) != kNoError) || (lzp_read_pattern( x, word, p ) != kNoError) ||
		 (bit < 0) || (bit >= word.bits) )
		return kFailed;

	*isSet = lzp_bit( p, bit );
	return kNoError;
}

long lzp_mask( long count, bool left, LZPWord word, long base, CLZNumber* targetNumber )
{
	long	l_check = lzp_check_target( targetNumber );

	if ( l_check == kNoError )
		l_check = lzp_check_word( word );

	if ( (l_check == kNoError) && ((count < 0) || (count > word.bits) || (base < 2) || (base > 16)) )
		l_check = kFailed;

	if ( l_check != kNoError )
		return lzp_refuse( targetNumber, l_check );

	Limbs	r = lzp_ones( count );

	if ( left )
		r = lzp_shift_up( r, word.bits - count );

	lzp_write_pattern( r, base, targetNumber );
	return kNoError;
}

long lzp_bit_count( CLZNumber* x, LZPWord word, CLZNumber* targetNumber )
{
	Limbs	p;
	long	l_check = lzp_begin( word, targetNumber, x, p );

	if ( l_check != kNoError )
		return l_check;

	lzp_write_count( lzp_count_ones( p ), x->m_lBase, targetNumber );
	return kNoError;
}

long lzp_left_justify( CLZNumber* x, LZPWord word, CLZNumber* targetNumber, CLZNumber* shiftsTarget )
{
	long	l_check = lzp_check_target( shiftsTarget );

	if ( (l_check == kNoError) && (shiftsTarget == targetNumber) )
		l_check = kFailed;

	if ( l_check != kNoError )
	{
		lzp_refuse( targetNumber, l_check );
		return lzp_refuse( shiftsTarget, l_check );
	}

	Limbs	p;

	l_check = lzp_begin( word, targetNumber, x, p );

	if ( l_check != kNoError )
		return lzp_refuse( shiftsTarget, l_check );

	long	l_base = x->m_lBase;
	long	l_shifts = p.empty() ? 0 : word.bits - lzp_bit_length( p );

	lzp_write_pattern( lzp_shift_up( p, l_shifts ), l_base, targetNumber );
	lzp_write_count( l_shifts, l_base, shiftsTarget );
	return kNoError;
}

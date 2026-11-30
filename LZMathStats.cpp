/////////////////////////////////////////////////////////////////
//
//	LZMathStats.cpp
//
//	Part of Addaptic
//
//	Copyright (c) 2026 by Krasche & Byrne LLC
//	Released under the MIT License; see LICENSE.
//	SPDX-License-Identifier: MIT
//
/////////////////////////////////////////////////////////////////

#include "LZMathStats.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

/*
	**How these answers are worked.** Every operand is a number that ends:
	n / b^k, n whole, in its own base b. So statistics and matrices are
	worked in whole numbers, exactly -- the lists and matrices scaled by a
	common denominator, matrices eliminated without fractions (Bareiss) --
	and each answer is one fraction p / q of whole numbers, or its square
	root. That is rounded once: the whole part of |p / q| b^R taken
	exactly, with where the rest lies against a half -- nought, below,
	exactly on it, above -- decided from the remainder, and for a square
	root from an integer square root and a comparison of squares. Then a
	value with the same whole part and a tail on the same side is handed to
	the target's own Round, so every rounding mode, the stateful ones
	included, rounds as the engine rounds anything else, and a tie is a tie.

	**The transcendental functions** -- erf, the normal distribution and
	its inverse -- are worked in binary fixed point with a bound on the
	error, and rounded once the whole interval lies on one side of every
	boundary; their arguments are exact, so a tie happens only where the
	answer is exact, and those are answered first.

	**The whole numbers** are vectors of 32-bit limbs, least significant
	first: schoolbook arithmetic, Karatsuba's product past a few dozen
	limbs, Knuth's long division and Newton's integer square root.
*/

namespace
{

/////////////////////////////////////////////////////////////////
//  Whole numbers
/////////////////////////////////////////////////////////////////

typedef std::vector<uint32_t>	Limbs;

const long	kKaratsubaLimbs = 40;

void lzs_trim( Limbs& a )
{
	while ( !a.empty() && (a.back() == 0) )
		a.pop_back();
}

int lzs_leading_zeros( uint32_t v )
{
	int	n = 0;

	if ( v == 0 )
		return 32;

	while ( (v & 0x80000000u) == 0 )
	{
		v <<= 1;
		n++;
	}

	return n;
}

long lzs_bits( const Limbs& a )
{
	if ( a.empty() )
		return 0;

	return static_cast<long>( 32 * a.size() ) - lzs_leading_zeros( a.back() );
}

Limbs lzs_limbs( uint64_t v )
{
	Limbs	r;

	while ( v != 0 )
	{
		r.push_back( static_cast<uint32_t>( v ) );
		v >>= 32;
	}

	return r;
}

int lzs_cmp( const Limbs& a, const Limbs& b )
{
	if ( a.size() != b.size() )
		return (a.size() < b.size()) ? -1 : 1;

	for ( size_t i = a.size(); i > 0; i-- )
	{
		if ( a[ i - 1 ] != b[ i - 1 ] )
			return (a[ i - 1 ] < b[ i - 1 ]) ? -1 : 1;
	}

	return 0;
}

Limbs lzs_add( const Limbs& a, const Limbs& b )
{
	const Limbs&	l = (a.size() >= b.size()) ? a : b;
	const Limbs&	s = (a.size() >= b.size()) ? b : a;
	Limbs			r( l.size() + 1 );
	uint64_t		carry = 0;

	for ( size_t i = 0; i < l.size(); i++ )
	{
		uint64_t	t = static_cast<uint64_t>( l[ i ] ) + ((i < s.size()) ? s[ i ] : 0) + carry;

		r[ i ] = static_cast<uint32_t>( t );
		carry = t >> 32;
	}

	r[ l.size() ] = static_cast<uint32_t>( carry );
	lzs_trim( r );
	return r;
}

// a - b, a no less than b...
Limbs lzs_sub( const Limbs& a, const Limbs& b )
{
	Limbs	r( a.size() );
	int64_t	borrow = 0;

	for ( size_t i = 0; i < a.size(); i++ )
	{
		int64_t	t = static_cast<int64_t>( a[ i ] ) - ((i < b.size()) ? b[ i ] : 0) - borrow;

		borrow = (t < 0) ? 1 : 0;
		r[ i ] = static_cast<uint32_t>( t + (borrow << 32) );
	}

	lzs_trim( r );
	return r;
}

Limbs lzs_mul_school( const Limbs& a, const Limbs& b )
{
	if ( a.empty() || b.empty() )
		return Limbs();

	Limbs	r( a.size() + b.size() );

	for ( size_t i = 0; i < a.size(); i++ )
	{
		uint64_t	carry = 0;
		uint64_t	ai = a[ i ];

		if ( ai == 0 )
			continue;

		for ( size_t j = 0; j < b.size(); j++ )
		{
			uint64_t	t = ai * b[ j ] + r[ i + j ] + carry;

			r[ i + j ] = static_cast<uint32_t>( t );
			carry = t >> 32;
		}

		size_t	k = i + b.size();

		while ( carry != 0 )
		{
			uint64_t	t = static_cast<uint64_t>( r[ k ] ) + carry;

			r[ k++ ] = static_cast<uint32_t>( t );
			carry = t >> 32;
		}
	}

	lzs_trim( r );
	return r;
}

Limbs lzs_low( const Limbs& a, size_t n )
{
	Limbs	r( a.begin(), a.begin() + static_cast<std::ptrdiff_t>( std::min( n, a.size() ) ) );

	lzs_trim( r );
	return r;
}

Limbs lzs_high( const Limbs& a, size_t n )
{
	if ( a.size() <= n )
		return Limbs();

	return Limbs( a.begin() + static_cast<std::ptrdiff_t>( n ), a.end() );
}

Limbs lzs_shift_limbs( const Limbs& a, size_t n )
{
	if ( a.empty() )
		return a;

	Limbs	r( n, 0 );

	r.insert( r.end(), a.begin(), a.end() );
	return r;
}

Limbs lzs_mul( const Limbs& a, const Limbs& b )
{
	if ( (static_cast<long>( a.size() ) < kKaratsubaLimbs) || (static_cast<long>( b.size() ) < kKaratsubaLimbs) )
		return lzs_mul_school( a, b );

	size_t	h = std::max( a.size(), b.size() ) / 2;
	Limbs	a0 = lzs_low( a, h ), a1 = lzs_high( a, h );
	Limbs	b0 = lzs_low( b, h ), b1 = lzs_high( b, h );
	Limbs	z0 = lzs_mul( a0, b0 );
	Limbs	z2 = lzs_mul( a1, b1 );
	Limbs	z1 = lzs_sub( lzs_sub( lzs_mul( lzs_add( a0, a1 ), lzs_add( b0, b1 ) ), z0 ), z2 );

	return lzs_add( lzs_add( z0, lzs_shift_limbs( z1, h ) ), lzs_shift_limbs( z2, 2 * h ) );
}

Limbs lzs_mul_small( const Limbs& a, uint32_t m, uint32_t add = 0 )
{
	Limbs		r( a.size() + 1 );
	uint64_t	carry = add;

	for ( size_t i = 0; i < a.size(); i++ )
	{
		uint64_t	t = static_cast<uint64_t>( a[ i ] ) * m + carry;

		r[ i ] = static_cast<uint32_t>( t );
		carry = t >> 32;
	}

	r[ a.size() ] = static_cast<uint32_t>( carry );
	lzs_trim( r );
	return r;
}

// a divided by d in place, answering the remainder...
uint32_t lzs_div_small( Limbs& a, uint32_t d )
{
	uint64_t	rem = 0;

	for ( size_t i = a.size(); i > 0; i-- )
	{
		uint64_t	t = (rem << 32) | a[ i - 1 ];

		a[ i - 1 ] = static_cast<uint32_t>( t / d );
		rem = t % d;
	}

	lzs_trim( a );
	return static_cast<uint32_t>( rem );
}

Limbs lzs_shl( const Limbs& a, long bits )
{
	if ( a.empty() || (bits <= 0) )
		return a;

	size_t	whole = static_cast<size_t>( bits / 32 );
	int		part = static_cast<int>( bits % 32 );
	Limbs	r( whole, 0 );

	if ( part == 0 )
		r.insert( r.end(), a.begin(), a.end() );
	else
	{
		uint32_t	carry = 0;

		for ( uint32_t limb : a )
		{
			r.push_back( (limb << part) | carry );
			carry = limb >> (32 - part);
		}

		r.push_back( carry );
	}

	lzs_trim( r );
	return r;
}

Limbs lzs_shr( const Limbs& a, long bits )
{
	if ( bits <= 0 )
		return a;

	size_t	whole = static_cast<size_t>( bits / 32 );
	int		part = static_cast<int>( bits % 32 );

	if ( whole >= a.size() )
		return Limbs();

	Limbs	r( a.begin() + static_cast<std::ptrdiff_t>( whole ), a.end() );

	if ( part != 0 )
	{
		for ( size_t i = 0; i < r.size(); i++ )
		{
			uint32_t	next = (i + 1 < r.size()) ? r[ i + 1 ] : 0;

			r[ i ] = (r[ i ] >> part) | (next << (32 - part));
		}
	}

	lzs_trim( r );
	return r;
}

// Knuth's Algorithm D: q and r with a = q v + r, 0 <= r < v. v not nought...
void lzs_divmod( const Limbs& a, const Limbs& v, Limbs& q, Limbs& r )
{
	if ( lzs_cmp( a, v ) < 0 )
	{
		q.clear();
		r = a;
		return;
	}

	if ( v.size() == 1 )
	{
		q = a;
		uint32_t	rem = lzs_div_small( q, v[ 0 ] );

		r = lzs_limbs( rem );
		return;
	}

	size_t		n = v.size();
	size_t		m = a.size();
	int			s = lzs_leading_zeros( v.back() );
	Limbs		vn( n ), un( m + 1 );

	for ( size_t i = n - 1; i > 0; i-- )
		vn[ i ] = (v[ i ] << s) | ((s == 0) ? 0 : (v[ i - 1 ] >> (32 - s)));

	vn[ 0 ] = v[ 0 ] << s;
	un[ m ] = (s == 0) ? 0 : (a[ m - 1 ] >> (32 - s));

	for ( size_t i = m - 1; i > 0; i-- )
		un[ i ] = (a[ i ] << s) | ((s == 0) ? 0 : (a[ i - 1 ] >> (32 - s)));

	un[ 0 ] = a[ 0 ] << s;
	q.assign( m - n + 1, 0 );

	const uint64_t	kBase = 0x100000000ull;

	for ( size_t jj = m - n + 1; jj > 0; jj-- )
	{
		size_t		j = jj - 1;
		uint64_t	num = (static_cast<uint64_t>( un[ j + n ] ) << 32) | un[ j + n - 1 ];
		uint64_t	qhat = num / vn[ n - 1 ];
		uint64_t	rhat = num % vn[ n - 1 ];

		while ( (qhat >= kBase) || (qhat * vn[ n - 2 ] > ((rhat << 32) | un[ j + n - 2 ])) )
		{
			qhat--;
			rhat += vn[ n - 1 ];

			if ( rhat >= kBase )
				break;
		}

		int64_t	k = 0;
		int64_t	t = 0;

		for ( size_t i = 0; i < n; i++ )
		{
			uint64_t	p = qhat * vn[ i ];

			t = static_cast<int64_t>( un[ i + j ] ) - k - static_cast<int64_t>( p & 0xFFFFFFFFull );
			un[ i + j ] = static_cast<uint32_t>( t );
			k = static_cast<int64_t>( p >> 32 ) - (t >> 32);
		}

		t = static_cast<int64_t>( un[ j + n ] ) - k;
		un[ j + n ] = static_cast<uint32_t>( t );
		q[ j ] = static_cast<uint32_t>( qhat );

		if ( t < 0 )
		{
			uint64_t	c = 0;

			q[ j ]--;

			for ( size_t i = 0; i < n; i++ )
			{
				uint64_t	u = static_cast<uint64_t>( un[ i + j ] ) + vn[ i ] + c;

				un[ i + j ] = static_cast<uint32_t>( u );
				c = u >> 32;
			}

			un[ j + n ] = static_cast<uint32_t>( un[ j + n ] + c );
		}
	}

	r.assign( n, 0 );

	for ( size_t i = 0; i < n; i++ )
		r[ i ] = (un[ i ] >> s) | ((s == 0) ? 0 : (un[ i + 1 ] << (32 - s)));

	lzs_trim( q );
	lzs_trim( r );
}

Limbs lzs_div( const Limbs& a, const Limbs& b )
{
	Limbs	q, r;

	lzs_divmod( a, b, q, r );
	return q;
}

// The whole part of the square root, by Newton's method from above...
Limbs lzs_isqrt( const Limbs& a )
{
	if ( a.empty() )
		return a;

	Limbs	x = lzs_shl( Limbs( 1, 1 ), (lzs_bits( a ) + 1) / 2 );

	for ( ;; )
	{
		Limbs	y = lzs_shr( lzs_add( x, lzs_div( a, x ) ), 1 );

		if ( lzs_cmp( y, x ) >= 0 )
			return x;

		x.swap( y );
	}
}

Limbs lzs_gcd( Limbs a, Limbs b )
{
	while ( !b.empty() )
	{
		Limbs	q, r;

		lzs_divmod( a, b, q, r );
		a.swap( b );
		b.swap( r );
	}

	return a;
}

Limbs lzs_pow( uint32_t b, long k )
{
	Limbs	r( 1, 1 );
	Limbs	p( 1, b );

	while ( k > 0 )
	{
		if ( (k & 1) != 0 )
			r = lzs_mul( r, p );

		k >>= 1;

		if ( k > 0 )
			p = lzs_mul( p, p );
	}

	return r;
}

Limbs lzs_pow_limbs( const Limbs& b, long k )
{
	Limbs	r( 1, 1 );
	Limbs	p = b;

	while ( k > 0 )
	{
		if ( (k & 1) != 0 )
			r = lzs_mul( r, p );

		k >>= 1;

		if ( k > 0 )
			p = lzs_mul( p, p );
	}

	return r;
}

// Signed: a magnitude and a sign, nought never negative...
struct Int
{
	Limbs	m;
	bool	neg = false;
};

Int lzs_int( const Limbs& m, bool neg = false )
{
	Int	r;

	r.m = m;
	r.neg = neg && !m.empty();
	return r;
}

bool lzs_zero( const Int& a )
{
	return a.m.empty();
}

Int lzs_neg( const Int& a )
{
	return lzs_int( a.m, !a.neg );
}

Int lzs_iadd( const Int& a, const Int& b )
{
	if ( a.neg == b.neg )
		return lzs_int( lzs_add( a.m, b.m ), a.neg );

	int	c = lzs_cmp( a.m, b.m );

	if ( c == 0 )
		return Int();

	if ( c > 0 )
		return lzs_int( lzs_sub( a.m, b.m ), a.neg );

	return lzs_int( lzs_sub( b.m, a.m ), b.neg );
}

Int lzs_isub( const Int& a, const Int& b )
{
	return lzs_iadd( a, lzs_neg( b ) );
}

Int lzs_imul( const Int& a, const Int& b )
{
	return lzs_int( lzs_mul( a.m, b.m ), a.neg != b.neg );
}

Int lzs_imul( const Int& a, const Limbs& b )
{
	return lzs_int( lzs_mul( a.m, b ), a.neg );
}

// a / b where b divides a...
Int lzs_idiv_exact( const Int& a, const Int& b )
{
	return lzs_int( lzs_div( a.m, b.m ), a.neg != b.neg );
}

/////////////////////////////////////////////////////////////////
//  Numbers in
/////////////////////////////////////////////////////////////////

// Digits of lBase that fit one limb, and the base to that power...
long lzs_chunk( long lBase, uint32_t* pPower )
{
	uint64_t	p = 1;
	long		c = 0;

	while ( p * static_cast<uint64_t>( lBase ) <= 0xFFFFFFFFull )
	{
		p *= static_cast<uint64_t>( lBase );
		c++;
	}

	*pPower = static_cast<uint32_t>( p );
	return c;
}

bool lzs_unusable( CLZNumber* p )
{
	return (p == nullptr) || p->IsInfinity() || p->FlagIsOn( kfQNaN ) || p->FlagIsOn( kfSNaN );
}

/*
	**A number exactly**: n / base^k, with k as small as it can be -- the
	noughts that end the fraction dropped.
*/

struct Exact
{
	Int		n;
	long	base = 10;
	long	k = 0;
};

long lzs_read( CLZNumber* p, Exact& e )
{
	if ( lzs_unusable( p ) )
		return kFailed;

	long	l_base = p->m_lBase;
	long	l_length = p->m_lDigitsLength;
	long	l_radix = std::min( p->m_lRadix, l_length );
	long	l_low = 0;

	// Noughts that end the fraction count for nothing...
	while ( (l_low < l_radix) && (p->m_lpDigits[ l_low ] == 0) )
		l_low++;

	uint32_t	u_power = 0;
	long		l_chunk = lzs_chunk( l_base, &u_power );
	Limbs		n;
	long		i = l_length - 1;

	while ( (i >= l_low) && (p->m_lpDigits[ i ] == 0) )
		i--;

	while ( i >= l_low )
	{
		long		l_take = std::min( l_chunk, i - l_low + 1 );
		uint64_t	u_chunk = 0;
		uint64_t	u_scale = 1;

		for ( long t = 0; t < l_take; t++, i-- )
		{
			u_chunk = u_chunk * static_cast<uint64_t>( l_base ) + static_cast<uint64_t>( p->m_lpDigits[ i ] );
			u_scale *= static_cast<uint64_t>( l_base );
		}

		n = lzs_mul_small( n, static_cast<uint32_t>( u_scale ), static_cast<uint32_t>( u_chunk ) );
	}

	e.n = lzs_int( n, p->m_lSign == kNegative );
	e.base = l_base;
	e.k = e.n.m.empty() ? 0 : (l_radix - l_low);
	return kNoError;
}

Limbs lzs_denominator( const Exact& e )
{
	return lzs_pow( static_cast<uint32_t>( e.base ), e.k );
}

/*
	**Numbers over one denominator**: the least common multiple of theirs,
	and each numerator brought over it. Numbers in one base -- nearly every
	list -- need only the highest power.
*/

void lzs_common( const std::vector<Exact>& values, std::vector<Int>& numerators, Limbs& scale )
{
	bool	b_one_base = true;
	long	l_most = 0;

	for ( const Exact& e : values )
	{
		b_one_base = b_one_base && (e.base == values[ 0 ].base);
		l_most = std::max( l_most, e.k );
	}

	numerators.clear();
	numerators.reserve( values.size() );

	if ( b_one_base )
	{
		uint32_t	u_base = static_cast<uint32_t>( values.empty() ? 10 : values[ 0 ].base );

		scale = lzs_pow( u_base, l_most );

		for ( const Exact& e : values )
			numerators.push_back( (e.k == l_most) ? e.n : lzs_imul( e.n, lzs_pow( u_base, l_most - e.k ) ) );

		return;
	}

	scale = Limbs( 1, 1 );

	for ( const Exact& e : values )
	{
		Limbs	d = lzs_denominator( e );
		Limbs	g = lzs_gcd( scale, d );

		scale = lzs_mul( lzs_div( scale, g ), d );
	}

	for ( const Exact& e : values )
		numerators.push_back( lzs_imul( e.n, lzs_div( scale, lzs_denominator( e ) ) ) );
}

long lzs_read_list( CLZNumber** values, long count, std::vector<Int>& numerators, Limbs& scale )
{
	// No values may come as no list...
	if ( (count < 0) || ((values == nullptr) && (count > 0)) )
		return kFailed;

	std::vector<Exact>	exacts( static_cast<size_t>( count ) );

	for ( long i = 0; i < count; i++ )
	{
		if ( lzs_read( values[ i ], exacts[ static_cast<size_t>( i ) ] ) != kNoError )
			return kFailed;
	}

	lzs_common( exacts, numerators, scale );
	return kNoError;
}


/////////////////////////////////////////////////////////////////
//  Answers out
/////////////////////////////////////////////////////////////////

/*
	**Where an answer lies against the places**: F the whole part of
	|answer| b^R, and the rest against a half -- nought, below, exactly a
	half, above.
*/

enum Tail
{
	T_none,
	T_below,
	T_half,
	T_above
};

struct Placed
{
	Limbs	F;
	Tail	tail = T_none;
	bool	neg = false;
};

// The places an answer is rounded to: the units for a target rounding there,
//	else the working precision...
long lzs_places_for( CLZNumber* targetNumber )
{
	return (targetNumber->m_rdDigit == RD_digit_zero) ? 0 : glWorkingPrecision;
}

// |p| / q placed at R places of lBase...
Placed lzs_place_fraction( const Int& p, const Limbs& q, long lBase, long R )
{
	Placed	r;
	Limbs	rem;

	lzs_divmod( lzs_mul( p.m, lzs_pow( static_cast<uint32_t>( lBase ), R ) ), q, r.F, rem );

	if ( rem.empty() )
		r.tail = T_none;
	else
	{
		int	c = lzs_cmp( lzs_shl( rem, 1 ), q );

		r.tail = (c < 0) ? T_below : ((c == 0) ? T_half : T_above);
	}

	r.neg = p.neg;
	return r;
}

// sqrt( p / q ) placed at R places of lBase, p and q not negative...
Placed lzs_place_root( const Limbs& p, const Limbs& q, bool bNegative, long lBase, long R )
{
	Placed	r;
	Limbs	m = lzs_mul( p, lzs_pow( static_cast<uint32_t>( lBase ), 2 * R ) );

	r.F = lzs_isqrt( lzs_div( m, q ) );

	// F^2 q against m: exact when equal...
	Limbs	low = lzs_mul( lzs_mul( r.F, r.F ), q );

	if ( lzs_cmp( low, m ) == 0 )
		r.tail = T_none;
	else
	{
		// 4 m against q (2F + 1)^2: the half...
		Limbs	odd = lzs_add( lzs_shl( r.F, 1 ), Limbs( 1, 1 ) );
		int		c = lzs_cmp( lzs_shl( m, 2 ), lzs_mul( lzs_mul( odd, odd ), q ) );

		r.tail = (c < 0) ? T_below : ((c == 0) ? T_half : T_above);
	}

	r.neg = bNegative && !(r.F.empty() && (r.tail == T_none));
	return r;
}

// Digits of v in lBase, most significant first, at least lAtLeast of them...
std::string lzs_digits( Limbs v, long lBase, long lAtLeast )
{
	uint32_t	u_power = 0;
	long		l_chunk = lzs_chunk( lBase, &u_power );
	std::string	s_reversed;

	auto	digit_char = [lBase]( long d ) -> char
	{
		if ( d <= 9 )
			return static_cast<char>( '0' + d );

		if ( lBase == 12 )
			return (d == 10) ? 'D' : 'E';

		return static_cast<char>( 'A' + (d - 10) );
	};

	while ( !v.empty() )
	{
		uint32_t	u_rem = lzs_div_small( v, u_power );

		for ( long t = 0; t < l_chunk; t++ )
		{
			s_reversed.push_back( digit_char( static_cast<long>( u_rem % static_cast<uint32_t>( lBase ) ) ) );
			u_rem /= static_cast<uint32_t>( lBase );
		}
	}

	while ( (s_reversed.size() > 1) && (s_reversed.back() == '0') )
		s_reversed.pop_back();

	while ( static_cast<long>( s_reversed.size() ) < lAtLeast )
		s_reversed.push_back( '0' );

	return std::string( s_reversed.rbegin(), s_reversed.rend() );
}

long lzs_check_target( CLZNumber* targetNumber )
{
	if ( targetNumber == nullptr )
		return kFailed;

	if ( targetNumber->IsConstant() )
		return kTargetIsConstant;

	return kNoError;
}

// No answer: the target nought and flagged, as the engine leaves one...
long lzs_refuse( CLZNumber* targetNumber, long lCode )
{
	if ( (targetNumber != nullptr) && !targetNumber->IsConstant() )
	{
		targetNumber->Assign( "0" );
		targetNumber->SetFlag( (lCode == kTooLarge) ? kfInfinity : kfQNaN );
	}

	return lCode;
}

/*
	**The answer written**: the whole part, and a tail that lies where the
	answer's does -- a nought then a one, below a half; the half itself,
	which in an odd base is its middle digit repeated, written four times
	for RoundMiddleRepeating to take for all; the digit past the half then
	a one, above -- rounded in the target's own mode. One with no tail is
	exact, and written short.
*/

long lzs_write( const Placed& placed, long lBase, long R, CLZNumber* targetNumber )
{
	long			l_places = glWorkingPrecision;
	RoundingMode	rm_mode = targetNumber->m_rmMode;
	RoundingDigit	rd_digit = targetNumber->m_rdDigit;
	std::string		s_digits = lzs_digits( placed.F, lBase, R + 1 );

	if ( static_cast<long>( s_digits.size() ) - R > lzu_answer_limit() )
		return lzs_refuse( targetNumber, kTooLarge );

	long	l_fraction = R;
	bool	b_middle = false;

	switch ( placed.tail )
	{
	case T_none:
		break;

	case T_below:
		s_digits += "01";
		l_fraction += 2;
		break;

	case T_half:
		if ( (lBase % 2) == 0 )
		{
			s_digits += lzs_digits( lzs_limbs( static_cast<uint64_t>( lBase / 2 ) ), lBase, 1 );
			l_fraction += 1;
		}
		else
		{
			std::string	s_middle = lzs_digits( lzs_limbs( static_cast<uint64_t>( lBase / 2 ) ), lBase, 1 );

			for ( int t = 0; t < 4; t++ )
				s_digits += s_middle;

			l_fraction += 4;
			b_middle = true;
		}
		break;

	case T_above:
		s_digits += lzs_digits( lzs_limbs( static_cast<uint64_t>( (lBase + 1) / 2 ) ), lBase, 1 );
		s_digits += "1";
		l_fraction += 2;
		break;
	}

	std::string	s_text;

	if ( placed.neg )
		s_text.push_back( '-' );

	long	l_whole = static_cast<long>( s_digits.size() ) - l_fraction;

	s_text += s_digits.substr( 0, static_cast<size_t>( l_whole ) );

	if ( l_fraction > 0 )
	{
		s_text.push_back( '.' );
		s_text += s_digits.substr( static_cast<size_t>( l_whole ) );
	}

	CLZNumber	now;

	now.SetBase( lBase, false );
	now.Assign( s_text.c_str() );

	targetNumber->Assign( &now );
	targetNumber->m_rmMode = rm_mode;
	targetNumber->m_rdDigit = rd_digit;
	targetNumber->SetPrecision( l_places );

	if ( (placed.tail == T_none) && (rd_digit != RD_digit_zero) )
		targetNumber->TrimTrailing();
	else
	{
		if ( b_middle )
			targetNumber->RoundMiddleRepeating();
		else
			targetNumber->Round();

		if ( targetNumber->m_lRadix < l_places )
			targetNumber->PadRight( l_places - targetNumber->m_lRadix );
	}

	targetNumber->CheckForZero();
	return kNoError;
}

long lzs_answer_fraction( const Int& p, const Limbs& q, long lBase, CLZNumber* targetNumber )
{
	long	R = lzs_places_for( targetNumber );

	return lzs_write( lzs_place_fraction( p, q, lBase, R ), lBase, R, targetNumber );
}

long lzs_answer_root( const Limbs& p, const Limbs& q, bool bNegative, long lBase, CLZNumber* targetNumber )
{
	long	R = lzs_places_for( targetNumber );

	return lzs_write( lzs_place_root( p, q, bNegative, lBase, R ), lBase, R, targetNumber );
}

Int lzs_small( long v )
{
	return lzs_int( lzs_limbs( static_cast<uint64_t>( std::labs( v ) ) ), v < 0 );
}


/////////////////////////////////////////////////////////////////
//  Statistics
/////////////////////////////////////////////////////////////////

/*
	**The sums of a list of points**, over their denominators: x = X / s,
	y = Y / t, and n, the sums of X, Y, X^2, Y^2 and XY, and from them the
	two spreads n Sxx - Sx^2, n Syy - Sy^2 and the cross term
	n Sxy - Sx Sy, all whole.
*/

struct Sums
{
	long	n = 0;
	long	base = 10;
	Limbs	s, t;
	Int		sx, sy, sxx, syy, sxy;
	Int		dxx, dyy, nxy;
};

long lzs_sums( CLZNumber** y, CLZNumber** x, long count, Sums& sums )
{
	std::vector<Int>	X, Y;

	if ( count < 0 )
		return kFailed;

	if ( lzs_read_list( x, count, X, sums.s ) != kNoError )
		return kFailed;

	if ( (y != nullptr) && (lzs_read_list( y, count, Y, sums.t ) != kNoError) )
		return kFailed;

	sums.n = count;
	sums.base = (count > 0) ? x[ 0 ]->m_lBase : 10;

	for ( long i = 0; i < count; i++ )
	{
		const Int&	xi = X[ static_cast<size_t>( i ) ];

		sums.sx = lzs_iadd( sums.sx, xi );
		sums.sxx = lzs_iadd( sums.sxx, lzs_imul( xi, xi ) );

		if ( y != nullptr )
		{
			const Int&	yi = Y[ static_cast<size_t>( i ) ];

			sums.sy = lzs_iadd( sums.sy, yi );
			sums.syy = lzs_iadd( sums.syy, lzs_imul( yi, yi ) );
			sums.sxy = lzs_iadd( sums.sxy, lzs_imul( xi, yi ) );
		}
	}

	Int	n = lzs_small( count );

	sums.dxx = lzs_isub( lzs_imul( n, sums.sxx ), lzs_imul( sums.sx, sums.sx ) );

	if ( y != nullptr )
	{
		sums.dyy = lzs_isub( lzs_imul( n, sums.syy ), lzs_imul( sums.sy, sums.sy ) );
		sums.nxy = lzs_isub( lzs_imul( n, sums.sxy ), lzs_imul( sums.sx, sums.sy ) );
	}

	return kNoError;
}

// The answer's base: the first operand's, a list's first value's...
long lzs_list_base( CLZNumber** values, long count )
{
	return ((values != nullptr) && (count > 0) && (values[ 0 ] != nullptr)) ? values[ 0 ]->m_lBase : 10;
}

// The divisor a variance's spread takes besides the scale: n (n - 1) or n^2...
Limbs lzs_spread_divisor( long n, bool bSample )
{
	Limbs	ln = lzs_limbs( static_cast<uint64_t>( n ) );

	return lzs_mul( ln, lzs_limbs( static_cast<uint64_t>( bSample ? (n - 1) : n ) ) );
}

long lzs_spread_check( long count, bool bSample )
{
	if ( (count < 1) || (bSample && (count < 2)) )
		return kUndefinedResult;

	return kNoError;
}

}	// namespace


long lzs_mean( CLZNumber** x, long count, CLZNumber* targetNumber )
{
	long	l_check = lzs_check_target( targetNumber );
	Sums	sums;

	if ( l_check != kNoError )
		return lzs_refuse( targetNumber, l_check );

	if ( lzs_sums( nullptr, x, count, sums ) != kNoError )
		return lzs_refuse( targetNumber, kFailed );

	if ( count < 1 )
		return lzs_refuse( targetNumber, kUndefinedResult );

	return lzs_answer_fraction( sums.sx, lzs_mul( sums.s, lzs_limbs( static_cast<uint64_t>( count ) ) ),
								sums.base, targetNumber );
}

long lzs_weighted_mean( CLZNumber** x, CLZNumber** weights, long count, CLZNumber* targetNumber )
{
	long				l_check = lzs_check_target( targetNumber );
	std::vector<Int>	X, W;
	Limbs				s, u;

	if ( l_check != kNoError )
		return lzs_refuse( targetNumber, l_check );

	if ( (count < 0) || (lzs_read_list( x, count, X, s ) != kNoError)
		 || (lzs_read_list( weights, count, W, u ) != kNoError) )
		return lzs_refuse( targetNumber, kFailed );

	// sum w x / sum w = sum W X / (s sum W)...
	Int	swx, sw;

	for ( long i = 0; i < count; i++ )
	{
		swx = lzs_iadd( swx, lzs_imul( W[ static_cast<size_t>( i ) ], X[ static_cast<size_t>( i ) ] ) );
		sw = lzs_iadd( sw, W[ static_cast<size_t>( i ) ] );
	}

	if ( lzs_zero( sw ) )
		return lzs_refuse( targetNumber, kUndefinedResult );

	return lzs_answer_fraction( lzs_int( swx.m, swx.neg != sw.neg ), lzs_mul( s, sw.m ),
								lzs_list_base( x, count ), targetNumber );
}

long lzs_variance( CLZNumber** x, long count, bool sample, CLZNumber* targetNumber )
{
	long	l_check = lzs_check_target( targetNumber );
	Sums	sums;

	if ( l_check != kNoError )
		return lzs_refuse( targetNumber, l_check );

	if ( lzs_sums( nullptr, x, count, sums ) != kNoError )
		return lzs_refuse( targetNumber, kFailed );

	if ( (l_check = lzs_spread_check( count, sample )) != kNoError )
		return lzs_refuse( targetNumber, l_check );

	return lzs_answer_fraction( sums.dxx, lzs_mul( lzs_spread_divisor( count, sample ), lzs_mul( sums.s, sums.s ) ),
								sums.base, targetNumber );
}

long lzs_deviation( CLZNumber** x, long count, bool sample, CLZNumber* targetNumber )
{
	long	l_check = lzs_check_target( targetNumber );
	Sums	sums;

	if ( l_check != kNoError )
		return lzs_refuse( targetNumber, l_check );

	if ( lzs_sums( nullptr, x, count, sums ) != kNoError )
		return lzs_refuse( targetNumber, kFailed );

	if ( (l_check = lzs_spread_check( count, sample )) != kNoError )
		return lzs_refuse( targetNumber, l_check );

	return lzs_answer_root( sums.dxx.m, lzs_mul( lzs_spread_divisor( count, sample ), lzs_mul( sums.s, sums.s ) ),
							false, sums.base, targetNumber );
}

long lzs_covariance( CLZNumber** y, CLZNumber** x, long count, bool sample, CLZNumber* targetNumber )
{
	long	l_check = lzs_check_target( targetNumber );
	Sums	sums;

	if ( l_check != kNoError )
		return lzs_refuse( targetNumber, l_check );

	if ( (y == nullptr) || (lzs_sums( y, x, count, sums ) != kNoError) )
		return lzs_refuse( targetNumber, kFailed );

	if ( (l_check = lzs_spread_check( count, sample )) != kNoError )
		return lzs_refuse( targetNumber, l_check );

	return lzs_answer_fraction( sums.nxy, lzs_mul( lzs_spread_divisor( count, sample ), lzs_mul( sums.s, sums.t ) ),
								lzs_list_base( y, count ), targetNumber );
}

/*
	**The line**, with Dxx = n Sxx - Sx^2 and Nxy = n Sxy - Sx Sy over the
	scaled sums:

		slope		Nxy s / (Dxx t)
		intercept	(Sy Dxx - Nxy Sx) / (n Dxx t)
		y-hat		(n Nxy s X0 + s0 (Sy Dxx - Nxy Sx)) / (n Dxx t s0)
		x-hat		(n Dxx t Y0 - t0 (Sy Dxx - Nxy Sx)) / (n t0 Nxy s)

	for x0 = X0 / s0 and y0 = Y0 / t0. The line's answers are in the base
	of y, the first operand.
*/

long lzs_regression( CLZNumber** y, CLZNumber** x, long count, CLZNumber* slopeTarget, CLZNumber* interceptTarget )
{
	long	l_check = lzs_check_target( slopeTarget );
	Sums	sums;

	if ( l_check == kNoError )
		l_check = lzs_check_target( interceptTarget );

	if ( (l_check == kNoError) && (slopeTarget == interceptTarget) )
		l_check = kFailed;

	if ( (l_check == kNoError) && ((y == nullptr) || (lzs_sums( y, x, count, sums ) != kNoError)) )
		l_check = kFailed;

	if ( (l_check == kNoError) && ((count < 1) || lzs_zero( sums.dxx )) )
		l_check = kUndefinedResult;

	if ( l_check != kNoError )
	{
		if ( slopeTarget != interceptTarget )
			lzs_refuse( interceptTarget, l_check );

		return lzs_refuse( slopeTarget, l_check );
	}

	long	l_base = lzs_list_base( y, count );
	Int		slope = lzs_imul( sums.nxy, sums.s );
	Limbs	slopeBelow = lzs_mul( sums.dxx.m, sums.t );
	Int		rest = lzs_isub( lzs_imul( sums.sy, sums.dxx ), lzs_imul( sums.nxy, sums.sx ) );
	Limbs	restBelow = lzs_mul( lzs_mul( lzs_limbs( static_cast<uint64_t>( count ) ), sums.dxx.m ), sums.t );

	// Dxx is never negative, but sign it as the arithmetic says...
	slope.neg = (slope.neg != sums.dxx.neg) && !slope.m.empty();
	rest.neg = (rest.neg != sums.dxx.neg) && !rest.m.empty();

	long	l_result = lzs_answer_fraction( slope, slopeBelow, l_base, slopeTarget );

	if ( l_result == kNoError )
		l_result = lzs_answer_fraction( rest, restBelow, l_base, interceptTarget );
	else
		lzs_refuse( interceptTarget, l_result );

	return l_result;
}

long lzs_estimate_y( CLZNumber** y, CLZNumber** x, long count, CLZNumber* xGiven, CLZNumber* targetNumber )
{
	long	l_check = lzs_check_target( targetNumber );
	Sums	sums;
	Exact	x0;

	if ( l_check != kNoError )
		return lzs_refuse( targetNumber, l_check );

	if ( (y == nullptr) || (lzs_sums( y, x, count, sums ) != kNoError) || (lzs_read( xGiven, x0 ) != kNoError) )
		return lzs_refuse( targetNumber, kFailed );

	if ( (count < 1) || lzs_zero( sums.dxx ) )
		return lzs_refuse( targetNumber, kUndefinedResult );

	Limbs	s0 = lzs_denominator( x0 );
	Int		n = lzs_small( count );
	Int		rest = lzs_isub( lzs_imul( sums.sy, sums.dxx ), lzs_imul( sums.nxy, sums.sx ) );
	Int		above = lzs_iadd( lzs_imul( lzs_imul( lzs_imul( n, sums.nxy ), sums.s ), x0.n ), lzs_imul( rest, s0 ) );
	Limbs	below = lzs_mul( lzs_mul( lzs_mul( n.m, sums.dxx.m ), sums.t ), s0 );

	return lzs_answer_fraction( above, below, lzs_list_base( y, count ), targetNumber );
}

long lzs_estimate_x( CLZNumber** y, CLZNumber** x, long count, CLZNumber* yGiven, CLZNumber* targetNumber )
{
	long	l_check = lzs_check_target( targetNumber );
	Sums	sums;
	Exact	y0;

	if ( l_check != kNoError )
		return lzs_refuse( targetNumber, l_check );

	if ( (y == nullptr) || (lzs_sums( y, x, count, sums ) != kNoError) || (lzs_read( yGiven, y0 ) != kNoError) )
		return lzs_refuse( targetNumber, kFailed );

	if ( (count < 1) || lzs_zero( sums.dxx ) || lzs_zero( sums.nxy ) )
		return lzs_refuse( targetNumber, kUndefinedResult );

	Limbs	t0 = lzs_denominator( y0 );
	Int		n = lzs_small( count );
	Int		rest = lzs_isub( lzs_imul( sums.sy, sums.dxx ), lzs_imul( sums.nxy, sums.sx ) );
	Int		above = lzs_isub( lzs_imul( lzs_imul( lzs_imul( n, sums.dxx ), sums.t ), y0.n ), lzs_imul( rest, t0 ) );

	above.neg = (above.neg != sums.nxy.neg) && !above.m.empty();

	Limbs	below = lzs_mul( lzs_mul( lzs_mul( n.m, t0 ), sums.nxy.m ), sums.s );

	return lzs_answer_fraction( above, below, lzs_list_base( y, count ), targetNumber );
}

long lzs_correlation( CLZNumber** y, CLZNumber** x, long count, CLZNumber* targetNumber )
{
	long	l_check = lzs_check_target( targetNumber );
	Sums	sums;

	if ( l_check != kNoError )
		return lzs_refuse( targetNumber, l_check );

	if ( (y == nullptr) || (lzs_sums( y, x, count, sums ) != kNoError) )
		return lzs_refuse( targetNumber, kFailed );

	if ( (count < 1) || lzs_zero( sums.dxx ) || lzs_zero( sums.dyy ) )
		return lzs_refuse( targetNumber, kUndefinedResult );

	// r = Nxy / sqrt( Dxx Dyy ) = sign sqrt( Nxy^2 / (Dxx Dyy) )...
	return lzs_answer_root( lzs_mul( sums.nxy.m, sums.nxy.m ), lzs_mul( sums.dxx.m, sums.dyy.m ),
							sums.nxy.neg, lzs_list_base( y, count ), targetNumber );
}


/////////////////////////////////////////////////////////////////
//  Matrices
/////////////////////////////////////////////////////////////////

namespace
{

// A Gaussian integer: a complex number with whole parts...
struct Gauss
{
	Int	re;
	Int	im;
};

bool lzs_zero( const Gauss& a )
{
	return a.re.m.empty() && a.im.m.empty();
}

Int lzs_ring_mul( const Int& a, const Int& b )		{ return lzs_imul( a, b ); }
Int lzs_ring_sub( const Int& a, const Int& b )		{ return lzs_isub( a, b ); }
Int lzs_ring_div( const Int& a, const Int& b )		{ return lzs_idiv_exact( a, b ); }

Gauss lzs_ring_mul( const Gauss& a, const Gauss& b )
{
	Gauss	r;

	r.re = lzs_isub( lzs_imul( a.re, b.re ), lzs_imul( a.im, b.im ) );
	r.im = lzs_iadd( lzs_imul( a.re, b.im ), lzs_imul( a.im, b.re ) );
	return r;
}

Gauss lzs_ring_sub( const Gauss& a, const Gauss& b )
{
	Gauss	r;

	r.re = lzs_isub( a.re, b.re );
	r.im = lzs_isub( a.im, b.im );
	return r;
}

Gauss lzs_conjugate( const Gauss& a )
{
	Gauss	r = a;

	r.im = lzs_neg( a.im );
	return r;
}

// |a|^2, whole...
Limbs lzs_norm( const Gauss& a )
{
	return lzs_add( lzs_mul( a.re.m, a.re.m ), lzs_mul( a.im.m, a.im.m ) );
}

// a / b where b divides a: a conj(b) / |b|^2, both parts whole...
Gauss lzs_ring_div( const Gauss& a, const Gauss& b )
{
	Gauss	p = lzs_ring_mul( a, lzs_conjugate( b ) );
	Int		n = lzs_int( lzs_norm( b ) );

	p.re = lzs_idiv_exact( p.re, n );
	p.im = lzs_idiv_exact( p.im, n );
	return p;
}

template <class T>
using Grid = std::vector<std::vector<T>>;

/*
	**The determinant by Bareiss's elimination**: every division exact, so
	the last pivot is the determinant of the matrix with its rows as
	swapped; *pSwaps counts the swaps.
*/

template <class T>
T lzs_bareiss( Grid<T> M, long n, long* pSwaps )
{
	T		prev;
	bool	b_first = true;

	*pSwaps = 0;

	for ( long k = 0; k + 1 < n; k++ )
	{
		size_t	kk = static_cast<size_t>( k );

		if ( lzs_zero( M[ kk ][ kk ] ) )
		{
			long	r = k + 1;

			while ( (r < n) && lzs_zero( M[ static_cast<size_t>( r ) ][ kk ] ) )
				r++;

			if ( r == n )
				return T();

			std::swap( M[ kk ], M[ static_cast<size_t>( r ) ] );
			(*pSwaps)++;
		}

		for ( size_t i = kk + 1; i < static_cast<size_t>( n ); i++ )
		{
			for ( size_t j = kk + 1; j < static_cast<size_t>( n ); j++ )
			{
				T	v = lzs_ring_sub( lzs_ring_mul( M[ i ][ j ], M[ kk ][ kk ] ), lzs_ring_mul( M[ i ][ kk ], M[ kk ][ j ] ) );

				M[ i ][ j ] = b_first ? v : lzs_ring_div( v, prev );
			}
		}

		prev = M[ kk ][ kk ];
		b_first = false;
	}

	return M[ static_cast<size_t>( n - 1 ) ][ static_cast<size_t>( n - 1 ) ];
}

/*
	**Fraction-free Gauss-Jordan** on [A | B], A n x n: at each pivot every
	other row is replaced by (pivot row_i - a_ik row_k) / previous pivot,
	which divides exactly. At the end the left block is d I and the right
	d A^-1 B, d the last pivot; swapping rows of [A | B] leaves A^-1 B as it
	is. False for a singular A.
*/

template <class T>
bool lzs_jordan( Grid<T>& M, long n, long columns, T* pD )
{
	T		prev;
	bool	b_first = true;

	for ( long k = 0; k < n; k++ )
	{
		size_t	kk = static_cast<size_t>( k );

		if ( lzs_zero( M[ kk ][ kk ] ) )
		{
			long	r = k + 1;

			while ( (r < n) && lzs_zero( M[ static_cast<size_t>( r ) ][ kk ] ) )
				r++;

			if ( r == n )
				return false;

			std::swap( M[ kk ], M[ static_cast<size_t>( r ) ] );
		}

		const T	pivot = M[ kk ][ kk ];

		for ( size_t i = 0; i < static_cast<size_t>( n ); i++ )
		{
			if ( i == kk )
				continue;

			T	factor = M[ i ][ kk ];

			for ( size_t j = kk + 1; j < static_cast<size_t>( columns ); j++ )
			{
				T	v = lzs_ring_sub( lzs_ring_mul( pivot, M[ i ][ j ] ), lzs_ring_mul( factor, M[ kk ][ j ] ) );

				M[ i ][ j ] = b_first ? v : lzs_ring_div( v, prev );
			}

			M[ i ][ kk ] = T();

			// A row finished earlier: its pivot, prev, becomes this one...
			if ( i < kk )
				M[ i ][ i ] = pivot;
		}

		prev = pivot;
		b_first = false;
	}

	*pD = prev;
	return true;
}

/////////////////////////////////////////////////////////////////
//  Reading and writing matrices

bool lzs_shape_ok( long rows, long columns )
{
	return (rows >= 1) && (rows <= kMaxMatrixSize) && (columns >= 1) && (columns <= kMaxMatrixSize);
}

template <class M>
bool lzs_matrix_ok( const M* a )
{
	if ( (a == nullptr) || !lzs_shape_ok( a->rows, a->columns ) || (a->elements == nullptr) )
		return false;

	for ( long i = 0; i < a->rows * a->columns; i++ )
	{
		if ( a->elements[ i ] == nullptr )
			return false;
	}

	return true;
}

// A target's numbers: one an element, two for a complex one...
std::vector<CLZNumber*> lzs_target_numbers( LZMatrix* t )
{
	return std::vector<CLZNumber*>( t->elements, t->elements + t->rows * t->columns );
}

std::vector<CLZNumber*> lzs_target_numbers( LZCMatrix* t )
{
	std::vector<CLZNumber*>	r;

	for ( long i = 0; i < t->rows * t->columns; i++ )
	{
		r.push_back( &t->elements[ i ]->m_real );
		r.push_back( &t->elements[ i ]->m_imag );
	}

	return r;
}

template <class M>
long lzs_check_matrix_target( M* t, long rows, long columns )
{
	if ( !lzs_matrix_ok( t ) || (t->rows != rows) || (t->columns != columns) )
		return kFailed;

	for ( CLZNumber* p : lzs_target_numbers( t ) )
	{
		if ( p->IsConstant() )
			return kTargetIsConstant;
	}

	return kNoError;
}

template <class M>
long lzs_refuse_matrix( M* t, long lCode )
{
	if ( lzs_matrix_ok( t ) )
	{
		for ( CLZNumber* p : lzs_target_numbers( t ) )
			lzs_refuse( p, lCode );
	}

	return lCode;
}

/*
	**A matrix exactly**: its elements -- both parts of each, for a complex
	matrix -- over one denominator, the scale, and the base of its first.
*/

long lzs_read_matrix( LZMatrix* a, Grid<Int>& N, Limbs& scale, long* pBase )
{
	if ( !lzs_matrix_ok( a ) )
		return kFailed;

	std::vector<Exact>	exacts( static_cast<size_t>( a->rows * a->columns ) );
	std::vector<Int>	numerators;

	for ( size_t i = 0; i < exacts.size(); i++ )
	{
		if ( lzs_read( a->elements[ i ], exacts[ i ] ) != kNoError )
			return kFailed;
	}

	lzs_common( exacts, numerators, scale );
	N.assign( static_cast<size_t>( a->rows ), std::vector<Int>( static_cast<size_t>( a->columns ) ) );

	for ( size_t i = 0; i < numerators.size(); i++ )
		N[ i / static_cast<size_t>( a->columns ) ][ i % static_cast<size_t>( a->columns ) ] = numerators[ i ];

	if ( pBase != nullptr )
		*pBase = a->elements[ 0 ]->m_lBase;

	return kNoError;
}

long lzs_read_matrix( LZCMatrix* a, Grid<Gauss>& N, Limbs& scale, long* pBase )
{
	if ( !lzs_matrix_ok( a ) )
		return kFailed;

	size_t				l_count = static_cast<size_t>( a->rows * a->columns );
	std::vector<Exact>	exacts( 2 * l_count );
	std::vector<Int>	numerators;

	for ( size_t i = 0; i < l_count; i++ )
	{
		if ( (lzs_read( &a->elements[ i ]->m_real, exacts[ 2 * i ] ) != kNoError)
			 || (lzs_read( &a->elements[ i ]->m_imag, exacts[ 2 * i + 1 ] ) != kNoError) )
			return kFailed;
	}

	lzs_common( exacts, numerators, scale );
	N.assign( static_cast<size_t>( a->rows ), std::vector<Gauss>( static_cast<size_t>( a->columns ) ) );

	for ( size_t i = 0; i < l_count; i++ )
	{
		Gauss&	g = N[ i / static_cast<size_t>( a->columns ) ][ i % static_cast<size_t>( a->columns ) ];

		g.re = numerators[ 2 * i ];
		g.im = numerators[ 2 * i + 1 ];
	}

	if ( pBase != nullptr )
		*pBase = a->elements[ 0 ]->m_real.m_lBase;

	return kNoError;
}

// Answers placed first and written after, so a target may be an operand...
struct Pending
{
	Int		p;
	Limbs	q;
};

long lzs_write_all( const std::vector<Pending>& answers, const std::vector<CLZNumber*>& targets, long lBase )
{
	std::vector<Placed>	placed;
	std::vector<long>	places;

	for ( size_t i = 0; i < answers.size(); i++ )
	{
		long	R = lzs_places_for( targets[ i ] );

		places.push_back( R );
		placed.push_back( lzs_place_fraction( answers[ i ].p, answers[ i ].q, lBase, R ) );
	}

	for ( size_t i = 0; i < answers.size(); i++ )
	{
		long	l_result = lzs_write( placed[ i ], lBase, places[ i ], targets[ i ] );

		if ( l_result != kNoError )
		{
			for ( CLZNumber* t : targets )
				lzs_refuse( t, l_result );

			return l_result;
		}
	}

	return kNoError;
}

// A Gaussian over a whole denominator, as two pending parts...
void lzs_push( std::vector<Pending>& answers, const Gauss& g, const Limbs& q )
{
	answers.push_back( Pending{ g.re, q } );
	answers.push_back( Pending{ g.im, q } );
}

void lzs_push( std::vector<Pending>& answers, const Int& p, const Limbs& q )
{
	answers.push_back( Pending{ p, q } );
}

// x / d for a Gaussian d: x conj(d) over |d|^2; for a whole d, its sign
//	moved up...
void lzs_over( const Gauss& x, const Gauss& d, const Limbs& times, const Limbs& below,
			   std::vector<Pending>& answers )
{
	Gauss	p = lzs_ring_mul( x, lzs_conjugate( d ) );

	p.re = lzs_imul( p.re, times );
	p.im = lzs_imul( p.im, times );
	lzs_push( answers, p, lzs_mul( lzs_norm( d ), below ) );
}

void lzs_over( const Int& x, const Int& d, const Limbs& times, const Limbs& below, std::vector<Pending>& answers )
{
	Int	p = lzs_imul( x, times );

	p.neg = (p.neg != d.neg) && !p.m.empty();
	lzs_push( answers, p, lzs_mul( d.m, below ) );
}

// The whole number one, as an element...
void lzs_one( Int& v )		{ v = lzs_small( 1 ); }
void lzs_one( Gauss& v )	{ v = Gauss(); v.re = lzs_small( 1 ); }

/////////////////////////////////////////////////////////////////
//  The operations, for either kind

template <class M, class T>
long lzs_m_inverse( M* a, M* target )
{
	Grid<T>	N;
	Limbs	S;
	long	l_base = 10;
	long	l_check = kNoError;

	if ( lzs_read_matrix( a, N, S, &l_base ) != kNoError )
		l_check = kFailed;
	else if ( a->rows != a->columns )
		l_check = kFailed;

	if ( l_check == kNoError )
		l_check = lzs_check_matrix_target( target, a->rows, a->columns );

	if ( l_check != kNoError )
		return lzs_refuse_matrix( target, l_check );

	long	n = a->rows;

	for ( long i = 0; i < n; i++ )
	{
		N[ static_cast<size_t>( i ) ].resize( static_cast<size_t>( 2 * n ) );
		lzs_one( N[ static_cast<size_t>( i ) ][ static_cast<size_t>( n + i ) ] );
	}

	T	d;

	if ( !lzs_jordan( N, n, 2 * n, &d ) )
		return lzs_refuse_matrix( target, kDivideByZero );

	// A = N / S, so A^-1 = S N^-1 = S R / d...
	std::vector<Pending>	answers;

	for ( long i = 0; i < n; i++ )
		for ( long j = 0; j < n; j++ )
			lzs_over( N[ static_cast<size_t>( i ) ][ static_cast<size_t>( n + j ) ], d, S, Limbs( 1, 1 ), answers );

	return lzs_write_all( answers, lzs_target_numbers( target ), l_base );
}

template <class M, class T>
long lzs_m_solve( M* a, M* b, M* target )
{
	Grid<T>	NA, NB;
	Limbs	SA, SB;
	long	l_base = 10;
	long	l_check = kNoError;

	if ( (lzs_read_matrix( a, NA, SA, &l_base ) != kNoError) || (lzs_read_matrix( b, NB, SB, nullptr ) != kNoError) )
		l_check = kFailed;
	else if ( (a->rows != a->columns) || (b->rows != a->rows) )
		l_check = kFailed;

	if ( l_check == kNoError )
		l_check = lzs_check_matrix_target( target, b->rows, b->columns );

	if ( l_check != kNoError )
		return lzs_refuse_matrix( target, l_check );

	long	n = a->rows;
	long	m = b->columns;

	for ( long i = 0; i < n; i++ )
		NA[ static_cast<size_t>( i ) ].insert( NA[ static_cast<size_t>( i ) ].end(),
											   NB[ static_cast<size_t>( i ) ].begin(), NB[ static_cast<size_t>( i ) ].end() );

	T	d;

	if ( !lzs_jordan( NA, n, n + m, &d ) )
		return lzs_refuse_matrix( target, kDivideByZero );

	// X = A^-1 B = SA N^-1 NB / SB = SA R / (d SB)...
	std::vector<Pending>	answers;

	for ( long i = 0; i < n; i++ )
		for ( long j = 0; j < m; j++ )
			lzs_over( NA[ static_cast<size_t>( i ) ][ static_cast<size_t>( n + j ) ], d, SA, SB, answers );

	return lzs_write_all( answers, lzs_target_numbers( target ), l_base );
}

template <class M, class T>
long lzs_m_transpose( M* a, M* target, bool bConjugate )
{
	Grid<T>	N;
	Limbs	S;
	long	l_base = 10;
	long	l_check = (lzs_read_matrix( a, N, S, &l_base ) != kNoError) ? kFailed : kNoError;

	if ( l_check == kNoError )
		l_check = lzs_check_matrix_target( target, a->columns, a->rows );

	if ( l_check != kNoError )
		return lzs_refuse_matrix( target, l_check );

	std::vector<Pending>	answers;

	(void) bConjugate;		// read only in the complex form's branch

	for ( long j = 0; j < a->columns; j++ )
	{
		for ( long i = 0; i < a->rows; i++ )
		{
			T	v = N[ static_cast<size_t>( i ) ][ static_cast<size_t>( j ) ];

			if constexpr ( std::is_same<T, Gauss>::value )
			{
				if ( bConjugate )
					v = lzs_conjugate( v );
			}

			lzs_push( answers, v, S );
		}
	}

	return lzs_write_all( answers, lzs_target_numbers( target ), l_base );
}

// A + B or A - B over one denominator...
template <class M, class T>
long lzs_m_add( M* a, M* b, M* target, bool bSubtract )
{
	Grid<T>	NA, NB;
	Limbs	SA, SB;
	long	l_base = 10;
	long	l_check = kNoError;

	if ( (lzs_read_matrix( a, NA, SA, &l_base ) != kNoError) || (lzs_read_matrix( b, NB, SB, nullptr ) != kNoError) )
		l_check = kFailed;
	else if ( (a->rows != b->rows) || (a->columns != b->columns) )
		l_check = kFailed;

	if ( l_check == kNoError )
		l_check = lzs_check_matrix_target( target, a->rows, a->columns );

	if ( l_check != kNoError )
		return lzs_refuse_matrix( target, l_check );

	// Over SA SB / g, the least common multiple...
	Limbs	g = lzs_gcd( SA, SB );
	Limbs	toA = lzs_div( SB, g ), toB = lzs_div( SA, g );
	Limbs	S = lzs_mul( SA, toA );

	std::vector<Pending>	answers;

	for ( long i = 0; i < a->rows; i++ )
	{
		for ( long j = 0; j < a->columns; j++ )
		{
			const T&	x = NA[ static_cast<size_t>( i ) ][ static_cast<size_t>( j ) ];
			const T&	y = NB[ static_cast<size_t>( i ) ][ static_cast<size_t>( j ) ];
			T			v;

			if constexpr ( std::is_same<T, Gauss>::value )
			{
				Gauss	xs, ys;

				xs.re = lzs_imul( x.re, toA );	xs.im = lzs_imul( x.im, toA );
				ys.re = lzs_imul( y.re, toB );	ys.im = lzs_imul( y.im, toB );

				if ( !bSubtract )
				{
					ys.re = lzs_neg( ys.re );
					ys.im = lzs_neg( ys.im );
				}

				v = lzs_ring_sub( xs, ys );
			}
			else
			{
				Int	xs = lzs_imul( x, toA ), ys = lzs_imul( y, toB );

				v = bSubtract ? lzs_isub( xs, ys ) : lzs_iadd( xs, ys );
			}

			lzs_push( answers, v, S );
		}
	}

	return lzs_write_all( answers, lzs_target_numbers( target ), l_base );
}

template <class M, class T>
long lzs_m_multiply( M* a, M* b, M* target )
{
	Grid<T>	NA, NB;
	Limbs	SA, SB;
	long	l_base = 10;
	long	l_check = kNoError;

	if ( (lzs_read_matrix( a, NA, SA, &l_base ) != kNoError) || (lzs_read_matrix( b, NB, SB, nullptr ) != kNoError) )
		l_check = kFailed;
	else if ( a->columns != b->rows )
		l_check = kFailed;

	if ( l_check == kNoError )
		l_check = lzs_check_matrix_target( target, a->rows, b->columns );

	if ( l_check != kNoError )
		return lzs_refuse_matrix( target, l_check );

	Limbs					S = lzs_mul( SA, SB );
	std::vector<Pending>	answers;

	for ( long i = 0; i < a->rows; i++ )
	{
		for ( long j = 0; j < b->columns; j++ )
		{
			T	sum;

			for ( long k = 0; k < a->columns; k++ )
			{
				T	p = lzs_ring_mul( NA[ static_cast<size_t>( i ) ][ static_cast<size_t>( k ) ],
									  NB[ static_cast<size_t>( k ) ][ static_cast<size_t>( j ) ] );
				T	none;

				sum = lzs_ring_sub( sum, lzs_ring_sub( none, p ) );
			}

			lzs_push( answers, sum, S );
		}
	}

	return lzs_write_all( answers, lzs_target_numbers( target ), l_base );
}

// The Frobenius norm: sqrt( sum |N|^2 ) / S...
template <class T>
Limbs lzs_square( const T& v );

template <>
Limbs lzs_square( const Int& v )	{ return lzs_mul( v.m, v.m ); }

template <>
Limbs lzs_square( const Gauss& v )	{ return lzs_norm( v ); }

template <class M, class T>
long lzs_m_frobenius( M* a, CLZNumber* targetNumber )
{
	Grid<T>	N;
	Limbs	S;
	long	l_base = 10;
	long	l_check = lzs_check_target( targetNumber );

	if ( (l_check == kNoError) && (lzs_read_matrix( a, N, S, &l_base ) != kNoError) )
		l_check = kFailed;

	if ( l_check != kNoError )
		return lzs_refuse( targetNumber, l_check );

	Limbs	sum;

	for ( const auto& row : N )
		for ( const T& v : row )
			sum = lzs_add( sum, lzs_square( v ) );

	return lzs_answer_root( sum, lzs_mul( S, S ), false, l_base, targetNumber );
}

}	// namespace


long lzm_determinant( LZMatrix* a, CLZNumber* targetNumber )
{
	Grid<Int>	N;
	Limbs		S;
	long		l_base = 10;
	long		l_check = lzs_check_target( targetNumber );

	if ( (l_check == kNoError) && ((lzs_read_matrix( a, N, S, &l_base ) != kNoError) || (a->rows != a->columns)) )
		l_check = kFailed;

	if ( l_check != kNoError )
		return lzs_refuse( targetNumber, l_check );

	long	l_swaps = 0;
	Int		d = lzs_bareiss( N, a->rows, &l_swaps );

	if ( (l_swaps % 2) != 0 )
		d = lzs_neg( d );

	return lzs_answer_fraction( d, lzs_pow_limbs( S, a->rows ), l_base, targetNumber );
}

long lzm_determinant_complex( LZCMatrix* a, CLZComplex* targetNumber )
{
	Grid<Gauss>	N;
	Limbs		S;
	long		l_base = 10;
	long		l_check = (targetNumber == nullptr) ? kFailed : kNoError;

	if ( l_check == kNoError )
		l_check = lzs_check_target( &targetNumber->m_real );

	if ( l_check == kNoError )
		l_check = lzs_check_target( &targetNumber->m_imag );

	if ( (l_check == kNoError) && ((lzs_read_matrix( a, N, S, &l_base ) != kNoError) || (a->rows != a->columns)) )
		l_check = kFailed;

	if ( l_check != kNoError )
	{
		if ( targetNumber != nullptr )
		{
			lzs_refuse( &targetNumber->m_real, l_check );
			lzs_refuse( &targetNumber->m_imag, l_check );
		}

		return l_check;
	}

	long	l_swaps = 0;
	Gauss	d = lzs_bareiss( N, a->rows, &l_swaps );

	if ( (l_swaps % 2) != 0 )
	{
		d.re = lzs_neg( d.re );
		d.im = lzs_neg( d.im );
	}

	std::vector<Pending>	answers;
	Limbs					below = lzs_pow_limbs( S, a->rows );

	lzs_push( answers, d, below );
	return lzs_write_all( answers, { &targetNumber->m_real, &targetNumber->m_imag }, l_base );
}

long lzm_inverse( LZMatrix* a, LZMatrix* target )					{ return lzs_m_inverse<LZMatrix, Int>( a, target ); }
long lzm_inverse_complex( LZCMatrix* a, LZCMatrix* target )			{ return lzs_m_inverse<LZCMatrix, Gauss>( a, target ); }
long lzm_solve( LZMatrix* a, LZMatrix* b, LZMatrix* target )		{ return lzs_m_solve<LZMatrix, Int>( a, b, target ); }
long lzm_solve_complex( LZCMatrix* a, LZCMatrix* b, LZCMatrix* target )	{ return lzs_m_solve<LZCMatrix, Gauss>( a, b, target ); }
long lzm_transpose( LZMatrix* a, LZMatrix* target )					{ return lzs_m_transpose<LZMatrix, Int>( a, target, false ); }
long lzm_transpose_complex( LZCMatrix* a, LZCMatrix* target )		{ return lzs_m_transpose<LZCMatrix, Gauss>( a, target, false ); }
long lzm_conjugate_transpose( LZCMatrix* a, LZCMatrix* target )		{ return lzs_m_transpose<LZCMatrix, Gauss>( a, target, true ); }
long lzm_add( LZMatrix* a, LZMatrix* b, LZMatrix* target )			{ return lzs_m_add<LZMatrix, Int>( a, b, target, false ); }
long lzm_add_complex( LZCMatrix* a, LZCMatrix* b, LZCMatrix* target )	{ return lzs_m_add<LZCMatrix, Gauss>( a, b, target, false ); }
long lzm_subtract( LZMatrix* a, LZMatrix* b, LZMatrix* target )		{ return lzs_m_add<LZMatrix, Int>( a, b, target, true ); }
long lzm_subtract_complex( LZCMatrix* a, LZCMatrix* b, LZCMatrix* target )	{ return lzs_m_add<LZCMatrix, Gauss>( a, b, target, true ); }
long lzm_multiply( LZMatrix* a, LZMatrix* b, LZMatrix* target )		{ return lzs_m_multiply<LZMatrix, Int>( a, b, target ); }
long lzm_multiply_complex( LZCMatrix* a, LZCMatrix* b, LZCMatrix* target )	{ return lzs_m_multiply<LZCMatrix, Gauss>( a, b, target ); }
long lzm_frobenius_norm( LZMatrix* a, CLZNumber* targetNumber )		{ return lzs_m_frobenius<LZMatrix, Int>( a, targetNumber ); }
long lzm_frobenius_norm_complex( LZCMatrix* a, CLZNumber* targetNumber )	{ return lzs_m_frobenius<LZCMatrix, Gauss>( a, targetNumber ); }

long lzm_scale( LZMatrix* a, CLZNumber* x, LZMatrix* target )
{
	Grid<Int>	N;
	Limbs		S;
	Exact		e;
	long		l_base = 10;
	long		l_check = kNoError;

	if ( (lzs_read_matrix( a, N, S, &l_base ) != kNoError) || (lzs_read( x, e ) != kNoError) )
		l_check = kFailed;

	if ( l_check == kNoError )
		l_check = lzs_check_matrix_target( target, a->rows, a->columns );

	if ( l_check != kNoError )
		return lzs_refuse_matrix( target, l_check );

	Limbs					below = lzs_mul( S, lzs_denominator( e ) );
	std::vector<Pending>	answers;

	for ( const auto& row : N )
		for ( const Int& v : row )
			lzs_push( answers, lzs_imul( v, e.n ), below );

	return lzs_write_all( answers, lzs_target_numbers( target ), l_base );
}

long lzm_scale_complex( LZCMatrix* a, CLZComplex* x, LZCMatrix* target )
{
	Grid<Gauss>			N;
	Limbs				S, sx;
	std::vector<Exact>	parts( 2 );
	std::vector<Int>	numerators;
	long				l_base = 10;
	long				l_check = kNoError;

	if ( (lzs_read_matrix( a, N, S, &l_base ) != kNoError) || (x == nullptr)
		 || (lzs_read( &x->m_real, parts[ 0 ] ) != kNoError) || (lzs_read( &x->m_imag, parts[ 1 ] ) != kNoError) )
		l_check = kFailed;

	if ( l_check == kNoError )
		l_check = lzs_check_matrix_target( target, a->rows, a->columns );

	if ( l_check != kNoError )
		return lzs_refuse_matrix( target, l_check );

	lzs_common( parts, numerators, sx );

	Gauss					gx;
	Limbs					below = lzs_mul( S, sx );
	std::vector<Pending>	answers;

	gx.re = numerators[ 0 ];
	gx.im = numerators[ 1 ];

	for ( const auto& row : N )
		for ( const Gauss& v : row )
			lzs_push( answers, lzs_ring_mul( gx, v ), below );

	return lzs_write_all( answers, lzs_target_numbers( target ), l_base );
}

long lzm_row_norm( LZMatrix* a, CLZNumber* targetNumber )
{
	Grid<Int>	N;
	Limbs		S;
	long		l_base = 10;
	long		l_check = lzs_check_target( targetNumber );

	if ( (l_check == kNoError) && (lzs_read_matrix( a, N, S, &l_base ) != kNoError) )
		l_check = kFailed;

	if ( l_check != kNoError )
		return lzs_refuse( targetNumber, l_check );

	Limbs	most;

	for ( const auto& row : N )
	{
		Limbs	sum;

		for ( const Int& v : row )
			sum = lzs_add( sum, v.m );

		if ( lzs_cmp( sum, most ) > 0 )
			most = sum;
	}

	return lzs_answer_fraction( lzs_int( most ), S, l_base, targetNumber );
}

/*
	**The complex row norm** is a sum of square roots, |aij| = sqrt( re^2 +
	im^2 ): each taken to K bits below and above, the rows summed and the
	greatest of each kept, and K doubled until both ends place alike, or a
	sum of exact roots makes them one.
*/

long lzm_row_norm_complex( LZCMatrix* a, CLZNumber* targetNumber )
{
	Grid<Gauss>	N;
	Limbs		S;
	long		l_base = 10;
	long		l_check = lzs_check_target( targetNumber );

	if ( (l_check == kNoError) && (lzs_read_matrix( a, N, S, &l_base ) != kNoError) )
		l_check = kFailed;

	if ( l_check != kNoError )
		return lzs_refuse( targetNumber, l_check );

	long	R = lzs_places_for( targetNumber );
	long	l_first = static_cast<long>( std::ceil( R * std::log2( static_cast<double>( l_base ) ) ) ) + 64;
	Placed	placed;

	for ( long l_extra = 0; ; l_extra = (l_extra == 0) ? 64 : 2 * l_extra )
	{
		long	K = l_first + l_extra;
		Limbs	lowMost, highMost;

		for ( const auto& row : N )
		{
			Limbs	low, high;

			for ( const Gauss& v : row )
			{
				Limbs	shifted = lzs_shl( lzs_norm( v ), 2 * K );
				Limbs	root = lzs_isqrt( shifted );
				bool	b_exact = (lzs_cmp( lzs_mul( root, root ), shifted ) == 0);

				low = lzs_add( low, root );
				high = lzs_add( high, b_exact ? root : lzs_add( root, Limbs( 1, 1 ) ) );
			}

			if ( lzs_cmp( low, lowMost ) > 0 )
				lowMost = low;

			if ( lzs_cmp( high, highMost ) > 0 )
				highMost = high;
		}

		Limbs	below = lzs_shl( S, K );
		Placed	low = lzs_place_fraction( lzs_int( lowMost ), below, l_base, R );

		placed = low;

		if ( lzs_cmp( lowMost, highMost ) == 0 )
			break;

		Placed	high = lzs_place_fraction( lzs_int( highMost ), below, l_base, R );

		if ( (lzs_cmp( low.F, high.F ) == 0) && (low.tail == high.tail) && ((low.tail == T_below) || (low.tail == T_above)) )
			break;

		if ( l_extra >= 4096 )
			break;
	}

	return lzs_write( placed, l_base, R, targetNumber );
}


/////////////////////////////////////////////////////////////////
//  Probability
/////////////////////////////////////////////////////////////////

/*
	**Binary fixed point**: a whole number over 2^K. Each function below is
	worked at K2 bits, K and a guard -- for the series' size, its terms'
	count, and the factor e^(y/2) that the cancelling e^(-y/2) brings back
	-- so that the answer at K bits is within kFixedError units of its
	last place, with room to spare: the guard is sixty-four bits more than
	the count of operations whose errors add.

	All of them come back to one: c u e^(-y/2) sum( y^n / (2n+1)!! ), the
	series with every term positive that gives erf -- with u = z, y = 2 z^2
	and c = 2 / sqrt(pi) -- and Phi(x) - 1/2 -- with u = x, y = x^2 and
	c = 1 / sqrt(2 pi). Past where the tail is below a quarter of the last
	place, a tail's answer is known without it, and that is what keeps
	the guard -- about 0.72 y bits -- below the answer's own width.
*/

namespace
{

const long	kFixedError = 3;
const double	kPiDouble = 3.14159265358979323846;

long lzs_bits_of( long v )
{
	long	n = 0;

	while ( v > 0 )
	{
		n++;
		v >>= 1;
	}

	return n;
}

// Leibniz's arctangent of 1 / m at G bits, the sum's two signs apart...
Limbs lzs_atan_inverse( uint32_t m, long G )
{
	Limbs		x = lzs_shl( Limbs( 1, 1 ), G );
	Limbs		pos, neg;
	uint32_t	m2 = m * m;

	lzs_div_small( x, m );

	for ( uint32_t j = 0; !x.empty(); j++ )
	{
		Limbs	t = x;

		lzs_div_small( t, 2 * j + 1 );

		if ( (j % 2) == 0 )
			pos = lzs_add( pos, t );
		else
			neg = lzs_add( neg, t );

		lzs_div_small( x, m2 );
	}

	return lzs_sub( pos, neg );
}

// pi 2^K, by Machin's formula...
Limbs lzs_pi( long K )
{
	long	G = K + 32 + lzs_bits_of( K );
	Limbs	a = lzs_mul_small( lzs_atan_inverse( 5, G ), 16 );
	Limbs	b = lzs_mul_small( lzs_atan_inverse( 239, G ), 4 );

	return lzs_shr( lzs_sub( a, b ), G - K );
}

// 2 / sqrt(pi) or 1 / sqrt(2 pi), 2^K...
Limbs lzs_normal_constant( bool bErf, long K )
{
	Limbs	pi = lzs_pi( K + 8 );
	Limbs	root = lzs_isqrt( lzs_shl( bErf ? pi : lzs_shl( pi, 1 ), K + 8 ) );	// sqrt(pi or 2 pi) 2^(K+8)

	return lzs_div( lzs_shl( Limbs( 1, 1 ), 2 * K + 8 + (bErf ? 1 : 0) ), root );
}

// A ratio short enough that each term is cheaper times and over it than
//	times its fixed-point value -- a guess, by limbs...
bool lzs_short_ratio( const Limbs& p, const Limbs& q, long G )
{
	return 8 * static_cast<long>( p.size() + q.size() ) < G / 32;
}

// e^(-w) 2^K, w = Wp / Wq not negative: the Taylor series of v = w / 2^s,
//	v taken to G bits once, then squared s times...
Limbs lzs_exp_negative( const Limbs& Wp, const Limbs& Wq, long K )
{
	long	l_size = lzs_bits( Wp ) - lzs_bits( Wq ) + 1;
	long	s = std::max( 0L, l_size + 8 );
	long	G = K + s + 32 + lzs_bits_of( K );
	bool	b_short = lzs_short_ratio( Wp, Wq, G );
	Limbs	below = lzs_shl( Wq, s );
	Limbs	v = b_short ? Limbs() : lzs_div( lzs_shl( Wp, G ), below );
	Limbs	term = lzs_shl( Limbs( 1, 1 ), G );
	Limbs	pos = term, neg;

	for ( uint32_t n = 1; ; n++ )
	{
		if ( b_short )
			term = lzs_div( lzs_mul( term, Wp ), below );
		else
			term = lzs_shr( lzs_mul( term, v ), G );

		lzs_div_small( term, n );

		if ( term.empty() )
			break;

		if ( (n % 2) == 1 )
			neg = lzs_add( neg, term );
		else
			pos = lzs_add( pos, term );
	}

	Limbs	e = lzs_sub( pos, neg );

	for ( long i = 0; i < s; i++ )
		e = lzs_shr( lzs_mul( e, e ), G );

	return lzs_shr( e, G - K );
}

// sum( y^n / (2n+1)!! ) 2^K, y = Yp / Yq, y taken to K bits and a guard
//	once...
Limbs lzs_odd_series( const Limbs& Yp, const Limbs& Yq, long K )
{
	long	G = K + 32 + lzs_bits_of( K );
	bool	b_short = lzs_short_ratio( Yp, Yq, G );
	Limbs	y = b_short ? Limbs() : lzs_div( lzs_shl( Yp, G ), Yq );
	Limbs	term = lzs_shl( Limbs( 1, 1 ), G );
	Limbs	sum = term;

	for ( uint32_t n = 1; ; n++ )
	{
		if ( b_short )
			term = lzs_div( lzs_mul( term, Yp ), Yq );
		else
			term = lzs_shr( lzs_mul( term, y ), G );

		lzs_div_small( term, 2 * n + 1 );

		if ( term.empty() )
			break;

		sum = lzs_add( sum, term );
	}

	return lzs_shr( sum, G - K );
}

// About log2 of p / q...
double lzs_log2( const Limbs& p, const Limbs& q )
{
	auto	top = []( const Limbs& v ) -> double
	{
		long	b = lzs_bits( v );
		Limbs	t = lzs_shr( v, std::max( 0L, b - 53 ) );
		double	d = 0.0;

		for ( size_t i = t.size(); i > 0; i-- )
			d = d * 4294967296.0 + t[ i - 1 ];

		return std::log2( d ) + static_cast<double>( std::max( 0L, b - 53 ) );
	};

	if ( p.empty() )
		return -HUGE_VAL;

	return top( p ) - top( q );
}

/*
	**The series' value**, c u e^(-y/2) sum, 2^K, within kFixedError: u =
	Up / Uq not negative, y = m u^2 for m one (Phi) or two (erf).
*/

Limbs lzs_core( const Limbs& Up, const Limbs& Uq, uint32_t m, long K )
{
	if ( Up.empty() )
		return Limbs();

	Limbs	Yp = lzs_mul_small( lzs_mul( Up, Up ), m );
	Limbs	Yq = lzs_mul( Uq, Uq );
	double	d_log2y = lzs_log2( Yp, Yq );
	double	d_y = (d_log2y > 60.0) ? 1.0e18 : std::exp2( d_log2y );
	long	l_grow = static_cast<long>( std::ceil( 0.7214 * d_y ) );
	long	l_u = std::max( 0L, static_cast<long>( std::ceil( lzs_log2( Up, Uq ) ) ) ) + 1;
	long	K2 = K + l_grow + l_u + 64 + 2 * lzs_bits_of( K + l_grow );
	Limbs	S = lzs_odd_series( Yp, Yq, K2 );
	Limbs	E = lzs_exp_negative( Yp, lzs_shl( Yq, 1 ), K2 );
	Limbs	V = lzs_shr( lzs_mul( S, E ), K2 );

	V = lzs_div( lzs_mul( V, Up ), Uq );
	V = lzs_shr( lzs_mul( V, lzs_normal_constant( m == 2, K2 ) ), K2 );

	return lzs_shr( V, K2 - K );
}

// phi(u) 2^K = e^(-u^2/2) / sqrt(2 pi), within kFixedError...
Limbs lzs_density( const Limbs& Up, const Limbs& Uq, long K )
{
	long	K2 = K + 64 + lzs_bits_of( K );
	Limbs	E = lzs_exp_negative( lzs_mul( Up, Up ), lzs_shl( lzs_mul( Uq, Uq ), 1 ), K2 );

	return lzs_shr( lzs_mul( E, lzs_normal_constant( false, K2 ) ), 2 * K2 - K );
}

/*
	**An answer in an interval**, A 2^-K within kFixedError: placed when
	both ends place alike and strictly inside a step -- below or above the
	half, never on it.
*/

bool lzs_place_interval( const Int& A, long K, long lBase, long R, Placed* pPlaced )
{
	Int		err = lzs_small( kFixedError );
	Int		lo = lzs_isub( A, err ), hi = lzs_iadd( A, err );
	Limbs	q = lzs_shl( Limbs( 1, 1 ), K );

	if ( (lo.neg != hi.neg) || lzs_zero( lo ) || lzs_zero( hi ) )
		return false;

	Placed	pl = lzs_place_fraction( lo, q, lBase, R );
	Placed	ph = lzs_place_fraction( hi, q, lBase, R );

	if ( (lzs_cmp( pl.F, ph.F ) != 0) || (pl.tail != ph.tail) || ((pl.tail != T_below) && (pl.tail != T_above)) )
		return false;

	*pPlaced = pl;
	return true;
}

long lzs_first_bits( long lBase, long R )
{
	return static_cast<long>( std::ceil( static_cast<double>( R ) * std::log2( static_cast<double>( lBase ) ) ) ) + 64;
}

const long	kGuardCap = 4096;

/*
	**An answer worked by widening**: value( K ) gives A with the answer A
	2^-K within kFixedError, and K grows until it places; at the cap the
	middle of the interval stands.
*/

template <class F>
long lzs_widen( long lBase, CLZNumber* targetNumber, F value )
{
	long	R = lzs_places_for( targetNumber );
	long	l_first = lzs_first_bits( lBase, R );
	Placed	placed;

	for ( long l_extra = 0; ; l_extra = (l_extra == 0) ? 64 : 2 * l_extra )
	{
		long	K = l_first + l_extra;
		Int		A = value( K );

		if ( lzs_place_interval( A, K, lBase, R, &placed ) )
			break;

		if ( l_extra >= kGuardCap )
		{
			placed = lzs_place_fraction( A, lzs_shl( Limbs( 1, 1 ), K ), lBase, R );
			break;
		}
	}

	return lzs_write( placed, lBase, R, targetNumber );
}

// A tail's known answer: whole the integer w less a sliver, or a sliver
//	above it, with the sign...
long lzs_write_near( long lWhole, bool bLess, bool bNegative, long lBase, CLZNumber* targetNumber )
{
	long	R = lzs_places_for( targetNumber );
	Placed	placed;

	placed.F = lzs_mul( lzs_limbs( static_cast<uint64_t>( lWhole ) ), lzs_pow( static_cast<uint32_t>( lBase ), R ) );

	if ( bLess )
	{
		placed.F = lzs_sub( placed.F, Limbs( 1, 1 ) );
		placed.tail = T_above;
	}
	else
		placed.tail = T_below;

	placed.neg = bNegative;
	return lzs_write( placed, lBase, R, targetNumber );
}

long lzs_write_exact( const Int& p, const Limbs& q, long lBase, CLZNumber* targetNumber )
{
	return lzs_answer_fraction( p, q, lBase, targetNumber );
}

// Whether e^(-v) is under a quarter of the last place, for v = Vp / Vq at
//	least one: v > R ln b + ln 4 + a margin...
bool lzs_tail_negligible( const Limbs& Vp, const Limbs& Vq, long lBase, CLZNumber* targetNumber )
{
	double	d_log2v = lzs_log2( Vp, Vq );

	if ( d_log2v < 0.0 )
		return false;

	double	d_need = static_cast<double>( lzs_places_for( targetNumber ) ) * std::log( static_cast<double>( lBase ) )
					 + std::log( 4.0 ) + 2.0;

	return (d_log2v > 60.0) || (std::exp2( d_log2v ) > d_need);
}

long lzs_probability_begin( CLZNumber* x, CLZNumber* targetNumber, Exact& e )
{
	long	l_check = lzs_check_target( targetNumber );

	if ( (l_check == kNoError) && (lzs_read( x, e ) != kNoError) )
		l_check = kFailed;

	return l_check;
}

Limbs lzs_one_fixed( long K )
{
	return lzs_shl( Limbs( 1, 1 ), K );
}

// Phi(x) or 1 - Phi(x), as bUpper says...
long lzs_normal_tail( CLZNumber* x, CLZNumber* targetNumber, bool bUpper )
{
	Exact	e;
	long	l_check = lzs_probability_begin( x, targetNumber, e );

	if ( l_check != kNoError )
		return lzs_refuse( targetNumber, l_check );

	long	l_base = e.base;
	Limbs	Uq = lzs_denominator( e );

	// The tail on the side asked for is the lower one of -x for the upper...
	bool	b_negative = (e.n.neg != bUpper) && !e.n.m.empty();

	if ( e.n.m.empty() )
		return lzs_write_exact( lzs_small( 1 ), Limbs( 1, 2 ), l_base, targetNumber );

	// x^2 / 2 past the places: a sliver, or one less a sliver...
	if ( lzs_tail_negligible( lzs_mul( e.n.m, e.n.m ), lzs_shl( lzs_mul( Uq, Uq ), 1 ), l_base, targetNumber ) )
		return lzs_write_near( b_negative ? 0 : 1, !b_negative, false, l_base, targetNumber );

	return lzs_widen( l_base, targetNumber, [&]( long K ) -> Int
	{
		Limbs	half = lzs_shl( Limbs( 1, 1 ), K - 1 );
		Limbs	c = lzs_core( e.n.m, Uq, 1, K );

		return b_negative ? lzs_int( lzs_sub( half, c ) ) : lzs_int( lzs_add( half, c ) );
	} );
}

/*
	**Q(t) = 1 - Phi(t) against q**, for t = Tp / Tq above nought: the sign
	of Q(t) - q, or nought when K bits cannot tell.
*/

int lzs_upper_against( const Limbs& Tp, const Limbs& Tq, const Limbs& P, const Limbs& Qd, long K )
{
	Limbs	half = lzs_shl( Limbs( 1, 1 ), K - 1 );
	Int		Qt = lzs_isub( lzs_int( half ), lzs_int( lzs_core( Tp, Tq, 1, K ) ) );

	// (Q(t) 2^K) Qd against P 2^K, within kFixedError Qd...
	Int		diff = lzs_isub( lzs_imul( Qt, Qd ), lzs_int( lzs_shl( P, K ) ) );
	Limbs	slack = lzs_mul_small( Qd, kFixedError );

	if ( lzs_cmp( diff.m, slack ) <= 0 )
		return 0;

	return diff.neg ? -1 : 1;
}

// A first t with Q(t) = q, in doubles: q itself when a double holds it,
//	else ln q from its size...
double lzs_inverse_start( const Limbs& P, const Limbs& Qd )
{
	double	d_log2q = lzs_log2( P, Qd );
	double	t = 0.0;

	if ( d_log2q > -1000.0 )
	{
		double	q = std::exp2( d_log2q );

		// Abramowitz and Stegun 26.2.23, then Newton on erfc...
		double	s = std::sqrt( -2.0 * std::log( q ) );

		t = s - (2.515517 + 0.802853 * s + 0.010328 * s * s) / (1.0 + 1.432788 * s + 0.189269 * s * s + 0.001308 * s * s * s);

		for ( int i = 0; i < 3; i++ )
		{
			double	Q = 0.5 * std::erfc( t / std::sqrt( 2.0 ) );
			double	phi = std::exp( -0.5 * t * t ) / std::sqrt( 2.0 * kPiDouble );

			if ( phi > 0.0 )
				t += (Q - q) / phi;
		}
	}
	else
	{
		// ln Q(t) about -t^2/2 - ln( t sqrt(2 pi) ): Newton on that...
		double	L = -d_log2q * std::log( 2.0 );

		t = std::sqrt( 2.0 * L );

		for ( int i = 0; i < 8; i++ )
		{
			double	g = -0.5 * t * t - std::log( t * std::sqrt( 2.0 * kPiDouble ) ) + L;

			t -= g / (-t - 1.0 / t);
		}
	}

	return std::max( t, 1.0e-3 );
}

Limbs lzs_fixed_from_double( double d, long B )
{
	// d is positive and modest: 52 bits of it, shifted up...
	int			i_exp = 0;
	double		m = std::frexp( d, &i_exp );
	uint64_t	u = static_cast<uint64_t>( std::ldexp( m, 53 ) );
	long		l_shift = B + i_exp - 53;

	return (l_shift >= 0) ? lzs_shl( lzs_limbs( u ), l_shift ) : lzs_shr( lzs_limbs( u ), -l_shift );
}

}	// namespace


long lzs_erf( CLZNumber* x, CLZNumber* targetNumber )
{
	Exact	e;
	long	l_check = lzs_probability_begin( x, targetNumber, e );

	if ( l_check != kNoError )
		return lzs_refuse( targetNumber, l_check );

	long	l_base = e.base;
	Limbs	Uq = lzs_denominator( e );

	if ( e.n.m.empty() )
		return lzs_write_exact( Int(), Limbs( 1, 1 ), l_base, targetNumber );

	// z^2 past the places: one less a sliver...
	if ( lzs_tail_negligible( lzs_mul( e.n.m, e.n.m ), lzs_mul( Uq, Uq ), l_base, targetNumber ) )
		return lzs_write_near( 1, true, e.n.neg, l_base, targetNumber );

	return lzs_widen( l_base, targetNumber, [&]( long K ) -> Int
	{
		return lzs_int( lzs_core( e.n.m, Uq, 2, K ), e.n.neg );
	} );
}

long lzs_erfc( CLZNumber* x, CLZNumber* targetNumber )
{
	Exact	e;
	long	l_check = lzs_probability_begin( x, targetNumber, e );

	if ( l_check != kNoError )
		return lzs_refuse( targetNumber, l_check );

	long	l_base = e.base;
	Limbs	Uq = lzs_denominator( e );

	if ( e.n.m.empty() )
		return lzs_write_exact( lzs_small( 1 ), Limbs( 1, 1 ), l_base, targetNumber );

	// A sliver above nought, or two less a sliver...
	if ( lzs_tail_negligible( lzs_mul( e.n.m, e.n.m ), lzs_mul( Uq, Uq ), l_base, targetNumber ) )
		return e.n.neg ? lzs_write_near( 2, true, false, l_base, targetNumber )
					   : lzs_write_near( 0, false, false, l_base, targetNumber );

	return lzs_widen( l_base, targetNumber, [&]( long K ) -> Int
	{
		Limbs	one = lzs_one_fixed( K );
		Limbs	c = lzs_core( e.n.m, Uq, 2, K );

		return e.n.neg ? lzs_int( lzs_add( one, c ) ) : lzs_int( lzs_sub( one, c ) );
	} );
}

long lzs_normal( CLZNumber* x, CLZNumber* targetNumber )
{
	return lzs_normal_tail( x, targetNumber, false );
}

long lzs_normal_upper( CLZNumber* x, CLZNumber* targetNumber )
{
	return lzs_normal_tail( x, targetNumber, true );
}

long lzs_normal_density( CLZNumber* x, CLZNumber* targetNumber )
{
	Exact	e;
	long	l_check = lzs_probability_begin( x, targetNumber, e );

	if ( l_check != kNoError )
		return lzs_refuse( targetNumber, l_check );

	long	l_base = e.base;
	Limbs	Uq = lzs_denominator( e );

	if ( !e.n.m.empty()
		 && lzs_tail_negligible( lzs_mul( e.n.m, e.n.m ), lzs_shl( lzs_mul( Uq, Uq ), 1 ), l_base, targetNumber ) )
		return lzs_write_near( 0, false, false, l_base, targetNumber );

	return lzs_widen( l_base, targetNumber, [&]( long K ) -> Int
	{
		return lzs_int( lzs_density( e.n.m, Uq, K ) );
	} );
}

/*
	**The inverse**: x = -t for p below a half and t for p above, with
	Q(t) = q, q the smaller tail. t from doubles, then Newton's method in
	fixed point at widening width -- Q(t) and phi(t) taken to the bits of t
	wanted and the bits q's smallness takes. Then t is placed, and the
	place checked against Q exactly where it can be: Q falls, so t lies
	between two places when Q there brackets q, and on a side of the half
	between them as Q at the half does.
*/

long lzs_normal_inverse( CLZNumber* p, CLZNumber* targetNumber )
{
	Exact	e;
	long	l_check = lzs_probability_begin( p, targetNumber, e );

	if ( l_check != kNoError )
		return lzs_refuse( targetNumber, l_check );

	long	l_base = e.base;
	Limbs	Qd = lzs_denominator( e );

	if ( e.n.neg || e.n.m.empty() || (lzs_cmp( e.n.m, Qd ) >= 0) )
		return lzs_refuse( targetNumber, kFailed );

	int	c_half = lzs_cmp( lzs_shl( e.n.m, 1 ), Qd );

	if ( c_half == 0 )
		return lzs_write_exact( Int(), Limbs( 1, 1 ), l_base, targetNumber );

	bool	b_negative = (c_half < 0);
	Limbs	P = b_negative ? e.n.m : lzs_sub( Qd, e.n.m );
	long	l_small = static_cast<long>( std::ceil( -lzs_log2( P, Qd ) ) ) + 2;
	long	R = lzs_places_for( targetNumber );
	long	l_first = lzs_first_bits( l_base, R );
	Limbs	bR = lzs_pow( static_cast<uint32_t>( l_base ), R );
	long	B = 52;
	Limbs	T = lzs_fixed_from_double( lzs_inverse_start( P, Qd ), B );
	Placed	placed;

	for ( long l_extra = 0; ; l_extra = (l_extra == 0) ? 64 : 2 * l_extra )
	{
		long	l_want = l_first + l_extra;

		// Newton, doubling the bits of t to l_want and twice more there...
		for ( int i_last = 0; i_last < 2; )
		{
			long	B_next = std::min( 2 * B, l_want );

			if ( B_next == B )
				i_last++;

			T = lzs_shl( T, B_next - B );
			B = B_next;

			long	K = B + l_small + 64;
			Limbs	Tq = lzs_shl( Limbs( 1, 1 ), B );
			Int		Qt = lzs_isub( lzs_int( lzs_shl( Limbs( 1, 1 ), K - 1 ) ), lzs_int( lzs_core( T, Tq, 1, K ) ) );
			Limbs	phi = lzs_density( T, Tq, K );

			if ( phi.empty() )
				break;

			// t += (Q(t) - q) / phi(t), in B bits...
			Int		num = lzs_isub( lzs_imul( Qt, Qd ), lzs_int( lzs_shl( P, K ) ) );
			Int		delta = lzs_int( lzs_div( lzs_shl( num.m, B ), lzs_mul( phi, Qd ) ), num.neg );
			Int		t = lzs_iadd( lzs_int( T ), delta );

			T = t.neg ? Limbs( 1, 1 ) : t.m;
		}

		placed = lzs_place_fraction( lzs_int( T ), lzs_shl( Limbs( 1, 1 ), B ), l_base, R );
		placed.neg = b_negative;

		if ( l_extra >= kGuardCap )
			break;

		// Checked: Q(low) > q > Q(high), and Q at the half...
		long	K = l_want + l_small + 64;
		Limbs	low = placed.F, high = lzs_add( placed.F, Limbs( 1, 1 ) );
		int		s_low = low.empty() ? 1 : lzs_upper_against( low, bR, P, Qd, K );
		int		s_high = lzs_upper_against( high, bR, P, Qd, K );

		if ( (s_low <= 0) || (s_high >= 0) )
			continue;

		int		s_half = lzs_upper_against( lzs_add( lzs_shl( placed.F, 1 ), Limbs( 1, 1 ) ), lzs_shl( bR, 1 ), P, Qd, K );

		if ( s_half == 0 )
			continue;

		placed.tail = (s_half > 0) ? T_above : T_below;
		break;
	}

	return lzs_write( placed, l_base, R, targetNumber );
}


/////////////////////////////////////////////////////////////////
//  Roots and integrals
/////////////////////////////////////////////////////////////////

namespace
{

// The working precision, put back however a function leaves...
class CLZPrecisionKept
{
public:

	CLZPrecisionKept() : m_lSaved( glWorkingPrecision ) {}
	~CLZPrecisionKept() { glWorkingPrecision = m_lSaved; }

	CLZPrecisionKept( const CLZPrecisionKept& ) = delete;
	CLZPrecisionKept& operator=( const CLZPrecisionKept& ) = delete;

private:

	long	m_lSaved;
};

// The engine's own refusals: x lies where f has no value...
bool lzs_domain_code( long lCode )
{
	return (lCode == kFailed) || (lCode == kDivideByZero) || (lCode == kUndefinedResult) || (lCode == kTooLarge);
}

/*
	**f at x**, at W places of the base: kNoError, a domain refusal --
	an answer that is not a number counts as one -- or the host's own code.
*/

struct Caller
{
	LZNFunction	f;
	void*		context;
	long		base;
};

long lzs_call( const Caller& c, CLZNumber* x, long W, CLZNumber& fx )
{
	CLZNumber	xw;

	glWorkingPrecision = W;
	xw.Assign( x );
	xw.SetPrecision( W );
	fx.SetBase( c.base, false );
	fx.Assign( "0" );
	fx.SetPrecision( W );

	long	l_code = c.f( c.context, &xw, &fx );

	glWorkingPrecision = W;

	if ( l_code != kNoError )
		return l_code;

	if ( lzs_unusable( &fx ) )
		return kUndefinedResult;

	if ( fx.m_lBase != c.base )
		fx.SetBase( c.base );

	return kNoError;
}

int lzs_sign( CLZNumber& v )
{
	v.CheckForZero();

	if ( v.IsZero() )
		return 0;

	return v.IsNegative() ? -1 : 1;
}

void lzs_whole( CLZNumber& v, long lValue, long lBase )
{
	v.SetBase( lBase, false );
	v.Assign( lValue );
}

// A unit in the lPlaces-th place...
void lzs_unit( CLZNumber& v, long lPlaces, long lBase )
{
	std::string	s = "0.";

	s.append( static_cast<size_t>( std::max( 0L, lPlaces - 1 ) ), '0' );
	s.push_back( '1' );
	v.SetBase( lBase, false );
	v.Assign( (lPlaces > 0) ? s.c_str() : "1" );
}

// Whether a and b round alike at R places in rmMode...
bool lzs_round_alike( CLZNumber& a, CLZNumber& b, RoundingMode rmMode, long R )
{
	CLZNumber	ra, rb;

	if ( (rmMode == RM_round_alternate) || (rmMode == RM_round_random) || (rmMode == RM_round_noop)
		 || (rmMode == RM_round_default) )
		rmMode = RM_round_half_even;

	ra.Assign( &a );
	rb.Assign( &b );
	ra.SetPrecision( R + 1 );
	rb.SetPrecision( R + 1 );
	ra.Round( rmMode, R );
	rb.Round( rmMode, R );

	return ra.Compare( &rb ) == kEqualTo;
}

// A value written into a target at its places in its own mode; one that
//	ends within them written short...
long lzs_write_value( CLZNumber& v, long lPlaces, CLZNumber* targetNumber )
{
	if ( targetNumber == nullptr )
		return kNoError;

	RoundingMode	rm_mode = targetNumber->m_rmMode;
	RoundingDigit	rd_digit = targetNumber->m_rdDigit;
	CLZNumber		copy;

	copy.Assign( &v );
	copy.TrimTrailing();
	targetNumber->Assign( &copy );
	targetNumber->m_rmMode = rm_mode;
	targetNumber->m_rdDigit = rd_digit;
	targetNumber->SetPrecision( lPlaces );

	if ( (targetNumber->m_lRadix <= lPlaces) && (rd_digit != RD_digit_zero) )
		targetNumber->TrimTrailing();
	else
	{
		targetNumber->Round();

		if ( targetNumber->m_lRadix < lPlaces )
			targetNumber->PadRight( lPlaces - targetNumber->m_lRadix );
	}

	targetNumber->CheckForZero();
	return kNoError;
}

struct Point
{
	CLZNumber	x;
	CLZNumber	fx;
	int			sign = 0;
};

void lzs_copy_point( Point& to, Point& from )
{
	to.x.Assign( &from.x );
	to.fx.Assign( &from.fx );
	to.sign = from.sign;
}

// |f| at p against |f| at q...
int lzs_smaller( Point& p, Point& q )
{
	return p.fx.CompareABS( &q.fx ) == kLessThan;
}

const long	kSearchSteps = 200;
const long	kNudges = 24;

}	// namespace


/*
	**The root finder.** The search keeps two points, the better second, and steps by
	the secant through them; where the secant runs away it steps no further
	than a hundred times their spread, where it stalls it steps on, and
	where f has no value it steps halfway back. Once the signs differ the
	stretch is narrowed by the Illinois method -- false position, the
	weight of an end kept twice halved -- bisecting every third step, until
	both ends round alike. Then the ends' signs are taken again at a wider
	width: still opposite, the root is found; not, the search starts again
	from them, wider, up to the cap.
*/

long lzn_solve( LZNFunction f, void* context, CLZNumber* guess1, CLZNumber* guess2,
				CLZNumber* rootTarget, CLZNumber* previousTarget, CLZNumber* valueTarget )
{
	long	l_check = lzs_check_target( rootTarget );

	for ( CLZNumber* t : { previousTarget, valueTarget } )
	{
		if ( (l_check == kNoError) && (t != nullptr) && t->IsConstant() )
			l_check = kTargetIsConstant;
	}

	if ( (l_check == kNoError) && ((f == nullptr) || lzs_unusable( guess1 ) || lzs_unusable( guess2 )) )
		l_check = kFailed;

	if ( l_check != kNoError )
	{
		lzs_refuse( previousTarget, l_check );
		lzs_refuse( valueTarget, l_check );
		return lzs_refuse( rootTarget, l_check );
	}

	CLZPrecisionKept	keep;
	long				R = lzs_places_for( rootTarget );
	long				l_places = glWorkingPrecision;
	long				l_base = guess1->m_lBase;
	long				l_guard = CLZNumber::EquivalentPlaces( 12, 10, l_base );
	long				W = R + l_guard;
	long				l_cap = R + 8 * l_guard;
	RoundingMode		rm_mode = rootTarget->OwnMode();
	Caller				c = { f, context, l_base };
	Point				a, b;
	long				l_code = kNoError;
	bool				b_exact = false;
	bool				b_found = false;
	CLZNumber			two, hundred;

	glWorkingPrecision = W;
	lzs_whole( two, 2, l_base );
	lzs_whole( hundred, 100, l_base );
	a.x.Assign( guess1 );
	b.x.Assign( guess2 );

	if ( b.x.m_lBase != l_base )
		b.x.SetBase( l_base );

	a.x.SetPrecision( W );
	b.x.SetPrecision( W );

	// Equal guesses: the second (|x| + 1) / 1000 on...
	if ( a.x.Compare( &b.x ) == kEqualTo )
	{
		CLZNumber	size, unit, thousand, step;

		lz_abs( &a.x, &size );
		lzs_whole( unit, 1, l_base );
		lz_add( &size, &unit, &step );
		lzs_whole( thousand, 1000, l_base );
		lz_divide( &step, &thousand, &size );
		lz_add( &a.x, &size, &b.x );
	}

	// f at p; where it has no value, p moved halfway toward toward, up to
	//	kNudges times: kNoError, kNoSolution, or the host's code...
	auto	evaluate = [&]( Point& p, CLZNumber* toward ) -> long
	{
		for ( long n = 0; ; n++ )
		{
			p.x.SetPrecision( W );

			long	l_result = lzs_call( c, &p.x, W, p.fx );

			if ( l_result == kNoError )
			{
				p.sign = lzs_sign( p.fx );
				return kNoError;
			}

			if ( !lzs_domain_code( l_result ) )
				return l_result;

			if ( (toward == nullptr) || (n >= kNudges) )
				return kNoSolution;

			CLZNumber	sum;

			lz_add( &p.x, toward, &sum );
			lz_divide( &sum, &two, &p.x );
		}
	};

	l_code = evaluate( a, &b.x );

	if ( l_code == kNoError )
		l_code = evaluate( b, &a.x );

	while ( (l_code == kNoError) && !b_exact && !b_found )
	{
		if ( a.sign == 0 )
			lzs_copy_point( b, a );

		if ( (a.sign == 0) || (b.sign == 0) )
		{
			b_exact = true;
			break;
		}

		if ( lzs_smaller( a, b ) )
		{
			Point	t;

			lzs_copy_point( t, a );
			lzs_copy_point( a, b );
			lzs_copy_point( b, t );
		}

		// The search for a sign change...
		for ( long n = 0; (a.sign * b.sign > 0); n++ )
		{
			CLZNumber	dx, df, spread, unit, next;
			Point		p;

			lz_subtract( &b.x, &a.x, &dx );
			lz_subtract( &b.fx, &a.fx, &df );
			lz_abs( &dx, &spread );
			lzs_unit( unit, W, l_base );

			// The points met -- a level stretch, or a minimum -- or too many steps...
			if ( (n >= kSearchSteps) || (spread.Compare( &unit ) != kGreaterThan) )
			{
				l_code = kNoSolution;
				break;
			}

			if ( lzs_sign( df ) == 0 )
				lz_add( &b.x, &dx, &next );
			else
			{
				CLZNumber	ratio, step, far, gone;

				lz_divide( &dx, &df, &ratio );
				lz_multiply( &b.fx, &ratio, &step );
				lz_subtract( &b.x, &step, &next );
				lz_multiply( &spread, &hundred, &far );
				lz_subtract( &next, &b.x, &gone );
				lz_abs( &gone );

				if ( gone.Compare( &far ) == kGreaterThan )
				{
					// No further than a hundred spreads, the same way...
					lz_divide( &step, &gone, &ratio );
					lz_multiply( &ratio, &far, &gone );
					lz_subtract( &b.x, &gone, &next );
				}
				else if ( gone.Compare( &unit ) != kGreaterThan )
					lz_add( &b.x, &dx, &next );
			}

			p.x.Assign( &next );
			l_code = evaluate( p, &b.x );

			if ( l_code != kNoError )
				break;

			if ( p.sign == 0 )
			{
				lzs_copy_point( b, p );
				b_exact = true;
				break;
			}

			if ( p.sign != b.sign )
				lzs_copy_point( a, p );
			else if ( lzs_smaller( p, b ) )
			{
				lzs_copy_point( a, b );
				lzs_copy_point( b, p );
			}
			else
				lzs_copy_point( a, p );
		}

		if ( (l_code != kNoError) || b_exact )
			break;

		// Narrowed: a and b's signs differ...
		int			i_last = 0;
		CLZNumber	window;

		lz_subtract( &b.x, &a.x, &window );
		lz_abs( &window );

		for ( long n = 0; ; n++ )
		{
			if ( lzs_round_alike( a.x, b.x, rm_mode, R ) )
				break;

			CLZNumber	width, unit, next;

			lz_subtract( &b.x, &a.x, &width );
			lz_abs( &width );
			lzs_unit( unit, W, l_base );

			// A place of the working width apart: widen, to the cap...
			if ( width.Compare( &unit ) != kGreaterThan )
			{
				if ( W >= l_cap )
					break;

				W = std::min( W + l_guard, l_cap );
				glWorkingPrecision = W;

				for ( CLZNumber* v : { &a.x, &b.x, &a.fx, &b.fx, &window } )
					v->SetPrecision( W );

				continue;
			}

			if ( n > 16 * lzs_bits_of( W ) * W + 200 )
				break;

			// Every third step the stretch must have halved, or this one bisects...
			bool	b_bisect = false;

			if ( (n % 3) == 0 )
			{
				CLZNumber	half;

				lz_divide( &window, &two, &half );
				b_bisect = (n > 0) && (width.Compare( &half ) == kGreaterThan);
				window.Assign( &width );
			}

			if ( !b_bisect )
			{
				CLZNumber	den, d, num;

				lz_subtract( &b.fx, &a.fx, &den );

				if ( lzs_sign( den ) == 0 )
					b_bisect = true;
				else
				{
					// f(b) / (f(b) - f(a)) first: a product of two small
					//	numbers would round away at a fixed count of places...
					lz_divide( &b.fx, &den, &num );
					lz_subtract( &b.x, &a.x, &d );
					lz_multiply( &num, &d, &d );
					lz_subtract( &b.x, &d, &next );

					if ( lz_compare( &next, &a.x ) * lz_compare( &next, &b.x ) >= 0 )
						b_bisect = true;
				}
			}

			if ( b_bisect )
			{
				lz_add( &a.x, &b.x, &next );
				lz_divide( &next, &two, &next );
			}

			/*
				A point taken; the end on its side moved to it. When one end
				moves twice running the other is stuck, so a second point is
				taken past the first by twice the move, toward the stuck end:
				across the root, it brings that end in...
			*/
			for ( int i_probe = 0; i_probe < 2; i_probe++ )
			{
				Point	p;

				p.x.Assign( &next );
				l_code = evaluate( p, nullptr );

				if ( l_code != kNoError )
					break;

				if ( p.sign == 0 )
				{
					lzs_copy_point( b, p );
					b_exact = true;
					break;
				}

				int			i_which = (p.sign == a.sign) ? -1 : 1;
				Point&		moved = (i_which < 0) ? a : b;
				Point&		stuck = (i_which < 0) ? b : a;
				CLZNumber	was;

				was.Assign( &moved.x );
				lzs_copy_point( moved, p );

				if ( (i_probe == 1) || (i_which != i_last) || b_bisect )
				{
					i_last = i_which;
					break;
				}

				CLZNumber	move, toward;

				lz_subtract( &p.x, &was, &move );
				lz_abs( &move );
				lz_add( &move, &move, &move );
				lz_subtract( &stuck.x, &p.x, &toward );

				if ( lzs_sign( toward ) < 0 )
					lz_negate( &move );

				lz_add( &p.x, &move, &next );

				if ( lz_compare( &next, &a.x ) * lz_compare( &next, &b.x ) >= 0 )
				{
					i_last = i_which;
					break;
				}

				i_last = 0;
			}

			if ( (l_code != kNoError) || b_exact )
				break;
		}

		if ( (l_code != kNoError) || b_exact )
			break;

		// The ends' signs again, wider...
		if ( W >= l_cap )
		{
			b_found = true;
			break;
		}

		W = std::min( W + 2 * l_guard, l_cap );
		glWorkingPrecision = W;

		Point	a2, b2;

		a2.x.Assign( &a.x );
		b2.x.Assign( &b.x );
		l_code = evaluate( a2, nullptr );

		if ( l_code == kNoError )
			l_code = evaluate( b2, nullptr );

		if ( l_code == kNoSolution )
		{
			// No value wider: the narrower signs stand...
			l_code = kNoError;
			b_found = true;
			break;
		}

		if ( l_code != kNoError )
			break;

		lzs_copy_point( a, a2 );
		lzs_copy_point( b, b2 );

		if ( a.sign * b.sign < 0 )
			b_found = true;		// and a, b round alike
	}

	if ( (l_code != kNoError) && (l_code != kNoSolution) )
	{
		lzs_refuse( previousTarget, l_code );
		lzs_refuse( valueTarget, l_code );
		return lzs_refuse( rootTarget, l_code );
	}

	// The root -- b when exact or best -- and its neighbour...
	if ( !b_exact && !b_found && lzs_smaller( a, b ) )
	{
		Point	t;

		lzs_copy_point( t, a );
		lzs_copy_point( a, b );
		lzs_copy_point( b, t );
	}

	glWorkingPrecision = l_places;
	lzs_write_value( b.x, R, rootTarget );
	lzs_write_value( a.x, R, previousTarget );

	if ( valueTarget != nullptr )
	{
		CLZNumber	fx;
		long		l_value = lzs_call( c, rootTarget, W, fx );

		glWorkingPrecision = l_places;

		if ( l_value == kNoError )
			lzs_write_value( fx, R, valueTarget );
		else
			lzs_refuse( valueTarget, l_value );
	}

	return l_code;
}


namespace
{

/*
	**A node of tanh-sinh quadrature** at t, for the interval centre c and
	half-width h: x = c +- (h - d) with d = 2 h s / (1 + s) the distance from
	the end, and the weight w = h (pi/2) cosh t 4 s / (1 + s)^2, where
	s = e^(-2u), u = (pi/2) sinh t. All at K bits, d and w as fixed point
	(over 2^K), h = Hp / Hq exact.
*/

struct Node
{
	Limbs	d;
	Limbs	w;
};

Node lzs_node( const Limbs& tp, long lTwoPower, const Limbs& pi, const Limbs& Hp, const Limbs& Hq, long K )
{
	Node	node;
	Limbs	one = lzs_one_fixed( K );
	Limbs	em = lzs_exp_negative( tp, lzs_shl( Limbs( 1, 1 ), lTwoPower ), K );		// e^-t
	Limbs	ep = lzs_div( lzs_shl( Limbs( 1, 1 ), 2 * K ), em );						// e^t
	Limbs	sinh2 = lzs_sub( ep, em );													// 2 sinh t
	Limbs	cosh2 = lzs_add( ep, em );													// 2 cosh t
	Limbs	twoU = lzs_shr( lzs_mul( pi, sinh2 ), K + 1 );								// 2u = pi sinh t
	Limbs	s = lzs_exp_negative( twoU, one, K );
	Limbs	onePlus = lzs_add( one, s );

	// d = 2 h s / (1 + s)...
	node.d = lzs_div( lzs_shl( lzs_mul( lzs_mul( s, Hp ), lzs_limbs( 2 ) ), K ), lzs_mul( onePlus, Hq ) );

	// w = h (pi/2) cosh t 4 s / (1 + s)^2 = h pi (2 cosh t) s / (1 + s)^2...
	Limbs	top = lzs_shr( lzs_mul( lzs_shr( lzs_mul( pi, cosh2 ), K ), s ), K );		// pi 2cosh s
	Limbs	sq = lzs_shr( lzs_mul( onePlus, onePlus ), K );

	node.w = lzs_div( lzs_shl( lzs_mul( top, Hp ), K ), lzs_mul( sq, Hq ) );
	return node;
}

// A number read exactly, as fixed point over 2^K, truncated...
Int lzs_to_fixed( const Exact& e, long K )
{
	return lzs_int( lzs_div( lzs_shl( e.n.m, K ), lzs_denominator( e ) ), e.n.neg );
}

}	// namespace


/*
	**The integral.** tanh-sinh quadrature, level by level: level nought
	takes t at whole steps, each later one the odd multiples of the halved
	step, out from nought until the node is within a place of the working
	width of the end. The sum is kept in fixed point at K bits, f's values
	read exactly into it. Levels go on until two agree to places places,
	at least three of them, and no more than kMaxLevels.
*/

namespace
{

const long	kMaxLevels = 12;

}	// namespace

long lzn_integrate( LZNFunction f, void* context, CLZNumber* lower, CLZNumber* upper, long places,
					CLZNumber* integralTarget, CLZNumber* errorTarget )
{
	long	l_check = lzs_check_target( integralTarget );
	Exact	ea, eb;

	if ( (l_check == kNoError) && (errorTarget != nullptr) && errorTarget->IsConstant() )
		l_check = kTargetIsConstant;

	if ( (l_check == kNoError)
		 && ((f == nullptr) || (places < 0) || (lzs_read( lower, ea ) != kNoError) || (lzs_read( upper, eb ) != kNoError)) )
		l_check = kFailed;

	if ( l_check != kNoError )
	{
		lzs_refuse( errorTarget, l_check );
		return lzs_refuse( integralTarget, l_check );
	}

	CLZPrecisionKept	keep;
	long				l_base = lower->m_lBase;
	long				l_places = glWorkingPrecision;

	// a and b over one denominator; equal, nought; reversed, negated...
	std::vector<Exact>	ends = { ea, eb };
	std::vector<Int>	N;
	Limbs				D;

	lzs_common( ends, N, D );

	Int		A = N[ 0 ], B = N[ 1 ];
	bool	b_negate = false;

	{
		Int	diff = lzs_isub( B, A );

		if ( lzs_zero( diff ) )
		{
			if ( errorTarget != nullptr )
				lzs_write_exact( Int(), Limbs( 1, 1 ), l_base, errorTarget );

			return lzs_write_exact( Int(), Limbs( 1, 1 ), l_base, integralTarget );
		}

		if ( diff.neg )
		{
			std::swap( A, B );
			b_negate = true;
		}
	}

	long	l_guard = CLZNumber::EquivalentPlaces( 10, 10, l_base );
	long	W = std::max( places, 0L ) + l_guard;
	// Nodes go on to within b^-2W of an end, where a singularity's share
	//	can still count; K holds a node's distance there to W places of its
	//	own...
	long	K = lzs_first_bits( l_base, 3 * W ) + 32;
	Limbs	pi = lzs_pi( K );
	Limbs	Hp = lzs_isub( B, A ).m;					// h = (B - A) / (2 D)
	Limbs	Hq = lzs_shl( D, 1 );
	Limbs	endMark = lzs_div( lzs_shl( Limbs( 1, 1 ), K ), lzs_pow( static_cast<uint32_t>( l_base ), 2 * W ) );
	double	d_log2b = std::log2( static_cast<double>( l_base ) );
	Caller	c = { f, context, l_base };
	Int		sum;			// sum of w f over the nodes so far, 2^K
	Int		last;			// the last level's estimate, 2^(K + level)
	Limbs	difference;
	long	l_code = kNoError;
	long	l_level = 0;
	long	l_final = 0;

	glWorkingPrecision = W;

	/*
		f at x = (X / (D 2^K)), read into fixed point. A node within d of an
		end is given the places of d too, so that x - a or b - x keeps W
		places of its own and f there is good to them...
	*/
	auto	f_at = [&]( const Int& X, const Limbs& d, Int* pValue ) -> long
	{
		double	d_places = d.empty() ? 0.0 : (static_cast<double>( K - lzs_bits( d ) ) / d_log2b);
		long	W_x = W + std::min( 2 * W, std::max( 0L, static_cast<long>( std::ceil( d_places ) ) ) );
		Placed	placed = lzs_place_fraction( X, lzs_shl( D, K ), l_base, W_x );
		CLZNumber	x, fx;

		glWorkingPrecision = W_x;
		x.SetPrecision( W_x );
		lzs_write( placed, l_base, W_x, &x );

		long	l_result = lzs_call( c, &x, W_x, fx );

		glWorkingPrecision = W;

		if ( l_result != kNoError )
			return l_result;

		Exact	e;

		if ( lzs_read( &fx, e ) != kNoError )
			return kUndefinedResult;

		*pValue = lzs_to_fixed( e, K );
		return kNoError;
	};

	// The centre, at t = 0: x = (A + B) / (2D), w = h pi / 2...
	{
		Int		value;
		Int		X = lzs_int( lzs_shl( lzs_iadd( A, B ).m, K - 1 ), lzs_iadd( A, B ).neg );

		l_code = f_at( X, Limbs(), &value );

		if ( l_code == kNoError )
		{
			Limbs	w = lzs_div( lzs_shr( lzs_mul( pi, Hp ), 1 ), Hq );

			sum = lzs_int( lzs_shr( lzs_mul( value.m, w ), K ), value.neg );
		}
	}

	for ( l_level = 0; (l_code == kNoError) && (l_level <= kMaxLevels); l_level++ )
	{
		// t = j / 2^level, j from 1, odd past level nought...
		long	l_step = (l_level == 0) ? 1 : 2;

		for ( uint64_t j = 1; ; j += static_cast<uint64_t>( l_step ) )
		{
			Node	node = lzs_node( lzs_limbs( j ), l_level, pi, Hp, Hq, K );

			if ( lzs_cmp( node.d, endMark ) < 0 )
				break;

			// x = b - d and a + d, over D 2^K...
			Int		Bk = lzs_int( lzs_shl( B.m, K ), B.neg );
			Int		Ak = lzs_int( lzs_shl( A.m, K ), A.neg );
			Int		dD = lzs_int( lzs_mul( node.d, D ) );
			Int		fHigh, fLow;

			l_code = f_at( lzs_isub( Bk, dD ), node.d, &fHigh );

			if ( l_code == kNoError )
				l_code = f_at( lzs_iadd( Ak, dD ), node.d, &fLow );

			if ( l_code != kNoError )
				break;

			Int		both = lzs_iadd( fHigh, fLow );

			sum = lzs_iadd( sum, lzs_int( lzs_shr( lzs_mul( both.m, node.w ), K ), both.neg ) );

			if ( j > (1ull << 40) )
				break;
		}

		if ( l_code != kNoError )
			break;

		/*
			The estimate at this level is the sum times the step, 2^-level:
			so the sum itself is the estimate over 2^(K + level), and the
			last level's, over the same, is twice its own sum...
		*/
		if ( l_level > 0 )
		{
			Int	diff = lzs_isub( sum, lzs_int( lzs_shl( last.m, 1 ), last.neg ) );

			difference = diff.m;
		}

		last = sum;
		l_final = l_level;

		// Agreed to places, past the second level: |diff| / 2^(K + level) < b^-places / 2...
		if ( l_level >= 2 )
		{
			Limbs	lhs = lzs_mul( lzs_shl( difference, 1 ), lzs_pow( static_cast<uint32_t>( l_base ), places ) );

			if ( lzs_cmp( lhs, lzs_shl( Limbs( 1, 1 ), K + l_level ) ) < 0 )
				break;
		}
	}

	glWorkingPrecision = l_places;

	if ( l_code != kNoError )
	{
		lzs_refuse( errorTarget, l_code );
		return lzs_refuse( integralTarget, l_code );
	}

	long	l_scale = K + l_final;

	if ( b_negate )
		last = lzs_neg( last );

	if ( errorTarget != nullptr )
	{
		long	R_error = lzs_places_for( errorTarget );
		Placed	placed = lzs_place_fraction( lzs_int( difference ), lzs_shl( Limbs( 1, 1 ), l_scale ), l_base, R_error );

		// Rounded up, whatever the target's mode...
		if ( placed.tail != T_none )
		{
			placed.F = lzs_add( placed.F, Limbs( 1, 1 ) );
			placed.tail = T_none;
		}

		lzs_write( placed, l_base, R_error, errorTarget );
	}

	return lzs_answer_fraction( last, lzs_shl( Limbs( 1, 1 ), l_scale ), l_base, integralTarget );
}

/////////////////////////////////////////////////////////////////
//
//	AddapticMathStatsTests.cpp
//
//	The math and statistics functions' own suite: known answers, exact
//	answers and ties, refusals, bases, the root finder and the integral, identities,
//	complex matrices, and eight threads at once.
//
//	Copyright (c) 2026 by Krasche & Byrne LLC
//	Released under the MIT License; see LICENSE.
//	SPDX-License-Identifier: MIT
//
/////////////////////////////////////////////////////////////////

/*
	Why this exists, beside the audit.

	auditmathstats.py asks of thousands of answers whether each is the
	correctly rounded value, against references in Python. It needs Python
	and takes some seconds, and it cannot reach the functions that call
	back. This needs neither and runs in a moment:

	  known values     erf, erfc, Phi, phi and the inverse at 36 places,
	                   against published digits
	  exact answers    statistics and matrices whose answers end, written
	                   short, and ties in each half mode and an odd base
	  refusals         every code, the target zeroed and flagged
	  bases            the answer in the first operand's base, others read
	                   exactly
	  solve            roots, a root found exactly, no root, a pole, f with
	                   no value, the host's own code
	  integrals        smooth, singular at an end, reversed, equal limits,
	                   the host's own code
	  identities       A A^-1, det(AB), solve against inverse, odd and
	                   complementary functions, the inverse undoing Phi
	  complex          determinant, inverse, conjugate transpose, norms
	  threads          eight threads at once, every answer the one a single
	                   thread gives
*/

#include "LZMathStats.h"

#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <memory>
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

static std::string Code( long lCode, CLZNumber* pTarget = nullptr )
{
	std::string	s = "code " + std::to_string( lCode );

	if ( pTarget != nullptr )
		s += pTarget->FlagIsOn( kfQNaN ) || pTarget->FlagIsOn( kfInfinity ) ? " flagged" : " unflagged";

	return s;
}

// The code, then the answer read after it: in one expression the compiler
//	may read the target before the function writes it, and GCC and MSVC do...
static std::string Then( long lCode, const std::function<std::string()>& text )
{
	std::string	s = Code( lCode );

	return s + " " + text();
}

// Numbers kept alive for a test, made in a base...
struct Numbers
{
	std::vector<std::unique_ptr<CLZNumber>>	keep;

	CLZNumber* operator()( const char* szText, long lBase = 10 )
	{
		keep.push_back( std::make_unique<CLZNumber>() );
		keep.back()->SetBase( lBase, false );
		keep.back()->Assign( szText );
		return keep.back().get();
	}

	std::vector<CLZNumber*> List( std::initializer_list<const char*> texts, long lBase = 10 )
	{
		std::vector<CLZNumber*>	v;

		for ( const char* t : texts )
			v.push_back( (*this)( t, lBase ) );

		return v;
	}
};

struct Matrix
{
	Numbers					n;
	std::vector<CLZNumber*>	e;
	LZMatrix				m;

	Matrix( long rows, long columns, std::initializer_list<const char*> texts = {} )
	{
		auto	it = texts.begin();

		for ( long i = 0; i < rows * columns; i++ )
			e.push_back( n( (it != texts.end()) ? *it++ : "0" ) );

		m = { rows, columns, e.data() };
	}

	std::string Text() const
	{
		std::string	s;

		for ( long i = 0; i < m.rows * m.columns; i++ )
			s += ((i == 0) ? "" : ((i % m.columns == 0) ? " / " : " ")) + ::Text( e[ static_cast<size_t>( i ) ] );

		return s;
	}
};

struct CMatrix
{
	std::vector<std::unique_ptr<CLZComplex>>	keep;
	std::vector<CLZComplex*>					e;
	LZCMatrix									m;

	CMatrix( long rows, long columns, std::initializer_list<const char*> texts = {} )
	{
		auto	it = texts.begin();

		for ( long i = 0; i < rows * columns; i++ )
		{
			keep.push_back( std::make_unique<CLZComplex>() );
			keep.back()->m_real.Assign( (it != texts.end()) ? *it++ : "0" );
			keep.back()->m_imag.Assign( (it != texts.end()) ? *it++ : "0" );
			e.push_back( keep.back().get() );
		}

		m = { rows, columns, e.data() };
	}

	std::string Text() const
	{
		std::string	s;

		for ( long i = 0; i < m.rows * m.columns; i++ )
			s += ((i == 0) ? "" : ((i % m.columns == 0) ? " / " : " ")) + ::Text( &e[ static_cast<size_t>( i ) ]->m_real )
				 + "," + ::Text( &e[ static_cast<size_t>( i ) ]->m_imag );

		return s;
	}
};

typedef long (*Unary)( CLZNumber*, CLZNumber* );

static std::string Of( Unary f, const char* szX, RoundingMode rm = RM_round_half_even, long lBase = 10 )
{
	Numbers		n;
	CLZNumber	t;

	t.SetRoundingMode( rm );

	long	rc = f( n( szX, lBase ), &t );

	return (rc == kNoError) ? Text( &t ) : Code( rc, &t );
}


/////////////////////////////////////////////////////////////////
//  Known values
/////////////////////////////////////////////////////////////////

static void TestKnownValues()
{
	Banner( "Known values, 36 places" );

	Check( "erf 1", Of( lzs_erf, "1" ), "0.842700792949714869341220635082609259" );
	Check( "erf -0.5", Of( lzs_erf, "-0.5" ), "-0.520499877813046537682746653891964529" );
	Check( "erfc 1", Of( lzs_erfc, "1" ), "0.157299207050285130658779364917390741" );
	Check( "erfc -1", Of( lzs_erfc, "-1" ), "1.842700792949714869341220635082609259" );
	Check( "Phi 1.96", Of( lzs_normal, "1.96" ), "0.975002104851779565863415730959162810" );
	Check( "Q 1.96", Of( lzs_normal_upper, "1.96" ), "0.024997895148220434136584269040837190" );
	Check( "phi 0", Of( lzs_normal_density, "0" ), "0.398942280401432677939946059934381868" );
	Check( "phi 1", Of( lzs_normal_density, "1" ), "0.241970724519143349797830192935560655" );
	Check( "Phi^-1 0.975", Of( lzs_normal_inverse, "0.975" ), "1.959963984540054235524594430520551528" );
	Check( "Phi^-1 0.025", Of( lzs_normal_inverse, "0.025" ), "-1.959963984540054235524594430520551528" );

	Banner( "Exact and far" );

	Check( "erf 0", Of( lzs_erf, "0" ), "0" );
	Check( "erfc 0", Of( lzs_erfc, "0" ), "1" );
	Check( "Phi 0", Of( lzs_normal, "0" ), "0.5" );
	Check( "Phi^-1 0.5", Of( lzs_normal_inverse, "0.5" ), "0" );
	Check( "erfc 30, half even", Of( lzs_erfc, "30" ), "0.000000000000000000000000000000000000" );
	Check( "erfc 30, ceiling", Of( lzs_erfc, "30", RM_round_ceiling ), "0.000000000000000000000000000000000001" );
	Check( "erf 30, floor", Of( lzs_erf, "30", RM_round_floor ), "0.999999999999999999999999999999999999" );
	Check( "erf -30", Of( lzs_erf, "-30" ), "-1.000000000000000000000000000000000000" );
	Check( "erfc -30, floor", Of( lzs_erfc, "-30", RM_round_floor ), "1.999999999999999999999999999999999999" );
	Check( "Phi -40, up", Of( lzs_normal, "-40", RM_round_up ), "0.000000000000000000000000000000000001" );
}


/////////////////////////////////////////////////////////////////
//  Exact answers and ties
/////////////////////////////////////////////////////////////////

static void TestExact()
{
	Banner( "Statistics, exact" );

	Numbers		n;
	auto		x = n.List( { "1", "2", "3", "4", "5" } );
	auto		y = n.List( { "2.1", "3.9", "6.2", "7.8", "10.1" } );
	CLZNumber	t, u;

	Check( "mean", Then( lzs_mean( x.data(), 5, &t ), [&] { return Text( &t ); } ), "code 0 3" );
	Check( "mean y", Then( lzs_mean( y.data(), 5, &t ), [&] { return Text( &t ); } ), "code 0 6.02" );
	Check( "sample variance", Then( lzs_variance( x.data(), 5, true, &t ), [&] { return Text( &t ); } ), "code 0 2.5" );
	Check( "population variance", Then( lzs_variance( x.data(), 5, false, &t ), [&] { return Text( &t ); } ), "code 0 2" );
	Check( "sample deviation", Then( lzs_deviation( x.data(), 5, true, &t ), [&] { return Text( &t ); } ),
		   "code 0 1.581138830084189665999446772216359267" );
	Check( "covariance", Then( lzs_covariance( y.data(), x.data(), 5, true, &t ), [&] { return Text( &t ); } ), "code 0 4.975" );

	long	rc = lzs_regression( y.data(), x.data(), 5, &t, &u );

	Check( "regression", Code( rc ) + " " + Text( &t ) + " " + Text( &u ), "code 0 1.99 0.05" );
	Check( "y-hat 6", Then( lzs_estimate_y( y.data(), x.data(), 5, n( "6" ), &t ), [&] { return Text( &t ); } ), "code 0 11.99" );
	Check( "x-hat 12", Then( lzs_estimate_x( y.data(), x.data(), 5, n( "12" ), &t ), [&] { return Text( &t ); } ),
		   "code 0 6.005025125628140703517587939698492462" );
	Check( "correlation", Then( lzs_correlation( y.data(), x.data(), 5, &t ), [&] { return Text( &t ); } ),
		   "code 0 0.998651755568965658978739518135637849" );

	auto	line = n.List( { "-1", "2", "5", "8" } );			// y = 3x - 1 at x = 0..3
	auto	xs = n.List( { "0", "1", "2", "3" } );

	lzs_regression( line.data(), xs.data(), 4, &t, &u );
	Check( "a line exactly", Text( &t ) + " " + Text( &u ), "3 -1" );
	lzs_correlation( line.data(), xs.data(), 4, &t );
	Check( "its correlation", Text( &t ), "1" );

	auto	w = n.List( { "1", "3" } );
	auto	v = n.List( { "10", "20" } );

	Check( "weighted mean", Then( lzs_weighted_mean( v.data(), w.data(), 2, &t ), [&] { return Text( &t ); } ), "code 0 17.5" );

	Banner( "Ties" );

	auto	tie = n.List( { "0", "0.000000000000000000000000000000000001" } );
	CLZNumber	even, up, down, odd;

	up.SetRoundingMode( RM_round_half_up );
	down.SetRoundingMode( RM_round_half_down );
	odd.SetRoundingMode( RM_round_half_odd );
	lzs_mean( tie.data(), 2, &even );
	lzs_mean( tie.data(), 2, &up );
	lzs_mean( tie.data(), 2, &down );
	lzs_mean( tie.data(), 2, &odd );
	Check( "half even", Text( &even ), "0.000000000000000000000000000000000000" );
	Check( "half up", Text( &up ), "0.000000000000000000000000000000000001" );
	Check( "half down", Text( &down ), "0.000000000000000000000000000000000000" );
	Check( "half odd", Text( &odd ), "0.000000000000000000000000000000000001" );

	// A half in base seven: 0.333... repeating, the last kept digit 3 odd...
	auto	seven = n.List( { "1", "0" }, 7 );

	lzs_mean( seven.data(), 2, &t );
	Check( "a half in base seven", Text( &t ), "0.333333333333333333333333333333333334" );

	Banner( "Matrices, exact" );

	Matrix		a( 3, 3, { "2", "-1", "0", "-1", "2", "-1", "0", "-1", "2" } );
	Matrix		inv( 3, 3 );
	CLZNumber	d;

	Check( "determinant", Then( lzm_determinant( &a.m, &d ), [&] { return Text( &d ); } ), "code 0 4" );
	Check( "inverse", Then( lzm_inverse( &a.m, &inv.m ), [&] { return inv.Text(); } ),
		   "code 0 0.75 0.5 0.25 / 0.5 1 0.5 / 0.25 0.5 0.75" );

	Matrix		b( 3, 1, { "1", "0", "1" } ), xsol( 3, 1 );

	Check( "solve", Then( lzm_solve( &a.m, &b.m, &xsol.m ), [&] { return xsol.Text(); } ), "code 0 1 / 1 / 1" );

	Matrix		p( 2, 2, { "0", "1", "1", "0" } );

	lzm_determinant( &p.m, &d );
	Check( "a swap's determinant", Text( &d ), "-1" );

	Matrix		r( 2, 3, { "1", "2", "3", "4", "5", "6" } ), rt( 3, 2 ), rr( 2, 2 );

	Check( "transpose", Then( lzm_transpose( &r.m, &rt.m ), [&] { return rt.Text(); } ), "code 0 1 4 / 2 5 / 3 6" );
	Check( "product", Then( lzm_multiply( &r.m, &rt.m, &rr.m ), [&] { return rr.Text(); } ), "code 0 14 32 / 32 77" );
	lzm_row_norm( &r.m, &d );
	Check( "row norm", Text( &d ), "15" );
	lzm_frobenius_norm( &r.m, &d );
	Check( "Frobenius norm", Text( &d ), "9.539392014169456491526215860232265403" );

	Matrix		sum( 2, 3 ), diff( 2, 3 ), scaled( 2, 3 );

	lzm_add( &r.m, &r.m, &sum.m );
	Check( "sum", sum.Text(), "2 4 6 / 8 10 12" );
	lzm_subtract( &r.m, &r.m, &diff.m );
	Check( "difference", diff.Text(), "0 0 0 / 0 0 0" );
	lzm_scale( &r.m, n( "0.5" ), &scaled.m );
	Check( "scaled", scaled.Text(), "0.5 1 1.5 / 2 2.5 3" );

	// In place: the target the operand...
	Matrix		ip( 2, 2, { "4", "7", "2", "6" } );

	Check( "inverse in place", Then( lzm_inverse( &ip.m, &ip.m ), [&] { return ip.Text(); } ), "code 0 0.6 -0.7 / -0.2 0.4" );
}


/////////////////////////////////////////////////////////////////
//  Refusals
/////////////////////////////////////////////////////////////////

static void TestRefusals()
{
	Banner( "Refusals" );

	Numbers		n;
	auto		one = n.List( { "5" } );
	auto		same = n.List( { "4", "4", "4" } );
	auto		ys = n.List( { "1", "2", "3" } );
	auto		level = n.List( { "7", "7", "7" } );
	CLZNumber	t, u;

	Check( "mean of none", Code( lzs_mean( nullptr, 0, &t ), &t ), "code 4 flagged" );
	Check( "sample of one", Code( lzs_variance( one.data(), 1, true, &t ), &t ), "code 4 flagged" );
	Check( "regression, x level", Code( lzs_regression( ys.data(), same.data(), 3, &t, &u ), &u ), "code 4 flagged" );
	Check( "correlation, y level", Code( lzs_correlation( level.data(), ys.data(), 3, &t ), &t ), "code 4 flagged" );
	Check( "x-hat, slope nought", Code( lzs_estimate_x( level.data(), ys.data(), 3, n( "1" ), &t ), &t ), "code 4 flagged" );
	Check( "regression, one target", Code( lzs_regression( ys.data(), ys.data(), 3, &t, &t ), &t ), "code 1 flagged" );
	Check( "null target", Code( lzs_mean( ys.data(), 3, nullptr ) ), "code 1" );

	CLZNumber	constant;

	constant.SetConstant();
	Check( "constant target", Code( lzs_mean( ys.data(), 3, &constant ) ), "code 2" );

	CLZNumber	nan;

	nan.SetFlag( kfQNaN );

	CLZNumber*	bad[] = { &nan };

	Check( "a not-a-number", Code( lzs_mean( bad, 1, &t ), &t ), "code 1 flagged" );

	Matrix	s( 2, 2, { "1", "2", "2", "4" } ), si( 2, 2 );

	Check( "singular inverse", Code( lzm_inverse( &s.m, &si.m ), si.e[ 0 ] ), "code 3 flagged" );

	Matrix	wide( 2, 3 ), wt( 2, 3 );

	Check( "not square", Code( lzm_inverse( &wide.m, &wt.m ), wt.e[ 0 ] ), "code 1 flagged" );

	Matrix	big( 17, 17 ), bt( 17, 17 );

	Check( "past 16", Code( lzm_transpose( &big.m, &bt.m ) ), "code 1" );

	Matrix	shape( 2, 2 ), wrong( 3, 2 );

	Check( "a target's shape", Code( lzm_transpose( &shape.m, &wrong.m ) ), "code 1" );

	CLZNumber	d;

	lzm_determinant( &s.m, &d );
	Check( "a singular determinant is nought", Text( &d ), "0" );

	Check( "Phi^-1 0", Of( lzs_normal_inverse, "0" ), "code 1 flagged" );
	Check( "Phi^-1 1", Of( lzs_normal_inverse, "1" ), "code 1 flagged" );
	Check( "Phi^-1 2", Of( lzs_normal_inverse, "2" ), "code 1 flagged" );
}


/////////////////////////////////////////////////////////////////
//  Bases
/////////////////////////////////////////////////////////////////

static void TestBases()
{
	Banner( "Bases" );

	Numbers		n;
	CLZNumber	t;

	// Base twelve writes ten and eleven D and E...
	auto	twelve = n.List( { "E", "1" }, 12 );

	lzs_mean( twelve.data(), 2, &t );
	Check( "mean in base twelve", Text( &t ) + " base " + std::to_string( t.m_lBase ), "6 base 12" );

	// A base-two value and a decimal one: the answer in base two, exactly...
	CLZNumber*	mixed[] = { n( "0.1", 2 ), n( "0.25" ) };

	lzs_mean( mixed, 2, &t );
	Check( "mixed bases", Text( &t ) + " base " + std::to_string( t.m_lBase ), "0.011 base 2" );

	Check( "erf in base sixteen", Of( lzs_erf, "1", RM_round_half_even, 16 ), Of( lzs_erf, "1", RM_round_half_even, 16 ) );

	Matrix	m( 2, 2 );

	m.e[ 0 ]->SetBase( 7, false );
	m.e[ 0 ]->Assign( "2" );
	m.e[ 3 ]->Assign( "3" );

	CLZNumber	d;

	lzm_determinant( &m.m, &d );
	Check( "a determinant in base seven", Text( &d ) + " base " + std::to_string( d.m_lBase ), "6 base 7" );
}


/////////////////////////////////////////////////////////////////
//  The root finder
/////////////////////////////////////////////////////////////////

// Counted from every thread, so atomic...
static std::atomic<long>	g_calls( 0 );

static long SquareLessTwo( void*, CLZNumber* x, CLZNumber* fx )
{
	CLZNumber	two( "2" ), x2;

	g_calls++;
	lz_multiply( x, x, &x2 );
	return lz_subtract( &x2, &two, fx );
}

static long CosineLessX( void*, CLZNumber* x, CLZNumber* fx )
{
	CLZNumber	c;

	lz_cosine( x, &c );
	return lz_subtract( &c, x, fx );
}

static long SquarePlusOne( void*, CLZNumber* x, CLZNumber* fx )
{
	CLZNumber	one( "1" ), x2;

	lz_multiply( x, x, &x2 );
	return lz_add( &x2, &one, fx );
}

static long LessOneAndAHalf( void*, CLZNumber* x, CLZNumber* fx )
{
	CLZNumber	h( "1.5" );

	return lz_subtract( x, &h, fx );
}

static long RootLessOne( void*, CLZNumber* x, CLZNumber* fx )
{
	CLZNumber	r, one( "1" );

	if ( x->IsNegative() )
		return kFailed;

	long	rc = lz_root_2( x, &r );

	return (rc != kNoError) ? rc : lz_subtract( &r, &one, fx );
}

static long Stops( void*, CLZNumber*, CLZNumber* )
{
	return 123;
}

// A context: the coefficient c of x^3 - c...
static long CubeLess( void* context, CLZNumber* x, CLZNumber* fx )
{
	CLZNumber	x3;

	lz_multiply( x, x, &x3 );
	lz_multiply( &x3, x, &x3 );
	return lz_subtract( &x3, static_cast<CLZNumber*>( context ), fx );
}

static std::string Solve( LZNFunction f, const char* g1, const char* g2, void* context = nullptr )
{
	Numbers		n;
	CLZNumber	root, previous, value;
	long		rc = lzn_solve( f, context, n( g1 ), n( g2 ), &root, &previous, &value );

	return Code( rc ) + " " + Text( &root );
}

static void TestSolve()
{
	Banner( "The root finder" );

	const char*	kRoot2 = "1.414213562373095048801688724209698079";

	g_calls = 0;
	Check( "x^2 - 2 from 1, 2", Solve( SquareLessTwo, "1", "2" ), std::string( "code 0 " ) + kRoot2 );
	Check( "in few steps", (g_calls < 40) ? "few" : std::to_string( g_calls.load() ), "few" );
	Check( "from 0, 0", Solve( SquareLessTwo, "0", "0" ), std::string( "code 0 " ) + kRoot2 );
	Check( "from -5, -5", Solve( SquareLessTwo, "-5", "-5" ), std::string( "code 0 -" ) + kRoot2 );
	Check( "cos x = x", Solve( CosineLessX, "0", "1" ), "code 0 0.739085133215160641655312087673873404" );
	Check( "a root found exactly", Solve( LessOneAndAHalf, "0", "10" ), "code 0 1.5" );

	CLZNumber	c( "0.001" );

	Check( "x^3 = 0.001", Solve( CubeLess, "5", "6", &c ), "code 0 0.100000000000000000000000000000000000" );
	Check( "no root", Solve( SquarePlusOne, "1", "2" ).substr( 0, 6 ), "code 7" );
	Check( "f with no value there", Solve( RootLessOne, "-4", "-2" ).substr( 0, 6 ), "code 7" );
	Check( "f with no value at first", Solve( RootLessOne, "-1", "4" ), "code 0 1.000000000000000000000000000000000000" );
	Check( "the host stops it", Solve( Stops, "0", "1" ), "code 123 0" );

	// No root: the best x found is written, and f there...
	Numbers		n;
	CLZNumber	root, previous, value;
	long		rc = lzn_solve( SquarePlusOne, nullptr, n( "1" ), n( "2" ), &root, &previous, &value );
	CLZNumber	one( "1" );

	Check( "no root writes the best", Code( rc ) + ((lz_compare( &value, &one ) >= 0) ? " f at least one" : " f below one"),
		   "code 7 f at least one" );

	// At 200 places...
	long	l_was = glWorkingPrecision;

	glWorkingPrecision = 200;
	Check( "x^2 - 2 at 200 places", Solve( SquareLessTwo, "1", "2" ).substr( 0, 60 ),
		   std::string( "code 0 1.414213562373095048801688724209698078569671875376948" ) );
	glWorkingPrecision = l_was;
}


/////////////////////////////////////////////////////////////////
//  Integrals
/////////////////////////////////////////////////////////////////

static long FourOverOnePlusSquare( void*, CLZNumber* x, CLZNumber* fx )
{
	CLZNumber	four( "4" ), one( "1" ), x2, d;

	lz_multiply( x, x, &x2 );
	lz_add( &x2, &one, &d );
	return lz_divide( &four, &d, fx );
}

static long OneOverRoot( void*, CLZNumber* x, CLZNumber* fx )
{
	CLZNumber	r, one( "1" );
	long		rc = lz_root_2( x, &r );

	return (rc != kNoError) ? rc : lz_divide( &one, &r, fx );
}

static long LogE( void*, CLZNumber* x, CLZNumber* fx )
{
	return lz_log_e( x, fx );
}

static long Cube( void*, CLZNumber* x, CLZNumber* fx )
{
	CLZNumber	x2;

	lz_multiply( x, x, &x2 );
	return lz_multiply( &x2, x, fx );
}

static std::string Integral( LZNFunction f, const char* a, const char* b, long places, std::string* pError = nullptr )
{
	Numbers		n;
	CLZNumber	value, error;
	long		rc = lzn_integrate( f, nullptr, n( a ), n( b ), places, &value, &error );

	if ( pError != nullptr )
		*pError = Text( &error );

	return Code( rc ) + " " + Text( &value );
}

static void TestIntegrals()
{
	Banner( "Integrals" );

	std::string	s_error;

	Check( "4 / (1 + x^2) over [0, 1]", Integral( FourOverOnePlusSquare, "0", "1", 36, &s_error ),
		   "code 0 3.141592653589793238462643383279502884" );
	Check( "its uncertainty", s_error, "0.000000000000000000000000000000000001" );
	Check( "1 / sqrt(x), singular at 0", Integral( OneOverRoot, "0", "1", 36 ), "code 0 2.000000000000000000000000000000000000" );
	Check( "ln x over [0, 1]", Integral( LogE, "0", "1", 36 ), "code 0 -1.000000000000000000000000000000000000" );
	Check( "reversed", Integral( Cube, "2", "-1", 36 ), "code 0 -3.750000000000000000000000000000000000" );
	{
		std::string	s_value = Integral( Cube, "1", "1", 36, &s_error );

		Check( "equal limits", s_value + " " + s_error, "code 0 0 0" );
	}
	Check( "the host stops it", Integral( Stops, "0", "1", 36 ), "code 123 0" );

	// To six places: the estimate within its uncertainty, which is small...
	Numbers		n;
	CLZNumber	value, error, pi, diff, limit( "0.000001" );

	lzn_integrate( FourOverOnePlusSquare, nullptr, n( "0" ), n( "1" ), 6, &value, &error );
	pi.Assign( "3.141592653589793238462643383279502884" );
	lz_subtract( &value, &pi, &diff );
	lz_abs( &diff );
	Check( "six places: within the uncertainty", (lz_compare( &diff, &error ) <= 0) ? "within" : "outside", "within" );
	Check( "six places: the uncertainty small", (lz_compare( &error, &limit ) < 0) ? "small" : Text( &error ), "small" );
}


/////////////////////////////////////////////////////////////////
//  Identities
/////////////////////////////////////////////////////////////////

static void TestIdentities()
{
	Banner( "Identities" );

	// det(AB) = det(A) det(B), exactly...
	Matrix		a( 3, 3, { "1.5", "-2", "0.25", "3", "1", "-1", "0.5", "4", "2" } );
	Matrix		b( 3, 3, { "2", "0", "1", "-1", "3", "0.5", "1", "1", "1" } );
	Matrix		ab( 3, 3 );
	CLZNumber	da, db, dab, prod;

	lzm_multiply( &a.m, &b.m, &ab.m );
	lzm_determinant( &a.m, &da );
	lzm_determinant( &b.m, &db );
	lzm_determinant( &ab.m, &dab );
	lz_multiply( &da, &db, &prod );
	Check( "det(AB) = det(A) det(B)", Text( &dab ), Text( &prod ) );

	// Solving against the identity is the inverse...
	Matrix		id( 3, 3, { "1", "0", "0", "0", "1", "0", "0", "0", "1" } );
	Matrix		s( 3, 3 ), inv( 3, 3 );

	lzm_solve( &a.m, &id.m, &s.m );
	lzm_inverse( &a.m, &inv.m );
	Check( "solve(A, I) = inverse(A)", s.Text(), inv.Text() );

	// A matrix whose inverse ends: A A^-1 exactly I...
	Matrix		u( 3, 3, { "1", "2", "3", "0", "1", "4", "0", "0", "1" } );
	Matrix		ui( 3, 3 ), uu( 3, 3 );

	lzm_inverse( &u.m, &ui.m );
	lzm_multiply( &u.m, &ui.m, &uu.m );
	Check( "A A^-1 = I", uu.Text(), "1 0 0 / 0 1 0 / 0 0 1" );

	// Transposed twice...
	Matrix		t1( 3, 3 ), t2( 3, 3 );

	lzm_transpose( &a.m, &t1.m );
	lzm_transpose( &t1.m, &t2.m );
	Check( "transposed twice", t2.Text(), a.Text() );

	// Odd and complementary, each correctly rounded...
	Check( "erf odd", Of( lzs_erf, "-0.7" ), "-" + Of( lzs_erf, "0.7" ) );
	Check( "Q(x) = Phi(-x)", Of( lzs_normal_upper, "0.3" ), Of( lzs_normal, "-0.3" ) );

	// The inverse undoes Phi to its last place...
	Numbers		n;
	CLZNumber	p, back;

	// Phi(1.25) is itself rounded, half a place out at most, and phi there is
	//	about 0.18: back within a few places of 1.25...
	CLZNumber	diff, near( "0.00000000000000000000000000000000001" ), exact( "1.25" );

	lzs_normal( n( "1.25" ), &p );
	lzs_normal_inverse( &p, &back );
	lz_subtract( &back, &exact, &diff );
	lz_abs( &diff );
	Check( "Phi^-1(Phi(1.25))", (lz_compare( &diff, &near ) < 0) ? "within 1e-35" : Text( &back ), "within 1e-35" );
}


/////////////////////////////////////////////////////////////////
//  Complex matrices
/////////////////////////////////////////////////////////////////

static void TestComplex()
{
	Banner( "Complex matrices" );

	CMatrix		a( 2, 2, { "1", "1", "2", "0", "0", "-1", "3", "2" } );
	CLZComplex	d;

	Check( "determinant", Then( lzm_determinant_complex( &a.m, &d ), [&] { return Text( &d.m_real ) + "," + Text( &d.m_imag ); } ),
		   "code 0 1,7" );

	CMatrix		inv( 2, 2 ), prod( 2, 2 );

	Check( "inverse", Then( lzm_inverse_complex( &a.m, &inv.m ), [&] { return inv.Text(); } ),
		   "code 0 0.34,-0.38 -0.04,0.28 / 0.14,0.02 0.16,-0.12" );
	lzm_multiply_complex( &a.m, &inv.m, &prod.m );
	Check( "A A^-1", prod.Text(), "1,0 0,0 / 0,0 1,0" );

	CMatrix		h( 2, 2 );

	lzm_conjugate_transpose( &a.m, &h.m );
	Check( "conjugate transpose", h.Text(), "1,-1 0,1 / 2,0 3,-2" );

	CLZNumber	norm;

	lzm_row_norm_complex( &a.m, &norm );
	Check( "row norm", Text( &norm ), "4.605551275463989293119221267470495946" );
	lzm_frobenius_norm_complex( &a.m, &norm );
	Check( "Frobenius norm", Text( &norm ), "4.472135954999579392818347337462552471" );

	// 3 + 4i alone: its row norm exactly five...
	CMatrix		pythagoras( 1, 1, { "3", "4" } );

	lzm_row_norm_complex( &pythagoras.m, &norm );
	Check( "|3 + 4i|", Text( &norm ), "5" );

	CMatrix		singular( 2, 2, { "1", "1", "2", "2", "1", "1", "2", "2" } ), si( 2, 2 );

	Check( "singular", Code( lzm_inverse_complex( &singular.m, &si.m ) ), "code 3" );
}


/////////////////////////////////////////////////////////////////
//  Threads
/////////////////////////////////////////////////////////////////

static std::string Work( long lSeed )
{
	std::string	s_out;
	Numbers		n;

	for ( long i = 0; i < 6; i++ )
	{
		std::string	sx = std::to_string( (i + 1) * (lSeed + 3) ) + "." + std::to_string( i * 7 + lSeed );
		CLZNumber	t;

		lzs_erf( n( ("0." + std::to_string( i + lSeed )).c_str() ), &t );
		s_out += Text( &t ) + " ";

		auto	xs = n.List( { "1", "2.5", sx.c_str() } );

		lzs_deviation( xs.data(), 3, true, &t );
		s_out += Text( &t ) + " ";

		Matrix	m( 2, 2, { sx.c_str(), "1", "2", "3" } ), mi( 2, 2 );

		lzm_inverse( &m.m, &mi.m );
		s_out += mi.Text() + " ";
		s_out += Solve( SquareLessTwo, "1", sx.c_str() ) + " ";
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

	TestKnownValues();
	TestExact();
	TestRefusals();
	TestBases();
	TestSolve();
	TestIntegrals();
	TestIdentities();
	TestComplex();
	TestThreads();

	lzu_takedown();

	printf( "\n%ld passed, %ld failed\n%s\n", g_passed, g_failed, (g_failed == 0) ? "passed" : "FAILED" );
	return (g_failed == 0) ? 0 : 1;
}

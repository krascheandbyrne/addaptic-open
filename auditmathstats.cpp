/////////////////////////////////////////////////////////////////
//
//	auditmathstats.cpp
//
//	Part of Addaptic
//
//	Copyright (c) 2026 by Krasche & Byrne LLC
//	Released under the MIT License; see LICENSE.
//	SPDX-License-Identifier: MIT
//
/////////////////////////////////////////////////////////////////

/*
	The driver auditmathstats.py talks to: one case a line on standard
	input, one answer a line on standard output.

		<fn> <base> <places> <mode> <args...>

	Values are written in the base, as the engine reads them; a complex
	value is its parts joined by a semicolon. mode is a RoundingMode's
	number. The answer is the target's string, several separated by spaces
	(a complex one's parts by a semicolon), or ERR and the code.

		mean, wmean		n x...  [w...]
		var, sd			sample n x...
		cov				sample n y... x...
		reg, corr		n y... x...
		esty, estx		n y... x... given
		erf, erfc, phi, Phi, Q, Phiinv	x
		det, inv, tr, rown, frob		r c a...
		solve, mul, add, sub			r c a...  r c b...
		scale							r c a...  x
	and the same matrix functions with c in front for complex ones, and
	ctrc for the conjugate transpose.
*/

#include "LZMathStats.h"

#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace
{

long	gBase = 10;

std::string text_of( CLZNumber* p )
{
	char*		cp = p->GetStringRep();
	std::string	s = cp;

	free( cp );
	return s;
}

CLZNumber* make( const std::string& s, std::vector<std::unique_ptr<CLZNumber>>& keep )
{
	keep.push_back( std::make_unique<CLZNumber>() );

	CLZNumber*	p = keep.back().get();

	p->SetBase( gBase, false );
	p->Assign( s.c_str() );
	return p;
}

CLZComplex* make_complex( const std::string& s, std::vector<std::unique_ptr<CLZComplex>>& keep )
{
	keep.push_back( std::make_unique<CLZComplex>() );

	CLZComplex*	p = keep.back().get();
	size_t		semi = s.find( ';' );

	p->m_real.SetBase( gBase, false );
	p->m_imag.SetBase( gBase, false );
	p->m_real.Assign( s.substr( 0, semi ).c_str() );
	p->m_imag.Assign( s.substr( semi + 1 ).c_str() );
	return p;
}

void target_mode( CLZNumber* t, long lMode )
{
	t->SetBase( gBase, false );
	t->SetRoundingMode( static_cast<RoundingMode>( lMode ) );
}

}	// namespace

int main()
{
	lzu_setup();

	std::string	line;

	while ( std::getline( std::cin, line ) )
	{
		std::istringstream	in( line );
		std::string			fn;
		long				l_places = 0, l_mode = 0;

		in >> fn >> gBase >> l_places >> l_mode;
		glWorkingPrecision = l_places;

		std::vector<std::unique_ptr<CLZNumber>>		keep;
		std::vector<std::unique_ptr<CLZComplex>>	keepC;
		std::vector<CLZNumber*>						answers;
		std::vector<CLZComplex*>					answersC;
		long										rc = kNoError;

		auto	word = [&]() { std::string w; in >> w; return w; };
		auto	number = [&]() { return make( word(), keep ); };
		auto	list = [&]( long n ) { std::vector<CLZNumber*> v; for ( long i = 0; i < n; i++ ) v.push_back( number() ); return v; };
		auto	target = [&]() { CLZNumber* t = make( "0", keep ); target_mode( t, l_mode ); return t; };
		auto	ctarget = [&]() { CLZComplex* t = make_complex( "0;0", keepC ); target_mode( &t->m_real, l_mode ); target_mode( &t->m_imag, l_mode ); return t; };

		struct RealMatrix { std::vector<CLZNumber*> e; LZMatrix m; };
		struct ComplexMatrix { std::vector<CLZComplex*> e; LZCMatrix m; };
		std::vector<std::unique_ptr<RealMatrix>>	mats;
		std::vector<std::unique_ptr<ComplexMatrix>>	cmats;

		auto	matrix = [&]() -> LZMatrix* {
			long r = std::atol( word().c_str() ), c = std::atol( word().c_str() );
			mats.push_back( std::make_unique<RealMatrix>() );
			RealMatrix& m = *mats.back();
			for ( long i = 0; i < r * c; i++ ) m.e.push_back( number() );
			m.m = { r, c, m.e.data() };
			return &m.m; };
		auto	tmatrix = [&]( long r, long c ) -> LZMatrix* {
			mats.push_back( std::make_unique<RealMatrix>() );
			RealMatrix& m = *mats.back();
			for ( long i = 0; i < r * c; i++ ) { m.e.push_back( target() ); answers.push_back( m.e.back() ); }
			m.m = { r, c, m.e.data() };
			return &m.m; };
		auto	cmatrix = [&]() -> LZCMatrix* {
			long r = std::atol( word().c_str() ), c = std::atol( word().c_str() );
			cmats.push_back( std::make_unique<ComplexMatrix>() );
			ComplexMatrix& m = *cmats.back();
			for ( long i = 0; i < r * c; i++ ) m.e.push_back( make_complex( word(), keepC ) );
			m.m = { r, c, m.e.data() };
			return &m.m; };
		auto	ctmatrix = [&]( long r, long c ) -> LZCMatrix* {
			cmats.push_back( std::make_unique<ComplexMatrix>() );
			ComplexMatrix& m = *cmats.back();
			for ( long i = 0; i < r * c; i++ ) { m.e.push_back( ctarget() ); answersC.push_back( m.e.back() ); }
			m.m = { r, c, m.e.data() };
			return &m.m; };

		if ( fn == "mean" || fn == "wmean" )
		{
			long	n = std::atol( word().c_str() );
			auto	x = list( n );
			auto	t = target();

			answers.push_back( t );

			if ( fn == "mean" )
				rc = lzs_mean( x.data(), n, t );
			else
			{
				auto	w = list( n );

				rc = lzs_weighted_mean( x.data(), w.data(), n, t );
			}
		}
		else if ( fn == "var" || fn == "sd" )
		{
			bool	b_sample = word() == "1";
			long	n = std::atol( word().c_str() );
			auto	x = list( n );
			auto	t = target();

			answers.push_back( t );
			rc = (fn == "var") ? lzs_variance( x.data(), n, b_sample, t ) : lzs_deviation( x.data(), n, b_sample, t );
		}
		else if ( fn == "cov" )
		{
			bool	b_sample = word() == "1";
			long	n = std::atol( word().c_str() );
			auto	y = list( n );
			auto	x = list( n );
			auto	t = target();

			answers.push_back( t );
			rc = lzs_covariance( y.data(), x.data(), n, b_sample, t );
		}
		else if ( fn == "reg" || fn == "corr" || fn == "esty" || fn == "estx" )
		{
			long	n = std::atol( word().c_str() );
			auto	y = list( n );
			auto	x = list( n );
			auto	t = target();

			answers.push_back( t );

			if ( fn == "reg" )
			{
				auto	u = target();

				answers.push_back( u );
				rc = lzs_regression( y.data(), x.data(), n, t, u );
			}
			else if ( fn == "corr" )
				rc = lzs_correlation( y.data(), x.data(), n, t );
			else if ( fn == "esty" )
				rc = lzs_estimate_y( y.data(), x.data(), n, number(), t );
			else
				rc = lzs_estimate_x( y.data(), x.data(), n, number(), t );
		}
		else if ( fn == "erf" || fn == "erfc" || fn == "phi" || fn == "Phi" || fn == "Q" || fn == "Phiinv" )
		{
			CLZNumber*	x = number();
			CLZNumber*	t = target();

			answers.push_back( t );

			if ( fn == "erf" )			rc = lzs_erf( x, t );
			else if ( fn == "erfc" )	rc = lzs_erfc( x, t );
			else if ( fn == "phi" )		rc = lzs_normal_density( x, t );
			else if ( fn == "Phi" )		rc = lzs_normal( x, t );
			else if ( fn == "Q" )		rc = lzs_normal_upper( x, t );
			else						rc = lzs_normal_inverse( x, t );
		}
		else if ( fn == "det" || fn == "rown" || fn == "frob" )
		{
			LZMatrix*	a = matrix();
			CLZNumber*	t = target();

			answers.push_back( t );

			if ( fn == "det" )			rc = lzm_determinant( a, t );
			else if ( fn == "rown" )	rc = lzm_row_norm( a, t );
			else						rc = lzm_frobenius_norm( a, t );
		}
		else if ( fn == "inv" )
		{
			LZMatrix*	a = matrix();

			rc = lzm_inverse( a, tmatrix( a->rows, a->columns ) );
		}
		else if ( fn == "tr" )
		{
			LZMatrix*	a = matrix();

			rc = lzm_transpose( a, tmatrix( a->columns, a->rows ) );
		}
		else if ( fn == "solve" || fn == "mul" || fn == "add" || fn == "sub" )
		{
			LZMatrix*	a = matrix();
			LZMatrix*	b = matrix();

			if ( fn == "solve" )	rc = lzm_solve( a, b, tmatrix( b->rows, b->columns ) );
			else if ( fn == "mul" )	rc = lzm_multiply( a, b, tmatrix( a->rows, b->columns ) );
			else if ( fn == "add" )	rc = lzm_add( a, b, tmatrix( a->rows, a->columns ) );
			else					rc = lzm_subtract( a, b, tmatrix( a->rows, a->columns ) );
		}
		else if ( fn == "scale" )
		{
			LZMatrix*	a = matrix();

			rc = lzm_scale( a, number(), tmatrix( a->rows, a->columns ) );
		}
		else if ( fn == "cdet" )
		{
			LZCMatrix*	a = cmatrix();
			CLZComplex*	t = ctarget();

			answersC.push_back( t );
			rc = lzm_determinant_complex( a, t );
		}
		else if ( fn == "crown" || fn == "cfrob" )
		{
			LZCMatrix*	a = cmatrix();
			CLZNumber*	t = target();

			answers.push_back( t );
			rc = (fn == "crown") ? lzm_row_norm_complex( a, t ) : lzm_frobenius_norm_complex( a, t );
		}
		else if ( fn == "cinv" )
		{
			LZCMatrix*	a = cmatrix();

			rc = lzm_inverse_complex( a, ctmatrix( a->rows, a->columns ) );
		}
		else if ( fn == "ctr" || fn == "ctrc" )
		{
			LZCMatrix*	a = cmatrix();
			LZCMatrix*	t = ctmatrix( a->columns, a->rows );

			rc = (fn == "ctr") ? lzm_transpose_complex( a, t ) : lzm_conjugate_transpose( a, t );
		}
		else if ( fn == "csolve" || fn == "cmul" || fn == "cadd" || fn == "csub" )
		{
			LZCMatrix*	a = cmatrix();
			LZCMatrix*	b = cmatrix();

			if ( fn == "csolve" )		rc = lzm_solve_complex( a, b, ctmatrix( b->rows, b->columns ) );
			else if ( fn == "cmul" )	rc = lzm_multiply_complex( a, b, ctmatrix( a->rows, b->columns ) );
			else if ( fn == "cadd" )	rc = lzm_add_complex( a, b, ctmatrix( a->rows, a->columns ) );
			else						rc = lzm_subtract_complex( a, b, ctmatrix( a->rows, a->columns ) );
		}
		else if ( fn == "cscale" )
		{
			LZCMatrix*	a = cmatrix();

			rc = lzm_scale_complex( a, make_complex( word(), keepC ), ctmatrix( a->rows, a->columns ) );
		}
		else
		{
			std::cout << "ERR unknown" << std::endl;
			continue;
		}

		if ( rc != kNoError )
		{
			std::cout << "ERR " << rc << std::endl;
			continue;
		}

		std::string	out;

		for ( CLZNumber* t : answers )
			out += (out.empty() ? "" : " ") + text_of( t );

		for ( CLZComplex* t : answersC )
			out += (out.empty() ? "" : " ") + text_of( &t->m_real ) + ";" + text_of( &t->m_imag );

		std::cout << out << std::endl;
	}

	lzu_takedown();
	return 0;
}

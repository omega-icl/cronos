// DAESLV_quadeval.cpp -- what the quadrature integrands cost to evaluate, on a model with many parameters.
// ====================================================================================================================
//   dx/dt = -k x,  x(0) = 1,  k = ( p_1 + ... + p_N ) / N,  N = 200 parameters, t in [0,1]:  x = exp( -k t )
//   F0 = int_0^1 x dt   = ( 1 - exp( -k ) ) / k           dF0/dp_j = ( k exp( -k ) - ( 1 - exp( -k ) ) ) / k^2 / N
//   F1 = int_0^1 x^2 dt = ( 1 - exp( -2k ) ) / ( 2k )     dF1/dp_j = ( 2k exp( -2k ) - ( 1 - exp( -2k ) ) ) / ( 2 k^2 ) / N
// An integral output is a quadrature, whose integrand IDAS asks for at every step (IDQUAD__).  It was evaluated by the
// FFGraph::eval that builds the subgraph of the integrands and the map from the variables to their values at EVERY
// call -- the rows and their Jacobians have had both kept since October.  With N parameters that is N heap blocks an
// evaluation: a third of a solve at N = 402 on a network model (11 Dec 2026).
//     1  values, forward and adjoint gradients == closed form
//     2  the heap blocks that a repeated solve allocates (operator new counted): fewer than 20 a parameter

#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <new>
#include <string>
#include <vector>
#include "ffde.hpp"

// every allocation of the program is counted
static std::atomic<long long> nalloc{ 0 };
void* operator new( std::size_t n ){ void* p = std::malloc( n? n: 1 ); if( !p ) throw std::bad_alloc(); ++nalloc; return p; }
void operator delete( void* p ) noexcept { std::free( p ); }
void operator delete( void* p, std::size_t ) noexcept { std::free( p ); }

using namespace mc;
static int npass = 0, nfail = 0;
static void check( bool c, std::string const& w ){ std::printf( "  %s  %s\n", c? "PASS": "FAIL", w.c_str() ); c? ++npass: ++nfail; }
static std::string num( double v ){ char b[32]; std::snprintf( b, sizeof b, "%.2e", v ); return b; }

int main()
{
  std::printf( "================================================================\n"
               "  DAESLV_quadeval: the quadrature integrands, 200 parameters\n"
               "================================================================\n" );
  size_t const N = 200;
  FFGraph G;  DAESLV_IDAS I( &G );  FFPartial OpP;  FFIntegral OpI;
  FFVar t = G.add_var( "t" ), x = G.add_var( "x(t)" );
  std::vector<FFVar> p;  for( size_t j = 0; j < N; ++j ) p.push_back( G.add_var( "p" + std::to_string( j ) ) );
  I.add_domain( t, FFDom( 0., 1., 1 ) );  I.set_evolution_domain( t );
  I.add_state( x, {t} );  for( auto const& v : p ) I.add_input( v );
  FFVar k = 0.;  for( auto const& v : p ) k += v;
  k = k/(double)N;
  I.add_equation( OpP( x, t ) + k*x, {t}, {FFDom::ALL - FFDom::LB}, FFModel::EqnOptions( FFModel::EqnRole::INTERIOR, 0 ) );
  I.add_equation( x - 1.,            {t}, {FFDom::LB},              FFModel::EqnOptions( FFModel::EqnRole::INITIAL,  0 ) );
  I.add_output( OpI( std::vector<FFVar>{ x },        { t } )[0] );
  I.add_output( OpI( std::vector<FFVar>{ sqr( x ) }, { t } )[0] );
  I.options.SOLVE.VERBOSE = false;
  I.options.SOLVE.ATOL = I.options.SOLVE.ATOLS = I.options.SOLVE.ATOLB = 1e-11;
  I.options.SOLVE.RTOL = I.options.SOLVE.RTOLS = I.options.SOLVE.RTOLB = 1e-11;
  bool const ok = I.setup();
  check( ok && I.nf() == 2 && I.np() == N, "0 sets up: 2 functions, " + std::to_string( N ) + " parameters" );
  if( !ok ){ std::printf( "  %s\n", I.extract_error().c_str() ); return 1; }

  std::vector<double> Q( N );  double K = 0.;
  for( size_t j = 0; j < N; ++j ){ double const v = 0.8 + 0.4*std::sin( 1.3*j );  Q[ I.parameter_index( p[j] )[0] ] = v;  K += v/N; }
  double const F0 = ( 1. - std::exp( -K ) )/K, F1 = ( 1. - std::exp( -2.*K ) )/( 2.*K );
  double const d0 = ( K*std::exp( -K ) - ( 1. - std::exp( -K ) ) )/( K*K )/N, d1 = ( 2.*K*std::exp( -2.*K ) - ( 1. - std::exp( -2.*K ) ) )/( 2.*K*K )/N;

  bool const of = I.solve_fsens( Q ) == DAESLV_IDAS::STATUS::NORMAL;  auto const F = I.val_function();  auto const Gf = I.val_function_gradient();
  bool const oa = I.solve_asens( Q ) == DAESLV_IDAS::STATUS::NORMAL;  auto const Ga = I.val_function_gradient();
  check( of && oa, "0 solve_fsens and solve_asens return NORMAL" );
  if( !( of && oa ) ) return 1;
  double const eF = std::max( std::fabs( F[0] - F0 ), std::fabs( F[1] - F1 ) );
  double ef = 0., ea = 0.;
  for( size_t i = 0; i < N; ++i ){
    ef = std::max( ef, std::max( std::fabs( Gf[i][0] - d0 ), std::fabs( Gf[i][1] - d1 ) ) );
    ea = std::max( ea, std::max( std::fabs( Ga[i][0] - d0 ), std::fabs( Ga[i][1] - d1 ) ) );
  }
  check( eF < 1e-9,    "1 int x dt and int x^2 dt == closed form (" + num( eF ) + ")" );
  double const tol = 1e-7*std::min( std::fabs( d0 ), std::fabs( d1 ) );
  check( ef < tol, "1 FORWARD gradient == closed form, " + std::to_string( N ) + " parameters (" + num( ef ) + " on entries of " + num( std::fabs( d0 ) ) + ")" );
  check( ea < tol, "1 ADJOINT gradient == closed form, " + std::to_string( N ) + " parameters (" + num( ea ) + ")" );

  I.solve( Q );
  long long const n0 = nalloc.load();
  I.solve( Q );
  long long const n1 = nalloc.load() - n0;
  check( n1 < 20*(long long)N, "2 a repeated solve allocates fewer than 20 heap blocks a parameter (" + std::to_string( n1 ) + " blocks, "
         + std::to_string( n1/(long long)N ) + " a parameter)" );

  std::printf( "\n  DAESLV_quadeval: %d passed, %d failed -- %s\n", npass, nfail, nfail? "FAILURES": "ALL PASS" );
  return nfail? 1: 0;
}

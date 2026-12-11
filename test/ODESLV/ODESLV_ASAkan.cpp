// ODESLV_ASAkan.cpp -- adjoint sensitivities with a network as the right-hand side: many parameters, few functions.
// ====================================================================================================================
//   dx/dt = KAN( x; W ),  x(0) = ( a, b ),  t in [0,1]:  a Kolmogorov-Arnold network of 2 inputs, a hidden layer of 4
//   nodes and 2 outputs, 3 ReLU terms an edge -- 176 parameters W (mc::KANFit, the operation mc::FFKANFit); the
//   parameters of the model are W, a and b.
//   F0 = sum_k ( ( x1 - d1 )^2 + ( x2 - d2 )^2 )( t_k ),  t_k = 0.25, 0.5, 0.75, 1      a misfit to four samples
//   F1 = ( x1 x2 )( 0 ) + x1( 1 )                          a term at the initial time: the chain through x(0)
//   F2 = ( x1 x2 )( 0 ) = a b                              that term alone: dF2/da = b, dF2/db = a, dF2/dW = 0
// The gradient of a function in every parameter is ONE backward integration, whose right-hand side and quadrature are
// the gradients of the Hamiltonian lambda . f in the states and in the parameters.  Those are gradients of ONE function:
// taken backward (FFGraph::BAD), one reverse sweep gives them whatever the number of parameters, and an operation that
// has an adjoint inserts it (KANFit::Options::ADJOINT: AdjKANFit, one pass through the network) rather than its
// Jacobian (GradKANFit).  They were taken forward, the Jacobian of the network in every parameter at each evaluation:
// with 896 parameters, a backward integration 4 times as long (10 Dec 2026).
//     1  adjoint gradient == forward sensitivities, every parameter, every function: two derivations that share
//        neither the sensitivity equations nor the derivative of the network (its Jacobian forward, its adjoint backward)
//     2  F2: forward and adjoint gradients == closed form.  The FORWARD one was wrong (0 for both, on a first solve):
//        the derivative of a function at the initial time was evaluated before the states were loaded, so a term
//        there that is nonlinear in the states lost its sensitivity -- found by check 1 on F1, 10 Dec 2026
//     3  CENSUS of the operations of the adjoint quadrature of each backward problem: the adjoint of the network, and
//        no Jacobian of it
//     4  the heap blocks that a repeated solve allocates (operator new counted): fewer than 50 a parameter.  Every
//        evaluation of the right-hand side built the map from the variables to their values again, a block for each
//        of them -- 256 blocks a parameter in a solve here, and with 448 parameters 1216, half of the time of a solve
//     (the times of a forward and of an adjoint solve are printed, not checked; no finite differences: the network is
//     piecewise linear, and differences of the solve are no better than 1e-4 on it)
// Usage: ODESLV_ASAkan [NH [R]] -- NH hidden nodes (4) and R terms an edge (3): 4 NH ( 2 + 3 R ) parameters, to see the
// times with a larger network.

#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <new>
#include <string>
#include <vector>
#include "ffde.hpp"
#include "kanfit.hpp"

// every allocation of the program is counted
static std::atomic<long long> nalloc{ 0 };
void* operator new( std::size_t n ){ void* p = std::malloc( n? n: 1 ); if( !p ) throw std::bad_alloc(); ++nalloc; return p; }
void operator delete( void* p ) noexcept { std::free( p ); }
void operator delete( void* p, std::size_t ) noexcept { std::free( p ); }

using namespace mc;
static int npass = 0, nfail = 0;
static void check( bool c, std::string const& w ){ std::printf( "  %s  %s\n", c? "PASS": "FAIL", w.c_str() ); c? ++npass: ++nfail; }
static std::string num( double v ){ char b[32]; std::snprintf( b, sizeof b, "%.2e", v ); return b; }

//! @brief The solver, with a count of the operations of a kind in the adjoint quadrature of backward problem @p ifct
//! (the subgraph that the backward integration evaluates: after solve_asens, that of the first stage).
struct Solver : ODESLVS_CVODES
{
  explicit Solver( FFGraph* dag ){ FFModel::set( dag ); }
  size_t count( unsigned const ifct, std::string const& kind ) const
    { size_t n = 0;
      if( ifct < _opSAQUAD.size() ) for( auto const* op : _opSAQUAD[ifct].l_op ) if( op && op->name().rfind( kind, 0 ) == 0 ) ++n;
      return n; }
  size_t size( unsigned const ifct ) const { return ifct < _opSAQUAD.size()? _opSAQUAD[ifct].l_op.size(): 0; }
};

int main( int argc, char** argv )
{
  size_t const NH = argc > 1? std::strtoul( argv[1], nullptr, 10 ): 4, NR = argc > 2? std::strtoul( argv[2], nullptr, 10 ): 3;
  std::printf( "================================================================\n"
               "  ODESLV_ASAkan: adjoint sensitivities, a KANFit right-hand side\n"
               "================================================================\n" );
  KANFit<> KF( 2, { { NH, NR }, { 2, NR } } );
  KF.options.ADJOINT = true;                    // backward differentiation inserts the adjoint of the network
  size_t const NW = KF.nwei();
  std::vector<double> const W0 = KF.initial( { -1., -1. }, { 1., 1. }, 0 );

  FFGraph G;  Solver I( &G );  FFPartial OpP;  FFEval OpE;  FFKANFit<> OpK;
  FFVar t = G.add_var( "t" ), x1 = G.add_var( "x1(t)" ), x2 = G.add_var( "x2(t)" ), a = G.add_var( "a" ), b = G.add_var( "b" );
  std::vector<FFVar> W;  for( size_t j = 0; j < NW; ++j ) W.push_back( G.add_var( "W" + std::to_string( j ) ) );
  I.add_domain( t, FFDom( 0., 1., 1 ) );  I.set_evolution_domain( t );
  I.add_state( x1, {t} );  I.add_state( x2, {t} );
  for( auto const& w : W ) I.add_input( w );
  I.add_input( a );  I.add_input( b );
  std::vector<FFVar> const F = OpK( std::vector<FFVar>{ x1, x2 }, W, &KF );
  int const T_INT = FFDom::ALL - FFDom::LB;
  I.add_equation( OpP( x1, t ) - F[0], {t}, {T_INT},     FFModel::EqnOptions( FFModel::EqnRole::INTERIOR, 0 ) );
  I.add_equation( OpP( x2, t ) - F[1], {t}, {T_INT},     FFModel::EqnOptions( FFModel::EqnRole::INTERIOR, 0 ) );
  I.add_equation( x1 - a,              {t}, {FFDom::LB}, FFModel::EqnOptions( FFModel::EqnRole::INITIAL,  0 ) );
  I.add_equation( x2 - b,              {t}, {FFDom::LB}, FFModel::EqnOptions( FFModel::EqnRole::INITIAL,  0 ) );
  double const d1[4] = { 0.45, 0.35, 0.30, 0.20 }, d2[4] = { -0.25, -0.20, -0.10, -0.05 };
  FFVar F0 = 0.;
  for( unsigned k = 0; k < 4; ++k ) F0 += OpE( sqr( x1 - d1[k] ) + sqr( x2 - d2[k] ), t, 0.25*( k + 1 ) );
  I.add_output( F0 );
  I.add_output( OpE( x1*x2, t, 0. ) + OpE( x1, t, 1. ) );
  I.add_output( OpE( x1*x2, t, 0. ) );
  I.options.SOLVE.VERBOSE = false;
  I.options.SOLVE.ATOL = I.options.SOLVE.ATOLS = I.options.SOLVE.ATOLB = 1e-11;
  I.options.SOLVE.RTOL = I.options.SOLVE.RTOLS = I.options.SOLVE.RTOLB = 1e-11;
  bool const ok = I.setup();
  check( ok && I.nf() == 3 && I.np() == NW + 2, "0 sets up: 3 functions, " + std::to_string( NW + 2 ) + " parameters" );
  if( !ok ){ std::printf( "  %s\n", I.extract_error().c_str() ); return 1; }

  size_t const np = I.np();
  std::vector<double> Q( np );
  for( size_t j = 0; j < NW; ++j ) Q[ I.parameter_index( W[j] )[0] ] = W0[j];
  double const A0 = 0.5, B0 = -0.2;
  size_t const ia = I.parameter_index( a )[0], ib = I.parameter_index( b )[0];  Q[ia] = A0;  Q[ib] = B0;

  auto clock = []{ return std::chrono::steady_clock::now(); };
  auto secs  = []( std::chrono::steady_clock::time_point const& t0 ){ return std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count(); };
  auto t0 = clock();  bool const os = I.solve( Q ) == ODESLVS_CVODES::STATUS::NORMAL;        double const ts = secs( t0 );
  t0 = clock();       bool const of = I.solve_fsens( Q ) == ODESLVS_CVODES::STATUS::NORMAL;  double const tf = secs( t0 );
  auto const Fv = I.val_function();  auto const Gf = I.val_function_gradient();
  t0 = clock();       bool const oa = I.solve_asens( Q ) == ODESLVS_CVODES::STATUS::NORMAL;  double const ta = secs( t0 );
  auto const Ga = I.val_function_gradient();
  check( os && of && oa, "0 solve, solve_fsens and solve_asens return NORMAL" );
  if( !( os && of && oa ) ) return 1;
  std::printf( "      F = ( %.10f, %.10f, %.10f );  solve %.4f s, forward sensitivities (%zu directions) %.4f s, adjoint %.4f s\n", Fv[0], Fv[1], Fv[2], ts, np, tf, ta );

  // 1. adjoint == forward, every parameter and every function
  for( unsigned f = 0; f < 3; ++f ){
    double e = 0., g = 0.;
    for( size_t i = 0; i < np; ++i ){ e = std::max( e, std::fabs( Ga[i][f] - Gf[i][f] ) ); g = std::max( g, std::fabs( Gf[i][f] ) ); }
    check( e <= 1e-7*std::max( 1., g ), "1 F" + std::to_string( f ) + ": adjoint gradient == forward sensitivities, " + std::to_string( np )
           + " parameters (largest difference " + num( e ) + ", largest entry " + num( g ) + ")" );
  }

  // 2. F2 = a b: closed form
  { double ef = std::fabs( Fv[2] - A0*B0 ), ea = 0.;
    for( size_t i = 0; i < np; ++i ){
      double const d = ( i == ia? B0: i == ib? A0: 0. );
      ef = std::max( ef, std::fabs( Gf[i][2] - d ) );  ea = std::max( ea, std::fabs( Ga[i][2] - d ) );
    }
    check( ef < 1e-9, "2 F2 = ( x1 x2 )( 0 ): value and FORWARD gradient == closed form (" + num( ef ) + ")" );
    check( ea < 1e-9, "2 F2 = ( x1 x2 )( 0 ): ADJOINT gradient == closed form (" + num( ea ) + ")" );
  }

  // 3. what the backward integration evaluates for its quadrature
  for( unsigned f = 0; f < 3; ++f ){
    size_t const nadj = I.count( f, "AdjKANFit" ), njac = I.count( f, "GradKANFit" );
    check( nadj >= 1 && njac == 0, "3 F" + std::to_string( f ) + ": the adjoint quadrature holds the adjoint of the network and no Jacobian of it ("
           + std::to_string( nadj ) + " AdjKANFit, " + std::to_string( njac ) + " GradKANFit, " + std::to_string( I.size( f ) ) + " operations)" );
  }

  // 4. what a solve allocates, once the solver has solved before
  { long long const n0 = nalloc.load();
    I.solve( Q );
    long long const n1 = nalloc.load() - n0;
    check( n1 < 50*(long long)np, "4 a repeated solve allocates fewer than 50 heap blocks a parameter (" + std::to_string( n1 ) + " blocks, "
           + std::to_string( n1/(long long)np ) + " a parameter)" );
  }

  std::printf( "\n  ODESLV_ASAkan: %d passed, %d failed -- %s\n", npass, nfail, nfail? "FAILURES": "ALL PASS" );
  return nfail? 1: 0;
}

// ODESLV_STAGEends.cpp -- what the sensitivities read at the END of a stage, in ODESLV and in DAESLV alike.
// ====================================================================================================================
//   dx/dt = -K x,  x(0) = a,  x(0.5+) = d x(0.5-);   K = k + ( p_1 + ... + p_N )/N,  N = 100
//       x(t) = a e^{-K t}  before 0.5,   d a e^{-K t}  after
//   F0 = b^2 x(1)                                   a TERMINAL value, explicit in a parameter
//   F1 = b x(0.25) + x(0.75)^2                      values INSIDE the horizon, on either side of the jump
//   F2 = k x(0)^2                                   a value at the INITIAL time, nonlinear in the state
//   F3 = ( x(0.25) - b )^2 + x(1)                   nonlinear IN a point value: lifted into a hidden state
//   F4 = int x dt                                   an integral through the jump
//   F5 = x(0.025) + x(0.075) + ... + x(0.975)       20 more stage times
// At a stage end a sensitivity solve reads the derivatives of the functions that sit there, and of the map of the
// states if they jump (a declared transition, a lifted output), in the states and in the selected parameters:
//     forward   d F = F_x s + F_p e_j               s(t+) = M_x s(t-) + M_p e_j
//     adjoint   l(t-) = M_x^T l(t+) + F_x^T e_f     d G/d p += F_p^T e_f + M_p^T l(t+)
// ODESLV derived them again at every stage end of every solve -- a directional derivative per DIRECTION forward, a
// gradient per FUNCTION adjoint -- and evaluated each on its own; DAESLV derived them at setup but evaluated them by
// the plain FFGraph::eval, in the adjoint once per function.  Both now evaluate a Jacobian kept since it was derived,
// once per stage end, and contract it (11 Dec 2026).  The ODESLV adjoint also read the parameter derivatives of a
// TERMINAL function at the positions of the first nsen parameters: with b alone registered as the control, the
// gradient of F0 missed 2 b x(1).
// For each solver:
//     1  values == closed form
//     2  FORWARD and ADJOINT gradients, every parameter a direction == closed form
//     3  a, b, k, d and one of the p_j registered ALONE as the control, in turn: its forward and adjoint rows == closed
//        form (without a setup in between: the directions change, the model does not)
//     4  repeated forward and adjoint solves give BITWISE their first results
//     5  the heap blocks of a repeated solve_asens, and of a repeated solve_fsens (operator new counted)
// and  6  the two solvers agree on every gradient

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
typedef std::vector< std::vector<double> > t_Grad;        // [ parameter ][ function ]

unsigned const N = 100, NF = 6;
// the functions, for ( a, b, k, d, pbar ): pbar the mean of the p_j
static std::vector<double> closed( std::vector<double> const& v ){
  double const a = v[0], b = v[1], k = v[2], d = v[3], K = k + v[4];
  auto x = [&]( double t ){ return ( t < 0.5? a: d*a )*std::exp( -K*t ); };
  double F5 = 0.;  for( unsigned j = 0; j < 20; ++j ) F5 += x( 0.025 + 0.05*j );
  return { b*b*x( 1. ), b*x( 0.25 ) + x( 0.75 )*x( 0.75 ), k*a*a, ( x( 0.25 ) - b )*( x( 0.25 ) - b ) + x( 1. ),
           a*( 1. - std::exp( -K/2 ) )/K + d*a*( std::exp( -K/2 ) - std::exp( -K ) )/K, F5 }; }

template <typename S>
static t_Grad run( std::string const& name, long long const maxA, long long const maxF )
{
  std::printf( "\n--- %s\n", name.c_str() );
  FFGraph G;  S I( &G );  FFPartial OpP;  FFEval OpE;  FFIntegral OpI;
  FFVar t = G.add_var( "t" ), x = G.add_var( "x(t)" );
  FFVar a = G.add_var( "a" ), b = G.add_var( "b" ), k = G.add_var( "k" ), d = G.add_var( "d" );
  std::vector<FFVar> p;  for( unsigned j = 0; j < N; ++j ) p.push_back( G.add_var( "p" + std::to_string( j ) ) );
  I.add_domain( t, FFDom( 0., 1., 1 ) );  I.set_evolution_domain( t );
  I.add_state( x, {t} );
  for( FFVar const* v : { &a, &b, &k, &d } ) I.add_input( *v );
  for( auto const& pj : p ) I.add_input( pj );
  FFVar K = k;  for( auto const& pj : p ) K += pj/(double)N;
  I.add_equation( OpP( x, t ) + K*x, {t}, {FFDom::ALL - FFDom::LB}, FFModel::EqnOptions( FFModel::EqnRole::INTERIOR, 0 ) );
  I.add_equation( x - a,             {t}, {FFDom::LB},              FFModel::EqnOptions( FFModel::EqnRole::INITIAL,  0 ) );
  I.add_transition( d*x, x, t, 0.5 );                      // d x(0.5-) = x(0.5+)
  I.add_output( OpE( b*b*x, t, 1. ) );
  I.add_output( OpE( b*x, t, 0.25 ) + OpE( x*x, t, 0.75 ) );
  I.add_output( OpE( k*x*x, t, 0. ) );
  I.add_output( sqr( OpE( x, t, 0.25 ) - b ) + OpE( x, t, 1. ) );
  I.add_output( OpI( std::vector<FFVar>{ x }, { t } )[0] );
  { FFVar F5 = 0.;  for( unsigned j = 0; j < 20; ++j ) F5 += OpE( x, t, 0.025 + 0.05*j );  I.add_output( F5 ); }
  I.options.SOLVE.VERBOSE = false;
  I.options.SOLVE.ATOL = I.options.SOLVE.ATOLS = I.options.SOLVE.ATOLB = 1e-11;
  I.options.SOLVE.RTOL = I.options.SOLVE.RTOLS = I.options.SOLVE.RTOLB = 1e-11;
  bool const ok = I.setup();
  check( ok && I.nf() == NF && I.np() == N+4, "0 sets up: " + std::to_string( NF ) + " functions, " + std::to_string( N+4 ) + " parameters" );
  if( !ok ){ std::printf( "  %s\n", I.extract_error().c_str() ); return t_Grad(); }

  // the point, and the closed form with its gradient in ( a, b, k, d, pbar ) by central differences of it
  std::vector<double> const V0{ 0.9, 1.3, 0.6, 0.7, 0.2 };
  std::vector<size_t> const iv{ I.parameter_index( a )[0], I.parameter_index( b )[0], I.parameter_index( k )[0], I.parameter_index( d )[0] };
  std::vector<double> Q( I.np() );
  for( unsigned c = 0; c < 4; ++c ) Q[iv[c]] = V0[c];
  for( unsigned j = 0; j < N; ++j ) Q[ I.parameter_index( p[j] )[0] ] = V0[4]*( 1. + 0.5*std::sin( 1.3*j ) - 0.5*std::sin( 1.3*( N-1-j ) ) );
  auto const F0 = closed( V0 );  double const h = 1e-6;
  std::vector< std::vector<double> > D( 5, std::vector<double>( NF ) );
  for( unsigned c = 0; c < 5; ++c ){
    auto vp = V0, vm = V0;  vp[c] += h;  vm[c] -= h;
    auto const fp = closed( vp ), fm = closed( vm );
    for( unsigned f = 0; f < NF; ++f ) D[c][f] = ( fp[f] - fm[f] )/( 2.*h );
  }
  // the worst error of the rows of a gradient: those of a, b, k, d, then of every p_j ( = D[4]/N )
  auto errfull = [&]( t_Grad const& Gr ){ double e = 0.;
    for( unsigned f = 0; f < NF; ++f ){
      for( unsigned c = 0; c < 4; ++c ) e = std::max( e, std::fabs( Gr[iv[c]][f] - D[c][f] ) );
      for( unsigned j = 0; j < N; ++j ) e = std::max( e, std::fabs( Gr[ I.parameter_index( p[j] )[0] ][f] - D[4][f]/N )*N );
    } return e; };

  bool of = I.solve_fsens( Q ) == S::STATUS::NORMAL;  auto const F = I.val_function();  t_Grad const Gf = I.val_function_gradient();
  bool oa = I.solve_asens( Q ) == S::STATUS::NORMAL;  t_Grad const Ga = I.val_function_gradient();
  check( of && oa, "0 solve_fsens and solve_asens return NORMAL" );
  if( !( of && oa ) ) return t_Grad();
  double eF = 0.;  for( unsigned f = 0; f < NF; ++f ) eF = std::max( eF, std::fabs( F[f] - F0[f] ) );
  check( eF < 1e-8,            "1 values == closed form (" + num( eF ) + ")" );
  check( errfull( Gf ) < 1e-6, "2 FORWARD gradient, " + std::to_string( N+4 ) + " directions == closed form (" + num( errfull( Gf ) ) + ")" );
  check( errfull( Ga ) < 1e-6, "2 ADJOINT gradient, " + std::to_string( N+4 ) + " directions == closed form (" + num( errfull( Ga ) ) + ")" );

  // one control at a time
  std::vector<FFVar const*> const ctl{ &a, &b, &k, &d, &p[7] };
  std::string worstf, worsta;  double ef = 0., ea = 0.;
  for( unsigned c = 0; c < 5; ++c ){
    I.clear_controls();  I.register_control( *ctl[c] );
    for( int adj : { 0, 1 } ){
      if( ( adj? I.solve_asens( Q ): I.solve_fsens( Q ) ) != S::STATUS::NORMAL ){ ( adj? ea: ef ) = 1.;  continue; }
      t_Grad const Gv = I.val_function_gradient( *ctl[c] );
      if( Gv.size() != 1 ){ ( adj? ea: ef ) = 1.;  continue; }
      for( unsigned f = 0; f < NF; ++f ){
        double const e = std::fabs( Gv[0][f] - ( c < 4? D[c][f]: D[4][f]/N ) )*( c < 4? 1.: N );
        if( e > ( adj? ea: ef ) ){ ( adj? ea: ef ) = e;  ( adj? worsta: worstf ) = ctl[c]->name() + ", F" + std::to_string( f ); }
      }
    }
  }
  check( ef < 1e-6, "3 FORWARD row of a, b, k, d, p7, each the control alone == closed form (worst " + num( ef ) + ( worstf.empty()? "": ": " + worstf ) + ")" );
  check( ea < 1e-6, "3 ADJOINT row of a, b, k, d, p7, each the control alone == closed form (worst " + num( ea ) + ( worsta.empty()? "": ": " + worsta ) + ")" );
  I.clear_controls();

  long long n0 = nalloc;
  of = I.solve_fsens( Q ) == S::STATUS::NORMAL;  long long const bf = nalloc - n0;  bool same = of && I.val_function_gradient() == Gf;
  n0 = nalloc;
  oa = I.solve_asens( Q ) == S::STATUS::NORMAL;  long long const ba = nalloc - n0;  same = same && oa && I.val_function_gradient() == Ga;
  check( same, "4 forward and adjoint solves repeated, every parameter a direction again: BITWISE the first gradients" );
  check( ba < maxA*(long long)( N+4 ), "5 a repeated solve_asens allocates fewer than " + std::to_string( maxA ) + " heap blocks a parameter ("
         + std::to_string( ba ) + " blocks, " + std::to_string( ba/( N+4 ) ) + " a parameter)" );
  check( bf < maxF*(long long)( N+4 ), "5 a repeated solve_fsens allocates fewer than " + std::to_string( maxF ) + " heap blocks a parameter ("
         + std::to_string( bf ) + " blocks, " + std::to_string( bf/( N+4 ) ) + " a parameter)" );
  return Ga;
}

int main()
{
  std::printf( "================================================================\n"
               "  ODESLV_STAGEends: the derivatives read at the end of a stage\n"
               "================================================================\n" );
  t_Grad const Go = run<ODESLVS_CVODES>( "ODESLV", 100, 300 );
  t_Grad const Gd = run<DAESLV_IDAS>( "DAESLV", 400, 550 );
  std::printf( "\n--- ODESLV and DAESLV\n" );
  double e = Go.empty() || Go.size() != Gd.size()? 1.: 0.;
  for( size_t i = 0; i < Go.size() && i < Gd.size(); ++i ) for( unsigned f = 0; f < NF; ++f ) e = std::max( e, std::fabs( Go[i][f] - Gd[i][f] ) );
  check( e < 1e-6, "6 the adjoint gradients of the two solvers agree (" + num( e ) + ")" );
  std::printf( "\n  ODESLV_STAGEends: %d passed, %d failed -- %s\n", npass, nfail, nfail? "FAILURES": "ALL PASS" );
  return nfail? 1: 0;
}

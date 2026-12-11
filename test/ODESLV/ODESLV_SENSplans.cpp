// ODESLV_SENSplans.cpp -- what a sensitivity solve derives, and when: once, not at every solve, stage or direction.
// ====================================================================================================================
// PART A -- many parameters, one right-hand side.  N = 100 parameters, k1 the mean of the first half, k2 of the other:
//   dx1/dt = -k1 x1, x1(0) = 1;  dx2/dt = x1 - k2 x2, x2(0) = 0:  x1 = e^{-k1 t},  x2 = ( e^{-k1 t} - e^{-k2 t} )/( k2 - k1 )
//   F0 = x1(0.3)^2 + 2 x2(0.7) + int x1 dt      F1 = x2(0.5) - x1(0.8)      F2 = x2(1)
// PART B -- a right-hand side per stage: an input over t, constant on each of 4 elements.
//   dx/dt = -u(t) x,  x(0) = a:   F0 = x(1),  F1 = int x dt
// What a stage evaluates -- the Jacobian of the right-hand side, the gradients of the adjoint's Hamiltonians, the
// Jacobians that the forward sensitivities of every direction share -- depends on neither the parameters nor the
// constants.  ODESLV derived it again at every solve: the Hamiltonians at every stage of the backward loop, the
// forward sensitivity equations as one directional derivative per parameter, each then evaluated on its own.  With 402
// parameters: forward sensitivities 22.7 s (DAESLV: 0.23 s), 9.1 M heap blocks a solve; adjoint 711 k blocks.  The
// sets are now derived once per stage and kept until the next setup, and the forward sensitivities contract Jacobians
// evaluated once per (t, x) (11 Dec 2026).
//     A1  values, FORWARD and ADJOINT gradients == closed form
//     A2  repeated solves give BITWISE what the first ones gave: the kept sets are the derived ones
//     A3  the heap blocks of a repeated solve_fsens and solve_asens (operator new counted): fewer than 200 a parameter
//     B1  values, FORWARD and ADJOINT gradients == closed form, 4 stages each with its own right-hand side
//     B2  forward, adjoint and plain solves alternated: bitwise the same every time (the sets of the stages are parked
//         and swapped back, across stages and across kinds of solve)
//     C1  an output added and the solver set up again: the sets of the former model are forgotten.  (Before the sets
//         were kept, solve_fsens crashed here: the adjoint Jacobian of the solve before the setup, whose nodes belong
//         to the DAG that the setup deletes, was still walked for its subgraph.)
//     D   the directions changed between two solves without a setup (register_control, clear_controls): what is
//         differentiated in the selected parameters is kept per set of directions, and the gradients follow

#include <atomic>
#include <chrono>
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
typedef std::vector<std::vector<double>> t_Grad;
auto const NORMAL = ODESLVS_CVODES::STATUS::NORMAL;
static void tight( ODESLVS_CVODES& I ){
  I.options.SOLVE.VERBOSE = false;
  I.options.SOLVE.ATOL = I.options.SOLVE.ATOLS = I.options.SOLVE.ATOLB = 1e-12;
  I.options.SOLVE.RTOL = I.options.SOLVE.RTOLS = I.options.SOLVE.RTOLB = 1e-12; }

// ---- PART A
static std::vector<double> closedA( double const k1, double const k2 ){
  auto x1 = [&]( double t ){ return std::exp( -k1*t ); };
  auto x2 = [&]( double t ){ return ( std::exp( -k1*t ) - std::exp( -k2*t ) )/( k2 - k1 ); };
  return { x1( 0.3 )*x1( 0.3 ) + 2.*x2( 0.7 ) + ( 1. - std::exp( -k1 ) )/k1, x2( 0.5 ) - x1( 0.8 ), x2( 1. ) }; }

static void partA()
{
  std::printf( "\n--- PART A: 100 parameters, one right-hand side\n" );
  size_t const N = 100, H = N/2;
  FFGraph G;  ODESLVS_CVODES I( &G );  FFPartial OpP;  FFEval OpE;  FFIntegral OpI;
  FFVar t = G.add_var( "t" ), x1 = G.add_var( "x1(t)" ), x2 = G.add_var( "x2(t)" );
  std::vector<FFVar> p;  for( size_t j = 0; j < N; ++j ) p.push_back( G.add_var( "p" + std::to_string( j ) ) );
  I.add_domain( t, FFDom( std::vector<double>{ 0., 0.5, 1. }, FFDom::LGR, 4 ) );  I.set_evolution_domain( t );
  I.add_state( x1, {t} );  I.add_state( x2, {t} );  for( auto const& v : p ) I.add_input( v );
  FFVar k1 = 0., k2 = 0.;
  for( size_t j = 0; j < H; ++j ){ k1 += p[j];  k2 += p[H+j]; }
  k1 = k1/(double)H;  k2 = k2/(double)H;
  int const T_INT = FFDom::ALL - FFDom::LB;
  I.add_equation( OpP( x1, t ) + k1*x1,         {t}, {T_INT},     FFModel::EqnOptions( FFModel::EqnRole::INTERIOR, 0 ) );
  I.add_equation( OpP( x2, t ) - x1 + k2*x2,    {t}, {T_INT},     FFModel::EqnOptions( FFModel::EqnRole::INTERIOR, 0 ) );
  I.add_equation( x1 - 1.,                      {t}, {FFDom::LB}, FFModel::EqnOptions( FFModel::EqnRole::INITIAL,  0 ) );
  I.add_equation( x2,                           {t}, {FFDom::LB}, FFModel::EqnOptions( FFModel::EqnRole::INITIAL,  0 ) );
  I.add_output( OpE( x1*x1, t, 0.3 ) + 2.*OpE( x2, t, 0.7 ) + OpI( std::vector<FFVar>{ x1 }, { t } )[0] );
  I.add_output( OpE( x2, t, 0.5 ) - OpE( x1, t, 0.8 ) );
  I.add_output( OpE( x2, t, 1. ) );
  tight( I );
  bool const ok = I.setup();
  check( ok && I.nf() == 3 && I.np() == N, "A0 sets up: 3 functions, " + std::to_string( N ) + " parameters" );
  if( !ok ){ std::printf( "  %s\n", I.extract_error().c_str() ); return; }

  std::vector<double> Q( N );  std::vector<size_t> ix( N );  double K1 = 0., K2 = 0.;
  for( size_t j = 0; j < N; ++j ){
    double const v = ( j < H? 1.3: 0.6 ) + 0.2*std::sin( 1.9*j );
    ix[j] = I.parameter_index( p[j] )[0];  Q[ix[j]] = v;  ( j < H? K1: K2 ) += v/H; }
  auto const F0 = closedA( K1, K2 );
  double const h = 1e-6;
  auto const f1p = closedA( K1+h, K2 ), f1m = closedA( K1-h, K2 ), f2p = closedA( K1, K2+h ), f2m = closedA( K1, K2-h );

  auto clock = []{ return std::chrono::steady_clock::now(); };
  auto secs  = []( std::chrono::steady_clock::time_point const& t0 ){ return std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count(); };
  bool const os = I.solve( Q ) == NORMAL;        auto const Fs = I.val_function();
  bool const of = I.solve_fsens( Q ) == NORMAL;  auto const F  = I.val_function();  t_Grad const Gf = I.val_function_gradient();
  bool const oa = I.solve_asens( Q ) == NORMAL;  auto const Fa = I.val_function();  t_Grad const Ga = I.val_function_gradient();
  check( os && of && oa, "A0 solve, solve_fsens and solve_asens return NORMAL" );
  if( !( os && of && oa ) ) return;
  double eF = 0., ef = 0., ea = 0.;
  for( size_t f = 0; f < 3; ++f ){
    eF = std::max( eF, std::fabs( F[f] - F0[f] ) );
    double const d1 = ( f1p[f] - f1m[f] )/( 2.*h )/H, d2 = ( f2p[f] - f2m[f] )/( 2.*h )/H;
    for( size_t j = 0; j < N; ++j ){
      ef = std::max( ef, std::fabs( Gf[ix[j]][f] - ( j < H? d1: d2 ) ) );
      ea = std::max( ea, std::fabs( Ga[ix[j]][f] - ( j < H? d1: d2 ) ) ); }
  }
  check( eF < 1e-9,    "A1 values == closed form (" + num( eF ) + ")" );
  check( ef < 1e-7/H,  "A1 FORWARD gradient == closed form, 100 parameters, 3 functions (" + num( ef ) + ")" );
  check( ea < 1e-7/H,  "A1 ADJOINT gradient == closed form, 100 parameters, 3 functions (" + num( ea ) + ")" );

  // repeated: bitwise, and what they allocate
  long long n0 = nalloc.load();  auto t0 = clock();
  bool const of2 = I.solve_fsens( Q ) == NORMAL;  double const tf = secs( t0 );  long long const bf = nalloc.load() - n0;
  bool same = of2 && I.val_function() == F && I.val_function_gradient() == Gf;
  n0 = nalloc.load();  t0 = clock();
  bool const oa2 = I.solve_asens( Q ) == NORMAL;  double const ta = secs( t0 );  long long const ba = nalloc.load() - n0;
  same = same && oa2 && I.val_function() == Fa && I.val_function_gradient() == Ga;
  same = same && I.solve( Q ) == NORMAL && I.val_function() == Fs;
  check( same, "A2 solve_fsens, solve_asens and solve repeated: values and gradients BITWISE those of the first solves" );
  check( bf < 200*(long long)N, "A3 a repeated solve_fsens allocates fewer than 200 heap blocks a parameter (" + std::to_string( bf ) + " blocks, "
         + std::to_string( bf/(long long)N ) + " a parameter)" );
  check( ba < 200*(long long)N, "A3 a repeated solve_asens allocates fewer than 200 heap blocks a parameter (" + std::to_string( ba ) + " blocks, "
         + std::to_string( ba/(long long)N ) + " a parameter)" );
  std::printf( "      a repeated solve_fsens %.4f s, solve_asens %.4f s\n", tf, ta );
}

// ---- PART B
unsigned const NE = 4;
static std::vector<double> closedB( double const a, std::vector<double> const& u ){      // x(1), int x dt
  double x = a, q = 0.;  double const he = 1./NE;
  for( unsigned e = 0; e < NE; ++e ){ q += x*( 1. - std::exp( -u[e]*he ) )/u[e];  x *= std::exp( -u[e]*he ); }
  return { x, q }; }

static void partBC()
{
  std::printf( "\n--- PART B: a right-hand side per stage, an input constant on each of %u elements\n", NE );
  FFGraph G;  ODESLVS_CVODES I( &G );  FFPartial OpP;  FFEval OpE;  FFIntegral OpI;
  FFVar t = G.add_var( "t" ), x = G.add_var( "x(t)" ), a = G.add_var( "a" ), u = G.add_var( "u(t)" );
  I.add_domain( t, FFDom( 0., 1., NE, FFDom::LGR, 4 ) );  I.set_evolution_domain( t );
  I.add_state( x, {t} );  I.add_input( a );  I.add_input( u, {t}, FFDom::LG, 1 );
  I.add_equation( OpP( x, t ) + u*x, {t}, {FFDom::ALL - FFDom::LB}, FFModel::EqnOptions( FFModel::EqnRole::INTERIOR, 0 ) );
  I.add_equation( x - a,             {t}, {FFDom::LB},              FFModel::EqnOptions( FFModel::EqnRole::INITIAL,  0 ) );
  I.add_output( OpE( x, t, 1. ) );
  I.add_output( OpI( std::vector<FFVar>{ x }, { t } )[0] );
  tight( I );
  bool ok = I.setup();
  std::vector<size_t> const iu = ok? I.parameter_index( u ): std::vector<size_t>();
  check( ok && I.nf() == 2 && iu.size() == NE, "B0 sets up: 2 functions, the input on " + std::to_string( iu.size() ) + " elements" );
  if( !ok || iu.size() != NE ){ std::printf( "  %s\n", I.extract_error().c_str() ); return; }
  size_t const ia = I.parameter_index( a )[0];
  double const A0 = 0.9;  std::vector<double> const U0{ 1.4, 0.5, 2.1, 0.8 };
  std::vector<double> Q( I.np() );  Q[ia] = A0;  for( unsigned e = 0; e < NE; ++e ) Q[iu[e]] = U0[e];

  // closed-form gradient by central differences of the closed form: column 0 is a, then the levels
  auto const F0 = closedB( A0, U0 );  double const h = 1e-6;
  std::vector<std::vector<double>> D( 1+NE, std::vector<double>( 2 ) );
  for( unsigned c = 0; c <= NE; ++c ){
    double ap = A0, am = A0;  auto up = U0, um = U0;
    if( !c ){ ap += h; am -= h; } else{ up[c-1] += h; um[c-1] -= h; }
    auto const fp = closedB( ap, up ), fm = closedB( am, um );
    for( unsigned f = 0; f < 2; ++f ) D[c][f] = ( fp[f] - fm[f] )/( 2.*h );
  }
  auto err = [&]( t_Grad const& Gr ){ double e = 0.;
    for( unsigned f = 0; f < 2; ++f ){ e = std::max( e, std::fabs( Gr[ia][f] - D[0][f] ) );
      for( unsigned k = 0; k < NE; ++k ) e = std::max( e, std::fabs( Gr[iu[k]][f] - D[1+k][f] ) ); }
    return e; };

  bool const os = I.solve( Q ) == NORMAL;  auto const Fs = I.val_function();
  bool of = I.solve_fsens( Q ) == NORMAL;  auto const F  = I.val_function();  t_Grad const Gf = I.val_function_gradient();
  bool oa = I.solve_asens( Q ) == NORMAL;  auto const Fa = I.val_function();  t_Grad const Ga = I.val_function_gradient();
  check( os && of && oa, "B0 solve, solve_fsens and solve_asens return NORMAL" );
  if( !( os && of && oa ) ) return;
  double const eF = std::max( std::fabs( F[0] - F0[0] ), std::fabs( F[1] - F0[1] ) );
  check( eF < 1e-9,         "B1 x(1) and int x dt == closed form (" + num( eF ) + ")" );
  check( err( Gf ) < 1e-7,  "B1 FORWARD gradient in a and the 4 levels == closed form (" + num( err( Gf ) ) + ")" );
  check( err( Ga ) < 1e-7,  "B1 ADJOINT gradient in a and the 4 levels == closed form (" + num( err( Ga ) ) + ")" );

  bool same = true;
  for( unsigned r = 0; r < 3 && same; ++r ){
    same = same && I.solve_asens( Q ) == NORMAL && I.val_function() == Fa && I.val_function_gradient() == Ga;
    same = same && I.solve( Q )       == NORMAL && I.val_function() == Fs;
    same = same && I.solve_fsens( Q ) == NORMAL && I.val_function() == F  && I.val_function_gradient() == Gf;
  }
  check( same, "B2 adjoint, plain and forward solves alternated 3 times: each BITWISE its first result" );

  std::printf( "\n--- PART C: an output added, the solver set up again\n" );
  I.add_output( OpE( x*x, t, 0.5 ) );                      // x(0.5)^2 = ( a exp( -( u0 + u1 )/4 ) )^2
  ok = I.setup();
  check( ok && I.nf() == 3, "C0 sets up again: 3 functions" );
  if( !ok ){ std::printf( "  %s\n", I.extract_error().c_str() ); return; }
  double const X5 = A0*std::exp( -( U0[0] + U0[1] )/NE ), F2 = X5*X5;
  std::vector<double> const D2{ 2.*F2/A0, -2.*F2/NE, -2.*F2/NE, 0., 0. };
  of = I.solve_fsens( Q ) == NORMAL;  auto const Fc = I.val_function();  t_Grad const Gfc = I.val_function_gradient();
  oa = I.solve_asens( Q ) == NORMAL;  t_Grad const Gac = I.val_function_gradient();
  double e = ( of && oa )? std::fabs( Fc[2] - F2 ) + std::fabs( Fc[0] - F0[0] ) + std::fabs( Fc[1] - F0[1] ): 1.;
  for( unsigned c = 0; of && oa && c <= NE; ++c ){
    size_t const i = c? iu[c-1]: ia;
    e = std::max( e, std::max( std::fabs( Gfc[i][2] - D2[c] ), std::fabs( Gac[i][2] - D2[c] ) ) );
    for( unsigned f = 0; f < 2; ++f ) e = std::max( e, std::max( std::fabs( Gfc[i][f] - D[c][f] ), std::fabs( Gac[i][f] - D[c][f] ) ) );
  }
  check( of && oa && e < 1e-7, "C1 values, forward and adjoint gradients of the 3 functions == closed form (" + num( e ) + ")" );
  if( !( of && oa ) ) return;

  std::printf( "\n--- PART D: the directions change between two solves, without a setup\n" );
  // rows of the closed form for the directions asked: column c of D and D2 (0 is a, then the levels)
  auto errD = [&]( std::vector<unsigned> const& cols, FFVar const& v ){
    double w = 0.;
    for( int adj : { 0, 1 } ){
      if( ( adj? I.solve_asens( Q ): I.solve_fsens( Q ) ) != NORMAL ) return 1.;
      t_Grad const Gv = I.val_function_gradient( v );
      if( Gv.size() != cols.size() ) return 1.;
      for( size_t k = 0; k < cols.size(); ++k ){
        w = std::max( w, std::fabs( Gv[k][2] - D2[cols[k]] ) );
        for( unsigned f = 0; f < 2; ++f ) w = std::max( w, std::fabs( Gv[k][f] - D[cols[k]][f] ) );
      }
    }
    return w; };
  I.register_control( u );                                 // the 4 levels: the sets above were derived for all 5
  double const eu = errD( { 1, 2, 3, 4 }, u );
  check( eu < 1e-7, "D1 the input registered as the control: forward and adjoint rows of its 4 levels == closed form (" + num( eu ) + ")" );
  I.clear_controls();  I.register_control( a );
  double const ea = errD( { 0 }, a );
  check( ea < 1e-7, "D2 then a alone: forward and adjoint row == closed form (" + num( ea ) + ")" );
  I.clear_controls();                                      // every parameter again: the sets of Part C, found again
  bool const back = I.solve_fsens( Q ) == NORMAL && I.val_function_gradient() == Gfc
                 && I.solve_asens( Q ) == NORMAL && I.val_function_gradient() == Gac;
  check( back, "D3 then every parameter: forward and adjoint gradients BITWISE those of Part C" );
}

int main()
{
  std::printf( "================================================================\n"
               "  ODESLV_SENSplans: the sets of a stage, derived once\n"
               "================================================================\n" );
  partA();
  partBC();
  std::printf( "\n  ODESLV_SENSplans: %d passed, %d failed -- %s\n", npass, nfail, nfail? "FAILURES": "ALL PASS" );
  return nfail? 1: 0;
}

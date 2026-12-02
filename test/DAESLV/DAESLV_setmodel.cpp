// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later
//
// ============================================================================
//  DAESLV_setmodel.cpp -- gate: FFModel::set_model() carries every declaration
//
//  A model given another one's declarations by set_model(), in a user DAG of its own, must solve as the source does.
//  Each case declares one thing set_model() once dropped, solves the source, then the copy:
//
//    A  a transition (add_transition)                       ODESLV   2/e
//    B  a fixed input (fix_input), solved without it        ODESLV   e^-2
//    C  the side of a point output (FFDom::PLUS)            ODESLV   e^-.5 + 7
//    D  the control registry (register_control)             ODESLV   one gradient row
//    E  a coordinate map (set_coordinate_map)               DAESLV   int u dx = 4 on the physical [0,2]
//    F  a moving mesh (set_moving_mesh), the source set up  DAESLV   the same boundaries and output
//       ... and on OCFESLV, whose setup writes the mesh's rows into the source's own declarations: they are not
//       copied as declared rows
//    G  the equation options are the copy's own: a role it re-resolves is not re-resolved in the source,
//       and EqnOptions::defines names the copy's variable
//
//  Without the change: A 0.368, B refused (k missing), C 3.61, D four gradient rows, E 1.5, F no moving boundary,
//  G the source's role changed and defines in the source's DAG.  The companion OCFESLV gate is OCFE_setmodel.cpp.
// ============================================================================
#include <iostream>
#include <iomanip>
#include <sstream>
#include <cmath>
#include "daeslv_idas.hpp"
#include "odeslv_cvodes.hpp"
#include "ocfeslv.hpp"
using namespace mc;
typedef std::vector<FFModel::InputVal> IV;

static int g_pass = 0, g_fail = 0;
static void check( std::string const& nm, bool ok )
{
  (ok? g_pass: g_fail)++;
  std::cout << "  " << std::left << std::setw(72) << nm << std::right << " " << ( ok? "PASS": "FAIL" ) << std::endl;
}

static void quiet( ODESLV_CVODES& S ){ S.options.DISPLAY_LEVEL = 0; S.options.SOLVE.VERBOSE = 0; S.options.SOLVE.RTOL = 1e-10; S.options.SOLVE.ATOL = 1e-12; }
static void quiet( DAESLV_IDAS& S ){ S.options.DISPLAY_LEVEL = 0; S.options.SOLVE.VERBOSE = 0; S.options.SOLVE.RTOL = 1e-10; S.options.SOLVE.ATOL = 1e-12;
  S.options.INTERFACE.IMPOSITION = OCFEMOL::Options::IC_STRONG; }
static void quiet( OCFESLV& S ){ S.options.DISPLAY_LEVEL = 0; }
template <typename SLV> static std::string err( SLV& S ){ return S.extract_error(); }
static std::string err( OCFESLV& ){ return "(on the error stream)"; }

// the outputs, then (fsens) the gradient rows; empty on a failure, whose reason is printed
struct Res { bool ok = false; std::vector<double> f; std::vector<std::vector<double>> g; };
template <typename SLV> static Res run( char const* who, SLV& S, IV const& in, bool fsens = false )
{
  Res r;  quiet( S );
  try{
    if( !S.setup() ){ std::cout << "    " << who << ": setup failed: " << err( S ) << "\n";  return r; }
    auto const st = fsens? S.solve_fsens( in ): S.solve( in );
    if( st != SLV::NORMAL ){ std::cout << "    " << who << ": solve failed: " << err( S ) << "\n";  return r; }
    r.ok = true;  r.f = S.val_function();
    if( fsens ) r.g = S.val_function_gradient();
  }
  catch( std::exception const& e ){ std::cout << "    " << who << ": threw: " << e.what() << "\n"; }
  std::cout << "    " << who << ":" << std::setprecision( 12 );
  for( double v : r.f ) std::cout << " " << v;
  if( fsens ){ std::cout << " | gradient rows " << r.g.size() << ":";  for( auto const& row : r.g ) std::cout << " " << row.at( 0 ); }
  std::cout << std::endl;
  return r;
}
static bool close( std::vector<double> const& a, std::vector<double> const& b, double tol = 1e-10 )
{
  if( a.size() != b.size() || a.empty() ) return false;
  for( size_t i = 0; i < a.size(); ++i ) if( !( std::fabs( a[i] - b[i] ) <= tol*( 1. + std::fabs( b[i] ) ) ) ) return false;
  return true;
}

int main()
{
  FFPartial OpP;  FFEval OpE;  FFIntegral OpI;
  int const TI = FFDom::ALL - FFDom::LB;
  auto io = FFModel::EqnOptions( FFModel::EqnRole::INTERIOR, 0 ), ii = FFModel::EqnOptions( FFModel::EqnRole::INITIAL, 0 );
  auto ib = FFModel::EqnOptions( FFModel::EqnRole::BOUNDARY, 0 );

  // ---- ODESLV: x' = -k x, x(0) = 1 on [0,1], 2 stages; inputs k, m; g over t (one level per stage)
  struct Ode { FFVar t, x, k, m, g; };
  auto declare = [&]( ODESLV_CVODES& S, FFGraph& G, Ode& V ){
    V.t = G.add_var( "t" ); V.x = G.add_var( "x" ); V.k = G.add_var( "k" ); V.m = G.add_var( "m" ); V.g = G.add_var( "g" );
    S.add_domain( V.t, FFDom( 0., 1., 2, FFDom::LGR, 3 ) ); S.set_evolution_domain( V.t );
    S.add_state( V.x, {V.t} ); S.update_ref( V.x, 1. );
    S.add_input( V.k, {} ); S.add_input( V.m, {} ); S.add_input( V.g, {V.t}, FFDom::LGL, 1 );
    S.add_equation( OpP( V.x, V.t ) + V.k*V.x - 0.*V.m*V.g, {V.t}, {TI}, io );
    S.add_equation( V.x - 1., {V.t}, {FFDom::LB}, ii ); };

  {
    std::cout << "(A) a transition x(0.5+) = 2 x(0.5-), output x(1) = 2/e" << std::endl;
    FFGraph G; ODESLV_CVODES A( &G ); Ode V; declare( A, G, V );
    A.add_transition( { 2.*V.x }, { V.x }, V.t, 0.5 );  A.add_output( OpE( V.x, V.t, 1. ) );
    IV const v{ { V.k, {1.} }, { V.m, {1.} }, { V.g, {0., 0.} } };
    Res const rs = run( "source", A, v );
    FFGraph G2; ODESLV_CVODES B( &G2 ); B.set_model( A );  Res const rc = run( "copy  ", B, v );
    check( "A: the transition is copied -- x(1) = 2/e", rs.ok && close( rs.f, { 2./std::exp(1.) }, 1e-8 ) && close( rc.f, rs.f ) );
  }
  {
    std::cout << "(B) fix_input( k, {2} ), solved without k, output x(1) = e^-2" << std::endl;
    FFGraph G; ODESLV_CVODES A( &G ); Ode V; declare( A, G, V );
    A.fix_input( V.k, {2.} );  A.add_output( OpE( V.x, V.t, 1. ) );
    IV const v{ { V.m, {1.} }, { V.g, {0., 0.} } };
    Res const rs = run( "source", A, v );
    FFGraph G2; ODESLV_CVODES B( &G2 ); B.set_model( A );  Res const rc = run( "copy  ", B, v );
    check( "B: the fixed input is copied -- solved without k, x(1) = e^-2", rs.ok && close( rs.f, { std::exp(-2.) }, 1e-8 ) && close( rc.f, rs.f ) );
  }
  {
    std::cout << "(C) an output with a side: (x + g)(0.5+), g = 3 then 7 = e^-.5 + 7 (the left side: + 3)" << std::endl;
    FFGraph G; ODESLV_CVODES A( &G ); Ode V; declare( A, G, V );
    A.add_output( V.x + V.g, {V.t}, {0.5}, {FFDom::PLUS} );
    IV const v{ { V.k, {1.} }, { V.m, {1.} }, { V.g, {3., 7.} } };
    Res const rs = run( "source", A, v );
    FFGraph G2; ODESLV_CVODES B( &G2 ); B.set_model( A );  Res const rc = run( "copy  ", B, v );
    check( "C: the side of the output is copied -- e^-.5 + 7", rs.ok && close( rs.f, { std::exp(-.5) + 7. }, 1e-8 ) && close( rc.f, rs.f ) );
  }
  {
    std::cout << "(D) the control registry: k registered, forward sensitivities of x(1)" << std::endl;
    FFGraph G; ODESLV_CVODES A( &G ); Ode V; declare( A, G, V );
    A.add_output( OpE( V.x, V.t, 1. ) );  A.register_control( V.k );
    IV const v{ { V.k, {1.} }, { V.m, {1.} }, { V.g, {0., 0.} } };
    Res const rs = run( "source", A, v, true );
    FFGraph G2; ODESLV_CVODES B( &G2 ); B.set_model( A );  Res const rc = run( "copy  ", B, v, true );
    check( "D: the registry is copied -- one gradient row, dx(1)/dk = -1/e",
           rs.ok && rs.g.size() == 1 && rc.g.size() == 1 && close( rc.g[0], rs.g[0] ) && close( { rs.g[0].at(0) }, { -1./std::exp(1.) }, 1e-6 )
           && B.n_control_dof() == 1 );
  }
  {
    std::cout << "(E) DAESLV, a coordinate map x = 2 xi: u_t = 0.1 u_xx, zero flux, u(0) = 1 + x: int u dx at t = 1 = 4 (reference [0,1]: 1.5)" << std::endl;
    FFGraph G; DAESLV_IDAS A( &G );
    FFVar t = G.add_var( "t" ), x = G.add_var( "x" ), u = G.add_var( "u" ), p = G.add_var( "p" );
    A.add_domain( t, FFDom( 0., 1., 1, FFDom::LGR, 3 ) ); A.add_domain( x, FFDom( 0., 1., 2, FFDom::LGL, 4 ) ); A.set_evolution_domain( t );
    A.add_state( u, {t,x} ); A.update_ref( u, 1. ); A.add_input( p, {} );
    A.add_equation( OpP( u, t ) - p*0.1*OpP( OpP( u, x ), x ), {t,x}, {TI, FFDom::ALL - FFDom::LB - FFDom::UB}, io );
    A.add_equation( OpP( u, x ), {t,x}, {TI, FFDom::LB}, ib );  A.add_equation( OpP( u, x ), {t,x}, {TI, FFDom::UB}, ib );
    A.add_equation( u - 1. - x, {t,x}, {FFDom::LB, FFDom::ALL}, ii );
    A.add_output( OpI( u, x ), {t}, {1.} );
    A.set_coordinate_map( x, 2.*x );
    IV const v{ { p, {1.} } };
    Res const rs = run( "source", A, v );
    FFGraph G2; DAESLV_IDAS B( &G2 ); B.set_model( A );  Res const rc = run( "copy  ", B, v );
    check( "E: the coordinate map is copied -- int u dx = 4", rs.ok && close( rs.f, { 4. }, 1e-8 ) && close( rc.f, rs.f ) );
  }
  {
    std::cout << "(F) DAESLV, a moving mesh on x (MMPDE5), copied from a source already set up" << std::endl;
    FFGraph G; DAESLV_IDAS A( &G );
    FFVar t = G.add_var( "t" ), x = G.add_var( "x" ), u = G.add_var( "u" ), q = G.add_var( "q" ), p = G.add_var( "p" );
    A.add_domain( t, FFDom( 0., .1, 1, FFDom::LGR, 3 ) ); A.add_domain( x, FFDom( 0., 1., 4, FFDom::LGL, 4 ) ); A.set_evolution_domain( t );
    A.add_state( u, {t,x} ); A.update_ref( u, 1. ); A.add_state( q, {t,x} ); A.update_ref( q, 1. ); A.add_input( p, {} );
    A.add_equation( OpP( u, t ) - p*0.05*OpP( q, x ), {t,x}, {TI, FFDom::ALL - FFDom::LB - FFDom::UB}, io );
    A.add_equation( q - OpP( u, x ), {t,x}, {TI, FFDom::ALL}, FFModel::EqnOptions( FFModel::EqnRole::LINK, 0 ) );
    A.add_equation( u, {t,x}, {TI, FFDom::LB}, ib );  A.add_equation( u - 1., {t,x}, {TI, FFDom::UB}, ib );
    A.add_equation( u - x*x, {t,x}, {FFDom::LB, FFDom::ALL}, ii );
    A.add_output( OpI( u, x ), {t}, {.1} );
    FFModel::MovingMesh mm;  mm.TAU = 1.;  mm.STATES = { u };
    A.set_moving_mesh( x, mm );
    IV const v{ { p, {1.} } };
    Res const rs = run( "source", A, v );
    FFGraph G2; DAESLV_IDAS B( &G2 ); B.set_model( A );
    Res const rc = run( "copy  ", B, v );
    std::cout << "    boundaries: source " << A.moving_mesh( x ).size() << ", copy " << B.moving_mesh( x ).size()
              << std::endl;
    check( "F: the moving mesh is copied -- same boundaries, same output", rs.ok && close( rc.f, rs.f )
           && A.moving_mesh( x ).size() == 5 && B.moving_mesh( x ).size() == 5 );
  }
  {
    std::cout << "(F2) OCFESLV, the same moving mesh, copied from a source already set up" << std::endl;
    FFGraph G; OCFESLV A( &G );
    FFVar t = G.add_var( "t" ), x = G.add_var( "x" ), u = G.add_var( "u" ), q = G.add_var( "q" ), p = G.add_var( "p" );
    A.add_domain( t, FFDom( 0., .1, 1, FFDom::LGR, 3 ) ); A.add_domain( x, FFDom( 0., 1., 4, FFDom::LGL, 4 ) ); A.set_evolution_domain( t );
    A.add_state( u, {t,x} ); A.update_ref( u, 1. ); A.add_state( q, {t,x} ); A.update_ref( q, 1. ); A.add_input( p, {} );
    A.add_equation( OpP( u, t ) - p*0.05*OpP( q, x ), {t,x}, {TI, FFDom::ALL - FFDom::LB - FFDom::UB}, io );
    A.add_equation( q - OpP( u, x ), {t,x}, {TI, FFDom::ALL}, FFModel::EqnOptions( FFModel::EqnRole::LINK, 0 ) );
    A.add_equation( u, {t,x}, {TI, FFDom::LB}, ib );  A.add_equation( u - 1., {t,x}, {TI, FFDom::UB}, ib );
    A.add_equation( u - x*x, {t,x}, {FFDom::LB, FFDom::ALL}, ii );
    A.add_output( OpI( u, x ), {t}, {.1} );
    FFModel::MovingMesh mm;  mm.TAU = 1.;  mm.STATES = { u };
    A.set_moving_mesh( x, mm );
    IV const v{ { p, {1.} } };
    Res const rs = run( "source", A, v );
    FFGraph G2; OCFESLV B( &G2 ); B.set_model( A );
    size_t const neqB = B.var_equation().size(), nvarB = B.var_state().size();   // before its setup: the declarations
    Res const rc = run( "copy  ", B, v );
    std::cout << "    boundaries: source " << A.moving_mesh( x ).size() << ", copy " << B.moving_mesh( x ).size()
              << "; declared rows and states of the copy before its setup " << neqB << ", " << nvarB << std::endl;
    check( "F2: the moving mesh is copied, not what the source's setup wrote for it", rs.ok && close( rc.f, rs.f )
           && neqB == 5 && nvarB == 2 && B.moving_mesh( x ).size() == 5 );
  }
  {
    std::cout << "(G) the equation options: an AUTO role re-resolved in the copy, and EqnOptions::defines" << std::endl;
    FFGraph G; ODESLV_CVODES A( &G );
    FFVar t = G.add_var( "t" ), x = G.add_var( "x" ), w = G.add_var( "w" );
    A.add_domain( t, FFDom( 0., 1., 2, FFDom::LGR, 3 ) );           // no evolution direction declared
    A.add_state( x, {t} );  A.add_state( w, {t} );
    A.add_equation( OpP( x, t ) + x, {t}, {TI}, io );
    FFModel::EqnOptions od( FFModel::EqnRole::INTERIOR, 0 );  od.defines = w;
    A.add_equation( w - 2.*x, {t}, {FFDom::ALL}, od );
    A.add_equation( x - 1., {t}, {FFDom::LB}, FFModel::EqnOptions( FFModel::EqnRole::AUTO, 0 ) );
    FFModel::EqnRole const before = A.var_equation()[2].opt->role;
    FFGraph G2; ODESLV_CVODES B( &G2 ); B.set_model( A );
    B.set_evolution_domain( B.var_equation()[0].dom.begin()->first );  // the copy declares t the evolution direction
    FFModel::EqnRole const src = A.var_equation()[2].opt->role, cpy = B.var_equation()[2].opt->role;
    std::cout << "    role of x - 1 on LB: source " << int( before ) << " -> " << int( src ) << ", copy " << int( cpy )
              << " (BOUNDARY " << int( FFModel::EqnRole::BOUNDARY ) << ", INITIAL " << int( FFModel::EqnRole::INITIAL ) << ")" << std::endl;
    check( "G: the copy re-resolves its own role -- the source's is unchanged",
           before == FFModel::EqnRole::BOUNDARY && src == before && cpy == FFModel::EqnRole::INITIAL );
    FFVar const& d = B.var_equation()[1].opt->defines;
    std::cout << "    defines of w - 2x in the copy: " << d.name() << ", in the copy's DAG " << ( d.dag() == &G2 ) << std::endl;
    check( "G: EqnOptions::defines names the copy's variable", d.dag() == &G2 && d.id() == w.id() );
  }
  std::cout << "\n  DAESLV_setmodel: " << g_pass << " passed, " << g_fail << " failed" << std::endl;
  return g_fail? 1: 0;
}

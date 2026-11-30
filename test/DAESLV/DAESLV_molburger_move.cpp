// DAESLV_molburger_move -- Burgers' equation in MOVING-MESH coordinates by the method of lines: a first study (13 Nov
// 2026).  Companion of DAESLV_molburger (the fixed mesh, the exact solution) and of OCFE_Burger_move (the same
// coordinates on OCFESLV, a reproducer of its open items).
//
// The model is declared in a computational coordinate xi in (0,1), the mesh map x(t,xi) one more state:
//   u_t - x_t u_x = eps u_xx - u u_x                  (the PDE along a moving node; u_x = u_xi / x_xi)
//   tau x_t = ( W x_xi )_xi                           (MMPDE5; W the monitor, sqrt(1 + u_x^2) or its smoothing)
//   W - s^2 W_xixi = sqrt(1 + u_x^2),  W_xi = 0 at the ends     (--smooth s: the Helmholtz smoothing of the monitor)
//   u = 0, x = 0 / 1 at the ends;  u = u0( x ), x = xi + a sin( 2 pi xi ) at t = 0      (--x0 a; a = 0 by default)
// in first-order form:  q x_xi = u_xi,  xg = x_xi,  g = W xg,  and the two evolution rows AS DECLARED,
//   u_t - x_t q = eps q_xi / xg - u q,     tau x_t = g_xi
// -- the ALE term x_t q is a mass coefficient reading a state (DAESLV_molmass), the initial row of u reads two
// differential states.  The study began (v5.2.0) with  tau x_t = g_xi  written into the first row and u0( xi ) for
// u0( x ), because neither was taken; --subst and --icxi are those forms.
// The error is max |u_k - exact( x_k )| at tf over the nodes: both read from val_state(), no interpolation.
//
// What the default run gates (each measured first):
//   (A) the coordinates alone, a PRESCRIBED motion x_t = a xi (1 - xi): as accurate as the fixed mesh;
//   (B) MMPDE5 with the smoothed monitor, eps = 5e-2: the solution kept to 1e-5 for tau from 100 down to 1e-2;
//   (C) eps = 1e-2 on 10 x 8: the moving mesh against the fixed one (DAESLV_molburger: 5.2e-3);
//   (D) three things the study had to write around, closed (each a refusal or a failure on v5.2.0): the ALE term as
//       declared = its substituted form; an initial mesh that is not uniform with u(0) = u0( x ); the substituted row
//       DIVIDED by a small tau, whose consistent initialisation stopped at the round-off of that row;
//   (E) sensitivities through the moving mesh, eps and tau inputs (tau then a mass coefficient reading an input):
//       forward = central difference, adjoint = forward, for int u dx and the mesh displacement int (x - xi)^2 dxi;
//   (F) the ALE term with u_x written as the derivative it is: taken (14 Nov 2026: a derivative in a mass coefficient has
//       a value from the unknowns of the node's element); what is refused, by name: the mesh speed as an
//       algebraic state; a consistent initialisation whose line search stalls when it is solved as one system (a
//       non-uniform mesh at tau = 1e-2: the rate x_t ~ 1e3 is solved for with the state, and multiplies q) -- which
//       plain Newton solves, and which the block-triangular form, the default since 28 Nov 2026, solves level by level.
//   (G) the model declared in the PHYSICAL coordinate, as on the fixed mesh, the map x and its derivative x_xi given
//       (FFModel::set_coordinate_map( xi, x, xg ); --phys): the library writes the rows of u -- times x_xi, which
//       is how the interface plan weighs the two sides of an element boundary by their widths (--weighted: those rows
//       by hand); the rows as this study declared them differ from them by the spatial error.
// What --repro shows and does not gate (integrations that fail; their messages carry times that are not reproducible
// to the digit):
//   (R1) the UNSMOOTHED arc-length monitor: x_t then reads u_xixi, the system is degenerate parabolic (the normal
//        displacement of the curve has no diffusion of its own from the mesh equation) and the nodal noise is not
//        damped -- a sawtooth already at tau = 100 (6.7e-4 where the fixed mesh has 8e-7), no integration for tau <= 1;
//   (R2) eps = 5e-3: the degree-7 mesh map stops being monotone inside the elements around the front (tangling) as
//        it forms, t ~ 0.3, and the integration stops at t ~ 0.39;
//   (R3) the adjoint of the SUBSTITUTED form: its backward integration stops (the declared form's completes, (E)).
// USAGE  ./DAESLV_molburger_move [--repro]   or, one run:  --eps E --nel N --nnd n --tau T --smooth s --tf t --tol r
//        [--x0 a] [--prescribed a] [--static] [--icxi] [--subst] [--divtau] [--deriv] [--speed] [--fixed] [--no-linesearch] [--monolithic] [--dump] [--log]
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include "daeslv_idas.hpp"
using namespace mc;

static int npass = 0, nfail = 0;
static void check( bool c, std::string const& w, double v = -1. )
{ std::printf( "  %s  %-92s", c? "PASS": "FAIL", w.c_str() ); if( v >= 0. ) std::printf( " (%.2e)", v ); std::printf( "\n" ); c? ++npass: ++nfail; }
static bool const show_time = std::getenv( "CRONOS_SNAPSHOT" ) == nullptr;
static std::string clk( double s ){ char b[32]; std::snprintf( b, sizeof b, "%.2f s", s ); return show_time? std::string( b ): std::string( "<T>" ); }

static double const kPI = 3.14159265358979323846;
static double u0( double x ){ return std::sin( 2*kPI*x ) + 0.5*std::sin( kPI*x ); }
static double U0( double y ){ return ( 1. - std::cos( 2*kPI*y ) )/( 2*kPI ) + ( 1. - std::cos( kPI*y ) )/( 2*kPI ); }
static double exact( double eps, double t, double x )          // the Cole-Hopf solution: see DAESLV_molburger
{
  if( t <= 0. ) return u0( x );
  static double const gx[5] = { -0.9061798459386640, -0.5384693101056831, 0., 0.5384693101056831, 0.9061798459386640 };
  static double const gw[5] = { 0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891 };
  double const L = std::sqrt( 2.*t*( 0.7 + 90.*eps ) ), h = std::min( 0.25*std::sqrt( 2.*eps*t ), 0.01 );
  size_t const n = (size_t)std::ceil( 2.*L/h );  double const dy = 2.*L/n;
  double Fmin = 1e300;
  for( size_t i = 0; i <= 4*n; ++i ){ double const y = x - L + i*dy/4.;  Fmin = std::min( Fmin, ( x-y )*( x-y )/( 2.*t ) + U0( y ) ); }
  double num = 0., den = 0.;
  for( size_t i = 0; i < n; ++i ) for( int k = 0; k < 5; ++k ){
    double const y = x - L + ( i + 0.5 + 0.5*gx[k] )*dy, w = gw[k]*std::exp( -( ( x-y )*( x-y )/( 2.*t ) + U0( y ) - Fmin )/( 2.*eps ) );
    num += w*( x-y )/t;  den += w; }
  return num/den;
}

struct Par { double eps = 5e-2, tf = 0.5, tau = 1e-2, smooth = 0.05, tol = 1e-8, prescribed = 0., x0 = 0.; size_t nel = 10, nnd = 8;
             int  mode = -1;          // -1: eps and tau numbers;  eps and tau INPUTS: 0 values, 1 forward, 2 adjoint sensitivities
             bool fixed = false,      // the fixed mesh, x = xi (the first-order form of DAESLV_molburger)
                  stat = false,       // a STATIC profile: no physics, u = u0( x ) whatever the mesh does
                  icxi = false,       // u(0, xi) = u0( xi ) instead of u0( x(0, xi) ): the same where x(0, xi) = xi
                  speed = false,      // the mesh speed as an algebraic state v, x_t = v
                  subst = false,      // tau x_t = g_xi written INTO the first row, times tau: no d_t x in it
                  divtau = false,     // the same, the row divided by tau: u_t - (g_xi/tau) q = ...
                  deriv = false,      // the ALE term with u_x as the derivative it is, x_t u_xi / x_xi
                  weighted = false,   // the two rows of u written TIMES x_xi: what set_coordinate_map() writes
                  phys = false,       // the model declared in the PHYSICAL coordinate, the map x given (set_coordinate_map())
                  nols = false,       // plain Newton in the consistent initialisation (INITIAL.KIN.LINESEARCH off)
                  mono = false,       // the consistent initialisation as ONE system (INITIAL.DECOMPOSITION = MONOLITHIC)
                  dump = false,
                  log = false; };      // the solver's own account of the run, after it
struct Res { bool setup = false, ok = false; std::string why; double err = 1., dxmin = 0., dxmax = 0., sec = 0., rdmap = -1., rdu = -1.; size_t n = 0, steps = 0, back = 0;
             std::vector<double> u, x;  std::vector<double> J; std::vector< std::vector<double> > G; };

static Res run( Par const& P )
{
  Res R;  auto const t0 = std::chrono::steady_clock::now();
  FFGraph G;  DAESLV_IDAS S( &G );  FFPartial OpP;  FFIntegral OpI;
  FFVar t = G.add_var( "t" ), xi = G.add_var( "xi" ), u = G.add_var( "u" ), x = G.add_var( "x" ), q = G.add_var( "q" ), xg = G.add_var( "xg" ),
        g = G.add_var( "g" ), W = G.add_var( "W" ), w = G.add_var( "w" ), v = G.add_var( "v" );
  S.add_domain( t, FFDom( 0., P.tf, 1, FFDom::LGR, 2 ) );  S.add_domain( xi, FFDom( 0., 1., P.nel, FFDom::LGL, P.nnd ) );  S.set_evolution_domain( t );
  int const ALL = FFDom::ALL, LB = FFDom::LB, UB = FFDom::UB, TI = ALL - LB, XI = ALL - LB - UB;
  FFModel::EqnOptions io( FFModel::EqnRole::INTERIOR, 0 ), ib( FFModel::EqnRole::BOUNDARY, 0 ), ii( FFModel::EqnRole::INITIAL, 0 );
  // eps and tau: numbers, or inputs (their references are their values: the plan reads the model at its references)
  FFVar eps( P.eps ), tau( P.tau );  std::vector<FFModel::InputVal> in;
  if( P.mode >= 0 ){ eps = G.add_var( "eps" );  tau = G.add_var( "tau" );  S.add_input( eps, {} );  S.add_input( tau, {} );
                     S.update_ref( eps, P.eps );  S.update_ref( tau, P.tau );  in = { { eps, { P.eps } }, { tau, { P.tau } } }; }
  S.add_state( u, { t, xi } );  S.add_state( q, { t, xi } );  S.update_ref( q, 0. );
  FFVar const phys = P.stat? 0.*OpP( q, xi ): eps*OpP( q, xi )/( P.fixed? FFVar( 1. ): xg ) - u*q;          // eps u_xx - u u_x
  if( P.fixed ){
    S.add_equation( OpP( u, t ) - phys, { t, xi }, { TI, XI }, io );
    S.add_equation( q - OpP( u, xi ), { t, xi }, { ALL, ALL }, io ); }
  else{
    S.add_state( x, { t, xi } );  S.add_state( xg, { t, xi } );  S.update_ref( xg, 1. );
    // --phys: the model declared in the physical coordinate, as on the fixed mesh above, and the map given: the library
    // writes the rows of u.  The rows of the map are written in xi and declared so (reference_frame).
    FFModel::EqnOptions ir = io, irb = ib, iri = ii;  ir.reference_frame = irb.reference_frame = iri.reference_frame = P.phys;
    FFVar const physx = eps*OpP( q, xi ) - u*q;                    // eps u_xx - u u_x in the physical coordinate
    if( P.phys ){ S.set_coordinate_map( xi, x, xg );  S.add_equation( q - OpP( u, xi ), { t, xi }, { ALL, ALL }, io ); }
    else S.add_equation( q*xg - OpP( u, xi ), { t, xi }, { ALL, ALL }, io );
    S.add_equation( xg - OpP( x, xi ),   { t, xi }, { ALL, ALL }, ir );
    if( P.prescribed != 0. ){                                    // x_t = a xi (1 - xi), known: the coordinates alone
      FFVar const xt = P.prescribed*xi*( 1. - xi );
      if( P.phys )          S.add_equation( OpP( u, t ) - physx, { t, xi }, { TI, XI }, io );
      else if( P.weighted ) S.add_equation( xg*OpP( u, t ) - xg*xt*q - eps*OpP( q, xi ) + xg*u*q, { t, xi }, { TI, XI }, io );
      else
      S.add_equation( OpP( u, t ) - xt*q - phys, { t, xi }, { TI, XI }, io );
      S.add_equation( OpP( x, t ) - xt,          { t, xi }, { TI, XI }, ir ); }
    else{
      S.add_state( g, { t, xi } );  S.update_ref( g, 1. );
      if( P.smooth > 0. ){ S.add_state( W, { t, xi } );  S.add_state( w, { t, xi } );  S.update_ref( W, 1. );  S.update_ref( w, 0. );
        S.add_equation( w - OpP( W, xi ), { t, xi }, { ALL, ALL }, ir );
        S.add_equation( W - P.smooth*P.smooth*OpP( w, xi ) - sqrt( 1. + q*q ), { t, xi }, { ALL, XI }, ir );
        S.add_equation( w, { t, xi }, { ALL, LB }, irb );  S.add_equation( w, { t, xi }, { ALL, UB }, irb );
        S.add_equation( g - W*xg, { t, xi }, { ALL, ALL }, ir ); }
      else S.add_equation( g - sqrt( 1. + q*q )*xg, { t, xi }, { ALL, ALL }, ir );
      if( P.speed ){                                             // x_t = v, tau v = g_xi, v = 0 at the ends
        S.add_state( v, { t, xi } );  S.update_ref( v, 0. );
        S.add_equation( OpP( u, t ) - v*q - phys, { t, xi }, { TI, XI }, io );
        S.add_equation( OpP( x, t ) - v,          { t, xi }, { TI, XI }, io );
        S.add_equation( tau*v - OpP( g, xi ),     { t, xi }, { ALL, XI }, io );
        S.add_equation( v, { t, xi }, { ALL, LB }, ib );  S.add_equation( v, { t, xi }, { ALL, UB }, ib ); }
      else{
        if( P.subst )       S.add_equation( tau*OpP( u, t ) - OpP( g, xi )*q - tau*phys, { t, xi }, { TI, XI }, io );   // times tau
        else if( P.divtau ) S.add_equation( OpP( u, t ) - ( OpP( g, xi )/tau )*q - phys, { t, xi }, { TI, XI }, io );
        else if( P.deriv )  S.add_equation( OpP( u, t ) - OpP( x, t )*OpP( u, xi )/xg - phys, { t, xi }, { TI, XI }, io );
        else if( P.phys )     S.add_equation( OpP( u, t ) - physx, { t, xi }, { TI, XI }, io );                          // declared in x
        else if( P.weighted ) S.add_equation( xg*OpP( u, t ) - xg*OpP( x, t )*q - eps*OpP( q, xi ) + xg*u*q, { t, xi }, { TI, XI }, io );   // times x_xi
        else                S.add_equation( OpP( u, t ) - OpP( x, t )*q - phys,          { t, xi }, { TI, XI }, io );   // as declared
        S.add_equation( tau*OpP( x, t ) - OpP( g, xi ), { t, xi }, { TI, XI }, ir ); } }
    S.add_equation( x - ( xi + P.x0*sin( 2.*kPI*xi ) ), { t, xi }, { LB, ALL }, iri );
    S.add_equation( x, { t, xi }, { TI, LB }, irb );  S.add_equation( x - 1., { t, xi }, { TI, UB }, irb );
    S.update_ref( x, [xi]( FFModel::t_Coord const& c ){ return c.at( xi ); } );
  }
  FFVar const at = P.icxi || P.fixed || P.phys? xi: x;     // (declared in x: the coordinate, which the library reads as the map)
  S.add_equation( u - ( sin( 2.*kPI*at ) + 0.5*sin( kPI*at ) ), { t, xi }, { LB, ALL }, ii );
  S.add_equation( u, { t, xi }, { TI, LB }, ib );  S.add_equation( u, { t, xi }, { TI, UB }, ib );
  S.update_ref( u, [xi]( FFModel::t_Coord const& c ){ return u0( c.at( xi ) ); } );
  S.add_output( OpI( P.fixed || P.phys? u: u*xg, xi ), { t }, { P.tf } );                // int u dx
  if( !P.fixed && !P.phys ) S.add_output( OpI( sqr( x - xi ), xi ), { t }, { P.tf } );   // the mesh displacement (an output written in xi: not declared with the model in x)
  S.options.INTERFACE.IMPOSITION = OCFEMOL::Options::IC_STRONG;
  S.options.DISPLAY_LEVEL = P.log? 2: 0;  S.options.SOLVE.VERBOSE = 0;  S.options.SOLVE.NMAX = P.mode > 0? 20000: 5000;
  S.options.SOLVE.RTOL = S.options.SOLVE.ATOL = S.options.SOLVE.RTOLS = S.options.SOLVE.ATOLS = S.options.SOLVE.RTOLB = S.options.SOLVE.ATOLB = P.tol;
  if( P.nols ) S.options.INITIAL.KIN.LINESEARCH = false;
  if( P.mono ) S.options.INITIAL.DECOMPOSITION = BASE_IDAS::Options::t_Initial::MONOLITHIC;
  std::ostringstream os;  auto* old = std::cerr.rdbuf( os.rdbuf() );  auto* oldo = std::cout.rdbuf( os.rdbuf() );
  try{ R.setup = S.setup(); } catch( std::exception const& e ){ R.why = std::string( "setup threw: " ) + e.what(); }
  if( R.setup ){ R.n = S.nx();
    try{ if( ( P.mode <= 0? S.solve( in ): P.mode == 1? S.solve_fsens( in ): S.solve_asens( in ) ) == DAESLV_IDAS::NORMAL ){
           R.J = S.val_function();  if( P.mode > 0 ) R.G = S.val_function_gradient();
           auto const& X = S.val_state().back();  auto const* M = S.semidiscrete_model();
           auto const& cu = M->field_columns( u );  auto const& nod = M->field_nodes( u );
           std::vector<double> xk( cu.size() );
           if( P.fixed ){ for( size_t k = 0; k < cu.size(); ++k ) for( auto const& [dv, z] : nod[k] ) if( dv.id() == xi.id() ) xk[k] = z; }
           else{ auto const& cx = M->field_columns( x );  for( size_t k = 0; k < cu.size(); ++k ) xk[k] = X[cx[k]]; }
           R.err = 0.;  R.dxmin = 1.;
           for( size_t k = 0; k < cu.size(); ++k ){
             R.u.push_back( X[cu[k]] );  R.x.push_back( xk[k] );
             R.err = std::max( R.err, std::fabs( X[cu[k]] - ( P.stat? u0( xk[k] ): exact( P.eps, P.tf, xk[k] ) ) ) );
             if( k && k % P.nnd ){ double const dx = xk[k] - xk[k-1];  R.dxmin = std::min( R.dxmin, dx );  R.dxmax = std::max( R.dxmax, dx );  if( dx <= 0. ) ++R.back; }
             if( P.dump ) std::printf( "      %3zu  x %.6f  u % .8f  exact % .8f\n", k, xk[k], X[cu[k]], P.stat? u0( xk[k] ): exact( P.eps, P.tf, xk[k] ) ); }
           if( P.phys ){                                              // the reads at a point (30 Nov 2026), the map a field
             R.rdmap = R.rdu = 0.;
             for( size_t k = 0; k < cu.size(); ++k ){ double z = 0.;  for( auto const& [dv, zz] : nod[k] ) if( dv.id() == xi.id() ) z = zz;
               FFModel::t_Side const sd{ { xi, k && k % P.nnd == 0? (int)FFDom::PLUS: (int)FFDom::MINUS } };
               R.rdmap = std::max( R.rdmap, std::fabs( S.eval_coordinate_map( xi, { { t, P.tf }, { xi, z } }, &sd ) - xk[k] ) );
               R.rdu   = std::max( R.rdu,   std::fabs( S.eval_solution( u, { { t, P.tf }, { xi, xk[k] } }, &sd ) - X[cu[k]] ) ); } }
           R.steps = S.stats_solve.numSteps;  R.ok = true; }
         else R.why = "solve: " + S.extract_error(); }
    catch( std::exception const& e ){ R.why = std::string( "solve threw: " ) + e.what(); } }
  else if( R.why.empty() ){ R.why = S.extract_error();  size_t const p = R.why.find( "(method of lines): " );  if( p != std::string::npos ) R.why = R.why.substr( p + 19 ); }
  std::cerr.rdbuf( old );  std::cout.rdbuf( oldo );
  if( P.log ) std::cout << os.str() << std::flush;
  R.sec = std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count();
  return R;
}
static void line( std::string const& what, Res const& R )
{
  if( R.ok ) std::printf( "    %-46s %4zu unknowns, %4zu steps, %s;  max |u - exact| %.2e;  node spacing %.1e .. %.1e%s\n", what.c_str(), R.n, R.steps, clk( R.sec ).c_str(),
                          R.err, R.dxmin, R.dxmax, R.back? ( ";  " + std::to_string( R.back ) + " node(s) BEHIND their left neighbour" ).c_str(): "" );
  else       std::printf( "    %-46s %s\n", what.c_str(), R.why.substr( 0, 230 ).c_str() );
}

int main( int argc, char** argv )
{
  Par Q;  bool one = false, repro = false;
  for( int i = 1; i < argc; ++i ){ std::string const a = argv[i];  auto num = [&]{ return i + 1 < argc? std::atof( argv[++i] ): 0.; };
    if( a == "--repro" ){ repro = true; continue; }
    one = true;
    if( a == "--eps" ) Q.eps = num(); else if( a == "--tf" ) Q.tf = num(); else if( a == "--tau" ) Q.tau = num(); else if( a == "--smooth" ) Q.smooth = num();
    else if( a == "--tol" ) Q.tol = num(); else if( a == "--nel" ) Q.nel = (size_t)num(); else if( a == "--nnd" ) Q.nnd = (size_t)num(); else if( a == "--prescribed" ) Q.prescribed = num();
    else if( a == "--x0" ) Q.x0 = num(); else if( a == "--static" ) Q.stat = true; else if( a == "--icxi" ) Q.icxi = true; else if( a == "--speed" ) Q.speed = true; else if( a == "--fixed" ) Q.fixed = true;
    else if( a == "--weighted" ) Q.weighted = true; else if( a == "--phys" ) Q.phys = true; else if( a == "--subst" ) Q.subst = true; else if( a == "--divtau" ) Q.divtau = true; else if( a == "--deriv" ) Q.deriv = true; else if( a == "--no-linesearch" ) Q.nols = true; else if( a == "--monolithic" ) Q.mono = true; else if( a == "--dump" ) Q.dump = true; else if( a == "--log" ) Q.log = true;
    else { std::printf( "unknown argument %s\n", a.c_str() ); return 2; } }
  if( one && Q.phys ){                                              // declared in x, against the rows written by hand times x_xi and as declared
    Par H = Q;  H.phys = false;  H.weighted = true;  Par D = H;  D.weighted = false;
    Res const A = run( H ), B = run( Q ), C = run( D );
    line( "the rows by hand, times x_xi:", A );  line( "declared in x, the map given:", B );  line( "the rows by hand, as DAESLV_molburger_move declares them:", C );
    auto diff = []( Res const& a, Res const& b, bool xx ){ double d = -1.;  auto const& p = xx? a.x: a.u;  auto const& q = xx? b.x: b.u;
      if( a.ok && b.ok && p.size() == q.size() ){ d = 0.;  for( size_t k = 0; k < p.size(); ++k ) d = std::max( d, std::fabs( p[k] - q[k] ) ); }  return d; };
    std::printf( "    max difference at the nodes, declared in x - by hand times x_xi: u %.2e, x %.2e;  - by hand as declared: u %.2e, x %.2e\n", diff( A, B, false ), diff( A, B, true ), diff( C, B, false ), diff( C, B, true ) );
    return 0; }
  if( one ){ char b[160]; std::snprintf( b, sizeof b, "eps %g, %zu x %zu, tau %g, smooth %g, tf %g:", Q.eps, Q.nel, Q.nnd, Q.tau, Q.smooth, Q.tf );  line( b, run( Q ) );  return 0; }

  std::printf( "(A) the coordinates alone, eps = 5e-2 on 10 x 8: a PRESCRIBED mesh motion x_t = a xi (1 - xi)\n" );
  { Par P;  P.fixed = true;  Res const F = run( P );  line( "the fixed mesh (x = xi):", F );
    P.fixed = false;  P.prescribed = 0.5;  Res const A = run( P );  line( "a = 0.5:", A );
    check( F.ok && F.err < 2e-6, "the fixed mesh: the exact solution to 2e-6 (DAESLV_molburger's)", F.err );
    check( A.ok && A.err < 2e-6 && !A.back, "the moving coordinates under a prescribed motion: the exact solution to 2e-6", A.err ); }

  std::printf( "\n(B) MMPDE5 with the smoothed monitor (s = 0.05), eps = 5e-2 on 10 x 8: the relaxation time\n" );
  { double worst = 0.;  bool ok = true;
    for( double tau : { 100., 1., 1e-2 } ){ Par P;  P.tau = tau;  Res const R = run( P );  char b[64]; std::snprintf( b, sizeof b, "tau = %g:", tau );  line( b, R );
      ok = ok && R.ok && !R.back;  worst = std::max( worst, R.err ); }
    check( ok && worst < 1e-5, "the solution is kept to 1e-5 whatever tau from 100 to 1e-2 (the fixed mesh: 8e-7)", worst ); }

  std::printf( "\n(C) eps = 1e-2 on 10 x 8, tau = 1e-2, s = 0.05: the moving mesh against the fixed one\n" );
  { Par P;  P.eps = 1e-2;  P.fixed = true;  Res const F = run( P );  line( "the fixed mesh:", F );
    P.fixed = false;  Res const M = run( P );  line( "the moving mesh:", M );
    check( F.ok && M.ok && !M.back && M.err < F.err/5., "the moving mesh is more than 5x closer to the exact solution on the same 80 nodes", M.ok? F.err/M.err: 0. );
    check( M.ok && M.dxmin < F.dxmin/4., "its smallest node spacing is less than a quarter of the fixed mesh's", M.dxmin ); }

  std::printf( "\n(D) what the study wrote around, closed: eps = 5e-2 on 10 x 8, s = 0.05\n" );
  { Par P;  Res const D = run( P );  P.subst = true;  Res const U = run( P );
    line( "the ALE term as declared, u_t - x_t q:", D );  line( "tau x_t = g_xi written into the row:", U );
    check( D.ok && U.ok && D.err < 1e-5 && std::fabs( D.err - U.err ) < 0.1*U.err && D.J.size() == 2 && std::fabs( D.J[0] - U.J[0] ) < 1e-6,
           "the ALE term as declared (a mass coefficient reading q; refused before) = its substituted form", D.ok && U.ok? std::fabs( D.J[0] - U.J[0] ): 1. );
    Par P2;  P2.x0 = 0.05;  P2.tau = 0.1;  Res const X = run( P2 );  line( "x(0) = xi + 0.05 sin( 2 pi xi ), u(0) = u0( x ), tau = 0.1:", X );
    check( X.ok && !X.back && X.err < 1e-5, "an initial mesh that is not uniform, u(0, xi) = u0( x ): the exact solution to 1e-5 (the initial system was not square)", X.err );
    Par P3;  P3.tau = 1e-3;  P3.divtau = true;  Res const V = run( P3 );  P3.divtau = false;  P3.subst = true;  Res const T = run( P3 );
    line( "tau = 1e-3, the row DIVIDED by tau:", V );  line( "tau = 1e-3, the row times tau:", T );
    check( V.ok && T.ok && std::fabs( V.err - T.err ) < 0.1*T.err && std::fabs( V.J[0] - T.J[0] ) < 1e-6,
           "the row divided by tau = 1e-3 integrates as the row times tau (its initialisation stopped at the row's round-off)", V.ok && T.ok? std::fabs( V.J[0] - T.J[0] ): 1. ); }

  std::printf( "\n(E) sensitivities through the moving mesh: eps = 5e-2, tau = 1 INPUTS, 6 x 6, x(0) = xi + 0.03 sin( 2 pi xi ), tf = 0.3\n" );
  { Par P;  P.nel = P.nnd = 6;  P.tau = 1.;  P.x0 = 0.03;  P.tf = 0.3;  P.tol = 1e-10;
    double const he = 1e-3*P.eps, ht = 1e-3*P.tau;
    P.mode = 1;  Res const F = run( P );  P.mode = 2;  Res const A = run( P );  P.mode = 0;
    Par Q1 = P;  Q1.eps += he;  Par Q2 = P;  Q2.eps -= he;  Par Q3 = P;  Q3.tau += ht;  Par Q4 = P;  Q4.tau -= ht;
    Res const Ep = run( Q1 ), Em = run( Q2 ), Tp = run( Q3 ), Tm = run( Q4 );
    bool const ok = F.ok && A.ok && Ep.ok && Em.ok && Tp.ok && Tm.ok && F.G.size() == 2 && A.G.size() == 2 && F.G[0].size() == 2 && A.G[0].size() == 2;
    if( !ok ) std::printf( "    %s\n", ( F.ok? A.ok? Ep.ok? Em.ok? Tp.ok? Tm.ok? std::string( "gradient shape" ): Tm.why: Tp.why: Em.why: Ep.why: A.why: F.why ).substr( 0, 230 ).c_str() );
    double efd = 0., efa = 0.;
    if( ok ){
      char const* const nm[2] = { "int u dx", "int (x - xi)^2 dxi" };
      for( size_t j = 0; j < 2; ++j ){
        double const fe = ( Ep.J[j] - Em.J[j] )/( 2*he ), ft = ( Tp.J[j] - Tm.J[j] )/( 2*ht );
        std::printf( "    %-20s d/deps: forward % .8e, adjoint % .8e, central difference % .8e\n", nm[j], F.G[0][j], A.G[0][j], fe );
        std::printf( "    %-20s d/dtau: forward % .8e, adjoint % .8e, central difference % .8e\n", "", F.G[1][j], A.G[1][j], ft );
        efd = std::max( efd, std::fabs( F.G[0][j] - fe )/std::fabs( fe ) );  efa = std::max( efa, std::fabs( A.G[0][j] - F.G[0][j] )/std::fabs( F.G[0][j] ) );
        if( j == 1 ){ efd = std::max( efd, std::fabs( F.G[1][j] - ft )/std::fabs( ft ) );  efa = std::max( efa, std::fabs( A.G[1][j] - F.G[1][j] )/std::fabs( F.G[1][j] ) ); } } }
    check( ok, "eps and tau as inputs -- tau a mass coefficient reading an input: values, forward and adjoint sensitivities" );
    check( ok && efd < 1e-5, "forward = central difference to 1e-5: d/deps of both outputs, d/dtau of the mesh displacement", efd );
    check( ok && efa < 1e-6, "adjoint = forward to 1e-6, the same three", efa ); }

  std::printf( "\n(F) the ALE term with u_x written as the derivative it is; and what is refused, by name\n" );
  { Par P;  P.deriv = true;  Res const R = run( P );  line( "the ALE term as x_t u_xi / x_xi:", R );
    Par Pd;  Res const Rd = run( Pd );
    check( R.ok && Rd.ok && std::fabs( R.err - Rd.err ) < 0.05*Rd.err, "a derivative in a mass coefficient: taken through the nodes of the row's element (refused until 14 Nov 2026);"
           " the error of the declared form, where q = u_x is a state, within 5%", R.ok && Rd.ok? std::fabs( R.err - Rd.err )/Rd.err: 9. );
    Par P2;  P2.speed = true;  Res const R2 = run( P2 );  line( "the mesh speed as an algebraic state v:", R2 );
    check( !R2.setup && R2.why.find( "structural index > 1" ) != std::string::npos, "x_t = v, tau v = g_xi: refused, structural index > 1" );
    // the consistent initialisation AS ONE SYSTEM (INITIAL.DECOMPOSITION = MONOLITHIC, the default until 28 Nov 2026)
    // solves for the state AND its rate at once; from a mesh that is not uniform at a small tau the rate is large
    // (x_t ~ 1e3) and multiplies q in the declared row, and the line search on the residual norm crawls (|F| = 44 -> 41
    // in 200 iterations, 26 in 1000; plain Newton converges: --monolithic --no-linesearch)
    Par P3;  P3.x0 = 0.05;  P3.mono = true;  Res const R3 = run( P3 );  line( "x(0) = xi + 0.05 sin( 2 pi xi ), tau = 1e-2, as one system:", R3 );
    check( R3.setup && !R3.ok && R3.why.find( "initial-condition solve" ) != std::string::npos && R3.why.find( "line search" ) != std::string::npos,
           "the declared form from a non-uniform mesh at tau = 1e-2, as one system: the initialisation's stall is refused by name" );
    P3.nols = true;  Res const R4 = run( P3 );  line( "... with plain Newton (INITIAL.KIN.LINESEARCH off):", R4 );
    check( R4.ok && !R4.back && R4.err < 1e-5, "... and integrates with the line search off: the exact solution to 1e-5", R4.err );
    // the same system by its block lower-triangular form (26 Nov 2026; the DEFAULT since 28 Nov 2026 -- no option set
    // here): 514 diagonal blocks in 8 levels; level by level, the line search on, it converges -- the rate rows are
    // solved after the states they multiply
    P3.nols = false;  P3.mono = false;  Res const R5 = run( P3 );  line( "... by its block-triangular form (the default), the line search on:", R5 );
    double d5 = 9.;  if( R4.ok && R5.ok && R4.u.size() == R5.u.size() ){ d5 = 0.;  for( size_t k = 0; k < R4.u.size(); ++k ) d5 = std::max( d5, std::max( std::fabs( R4.u[k] - R5.u[k] ), std::fabs( R4.x[k] - R5.x[k] ) ) ); }
    check( R5.ok && !R5.back && R5.err < 1e-5 && d5 < 1e-7, "... and level by level with the line search on: it converges, plain Newton's values to 1e-7", d5 );
    // ... and with the line search OFF (28 Nov 2026): a level's Newton step is bounded as the whole system's is.  It was
    // bounded by its own unknowns' norm -- level 4, 18 values of q seeded at zero: a bound of 1, five clipped steps, refused
    P3.nols = true;  Res const R6 = run( P3 );  line( "... by its block-triangular form, the line search off:", R6 );
    double d6 = 9.;  if( R4.ok && R6.ok && R4.u.size() == R6.u.size() ){ d6 = 0.;  for( size_t k = 0; k < R4.u.size(); ++k ) d6 = std::max( d6, std::max( std::fabs( R4.u[k] - R6.u[k] ), std::fabs( R4.x[k] - R6.x[k] ) ) ); }
    check( R6.ok && !R6.back && R6.err < 1e-5 && d6 < 1e-7, "... and level by level with the line search off: the same (a level's step was bounded by its own unknowns: refused at level 4)", d6 ); }

  std::printf( "\n(G) the model declared in the physical coordinate, the map given (FFModel::set_coordinate_map): the library writes the rows of u\n" );
  { auto diff = []( Res const& a, Res const& b ){ double d = 9.;
      if( a.ok && b.ok && a.u.size() == b.u.size() ){ d = 0.;  for( size_t k = 0; k < a.u.size(); ++k ) d = std::max( d, std::max( std::fabs( a.u[k] - b.u[k] ), std::fabs( a.x[k] - b.x[k] ) ) ); }  return d; };
    Par P;  P.smooth = 0.1;  P.tau = 1e-2;
    Par H = P;  H.weighted = true;  Par Q = P;  Q.phys = true;
    Res const A = run( H ), B = run( Q ), C = run( P );
    line( "MMPDE5, the rows by hand, times x_xi:", A );  line( "declared in x, the map x and x_xi given:", B );  line( "the rows as this study declared them:", C );
    std::printf( "    max difference at the nodes (u and x), declared in x - by hand times x_xi: %.1e;  - as declared: %.1e\n", diff( A, B ), diff( C, B ) );
    check( diff( A, B ) < 1e-9, "declared in x = the rows written by hand times x_xi, the map a field with its own equations, to 1e-9", diff( A, B ) );
    check( B.ok && C.ok && diff( C, B ) < 1e-5 && B.err < 2.*C.err, "the rows as declared (not times x_xi) are within 1e-5 of them, and no more accurate than half their error", diff( C, B ) );
    std::printf( "    read at a point, the map a field: eval_coordinate_map at a node - the map's nodal value %.1e;  eval_solution at that image - the nodal value of u %.1e\n", B.rdmap, B.rdu );
    check( B.ok && B.rdmap >= 0. && B.rdmap < 1e-13 && B.rdu < 1e-10, "eval_solution on a map that is a field: inverted through the element's interpolant of the map -- the nodal values at the nodes' images, to 1e-10", B.rdu );
    // (a tolerance below 1e-8 is not asked here: at 1e-10 IDAS fails at t = 0 on this case, the hand rows included)
    Par Pp;  Pp.prescribed = 0.5;  Par Hp = Pp;  Hp.weighted = true;  Par Qp = Pp;  Qp.phys = true;
    Res const Ap = run( Hp ), Bp = run( Qp );
    std::printf( "    a prescribed motion: %.1e (the row declared in x carries the rate of the map, the hand row its closed form: the integration tolerance)\n", diff( Ap, Bp ) );
    check( diff( Ap, Bp ) < 1e-7, "a prescribed motion: the same to 1e-7, the integration tolerance being 1e-8", diff( Ap, Bp ) ); }

  if( repro ){
    std::printf( "\n(R1) the UNSMOOTHED arc-length monitor, eps = 5e-2 on 10 x 8 (not gated)\n" );
    for( double tau : { 100., 10., 1. } ){ Par P;  P.smooth = 0.;  P.tau = tau;  char b[64]; std::snprintf( b, sizeof b, "tau = %g:", tau );  line( b, run( P ) ); }
    // (the substituted form: as declared the static row is  u_t - x_t q = 0, all of it under d_t, and a row with no
    // remainder is refused -- "domain variable xi declared but not used" -- on the error stream only)
    { Par P;  P.smooth = 0.;  P.tau = 100.;  P.stat = true;  P.subst = true;  P.tf = 0.05;  line( "a STATIC profile, tau = 100, tf = 0.05:", run( P ) ); }
    std::printf( "\n(R2) eps = 5e-3 on 10 x 8, tau = 1e-2, s = 0.05: the mesh map inside the elements (not gated)\n" );
    for( double tf : { 0.2, 0.3, 0.38, 0.5 } ){ Par P;  P.eps = 5e-3;  P.tf = tf;  char b[64]; std::snprintf( b, sizeof b, "to tf = %g:", tf );  line( b, run( P ) ); }
    std::printf( "\n(R3) the adjoint of the substituted form, (E)'s model at tau = 0.1 (not gated)\n" );
    { Par P;  P.nel = P.nnd = 6;  P.tau = 0.1;  P.x0 = 0.03;  P.tf = 0.3;  P.tol = 1e-10;  P.mode = 2;
      Res const D = run( P );  P.subst = true;  Res const U = run( P );
      if( D.ok ) std::printf( "    %-46s d int u dx / d eps = % .8e\n", "as declared:", D.G[0][0] ); else line( "as declared:", D );
      if( U.ok ) std::printf( "    %-46s d int u dx / d eps = % .8e\n", "substituted:", U.G[0][0] ); else line( "substituted:", U ); }
  }
  std::printf( "\n  DAESLV_molburger_move: %d passed, %d failed -- %s\n", npass, nfail, nfail? "FAILURES": "ALL PASS" );
  return nfail? 1: 0;
}

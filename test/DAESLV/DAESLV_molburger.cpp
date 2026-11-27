// DAESLV_molburger -- Burgers' equation on a FIXED mesh by the METHOD OF LINES, against OCFESLV and the exact solution.
// The MoL port of OCFE_Burger_fixed (same problem, same first-order declaration), and the baseline of a moving mesh
// (DAESLV_molburger_move).
//
//   u_t = eps u_xx - u u_x,  0 < x < 1,  u(t,0) = u(t,1) = 0,  u(0,x) = sin(2 pi x) + 0.5 sin(pi x)
//   (Problem 2 of Huang, Ren & Russell, J. Comput. Phys. 113 (1994)); declared as  u_t = eps q_x - u q,  q = u_x.
//
// The reference is not another discretisation: the Cole-Hopf solution.  u0 is odd about x = 0 and x = 1, so its
// formula holds on the whole line and the ends stay at zero by symmetry:
//   u(x,t) = int (x-y)/t w dy / int w dy,   w = exp( -[ (x-y)^2/(2t) + U0(y) ]/(2 eps) ),   U0 = int_0^y u0,
// positive weights in both integrals (no cancellation), by composite Gauss quadrature.
// Every error below is max |u - exact| at tf = 0.5 over the NODES of the spatial mesh: the method of lines leaves the
// nodal values in val_state(), and a point evaluation declared as an output would cost it one algebraic unknown each.
//
//   (A) eps = 5e-2 on 10 x 8 LGL (the front resolved): DAESLV by MoL under IC_STRONG and IC_TRACE against the exact
//       solution; OCFESLV (marching, IC_STRONG) on the same spatial mesh on a ladder of time meshes -- its distance to
//       MoL falls with the time mesh, toward the spatial error they share; other declarations of the PDE under MoL.
//   (B) MoL, the spatial ladder at eps = 5e-2: 5, 10, 20 elements of 8 nodes.
//   (C) the front sharpening on the FIXED 10 x 8 mesh: eps = 5e-2, 2e-2, 1e-2 for both solvers, and the uniform
//       refinement eps = 1e-2 takes.  MEASURED outside this driver (13 Nov 2026): at eps = 5e-3 the 10 x 8 mesh fails
//       on both solvers (IDAS runs out of steps at t = 0.33, OCFESLV does not converge), 20 elements give noise, 40
//       give 3e-3 and 80 give 6e-5 -- what a moving mesh is for.
//   (D) a mesh whose elements differ in width -- the uniform 10 x 8 with an element of width 0.002 cut in at x = 0.4 --
//       and INTERFACE.ROW_WEIGHT, on both solvers: with the two rows at a face weighed by their elements' widths the
//       refinement costs nothing; weighed equally (the default) it costs 7x.  On FFDom's uniform elements the option
//       changes no digit.
//   (E) INTERFACE.CLOSURE = CLOSURE_GALERKIN (under IC_STRONG), on both solvers: u continuous across the element boundaries, q -- an
//       AUXILIARY, by the LINK rule: its definition row is declared LINK -- one-sided, and the jump of the flux eps q in
//       the row that sums the two sides' PDE rows by their end-node weights.  The numbers gated are those an emulator
//       of the scheme gave BEFORE it was in the library (burgers_closure_integrate.py, 14 Nov 2026): 2.3e-9 on 10 x 8
//       at eps = 5e-2 where the default closure has 7.8e-7, the cut mesh the same with no option to set, 1.3e-4 over six end
//       times at eps = 1e-2 on 20 x 8 where it has 3.2e-3.  The LINK rule itself: the same rows declared
//       INTERIOR make q a field, and the closure is the default one with the widths as weights, digit for digit.  What the
//       A nonlinear diffusion in both forms: in divergence form the auxiliary is the flux; written D(u) u_xx + ..., the
//       coefficient of the flux jump is D(u) at the face's node.  What the closure refuses, by name (not gated here:
//       a coefficient that is not a constant in a row the plan evaluates with an integral or a point evaluation in it).
//   (F) flux boundary conditions under CLOSURE_GALERKIN: a Robin inlet and a Neumann outlet on convection-diffusion
//       (OCFE_PDE20f's operator, a manufactured solution).  The condition is imposed the natural way -- the balance row
//       kept at the boundary node, the condition's residual in place of the one-sided flux -- and the numbers gated are
//       again an emulator's, stated first (convdiff_boundary_closure.py, 15 Nov 2026): 9.8e-5, 9.2e-7, 8.5e-9 on 3, 6, 12
//       elements of 6 nodes, the level of Dirichlet ends, where the collocated condition leaves 7.6e-6 and 1.4e-7 on 6
//       and 12.  The closure under IC_TRACE gives IC_STRONG's solution; under IC_WEAK it is refused by name.
//   (G) the closure on Chebyshev-Gauss-Lobatto elements (24 Nov 2026).
//   (H) the closure on GAUSS and RADAU elements (FFDom::LG, FFDom::LGR; 25 Nov 2026), OCFESLV.  Their elements have no
//       node at a face (Radau: at the upper one), so the term of a face -- the field's multiplier, the jump of the flux, a
//       flux condition -- enters EVERY row of the element, by the value at the face of the row's basis function over the
//       row's quadrature weight; with a node at the face that is the one row of (E) and (F).  The numbers gated are an
//       emulator's, stated first (galerkin_closure_boundary_without_node.py): steady  1.3 u_x - 0.02 u_xx = f, 6 nodes,
//       2 / 4 / 8 / 16 elements, max nodal error.  u given at both ends (the condition, on the trace, holds the place of
//       the end-most row, as the masks declare it): LGR 2.01e-3 2.23e-5 2.27e-7 4.92e-9, LG 9.04e-3 1.25e-4 1.37e-6
//       1.59e-8.  A Robin inlet and a Neumann outlet (lifted; the balance row written at the end-most node too):
//       LGR 1.05e-3 1.45e-5 1.99e-7 3.14e-9, LG 5.90e-4 1.24e-5 2.00e-7 2.90e-9, and the balance of the domain closed
//       to round-off.  Then the problems of (E) and (F) in time.  The method of lines does not take such elements with
//       a second-order operator, under either closure (structural index > 1: a continuity claim on a trace is an
//       algebraic row among differential unknowns) -- as before.
// Clocks are report-only and suppressed under CRONOS_SNAPSHOT.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include "daeslv_idas.hpp"
#include "ocfeslv.hpp"
using namespace mc;

static int npass = 0, nfail = 0;
static void check( bool c, std::string const& w, double v = -1. )
{ std::printf( "  %s  %-92s", c? "PASS": "FAIL", w.c_str() ); if( v >= 0. ) std::printf( " (%.2e)", v ); std::printf( "\n" ); c? ++npass: ++nfail; }
static bool const show_time = std::getenv( "CRONOS_SNAPSHOT" ) == nullptr;
static std::string clk( double s ){ char b[32]; std::snprintf( b, sizeof b, "%.2f s", s ); return show_time? std::string( b ): std::string( "<T>" ); }

static double const kPI = 3.14159265358979323846, TF = 0.5;
static double u0( double x ){ return std::sin( 2*kPI*x ) + 0.5*std::sin( kPI*x ); }
static double U0( double y ){ return ( 1. - std::cos( 2*kPI*y ) )/( 2*kPI ) + ( 1. - std::cos( kPI*y ) )/( 2*kPI ); }
static double exact( double eps, double t, double x )
{
  if( t <= 0. ) return u0( x );
  static double const gx[5] = { -0.9061798459386640, -0.5384693101056831, 0., 0.5384693101056831, 0.9061798459386640 };
  static double const gw[5] = { 0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891 };
  double const L = std::sqrt( 2.*t*( 0.7 + 90.*eps ) ), h = std::min( 0.25*std::sqrt( 2.*eps*t ), 0.01 );   // the weight is below e^-45 beyond L
  size_t const n = (size_t)std::ceil( 2.*L/h );  double const dy = 2.*L/n;
  double Fmin = 1e300;
  for( size_t i = 0; i <= 4*n; ++i ){ double const y = x - L + i*dy/4.;  Fmin = std::min( Fmin, ( x-y )*( x-y )/( 2.*t ) + U0( y ) ); }
  double num = 0., den = 0.;
  for( size_t i = 0; i < n; ++i ) for( int k = 0; k < 5; ++k ){
    double const y = x - L + ( i + 0.5 + 0.5*gx[k] )*dy, w = gw[k]*std::exp( -( ( x-y )*( x-y )/( 2.*t ) + U0( y ) - Fmin )/( 2.*eps ) );
    num += w*( x-y )/t;  den += w; }
  return num/den;
}
static double maxdiff( std::vector<double> const& a, std::vector<double> const& b )
{ if( a.empty() || a.size() != b.size() ) return 1.; double d = 0.; for( size_t i = 0; i < a.size(); ++i ) d = std::max( d, std::fabs( a[i]-b[i] ) ); return d; }
static std::vector<double> exact_at( double eps, std::vector<double> const& z ){ std::vector<double> e; for( double x : z ) e.push_back( exact( eps, TF, x ) ); return e; }

// the PDE, declared on either solver.  form 0: first order by hand, as OCFE_Burger_fixed; 1: second order as written
// (the solver reduces it); 2: conservative, u_t = ( eps u_x - u^2/2 )_x
template <typename OC>
static void declare( OC& oc, FFGraph& G, FFVar& t, FFVar& x, FFVar& u, double eps, size_t nel, size_t nnd, size_t nelt, size_t nndt, int form )
{
  FFPartial OpP;
  t = G.add_var( "t" );  x = G.add_var( "x" );  u = G.add_var( "u(t,x)" );
  oc.add_domain( t, FFDom( 0., TF, nelt, FFDom::LGR, nndt ) );  oc.add_domain( x, FFDom( 0., 1., nel, FFDom::LGL, nnd ) );
  oc.set_evolution_domain( t );
  oc.add_state( u, { t, x } );
  int const ALL = FFDom::ALL, LB = FFDom::LB, UB = FFDom::UB, TI = ALL - LB, XI = ALL - LB - UB;
  typename OC::EqnOptions io( OC::EqnRole::INTERIOR, 0 ), ib( OC::EqnRole::BOUNDARY, 0 ), ii( OC::EqnRole::INITIAL, 0 );
  if( form == 0 ){ FFVar q = G.add_var( "q(t,x)" );  oc.add_state( q, { t, x } );
    oc.add_equation( OpP( u, t ) - eps*OpP( q, x ) + u*q, { t, x }, { TI, XI }, io );
    oc.add_equation( q - OpP( u, x ), { t, x }, { ALL, ALL }, io );
    oc.update_ref( q, [x]( typename OC::t_Coord const& c ){ double const z = c.at( x ); return 2*kPI*std::cos( 2*kPI*z ) + 0.5*kPI*std::cos( kPI*z ); } ); }
  else if( form == 1 ) oc.add_equation( OpP( u, t ) - eps*OpP( OpP( u, x ), x ) + u*OpP( u, x ), { t, x }, { TI, XI }, io );
  else                 oc.add_equation( OpP( u, t ) - OpP( eps*OpP( u, x ) - 0.5*u*u, x ), { t, x }, { TI, XI }, io );
  oc.add_equation( u - ( sin( 2.*kPI*x ) + 0.5*sin( kPI*x ) ), { t, x }, { LB, ALL }, ii );
  oc.add_equation( u, { t, x }, { TI, LB }, ib );
  oc.add_equation( u, { t, x }, { TI, UB }, ib );
  oc.update_ref( u, [x]( typename OC::t_Coord const& c ){ return u0( c.at( x ) ); } );
}

struct Res { bool ok = false; std::string why; std::vector<double> z, u; double sec = 0.; size_t n = 0, steps = 0; };   // z: the nodes, u: u(tf, z)

// DAESLV by the method of lines: the t mesh is only the span.  The nodal values of u at tf, in mesh order.
static Res mol( double eps, size_t nel, size_t nnd, int imp, int form = 0, double tol = 1e-9 )
{
  Res R;  auto const t0 = std::chrono::steady_clock::now();
  FFGraph G;  DAESLV_IDAS S( &G );  FFVar t, x, u;  FFIntegral OpI;
  declare( S, G, t, x, u, eps, nel, nnd, 1, 2, form );
  S.add_output( OpI( u, x ), { t }, { TF } );
  S.options.INTERFACE.IMPOSITION = imp == 0? OCFEMOL::Options::IC_STRONG: imp == 1? OCFEMOL::Options::IC_TRACE: OCFEMOL::Options::IC_WEAK;
  S.options.DISPLAY_LEVEL = 0;  S.options.SOLVE.VERBOSE = 0;  S.options.SOLVE.RTOL = S.options.SOLVE.ATOL = tol;
  std::ostringstream os;  auto* old = std::cerr.rdbuf( os.rdbuf() );  auto* oldo = std::cout.rdbuf( os.rdbuf() );  bool su = false;
  try{ su = S.setup(); } catch( std::exception const& e ){ R.why = std::string( "setup threw: " ) + e.what(); }
  if( su ){ R.n = S.nx();
    try{ if( S.solve( std::vector<FFModel::InputVal>{} ) == DAESLV_IDAS::NORMAL ){
           auto const& X = S.val_state().back();  auto const* M = S.semidiscrete_model();
           auto const& col = M->field_columns( u );  auto const& nod = M->field_nodes( u );
           for( size_t k = 0; k < col.size(); ++k ){ R.u.push_back( X[col[k]] );  for( auto const& [dv, z] : nod[k] ) if( dv.id() == x.id() ) R.z.push_back( z ); }
           R.steps = S.stats_solve.numSteps;  R.ok = R.z.size() == R.u.size(); }
         else R.why = "solve: " + S.extract_error(); }
    catch( std::exception const& e ){ R.why = std::string( "solve threw: " ) + e.what(); } }
  else if( R.why.empty() ){ R.why = "setup: " + S.extract_error();          // the semi-discretisation names its reason on the error stream
    std::string const m = os.str();  size_t const p = m.find( "SAT_ENERGY:" );  if( p != std::string::npos ) R.why = "refused -- " + m.substr( p, m.find( '\n', p ) - p ); }
  std::cerr.rdbuf( old );  std::cout.rdbuf( oldo );
  R.sec = std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count();
  return R;
}

// OCFESLV, collocation in t and x: marching over the time elements, IC_STRONG
static Res ocfe( double eps, size_t nel, size_t nnd, size_t nelt, size_t nndt, std::vector<double> const& z, bool march = true, int form = 0, double tol = 1e-10 )
{
  Res R;  auto const t0 = std::chrono::steady_clock::now();
  FFGraph G;  OCFESLV oc( &G );  FFVar t, x, u;
  declare( oc, G, t, x, u, eps, nel, nnd, nelt, nndt, form );
  oc.options.INTERFACE.IMPOSITION = OCFESLV::Options::IC_STRONG;  oc.options.SOLVE.MARCHING = march;
  oc.options.SOLVE.RES_TOL = tol;  oc.options.SOLVE.MAX_ITER = 60;  oc.options.DISPLAY_LEVEL = 0;
  std::ostringstream os;  auto* old = std::cerr.rdbuf( os.rdbuf() );  auto* oldo = std::cout.rdbuf( os.rdbuf() );
  try{
    if( !oc.setup() ) R.why = "setup failed";
    else{ std::vector<double> var, inp;  oc.init( var, inp );  R.n = var.size();
      auto const rep = oc.solve( var.data(), nullptr, nullptr );
      if( !rep.converged ) R.why = "not converged";
      else{ for( double zk : z ){ typename OCFESLV::t_Coord pt;  pt[t] = TF;  pt[x] = zk;  R.u.push_back( oc.eval_colloc<double>( u, pt, var.data(), nullptr, nullptr ) ); }  R.z = z;  R.ok = true; } } }
  catch( std::exception const& e ){ R.why = std::string( "threw: " ) + e.what(); }
  std::cerr.rdbuf( old );  std::cout.rdbuf( oldo );
  R.sec = std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count();
  return R;
}

// (D): the first-order form on the elements of breakpoints b (FFDom's uniform elements if b is empty), by the method
// of lines (nelt = 0) or OCFESLV marching on nelt time elements of 4 nodes; the error at the nodes against the exact solution
static double cut_error( std::vector<double> const& b, size_t nelt, bool width, std::vector<double>* un = nullptr )
{
  double const eps = 5e-2;  double err = 1.;
  static double const lgl[8] = { -1., -0.8717401485096066, -0.5917001814331423, -0.2092992179024789, 0.2092992179024789, 0.5917001814331423, 0.8717401485096066, 1. };
  auto decl = [&]( auto& S, FFGraph& G, FFVar& t, FFVar& x, FFVar& u ){
    FFPartial OpP;  FFVar q = G.add_var( "q" );  t = G.add_var( "t" );  x = G.add_var( "x" );  u = G.add_var( "u" );
    S.add_domain( t, nelt? FFDom( 0., TF, nelt, FFDom::LGR, 4 ): FFDom( 0., TF, 1, FFDom::LGR, 2 ) );
    S.add_domain( x, b.empty()? FFDom( 0., 1., 10, FFDom::LGL, 8 ): FFDom( b, FFDom::LGL, 8 ) );  S.set_evolution_domain( t );
    int const ALL = FFDom::ALL, LB = FFDom::LB, UB = FFDom::UB, TI = ALL - LB, XI = ALL - LB - UB;
    FFModel::EqnOptions io( FFModel::EqnRole::INTERIOR, 0 ), ib( FFModel::EqnRole::BOUNDARY, 0 ), ii( FFModel::EqnRole::INITIAL, 0 );
    S.add_state( u, { t, x } );  S.add_state( q, { t, x } );  S.update_ref( q, 0. );
    S.add_equation( OpP( u, t ) - eps*OpP( q, x ) + u*q, { t, x }, { TI, XI }, io );  S.add_equation( q - OpP( u, x ), { t, x }, { ALL, ALL }, io );
    S.add_equation( u - ( sin( 2.*kPI*x ) + 0.5*sin( kPI*x ) ), { t, x }, { LB, ALL }, ii );
    S.add_equation( u, { t, x }, { TI, LB }, ib );  S.add_equation( u, { t, x }, { TI, UB }, ib );
    S.update_ref( u, [x]( FFModel::t_Coord const& c ){ return u0( c.at( x ) ); } ); };
  std::ostringstream os;  auto* old = std::cerr.rdbuf( os.rdbuf() );  auto* oldo = std::cout.rdbuf( os.rdbuf() );
  try{
    if( !nelt ){
      FFGraph G;  DAESLV_IDAS S( &G );  FFVar t, x, u;  FFIntegral OpI;  decl( S, G, t, x, u );  S.add_output( OpI( u, x ), { t }, { TF } );
      S.options.INTERFACE.IMPOSITION = OCFEMOL::Options::IC_STRONG;  if( width ) S.options.INTERFACE.ROW_WEIGHT = OCFEMOL::Options::ROW_WEIGHT_WIDTH;
      S.options.DISPLAY_LEVEL = 0;  S.options.SOLVE.VERBOSE = 0;  S.options.SOLVE.RTOL = S.options.SOLVE.ATOL = 1e-9;
      if( S.setup() && S.solve( std::vector<FFModel::InputVal>{} ) == DAESLV_IDAS::NORMAL ){
        auto const& X = S.val_state().back();  auto const* M = S.semidiscrete_model();  auto const& cu = M->field_columns( u );  auto const& nod = M->field_nodes( u );
        err = 0.;
        for( size_t k = 0; k < cu.size(); ++k ){ double z = 0.;  for( auto const& [dv, zz] : nod[k] ) if( dv.id() == x.id() ) z = zz;
          err = std::max( err, std::fabs( X[cu[k]] - exact( eps, TF, z ) ) );  if( un ) un->push_back( X[cu[k]] ); } } }
    else{
      FFGraph G;  OCFESLV oc( &G );  FFVar t, x, u;  decl( oc, G, t, x, u );
      oc.options.INTERFACE.IMPOSITION = OCFESLV::Options::IC_STRONG;  if( width ) oc.options.INTERFACE.ROW_WEIGHT = OCFESLV::Options::ROW_WEIGHT_WIDTH;
      oc.options.SOLVE.MARCHING = true;  oc.options.SOLVE.RES_TOL = 1e-10;  oc.options.SOLVE.MAX_ITER = 60;  oc.options.DISPLAY_LEVEL = 0;
      if( oc.setup() ){ std::vector<double> var, inp;  oc.init( var, inp );
        if( oc.solve( var.data(), nullptr, nullptr ).converged ){ err = 0.;
          std::vector<double> bb = b;  if( bb.empty() ) for( int k = 0; k <= 10; ++k ) bb.push_back( k/10. );
          for( size_t e = 0; e + 1 < bb.size(); ++e ) for( size_t k = 0; k < 8; ++k ){
            double const z = 0.5*( bb[e] + bb[e+1] ) + 0.5*( bb[e+1] - bb[e] )*lgl[k];  typename OCFESLV::t_Coord pt;  pt[t] = TF;  pt[x] = z;
            double const v = oc.eval_colloc<double>( u, pt, var.data(), nullptr, nullptr );  err = std::max( err, std::fabs( v - exact( eps, TF, z ) ) );  if( un ) un->push_back( v ); } } } } }
  catch( std::exception const& ){ err = 1.; }
  std::cerr.rdbuf( old );  std::cout.rdbuf( oldo );
  return err;
}

// (E): one declaration under one imposition, by the method of lines (nelt = 0) or OCFESLV marching on nelt x nndt Radau
// time nodes; the error at the nodes of the spatial mesh against the exact solution.
//   decl: "hand"    u_t = eps q_x - u q,  q - u_x = 0 declared INTERIOR      "link"   ... declared LINK
//         "named"   ... LINK, with EqnOptions::defines = q                   "second" u_t = eps (u_x)_x - u u_x
//         "ambiguous"  "link" and a row r - 2 q = 0: q is linear in two rows it is not differentiated in ("+named": defines = q)
//         "third"   u_t = -u_xxx - u u_x  (order three)
//         "cd"      u_t + 1.3 u_x - eps u_xx = f, f such that u = exp(-t) (1 + sin(2 pi x + 0.7)), u given at both ends
//         "flux"    the same with a Robin inlet, 1.3 u - eps u_x = g0(t), and a Neumann outlet, u_x = g1(t)
//         "div"     u_t = ( D(u) u_x )_x + f,  D = eps (1 + u^2),  f such that u = exp(-t) sin(pi x);   "nondiv"  the same, as D u_xx + D' u_x^2
//         "nonlocal"  "nondiv" with the mean of u over the domain added to the row (and to f)
struct Gal { std::string decl = "link";  int imp = 3; /* IC_STRONG: 0 CLOSURE_COLLOCATION, 3 CLOSURE_GALERKIN;  CLOSURE_GALERKIN under 4 IC_TRACE, 5 IC_WEAK */  size_t nel = 10, nnd = 8, nelt = 0, nndt = 6;  double eps = 5e-2, tf = TF, tol = 1e-10;
             std::vector<double> b;  bool width = false;  FFDom::TYPE nodes = FFDom::LGL; };
static Res gal( Gal const& P, double* err = nullptr )
{
  Res R;  auto const t0 = std::chrono::steady_clock::now();
  bool const man = P.decl == "div" || P.decl == "nondiv" || P.decl == "nonlocal";   // the manufactured solution
  bool const cdf = P.decl == "cd" || P.decl == "flux";             // convection-diffusion, its own manufactured solution
  double const UA = 1.3, PH = 0.7;
  auto ref = [&]( double z ){ return cdf? std::exp( -P.tf )*( 1. + std::sin( 2*kPI*z + PH ) ): man? std::exp( -P.tf )*std::sin( kPI*z ): exact( P.eps, P.tf, z ); };
  auto decl = [&]( auto& S, FFGraph& G, FFVar& t, FFVar& x, FFVar& u ){
    typedef typename std::decay<decltype( S )>::type OC;
    FFPartial OpP;  FFVar q = G.add_var( "q" ), r = G.add_var( "r" );  t = G.add_var( "t" );  x = G.add_var( "x" );  u = G.add_var( "u" );
    S.add_domain( t, P.nelt? FFDom( 0., P.tf, P.nelt, FFDom::LGR, P.nndt ): FFDom( 0., P.tf, 1, FFDom::LGR, 2 ) );
    S.add_domain( x, P.b.empty()? FFDom( 0., 1., P.nel, P.nodes, P.nnd ): FFDom( P.b, P.nodes, P.nnd ) );  S.set_evolution_domain( t );
    int const ALL = FFDom::ALL, LB = FFDom::LB, UB = FFDom::UB, TI = ALL - LB, XI = ALL - LB - UB;  double const eps = P.eps;
    typename OC::EqnOptions io( OC::EqnRole::INTERIOR, 0 ), ib( OC::EqnRole::BOUNDARY, 0 ), ii( OC::EqnRole::INITIAL, 0 ), il( OC::EqnRole::LINK, 0 );
    S.add_state( u, { t, x } );
    if( cdf ){
      FFVar const W = 2.*kPI*x + PH, UE = exp( -t )*( 1. + sin( W ) ), UZ = exp( -t )*2.*kPI*cos( W ), UZZ = -exp( -t )*4.*kPI*kPI*sin( W );
      S.add_equation( OpP( u, t ) + UA*OpP( u, x ) - eps*OpP( OpP( u, x ), x ) - ( -UE + UA*UZ - eps*UZZ ), { t, x }, { TI, XI }, io );
      if( P.decl == "cd" ){ S.add_equation( u - UE, { t, x }, { TI, LB }, ib );  S.add_equation( u - UE, { t, x }, { TI, UB }, ib ); }
      else{ S.add_equation( UA*u - eps*OpP( u, x ) - ( UA*UE - eps*UZ ), { t, x }, { TI, LB }, ib );  S.add_equation( OpP( u, x ) - UZ, { t, x }, { TI, UB }, ib ); }
      S.add_equation( u - ( 1. + sin( W ) ), { t, x }, { LB, ALL }, ii ); }
    else if( man ){
      FFVar const ue = exp( -t )*sin( kPI*x ), ux = kPI*exp( -t )*cos( kPI*x ), f = -ue - eps*( -( 1. + ue*ue )*kPI*kPI*ue + 2.*ue*ux*ux );
      if( P.decl == "div" ) S.add_equation( OpP( u, t ) - OpP( eps*( 1. + u*u )*OpP( u, x ), x ) - f, { t, x }, { TI, XI }, io );
      else if( P.decl == "nondiv" ) S.add_equation( OpP( u, t ) - eps*( 1. + u*u )*OpP( OpP( u, x ), x ) - 2.*eps*u*OpP( u, x )*OpP( u, x ) - f, { t, x }, { TI, XI }, io );
      else{ FFIntegral OpI;  S.add_equation( OpP( u, t ) - eps*( 1. + u*u )*OpP( OpP( u, x ), x ) - 2.*eps*u*OpP( u, x )*OpP( u, x ) - f + OpI( u, x ) - 2.*exp( -t )/kPI, { t, x }, { TI, XI }, io ); }
      S.add_equation( u - sin( kPI*x ), { t, x }, { LB, ALL }, ii ); }
    else{
      if( P.decl == "second" )     S.add_equation( OpP( u, t ) - eps*OpP( OpP( u, x ), x ) + u*OpP( u, x ), { t, x }, { TI, XI }, io );
      else if( P.decl == "third" ) S.add_equation( OpP( u, t ) + OpP( OpP( OpP( u, x ), x ), x ) + u*OpP( u, x ), { t, x }, { TI, XI }, io );
      else{ S.add_state( q, { t, x } );  S.update_ref( q, 0. );
        S.add_equation( OpP( u, t ) - eps*OpP( q, x ) + u*q, { t, x }, { TI, XI }, io );
        if( P.decl.find( "named" ) != std::string::npos ) il.defines = q;
        S.add_equation( q - OpP( u, x ), { t, x }, { ALL, ALL }, P.decl == "hand"? io: il );
        if( P.decl.find( "ambiguous" ) == 0 ){ S.add_state( r, { t, x } );  S.update_ref( r, 0. );  S.add_equation( r - 2.*q, { t, x }, { ALL, ALL }, io ); } }
      S.add_equation( u - ( sin( 2.*kPI*x ) + 0.5*sin( kPI*x ) ), { t, x }, { LB, ALL }, ii ); }
    if( !cdf ){ S.add_equation( u, { t, x }, { TI, LB }, ib );  S.add_equation( u, { t, x }, { TI, UB }, ib ); }
    S.update_ref( u, [x, man, cdf, PH]( typename OC::t_Coord const& c ){ return cdf? 1. + std::sin( 2*kPI*c.at( x ) + PH ): man? std::sin( kPI*c.at( x ) ): u0( c.at( x ) ); } ); };
  std::ostringstream os;  auto* old = std::cerr.rdbuf( os.rdbuf() );  auto* oldo = std::cout.rdbuf( os.rdbuf() );
  auto refused = [&]{ std::string const m = os.str();  size_t const p = m.find( "CLOSURE_GALERKIN:" );  return p == std::string::npos? std::string( "setup failed" ): "refused -- " + m.substr( p, m.find( '\n', p ) - p ); };
  try{
    if( !P.nelt ){
      FFGraph G;  DAESLV_IDAS S( &G );  FFVar t, x, u;  FFIntegral OpI;  decl( S, G, t, x, u );  S.add_output( OpI( u, x ), { t }, { P.tf } );
      S.options.INTERFACE.IMPOSITION = P.imp == 4? OCFEMOL::Options::IC_TRACE: P.imp == 5? OCFEMOL::Options::IC_WEAK: OCFEMOL::Options::IC_STRONG;
      if( P.imp >= 3 ) S.options.INTERFACE.CLOSURE = OCFEMOL::Options::CLOSURE_GALERKIN;
      if( P.width ) S.options.INTERFACE.ROW_WEIGHT = OCFEMOL::Options::ROW_WEIGHT_WIDTH;
      S.options.DISPLAY_LEVEL = 0;  S.options.SOLVE.VERBOSE = 0;  S.options.SOLVE.RTOL = S.options.SOLVE.ATOL = P.tol;
      if( !S.setup() ) R.why = refused();
      else if( S.solve( std::vector<FFModel::InputVal>{} ) != DAESLV_IDAS::NORMAL ) R.why = "solve: " + S.extract_error();
      else{ R.n = S.nx();  R.steps = S.stats_solve.numSteps;
        auto const& X = S.val_state().back();  auto const* M = S.semidiscrete_model();  auto const& cu = M->field_columns( u );  auto const& nod = M->field_nodes( u );
        for( size_t k = 0; k < cu.size(); ++k ){ R.u.push_back( X[cu[k]] );  for( auto const& [dv, zz] : nod[k] ) if( dv.id() == x.id() ) R.z.push_back( zz ); }
        R.ok = R.u.size() == R.z.size(); } }
    else{
      FFGraph G;  OCFESLV oc( &G );  FFVar t, x, u;  decl( oc, G, t, x, u );
      oc.options.INTERFACE.IMPOSITION = P.imp == 4? OCFESLV::Options::IC_TRACE: P.imp == 5? OCFESLV::Options::IC_WEAK: OCFESLV::Options::IC_STRONG;
      if( P.imp >= 3 ) oc.options.INTERFACE.CLOSURE = OCFESLV::Options::CLOSURE_GALERKIN;
      if( P.width ) oc.options.INTERFACE.ROW_WEIGHT = OCFESLV::Options::ROW_WEIGHT_WIDTH;
      oc.options.SOLVE.MARCHING = true;  oc.options.SOLVE.RES_TOL = P.tol;  oc.options.SOLVE.MAX_ITER = 60;  oc.options.DISPLAY_LEVEL = 0;
      if( !oc.setup() ) R.why = refused();
      else{ std::vector<double> var, inp;  oc.init( var, inp );  R.n = var.size();
        if( !oc.solve( var.data(), nullptr, nullptr ).converged ) R.why = "not converged";
        else{ static double const lgl[8] = { -1., -0.8717401485096066, -0.5917001814331423, -0.2092992179024789, 0.2092992179024789, 0.5917001814331423, 0.8717401485096066, 1. };
          std::vector<double> bb = P.b;  if( bb.empty() ) for( size_t k = 0; k <= P.nel; ++k ) bb.push_back( (double)k/P.nel );
          static double const lgl6[6] = { -1., -0.7650553239294647, -0.2852315164806451, 0.2852315164806451, 0.7650553239294647, 1. };
          for( size_t e = 0; e + 1 < bb.size() && ( P.nnd == 8 || P.nnd == 6 ); ++e ) for( size_t k = 0; k < P.nnd; ++k ){
            double const z = 0.5*( bb[e] + bb[e+1] ) + 0.5*( bb[e+1] - bb[e] )*( P.nnd == 8? lgl[k]: lgl6[k] );  typename OCFESLV::t_Coord pt;  pt[t] = P.tf;  pt[x] = z;
            R.z.push_back( z );  R.u.push_back( oc.eval_colloc<double>( u, pt, var.data(), nullptr, nullptr ) ); }
          R.ok = !R.u.empty(); } } } }
  catch( std::exception const& e ){ R.why = std::string( "threw: " ) + e.what(); }
  std::cerr.rdbuf( old );  std::cout.rdbuf( oldo );
  if( err ){ *err = 1.;  if( R.ok ){ *err = 0.;  for( size_t k = 0; k < R.u.size(); ++k ) *err = std::max( *err, std::fabs( R.u[k] - ref( R.z[k] ) ) ); } }
  R.sec = std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count();
  return R;
}

// (H) steady  UA u_x - eps u_xx = f  on [0,1], u = sin( 2 pi x + 0.7 ), on OCFESLV; the data of the conditions are constants (the
//     emulator's).  robin: UA u - eps u_x at x = 0 and eps u_x at x = 1 given; else u given at both ends.  err: max nodal error;
//     bal: | outflow - inflow - sum_i w_i f(x_i) |, the outflow UA u(1) - (the flux given there).
struct Steady { bool ok = false;  double err = -1., bal = -1.;  size_t n = 0;  std::string why;  std::vector<double> u; };
static Steady steady( FFDom::TYPE nodes, size_t nel, bool robin, int imp, size_t nnd = 6 )
{
  Steady R;  double const UA = 1.3, eps = 0.02, P2 = 2.*kPI, PH = 0.7;
  std::ostringstream os;  auto* old = std::cerr.rdbuf( os.rdbuf() );  auto* oldo = std::cout.rdbuf( os.rdbuf() );
  try{
    FFGraph G;  FFPartial OpP;  FFVar x = G.add_var( "x" ), u = G.add_var( "u" );
    FFVar const f = UA*P2*cos( P2*x + PH ) + eps*P2*P2*sin( P2*x + PH );
    double const u0 = std::sin( PH ), u1 = std::sin( P2 + PH ), d0 = P2*std::cos( PH ), d1 = P2*std::cos( P2 + PH );
    OCFESLV S( &G );
    S.add_domain( x, FFDom( 0., 1., nel, nodes, nnd ) );
    S.add_state( u, { x } );  S.update_ref( u, [x, P2, PH]( OCFESLV::t_Coord const& c ){ return std::sin( P2*c.at( x ) + PH ); } );
    int const ALL = FFDom::ALL, LB = FFDom::LB, UB = FFDom::UB;
    OCFESLV::EqnOptions io( OCFESLV::EqnRole::INTERIOR, 0 ), ib( OCFESLV::EqnRole::BOUNDARY, 0 );
    S.add_equation( UA*OpP( u, x ) - eps*OpP( OpP( u, x ), x ) - f, { x }, { ALL - LB - UB }, io );
    if( robin ){ S.add_equation( UA*u - eps*OpP( u, x ) - ( UA*u0 - eps*d0 ), { x }, { LB }, ib );  S.add_equation( eps*OpP( u, x ) - eps*d1, { x }, { UB }, ib ); }
    else{ S.add_equation( u - u0, { x }, { LB }, ib );  S.add_equation( u - u1, { x }, { UB }, ib ); }
    S.options.INTERFACE.IMPOSITION = imp == 4? OCFESLV::Options::IC_TRACE: OCFESLV::Options::IC_STRONG;
    if( imp >= 3 ) S.options.INTERFACE.CLOSURE = OCFESLV::Options::CLOSURE_GALERKIN;
    S.options.DISPLAY_LEVEL = 0;  S.options.SOLVE.RES_TOL = 1e-12;  S.options.SOLVE.MAX_ITER = 60;
    if( !S.setup() ){ std::string const m = os.str();  size_t const p = m.find( "CLOSURE_GALERKIN:" );  R.why = p == std::string::npos? std::string( "setup failed" ): "refused -- " + m.substr( p, m.find( '\n', p ) - p ); }
    else{ std::vector<double> var, inp;  S.init( var, inp );  R.n = var.size();
      if( !S.solve( var.data(), nullptr, nullptr ).converged ) R.why = "not converged";
      else{ FFDom D( 0., 1., nel, nodes, nnd );  D.set_nodes();  auto const xr = D.lgnodes();  auto const wr = D.lgweights();
        double sw = 0., src = 0.;  for( double v : wr ) sw += v;  R.err = 0.;
        for( size_t e = 0; e < nel; ++e ) for( size_t k = 0; k < xr.size(); ++k ){
          double const z = ( e + 0.5 + 0.5*xr[k] )/nel;  OCFESLV::t_Coord pt;  pt[x] = z;
          R.u.push_back( S.eval_colloc<double>( u, pt, var.data(), nullptr, nullptr ) );
          R.err = std::max( R.err, std::fabs( R.u.back() - std::sin( P2*z + PH ) ) );
          src += wr[k]/sw/nel*( UA*P2*std::cos( P2*z + PH ) + eps*P2*P2*std::sin( P2*z + PH ) ); }
        OCFESLV::t_Coord p1;  p1[x] = 1.;
        R.bal = std::fabs( UA*S.eval_colloc<double>( u, p1, var.data(), nullptr, nullptr ) - eps*d1 - ( UA*u0 - eps*d0 ) - src );
        R.ok = true; } }
  }
  catch( std::exception const& e ){ R.why = std::string( "threw: " ) + e.what(); }
  catch( ... ){ R.why = "threw"; }
  std::cerr.rdbuf( old );  std::cout.rdbuf( oldo );
  return R;
}

int main()
{
  char const* in[3] = { "IC_STRONG", "IC_TRACE", "IC_WEAK" };
  char const* fn[3] = { "first order (q = u_x)", "second order, as written", "conservative" };

  std::printf( "(A) eps = 5e-2, 10 x 8 LGL, tf = 0.5: the method of lines against the exact solution and OCFESLV\n" );
  { double const eps = 5e-2;
    Res const ms = mol( eps, 10, 8, 0 ), mt = mol( eps, 10, 8, 1 );  auto const ex = exact_at( eps, ms.z );
    std::printf( "    DAESLV, MoL, %-9s: %zu unknowns, %zu steps, %s;  max |u - exact| %.2e\n", in[0], ms.n, ms.steps, clk( ms.sec ).c_str(), maxdiff( ms.u, ex ) );
    std::printf( "    DAESLV, MoL, %-9s: %zu unknowns, %zu steps, %s;  max |u - exact| %.2e\n", in[1], mt.n, mt.steps, clk( mt.sec ).c_str(), maxdiff( mt.u, ex ) );
    check( ms.ok && maxdiff( ms.u, ex ) < 2e-6, "MoL under IC_STRONG: u(tf, .) = the exact solution to 2e-6 at the 80 nodes" + ( ms.ok? std::string(): " -- " + ms.why ), maxdiff( ms.u, ex ) );
    check( mt.ok && maxdiff( mt.u, ms.u ) < 1e-8, "MoL under IC_TRACE = IC_STRONG to 1e-8", maxdiff( mt.u, ms.u ) );
    std::vector<double> dm;
    for( size_t nelt : { 5, 10, 20, 40 } ){
      Res const o = ocfe( eps, 10, 8, nelt, 4, ms.z );  dm.push_back( o.ok? maxdiff( o.u, ms.u ): 1. );
      std::printf( "    OCFESLV, marching, %2zu x 4 LGR in t: %s;  max |u - exact| %.2e;  |OCFESLV - MoL| %.2e%s\n", nelt, clk( o.sec ).c_str(), maxdiff( o.u, ex ), dm.back(), o.ok? "": ( " -- " + o.why ).c_str() ); }
    check( dm[1] < dm[0]/4. && dm[2] < dm[1]/4. && dm[3] < dm[2]/4., "OCFESLV -> MoL as its time mesh is refined: more than 4x closer at each doubling", dm[3] );
    check( dm[3] < 1e-6, "and within 1e-6 of it on 40 time elements: one spatial scheme, two time discretisations", dm[3] );
    Res const om = ocfe( eps, 10, 8, 5, 4, ms.z, false ), o5 = ocfe( eps, 10, 8, 5, 4, ms.z );
    check( om.ok && o5.ok && maxdiff( om.u, o5.u ) < 1e-8, "OCFESLV monolithic = marching on 5 time elements to 1e-8", maxdiff( om.u, o5.u ) );
    std::printf( "    other declarations of the PDE under MoL (max |u - exact|, or why not):\n" );
    for( int form : { 0, 1, 2 } ) for( int imp : { 0, 1, 2 } ){
      if( form == 0 && imp < 2 ) continue;
      if( form == 0 && imp == 2 ){ std::printf( "      %-25s %-9s  not run: the convection hides behind q, no upwind term is formed, and IDAS runs out of steps at t = 0.005 (measured)\n", fn[form], in[imp] );  continue; }
      Res const m = mol( eps, 10, 8, imp, form );
      if( m.ok ) std::printf( "      %-25s %-9s  %.2e  (%zu steps)\n", fn[form], in[imp], maxdiff( m.u, ex ), m.steps );
      else       std::printf( "      %-25s %-9s  %s\n", fn[form], in[imp], m.why.substr( 0, 190 ).c_str() );
      if( form == 2 ) check( m.ok && maxdiff( m.u, ex ) < 2e-6, std::string( "the conservative form under " ) + in[imp] + ": the exact solution to 2e-6", maxdiff( m.u, ex ) );
      if( form == 1 && imp < 2 ) check( m.ok && maxdiff( m.u, ms.u ) < 1e-8, std::string( "the second-order form under " ) + in[imp] + " = the first-order one to 1e-8", maxdiff( m.u, ms.u ) );
      if( form == 1 && imp == 2 ) check( !m.ok && m.why.find( "upwind" ) != std::string::npos, "the second-order form under IC_WEAK is REFUSED by name: a convective coefficient that is not constant" ); } }

  std::printf( "\n(B) MoL, IC_STRONG, eps = 5e-2: the spatial ladder at 8 nodes per element\n" );
  { double const eps = 5e-2;  std::vector<double> e;
    for( size_t nel : { 5, 10, 20 } ){ Res const m = mol( eps, nel, 8, 0, 0, 1e-11 );  e.push_back( m.ok? maxdiff( m.u, exact_at( eps, m.z ) ): 1. );
      std::printf( "    %2zu elements: %4zu unknowns, %4zu steps, %s;  max |u - exact| %.2e\n", nel, m.n, m.steps, clk( m.sec ).c_str(), e.back() ); }
    check( e[1] < e[0]/10. && e[2] < e[1]/100., "5 -> 10 elements gains more than 10x, 10 -> 20 more than 100x (degree 7: 2^8 = 256 at best)", e[2] ); }

  std::printf( "\n(C) the front sharpening on the FIXED 10 x 8 mesh, and the uniform refinement it takes\n" );
  { std::vector<double> em, eo;
    for( double eps : { 5e-2, 2e-2, 1e-2 } ){
      Res const m = mol( eps, 10, 8, 0 );  auto const ex = exact_at( eps, m.z );  Res const o = ocfe( eps, 10, 8, 20, 4, m.z );
      em.push_back( m.ok? maxdiff( m.u, ex ): 1. );  eo.push_back( o.ok? maxdiff( o.u, ex ): 1. );
      double slope = 0.;  for( int s = 0; s <= 2000; ++s ) slope = std::max( slope, std::fabs( exact( eps, TF, s/2000. + 1e-5 ) - exact( eps, TF, s/2000. - 1e-5 ) )/2e-5 );
      std::printf( "    eps %.0e (max |u_x| at tf %5.1f):  MoL %.2e (%3zu steps, %s)   OCFESLV 20 x 4 %.2e (%s)%s%s\n", eps, slope, em.back(), m.steps, clk( m.sec ).c_str(), eo.back(), clk( o.sec ).c_str(),
                   m.ok? "": ( "  MoL: " + m.why.substr( 0, 60 ) ).c_str(), o.ok? "": ( "  OCFESLV: " + o.why ).c_str() ); }
    check( em[0] < em[1] && em[1] < em[2], "MoL: the error on the fixed mesh grows as the front sharpens", em[2] );
    check( em[2] > 1e3*em[0], "by more than 1000x from eps = 5e-2 to 1e-2", em[2]/em[0] );
    check( eo[2] < 2.*em[2] && em[2] < 2.*eo[2], "OCFESLV and MoL lose the same accuracy at eps = 1e-2: the spatial mesh, not the solver", eo[2] );
    double const eps = 1e-2;  std::vector<double> e{ em[2] };
    for( size_t nel : { 20, 40 } ){ Res const m = mol( eps, nel, 8, 0 );  e.push_back( m.ok? maxdiff( m.u, exact_at( eps, m.z ) ): 1. );
      std::printf( "    eps 1e-2, %2zu elements: %4zu unknowns, %4zu steps, %s;  max |u - exact| %.2e%s\n", nel, m.n, m.steps, clk( m.sec ).c_str(), e.back(), m.ok? "": ( " -- " + m.why.substr( 0, 80 ) ).c_str() ); }
    check( e[2] < 1e-5 && e[1] > 1e-5, "eps = 1e-2 to 1e-5 takes 40 uniform elements of 8 nodes (20 do not)", e[2] ); }

  std::printf( "\n(D) elements that differ in width, eps = 5e-2: 10 x 8 and an element of width 0.002 cut in at x = 0.4; INTERFACE.ROW_WEIGHT\n" );
  { std::vector<double> cut;  for( int k = 0; k <= 10; ++k ){ cut.push_back( k/10. );  if( k == 4 ) cut.push_back( 0.402 ); }
    std::vector<double> ue, uw;
    double const m0 = cut_error( {}, 0, false, &ue ), me = cut_error( cut, 0, false ), mw = cut_error( cut, 0, true );
    cut_error( {}, 0, true, &uw );
    double const o0 = cut_error( {}, 40, false ), oe = cut_error( cut, 40, false ), ow = cut_error( cut, 40, true );
    std::printf( "    method of lines:            uniform %.2e;  with the cut: EQUAL %.2e, WIDTH %.2e\n", m0, me, mw );
    std::printf( "    OCFESLV, 40 time elements:  uniform %.2e;  with the cut: EQUAL %.2e, WIDTH %.2e\n", o0, oe, ow );
    check( mw < 1.05*m0 && me > 3.*m0, "MoL: the rows at a face weighed by the widths, the cut costs nothing; weighed equally, more than 3x", me/mw );
    check( ow < 1.05*o0 && oe > 3.*o0, "OCFESLV: the same", oe/ow );
    check( m0 < 1e-6 && ue.size() == uw.size() && !ue.empty() && maxdiff( ue, uw ) == 0., "ROW_WEIGHT_WIDTH on FFDom's uniform elements: no digit changes", maxdiff( ue, uw ) ); }

  std::printf( "\n(E) INTERFACE.CLOSURE = CLOSURE_GALERKIN (IC_STRONG): u continuous, q one-sided (an auxiliary, by the LINK rule), the flux jump in the PDE row\n" );
  { // the numbers of the emulator, stated before the closure was in the library; IC_STRONG beside them
    double eg, es, en, e2, ehg, ehs;
    Gal L;  Res const g = gal( L, &eg );
    Gal H;  H.decl = "hand";  H.imp = 0;  Res const st = gal( H, &es );
    std::printf( "    method of lines, 10 x 8, eps = 5e-2:  CLOSURE_GALERKIN %.2e (%zu unknowns, %zu steps, %s);  CLOSURE_COLLOCATION %.2e\n", eg, g.n, g.steps, clk( g.sec ).c_str(), es );
    check( g.ok && eg < 3e-9, "MoL under CLOSURE_GALERKIN: the exact solution to 3e-9 on 10 x 8 (the emulator: 2.3e-9)" + ( g.ok? std::string(): " -- " + g.why ), eg );
    check( st.ok && es > 100.*eg, "more than 100x below CLOSURE_COLLOCATION on the same mesh, with as many unknowns", es/eg );
    Gal N = L;  N.decl = "named";  Res const gn = gal( N, &en );   Gal S2 = L;  S2.decl = "second";  Res const g2 = gal( S2, &e2 );
    check( gn.ok && maxdiff( gn.u, g.u ) < 1e-12, "the definition's state NAMED (EqnOptions::defines) or inferred: one plan", maxdiff( gn.u, g.u ) );
    check( g2.ok && maxdiff( g2.u, g.u ) < 1e-10, "the second-order declaration (the solver's own LINK rows) = the first-order one declared LINK, to 1e-10", maxdiff( g2.u, g.u ) );
    // THE LINK RULE: declared INTERIOR, q is a field -- continuous -- and the closure is IC_STRONG's with the widths
    Gal HG = H;  HG.imp = 3;  Res const hg = gal( HG, &ehg );   Gal HW = H;  HW.width = true;  Res const hw = gal( HW, &ehs );
    std::printf( "    the definition rows declared INTERIOR (q a field): CLOSURE_GALERKIN %.2e;  CLOSURE_COLLOCATION with ROW_WEIGHT_WIDTH %.2e\n", ehg, ehs );
    check( hg.ok && hw.ok && maxdiff( hg.u, hw.u ) < 1e-12 && ehg > 1e-7, "the LINK rule: declared INTERIOR the same rows give CLOSURE_COLLOCATION with the widths, node by node", maxdiff( hg.u, hw.u ) );
    // elements that differ in width: nothing to set
    std::vector<double> cut;  for( int k = 0; k <= 10; ++k ){ cut.push_back( k/10. );  if( k == 4 ) cut.push_back( 0.402 ); }
    double ec, e5, e20, eo, eoc, eos;
    Gal C = L;  C.b = cut;  Res const gc = gal( C, &ec );
    Gal L5 = L;  L5.nel = 5;  Res const g5 = gal( L5, &e5 );   Gal L20 = L;  L20.nel = 20;  L20.tol = 1e-12;  Res const g20 = gal( L20, &e20 );
    std::printf( "    with an element of width 0.002 cut in at x = 0.4: %.2e;   5 elements %.2e, 20 elements %.2e\n", ec, e5, e20 );
    check( gc.ok && ec < 3e-9, "elements that differ in width: the same error, no option to set (the emulator: 2.3e-9)", ec );
    check( g5.ok && g20.ok && e5 < 1.2e-6 && e20 < 1e-10, "5 elements within 1.2e-6 (the emulator: 1.0e-6), 20 within 1e-10", e20 );
    // OCFESLV, the time mesh fine enough for the spatial error to show
    Gal O = L;  O.nelt = 40;  Res const go = gal( O, &eo );   Gal OC = O;  OC.b = cut;  Res const goc = gal( OC, &eoc );   Gal OS = H;  OS.nelt = 40;  Res const gos = gal( OS, &eos );
    std::printf( "    OCFESLV, marching, 40 x 6 Radau nodes in t:  CLOSURE_GALERKIN %.2e, with the cut %.2e (%s);  CLOSURE_COLLOCATION %.2e\n", eo, eoc, clk( go.sec ).c_str(), eos );
    check( go.ok && goc.ok && eo < 3e-9 && eoc < 3e-9, "OCFESLV under CLOSURE_GALERKIN: the exact solution to 3e-9, with the cut too" + ( go.ok? std::string(): " -- " + go.why ), eo );
    check( gos.ok && eos > 100.*eo, "more than 100x below its own CLOSURE_COLLOCATION", eos/eo );
    // the front sharper: six end times, as the moving-mesh drivers judge a mesh
    double mg = 0., ms = 0.;
    for( double tf : { 0.25, 0.3, 0.35, 0.4, 0.45, 0.5 } ){ double a, b;
      Gal A = L;  A.eps = 1e-2;  A.nel = 20;  A.tf = tf;  A.tol = 1e-9;  gal( A, &a );   Gal B = A;  B.decl = "hand";  B.imp = 0;  gal( B, &b );  mg = std::max( mg, a );  ms = std::max( ms, b ); }
    std::printf( "    eps = 1e-2 on 20 x 8, the largest error over tf = 0.25 .. 0.5:  CLOSURE_GALERKIN %.2e;  CLOSURE_COLLOCATION %.2e\n", mg, ms );
    check( mg < 2e-4 && ms > 10.*mg, "eps = 1e-2 on 20 x 8: within 2e-4 over six end times (the emulator: 1.3e-4), more than 10x below CLOSURE_COLLOCATION", mg );
    // a nonlinear diffusion: in divergence form the auxiliary is the FLUX, and its jump is what the row receives;
    // written D(u) u_xx + D'(u) u_x^2, the auxiliary is u_x and the coefficient of its jump is D(u) at the face's node
    double dg, ds, ng[3], ns[3];
    Gal D;  D.decl = "div";  D.eps = 0.5;  D.nel = 4;  D.nnd = 6;  Res const d1 = gal( D, &dg );   Gal DS = D;  DS.imp = 0;  Res const d2 = gal( DS, &ds );
    std::printf( "    u_t = ( eps (1 + u^2) u_x )_x + f on 4 x 6, against the solution f is made for:  CLOSURE_GALERKIN %.2e;  CLOSURE_COLLOCATION %.2e\n", dg, ds );
    check( d1.ok && d2.ok && dg < 1e-6 && ds > 10.*dg, "a nonlinear diffusion in divergence form: its flux is the auxiliary; within 1e-6, more than 10x below CLOSURE_COLLOCATION" + ( d1.ok? std::string(): " -- " + d1.why ), dg );
    bool nok = true;
    for( int k = 0; k < 3; ++k ){ Gal N2 = D;  N2.decl = "nondiv";  N2.nel = 2 << k;  nok = gal( N2, &ng[k] ).ok && nok;  N2.imp = 0;  nok = gal( N2, &ns[k] ).ok && nok; }
    std::printf( "    the same written eps (1 + u^2) u_xx + 2 eps u u_x^2, on 2, 4, 8 x 6:  CLOSURE_GALERKIN %.2e %.2e %.2e;  CLOSURE_COLLOCATION %.2e %.2e %.2e\n", ng[0], ng[1], ng[2], ns[0], ns[1], ns[2] );
    check( nok && ng[1] < ng[0]/30. && ng[2] < ng[1]/30., "... not in divergence form: taken, the coefficient of the flux jump evaluated at the node; more than 30x per doubling", ng[1] );
    check( nok && ns[0] > 10.*ng[0] && ns[1] > 10.*ng[1] && ns[2] > 10.*ng[2], "and more than 10x below CLOSURE_COLLOCATION on each of the three meshes", ns[1]/ng[1] );
    double nl;  Gal NL = D;  NL.decl = "nonlocal";  Res const d3 = gal( NL, &nl );
    check( d3.ok && nl < 3.*ng[1], "with the mean of u over the domain in the row as well (a lumped state by then): the same accuracy" + ( d3.ok? std::string(): " -- " + d3.why ), nl );
    // what the closure does not cover is refused by name
    std::printf( "    refused by setup(), the reason on the error stream:\n" );
    struct Case { char const* decl;  FFDom::TYPE nodes;  char const* word;  char const* what; };
    for( Case const& c : { Case{ "third", FFDom::LGL, "order three", "an operator of order three: an auxiliary differentiated by another definition row" },
                           Case{ "ambiguous", FFDom::LGL, "EqnOptions::defines", "a LINK row that does not say which state it defines (q is linear in two rows)" } } ){
      Gal X;  X.decl = c.decl;  X.nodes = c.nodes;
      Res const r = gal( X );
      std::printf( "      %s\n", r.ok? "NOT refused": r.why.substr( 0, 150 ).c_str() );
      check( !r.ok && r.why.find( "refused" ) == 0 && r.why.find( c.word ) != std::string::npos, std::string( "refused by name: " ) + c.what ); }
    double ea;  Gal AN;  AN.decl = "ambiguous+named";  Res const an = gal( AN, &ea );
    check( an.ok && ea < 3e-9, "... and taken once the state is named", ea ); }

  std::printf( "\n(F) flux boundary conditions under CLOSURE_GALERKIN: u_t + 1.3 u_x - 0.02 u_xx = f, a Robin inlet and a Neumann outlet, 6 nodes\n" );
  { double eg[3], ec[3], ed[3];  bool ok = true;
    for( int k = 0; k < 3; ++k ){
      Gal F;  F.decl = "flux";  F.eps = 0.02;  F.nnd = 6;  F.nel = 3 << k;  F.tol = 1e-11;  ok = gal( F, &eg[k] ).ok && ok;
      Gal C = F;  C.imp = 0;  ok = gal( C, &ec[k] ).ok && ok;   Gal D = F;  D.decl = "cd";  ok = gal( D, &ed[k] ).ok && ok; }
    std::printf( "    method of lines, 3 / 6 / 12 elements:  CLOSURE_GALERKIN %.2e %.2e %.2e;  CLOSURE_COLLOCATION %.2e %.2e %.2e;  CLOSURE_GALERKIN with Dirichlet ends %.2e %.2e %.2e\n",
                 eg[0], eg[1], eg[2], ec[0], ec[1], ec[2], ed[0], ed[1], ed[2] );
    check( ok && eg[0] < 1.0e-4 && eg[1] < 1.0e-6 && eg[2] < 9.0e-9, "the natural flux conditions: within 1.0e-4, 1.0e-6, 9.0e-9 (the emulator: 9.8e-5, 9.2e-7, 8.5e-9)", eg[2] );
    check( ok && eg[0] < ed[0] && eg[1] < ed[1] && eg[2] < ed[2], "no worse than with Dirichlet ends, on each mesh", eg[1]/ed[1] );
    check( ok && ec[1] > 5.*eg[1] && ec[2] > 5.*eg[2], "more than 5x below CLOSURE_COLLOCATION on 6 and 12 elements (collocated under the closure they were 1.2x and 1.6x above)", ec[2]/eg[2] );
    double eo, eoc, et;
    Gal O;  O.decl = "flux";  O.eps = 0.02;  O.nnd = 6;  O.nel = 6;  O.nelt = 40;  Res const go = gal( O, &eo );   Gal OC = O;  OC.imp = 0;  Res const goc = gal( OC, &eoc );
    std::printf( "    OCFESLV, marching, 40 x 6 Radau nodes in t, 6 elements:  CLOSURE_GALERKIN %.2e;  CLOSURE_COLLOCATION %.2e%s\n", eo, eoc, go.ok? "": ( "  -- " + go.why.substr( 0, 120 ) ).c_str() );
    check( go.ok && goc.ok && eo < 1.0e-6 && eoc > 5.*eo, "OCFESLV: the same condition, within 1.0e-6 and more than 5x below its CLOSURE_COLLOCATION", eo );
    // the closure is the plan's; the multipliers may be kept (IC_TRACE) or eliminated (IC_STRONG)
    Gal T;  T.imp = 4;  Res const mt = gal( T, &et );   Gal S3;  Res const m3 = gal( S3 );
    Gal TO = O;  TO.imp = 4;  Res const ot = gal( TO );
    check( mt.ok && m3.ok && maxdiff( mt.u, m3.u ) < 1e-9, "CLOSURE_GALERKIN under IC_TRACE = under IC_STRONG, method of lines (Burgers, 10 x 8), to 1e-9" + ( mt.ok? std::string(): " -- " + mt.why ), maxdiff( mt.u, m3.u ) );
    check( ot.ok && go.ok && maxdiff( ot.u, go.u ) < 1e-9, "... and on OCFESLV, with the flux conditions, to 1e-9" + ( ot.ok? std::string(): " -- " + ot.why ), maxdiff( ot.u, go.u ) );
    Gal W;  W.imp = 5;  Res const mw = gal( W );
    std::printf( "      %s\n", mw.ok? "NOT refused": mw.why.substr( 0, 170 ).c_str() );
    check( !mw.ok && mw.why.find( "refused" ) == 0 && mw.why.find( "IC_WEAK" ) != std::string::npos, "CLOSURE_GALERKIN under IC_WEAK is refused by name" ); }

  std::printf( "\n(G) CLOSURE_GALERKIN on Chebyshev-Gauss-Lobatto elements (FFDom::CGL): the rows at a face weighed by the Clenshaw-Curtis end weights\n" );
  { double eg, es, e5, e20, eo, eos, et;
    Gal L;  L.nodes = FFDom::CGL;  Res const g = gal( L, &eg );   Gal H = L;  H.decl = "hand";  H.imp = 0;  Res const st = gal( H, &es );
    Gal L5 = L;  L5.nel = 5;  Res const g5 = gal( L5, &e5 );   Gal L20 = L;  L20.nel = 20;  L20.tol = 1e-12;  Res const g20 = gal( L20, &e20 );
    std::printf( "    method of lines, 10 x 8, eps = 5e-2:  CLOSURE_GALERKIN %.2e (%zu unknowns, %zu steps);  CLOSURE_COLLOCATION %.2e;   5 elements %.2e, 20 elements %.2e\n", eg, g.n, g.steps, es, e5, e20 );
    check( g.ok && st.ok && eg < 4e-8 && es > 10.*eg, "Burgers on 10 x 8 CGL: within 4e-8, more than 10x below CLOSURE_COLLOCATION (Gauss-Lobatto: 2.3e-9, 340x)" + ( g.ok? std::string(): " -- " + g.why ), es/eg );
    check( g5.ok && g20.ok && e5 < 4e-6 && e20 < 1e-10, "5 elements within 4e-6, 20 within 1e-10", e20 );
    double mg = 0., ms = 0.;
    for( double tf : { 0.25, 0.3, 0.35, 0.4, 0.45, 0.5 } ){ double a, b;
      Gal A = L;  A.eps = 1e-2;  A.nel = 20;  A.tf = tf;  A.tol = 1e-9;  gal( A, &a );   Gal B = A;  B.decl = "hand";  B.imp = 0;  gal( B, &b );  mg = std::max( mg, a );  ms = std::max( ms, b ); }
    std::printf( "    eps = 1e-2 on 20 x 8, the largest error over tf = 0.25 .. 0.5:  CLOSURE_GALERKIN %.2e;  CLOSURE_COLLOCATION %.2e\n", mg, ms );
    check( mg < 3e-4 && ms > 5.*mg, "eps = 1e-2 on 20 x 8 CGL: within 3e-4 over six end times, more than 5x below CLOSURE_COLLOCATION", mg );
    double fg[3], fc[3];  bool ok = true;
    for( int k = 0; k < 3; ++k ){ Gal F;  F.nodes = FFDom::CGL;  F.decl = "flux";  F.eps = 0.02;  F.nnd = 6;  F.nel = 3 << k;  F.tol = 1e-11;  ok = gal( F, &fg[k] ).ok && ok;   Gal C = F;  C.imp = 0;  ok = gal( C, &fc[k] ).ok && ok; }
    std::printf( "    the flux conditions of (F), 3 / 6 / 12 elements of 6 nodes:  CLOSURE_GALERKIN %.2e %.2e %.2e;  CLOSURE_COLLOCATION %.2e %.2e %.2e\n", fg[0], fg[1], fg[2], fc[0], fc[1], fc[2] );
    check( ok && fg[0] < 1.5e-4 && fg[1] < 1.6e-6 && fg[2] < 1.7e-8, "the natural flux conditions on CGL: within 1.5e-4, 1.6e-6, 1.7e-8", fg[2] );
    check( ok && fc[0] > 2.*fg[0] && fc[1] > 2.*fg[1] && fc[2] > 2.*fg[2], "more than 2x below CLOSURE_COLLOCATION on each mesh", fc[2]/fg[2] );
    Gal O = L;  O.nelt = 40;  Res const go = gal( O, &eo );   Gal OS = H;  OS.nelt = 40;  Res const gos = gal( OS, &eos );
    std::printf( "    OCFESLV, marching, 40 x 6 Radau nodes in t:  CLOSURE_GALERKIN %.2e;  CLOSURE_COLLOCATION %.2e\n", eo, eos );
    check( go.ok && gos.ok && eo < 5e-8 && eos > 5.*eo, "OCFESLV on CGL: within 5e-8, more than 5x below its own CLOSURE_COLLOCATION" + ( go.ok? std::string(): " -- " + go.why ), eos/eo );
    Gal T = L;  T.imp = 4;  Res const mt = gal( T, &et );
    check( mt.ok && g.ok && maxdiff( mt.u, g.u ) < 1e-9, "IC_TRACE = IC_STRONG on CGL, to 1e-9" + ( mt.ok? std::string(): " -- " + mt.why ), mt.ok && g.ok? maxdiff( mt.u, g.u ): -1. ); }

  std::printf( "\n(H) CLOSURE_GALERKIN on Gauss and Radau elements (FFDom::LG, FFDom::LGR): the terms of a face lifted into every row of the element; OCFESLV\n" );
  { struct Fam { FFDom::TYPE t;  char const* name;  double dd[4], rn[4]; };              // the emulator's numbers: u at both ends | Robin and Neumann
    for( Fam const& F : { Fam{ FFDom::LGR, "LGR", { 2.01e-3, 2.23e-5, 2.27e-7, 4.92e-9 }, { 1.05e-3, 1.45e-5, 1.99e-7, 3.14e-9 } },
                          Fam{ FFDom::LG,  "LG ", { 9.04e-3, 1.25e-4, 1.37e-6, 1.59e-8 }, { 5.90e-4, 1.24e-5, 2.00e-7, 2.90e-9 } } } ){
      double ed[4], er[4], ec[4], bal = 0., balc = 0.;  bool ok = true, okc = true, same = true;  std::string why;
      for( int k = 0; k < 4; ++k ){
        Steady const d = steady( F.t, 2 << k, false, 3 ), r = steady( F.t, 2 << k, true, 3 ), c = steady( F.t, 2 << k, true, 0 );
        ed[k] = d.err;  er[k] = r.err;  ec[k] = c.err;  bal = std::max( bal, r.bal );  balc = std::max( balc, c.bal );
        ok = ok && d.ok && r.ok;  okc = okc && c.ok;  if( why.empty() ) why = !d.ok? d.why: r.why;
        same = same && std::fabs( ed[k] - F.dd[k] ) < 1e-2*F.dd[k] && std::fabs( er[k] - F.rn[k] ) < 1e-2*F.rn[k]; }
      std::printf( "    %s, steady, 2 / 4 / 8 / 16 x 6:  u at both ends %.2e %.2e %.2e %.2e;  Robin and Neumann %.2e %.2e %.2e %.2e, the balance to %.1e\n"
                   "         CLOSURE_COLLOCATION with Robin and Neumann %.2e %.2e %.2e %.2e, the balance to %.1e\n",
                   F.name, ed[0], ed[1], ed[2], ed[3], er[0], er[1], er[2], er[3], bal, ec[0], ec[1], ec[2], ec[3], balc );
      check( ok && same, std::string( F.name ) + ": the emulator's nodal errors, to 1%, on the four meshes and both sets of conditions" + ( ok? std::string(): " -- " + why.substr( 0, 120 ) ), er[3] );
      check( ok && bal < 1e-12, "the flux conditions lifted: outflow - inflow - sources closed to 1e-12 on every mesh", bal );
      check( ok && okc && ec[1] > 5.*er[1] && ec[2] > 5.*er[2] && ec[3] > 5.*er[3], "more than 5x below CLOSURE_COLLOCATION on 4, 8 and 16 elements", ec[3]/er[3] );
      Steady const t = steady( F.t, 16, true, 4 ), g = steady( F.t, 16, true, 3 );
      check( t.ok && g.ok && maxdiff( t.u, g.u ) < 1e-10, "IC_TRACE = IC_STRONG, to 1e-10 (16 elements, Robin and Neumann)" + ( t.ok? std::string(): " -- " + t.why ), t.ok && g.ok? maxdiff( t.u, g.u ): -1. );
      // in time: the problems of (F) and (E), marching
      double fg[3], fc[3];  bool okf = true;
      for( int k = 0; k < 3; ++k ){ Gal X;  X.nodes = F.t;  X.decl = "flux";  X.eps = 0.02;  X.nnd = 6;  X.nel = 3 << k;  X.nelt = 40;  X.tol = 1e-11;  okf = gal( X, &fg[k] ).ok && okf;
        Gal C = X;  C.imp = 0;  okf = gal( C, &fc[k] ).ok && okf; }
      std::printf( "    %s, the flux conditions of (F), 3 / 6 / 12 x 6:  CLOSURE_GALERKIN %.2e %.2e %.2e;  CLOSURE_COLLOCATION %.2e %.2e %.2e\n", F.name, fg[0], fg[1], fg[2], fc[0], fc[1], fc[2] );
      check( okf && fg[0] < 1.5e-4 && fg[1] < 2.0e-6 && fg[2] < 2.4e-8, "in time, the flux conditions of (F): within 1.5e-4, 2.0e-6, 2.4e-8", fg[2] );
      check( okf && fc[0] > 5.*fg[0] && fc[1] > 5.*fg[1] && fc[2] > 5.*fg[2], "more than 5x below CLOSURE_COLLOCATION on each mesh", fc[2]/fg[2] );
      double eb, ebc, en[3];
      Gal B;  B.nodes = F.t;  B.nnd = 6;  B.nel = 12;  B.nelt = 40;  B.tol = 1e-11;  Res const gb = gal( B, &eb );   Gal BC = B;  BC.decl = "hand";  BC.imp = 0;  Res const gbc = gal( BC, &ebc );
      bool okn = true;
      for( int k = 0; k < 3; ++k ){ Gal N;  N.nodes = F.t;  N.decl = "nondiv";  N.nnd = 6;  N.nel = 3 << k;  N.nelt = 40;  N.tol = 1e-11;  okn = gal( N, &en[k] ).ok && okn; }
      std::printf( "    %s, Burgers of (E) on 12 x 6:  CLOSURE_GALERKIN %.2e;  CLOSURE_COLLOCATION %.2e;   D(u) u_xx + ... on 3 / 6 / 12 x 6: %.2e %.2e %.2e\n", F.name, eb, ebc, en[0], en[1], en[2] );
      check( gb.ok && gbc.ok && eb < 2.5e-7 && ebc > 100.*eb, "Burgers on 12 x 6: within 2.5e-7, more than 100x below CLOSURE_COLLOCATION" + ( gb.ok? std::string(): " -- " + gb.why.substr( 0, 120 ) ), ebc/eb );
      check( okn && en[1] < en[0]/50. && en[2] < en[1]/50., "a coefficient that is not a constant: more than 50x per doubling", en[2] );
      // the method of lines: as before
      Gal M;  M.nodes = F.t;  M.decl = "cd";  M.eps = 0.02;  M.nnd = 6;  M.nel = 6;  Res const mg = gal( M );   Gal MC = M;  MC.imp = 0;  Res const mc0 = gal( MC );
      check( !mg.ok && !mc0.ok, "the method of lines does not take these elements with a second-order operator, under either closure (as before)" ); } }

  std::printf( "\n  DAESLV_molburger: %d passed, %d failed -- %s\n", npass, nfail, nfail? "FAILURES": "ALL PASS" );
  return nfail? 1: 0;
}

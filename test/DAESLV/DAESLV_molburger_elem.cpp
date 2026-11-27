// DAESLV_molburger_elem -- Burgers' equation on MOVING ELEMENTS by the method of lines: a prototype (14 Nov 2026).
// Companion of DAESLV_molburger_move, where the mesh map is a field on the collocation of u (degree 7 per element: it
// tangles at eps = 5e-3, and costs 7 fields).  Here only the element boundaries move: breakpoints s_0 = 0 < s_1 < ...
// < s_N = 1, lumped states, the map AFFINE in each element -- x_xi constant there, no tangling while the widths are
// positive, and the scheme is the fixed-mesh one on a partition that varies in time.  With theta = N xi - k in element k:
//   x = s_k + h_k theta,   h_k = s_{k+1} - s_k,   x_xi = N h_k,   x_t = sum_j s_j' phi_j( xi )     (phi_j: the hat at xi_j)
//   N h q = u_xi,          N h ( u_t - x_t q ) = eps q_xi - N h u q,   u, q continuous at the breakpoints
//   tau s_k' = N^2 ( W_k h_k - W_{k-1} h_{k-1} )                   (MMPDE5 differenced at the breakpoints)
//   W_k - sig^2 ( W_{k+1} - 2 W_k + W_{k-1} ) = N int_k sqrt(1 + q^2) dxi     (the element's mean monitor, smoothed over
//                                                                   its neighbours; sig = 0: W_k h_k is the arc length)
// The evolution row is written TIMES the width N h: at a breakpoint the method of lines sums the two sides' rows as
// they are written, so this weighs the sides by their widths -- the weighting of a Galerkin element, and the one that
// lets a small element sit next to a large one ((A), and --equal for the row as one would write it).
//
// It is declared in today's FFModel, which has no element-wise quantity: the width at a node is
//   h( xi ) = sum_k chi_k( xi ) ( s_{k+1} - s_k ),   chi_k the indicator of element k -- an INPUT on 2 nodes per element,
// two-valued at the breakpoints; the hats are functions of the coordinate (max, fabs).  N inputs of 2N values each: what
// an internal transformation would not need, and what costs the set-up here.
// What the library is asked for, each measured first: a distributed row carrying the rates of LUMPED states and a
// mass coefficient reading inputs (the mechanism of DAESLV_molmass, on lumped columns); lumped rows reading the field
// through an integral over the domain; an input two-valued at the interfaces in a row's coefficients.
//
// The error is max |u_k - exact( x_k )| over the nodes at the end time.  At eps <= 2e-2 it depends on where the front
// sits in its element, so a mesh is judged over SIX end times, 0.25 .. 0.5 (the fixed 10 x 8 mesh is at 5e-3 at
// t = 0.5, where the front is at a breakpoint, and at 2e-2 .. 7e-2 before: (R4)).
// What the default run gates (10 x 8, tau = 2, sig = 1):
//   (A) the coordinates: frozen uniform breakpoints give the fixed mesh node by node; a 50x smaller element cut in
//       does no harm with the rows weighted by the width, and costs the fixed mesh on FFDom's breakpoints 7x -- unless
//       the plan weighs its interface rows by the widths (INTERFACE.ROW_WEIGHT = ROW_WEIGHT_WIDTH): the fixed
//       mesh is then the frozen system node by node; a prescribed motion of the breakpoints keeps the exact solution;
//   (B) the mesh equations, eps = 5e-2 and 2e-2: below the fixed mesh's error at 5e-2, more than 20x below it at 2e-2;
//   (C) eps = 1e-2: 10 moving elements more than 100x below 10 fixed ones and 10x below 20 fixed ones;
//   (D) eps = 5e-3 on 16 x 8, and why the error grew there: the semi-discrete system has ONE growing mode, rate about
//       0.22 max |u_x| (20 at t = 0.25) -- the top Legendre mode P7 of each element, alternating between elements.
//       Its derivative vanishes at the interior LGL nodes and cancels in the interface rows, so q = u_x does not see
//       it and the diffusion never damps it; where the solution is compressive (u_x < 0) the term -u_x du amplifies
//       it.  It is the fixed-mesh scheme's: the same rate on the moving mesh frozen and on 40 fixed uniform elements,
//       where it stays below the resolution error.  Damped in each element (--damp kappa: u_t = ... - kappa c_k P7,
//       c_k the mode's amplitude, a lumped state defined by an integral), the growing mode is gone and the error
//       stays below 2e-5 over the six times; undamped it reaches 1.7e-3.  A diagnosis and a model-level cure, not yet
//       the library's.
//   (E) the cause removed (14 Nov 2026): INTERFACE.CLOSURE = CLOSURE_GALERKIN, the definition rows of q declared LINK --
//       u continuous at the breakpoints, q one-sided, the jump of eps q in the row that sums the two sides' evolution
//       rows.  No growing mode: none above 1 on 40 fixed elements at eps = 5e-3 (+18.7 under the default closure), none above 2 on
//       16 moving ones (the +1.1 that damping P7 left: a smooth mode).  The errors over the six end times, with nothing
//       damped: 1.2e-6 at eps = 5e-3 on 16 x 8, 2.3e-6 at eps = 1e-2 on 10 x 8 (8.9e-5 under the default closure).  The rows are
//       written times the width as before: the weights of the closure are those of the reference elements, the metric
//       is in the rows, and the widths of the moment weigh the two sides with no option of the plan involved.
//   (F) the same model DECLARED IN THE PHYSICAL COORDINATE, as on a fixed mesh, with the map given to the library
//       (FFModel::set_coordinate_map( xi, sum_j s_j hat_j, N h ); --phys 1, --phys 2 with u_xx): the library writes the
//       rows above -- the same values to round-off, with the mesh frozen, prescribed, and moved by the mesh equations.
//   (G) NO INPUT (--nochi): the indicator of an element is the derivative of a ramp of the coordinate, and J the
//       derivative of the map -- taken by the collocation, element by element, and in a mass coefficient through the
//       nodes of the row's element.  The same values; the N integrals over the elements are no longer unknowns.
//   (H) THE MESH WRITTEN BY THE LIBRARY (25 Nov 2026): the model declared as on a fixed mesh -- the rows of fixed() --
//       and ONE call, FFModel::set_moving_mesh( x, options ) or ( x, monitor, options ).  setup() writes the element
//       boundaries, the map, the smoothed monitor and the mesh equations.  Gated, each stated before it was built: the
//       values of the same rows declared by hand and the errors of (E); the monitor written with the derivative in a
//       model that declares that derivative as a state (the order reduction named it a second time: refused, index 2;
//       with the rows by hand in xi, N h q - u_xi = 0, the closure was lost silently and the error was 8.6e-3); the
//       built-in monitor against the expression; TAU and SIGMA inputs of the model; a declared mesh that is not uniform,
//       frozen, against the fixed mesh; a pinned boundary, and an output there; setup() twice, reset, refusals.
//       One case from the command line: --lib m [--first] [--pin j] [--out j] [--inputs] (with --galerkin --eps --tol ...).
//       Under OCFESLV: DAESLV_molmove (E).
//   (I) THE MESH AT REST AT THE START (MovingMesh::INITIAL = EQUIDISTRIBUTED, 25 Nov 2026): each moving boundary starts
//       where its mesh equation has the rate zero for the initial state.  Measured before it was built, the predictions
//       stated: the start-up transient goes (largest speed of the boundaries at t = 1e-3: 6.4 -> 0.04), fewer steps
//       (328 -> 315 to t = 0.5 at tolerance 1e-8), the errors within 1.3x; under OCFESLV, DAESLV_molmove (E), 100x.
//       The initial rows read three boundaries each: their attribution to the boundaries is a matching (it was greedy,
//       and left s_1 without one).
// What --repro shows and does not gate:
//   (R1) eps = 1e-2, what the error depends on: tau = 1 (it grows 5x from t = 0.25 to 0.5), sig = 1.5 (10 elements
//        are then too few at the front), the mode damped, and the rows NOT weighted by the width -- the error then
//        grows 1.6x per 0.05, 2e-4 -> 6e-3, although the final mesh resolves the solution (restarted on it, frozen,
//        from the exact solution: 1e-5) and with no feedback from the mesh equations (the breakpoint history replayed);
//   (R2) the growing mode, further: the undamped ladder at eps = 5e-3 against 40 fixed elements; its rate with the
//        rows not weighted by the width (twice as large), on CGL nodes (the same: T7 there), at eps = 5e-2 (none);
//        eps = 2e-3 with the mode damped, 16 and 24 moving elements;
//   (R3) the unsmoothed arc-length equidistribution, even of the exact solution: no coverage of the front's shoulders;
//   (R4) how the fixed mesh's error at eps = 1e-2 depends on where its elements sit.
// The convective term may be declared u q, (u^2/2)_x or their split (--form 0|1|2): the same digits on a frozen uniform
// mesh; written by hand in xi on a moving mesh they are three discretisations (9e-8 apart at eps = 5e-2); declared in x
// they are one, the first ((F)).
// USAGE  ./DAESLV_molburger_elem [--repro]   or, one run:  --eps E --nel N --nnd n --tf t --tol r [--equal]  and one of
//        [--skew g] (frozen, s_k = xi_k + g sin( 2 pi xi_k ))  [--cut d] (frozen, 10 elements and one of width d)
//        [--a a] (prescribed)  [--mmpde --tau T --sig s]  [--ideal] (the exact solution's equidistribution)  [--dump] [--log]
//        [--damp kappa] (the top mode damped)  [--form 0|1|2]
//        [--galerkin] (CLOSURE_GALERKIN, q's definition rows LINK)  [--fixed n] (n fixed uniform elements instead)
//        [--ladder] (the six end times)  [--growth] (the largest growth rates of the semi-discrete system at tf)
//        diagnostics of a moving run:  [--restart dt] (its final mesh frozen, from the exact u at tf - dt)  [--replay]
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
#include <armadillo>
#include "daeslv_idas.hpp"
using namespace mc;

// THE INSTRUMENT of (D): the growth rates of the semi-discrete system at the end of a solve.  The integrator's residual
// F( t, y, y' ) is linear in y', so a perturbation d of its solution obeys  F_y' d' + F_y d = 0  to first order, and grows
// like exp( lambda t ) for the finite eigenvalues of  -F_y v = lambda F_y' v  (F_y by central differences of the
// residual at the computed ( y, y' ), F_y' by one exact difference).  Frozen in time: an indication, which the measured
// growth of the error then confirms or not.
namespace spec { static bool on = false;  static std::vector<double> lam;  static std::vector<double> mode_u; }
struct Probe : public DAESLV_IDAS
{
  using DAESLV_IDAS::DAESLV_IDAS;
  STATUS solve( std::vector<FFModel::InputVal> const& in )
  {
    STATUS const st = DAESLV_IDAS::solve( in );
    if( st != NORMAL || !spec::on ) return st;
    size_t const n = _nx;  double const t = _dT.back();
    SUNContext ctx;  SUNContext_Create( SUN_COMM_NULL, &ctx );
    N_Vector yy = N_VNew_Serial( n, ctx ), yp = N_VNew_Serial( n, ctx ), r0 = N_VNew_Serial( n, ctx ), r1 = N_VNew_Serial( n, ctx );
    double* y = N_VGetArrayPointer( yy );  double* p = N_VGetArrayPointer( yp );
    for( size_t i = 0; i < n; ++i ){ y[i] = val_state().back()[i];  p[i] = _xpk.back()[i]; }
    IDRES__( t, yy, yp, r0, nullptr );
    arma::mat A( n, n ), B( n, n );
    for( size_t j = 0; j < n; ++j ){
      double const sp = p[j];  p[j] = sp + 1.;  IDRES__( t, yy, yp, r1, nullptr );  p[j] = sp;
      for( size_t i = 0; i < n; ++i ) A( i, j ) = N_VGetArrayPointer( r1 )[i] - N_VGetArrayPointer( r0 )[i];
      double const hy = 1e-6*std::max( 1., std::fabs( y[j] ) ), sy = y[j];
      y[j] = sy + hy;  IDRES__( t, yy, yp, r1, nullptr );  std::vector<double> rp( N_VGetArrayPointer( r1 ), N_VGetArrayPointer( r1 ) + n );
      y[j] = sy - hy;  IDRES__( t, yy, yp, r1, nullptr );  y[j] = sy;
      for( size_t i = 0; i < n; ++i ) B( i, j ) = ( rp[i] - N_VGetArrayPointer( r1 )[i] )/( 2*hy ); }
    arma::cx_vec ev;  arma::cx_mat V;  spec::lam.clear();  spec::mode_u.clear();
    if( arma::eig_pair( ev, V, arma::mat( -B ), A ) ){
      std::vector<size_t> idx;  for( size_t i = 0; i < ev.n_elem; ++i ) if( std::isfinite( ev[i].real() ) && std::isfinite( ev[i].imag() ) && std::abs( ev[i] ) < 1e12 ) idx.push_back( i );
      std::sort( idx.begin(), idx.end(), [&]( size_t a, size_t b ){ return ev[a].real() > ev[b].real(); } );
      for( size_t k = 0; k < idx.size() && k < 4; ++k ) spec::lam.push_back( ev[idx[k]].real() );
      if( !idx.empty() ){ FFVar fld;  double ref = 0., big = 0.;                  // the leading mode on the nodes of u, its largest value 1
        for( size_t i = 0; i < n; ++i ) if( semidiscrete_model()->column_field( i, fld, ref ) && fld.name() == "u" ){ spec::mode_u.push_back( V( i, idx[0] ).real() );  big = std::max( big, std::fabs( spec::mode_u.back() ) ); }
        for( double& v : spec::mode_u ) v /= big > 0.? big: 1.; } }
    N_VDestroy( yy );  N_VDestroy( yp );  N_VDestroy( r0 );  N_VDestroy( r1 );  SUNContext_Free( &ctx );
    return st;
  }
};
// how far the leading mode is from P7 on the 8 LGL nodes, in the element where it is largest: max | |v_i / v_end| - |P7( x_i )| |
static double p7_distance()
{
  static double const p7[4] = { 1., 0.4117033083, 0.3235680877, 0.2942596358 };
  auto const& m = spec::mode_u;  if( m.size() < 8 || m.size() % 8 ) return 1.;
  size_t e = 0;  double big = 0.;  for( size_t k = 0; k < m.size(); ++k ) if( std::fabs( m[k] ) > big ){ big = std::fabs( m[k] );  e = k/8; }
  double d = 0.;  for( size_t i = 0; i < 4; ++i ){ d = std::max( d, std::fabs( std::fabs( m[e*8+i] )/big - p7[i] ) );  d = std::max( d, std::fabs( std::fabs( m[e*8+7-i] )/big - p7[i] ) ); }
  return d;
}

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

static bool galerkin = false;   // the closure at element boundaries: the default one, or CLOSURE_GALERKIN with the definition rows of q declared LINK
struct Par { double eps = 5e-2, tf = 0.5, tau = 2., a = 0., tol = 1e-8; size_t nel = 10, nnd = 8; int mesh = 0; /* 0 frozen, 1 prescribed, 2 the mesh equations, 3 given in time (the exact solution's equidistribution, or a replay) */ double sig = 1.;
             std::vector<double> b0, fitT; std::vector< std::vector<double> > fitB; size_t nst = 1; double t1 = 0., damp = 0.; int form = 0; /* u u_x as: 0 u q, 1 (u^2/2)_x, 2 the split (u^2)_x/3 + u q/3 */ bool hw = true, log = false, dump = false;
             int nochi = 0; /* 1: the element indicators as the derivative of a ramp, in the integrals; 2: in the width too (no input at all) */
             int phys = 0; /* 0 the rows written by hand in xi; the model declared in x, the map given (set_coordinate_map): 1 in first-order form, 2 with u_xx (the solver reduces it) */
             int mon = 0; /* the rows of the smoothed monitor: written in xi with the indicators, reading 0: q, 1: u_xi / ( N h ); declared in x (phys), the integral over [ s_k, s_k+1 ] with the indicator of that interval the derivative of a ramp of x, the monitor reading 3: d/dx u, 4: the state q */ };
struct Res { bool setup = false, ok = false; std::string why; double err = 1., hmin = 1., hmax = 0., sec = 0.; size_t n = 0, steps = 0; double fit = 0., out = 0.; std::vector<double> s, u, histT; std::vector< std::vector<double> > histS; };
static Res run( Par const& P )
{
  Res R;  auto const t0 = std::chrono::steady_clock::now();  size_t const N = P.nel;
  std::vector<double> b0 = P.b0;  if( b0.empty() ) for( size_t k = 0; k <= N; ++k ) b0.push_back( (double)k/N );
  // mesh 3: breakpoints given at sample times -- the exact solution's arc-length equidistribution, or a REPLAY of a
  // computed history (P.fitT, P.fitB) -- each fitted by a polynomial of degree D in t: a mesh with no feedback
  size_t const D = 5;
  std::vector< std::vector<double> > cf( N + 1, std::vector<double>( D + 1, 0. ) );
  if( P.mesh == 3 ){
    std::vector<double> ts = P.fitT;  std::vector< std::vector<double> > B = P.fitB;
    if( ts.empty() ){
      size_t const nt = 21, n = 4000;  B.assign( nt, std::vector<double>( N + 1, 0. ) );  ts.resize( nt );
      for( size_t i = 0; i < nt; ++i ){ double const tt = P.tf*i/( nt - 1. );  ts[i] = tt;
        std::vector<double> c( n + 1, 0. );  double ul = exact( P.eps, tt, 0. );
        for( size_t m = 0; m < n; ++m ){ double const ur = exact( P.eps, tt, ( m + 1. )/n ), sl = ( ur - ul )*n;  ul = ur;  c[m+1] = c[m] + std::sqrt( 1. + sl*sl )/n; }
        size_t m = 0;  B[i][N] = 1.;
        for( size_t k = 1; k < N; ++k ){ double const tg = c[n]*k/N;  while( c[m+1] < tg ) ++m;  B[i][k] = ( m + ( tg - c[m] )/( c[m+1] - c[m] ) )/n; } } }
    size_t const nt = ts.size();  double worst = 0.;
    for( size_t k = 1; k < N; ++k ){                                // least squares in tt = t/tf, normal equations (Gauss)
      std::vector< std::vector<double> > A( D + 1, std::vector<double>( D + 2, 0. ) );
      for( size_t i = 0; i < nt; ++i ){ std::vector<double> p( D + 1, 1. );  for( size_t r = 1; r <= D; ++r ) p[r] = p[r-1]*ts[i]/P.tf;
        for( size_t r = 0; r <= D; ++r ){ for( size_t c2 = 0; c2 <= D; ++c2 ) A[r][c2] += p[r]*p[c2];  A[r][D+1] += p[r]*B[i][k]; } }
      for( size_t r = 0; r <= D; ++r ){ size_t pv = r;  for( size_t r2 = r + 1; r2 <= D; ++r2 ) if( std::fabs( A[r2][r] ) > std::fabs( A[pv][r] ) ) pv = r2;
        std::swap( A[r], A[pv] );
        for( size_t r2 = 0; r2 <= D; ++r2 ) if( r2 != r ){ double const f = A[r2][r]/A[r][r];  for( size_t c2 = 0; c2 <= D + 1; ++c2 ) A[r2][c2] -= f*A[r][c2]; } }
      double sc = 1.;  for( size_t r = 0; r <= D; ++r ){ cf[k][r] = A[r][D+1]/A[r][r]/sc;  sc *= P.tf; }
      for( size_t i = 0; i < nt; ++i ){ double v = 0.;  for( size_t r = D + 1; r-- > 0; ) v = v*ts[i] + cf[k][r];  worst = std::max( worst, std::fabs( v - B[i][k] ) ); } }
    cf[N][0] = 1.;
    for( size_t k = 0; k <= N; ++k ) b0[k] = cf[k][0];
    R.fit = worst;
  }
  FFGraph G;  Probe S( &G );  FFPartial OpP;  FFIntegral OpI;
  FFVar t = G.add_var( "t" ), xi = G.add_var( "xi" ), u = G.add_var( "u" ), q = G.add_var( "q" );
  S.add_domain( t, FFDom( 0., P.tf - P.t1, P.nst, FFDom::LGR, 2 ) );  S.add_domain( xi, FFDom( 0., 1., N, FFDom::LGL, P.nnd ) );  S.set_evolution_domain( t );
  int const ALL = FFDom::ALL, LB = FFDom::LB, UB = FFDom::UB, TI = ALL - LB, XI = ALL - LB - UB;
  FFModel::EqnOptions io( FFModel::EqnRole::INTERIOR, 0 ), ib( FFModel::EqnRole::BOUNDARY, 0 ), ii( FFModel::EqnRole::INITIAL, 0 );
  // the breakpoints
  std::vector<FFVar> s( N + 1 );  s[0] = FFVar( 0. );  s[N] = FFVar( 1. );
  for( size_t j = 1; j < N; ++j ){
    if( P.mesh == 0 ){ s[j] = FFVar( b0[j] );  continue; }
    if( P.mesh == 3 ){ FFVar v( cf[j][D] );  for( size_t r = D; r-- > 0; ) v = v*t + cf[j][r];  s[j] = v;  continue; }
    s[j] = G.add_var( "s" + std::to_string( j ) );  S.add_state( s[j], { t } );  S.update_ref( s[j], b0[j] ); }
  // the indicators of the elements, and the element width at a node
  std::vector<FFVar> chi( N );  std::vector<FFModel::InputVal> in;  FFVar h( 0. );
  // --nochi: NO INPUT.  The indicator of element k is the derivative of a ramp, ( max( 0, N xi - k ) - max( 0, N xi - k - 1 ) )' / N,
  // which the collocation takes element by element -- two-valued at the breakpoints, as the input was.  1: in the
  // integrals of the mesh equations; 2: in the width too.  Declared in x (--phys) with 2: J is not given at all.
  if( P.nochi == 2 && P.phys ){ /* J = the derivative of the map */ }
  else if( P.nochi == 2 ) for( size_t k = 0; k < N; ++k ){
    chi[k] = OpP( ( max( 0., (double)N*xi - (double)k ) - max( 0., (double)N*xi - (double)k - 1. ) ), xi )/(double)N;
    h = k? h + chi[k]*( s[k+1] - s[k] ): chi[k]*( s[k+1] - s[k] ); }
  else
  for( size_t k = 0; k < N; ++k ){
    chi[k] = G.add_var( "chi" + std::to_string( k ) );  S.add_input( chi[k], { xi }, FFDom::LGL, 2 );
    double const lo = (double)k/N, up = ( k + 1. )/N;
    S.update_ref( chi[k], [xi, lo, up]( FFModel::t_Coord const& c ){ double const z = c.at( xi );  return z >= lo - 1e-12 && z <= up + 1e-12? 1.: 0.; } );
    std::vector<double> v( 2*N, 0. );  v[2*k] = v[2*k+1] = 1.;  in.push_back( { chi[k], v } );
    h = k? h + chi[k]*( s[k+1] - s[k] ): chi[k]*( s[k+1] - s[k] ); }
  if( P.nochi == 1 ) for( size_t k = 0; k < N; ++k ) chi[k] = OpP( ( max( 0., (double)N*xi - (double)k ) - max( 0., (double)N*xi - (double)k - 1. ) ), xi )/(double)N;   // in the integrals only
  // --phys: THE MODEL DECLARED IN THE PHYSICAL COORDINATE, as on a fixed mesh (the rows of fixed() below), and the map
  // given: x = sum_j s_j hat_j( xi ), dx/dxi = N h.  The library writes the rows that are written by hand otherwise.
  FFModel::EqnOptions ir = io;  ir.reference_frame = P.phys != 0;   // the rows of the mesh: written in xi, left as they are
  if( P.phys ){
    FFVar X( 0. );  for( size_t j = 1; j <= N; ++j ) X = X + s[j]*max( 0., 1. - fabs( (double)N*xi - (double)j ) );
    if( P.nochi == 2 ) S.set_coordinate_map( xi, X );  else S.set_coordinate_map( xi, X, (double)N*h );
    S.add_state( u, { t, xi } );
    if( P.phys == 1 ){
      S.add_state( q, { t, xi } );  S.update_ref( q, 0. );
      FFModel::EqnOptions il( galerkin? FFModel::EqnRole::LINK: FFModel::EqnRole::INTERIOR, 0 );  if( galerkin ) il.defines = q;
      S.add_equation( q - OpP( u, xi ), { t, xi }, { ALL, ALL }, il );
      S.add_equation( OpP( u, t ) - P.eps*OpP( q, xi ) + ( P.form == 1? OpP( 0.5*u*u, xi ): P.form == 2? OpP( u*u, xi )/3. + u*q/3.: u*q ), { t, xi }, { TI, XI }, io ); }
    else S.add_equation( OpP( u, t ) + u*OpP( u, xi ) - P.eps*OpP( u, { { xi, 2 } } ), { t, xi }, { TI, XI }, io );
  }
  else{
  S.add_state( u, { t, xi } );  S.add_state( q, { t, xi } );  S.update_ref( q, 0. );
  { FFModel::EqnOptions il( galerkin? FFModel::EqnRole::LINK: FFModel::EqnRole::INTERIOR, 0 );  if( galerkin ) il.defines = q;   // the LINK rule: q is an auxiliary
    S.add_equation( (double)N*h*q - OpP( u, xi ), { t, xi }, { ALL, ALL }, il ); }
  FFVar const wgt = P.hw? (double)N*h: FFVar( 1. );            // --hw: the row times its element's width, so that the interface row weighs the two sides by their widths
  // the convective term times the width: u q as it is, in conservation form, or their energy-stable split
  FFVar const conv = P.form == 1? OpP( 0.5*u*u, xi ): P.form == 2? OpP( u*u, xi )/3. + (double)N*h*u*q/3.: (double)N*h*u*q;
  FFVar row = P.hw? wgt*OpP( u, t ) - P.eps*OpP( q, xi ) + conv: OpP( u, t ) - ( P.eps*OpP( q, xi ) - conv )/( (double)N*h );
  // --damp kappa (8 nodes): the top Legendre mode of u in each element, c_k = 7 N int_k P7 u dxi (the amplitude of P7 on
  // the LGL nodes), damped at rate kappa:  u_t = ... - kappa c_k P7.  A diagnostic of the mode (R2), not a remedy yet.
  if( P.damp > 0. && P.nnd == 8 ){
    // P7 at the nodes as an INPUT on the field's collocation (an integrand reading the coordinate itself is not taken:
    // "setminus: not a subset", thrown at setup)
    static double const p7n[8] = { -1., 0.4117033083, -0.3235680877, 0.2942596358, -0.2942596358, 0.3235680877, -0.4117033083, 1. };
    FFVar p7 = G.add_var( "p7" );  S.add_input( p7, { xi } );  S.update_ref( p7, 0. );
    { std::vector<double> v;  for( size_t k = 0; k < N; ++k ) for( size_t i = 0; i < 8; ++i ) v.push_back( p7n[i] );  in.push_back( { p7, v } ); }
    FFVar dterm( 0. );
    for( size_t k = 0; k < N; ++k ){
      FFVar const ck = G.add_var( "c" + std::to_string( k ) );  S.add_state( ck, { t } );  S.update_ref( ck, 0. );
      S.add_equation( ck - 7.*(double)N*OpI( chi[k]*p7*u, xi ), { t }, { ALL }, io );
      dterm = k? dterm + chi[k]*ck*p7: chi[k]*ck*p7; }
    row += wgt*P.damp*dterm; }
  for( size_t j = 1; j < N && P.mesh; ++j ){
    FFVar const hat = max( 0., 1. - fabs( (double)N*xi - (double)j ) );
    if( P.mesh == 3 ){ FFVar v( D*cf[j][D] );  for( size_t r = D - 1; r >= 1; --r ) v = v*t + r*cf[j][r];  row -= wgt*v*hat*q; }
    else              row -= wgt*OpP( s[j], t )*hat*q; }
  S.add_equation( row, { t, xi }, { TI, XI }, io );
  }
  // the smoothed element monitor (mesh 2, sig > 0):  Wt_k - sig^2 ( Wt_{k+1} - 2 Wt_k + Wt_{k-1} ) = mean of sqrt(1 + q^2) on element k
  // (mon 1: of sqrt( 1 + ( u_xi / ( N h ) )^2 ) -- the derivative written out, where the row N h q - u_xi = 0 says what it is)
  FFVar const mq = P.mon == 1? OpP( u, xi )/( (double)N*h ): q;
  std::vector<FFVar> Wt( N );
  if( P.mesh == 2 && P.sig > 0. && P.mon >= 3 ){
    // DECLARED IN x (the rows FFModel::set_moving_mesh writes, by hand): Wt_k h_k (smoothed) = the integral of the monitor
    // over [ s_k, s_k+1 ], the indicator of that interval the derivative in x of a ramp of x; rows in the moving frame
    for( size_t k = 0; k < N; ++k ){ Wt[k] = G.add_var( "Wt" + std::to_string( k ) );  S.add_state( Wt[k], { t } );  S.update_ref( Wt[k], 1. ); }
    for( size_t k = 0; k < N; ++k ){ FFVar const& lo = Wt[ k? k - 1: 0 ], & up = Wt[ k + 1 < N? k + 1: N - 1 ];
      FFVar const chip = OpP( max( 0., xi - s[k] ) - max( 0., xi - s[k+1] ), xi ), m = P.mon == 4? q: OpP( u, xi );
      S.add_equation( ( Wt[k] - P.sig*P.sig*( up - 2.*Wt[k] + lo ) )*( s[k+1] - s[k] ) - OpI( chip*sqrt( 1. + m*m ), xi ), { t }, { ALL }, io ); } }
  else if( P.mesh == 2 && P.sig > 0. ){
    for( size_t k = 0; k < N; ++k ){ Wt[k] = G.add_var( "Wt" + std::to_string( k ) );  S.add_state( Wt[k], { t } );  S.update_ref( Wt[k], 1. ); }
    for( size_t k = 0; k < N; ++k ){ FFVar const& lo = Wt[ k? k - 1: 0 ], & up = Wt[ k + 1 < N? k + 1: N - 1 ];
      S.add_equation( Wt[k] - P.sig*P.sig*( up - 2.*Wt[k] + lo ) - (double)N*OpI( chi[k]*sqrt( 1. + mq*mq ), xi ), { t }, { ALL }, ir ); } }
  for( size_t j = 1; j < N && P.mesh && P.mesh != 3; ++j ){
    if( P.mesh == 1 )      S.add_equation( OpP( s[j], t ) - P.a*b0[j]*( 1. - b0[j] ), { t }, { TI }, ir );
    else if( P.sig > 0. )  S.add_equation( P.tau*OpP( s[j], t ) - (double)( N*N )*( Wt[j]*( s[j+1] - s[j] ) - Wt[j-1]*( s[j] - s[j-1] ) ), { t }, { TI }, ir );
    else                   S.add_equation( P.tau*OpP( s[j], t ) - (double)( N*N )*OpI( ( chi[j] - chi[j-1] )*(double)N*h*sqrt( 1. + mq*mq ), xi ), { t }, { TI }, ir );
    S.add_equation( s[j] - b0[j], { t }, { LB }, ii ); }
  // u(0) = u0( x ): x read from the initial breakpoints (numbers)
  FFVar x0( 0. );  for( size_t j = 1; j <= N; ++j ) x0 = x0 + b0[j]*max( 0., 1. - fabs( (double)N*xi - (double)j ) );
  if( P.t1 > 0. ){                                                 // a restart from the EXACT solution at t1, on the (frozen) mesh b0
    FFVar uin = G.add_var( "uin" );  S.add_input( uin, { xi } );  S.update_ref( uin, 0. );
    double const eps = P.eps, t1 = P.t1;
    in.push_back( FFModel::InputVal( uin, FFModel::t_Fun( [=]( FFModel::t_Coord const& c ){ double const z = c.at( xi );
      size_t const e = std::min<size_t>( N - 1, (size_t)std::max( 0., std::floor( N*z - 1e-9 ) ) );
      return exact( eps, t1, b0[e] + ( b0[e+1] - b0[e] )*( N*z - e ) ); } ) ) );
    S.add_equation( u - uin, { t, xi }, { LB, ALL }, ii ); }
  else if( P.phys ) S.add_equation( u - ( sin( 2.*kPI*xi ) + 0.5*sin( kPI*xi ) ), { t, xi }, { LB, ALL }, ii );   // u0( x ), as declared on a fixed mesh
  else
  S.add_equation( u - ( sin( 2.*kPI*x0 ) + 0.5*sin( kPI*x0 ) ), { t, xi }, { LB, ALL }, ii );
  S.add_equation( u, { t, xi }, { TI, LB }, ib );  S.add_equation( u, { t, xi }, { TI, UB }, ib );
  S.update_ref( u, [xi]( FFModel::t_Coord const& c ){ return u0( c.at( xi ) ); } );
  if( P.phys ) S.add_output( OpI( u, xi ), { t }, { P.tf - P.t1 } );   // int u dx
  else
  S.add_output( OpI( u*(double)N*h, xi ), { t }, { P.tf - P.t1 } );
  S.options.INTERFACE.IMPOSITION = OCFEMOL::Options::IC_STRONG;  if( galerkin ) S.options.INTERFACE.CLOSURE = OCFEMOL::Options::CLOSURE_GALERKIN;
  S.options.DISPLAY_LEVEL = P.log? 2: 0;  S.options.SOLVE.VERBOSE = 0;  S.options.SOLVE.RTOL = S.options.SOLVE.ATOL = P.tol;  S.options.SOLVE.NMAX = 20000;
  std::ostringstream os;  auto* old = std::cerr.rdbuf( os.rdbuf() );  auto* oldo = std::cout.rdbuf( os.rdbuf() );
  try{ R.setup = S.setup(); } catch( std::exception const& e ){ R.why = std::string( "setup threw: " ) + e.what(); }
  if( R.setup ){ R.n = S.nx();
    try{ if( S.solve( in ) == DAESLV_IDAS::NORMAL ){
           auto const& X = S.val_state().back();  auto const* M = S.semidiscrete_model();
           if( P.mesh == 2 ){ auto const& VS = S.val_state();
             for( size_t i = 0; i < VS.size(); ++i ){ std::vector<double> v( N + 1, 0. );  v[N] = 1.;  for( size_t j = 1; j < N; ++j ) v[j] = VS[i][ M->field_columns( s[j] ).at( 0 ) ];
               R.histT.push_back( P.tf*i/( VS.size() - 1. ) );  R.histS.push_back( v ); } }
           R.s.assign( N + 1, 0. );  R.s[N] = 1.;
           for( size_t j = 1; j < N; ++j ) R.s[j] = P.mesh == 3? [&]{ double v = 0.;  for( size_t r = D + 1; r-- > 0; ) v = v*P.tf + cf[j][r];  return v; }(): P.mesh? X[ M->field_columns( s[j] ).at( 0 ) ]: b0[j];
           auto const& cu = M->field_columns( u );  auto const& nod = M->field_nodes( u );
           R.err = 0.;
           for( size_t k = 0; k < cu.size(); ++k ){ double z = 0.;  for( auto const& [dv, zz] : nod[k] ) if( dv.id() == xi.id() ) z = zz;
             size_t const e = std::min<size_t>( N - 1, (size_t)std::max( 0., std::floor( N*z - 1e-9 ) ) );
             double const x = R.s[e] + ( R.s[e+1] - R.s[e] )*( N*z - e ), ex = exact( P.eps, P.tf, x );
             R.err = std::max( R.err, std::fabs( X[cu[k]] - ex ) );  R.u.push_back( X[cu[k]] );
             if( P.dump ) std::printf( "      %3zu  xi %.5f  x %.6f  u % .8f  exact % .8f\n", k, z, x, X[cu[k]], ex ); }
           for( size_t e = 0; e < N; ++e ){ R.hmin = std::min( R.hmin, R.s[e+1] - R.s[e] );  R.hmax = std::max( R.hmax, R.s[e+1] - R.s[e] ); }
           R.out = S.val_function().empty()? 0.: S.val_function().back();  R.steps = S.stats_solve.numSteps;  R.ok = true; }
         else R.why = "solve: " + S.extract_error(); }
    catch( std::exception const& e ){ R.why = std::string( "solve threw: " ) + e.what(); } }
  else if( R.why.empty() ){ R.why = "setup: " + S.extract_error(); }
  std::cerr.rdbuf( old );  std::cout.rdbuf( oldo );
  if( P.log ) std::cout << os.str() << std::flush;
  R.sec = std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count();
  return R;
}

// the fixed mesh declared on the breakpoints b (FFDom's own non-uniform elements), in the physical coordinate
static FFDom::TYPE fixed_nodes = FFDom::LGL;          // the node family of the fixed mesh (a diagnostic: (R2))
static Res fixed( double eps, double tf, std::vector<double> const& b, size_t nnd, double tol, bool width = false, size_t nuni = 0, int form = 0 )
{
  Res R;  auto const t0 = std::chrono::steady_clock::now();
  FFGraph G;  Probe S( &G );  FFPartial OpP;  FFIntegral OpI;
  FFVar t = G.add_var( "t" ), x = G.add_var( "x" ), u = G.add_var( "u" ), q = G.add_var( "q" );
  S.add_domain( t, FFDom( 0., tf, 1, FFDom::LGR, 2 ) );  S.add_domain( x, nuni? FFDom( 0., 1., nuni, fixed_nodes, nnd ): FFDom( b, fixed_nodes, nnd ) );  S.set_evolution_domain( t );   // nuni: FFDom's own uniform elements, all of ONE width
  int const ALL = FFDom::ALL, LB = FFDom::LB, UB = FFDom::UB, TI = ALL - LB, XI = ALL - LB - UB;
  FFModel::EqnOptions io( FFModel::EqnRole::INTERIOR, 0 ), ib( FFModel::EqnRole::BOUNDARY, 0 ), ii( FFModel::EqnRole::INITIAL, 0 );
  S.add_state( u, { t, x } );  S.add_state( q, { t, x } );  S.update_ref( q, 0. );
  S.add_equation( OpP( u, t ) - eps*OpP( q, x ) + ( form == 1? OpP( 0.5*u*u, x ): form == 2? OpP( u*u, x )/3. + u*q/3.: u*q ), { t, x }, { TI, XI }, io );
  S.add_equation( q - OpP( u, x ), { t, x }, { ALL, ALL }, galerkin? FFModel::EqnOptions( FFModel::EqnRole::LINK, 0 ): io );
  S.add_equation( u - ( sin( 2.*kPI*x ) + 0.5*sin( kPI*x ) ), { t, x }, { LB, ALL }, ii );
  S.add_equation( u, { t, x }, { TI, LB }, ib );  S.add_equation( u, { t, x }, { TI, UB }, ib );
  S.update_ref( u, [x]( FFModel::t_Coord const& c ){ return u0( c.at( x ) ); } );
  S.add_output( OpI( u, x ), { t }, { tf } );
  S.options.INTERFACE.IMPOSITION = OCFEMOL::Options::IC_STRONG;  if( galerkin ) S.options.INTERFACE.CLOSURE = OCFEMOL::Options::CLOSURE_GALERKIN;
  if( width ) S.options.INTERFACE.ROW_WEIGHT = OCFEMOL::Options::ROW_WEIGHT_WIDTH;
  S.options.DISPLAY_LEVEL = 0;  S.options.SOLVE.VERBOSE = 0;  S.options.SOLVE.RTOL = S.options.SOLVE.ATOL = tol;  S.options.SOLVE.NMAX = 20000;
  std::ostringstream os;  auto* old = std::cerr.rdbuf( os.rdbuf() );  auto* oldo = std::cout.rdbuf( os.rdbuf() );
  try{ R.setup = S.setup(); } catch( std::exception const& e ){ R.why = std::string( "setup threw: " ) + e.what(); }
  if( R.setup ){ R.n = S.nx();
    try{ if( S.solve( std::vector<FFModel::InputVal>{} ) == DAESLV_IDAS::NORMAL ){
           auto const& X = S.val_state().back();  auto const* M = S.semidiscrete_model();
           auto const& cu = M->field_columns( u );  auto const& nod = M->field_nodes( u );
           R.err = 0.;
           for( size_t k = 0; k < cu.size(); ++k ){ double z = 0.;  for( auto const& [dv, zz] : nod[k] ) if( dv.id() == x.id() ) z = zz;
             R.err = std::max( R.err, std::fabs( X[cu[k]] - exact( eps, tf, z ) ) );  R.u.push_back( X[cu[k]] ); }
           R.s = b;  if( nuni ){ R.hmin = R.hmax = 1./nuni; }  for( size_t e = 0; e + 1 < b.size(); ++e ){ R.hmin = std::min( R.hmin, b[e+1] - b[e] );  R.hmax = std::max( R.hmax, b[e+1] - b[e] ); }
           R.steps = S.stats_solve.numSteps;  R.ok = true; }
         else R.why = "solve: " + S.extract_error(); }
    catch( std::exception const& e ){ R.why = std::string( "solve threw: " ) + e.what(); } }
  else if( R.why.empty() ) R.why = "setup: " + S.extract_error();
  std::cerr.rdbuf( old );  std::cout.rdbuf( oldo );
  R.sec = std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count();
  return R;
}
// (H) the model of fixed(), declared in the physical coordinate on the breakpoints b, and FFModel::set_moving_mesh.
//     first: 1 the first-order form (q declared, its definition row LINK under the closure), 2 with u_xx.
//     mon: 1 the monitor given, reading q (first-order form only); 2 given, written sqrt( 1 + sqr( OpP( u, x ) ) ); 3 the built-in one.
//     pin: boundaries that do not move; out: an output of u asked at x = b[out] (0: none); twice: set up twice; reset: reset_moving_mesh()
//     before the setup; inputs: TAU and SIGMA inputs of the model, their values given to the solve; what: 1 no monitor and no state
//     named, 2 a pinned boundary that is not one, 3 a map of its own as well.
struct Lib { double eps = 1e-2, tf = 0.5, tol = 1e-10, tau = 2., sig = 1.;  std::vector<double> b;  size_t nnd = 8;  int first = 2, mon = 3;
             std::set<size_t> pin;  size_t out = 0;  bool twice = false, reset = false, inputs = false, equi = false;  int what = 0; };
struct LibRes : public Res { double outv = 0.;  bool same_vars = true;  size_t nmoving = 0;  std::vector<double> s0; };
static LibRes libmesh( Lib const& L )
{
  LibRes R;  auto const t0 = std::chrono::steady_clock::now();
  std::vector<double> const& b = L.b;  size_t const N = b.size() - 1;
  FFGraph G;  Probe S( &G );  FFPartial OpP;  FFIntegral OpI;
  FFVar t = G.add_var( "t" ), x = G.add_var( "x" ), u = G.add_var( "u" ), q = G.add_var( "q" );
  S.add_domain( t, FFDom( 0., L.tf, 1, FFDom::LGR, 2 ) );  S.add_domain( x, FFDom( b, FFDom::LGL, L.nnd ) );  S.set_evolution_domain( t );
  int const ALL = FFDom::ALL, LB = FFDom::LB, UB = FFDom::UB, TI = ALL - LB, XI = ALL - LB - UB;
  FFModel::EqnOptions io( FFModel::EqnRole::INTERIOR, 0 ), ib( FFModel::EqnRole::BOUNDARY, 0 ), ii( FFModel::EqnRole::INITIAL, 0 );
  S.add_state( u, { t, x } );
  if( L.first == 1 ){
    S.add_state( q, { t, x } );  S.update_ref( q, 0. );
    FFModel::EqnOptions il( galerkin? FFModel::EqnRole::LINK: FFModel::EqnRole::INTERIOR, 0 );  if( galerkin ) il.defines = q;
    S.add_equation( OpP( u, t ) - L.eps*OpP( q, x ) + u*q, { t, x }, { TI, XI }, io );
    S.add_equation( q - OpP( u, x ), { t, x }, { ALL, ALL }, il ); }
  else S.add_equation( OpP( u, t ) + u*OpP( u, x ) - L.eps*OpP( u, { { x, 2 } } ), { t, x }, { TI, XI }, io );
  S.add_equation( u - ( sin( 2.*kPI*x ) + 0.5*sin( kPI*x ) ), { t, x }, { LB, ALL }, ii );
  S.add_equation( u, { t, x }, { TI, LB }, ib );  S.add_equation( u, { t, x }, { TI, UB }, ib );
  S.update_ref( u, [x]( FFModel::t_Coord const& c ){ return u0( c.at( x ) ); } );
  S.add_output( OpI( u, x ), { t }, { L.tf } );
  if( L.out ) S.add_output( u, { t, x }, { L.tf, b[L.out] } );
  // THE ONE CALL
  FFModel::MovingMesh mm;  mm.TAU = L.tau;  mm.SIGMA = L.sig;  mm.PINNED = L.pin;
  if( L.equi ) mm.INITIAL = FFModel::MovingMesh::EQUIDISTRIBUTED;
  std::vector<FFModel::InputVal> in;
  if( L.inputs ){ FFVar const tv = G.add_var( "tau" ), sv = G.add_var( "sigma" );  S.add_input( tv, {} );  S.add_input( sv, {} );
    S.update_ref( tv, L.tau );  S.update_ref( sv, L.sig );  mm.TAU = tv;  mm.SIGMA = sv;  in = { { tv, { L.tau } }, { sv, { L.sig } } }; }
  if( L.what == 2 ) mm.PINNED = { N };
  if( L.what == 1 ) S.set_moving_mesh( x, mm );
  else if( L.mon == 3 ){ mm.STATES = { u };  S.set_moving_mesh( x, mm ); }
  else S.set_moving_mesh( x, sqrt( 1. + sqr( L.mon == 1? q: OpP( u, x ) ) ), mm );
  if( L.what == 3 ) S.set_coordinate_map( x, x*( 1. + 0.1*t*( 1. - x ) ) );
  if( L.reset ) S.reset_moving_mesh();
  S.options.INTERFACE.IMPOSITION = OCFEMOL::Options::IC_STRONG;  if( galerkin ) S.options.INTERFACE.CLOSURE = OCFEMOL::Options::CLOSURE_GALERKIN;
  S.options.DISPLAY_LEVEL = 0;  S.options.SOLVE.VERBOSE = 0;  S.options.SOLVE.RTOL = S.options.SOLVE.ATOL = L.tol;  S.options.SOLVE.NMAX = 20000;
  std::ostringstream os;  auto* old = std::cerr.rdbuf( os.rdbuf() );  auto* oldo = std::cout.rdbuf( os.rdbuf() );
  try{ R.setup = S.setup();
    if( R.setup && L.twice ){ auto const h1 = S.moving_mesh( x );  R.setup = S.setup();  auto const h2 = S.moving_mesh( x );
      R.same_vars = h1.size() == h2.size();  for( size_t k = 0; k < h1.size() && R.same_vars; ++k ) R.same_vars = h1[k].cst() == h2[k].cst() && ( h1[k].cst() || h1[k].id() == h2[k].id() ); } }
  catch( std::exception const& e ){ R.why = std::string( "setup threw: " ) + e.what(); }
  if( R.setup ){ R.n = S.nx();
    try{ if( S.solve( in ) == DAESLV_IDAS::NORMAL ){
           auto const& X = S.val_state().back();  auto const* M = S.semidiscrete_model();
           auto const hs = S.moving_mesh( x );  R.s = b;
           for( size_t j = 0; j < hs.size() && j <= N; ++j ){ if( hs[j].cst() ) R.s[j] = hs[j].num().val();  else{ R.s[j] = X[ M->field_columns( hs[j] ).at( 0 ) ];  ++R.nmoving; } }
           R.s0 = R.s;  for( size_t j = 0; j < hs.size() && j <= N; ++j ) if( !hs[j].cst() ) R.s0[j] = S.val_state().front()[ M->field_columns( hs[j] ).at( 0 ) ];
           auto const& cu = M->field_columns( u );  auto const& nod = M->field_nodes( u );
           R.err = 0.;
           for( size_t k = 0; k < cu.size(); ++k ){ double z = 0.;  for( auto const& [dv, zz] : nod[k] ) if( dv.id() == x.id() ) z = zz;
             size_t e = 0;  while( e + 1 < N && z > b[e+1] + 1e-12 ) ++e;
             double const xp = R.s[e] + ( R.s[e+1] - R.s[e] )*( z - b[e] )/( b[e+1] - b[e] );
             R.err = std::max( R.err, std::fabs( X[cu[k]] - exact( L.eps, L.tf, xp ) ) );  R.u.push_back( X[cu[k]] ); }
           for( size_t e = 0; e < N; ++e ){ R.hmin = std::min( R.hmin, R.s[e+1] - R.s[e] );  R.hmax = std::max( R.hmax, R.s[e+1] - R.s[e] ); }
           R.out = S.val_function().empty()? 0.: S.val_function().front();  R.outv = S.val_function().size() > 1? S.val_function().back(): 0.;
           R.steps = S.stats_solve.numSteps;  R.ok = true; }
         else R.why = "solve: " + S.extract_error(); }
    catch( std::exception const& e ){ R.why = std::string( "solve threw: " ) + e.what(); } }
  else if( R.why.empty() ){ std::string const m = os.str();  size_t const p = std::min( m.find( "MOVING MESH:" ), m.find( "COORDINATE MAP:" ) );
    R.why = p == std::string::npos? "setup: " + S.extract_error(): "refused -- " + m.substr( p, m.find( '\n', p ) - p ); }
  std::cerr.rdbuf( old );  std::cout.rdbuf( oldo );
  R.sec = std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count();
  return R;
}
static void line( std::string const& what, Res const& R )
{
  if( R.ok ) std::printf( "    %-50s %4zu unknowns, %4zu steps, %s;  max |u - exact| %.2e;  widths %.1e .. %.1e\n", what.c_str(), R.n, R.steps, clk( R.sec ).c_str(), R.err, R.hmin, R.hmax );
  else       std::printf( "    %-50s %s\n", what.c_str(), R.why.substr( 0, 230 ).c_str() );
}
// the error at the six end times 0.25 .. 0.5, and its largest
static double ladder( std::string const& what, Par P, bool fix = false )
{
  double worst = 0.;  std::printf( "    %-50s", what.c_str() );
  for( double tf : { 0.25, 0.3, 0.35, 0.4, 0.45, 0.5 } ){ P.tf = tf;
    std::vector<double> b;  for( size_t k = 0; k <= P.nel; ++k ) b.push_back( (double)k/P.nel );
    Res const R = fix? fixed( P.eps, tf, b, P.nnd, P.tol ): run( P );
    if( R.ok ){ std::printf( " %.1e", R.err );  worst = std::max( worst, R.err ); } else { std::printf( "  failed" );  worst = 1.; } }
  std::printf( "\n" );  return worst;
}
static std::vector<double> skewed( size_t N, double g ){ std::vector<double> b;  for( size_t k = 0; k <= N; ++k ){ double const z = (double)k/N;  b.push_back( z + g*std::sin( 2*kPI*z ) ); }  return b; }

int main( int argc, char** argv )
{
  Par Q;  bool one = false, repro = false, replay = false, lad = false, growth = false;  double restart = 0.;  size_t nfix = 0;
  int lib = 0, lfirst = 2;  std::set<size_t> lpin;  size_t lout = 0;  bool linp = false;   // --lib m: the mesh by FFModel::set_moving_mesh, the monitor as in Lib::mon; --first, --pin j, --out j, --inputs
  for( int i = 1; i < argc; ++i ){ std::string const a = argv[i];  auto num = [&]{ return i + 1 < argc? std::atof( argv[++i] ): 0.; };
    if( a == "--repro" ){ repro = true; continue; }
    one = true;
    if( a == "--eps" ) Q.eps = num(); else if( a == "--tf" ) Q.tf = num(); else if( a == "--tau" ) Q.tau = num(); else if( a == "--tol" ) Q.tol = num();
    else if( a == "--nel" ) Q.nel = (size_t)num(); else if( a == "--nnd" ) Q.nnd = (size_t)num(); else if( a == "--a" ){ Q.a = num(); Q.mesh = 1; }
    else if( a == "--mmpde" ) Q.mesh = 2; else if( a == "--ideal" ) Q.mesh = 3; else if( a == "--sig" ) Q.sig = num(); else if( a == "--phys" ) Q.phys = (int)num(); else if( a == "--nochi" ) Q.nochi = (int)num(); else if( a == "--mon" ) Q.mon = (int)num(); else if( a == "--equal" ) Q.hw = false; else if( a == "--form" ) Q.form = (int)num(); else if( a == "--damp" ) Q.damp = num(); else if( a == "--cut" ){ double const d = num();  Q.nel = 11;  Q.b0.clear();  for( int k = 0; k <= 10; ++k ){ Q.b0.push_back( k/10. );  if( k == 4 ) Q.b0.push_back( 0.4 + d ); } }
    else if( a == "--lib" ) lib = (int)num(); else if( a == "--first" ) lfirst = 1; else if( a == "--pin" ) lpin.insert( (size_t)num() ); else if( a == "--out" ) lout = (size_t)num(); else if( a == "--inputs" ) linp = true;
    else if( a == "--galerkin" ) galerkin = true; else if( a == "--ladder" ) lad = true; else if( a == "--growth" ) growth = true; else if( a == "--fixed" ) nfix = (size_t)num();
    else if( a == "--restart" ) restart = num(); else if( a == "--replay" ) replay = true; else if( a == "--skew" ) Q.b0 = skewed( Q.nel, num() ); else if( a == "--log" ) Q.log = true; else if( a == "--dump" ) Q.dump = true;
    else { std::printf( "unknown argument %s\n", a.c_str() ); return 2; } }
  if( one ){ char b[160]; std::snprintf( b, sizeof b, "eps %g, %zu x %zu, mesh %d, tau %g, sig %g, tf %g:", Q.eps, Q.nel, Q.nnd, Q.mesh, Q.tau, Q.sig, Q.tf );
    if( restart > 0. || replay ){                                  // diagnostics of a moving run: its final mesh frozen; its history replayed
      Par A = Q;  A.mesh = 2;  A.nst = 20;  Res const RA = run( A );  line( b, RA );  if( !RA.ok ) return 1;
      for( double dt : { 0.01, 0.02, 0.05 } ){ if( dt > restart ) continue;
        Par B = Q;  B.mesh = 0;  B.b0 = RA.s;  B.t1 = Q.tf - dt;  char c[96]; std::snprintf( c, sizeof c, "  its final mesh FROZEN, exact u at tf - %g:", dt );  line( c, run( B ) ); }
      if( replay ){ Par C = Q;  C.mesh = 3;  C.fitT = RA.histT;  C.fitB = RA.histS;  Res const RC = run( C );
        std::printf( "    (history of %zu samples, fitted within %.1e)\n", RA.histT.size(), RC.fit );  line( "  its breakpoint history REPLAYED:", RC ); }
      return 0; }
    if( galerkin ) std::printf( "  (CLOSURE_GALERKIN, the definition rows of q declared LINK)\n" );
    if( lib ){ Lib L;  L.eps = Q.eps;  L.tf = Q.tf;  L.tol = Q.tol;  L.tau = Q.tau;  L.sig = Q.sig;  L.nnd = Q.nnd;  L.first = lfirst;  L.mon = lib;  L.pin = lpin;  L.out = lout;  L.inputs = linp;
      L.b = Q.b0;  if( L.b.empty() ) for( size_t k = 0; k <= Q.nel; ++k ) L.b.push_back( (double)k/Q.nel );
      LibRes const r = libmesh( L );  line( "set_moving_mesh:", r );
      if( r.ok ){ std::printf( "    %zu moving boundaries:", r.nmoving );  for( double v : r.s ) std::printf( " %.6f", v );  std::printf( "\n" );
        if( lout ) std::printf( "    u( tf, %g ) = %.12f (exact at that point %.12f)\n", L.b[lout], r.outv, exact( L.eps, L.tf, L.b[lout] ) ); }
      return r.ok? 0: 1; }
    if( lad ){ Par L = Q;  if( nfix ) L.nel = nfix;  ladder( b, L, nfix > 0 );  return 0; }
    if( Q.phys ){ Par H = Q;  H.phys = 0;  Res const A = run( H ), B = run( Q );  line( "the rows by hand:", A );  line( "declared in x, the map given:", B );
      if( A.ok && B.ok && A.u.size() == B.u.size() ){ double du = 0., ds = 0.;  for( size_t k = 0; k < A.u.size(); ++k ) du = std::max( du, std::fabs( A.u[k] - B.u[k] ) );
        for( size_t k = 0; k < A.s.size(); ++k ) ds = std::max( ds, std::fabs( A.s[k] - B.s[k] ) );
        std::printf( "    max difference at the nodes: u %.2e, breakpoints %.2e, int u dx %.2e\n", du, ds, std::fabs( A.out - B.out ) ); }
      return 0; }
    spec::on = growth;
    line( b, nfix? fixed( Q.eps, Q.tf, {}, Q.nnd, Q.tol, false, nfix ): run( Q ) );
    if( growth ){ std::printf( "    the largest growth rates at tf:" );  for( size_t k = 0; k < spec::lam.size() && k < 4; ++k ) std::printf( " %+.2f", spec::lam[k] );
      std::printf( "   (the leading mode within %.3f of P7 on the nodes)\n", p7_distance() ); }
    return 0; }

  std::printf( "(A) the coordinates, eps = 5e-2 on 10 x 8\n" );
  { Par P;  Res const E = run( P ), F = fixed( P.eps, P.tf, skewed( 10, 0. ), P.nnd, P.tol );
    line( "frozen at s_k = xi_k:", E );  line( "the fixed mesh:", F );
    double d = 1.;  if( E.ok && F.ok && E.u.size() == F.u.size() ){ d = 0.;  for( size_t k = 0; k < E.u.size(); ++k ) d = std::max( d, std::fabs( E.u[k] - F.u[k] ) ); }
    check( E.ok && F.ok && d < 1e-9, "frozen uniform breakpoints (the width an input in the rows) = the fixed mesh, node by node, to 1e-9", d );
    // one small element cut into the uniform mesh at 0.4: a refinement.  The interface row is the SUM of the two sides'
    // rows as they are written: written times the width they weigh the sides by their widths; as the fixed mesh on
    // FFDom's own breakpoints writes them (--equal: the evolution row), equally
    Par P1;  P1.nel = 11;  for( int k = 0; k <= 10; ++k ){ P1.b0.push_back( k/10. );  if( k == 4 ) P1.b0.push_back( 0.402 ); }
    Res const C = run( P1 ), Cf = fixed( P1.eps, P1.tf, P1.b0, P1.nnd, P1.tol );
    line( "an element of width 0.002 cut in at 0.4:", C );  line( "the fixed mesh declared on those breakpoints:", Cf );
    check( C.ok && C.err < 1.05*E.err, "a 50x smaller neighbour does no harm where the rows are weighted by the element's width", C.err );
    check( Cf.ok && Cf.err > 3.*C.err, "... and costs the fixed mesh, whose interface rows weigh the two sides equally, more than 3x", Cf.ok? Cf.err/C.err: 0. );
    // INTERFACE.ROW_WEIGHT = ROW_WEIGHT_WIDTH: the plan weighs the two rows at a face by their elements' widths --
    // the fixed mesh is then the frozen one above, node by node
    Res const Cw = fixed( P1.eps, P1.tf, P1.b0, P1.nnd, P1.tol, true );  line( "... under INTERFACE.ROW_WEIGHT = WIDTH:", Cw );
    double dw = 1.;  if( C.ok && Cw.ok && C.u.size() == Cw.u.size() ){ dw = 0.;  for( size_t k = 0; k < C.u.size(); ++k ) dw = std::max( dw, std::fabs( C.u[k] - Cw.u[k] ) ); }
    check( Cw.ok && Cw.err < 1.05*E.err && dw < 1e-9, "ROW_WEIGHT_WIDTH: the fixed mesh keeps the uniform mesh's error, and is the frozen one node by node to 1e-9", dw );
    Res const Fe = fixed( P.eps, P.tf, {}, P.nnd, P.tol, false, 10 ), Fw = fixed( P.eps, P.tf, {}, P.nnd, P.tol, true, 10 );
    double du = 1.;  if( Fe.ok && Fw.ok && Fe.u.size() == Fw.u.size() ){ du = 0.;  for( size_t k = 0; k < Fe.u.size(); ++k ) du = std::max( du, std::fabs( Fe.u[k] - Fw.u[k] ) ); }
    check( Fe.ok && Fw.ok && du == 0., "ROW_WEIGHT_WIDTH on FFDom's uniform elements: the same numbers to the last bit", du );
    Par P2;  P2.mesh = 1;  P2.a = 0.5;  Res const A = run( P2 );  line( "prescribed, s_k' = 0.5 xi_k (1 - xi_k):", A );
    Par P3;  P3.mesh = 1;  P3.a = 2.;   Res const B = run( P3 );  line( "prescribed, s_k' = 2 xi_k (1 - xi_k):", B );
    check( A.ok && A.err < 2e-6 && B.ok && B.err < 5e-6, "a distributed row carrying the rates of lumped states: the exact solution to 2e-6 (a = 0.5) and 5e-6 (a = 2)", std::max( A.err, B.err ) ); }

  std::printf( "\n(B) the mesh equations on 10 x 8, tau = 2, sig = 1: the error at t = 0.25, 0.3, ..., 0.5\n" );
  { Par P;  P.mesh = 2;
    double const f5 = ladder( "eps = 5e-2, the fixed mesh:", P, true ), m5 = ladder( "eps = 5e-2, moving elements:", P );
    check( m5 < 2e-6 && m5 < f5, "eps = 5e-2: lumped rows reading the field through integrals; below the fixed mesh's largest error", m5 );
    P.eps = 2e-2;
    double const f2 = ladder( "eps = 2e-2, the fixed mesh:", P, true ), m2 = ladder( "eps = 2e-2, moving elements:", P );
    check( m2 < 1e-4 && m2 < f2/20., "eps = 2e-2: more than 20x below the fixed mesh on the same 80 nodes, over the six times", f2/m2 ); }

  std::printf( "\n(C) eps = 1e-2 (max |u_x| = 41 at t = 0.25): 10 moving elements against 10 and 20 fixed ones, the same six times\n" );
  { Par P;  P.eps = 1e-2;  P.mesh = 2;
    double const f10 = ladder( "10 fixed elements:", P, true );  Par P20 = P;  P20.nel = 20;  double const f20 = ladder( "20 fixed elements:", P20, true );
    double const m10 = ladder( "10 moving elements:", P );
    check( m10 < 2e-4 && m10 < f10/100. && m10 < f20/10., "10 moving elements: more than 100x below 10 fixed ones and 10x below 20 fixed ones", f10/m10 ); }

  std::printf( "\n(D) eps = 5e-3 (max |u_x| = 91) on 16 x 8, tau = 1: the top Legendre mode\n" );
  { Par P;  P.eps = 5e-3;  P.nel = 16;  P.mesh = 2;  P.tau = 1.;  P.tf = 0.25;
    spec::on = true;
    Res const M = run( P );  double const lm = spec::lam.empty()? 0.: spec::lam[0], dm = p7_distance();
    Par Fz = P;  Fz.mesh = 0;  Fz.b0 = M.s;  Fz.t1 = P.tf - 0.005;  Res const Z = run( Fz );  double const lz = spec::lam.empty()? 0.: spec::lam[0];
    Res const U = fixed( P.eps, P.tf, {}, 8, P.tol, false, 40 );  double const lu = spec::lam.empty()? 0.: spec::lam[0], du = p7_distance();
    Par Pd = P;  Pd.damp = 200.;  Res const D = run( Pd );  double const ld = spec::lam.empty()? 0.: spec::lam[0];
    spec::on = false;
    std::printf( "    the largest growth rate of the semi-discrete system at t = 0.25:\n" );
    std::printf( "      16 moving elements                 %+7.2f   (its mode on u: P7 on the nodes of each element, within %.3f)\n", lm, dm );
    std::printf( "      their mesh at t = 0.25, FROZEN     %+7.2f\n", lz );
    std::printf( "      40 fixed uniform elements          %+7.2f   (P7 within %.3f)\n", lu, du );
    std::printf( "      16 moving elements, P7 damped      %+7.2f\n", ld );
    check( M.ok && Z.ok && U.ok && lm > 10. && lz > 10. && lu > 10., "a growing mode, rate about 20 = 0.22 max |u_x|: moving, on the same mesh frozen, and on 40 fixed uniform elements", lm );
    check( dm < 0.02, "on the moving elements it is the top Legendre mode P7 of each element (within 0.02 of P7 on the nodes)", dm );
    check( du < 0.1, "on the 40 fixed elements, where the front is not resolved, it is P7 within 0.1", du );
    check( D.ok && ld < 2., "with that mode damped at rate 200 in each element, no growth rate above 2", ld );
    Par Q5 = P;  Q5.tf = 0.5;  Res const E = run( Q5 );  line( "16 moving elements to t = 0.5:", E );
    Pd.tf = 0.5;  double const md = ladder( "... P7 damped, t = 0.25 .. 0.5:", Pd );
    check( E.ok && md < 2e-5 && E.err > 50.*md, "the error stays below 2e-5 over the six times with the mode damped; undamped it is more than 50x that at t = 0.5", E.ok? E.err/md: 0. ); }

  std::printf( "\n(E) CLOSURE_GALERKIN, the definition rows of q declared LINK: u continuous, q one-sided -- the growing mode is not there\n" );
  { galerkin = true;  spec::on = true;
    Res const U = fixed( 5e-3, 0.25, {}, 8, 1e-8, false, 40 );  double const lu = spec::lam.empty()? 99.: spec::lam[0];
    Par P;  P.eps = 5e-3;  P.nel = 16;  P.mesh = 2;  P.tf = 0.25;  Res const M = run( P );  double const lm = spec::lam.empty()? 99.: spec::lam[0];
    spec::on = false;
    std::printf( "    the largest growth rate of the semi-discrete system at t = 0.25, eps = 5e-3:\n" );
    std::printf( "      40 fixed uniform elements          %+7.2f   (max |u - exact| %.2e)%s\n", lu, U.err, U.ok? "": ( "  " + U.why.substr( 0, 120 ) ).c_str() );
    std::printf( "      16 moving elements                 %+7.2f   (max |u - exact| %.2e)%s\n", lm, M.err, M.ok? "": ( "  " + M.why.substr( 0, 120 ) ).c_str() );
    check( U.ok && lu < 1., "40 fixed uniform elements: no growth rate above 1 (CLOSURE_COLLOCATION: +18.7 in (D); the emulator of the closure: 0.0)", std::fabs( lu ) );
    check( M.ok && lm < 2., "16 moving elements: none above 2 (CLOSURE_COLLOCATION: +20.6; +1.1 with P7 damped)", std::fabs( lm ) );
    double const m5 = ladder( "eps = 5e-3, 16 moving elements, t = 0.25 .. 0.5:", P );
    check( m5 < 3e-6, "eps = 5e-3 on 16 moving elements, nothing damped: within 3e-6 over the six end times", m5 );
    Par P1;  P1.eps = 1e-2;  P1.mesh = 2;  double const m1 = ladder( "eps = 1e-2, 10 moving elements, t = 0.25 .. 0.5:", P1 );
    check( m1 < 5e-6, "eps = 1e-2 on 10 moving elements: within 5e-6 (CLOSURE_COLLOCATION in (C): 8.9e-5)", m1 );
    galerkin = false; }

  std::printf( "\n(F) the model declared in the physical coordinate, the map given (FFModel::set_coordinate_map): the library writes the rows\n" );
  { auto cmp = [&]( char const* what, Par H, int phys, int hform = -1 ){ Par Q = H;  Q.phys = phys;  if( hform >= 0 ) H.form = hform;
      Res const A = run( H ), B = run( Q );  double d = 9.;
      if( A.ok && B.ok && A.u.size() == B.u.size() ){ d = std::fabs( A.out - B.out );  for( size_t k = 0; k < A.u.size(); ++k ) d = std::max( d, std::fabs( A.u[k] - B.u[k] ) );
        for( size_t k = 0; k < A.s.size(); ++k ) d = std::max( d, std::fabs( A.s[k] - B.s[k] ) ); }
      std::printf( "    %-78s %.1e%s\n", what, d, B.ok? "": ( "  " + B.why.substr( 0, 110 ) ).c_str() );  return d; };
    std::printf( "    max difference to the rows written by hand: u at the nodes, the breakpoints, int u dx\n" );
    Par P0;  double const d0 = cmp( "breakpoints frozen:", P0, 1 );
    Par P1;  P1.mesh = 1;  P1.a = 0.5;  double const d1 = cmp( "a prescribed motion (rates of lumped states in the row of u):", P1, 1 );
    Par P2;  P2.mesh = 2;  double const d2 = cmp( "the mesh equations, eps = 5e-2:", P2, 1 );
    galerkin = true;
    Par P3;  P3.mesh = 2;  P3.eps = 1e-2;  double const d3 = cmp( "the mesh equations, eps = 1e-2, CLOSURE_GALERKIN:", P3, 1 );
    double const d4 = cmp( "... with u_xx declared (the order reduction's auxiliary), prescribed motion:", P1, 2 );
    Par P5 = P2;  P5.form = 1;  double const d5 = cmp( "... the convective term declared ( u^2 / 2 )_x:", P5, 1, 0 );
    Par P6 = P2;  P6.form = 2;  double const d6 = cmp( "... declared as the split ( u^2 )_x / 3 + u u_x / 3:", P6, 1, 0 );
    galerkin = false;
    check( d0 < 1e-10 && d1 < 1e-10 && d2 < 1e-10 && d3 < 1e-10, "declared in x = the rows written by hand, to 1e-10: frozen, prescribed, the mesh equations under both closures", std::max( std::max( d0, d1 ), std::max( d2, d3 ) ) );
    check( d4 < 1e-10, "u_xx declared: the same rows (the ALE term reads the order reduction's auxiliary), to 1e-10", d4 );
    check( d5 < 1e-10 && d6 < 1e-10, "the three declarations of the convective term in x: ONE discretisation, the hand rows with u q, to 1e-10 (the order"
                                    " reduction reads u_x from q, as on a fixed mesh)", std::max( d5, d6 ) ); }

  std::printf( "\n(G) no input: the element indicators as derivatives of ramps, taken by the collocation (tolerance 1e-10)\n" );
  { auto both = [&]( char const* what, Par H, int nochi, int phys, size_t& n0, size_t& n1 ){ H.tol = 1e-10;  Par Q = H;  Q.nochi = nochi;  Q.phys = phys;
      Res const A = run( H ), B = run( Q );  double d = 9.;  n0 = A.n;  n1 = B.n;
      if( A.ok && B.ok && A.u.size() == B.u.size() ){ d = 0.;  for( size_t k = 0; k < A.u.size(); ++k ) d = std::max( d, std::fabs( A.u[k] - B.u[k] ) );
        for( size_t k = 0; k < A.s.size(); ++k ) d = std::max( d, std::fabs( A.s[k] - B.s[k] ) ); }
      std::printf( "    %-74s %.1e   (%zu unknowns with the inputs, %zu without)%s\n", what, d, n0, n1, B.ok? "": ( "  " + B.why.substr( 0, 100 ) ).c_str() );  return d; };
    std::printf( "    max difference to the rows with the indicator inputs: u at the nodes, the breakpoints\n" );
    size_t a0, a1, b0, b1, c0, c1, d0, d1, e0, e1;
    Par P1;  P1.mesh = 1;  P1.a = 0.5;  double const g1 = both( "a prescribed motion, the width from the ramps:", P1, 2, 0, a0, a1 );
    Par P2;  P2.mesh = 2;  double const g2 = both( "the mesh equations, eps = 5e-2, the integrals over the elements from the ramps:", P2, 1, 0, b0, b1 );
    double const g3 = both( "... and the width:", P2, 2, 0, c0, c1 );
    galerkin = true;
    Par P3;  P3.mesh = 2;  P3.eps = 1e-2;  double const g4 = both( "the mesh equations, eps = 1e-2, CLOSURE_GALERKIN:", P3, 2, 0, d0, d1 );
    double const g5 = both( "declared in x, a prescribed motion, J NOT given (the derivative of the map):", P1, 2, 1, e0, e1 );
    galerkin = false;
    check( g1 < 1e-9 && g5 < 1e-9, "the width N h, and J of the model declared in x, as the collocation's derivative of the map: the same values to 1e-9", std::max( g1, g5 ) );
    check( g2 < 1e-7 && g3 < 1e-7 && g4 < 1e-7, "the mesh equations with no input: the same values to 1e-7 (the integration tolerance: the integrals are no longer unknowns)", std::max( g2, std::max( g3, g4 ) ) );
    check( b1 + P2.nel == b0 && c1 + P2.nel == c0, "... and one unknown fewer per element: the N integrals over the elements are not named as states" ); }

  std::printf( "\n(H) the mesh written by the library: the model declared as on a fixed mesh, and FFModel::set_moving_mesh (CLOSURE_GALERKIN, tau = 2, sig = 1, tolerance 1e-10)\n" );
  { galerkin = true;
    auto uni = []( size_t n ){ std::vector<double> b( n + 1 );  for( size_t k = 0; k <= n; ++k ) b[k] = (double)k/n;  return b; };
    auto diff = []( Res const& A, Res const& B ){ double d = 9.;
      if( A.ok && B.ok && A.u.size() == B.u.size() && A.s.size() == B.s.size() ){ d = 0.;  for( size_t k = 0; k < A.u.size(); ++k ) d = std::max( d, std::fabs( A.u[k] - B.u[k] ) );
        for( size_t k = 0; k < A.s.size(); ++k ) d = std::max( d, std::fabs( A.s[k] - B.s[k] ) ); }
      return d; };
    // the same rows declared by hand: the model in x, the map given with no J, the monitor's integrals over [ s_k, s_k+1 ]
    Par H;  H.mesh = 2;  H.eps = 1e-2;  H.tol = 1e-10;  H.phys = 2;  H.nochi = 2;  H.mon = 3;  Res const hand = run( H );
    Lib L;  L.b = uni( 10 );  LibRes const lib = libmesh( L );
    double const d1 = diff( hand, lib );
    std::printf( "    eps = 1e-2, 10 x 8, t = 0.5:  hand-declared rows %.2e (%zu unknowns, %zu steps);  set_moving_mesh %.2e (%zu unknowns, %zu steps);  max difference, u at the nodes and the boundaries: %.1e%s\n",
                 hand.err, hand.n, hand.steps, lib.err, lib.n, lib.steps, d1, lib.ok? "": ( "  " + lib.why.substr( 0, 120 ) ).c_str() );
    check( d1 < 1e-8 && lib.n == hand.n, "the model declared as on a fixed mesh and one call: the values of the hand-declared mesh to 1e-8, the same unknowns", d1 );
    double w = 0.;  std::printf( "    the six end times 0.25 .. 0.5:" );
    for( double tf : { 0.25, 0.3, 0.35, 0.4, 0.45, 0.5 } ){ Lib Q = L;  Q.tf = tf;  LibRes const r = libmesh( Q );  w = std::max( w, r.ok? r.err: 1. );  std::printf( " %.1e", r.ok? r.err: 1. ); }
    Lib F = L;  F.eps = 5e-3;  F.b = uni( 16 );  F.tf = 0.25;  LibRes const f16 = libmesh( F );
    std::printf( ";   eps = 5e-3 on 16 x 8, t = 0.25: %.1e\n", f16.ok? f16.err: 1. );
    check( w < 2.5e-6 && f16.ok && f16.err < 1.3e-6, "the errors of (E): within 2.5e-6 over the six end times at eps = 1e-2 on 10 x 8, 1.3e-6 at eps = 5e-3 on 16 x 8", w );
    // the monitor, three ways; the first-order form
    Lib M1 = L;  M1.first = 1;  M1.mon = 1;  Lib M2 = M1;  M2.mon = 2;  Lib M3 = M1;  M3.mon = 3;  Lib M4 = L;  M4.mon = 2;
    LibRes const m1 = libmesh( M1 ), m2 = libmesh( M2 ), m3 = libmesh( M3 ), m4 = libmesh( M4 );
    std::printf( "    first-order form (q declared): the monitor reading q %.2e;  written with d/dx u %.2e (difference %.1e);  the built-in one (difference %.1e);  u_xx declared, the monitor given: difference to the built-in %.1e%s\n",
                 m1.err, m2.ok? m2.err: 1., diff( m1, m2 ), diff( m1, m3 ), diff( lib, m4 ), m2.ok? "": ( "  " + m2.why.substr( 0, 110 ) ).c_str() );
    check( diff( m1, m2 ) < 1e-9, "the monitor written with the derivative of u, in a model that declares that derivative as a state: the state is read (it was named a second time: index 2, refused)", diff( m1, m2 ) );
    check( diff( m1, m3 ) < 1e-9 && diff( lib, m4 ) < 1e-9, "the built-in arc-length monitor of the states named = the same monitor given as an expression", std::max( diff( m1, m3 ), diff( lib, m4 ) ) );
    // the rows written by hand in the reference coordinate, the derivative carried with the metric ( N h q - u_xi = 0 ): the monitor written
    // with u_xi / ( N h ) against the monitor reading q
    { Par Hq;  Hq.mesh = 2;  Hq.eps = 1e-2;  Hq.tol = 1e-10;  Par Hd = Hq;  Hd.mon = 1;  Res const hq = run( Hq ), hd = run( Hd );
      std::printf( "    the rows by hand in xi ( N h q - u_xi = 0 ): the monitor reading q %.2e;  written with u_xi / ( N h ) %.2e, %zu unknowns for %zu (difference %.1e)\n", hq.err, hd.ok? hd.err: 1., hd.n, hq.n, diff( hq, hd ) );
      check( diff( hq, hd ) < 1e-8 && hd.n == hq.n, "... and where the row carries the derivative with a metric: the same values to 1e-8, no state added (it was 8.6e-3: the row lost its derivative to the new state, and the plan its auxiliary -- CLOSURE_COLLOCATION's, silently)", diff( hq, hd ) ); }
    // TAU and SIGMA inputs of the model
    { Lib LI = L;  LI.inputs = true;  LibRes const li = libmesh( LI );
      std::printf( "    TAU and SIGMA inputs of the model, their values given to the solve: difference to the numbers %.1e%s\n", diff( lib, li ), li.ok? "": ( "  " + li.why.substr( 0, 150 ) ).c_str() );
      check( diff( lib, li ) < 1e-12, "MovingMesh::TAU and SIGMA as inputs of the model: the values of the numbers", diff( lib, li ) ); }
    // a declared mesh that is not uniform, frozen by a large tau: the fixed mesh on those elements
    std::vector<double> bs( 11 );  for( size_t k = 0; k <= 10; ++k ) bs[k] = k/10. + 0.03*std::sin( 2.*kPI*k/10. );
    Lib Z;  Z.eps = 5e-2;  Z.b = bs;  Z.tau = 1e9;  Z.tol = 1e-10;  LibRes const z = libmesh( Z );   Res const zf = fixed( 5e-2, 0.5, bs, 8, 1e-10 );
    double dz = 9.;  if( z.ok && zf.ok && z.u.size() == zf.u.size() ){ dz = 0.;  for( size_t k = 0; k < z.u.size(); ++k ) dz = std::max( dz, std::fabs( z.u[k] - zf.u[k] ) ); }
    double ds = 0.;  for( size_t k = 0; k < bs.size() && k < z.s.size(); ++k ) ds = std::max( ds, std::fabs( z.s[k] - bs[k] ) );
    Lib Zm = Z;  Zm.tau = 2.;  Zm.eps = 1e-2;  LibRes const zm = libmesh( Zm );   Res const zmf = fixed( 1e-2, 0.5, bs, 8, 1e-10 );
    std::printf( "    declared elements that are not uniform (s_k = xi_k + 0.03 sin 2 pi xi_k), eps = 5e-2, tau = 1e9: max difference to the fixed mesh on them %.1e, the boundaries moved by %.1e;   moving (tau = 2, eps = 1e-2): %.2e, fixed %.2e\n",
                 dz, ds, zm.ok? zm.err: 1., zmf.ok? zmf.err: 1. );
    check( dz < 1e-7 && ds < 1e-7, "a declared mesh that is not uniform is the mesh at the start and the reference: frozen, the fixed-mesh values to 1e-7", dz );
    check( zm.ok && zmf.ok && zm.err < 0.01*zmf.err, "... and moving from it at eps = 1e-2: more than 100x below the fixed mesh on the same elements", zm.ok && zmf.ok? zmf.err/zm.err: 0. );
    // a pinned boundary, and an output there
    Lib P5 = L;  P5.pin = { 5 };  P5.out = 5;  LibRes const p5 = libmesh( P5 );   Lib P0 = L;  P0.out = 5;  LibRes const p0 = libmesh( P0 );
    double nodal = 0.;  if( p5.ok ) nodal = exact( P5.eps, P5.tf, 0.5 );
    std::printf( "    the boundary at x = 0.5 pinned: %.2e, %zu moving boundaries of 9, it stays at %.15g;  u( tf, 0.5 ) asked as an output: %.9f (exact %.9f)\n      not pinned, the same output: %s\n",
                 p5.ok? p5.err: 1., p5.nmoving, p5.s.size() > 5? p5.s[5]: -1., p5.outv, nodal, p0.ok? "NOT refused": p0.why.substr( 0, 190 ).c_str() );
    check( p5.ok && p5.nmoving == 8 && p5.s[5] == 0.5 && p5.n + 1 == lib.n, "MovingMesh::PINNED: no state and no row for that boundary, the others move" );
    check( p5.ok && std::fabs( p5.outv - nodal ) < 2.*p5.err + 1e-12, "an output evaluated at a pinned boundary is taken: the value there, within the nodal error", std::fabs( p5.outv - nodal ) );
    check( !p0.ok && p0.why.find( "refused" ) == 0 && p0.why.find( "PINNED" ) != std::string::npos, "... and refused by name at a boundary that moves" );
    // setting up twice; reset; refusals
    Lib T2 = L;  T2.twice = true;  LibRes const t2 = libmesh( T2 );   Lib R0 = L;  R0.reset = true;  LibRes const r0 = libmesh( R0 );   Res const rf = fixed( 1e-2, 0.5, L.b, 8, 1e-10, false, 0, 0 );
    double d0 = 9.;  if( r0.ok && rf.ok && r0.u.size() == rf.u.size() ){ d0 = 0.;  for( size_t k = 0; k < r0.u.size(); ++k ) d0 = std::max( d0, std::fabs( r0.u[k] - rf.u[k] ) ); }
    std::printf( "    set up twice: difference to once %.1e, %zu unknowns (once %zu), the boundaries are the same variables: %s;   reset_moving_mesh: difference to the fixed mesh %.1e\n",
                 diff( lib, t2 ), t2.n, lib.n, t2.same_vars? "yes": "no", d0 );
    check( diff( lib, t2 ) == 0. && t2.n == lib.n && t2.same_vars, "a second setup() takes out what the first wrote and writes it again: the same system, the same variables for the boundaries" );
    check( d0 < 1e-7, "reset_moving_mesh(): the fixed mesh", d0 );
    std::printf( "    refused by setup(), the reason on the error stream:\n" );
    struct Case { int what;  char const* word;  char const* txt; };
    for( Case const& c : { Case{ 1, "names no state", "no monitor given and no state named for the built-in one" }, Case{ 2, "not an interior element boundary", "a pinned boundary that is not an interior one" },
                           Case{ 3, "a map of its own", "a direction that has a map of its own (set_coordinate_map) as well" } } ){
      Lib X = L;  X.what = c.what;  LibRes const r = libmesh( X );
      std::printf( "      %s\n", r.ok? "NOT refused": r.why.substr( 0, 170 ).c_str() );
      check( !r.ok && r.why.find( "refused" ) == 0 && r.why.find( c.word ) != std::string::npos, std::string( "refused by name: " ) + c.txt ); }
    galerkin = false; }

  std::printf( "\n(I) the mesh at rest at the start (MovingMesh::INITIAL = EQUIDISTRIBUTED): each moving boundary starts where its mesh equation has\n"
               "    the rate zero for the initial state, instead of at the declared boundary (eps = 1e-2, 10 x 8, CLOSURE_GALERKIN, tau = 2, sig = 1)\n" );
  { galerkin = true;
    std::vector<double> b( 11 );  for( size_t k = 0; k <= 10; ++k ) b[k] = k/10.;
    // the speed of the boundaries over the first 1e-3: at rest, the front's own; from the declared mesh, the relaxation's (about N^2 W / TAU)
    auto speed = []( LibRes const& r ){ double v = 9.;  if( r.ok && r.s.size() == r.s0.size() ){ v = 0.;  for( size_t k = 0; k < r.s.size(); ++k ) v = std::max( v, std::fabs( r.s[k] - r.s0[k] ) ); }  return v/1e-3; };
    Lib D;  D.b = b;  D.tf = 1e-3;  Lib E = D;  E.equi = true;
    LibRes const d1 = libmesh( D ), e1 = libmesh( E );
    double sh = 0.;  if( e1.ok ) for( size_t k = 0; k <= 10; ++k ) sh = std::max( sh, std::fabs( e1.s0[k] - b[k] ) );
    std::printf( "    the boundaries at t = 0:" );  for( double v : e1.s0 ) std::printf( " %.4f", v );
    std::printf( "%s\n    their largest speed over [0, 1e-3]: from the declared mesh %.2e, from the mesh at rest %.2e;  moved from the declared mesh by up to %.3f\n",
                 e1.ok? "": ( "  " + e1.why.substr( 0, 150 ) ).c_str(), speed( d1 ), speed( e1 ), sh );
    check( e1.ok && e1.s0.size() == 11 && sh > 0.05, "set up and solved (an initial row of each moving boundary reads three of them: the attribution of the initial rows is a matching)" );
    check( e1.ok && speed( e1 ) < 0.1 && speed( d1 ) > 1., "at rest at the start: the boundaries move at the front's speed (below 0.1), not at the relaxation's (above 1)", speed( e1 ) );
    Lib D5 = D;  D5.tf = 0.5;  Lib E5 = E;  E5.tf = 0.5;  LibRes const d5 = libmesh( D5 ), e5 = libmesh( E5 );
    double w = 0.;  std::printf( "    to t = 0.5: %zu integration steps from the mesh at rest, %zu from the declared one;  the six end times 0.25 .. 0.5:", e5.steps, d5.steps );
    for( double tf : { 0.25, 0.3, 0.35, 0.4, 0.45, 0.5 } ){ Lib Q = E;  Q.tf = tf;  LibRes const r = libmesh( Q );  w = std::max( w, r.ok? r.err: 1. );  std::printf( " %.1e", r.ok? r.err: 1. ); }
    std::printf( "\n" );
    check( e5.ok && d5.ok && e5.steps < d5.steps, "fewer integration steps: no start-up transient" );
    check( w < 2.5e-6, "the errors of (H) over the six end times, within 2.5e-6", w );
    Lib P = E;  P.pin = { 5 };  LibRes const p1 = libmesh( P );
    std::printf( "    the boundary at x = 0.5 pinned: it starts at %.15g, the others at rest in their zone (largest speed %.2e)\n", p1.s0.size() > 5? p1.s0[5]: -1., speed( p1 ) );
    check( p1.ok && p1.s0[5] == 0.5 && speed( p1 ) < 0.1, "with a pinned boundary: it starts where it is declared, the others at rest in their zone" );
    galerkin = false; }

  if( repro ){
    std::printf( "\n(R1) eps = 1e-2 on 10 x 8: what the error depends on (not gated)\n" );
    { Par P;  P.eps = 1e-2;  P.mesh = 2;
      Par P1 = P;  P1.tau = 1.;   ladder( "tau = 1:", P1 );
      Par P2 = P;  P2.sig = 1.5;  ladder( "sig = 1.5:", P2 );
      Par P4 = P;  P4.damp = 200.;  ladder( "P7 damped at rate 200:", P4 );
      Par P3 = P;  P3.hw = false;  P3.tau = 1.;  ladder( "tau = 1, rows not weighted by the width:", P3 );
      P3.nst = 20;  Res const A = run( P3 );  line( "... to t = 0.5:", A );
      if( A.ok ){
        for( double dt : { 0.01, 0.05 } ){ Par B = P3;  B.nst = 1;  B.mesh = 0;  B.b0 = A.s;  B.t1 = P3.tf - dt;  char c[96]; std::snprintf( c, sizeof c, "its final mesh FROZEN, from the exact u at 0.5 - %g:", dt );  line( c, run( B ) ); }
        Par C = P3;  C.nst = 1;  C.mesh = 3;  C.fitT = A.histT;  C.fitB = A.histS;  line( "its breakpoint history REPLAYED, no feedback:", run( C ) ); } }
    std::printf( "\n(R2) the growing mode, further (not gated)\n" );
    { Par P;  P.eps = 5e-3;  P.nel = 16;  P.mesh = 2;  P.tau = 1.;  ladder( "eps = 5e-3, 16 moving elements, undamped:", P );
      Par F = P;  F.nel = 40;  ladder( "eps = 5e-3, 40 fixed elements:", F, true );
      spec::on = true;
      for( double tf : { 0.25, 0.5 } ){ Par Q1 = P;  Q1.tf = tf;  Q1.hw = false;  Res const R = run( Q1 );
        std::printf( "    eps = 5e-3, t = %g, rows NOT weighted by the width: growth rate %+.2f (error %.1e)\n", tf, spec::lam.empty()? 0.: spec::lam[0], R.err ); }
      for( int ty : { 0, 3 } ){ fixed_nodes = ty? FFDom::CGL: FFDom::LGL;  Res const R = fixed( 1e-2, 0.25, {}, 8, 1e-8, false, 20 );
        std::printf( "    eps = 1e-2, t = 0.25, 20 fixed uniform elements, %s nodes: growth rate %+.2f (error %.1e)\n", ty? "CGL": "LGL", spec::lam.empty()? 0.: spec::lam[0], R.err ); }
      fixed_nodes = FFDom::LGL;
      { Res const R = fixed( 5e-2, 0.25, {}, 8, 1e-8, false, 10 );  std::printf( "    eps = 5e-2, t = 0.25, 10 fixed uniform elements: growth rate %+.2f (error %.1e)\n", spec::lam.empty()? 0.: spec::lam[0], R.err ); }
      spec::on = false;
      Par P2;  P2.eps = 2e-3;  P2.mesh = 2;  P2.tau = 1.;  P2.damp = 200.;  P2.nel = 16;  ladder( "eps = 2e-3, 16 moving elements, P7 damped:", P2 );
      P2.nel = 24;  ladder( "eps = 2e-3, 24 moving elements, P7 damped:", P2 ); }
    std::printf( "\n(R3) the unsmoothed arc-length equidistribution on 10 x 8, eps = 1e-2 (not gated)\n" );
    { Par P;  P.eps = 1e-2;  P.mesh = 3;  line( "the EXACT solution's equidistribution:", run( P ) );
      Par P2;  P2.eps = 1e-2;  P2.mesh = 2;  P2.sig = 0.;  line( "the mesh equations with sig = 0:", run( P2 ) ); }
    std::printf( "\n(R4) the fixed mesh at eps = 1e-2, t = 0.5: where the elements sit (not gated)\n" );
    for( double g : { 0., 0.01, 0.02, -0.02 } ){ char c[96]; std::snprintf( c, sizeof c, "10 x 8, s_k = xi_k + %g sin( 2 pi xi_k ):", g );  line( c, fixed( 1e-2, 0.5, skewed( 10, g ), 8, 1e-8 ) ); }
    for( size_t n : { 9, 11 } ){ char c[96]; std::snprintf( c, sizeof c, "%zu x 8, uniform:", n );  line( c, fixed( 1e-2, 0.5, skewed( n, 0. ), 8, 1e-8 ) ); }
  }
  std::printf( "\n  DAESLV_molburger_elem: %d passed, %d failed -- %s\n", npass, nfail, nfail? "FAILURES": "ALL PASS" );
  return nfail? 1: 0;
}

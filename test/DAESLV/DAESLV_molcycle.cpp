////////////////////////////////////////////////////////////////////////
// DAESLV_molcycle -- a four-step pressure-vacuum swing adsorption cycle by the method of lines: the model of
// A. Glover, M. M. Papathanasiou, R. Pini, Computers and Chemical Engineering 216 (2027) 109904 (its Tables 1, 2):
// axially dispersed plug flow, non-isothermal, non-isobaric, Darcy's law, linear driving force, extended dual-site
// Langmuir isotherm; CO2 / N2 on zeolite 13X.  Steps: adsorption at PH, co-current blowdown to PI, reverse
// evacuation to PL, pressurisation with the feed.
//
// Each end of the column is a valve: at_0 * ( P - P_set ) + ( 1 - at_0 ) * ( v - feed * v_feed ) = 0 at z = 0 and
// ( 1 - at_0 ) * ( P - P_set ) - at_0 * v = 0 at z = L, with
//   at_0     1: the pressure is set at z = 0; 0: at z = L (the other end has the velocity)
//   feed     1: the feed is connected at z = 0
//   P_set    the pressure set, which goes to that of the step at the rate lam
// States: P [bar], y (CO2 mole fraction), T, Tw [K], q1 (CO2), q2 (N2) [mol/kg], and the velocity v [m/s].
//
// Two declarations of the same cycle:
//   STEP    one step in the normalised time s = t / t_step, solved four times per cycle: t_step, at_0, feed and the
//           pressures P_from, P_to of P_set = P_to + ( P_from - P_to ) exp( -lam t ) are its inputs
//   CYCLE   the whole cycle in one model, s in [0, 4], step k over [k, k+1]: at_0, feed, the duration and the target of
//           P_set are smooth functions of s, which go from a step to the next over the first 6 w of the next (a valve
//           takes that long to turn), and P_set is a state, d P_set / dt = lam ( P_target - P_set )
//   STAGES  as CYCLE, but the step in progress is given by four inputs piecewise constant over s: at_0, feed jump
// Nothing is clipped: what is positive only is the smooth positive part 0.5 ( x + sqrt( x^2 + width^2 ) ).
//
// Usage: DAESLV_molcycle [section ...]     (no argument: the gated sections, cycle and stages)
//   cycle     (A) STEP: three cycles of the paper's Fig. 5 design, each from the state the one before ended in
//   stages    (B) STAGES: one cycle, across its stage boundaries; its indicators against the four solves'
//   smooth    (C) CYCLE: one cycle, at the paper's axial dispersion and at ten times it
//   inflow    (D) the width of the positive part of the velocity at z = 0, the velocity a state or written in the rows
//   mesh      (E) a moving mesh on the step model: which declarations set up
//   setup     (F) the time of setup() against the mesh
//   probe     one model given by the environment (see section_probe)
//
// Section (A) writes its third cycle, for plotting:
//   molcycle_profiles.dat   z  P  y  T  Tw  q1  q2     at the nodes, at the end of each step: one block per step
//                                                      (index 0 adsorption, 1 blowdown, 2 evacuation, 3 pressurisation)
//   molcycle_history.dat    t  P(0) P(L)  y(0) y(L)  T(0) T(L)  v(0) v(L)     t [s] from the start of the cycle, 50
//                                                      records per step, a blank line between steps
//   gnuplot> plot for [i=0:3] 'molcycle_profiles.dat' index i using 1:3 with linespoints title columnheader(1)
//   gnuplot> plot 'molcycle_history.dat' using 1:2 with lines title 'P(0)', '' using 1:3 with lines title 'P(L)'
////////////////////////////////////////////////////////////////////////

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <array>
#include <map>
#include <memory>
#include <string>
#include "daeslv_idas.hpp"
using namespace mc;

// Table 2 of the paper (SI units, pressures in bar)
static double const L = 1., r_in = 0.145, r_out = 0.162, rho_b = 712., eps = 0.37, r_p = 1e-3;
static double const D_m = 1.5e-7, K_z = 0.09, K_w = 16., Cp_g = 30.7, Cp_a = 30.7, Cp_s = 1070., Cp_w = 502., rho_w = 7800.;
static double const mu = 1.72e-5, h_in = 8.6, h_out = 2.5, lam = 0.5, eta_comp = 0.72, k_ldf = 26.25;
static double const qb[2] = { 3.257, 3.257 }, qd[2] = { 3.24, 3.24 };                 // CO2, N2
static double const b0[2] = { 2.09e-7, 7.96e-7 }, d0[2] = { 1.06e-7, 6.94e-7 };
static double const Ub[2] = { 42.67e3, 18.86e3 }, Ud[2] = { 32.21e3, 17.76e3 };
// not in Table 2: assumed
static double const R = 8.314, T_a = 298.15, P_atm = 1.01325, gam = 1.4, M_CO2 = 44.01;
static double const PI_ = 3.14159265358979323846, A_cs = PI_*r_in*r_in;
static double const K_darcy = 4.*r_p*r_p*eps*eps/( 150.*mu*( 1. - eps )*( 1. - eps ) )*1e5;   // v = -K_darcy dP/dz, P in bar

static int n_pass = 0, n_fail = 0;
static void check( char const* what, bool ok ){ std::printf( "  %-86s %s\n", what, ok? "PASS": "FAIL" ); ( ok? n_pass: n_fail )++; }
static double now(){ return std::chrono::duration<double>( std::chrono::steady_clock::now().time_since_epoch() ).count(); }

// Extended dual-site Langmuir: loadings q [mol/kg] at P [bar], T [K], y = y_CO2, and the isosteric heats -dH [J/mol]
// at constant loadings (Clausius-Clapeyron): with q_i = c_i g_i( c, T ), ( I + A ) u = -h, u_k = dln c_k / dT, and
// -dH_i = R T^2 u_i + R T.  A mole fraction is not negative: the isotherm has a pole at y = -1.5e-4 (CO2, 8 bar, 280 K).
template <typename U>
static void isotherm( U const& P, U const& T, U const& y, U q[2], U dH[2] )
{
  auto pos = []( U const& x ){ return 0.5*( x + sqrt( x*x + 1e-8 ) ); };
  U c[2] = { pos( y )*P*1e5/( R*T ), pos( 1. - y )*P*1e5/( R*T ) }, b[2], d[2], bT[2], dT[2], g[2], h[2], A[2][2];
  for( int i : { 0, 1 } ){ b[i] = b0[i]*exp( Ub[i]/( R*T ) );  d[i] = d0[i]*exp( Ud[i]/( R*T ) );
                           bT[i] = -Ub[i]/( R*T*T );  dT[i] = -Ud[i]/( R*T*T ); }
  U Db = 1. + b[0]*c[0] + b[1]*c[1], Dd = 1. + d[0]*c[0] + d[1]*c[1];
  U Sb = b[0]*bT[0]*c[0] + b[1]*bT[1]*c[1], Sd = d[0]*dT[0]*c[0] + d[1]*dT[1]*c[1];
  for( int i : { 0, 1 } ){
    q[i] = qb[i]*b[i]*c[i]/Db + qd[i]*d[i]*c[i]/Dd;
    g[i] = qb[i]*b[i]/Db + qd[i]*d[i]/Dd;
    h[i] = ( qb[i]*b[i]*( bT[i]/Db - Sb/( Db*Db ) ) + qd[i]*d[i]*( dT[i]/Dd - Sd/( Dd*Dd ) ) )/g[i];
    for( int k : { 0, 1 } ) A[i][k] = -c[k]*( qb[i]*b[i]*b[k]/( Db*Db ) + qd[i]*d[i]*d[k]/( Dd*Dd ) )/g[i]; }
  U det = ( 1. + A[0][0] )*( 1. + A[1][1] ) - A[0][1]*A[1][0];
  U u[2] = { ( -h[0]*( 1. + A[1][1] ) + h[1]*A[0][1] )/det, ( -h[1]*( 1. + A[0][0] ) + h[0]*A[1][0] )/det };
  for( int i : { 0, 1 } ) dH[i] = R*T*T*u[i] + R*T;
}

struct Design { double PH = 8., PI = 1.5, PL = 0.05, v_feed = 0.8, t_ads = 50., t_bd = 100., t_evac = 100., t_pres = 20.,
                 y_feed = 0.15, T_feed = 298.15; };
struct Step { double t_step, P_from, P_to, at_0, feed; };
static std::vector<std::pair<std::string,Step>> steps_of( Design const& d )
{ return { { "ads",  { d.t_ads,  d.PH, d.PH, 0., 1. } }, { "bd",   { d.t_bd,   d.PH, d.PI, 0., 0. } },
           { "evac", { d.t_evac, d.PI, d.PL, 1., 0. } }, { "pres", { d.t_pres, d.PL, d.PH, 1., 1. } } }; }

// What a section varies
enum { STEP = 0, CYCLE, STAGES };
struct Opt {
  int    kind = STEP;
  size_t NE = 10, NN = 4;
  bool   galerkin = true;      // INTERFACE.CLOSURE
  bool   vstate   = true;      // the velocity a state defined by Darcy's row; false: -K_darcy dP/dz written in the rows
  double wv       = 1e-3;      // width [m/s] of the positive part of the velocity of what enters at z = 0; 0: max( v, 0 )
  bool   flag     = false;     // what enters at z = 0 is the feed only where the feed is connected: feed * positive part
  double w        = 0.01;      // CYCLE: width of a transition, in s
  bool   moving   = false;     // set_moving_mesh on z, monitor sqrt( 1 + ( alpha dy/dz )^2 )
  double TAU = 0.02, alpha = 30.;
  int    verbose  = 0;         // DISPLAY_LEVEL
  double DLx      = 1.;        // (diagnostic) the axial dispersion multiplied
  bool   works    = true;      // (diagnostic) false: the outputs that read the velocity are zero
};

typedef std::vector<std::vector<double>> State;   // the six fields at the nodes; CYCLE: and P_set

struct Column {
  FFGraph G;  DAESLV_IDAS S;
  FFVar s, z, v, Ps, Ps0;  std::vector<FFVar> X, X0, ind;  std::map<std::string,FFVar> p;
  Opt o;  size_t N = 0, nF = 0;  bool ok = false;  double t_setup = 0.;
  std::vector<double> zn;
  Column( Opt const& opt ) : S( &G ), o( opt ) { declare(); }

  void declare()
  {
    FFPartial OpP;  FFIntegral OpI;
    s = G.add_var( "s" );  z = G.add_var( "z" );
    for( char const* n : { "P", "y", "T", "Tw", "q1", "q2" } ){ X.push_back( G.add_var( n ) );  X0.push_back( G.add_var( std::string( n ) + "_0" ) ); }
    FFVar const &P = X[0], &y = X[1], &T = X[2], &Tw = X[3], &q1 = X[4], &q2 = X[5];
    bool const step = o.kind == STEP;
    double const send = step? 1.: 4.;
    S.add_domain( s, FFDom( 0., send, step? 1: 4, FFDom::LGR, 2 ) );
    S.add_domain( z, FFDom( 0., L, o.NE, FFDom::LGL, o.NN ) );
    S.set_evolution_domain( s );
    double const ref[6] = { 1., 0.15, 298.15, 298.15, 3., 0.1 };
    for( size_t k = 0; k < 6; ++k ){ S.add_state( X[k], { s, z } );  S.update_ref( X[k], ref[k] );
                                     S.add_input( X0[k], { z } );    S.update_ref( X0[k], ref[k] ); }
    auto par = [&]( char const* n, double r ){ FFVar a = G.add_var( n );  S.add_input( a );  S.update_ref( a, r );  p[n] = a;  return a; };
    auto pos = []( FFVar const& x, double w ){ return w > 0.? 0.5*( x + sqrt( x*x + w*w ) ): max( x, 0. ); };
    FFVar PH = par( "PH", 8. ), v_feed = par( "v_feed", 0.8 ), y_feed = par( "y_feed", 0.15 ), T_feed = par( "T_feed", 298.15 );

    // the step in progress: its duration, where the pressure is set and what it goes to, whether the feed is connected
    FFVar dur, at_0, feed, P_set, bd = 1., evac = 1.;
    if( step ){
      dur = par( "t_step", 50. );  at_0 = par( "at_0", 0. );  feed = par( "feed", 1. );
      FFVar P_from = par( "P_from", 8. ), P_to = par( "P_to", 8. );
      P_set = P_to + ( P_from - P_to )*exp( -lam*dur*s ); }
    else{
      FFVar PI = par( "PI", 1.5 ), PL = par( "PL", 0.05 ), ads, pres;
      FFVar t_ads = par( "t_ads", 50. ), t_bd = par( "t_bd", 100. ), t_evac = par( "t_evac", 100. ), t_pres = par( "t_pres", 20. );
      if( o.kind == CYCLE ){
        auto on = [&]( double k ){ return 0.5*( 1. + tanh( ( s - k - 3.*o.w )/o.w ) ); };   // 0 before step k, 1 after
        ads = on( 0. ) - on( 1. );  bd = on( 1. ) - on( 2. );  evac = on( 2. ) - on( 3. );  pres = 1. - on( 0. ) + on( 3. ); }
      else{
        for( char const* n : { "ads", "bd", "evac", "pres" } ){
          ind.push_back( G.add_var( n ) );  S.add_input( ind.back(), { s }, FFDom::LGR, 1 );  S.update_ref( ind.back(), 1. ); }
        ads = ind[0];  bd = ind[1];  evac = ind[2];  pres = ind[3]; }
      dur = ads*t_ads + bd*t_bd + evac*t_evac + pres*t_pres;  at_0 = evac + pres;  feed = ads + pres;
      FFVar P_to = ( ads + pres )*PH + bd*PI + evac*PL;
      if( o.kind == CYCLE ){
        Ps = G.add_var( "P_set" );  Ps0 = G.add_var( "P_set_0" );
        S.add_state( Ps, { s } );  S.update_ref( Ps, 1. );  S.add_input( Ps0 );  S.update_ref( Ps0, 8. );
        S.add_equation( OpP( Ps, s ) - dur*lam*( P_to - Ps ), { s }, { FFDom::ALL - FFDom::LB } );
        S.add_equation( Ps - Ps0, { s }, { FFDom::LB }, FFModel::EqnRole::INITIAL );
        P_set = Ps; }
      else{
        FFVar P_from = ( ads + bd )*PH + evac*PI + pres*PL;
        P_set = P_to + ( P_from - P_to )*exp( -lam*dur*( s - bd - 2.*evac - 3.*pres ) ); } }

    FFVar D_L = o.DLx*( 0.7*D_m + v_feed*r_p );
    if( o.vstate ){ v = G.add_var( "v" );  S.add_state( v, { s, z } );  S.update_ref( v, 0.1 ); }
    else v = -K_darcy*OpP( P, z );
    FFVar v_in = o.flag? feed*pos( v, o.wv ): pos( v, o.wv );                 // what enters at z = 0 is the feed
    FFVar qs[2], dH[2];  isotherm<FFVar>( P, T, y, qs, dH );
    FFVar r1 = k_ldf*( qs[0] - q1 ), r2 = k_ldf*( qs[1] - q2 );
    FFVar C = P*1e5/( R*T ), C_feed = PH*1e5/( R*T_feed );
    FFVar C_eff = eps*Cp_g*C + rho_b*( Cp_s + Cp_a*( q1 + q2 ) );
    double const A_w = r_out*r_out - r_in*r_in;

    int const ALL = FFDom::ALL, LB = FFDom::LB, UB = FFDom::UB, SI = ALL - LB, ZI = ALL - LB - UB;
    auto eq = [&]( FFVar const& e, int zmask, FFModel::EqnRole role = FFModel::EqnRole::INTERIOR ){ S.add_equation( e, { s, z }, { SI, zmask }, role ); };
    auto const BC = FFModel::EqnRole::BOUNDARY;
    // Table 1 of the paper, d/dt = ( 1 / t_step ) d/ds: Darcy's law, the overall, CO2, solid, bed and wall energy balances
    if( o.vstate ) eq( v + K_darcy*OpP( P, z ), ALL );
    eq( OpP( P, s ) - P/T*OpP( T, s ) + dur*( T*OpP( P*v/T, z ) + R*T*rho_b/( eps*1e5 )*( r1 + r2 ) ), ZI );
    eq( OpP( y, s ) - dur*( D_L*T/P*OpP( P/T*OpP( y, z ), z ) - v*OpP( y, z ) + R*T*rho_b/( eps*P*1e5 )*( y*( r1 + r2 ) - r1 ) ), ZI );
    eq( OpP( q1, s ) - dur*r1, ALL );
    eq( OpP( q2, s ) - dur*r2, ALL );
    eq( C_eff*OpP( T, s ) - dur*( K_z*OpP( T, { { z, 2 } } ) - eps*Cp_g*C*v*OpP( T, z ) + rho_b*( dH[0]*r1 + dH[1]*r2 ) - 2.*h_in/r_in*( T - Tw ) ), ZI );
    eq( rho_w*Cp_w*OpP( Tw, s ) - dur*( K_w*OpP( Tw, { { z, 2 } } ) + 2.*r_in*h_in/A_w*( T - Tw ) - 2.*r_out*h_out/A_w*( Tw - T_a ) ), ZI );
    for( size_t k = 0; k < 6; ++k ) S.add_equation( X[k] - X0[k], { s, z }, { LB, ALL }, FFModel::EqnRole::INITIAL );
    // the two valves; Danckwerts conditions for what enters at z = 0
    eq( at_0*( P - P_set ) + ( 1. - at_0 )*( v - feed*v_feed ), LB, BC );
    eq( ( 1. - at_0 )*( P - P_set ) - at_0*v,                   UB, BC );
    eq( D_L*OpP( y, z ) - v_in*( y - y_feed ),                   LB, BC );
    eq( K_z*OpP( T, z ) - eps*Cp_g*C_feed*v_in*( T - T_feed ),   LB, BC );
    eq( OpP( y, z ), UB, BC );  eq( OpP( T, z ), UB, BC );
    eq( Tw - T_a, LB, BC );     eq( Tw - T_a, UB, BC );

    // Outputs: CO2 and N2 in the column [mol] at the end (CYCLE: of the blowdown, then of the evacuation); the gas fed
    // [mol]; the isentropic work [J] of the feed compressor, and of the vacuum pump on what leaves at z = L in the
    // blowdown and at z = 0 in the evacuation; then the state at the end, at the nodes
    double const e = ( gam - 1. )/gam;
    auto work = [&]( FFVar const& vel, FFVar const& ratio ){ return dur*gam/e*eps*A_cs*vel*P*1e5*pos( pow( ratio, e ) - 1., 1e-3 ); };
    for( double se : ( step? std::vector<double>{ 1. }: std::vector<double>{ 2., 3. } ) ){
      S.add_output( OpI( A_cs*( eps*C*y + rho_b*q1 ), z ), { s }, { se } );
      S.add_output( OpI( A_cs*( eps*C*( 1. - y ) + rho_b*q2 ), z ), { s }, { se } ); }
    if( o.works ){
    S.add_output( OpI( dur*eps*A_cs*v_in*P*1e5/( R*T_feed ), s ), { z }, { 0. } );
    S.add_output( OpI( work( v_in, P/P_atm ), s ),      { z }, { 0. } );
    S.add_output( OpI( bd*work( v, P_atm/P ), s ),      { z }, { L } );
    S.add_output( OpI( evac*work( -v, P_atm/P ), s ),   { z }, { 0. } ); }
    else for( int i = 0; i < 4; ++i ) S.add_output( OpI( P, s ), { z }, { 0. } );
    nF = step? 6: 8;
    if( !o.moving ){
      for( auto const& x : X ) S.add_output( x, { z }, std::vector<int>{ ALL }, { s }, { send } );
      if( o.kind == CYCLE ) S.add_output( Ps, { s }, { send } ); }

    if( o.moving ){ FFModel::MovingMesh mm;  mm.TAU = o.TAU;  mm.SIGMA = 1.;  S.set_moving_mesh( z, sqrt( 1. + sqr( o.alpha*OpP( y, z ) ) ), mm ); }
    S.options.INTERFACE.IMPOSITION = OCFEMOL::Options::IC_STRONG;
    S.options.INTERFACE.CLOSURE    = o.galerkin? OCFEMOL::Options::CLOSURE_GALERKIN: OCFEMOL::Options::CLOSURE_COLLOCATION;
    S.options.SOLVE.RTOL = 1e-6;  S.options.SOLVE.ATOL = 1e-8;  S.options.SOLVE.NMAX = 5000;
    S.options.DISPLAY_LEVEL = o.verbose;  S.options.SOLVE.VERBOSE = 0;
    double const t0 = now();  ok = S.setup();  t_setup = now() - t0;
    if( !ok ) return;
    for( auto const& c : S.input_coordinates( X0[0] ) ) zn.push_back( c.at( z ) );
    N = zn.size();
  }

  // a bed saturated with the feed at PH
  State saturated( Design const& d ) const
  { double q[2], dH[2];  isotherm<double>( d.PH, d.T_feed, d.y_feed, q, dH );
    double const v0[6] = { d.PH, d.y_feed, d.T_feed, T_a, q[0], q[1] };
    State x( 6 );  for( size_t k = 0; k < 6; ++k ) x[k].assign( N, v0[k] );
    if( o.kind == CYCLE ) x.push_back( { d.PH } );
    return x; }

  DAESLV_IDAS::STATUS solve( std::vector<FFModel::InputVal>& in, Design const& d, State& x, std::vector<double>& f )
  {
    for( auto const& [n, val] : std::map<std::string,double>{ { "PH", d.PH }, { "v_feed", d.v_feed }, { "y_feed", d.y_feed }, { "T_feed", d.T_feed } } )
      in.push_back( { p[n], { val } } );
    for( size_t k = 0; k < 6; ++k ) in.push_back( { X0[k], x[k] } );
    auto const status = S.solve( in );
    if( status != DAESLV_IDAS::NORMAL ) return status;
    auto const& F = S.val_function();
    f.assign( F.begin(), F.begin() + nF );
    if( o.moving ) return status;
    for( size_t k = 0; k < 6; ++k ) x[k].assign( F.begin() + nF + k*N, F.begin() + nF + ( k + 1 )*N );
    if( o.kind == CYCLE ) x[6] = { F[nF + 6*N] };
    return status;
  }

  // STEP: one step from the state x, which becomes the state at its end; f: CO2, N2 at the end, feed, the three works
  DAESLV_IDAS::STATUS step( Step const& st, Design const& d, State& x, std::vector<double>& f )
  { std::vector<FFModel::InputVal> in = { { p["t_step"], { st.t_step } }, { p["P_from"], { st.P_from } }, { p["P_to"], { st.P_to } },
                                          { p["at_0"], { st.at_0 } }, { p["feed"], { st.feed } } };
    return solve( in, d, x, f ); }

  // CYCLE, STAGES: one cycle; f: CO2, N2 at the end of the blowdown, of the evacuation, feed, the three works
  DAESLV_IDAS::STATUS cycle( Design const& d, State& x, std::vector<double>& f )
  { std::vector<FFModel::InputVal> in = { { p["PI"], { d.PI } }, { p["PL"], { d.PL } }, { p["t_ads"], { d.t_ads } }, { p["t_bd"], { d.t_bd } },
                                          { p["t_evac"], { d.t_evac } }, { p["t_pres"], { d.t_pres } } };
    if( o.kind == CYCLE ) in.push_back( { Ps0, x[6] } );
    else for( size_t k = 0; k < 4; ++k ){ std::vector<double> on( 4, 0. );  on[k] = 1.;  in.push_back( { ind[k], on } ); }
    return solve( in, d, x, f ); }
};

struct KPI { double purity, recovery, productivity, energy; };
static double eta_vac( double P_end ){ double const r = 19.55*P_end/P_atm;  return 0.8*r/( 1. + r ); }
// from: CO2, N2 at the end of the blowdown, of the evacuation; feed; work of the compressor, of the pump in the blowdown, in the evacuation
static KPI indicators( std::vector<double> const& f, Design const& d )
{
  double const n_co2 = f[0] - f[2], n_n2 = f[1] - f[3];
  double const E = f[5]/eta_comp + f[6]/eta_vac( d.PI ) + f[7]/eta_vac( d.PL );
  return { n_co2/( n_co2 + n_n2 ), n_co2/( d.y_feed*f[4] ), n_co2/( ( d.t_ads + d.t_bd + d.t_evac + d.t_pres )*A_cs*L ),
           E/3.6e6/( n_co2*M_CO2*1e-6 ) };
}

// The files of a cycle by STEP, for plotting: the profiles at the end of each step, and the two ends of the column
// against the time (the records of the step, read from the integrator's steps: the integration is that of no record)
struct Plot { FILE *prof = nullptr, *hist = nullptr;  double t = 0.; };
static void write_step( Column const& C, std::string const& name, double const t_step, State const& x, Plot& out )
{
  std::fprintf( out.prof, "%s\n", name.c_str() );                       // the block's title (columnheader)
  for( size_t j = 0; j < C.N; ++j ){
    std::fprintf( out.prof, "%.6f", C.zn[j] );
    for( size_t k = 0; k < 6; ++k ) std::fprintf( out.prof, " %.8e", x[k][j] );
    std::fprintf( out.prof, "\n" ); }
  std::fprintf( out.prof, "\n\n" );
  // the unknowns of P, y, T, v at z = 0 and at z = L
  auto const* M = C.S.semidiscrete_model();  std::vector<size_t> col;
  for( FFVar const& fld : { C.X[0], C.X[1], C.X[2], C.v } ){
    auto const& cols = M->field_columns( fld );  auto const& nod = M->field_nodes( fld );
    size_t lo = 0, up = 0;  double zlo = L, zup = 0.;
    for( size_t i = 0; i < cols.size(); ++i ) for( auto const& [dv, zi] : nod[i] ) if( dv.id() == C.z.id() ){
      if( zi <= zlo ){ zlo = zi;  lo = cols[i]; }
      if( zi >= zup ){ zup = zi;  up = cols[i]; } }
    col.push_back( lo );  col.push_back( up ); }
  for( auto const& r : C.S.results_solve ){
    std::fprintf( out.hist, "%.6f", out.t + r.t*t_step );
    for( size_t c : col ) std::fprintf( out.hist, " %.8e", r.x[c] );
    std::fprintf( out.hist, "\n" ); }
  std::fprintf( out.hist, "\n" );
  out.t += t_step;
}

// n cycles from a bed saturated with the feed; returns the cycles completed.  out: the last cycle is written (STEP)
static size_t cycles( Column& C, Design const& d, size_t n, KPI& k, double& change, bool verbose = true, Plot* out = nullptr )
{
  auto x = C.saturated( d );
  for( size_t c = 0; c < n; ++c ){
    auto const x0 = x;  std::vector<double> f;  double const t0 = now();
    if( C.o.kind == STEP ){
      std::map<std::string,std::vector<double>> g;
      bool const write = out && c + 1 == n && C.o.vstate && !C.o.moving;
      if( write ){ C.S.options.OUTPUT.RESRECORD = 50;  C.S.options.OUTPUT.RECORDING = BASE_IDAS::Options::t_Output::INTERPOLATED; }
      for( auto const& [name, st] : steps_of( d ) ){
        if( C.step( st, d, x, g[name] ) != DAESLV_IDAS::NORMAL ){
          if( verbose ) std::printf( "    cycle %zu: the %s step failed -- %s\n", c + 1, name.c_str(), C.S.extract_error().c_str() );
          return c; }
        if( write ) write_step( C, name, st.t_step, x, *out ); }
      f = { g["bd"][0], g["bd"][1], g["evac"][0], g["evac"][1], g["ads"][2] + g["pres"][2], g["ads"][3] + g["pres"][3], g["bd"][4], g["evac"][5] }; }
    else if( C.cycle( d, x, f ) != DAESLV_IDAS::NORMAL ){
      if( verbose ) std::printf( "    cycle %zu failed -- %s\n", c + 1, C.S.extract_error().c_str() );
      return c; }
    k = indicators( f, d );  change = 0.;
    for( size_t i = 0; i < 6; ++i ) for( size_t j = 0; j < C.N; ++j ) change = std::max( change, std::fabs( x[i][j] - x0[i][j] )/std::fabs( x0[i][j] ) );
    if( verbose ) std::printf( "    cycle %2zu (%4.1f s, %5ld steps): purity %.4f  recovery %.4f  productivity %.4f mol/m3/s  energy %.1f kWh/t  change %.1e\n",
                               c + 1, now() - t0, (long)C.S.stats_solve.numSteps, k.purity, k.recovery, k.productivity, k.energy, change );
  }
  return n;
}

static bool built( Column const& C, char const* what )
{ std::printf( "    %s: set up%s in %.1f s", what, C.ok? "": " FAILED", C.t_setup );
  if( C.ok ) std::printf( ", %zu unknowns, %zu values per profile\n", (size_t)C.S.nx(), C.N );
  else       std::printf( " -- %s\n", C.S.extract_error().c_str() );
  return C.ok; }

static bool near( KPI const& a, KPI const& b, double rtol )
{ return std::fabs( a.purity/b.purity - 1. ) <= rtol && std::fabs( a.recovery/b.recovery - 1. ) <= rtol
      && std::fabs( a.productivity/b.productivity - 1. ) <= rtol && std::fabs( a.energy/b.energy - 1. ) <= rtol; }

// (A) STEP: three cycles from a bed saturated with the feed.  The indicators after the third are the reference.
static void section_cycle()
{
  std::printf( "\n(A) STEP, the cycle repeated: the paper's Fig. 5 design, 10 elements of 4 nodes, the Galerkin closure\n" );
  Opt o;  Column C( o );  KPI k{};  double change = 0.;
  if( !built( C, "STEP" ) ){ check( "(A) the step model sets up", false );  return; }
  Plot out;  out.prof = std::fopen( "molcycle_profiles.dat", "w" );  out.hist = std::fopen( "molcycle_history.dat", "w" );
  if( out.prof ) std::fprintf( out.prof, "# DAESLV_molcycle (A), cycle 3: the profiles at the end of each step, one block per step\n"
                                         "# z [m]  P [bar]  y_CO2 [-]  T [K]  Tw [K]  q_CO2 [mol/kg]  q_N2 [mol/kg]\n" );
  if( out.hist ) std::fprintf( out.hist, "# DAESLV_molcycle (A), cycle 3: the two ends of the column, t from the start of the cycle\n"
                                         "# t [s]  P(0) P(L) [bar]  y_CO2(0) y_CO2(L) [-]  T(0) T(L) [K]  v(0) v(L) [m/s]\n" );
  bool const done = cycles( C, Design{}, 3, k, change, true, out.prof && out.hist? &out: nullptr ) == 3;
  if( out.prof ) std::fclose( out.prof );
  if( out.hist ) std::fclose( out.hist );
  if( done && out.prof && out.hist ) std::printf( "    cycle 3 written to molcycle_profiles.dat and molcycle_history.dat\n" );
  check( "(A) three cycles complete", done );
  check( "(A) purity 0.9386, recovery 0.7985, productivity 2.4311 mol/m3/s, energy 818.4 kWh/t, to 1e-3", done && near( k, KPI{ 0.9386, 0.7985, 2.4311, 818.4 }, 1e-3 ) );
}

// (B) STAGES: the same cycle as ONE model whose step indicators jump at the stage boundaries.  The valve at z = 0
// shuts between the adsorption and the blowdown: the flux through it, an unknown of the consistent initialisation
// there with a row affine in it, falls from 3e6 to 4e3 -- and the one Newton step that is its solution left it off by
// the rounding of the value it had (1.2e-10 > FTOL), which the whole system's iteration could not remove under its
// line search ("restart_ic: KINSol returned -5 after 1 iteration(s), |F| = 1.4e-10") until 4 Dec 2026.
static void section_stages()
{
  std::printf( "\n(B) STAGES, the cycle in one model: the step in progress given by inputs piecewise constant over s\n" );
  KPI k0{}, k{};  double change = 0.;
  { Opt o;  Column C( o );
    if( !built( C, "STEP" ) || cycles( C, Design{}, 1, k0, change ) != 1 ){ check( "(B) the step model runs one cycle", false );  return; } }
  Opt o;  o.kind = STAGES;  Column C( o );
  if( !built( C, "STAGES" ) ){ check( "(B) the model of the cycle sets up", false );  return; }
  bool const done = cycles( C, Design{}, 1, k, change ) == 1;
  check( "(B) the cycle completes across its three stage boundaries", done );
  check( "(B) its indicators are those of the four solves, to 1e-3", done && near( k, k0, 1e-3 ) );
}

// (C) CYCLE: the same cycle as one model with SMOOTH transitions.  Not gated: at the paper's axial dispersion it stops
// when the flow at z = 0 reverses (the end of the evacuation): the feed enters at a few mm/s, its mole fraction at the
// inlet node goes from 1 to 0.15 at once, the polynomial of the first element overshoots (y > 1 at its second node),
// and velocity and overshoot feed each other (cell Peclet number 5).  With ten times the dispersion it runs.
static void section_smooth()
{
  std::printf( "\n(C) CYCLE, the cycle in one model with smooth transitions (not gated)\n" );
  for( double DLx : { 1., 10. } ){
    KPI k0{}, k{};  double change = 0.;
    { Opt o;  o.DLx = DLx;  Column C( o );  if( !C.ok || cycles( C, Design{}, 1, k0, change, false ) != 1 ) continue; }
    for( double w : { 0.01, 0.003 } ){
      Opt o;  o.kind = CYCLE;  o.w = w;  o.DLx = DLx;  Column C( o );
      char what[96];  std::snprintf( what, 96, "dispersion x %g, w = %g", DLx, w );
      if( !built( C, what ) ) continue;
      if( cycles( C, Design{}, 1, k, change ) == 1 )
        std::printf( "    against STEP: purity %+.1e  recovery %+.1e  productivity %+.1e  energy %+.1e (relative)\n",
                     k.purity/k0.purity - 1., k.recovery/k0.recovery - 1., k.productivity/k0.productivity - 1., k.energy/k0.energy - 1. ); } }
}

// (D) The positive part of the velocity at z = 0 (not gated).  With the velocity written in the rows, -K dP/dz, the
// integrator's first step after the valve shuts fails for a width of 1e-5 m/s: the pressures beside the inlet have
// rates of 1e4 bar per unit of s there, the predictor moves them, and the integrand of an output that reads the
// positive part -- an algebraic unknown of the semi-discrete system at every node, 7e6 times the positive part at
// z = 0 -- is off by the curvature (1 / 2 width) after the first Newton iteration and corrected by as much at the
// second, which the integrator reads as divergence, ten step sizes running.  With the velocity a state the predictor
// leaves it where its row holds it.
static void section_inflow()
{
  std::printf( "\n(D) the width of the positive part of the velocity at z = 0, collocated closure (not gated)\n" );
  for( bool vstate : { true, false } ) for( bool works : { true, false } ) for( double wv : { 1e-3, 1e-5 } ){
    Opt o;  o.galerkin = false;  o.vstate = vstate;  o.works = works;  o.wv = wv;  Column C( o );  KPI k{};  double change = 0.;
    char what[128];  std::snprintf( what, 128, "velocity %s, %s, width %g", vstate? "a state": "in the rows", works? "the outputs read it": "no output reads it", wv );
    if( !built( C, what ) ) continue;
    std::printf( "      %s\n", cycles( C, Design{}, 1, k, change, false ) == 1? "one cycle completes": ( "fails -- " + C.S.extract_error() ).c_str() ); }
}

// (E) A moving mesh on the step model (not gated): which declarations set up.
static void section_mesh()
{
  std::printf( "\n(E) set_moving_mesh on z, monitor sqrt( 1 + ( 30 dy/dz )^2 ) (not gated)\n" );
  for( bool galerkin : { true, false } ) for( bool vstate : { true, false } ){
    Opt o;  o.galerkin = galerkin;  o.vstate = vstate;  o.moving = true;  Column C( o );
    char what[128];  std::snprintf( what, 128, "%s closure, velocity %s", galerkin? "Galerkin": "collocated", vstate? "a state": "in the rows" );
    built( C, what ); }
}

// (F) The time of setup() against the mesh (not gated)
static void section_setup()
{
  std::printf( "\n(F) setup() of the step model against the mesh (not gated)\n" );
  for( size_t NE : { 10, 20, 40 } ){ Opt o;  o.NE = NE;  Column C( o );  char what[64];  std::snprintf( what, 64, "%zu elements of 4 nodes", NE );  built( C, what ); }
}

// a model by the environment: KIND (0 STEP, 1 CYCLE, 2 STAGES), W, WV, NE, NN, GAL, VSTATE, MOVING, VERBOSE, N (cycles), PLOT
static void section_probe()
{
  auto env = []( char const* n, double d ){ char const* e = std::getenv( n );  return e? std::atof( e ): d; };
  Opt o;  o.kind = (int)env( "KIND", 1 );  o.w = env( "W", o.w );  o.wv = env( "WV", o.wv );  o.NE = (size_t)env( "NE", 10 );  o.NN = (size_t)env( "NN", 4 );
  o.galerkin = env( "GAL", 1 ) != 0.;  o.vstate = env( "VSTATE", 1 ) != 0.;  o.moving = env( "MOVING", 0 ) != 0.;  o.verbose = (int)env( "VERBOSE", 0 );  o.flag = env( "FLAG", 0 ) != 0.;  o.DLx = env( "DLX", 1. );  o.works = env( "WORKS", 1 ) != 0.;  o.TAU = env( "TAU", o.TAU );  o.alpha = env( "ALPHA", o.alpha );
  std::printf( "\n(probe) kind %d, w %g, wv %g, %zu x %zu, %s, velocity %s%s\n", o.kind, o.w, o.wv, o.NE, o.NN, o.galerkin? "Galerkin": "collocated",
               o.vstate? "a state": "inline", o.moving? ", moving mesh": "" );
  Column C( o );  KPI k{};  double change = 0.;
  if( !built( C, "model" ) ) return;
  if( env( "COLS", 0 ) != 0. ){ auto const& cols = C.S.semidiscrete_model()->field_columns( C.X[0] );  auto const& nodes = C.S.semidiscrete_model()->field_nodes( C.X[0] );
    std::printf( "    P:" );  for( size_t j = 0; j < cols.size() && j < 14; ++j ) std::printf( "  [%zu] z = %g", cols[j], nodes[j].back().second );  std::printf( "\n" ); }
  C.S.options.OUTPUT.RESRECORD = (unsigned)env( "REC", 0 );
  if( env( "NOLS", 0 ) != 0. ) C.S.options.INITIAL.KIN.LINESEARCH = false;
  if( env( "MONO", 0 ) != 0. ) C.S.options.INITIAL.DECOMPOSITION = BASE_IDAS::Options::t_Initial::MONOLITHIC;
  if( env( "DQ", 0 ) != 0. ) C.S.options.SOLVE.LINSOL = DAESLV_IDAS::Options::DENSEDQ;
  Plot out;                                                       // PLOT: the last cycle written, as section (A) does
  if( env( "PLOT", 0 ) != 0. ){ out.prof = std::fopen( "molcycle_profiles.dat", "w" );  out.hist = std::fopen( "molcycle_history.dat", "w" ); }
  size_t const n = (size_t)env( "N", 1 ), done = cycles( C, Design{}, n, k, change, true, out.prof && out.hist? &out: nullptr );
  if( out.prof ) std::fclose( out.prof );
  if( out.hist ) std::fclose( out.hist );
  std::printf( "    %zu of %zu cycles\n", done, n );
  if( C.S.options.OUTPUT.RESRECORD ){        // the last records: each field at its first three nodes and its last
    auto const& R = C.S.results_solve;  auto flds = C.X;  flds.push_back( C.v );
    char const* names[] = { "P", "y", "T", "Tw", "q1", "q2", "v" };
    for( size_t r = R.size() > (size_t)env( "LAST", 8 )? R.size() - (size_t)env( "LAST", 8 ): 0; r < R.size(); ++r ){
      std::printf( "    s = %.6f:", R[r].t );
      for( size_t f = 0; f < flds.size(); ++f ){
        auto const& cols = C.S.semidiscrete_model()->field_columns( flds[f] );
        std::printf( "  %s", names[f] );
        for( size_t j : { (size_t)0, (size_t)1, (size_t)2, cols.size() - 1 } ) std::printf( " %.6g", R[r].x[cols[j]] ); }
      std::printf( "\n" ); } }
}

int main( int argc, char** argv )
{
  auto has = [&]( char const* s, bool gated = true ){ if( argc < 2 ) return gated;  for( int i = 1; i < argc; ++i ) if( !std::strcmp( argv[i], s ) ) return true;  return false; };
  if( has( "cycle" ) )          section_cycle();
  if( has( "stages" ) )         section_stages();
  if( has( "smooth", false ) )  section_smooth();
  if( has( "inflow", false ) )  section_inflow();
  if( has( "mesh", false ) )    section_mesh();
  if( has( "setup", false ) )   section_setup();
  if( has( "probe", false ) )   section_probe();
  std::printf( "\n==========  DAESLV_molcycle: %d passed, %d failed -- %s  ==========\n", n_pass, n_fail, n_fail? "FAILURES": "ALL PASS" );
  return n_fail? 1: 0;
}

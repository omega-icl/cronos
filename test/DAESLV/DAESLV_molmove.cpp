////////////////////////////////////////////////////////////////////////
// DAESLV_molmove -- FFModel::set_coordinate_map(): a model declared in the PHYSICAL coordinate x, as on a fixed mesh,
// on a mesh that moves with a given map x = X( t, xi ) (14 Nov 2026).  setup() writes the rows in the reference
// coordinate by the chain rule, after the order reduction:
//   d/dx f -> ( d/dxi f ) / J,   d/dt f -> d/dt f - X_t d/dx f,   int f dx -> int f J dxi,   x -> X,     J = dX/dxi,
// reads d/dx f from the state that is that derivative where there is one, and writes a balance or definition row in
// which a 1 / J appears times J.  Burgers' equation u_t + u u_x = eps u_xx on (0,1), u = 0 at the ends, against its
// Cole-Hopf solution (DAESLV_molburger); the map here is ANALYTIC, x = xi + a t xi (1 - xi) -- no unknown of the mesh --
// so that the rewrite is gated alone.  With the map carried by unknowns: DAESLV_molburger_elem (F), breakpoints as
// lumped states with the mesh equations; DAESLV_molburger_move (G), the map a field with its own PDE.
//   (A) the method of lines, 10 x 8 Lobatto nodes, eps = 5e-2, CLOSURE_GALERKIN: declared in x = the rows written by hand
//       in xi, at the nodes; the same with u_xx declared (the solver reduces it); the identity map = the fixed mesh;
//       the output int u dx; the default closure.
//   (B) OCFESLV (40 x 6 Radau nodes in t): the same; J not given (the derivative of X, taken by the collocation).
//   (C) refused by name: an output at a fixed x inside the moving direction; a map that holds a derivative.
//   (D) the method of lines: J not given (a derivative in a mass coefficient: through the nodes of the row's element);
//       a lumped row whose integrand reads the coordinate, c(t) = int x u dx.
//   (E) the map carried by unknowns the LIBRARY writes (FFModel::set_moving_mesh, 25 Nov 2026; gated under the method of
//       lines in DAESLV_molburger_elem (H)): the fixed-mesh model and the one call, under OCFESLV against the method of
//       lines -- the element boundaries at t = 0.5.  TAU = 200: a mesh the 10 elements in t resolve (at TAU = 2 the
//       boundaries relax at a rate of about N^2 W / TAU = 250, and 40 x 6 Radau nodes leave 6e-5 in u: 2.9e-4, 6.3e-5,
//       4.1e-6 on 20, 40, 80 elements in t; 4.1e-9 on 40 at TAU = 20).  TAU = 2 from the mesh at rest at the start
//       (MovingMesh::INITIAL = EQUIDISTRIBUTED): the relaxation was the start-up one -- 10 / 20 / 40 elements in t give
//       3.7e-4 / 2.9e-4 / 6.3e-5 from the declared mesh, 2.7e-6 / 4.8e-6 / 5.9e-7 from the mesh at rest.
//   (G) TWO FIELDS on a moving mesh (4 Dec 2026): Burgers' u and an uncoupled diffusion w, under both closures -- the
//       Galerkin closure refused the pair (the definition row of one field's derivative received the other's continuity)
//   (F) the solution READ AT A POINT (30 Nov 2026): DAESLV::eval_solution( state, { t, x } ), the call OCFESLV has --
//       a field interpolated on its element at a time the solve kept (a stage time: val_time(); a record) -- and, on
//       both solvers, the coordinate along a direction with a map the PHYSICAL one: the map is inverted (it was read
//       as the reference coordinate by OCFESLV, silently).  eval_coordinate_map( x, { t, xi } ): where a reference
//       point is.  Against the nodal values, the closed form of the analytic map and its inverse, Cole-Hopf on a
//       uniform grid of x, and one solver against the other; what is refused, by name.
////////////////////////////////////////////////////////////////////////
#include <cstdio>
#include <cstring>
#include <sstream>
#include <iostream>
#include "ocfeslv.hpp"
#include "daeslv_idas.hpp"
using namespace mc;

static int npass = 0, nfail = 0;
static void check( bool ok, std::string const& w, double v = -1. ){ std::printf( "  %s  %s", ok? "PASS": "FAIL", w.c_str() );  if( v >= 0. ) std::printf( "   (%.2e)", v );  std::printf( "\n" );  if( ok ) ++npass; else ++nfail; }
static double const kPI = 3.14159265358979323846, EPS = 5e-2, TF = 0.5, AM = 0.5;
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


struct Res { bool ok = false;  std::string why;  double err = -1., out = 0., out2 = 0., c = 0.;  size_t n = 0;  std::vector<double> u; };
static bool galerkin = true;
static double xmap( double t, double z, int map ){ return map > 0? z + AM*t*z*( 1. - z ): z; }

// form: 0 the rows written by hand in xi (times J);  1 declared in x, q = u_x a state of the model;  2 declared in x with u_xx
// map:  -1 no moving direction (the fixed mesh);  0 the identity given as a map;  1 x = xi + a t xi (1 - xi), J given;  2 the same, J not given
// extra: 1 an output at a fixed x inside the domain;  2 the map holds a derivative;  3 a lumped state c(t) = int x u dx, and the same as an output
template <typename SLV> static void declare( SLV& S, FFGraph& G, FFVar& t, FFVar& xi, FFVar& u, int form, int map, size_t net, size_t nnt, int extra = 0 )
{
  FFPartial OpP;  FFIntegral OpI;  FFEval OpE;
  t = G.add_var( "t" );  xi = G.add_var( "xi" );  u = G.add_var( "u" );  FFVar q = G.add_var( "q" );
  S.add_domain( t, FFDom( 0., TF, net, FFDom::LGR, nnt ) );  S.add_domain( xi, FFDom( 0., 1., 10, FFDom::LGL, 8 ) );  S.set_evolution_domain( t );
  int const ALL = FFDom::ALL, LB = FFDom::LB, UB = FFDom::UB, TI = ALL - LB, XI = ALL - LB - UB;
  typename SLV::EqnOptions io( SLV::EqnRole::INTERIOR, 0 ), ib( SLV::EqnRole::BOUNDARY, 0 ), ii( SLV::EqnRole::INITIAL, 0 );
  typename SLV::EqnOptions il( galerkin? SLV::EqnRole::LINK: SLV::EqnRole::INTERIOR, 0 );  if( galerkin ) il.defines = q;
  FFVar const X = map > 0? xi + AM*t*xi*( 1. - xi ): xi, J = map > 0? 1. + AM*t*( 1. - 2.*xi ): FFVar( 1. ), Xt = map > 0? AM*xi*( 1. - xi ): FFVar( 0. );
  S.add_state( u, { t, xi } );
  if( form == 0 ){
    S.add_state( q, { t, xi } );  S.update_ref( q, 0. );
    S.add_equation( J*q - OpP( u, xi ), { t, xi }, { ALL, ALL }, il );
    S.add_equation( J*( OpP( u, t ) - Xt*q + u*q ) - EPS*OpP( q, xi ), { t, xi }, { TI, XI }, io );
    S.add_output( OpI( u*J, xi ), { t }, { TF } );
  }
  else{
    if( map == 0 || map == 1 ) S.set_coordinate_map( xi, extra == 2? X + 1e-300*OpP( u, xi ): X, J );
    else if( map == 2 )        S.set_coordinate_map( xi, X );
    if( form == 1 ){
      S.add_state( q, { t, xi } );  S.update_ref( q, 0. );
      S.add_equation( q - OpP( u, xi ), { t, xi }, { ALL, ALL }, il );
      S.add_equation( OpP( u, t ) + u*q - EPS*OpP( q, xi ), { t, xi }, { TI, XI }, io ); }
    else S.add_equation( OpP( u, t ) + u*OpP( u, xi ) - EPS*OpP( u, { { xi, 2 } } ), { t, xi }, { TI, XI }, io );
    S.add_output( OpI( u, xi ), { t }, { TF } );
    if( extra == 1 ) S.add_output( OpE( u, { { t, 1 }, { xi, 1 } }, { { t, TF }, { xi, 0.5 } } ) );
  }
  if( extra == 3 ){                                                 // int x u dx: a state defined by a lumped row, and an output
    FFVar c = G.add_var( "c" );  S.add_state( c, { t } );  S.update_ref( c, 0.1 );
    S.add_equation( c - OpI( xi*u, xi ), { t }, { ALL }, io );
    S.add_output( OpI( xi*u, xi ), { t }, { TF } );  S.add_output( c, { t }, { TF } ); }
  S.add_equation( u - ( sin( 2.*kPI*xi ) + 0.5*sin( kPI*xi ) ), { t, xi }, { LB, ALL }, ii );      // u0( x ); x(0, xi) = xi
  S.add_equation( u, { t, xi }, { TI, LB }, ib );  S.add_equation( u, { t, xi }, { TI, UB }, ib );
  S.update_ref( u, [xi]( typename SLV::t_Coord const& c ){ return u0( c.at( xi ) ); } );
}
static std::string refusal( std::string const& m, std::string const& fallback ){
  for( char const* key : { "COORDINATE MAP:", "mass coefficient", "**" } ){ size_t const p = m.find( key );  if( p != std::string::npos ) return m.substr( p, 330 ); }
  return fallback; }

static Res mol( int form, int map, double tol = 1e-10, int extra = 0 )
{
  Res R;  std::ostringstream os;  auto* old = std::cerr.rdbuf( os.rdbuf() );  auto* oldo = std::cout.rdbuf( os.rdbuf() );
  try{
    FFGraph G;  DAESLV_IDAS S( &G );  FFVar t, xi, u;  declare( S, G, t, xi, u, form, map, 1, 2, extra );
    S.options.INTERFACE.IMPOSITION = OCFEMOL::Options::IC_STRONG;  if( galerkin ) S.options.INTERFACE.CLOSURE = OCFEMOL::Options::CLOSURE_GALERKIN;
    S.options.DISPLAY_LEVEL = 0;  S.options.SOLVE.VERBOSE = 0;  S.options.SOLVE.RTOL = S.options.SOLVE.ATOL = tol;  S.options.SOLVE.NMAX = 100000;
    if( !S.setup() ) R.why = refusal( os.str() + " " + S.extract_error(), "setup failed" );
    else if( S.solve( std::vector<FFModel::InputVal>{} ) != DAESLV_IDAS::NORMAL ) R.why = "solve: " + S.extract_error();
    else{ auto const& Y = S.val_state().back();  auto const* M = S.semidiscrete_model();  auto const& cu = M->field_columns( u );  auto const& nod = M->field_nodes( u );
      R.n = S.nx();  R.err = 0.;  R.out = S.val_function().empty()? 0.: S.val_function().front();
      if( S.val_function().size() >= 3 ){ R.out2 = S.val_function()[1];  R.c = S.val_function()[2]; }
      for( size_t k = 0; k < cu.size(); ++k ){ double z = 0.;  for( auto const& [dv, zz] : nod[k] ) if( dv.id() == xi.id() ) z = zz;
        R.u.push_back( Y[cu[k]] );  R.err = std::max( R.err, std::fabs( Y[cu[k]] - exact( EPS, TF, xmap( TF, z, map ) ) ) ); }
      R.ok = true; }
  }
  catch( std::exception const& e ){ R.why = std::string( "threw: " ) + e.what(); }
  catch( ... ){ R.why = "threw"; }
  std::cerr.rdbuf( old );  std::cout.rdbuf( oldo );  return R;
}
static Res ocfe( int form, int map )
{
  Res R;  std::ostringstream os;  auto* old = std::cerr.rdbuf( os.rdbuf() );  auto* oldo = std::cout.rdbuf( os.rdbuf() );
  try{
    FFGraph G;  OCFESLV S( &G );  FFVar t, xi, u;  declare( S, G, t, xi, u, form, map, 40, 6 );
    S.options.INTERFACE.IMPOSITION = OCFESLV::Options::IC_STRONG;  if( galerkin ) S.options.INTERFACE.CLOSURE = OCFESLV::Options::CLOSURE_GALERKIN;
    S.options.DISPLAY_LEVEL = 0;  S.options.SOLVE.MARCHING = true;  S.options.SOLVE.RES_TOL = 1e-11;  S.options.SOLVE.MAX_ITER = 60;
    if( !S.setup() ) R.why = refusal( os.str(), "setup failed" );
    else{ std::vector<double> var, inp;  S.init( var, inp );  R.n = var.size();
      if( !S.solve( var.data(), nullptr, nullptr ).converged ) R.why = "not converged";
      else{ static double const l8[8] = { -1., -0.8717401485096066, -0.5917001814331423, -0.2092992179024789, 0.2092992179024789, 0.5917001814331423, 0.8717401485096066, 1. };
        R.err = 0.;
        for( size_t e = 0; e < 10; ++e ) for( size_t k = 0; k < 8; ++k ){ double const z = ( e + 0.5 + 0.5*l8[k] )/10.;  typename OCFESLV::t_Coord pt;  pt[t] = TF;  pt[xi] = z;
          double const v = S.eval_colloc<double>( u, pt, var.data(), nullptr, nullptr );  R.u.push_back( v );  R.err = std::max( R.err, std::fabs( v - exact( EPS, TF, xmap( TF, z, map ) ) ) ); }
        R.out = S.val_functions().empty()? 0.: S.val_functions().front();
        R.ok = true; } }
  }
  catch( std::exception const& e ){ R.why = std::string( "threw: " ) + e.what(); }
  catch( ... ){ R.why = "threw"; }
  std::cerr.rdbuf( old );  std::cout.rdbuf( oldo );  return R;
}
static double diff( Res const& a, Res const& b ){ if( !a.ok || !b.ok || a.u.size() != b.u.size() ) return 9.;  double d = 0.;  for( size_t k = 0; k < a.u.size(); ++k ) d = std::max( d, std::fabs( a.u[k] - b.u[k] ) );  return d; }
static std::string show( Res const& R ){ char b[200];  if( R.ok ) std::snprintf( b, sizeof b, "%.2e", R.err ); else std::snprintf( b, sizeof b, "failed (%.150s)", R.why.c_str() );  return b; }

// (E) the fixed-mesh model (map -1, u_xx declared) and FFModel::set_moving_mesh: the built-in arc-length monitor of u
struct MeshRes { bool ok = false;  std::string why;  double err = 1.;  size_t n = 0;  std::vector<double> s; };
template <typename SLV> static void declare_mesh( SLV& S, FFGraph& G, FFVar& t, FFVar& xi, FFVar& u, size_t net, size_t nnt, double tau, bool equi )
{
  declare( S, G, t, xi, u, 2, -1, net, nnt );
  FFModel::MovingMesh mm;  mm.TAU = tau;  mm.SIGMA = 1.;  mm.STATES = { u };
  if( equi ) mm.INITIAL = FFModel::MovingMesh::EQUIDISTRIBUTED;
  S.set_moving_mesh( xi, mm );
}
static MeshRes mesh_mol( double tau, bool equi = false )
{
  MeshRes R;  std::ostringstream os;  auto* old = std::cerr.rdbuf( os.rdbuf() );  auto* oldo = std::cout.rdbuf( os.rdbuf() );
  try{
    FFGraph G;  DAESLV_IDAS S( &G );  FFVar t, xi, u;  declare_mesh( S, G, t, xi, u, 1, 2, tau, equi );
    S.options.INTERFACE.IMPOSITION = OCFEMOL::Options::IC_STRONG;  if( galerkin ) S.options.INTERFACE.CLOSURE = OCFEMOL::Options::CLOSURE_GALERKIN;
    S.options.DISPLAY_LEVEL = 0;  S.options.SOLVE.VERBOSE = 0;  S.options.SOLVE.RTOL = S.options.SOLVE.ATOL = 1e-11;  S.options.SOLVE.NMAX = 20000;
    if( !S.setup() ) R.why = refusal( os.str(), "setup failed" );
    else if( S.solve( std::vector<FFModel::InputVal>{} ) != DAESLV_IDAS::NORMAL ) R.why = "solve failed";
    else{ auto const& X = S.val_state().back();  auto const* M = S.semidiscrete_model();  R.n = S.nx();
      for( FFVar const& s : S.moving_mesh( xi ) ) R.s.push_back( s.cst()? s.num().val(): X[ M->field_columns( s ).at( 0 ) ] );
      auto const& cu = M->field_columns( u );  auto const& nod = M->field_nodes( u );  R.err = 0.;
      for( size_t k = 0; k < cu.size() && R.s.size() == 11; ++k ){ double z = 0.;  for( auto const& [dv, zz] : nod[k] ) if( dv.id() == xi.id() ) z = zz;
        size_t const e = std::min<size_t>( 9, (size_t)std::max( 0., std::floor( 10*z - 1e-9 ) ) );
        R.err = std::max( R.err, std::fabs( X[cu[k]] - exact( EPS, TF, R.s[e] + ( R.s[e+1] - R.s[e] )*( 10*z - e ) ) ) ); }
      R.ok = R.s.size() == 11; }
  }
  catch( std::exception const& e ){ R.why = std::string( "threw: " ) + e.what(); }
  catch( ... ){ R.why = "threw"; }
  std::cerr.rdbuf( old );  std::cout.rdbuf( oldo );  return R;
}
static MeshRes mesh_ocfe( double tau, size_t net, bool equi = false )
{
  MeshRes R;  std::ostringstream os;  auto* old = std::cerr.rdbuf( os.rdbuf() );  auto* oldo = std::cout.rdbuf( os.rdbuf() );
  try{
    FFGraph G;  OCFESLV S( &G );  FFVar t, xi, u;  declare_mesh( S, G, t, xi, u, net, 6, tau, equi );
    S.options.INTERFACE.IMPOSITION = OCFESLV::Options::IC_STRONG;  if( galerkin ) S.options.INTERFACE.CLOSURE = OCFESLV::Options::CLOSURE_GALERKIN;
    S.options.DISPLAY_LEVEL = 0;  S.options.SOLVE.MARCHING = true;  S.options.SOLVE.RES_TOL = 1e-11;  S.options.SOLVE.MAX_ITER = 60;
    if( !S.setup() ) R.why = refusal( os.str(), "setup failed" );
    else{ std::vector<double> var, inp;  S.init( var, inp );  R.n = var.size();
      if( !S.solve( var.data(), nullptr, nullptr ).converged ) R.why = "not converged";
      else{ static double const l8[8] = { -1., -0.8717401485096066, -0.5917001814331423, -0.2092992179024789, 0.2092992179024789, 0.5917001814331423, 0.8717401485096066, 1. };
        for( FFVar const& s : S.moving_mesh( xi ) ){ typename OCFESLV::t_Coord pt;  pt[t] = TF;  R.s.push_back( s.cst()? s.num().val(): S.eval_colloc<double>( s, pt, var.data(), nullptr, nullptr ) ); }
        R.err = 0.;
        for( size_t e = 0; e < 10 && R.s.size() == 11; ++e ) for( size_t k = 0; k < 8; ++k ){ double const z = ( e + 0.5 + 0.5*l8[k] )/10.;  typename OCFESLV::t_Coord pt;  pt[t] = TF;  pt[xi] = z;
          R.err = std::max( R.err, std::fabs( S.eval_colloc<double>( u, pt, var.data(), nullptr, nullptr ) - exact( EPS, TF, R.s[e] + ( R.s[e+1] - R.s[e] )*( 10*z - e ) ) ) ); }
        R.ok = R.s.size() == 11; } }
  }
  catch( std::exception const& e ){ R.why = std::string( "threw: " ) + e.what(); }
  catch( ... ){ R.why = "threw"; }
  std::cerr.rdbuf( old );  std::cout.rdbuf( oldo );  return R;
}

// (F) the reads.  kind: -1 the fixed mesh;  2 the analytic map (J not given);  3 set_moving_mesh, TAU = 2, at rest at the start
struct ReadRes { bool ok = false;  std::string why;  std::vector<double> times, stages, ugrid, sgrid;   // stages: the records' times
                 double enod = 0., dref = 0., dphys = 0., dmap = 0., dinv = 0., egrid = 0., eref = 0., dbnd = 0., urec = 0.;  std::string r_time, r_out, r_var; };
template <typename SLV> static void declare_read( SLV& S, FFGraph& G, FFVar& t, FFVar& xi, FFVar& u, int kind, size_t net, size_t nnt )
{ if( kind == 3 ) declare_mesh( S, G, t, xi, u, net, nnt, 2., true ); else declare( S, G, t, xi, u, 2, kind, net, nnt ); }
static double xinv( double t, double X ){ double const A = AM*t;  return ( ( 1. + A ) - std::sqrt( ( 1. + A )*( 1. + A ) - 4.*A*X ) )/( 2.*A ); }   // the root in [0,1] of X = xi + A xi (1 - xi)
static ReadRes read_mol( int kind, size_t net, int nrec = 0 )
{
  ReadRes R;  std::ostringstream os;  auto* old = std::cerr.rdbuf( os.rdbuf() );  auto* oldo = std::cout.rdbuf( os.rdbuf() );
  try{
    FFGraph G;  DAESLV_IDAS S( &G );  FFVar t, xi, u;  declare_read( S, G, t, xi, u, kind, net, 2 );
    S.options.INTERFACE.IMPOSITION = OCFEMOL::Options::IC_STRONG;  S.options.INTERFACE.CLOSURE = OCFEMOL::Options::CLOSURE_GALERKIN;
    S.options.DISPLAY_LEVEL = 0;  S.options.SOLVE.VERBOSE = 0;  S.options.SOLVE.RTOL = S.options.SOLVE.ATOL = 1e-11;  S.options.SOLVE.NMAX = 100000;
    S.options.OUTPUT.RESRECORD = nrec;
    if( !S.setup() ) R.why = refusal( os.str() + " " + S.extract_error(), "setup failed" );
    else if( S.solve( std::vector<FFModel::InputVal>{} ) != DAESLV_IDAS::NORMAL ) R.why = "solve: " + S.extract_error();
    else{
      R.times = S.val_time();  for( auto const& r : S.results_solve ) R.stages.push_back( r.t );   // (stages: here the records' times)
      auto const& Y = S.val_state().back();  auto const* M = S.semidiscrete_model();  auto const& cu = M->field_columns( u );  auto const& nod = M->field_nodes( u );
      for( size_t k = 0; k < cu.size(); ++k ){ double z = 0.;  for( auto const& [dv, zz] : nod[k] ) if( dv.id() == xi.id() ) z = zz;
        FFModel::t_Side const sd{ { xi, k && k % 8 == 0? (int)FFDom::PLUS: (int)FFDom::MINUS } };    // the first node of an element: the element starting there
        double const X = S.eval_coordinate_map( xi, { { t, TF }, { xi, z } }, &sd );
        if( kind == 2 ) R.dmap = std::max( R.dmap, std::fabs( X - xmap( TF, z, 1 ) ) );
        R.dref  = std::max( R.dref,  std::fabs( S.eval_solution( u, { { t, TF }, { xi, z } }, &sd, true ) - Y[cu[k]] ) );
        R.dphys = std::max( R.dphys, std::fabs( S.eval_solution( u, { { t, TF }, { xi, X } }, &sd ) - Y[cu[k]] ) );
        R.enod  = std::max( R.enod,  std::fabs( Y[cu[k]] - exact( EPS, TF, X ) ) ); }
      for( int i = 0; i <= 200; ++i ){ double const x = i/200.;
        double const v = S.eval_solution( u, { { t, TF }, { xi, x } } );  R.ugrid.push_back( v );
        R.egrid = std::max( R.egrid, std::fabs( v - exact( EPS, TF, x ) ) );
        R.eref  = std::max( R.eref,  std::fabs( S.eval_solution( u, { { t, TF }, { xi, x } }, nullptr, true ) - exact( EPS, TF, x ) ) );
        if( kind == 2 ) R.dinv = std::max( R.dinv, std::fabs( v - S.eval_solution( u, { { t, TF }, { xi, xinv( TF, x ) } }, nullptr, true ) ) ); }
      for( FFVar const& s : S.moving_mesh( xi ) ){
        double const v = s.cst()? s.num().val(): S.eval_solution( s, { { t, TF } } );  R.sgrid.push_back( v );
        if( !s.cst() ) R.dbnd = std::max( R.dbnd, std::fabs( v - Y[ M->field_columns( s ).at( 0 ) ] ) ); }
      try{ R.urec = S.eval_solution( u, { { t, 0.2 }, { xi, 0.3 } } ); } catch( std::exception const& e ){ R.r_time = e.what(); }
      try{ S.eval_solution( u, { { t, TF }, { xi, 1.5 } } ); } catch( std::exception const& e ){ R.r_out = e.what(); }
      try{ S.eval_solution( t, { { t, TF }, { xi, 0.5 } } );  S.eval_solution( G.add_var( "v" ), { { t, TF }, { xi, 0.5 } } ); } catch( std::exception const& e ){ R.r_var = e.what(); }
      R.ok = true; }
  }
  catch( std::exception const& e ){ R.why = std::string( "threw: " ) + e.what(); }
  catch( ... ){ R.why = "threw"; }
  std::cerr.rdbuf( old );  std::cout.rdbuf( oldo );  return R;
}
static ReadRes read_ocfe( int kind )
{
  ReadRes R;  std::ostringstream os;  auto* old = std::cerr.rdbuf( os.rdbuf() );  auto* oldo = std::cout.rdbuf( os.rdbuf() );
  try{
    FFGraph G;  OCFESLV S( &G );  FFVar t, xi, u;  declare_read( S, G, t, xi, u, kind, 10, 6 );
    S.options.INTERFACE.IMPOSITION = OCFESLV::Options::IC_STRONG;  S.options.INTERFACE.CLOSURE = OCFESLV::Options::CLOSURE_GALERKIN;
    S.options.DISPLAY_LEVEL = 0;  S.options.SOLVE.MARCHING = true;  S.options.SOLVE.RES_TOL = 1e-11;  S.options.SOLVE.MAX_ITER = 60;
    if( !S.setup() ) R.why = refusal( os.str(), "setup failed" );
    else{ std::vector<double> var, inp;  S.init( var, inp );
      if( !S.solve( var.data(), nullptr, nullptr ).converged ) R.why = "not converged";
      else{
        for( int i = 0; i <= 200; ++i ){ double const x = i/200.;
          double const v = S.eval_solution( u, { { t, TF }, { xi, x } } );  R.ugrid.push_back( v );
          R.egrid = std::max( R.egrid, std::fabs( v - exact( EPS, TF, x ) ) );
          R.eref  = std::max( R.eref,  std::fabs( S.eval_solution( u, { { t, TF }, { xi, x } }, nullptr, true ) - exact( EPS, TF, x ) ) );
          R.dphys = std::max( R.dphys, std::fabs( S.eval_solution( u, { { t, TF }, { xi, S.eval_coordinate_map( xi, { { t, TF }, { xi, x } } ) } } )
                                                  - S.eval_solution( u, { { t, TF }, { xi, x } }, nullptr, true ) ) ); }
        for( FFVar const& s : S.moving_mesh( xi ) ) R.sgrid.push_back( s.cst()? s.num().val(): S.eval_solution( s, { { t, TF } } ) );
        try{ S.eval_solution( u, { { t, TF }, { xi, 1.5 } } ); } catch( std::exception const& e ){ R.r_out = e.what(); } catch( ... ){ R.r_out = "(an exception with no text)"; }
        R.ok = true; } }
  }
  catch( std::exception const& e ){ R.why = std::string( "threw: " ) + e.what(); }
  catch( ... ){ R.why = "threw"; }
  std::cerr.rdbuf( old );  std::cout.rdbuf( oldo );  return R;
}
static double gdiff( ReadRes const& a, ReadRes const& b ){ if( !a.ok || !b.ok || a.ugrid.size() != b.ugrid.size() || a.ugrid.empty() ) return 9.;
  double d = 0.;  for( size_t k = 0; k < a.ugrid.size(); ++k ) d = std::max( d, std::fabs( a.ugrid[k] - b.ugrid[k] ) );  return d; }
static std::string line1( std::string const& m ){ size_t const p = m.find( "**" );  std::string r = p == std::string::npos? m: m.substr( p + 3 );
  while( !r.empty() && ( r.back() == '\n' || r.back() == ' ' ) ) r.pop_back();  return r.substr( 0, 190 ); }

// (G) TWO FIELDS on a moving mesh: Burgers' u, which the mesh follows, and w with w_t = D w_xx, w = 0 at both ends,
// w( 0, x ) = sin( pi x ) -- not coupled to u, in its block only through the mesh.  w = exp( -D pi^2 t ) sin( pi x ).
struct TwoRes { bool ok = false;  std::string why;  size_t n = 0;  double erru = 9., errw = 9.; };
static TwoRes two_fields( bool const gal, bool const moving )
{
  TwoRes R;  std::ostringstream os;  auto* old = std::cerr.rdbuf( os.rdbuf() );  auto* oldo = std::cout.rdbuf( os.rdbuf() );
  double const D = 0.02;
  try{
    FFGraph G;  DAESLV_IDAS S( &G );  FFPartial OpP;
    FFVar t = G.add_var( "t" ), x = G.add_var( "x" ), u = G.add_var( "u" ), w = G.add_var( "w" );
    S.add_domain( t, FFDom( 0., TF, 5, FFDom::LGR, 2 ) );  S.add_domain( x, FFDom( 0., 1., 10, FFDom::LGL, 8 ) );  S.set_evolution_domain( t );
    int const ALL = FFDom::ALL, LB = FFDom::LB, UB = FFDom::UB;
    for( FFVar const& f : { u, w } ){ S.add_state( f, { t, x } );  S.update_ref( f, 0.5 );
      S.add_equation( f, { t, x }, { ALL-LB, LB }, FFModel::EqnRole::BOUNDARY );  S.add_equation( f, { t, x }, { ALL-LB, UB }, FFModel::EqnRole::BOUNDARY ); }
    S.add_equation( OpP( u, t ) + u*OpP( u, x ) - EPS*OpP( u, { { x, 2 } } ), { t, x }, { ALL-LB, ALL-LB-UB }, FFModel::EqnRole::INTERIOR );
    S.add_equation( OpP( w, t ) - D*OpP( w, { { x, 2 } } ), { t, x }, { ALL-LB, ALL-LB-UB }, FFModel::EqnRole::INTERIOR );
    S.add_equation( u - ( sin( 2.*kPI*x ) + 0.5*sin( kPI*x ) ), { t, x }, { LB, ALL }, FFModel::EqnRole::INITIAL );
    S.add_equation( w - sin( kPI*x ), { t, x }, { LB, ALL }, FFModel::EqnRole::INITIAL );
    if( moving ){ FFModel::MovingMesh mm;  mm.TAU = 2.;  mm.SIGMA = 1.;  mm.STATES = { u };  S.set_moving_mesh( x, mm ); }
    S.options.INTERFACE.IMPOSITION = OCFEMOL::Options::IC_STRONG;  if( gal ) S.options.INTERFACE.CLOSURE = OCFEMOL::Options::CLOSURE_GALERKIN;
    S.options.DISPLAY_LEVEL = 0;  S.options.SOLVE.VERBOSE = 0;  S.options.SOLVE.RTOL = S.options.SOLVE.ATOL = 1e-10;  S.options.SOLVE.NMAX = 20000;
    if( !S.setup() ) R.why = refusal( os.str(), "setup failed" );
    else if( S.solve( std::vector<FFModel::InputVal>{} ) != DAESLV_IDAS::NORMAL ) R.why = "solve failed";
    else{ auto const& X = S.val_state().back();  auto const* M = S.semidiscrete_model();  R.n = S.nx();
      std::vector<double> b;                                           // the element boundaries at TF
      if( moving ) for( FFVar const& sk : S.moving_mesh( x ) ) b.push_back( sk.cst()? sk.num().val(): X[ M->field_columns( sk ).at( 0 ) ] );
      else for( size_t j = 0; j <= 10; ++j ) b.push_back( j/10. );
      R.erru = R.errw = 0.;
      for( int f = 0; f < 2 && b.size() == 11; ++f ){ auto const& cols = M->field_columns( f? w: u );  auto const& nod = M->field_nodes( f? w: u );
        for( size_t k = 0; k < cols.size(); ++k ){ double z = 0.;  for( auto const& [dv, zz] : nod[k] ) if( dv.id() == x.id() ) z = zz;
          size_t const e = std::min<size_t>( 9, (size_t)std::max( 0., std::floor( 10*z - 1e-9 ) ) );  double const xp = b[e] + ( b[e+1] - b[e] )*( 10*z - e );
          if( f ) R.errw = std::max( R.errw, std::fabs( X[cols[k]] - std::exp( -D*kPI*kPI*TF )*std::sin( kPI*xp ) ) );
          else    R.erru = std::max( R.erru, std::fabs( X[cols[k]] - exact( EPS, TF, xp ) ) ); } }
      R.ok = b.size() == 11; }
  }
  catch( std::exception const& e ){ R.why = std::string( "threw: " ) + e.what(); }
  catch( ... ){ R.why = "threw"; }
  std::cerr.rdbuf( old );  std::cout.rdbuf( oldo );  return R;
}

int main()
{
  std::printf( "(A) the method of lines, 10 x 8, eps = 5e-2, x = xi + 0.5 t xi (1 - xi), CLOSURE_GALERKIN; max |u - exact| at the nodes, t = 0.5\n" );
  { Res const F = mol( 1, -1 ), H = mol( 0, 1 ), P = mol( 1, 1 ), P2 = mol( 2, 1 ), I = mol( 1, 0 );
    std::printf( "    the fixed mesh %s;  the rows by hand in xi %s;  declared in x %s, with u_xx %s;  the identity given as a map %s\n", show( F ).c_str(), show( H ).c_str(), show( P ).c_str(), show( P2 ).c_str(), show( I ).c_str() );
    check( diff( H, P ) < 1e-10, "declared in x = the rows written by hand, at the nodes, to 1e-10", diff( H, P ) );
    check( diff( P, P2 ) < 1e-10, "u_xx declared (the order reduction's auxiliary carries the ALE term) = q declared, to 1e-10", diff( P, P2 ) );
    check( diff( F, I ) < 1e-11, "the identity map = the fixed mesh, node by node, to 1e-11", diff( F, I ) );
    check( H.ok && P.ok && std::fabs( H.out - P.out ) < 1e-11, "the output int u dx: declared OpI( u, x ), computed as int u J dxi (the hand form's), to 1e-11", std::fabs( H.out - P.out ) );
    check( F.ok && P.ok && P.err < 3.*F.err, "the coordinates alone: within 3x of the fixed mesh's error", P.ok && F.ok? P.err/F.err: 0. );
    galerkin = false;  Res const Hc = mol( 0, 1 ), Pc = mol( 1, 1 );  galerkin = true;
    check( diff( Hc, Pc ) < 1e-10, "the same under the default closure, to 1e-10", diff( Hc, Pc ) ); }

  std::printf( "(B) OCFESLV, marching, 40 x 6 Radau nodes in t\n" );
  { Res const H = ocfe( 0, 1 ), P = ocfe( 1, 1 ), PJ = ocfe( 1, 2 ), M = mol( 1, 1 );
    std::printf( "    the rows by hand %s;  declared in x %s;  J not given %s\n", show( H ).c_str(), show( P ).c_str(), show( PJ ).c_str() );
    check( diff( H, P ) < 1e-9, "declared in x = the rows written by hand, to 1e-9", diff( H, P ) );
    check( diff( P, PJ ) < 1e-9, "J not given: the derivative of the map, taken by the collocation -- the same, to 1e-9", diff( P, PJ ) );
    std::printf( "    int u dx: by hand %.12f, declared in x %.12f, the method of lines %.12f\n", H.out, P.out, M.out );
    check( H.ok && P.ok && std::fabs( H.out - P.out ) < 1e-10 && std::fabs( P.out - M.out ) < 1e-7, "the output int u dx: the hand form's to 1e-10, the method of lines' to 1e-7", std::fabs( H.out - P.out ) );
    check( P.ok && M.ok && P.err < 2.*M.err, "no worse than twice the method of lines' error", M.ok && P.ok? P.err/M.err: 0. ); }

  std::printf( "(C) refused by name\n" );
  { Res const A = mol( 1, 1, 1e-10, 1 ), B = mol( 1, 1, 1e-10, 2 );
    std::printf( "    %s\n    %s\n", A.ok? "(not refused)": A.why.substr( 0, 200 ).c_str(), B.ok? "(not refused)": B.why.substr( 0, 200 ).c_str() );
    check( !A.ok && A.why.find( "a fixed point inside the moving direction" ) != std::string::npos, "an output at a fixed x inside the moving direction" );
    check( !B.ok && B.why.find( "holds a derivative" ) != std::string::npos, "a map that holds a derivative" ); }

  std::printf( "(D) the method of lines, what the map needs no longer be given with\n" );
  { Res const P = mol( 1, 1 ), PJ = mol( 1, 2 );
    std::printf( "    J not given: %s\n", show( PJ ).c_str() );
    check( diff( P, PJ ) < 1e-10, "J not given: the derivative of the map is a mass coefficient, bound through the nodes of the row's element -- the same, to 1e-10", diff( P, PJ ) );
    Res const F = mol( 1, -1, 1e-10, 3 ), M = mol( 1, 1, 1e-10, 3 );
    std::printf( "    a lumped state c(t) = int x u dx (the integrand reads the coordinate): the fixed mesh %.12f, the output %.12f;  moving %.12f, %.12f\n", F.c, F.out2, M.c, M.out2 );
    check( F.ok && std::fabs( F.c - F.out2 ) < 1e-9, "a lumped row whose integrand reads its integration coordinate (it threw \"setminus: not a subset\"): the output's value, to 1e-9", std::fabs( F.c - F.out2 ) );
    check( M.ok && std::fabs( M.c - M.out2 ) < 1e-9 && std::fabs( M.c - F.c ) < 1e-7, "... declared in x on the moving mesh: int X u J dxi, the output's value to 1e-9 and the fixed mesh's to 1e-7", std::fabs( M.c - M.out2 ) ); }

  std::printf( "(E) the mesh written by the library (FFModel::set_moving_mesh, TAU = 200, SIGMA = 1): OCFESLV, marching, 10 x 6 Radau nodes in t, against the method of lines\n" );
  { MeshRes const M = mesh_mol( 200. ), O = mesh_ocfe( 200., 10 );
    double ds = 9., mv = 0.;  if( M.ok && O.ok ){ ds = 0.;  for( size_t k = 0; k < 11; ++k ){ ds = std::max( ds, std::fabs( M.s[k] - O.s[k] ) );  mv = std::max( mv, std::fabs( M.s[k] - k/10. ) ); } }
    std::printf( "    the method of lines %.2e (%zu unknowns);  OCFESLV %.2e (%zu unknowns);  the element boundaries at t = 0.5: moved by up to %.1e, max difference %.1e%s\n",
                 M.err, M.n, O.err, O.n, mv, ds, M.ok && O.ok? "": ( "  " + ( M.ok? O.why: M.why ).substr( 0, 200 ) ).c_str() );
    check( M.ok && O.ok && mv > 1e-4 && ds < 1e-7, "the element boundaries move, and OCFESLV's are the method of lines' to 1e-7", ds );
    check( O.ok && O.err < 1e-6, "OCFESLV: max |u - exact| at the moved nodes below 1e-6 (10 elements in t)", O.err ); }
  std::printf( "    TAU = 2, the mesh at rest at the start (MovingMesh::INITIAL = EQUIDISTRIBUTED): no start-up relaxation for the elements in t to resolve\n" );
  { MeshRes const M = mesh_mol( 2., true ), O = mesh_ocfe( 2., 10, true );
    double ds = 9.;  if( M.ok && O.ok ){ ds = 0.;  for( size_t k = 0; k < 11; ++k ) ds = std::max( ds, std::fabs( M.s[k] - O.s[k] ) ); }
    std::printf( "    the method of lines %.2e;  OCFESLV, 10 x 6 Radau nodes in t, %.2e;  the element boundaries at t = 0.5, max difference %.1e   (from the declared mesh: 3.7e-4 and 4.9e-5)%s\n",
                 M.err, O.err, ds, M.ok && O.ok? "": ( "  " + ( M.ok? O.why: M.why ).substr( 0, 200 ) ).c_str() );
    check( M.ok && O.ok && O.err < 1e-5 && ds < 1e-5, "TAU = 2 from the mesh at rest: OCFESLV on 10 elements in t within 1e-5 of the exact solution and of the method of lines' boundaries", O.err ); }

  std::printf( "(F) the solution read at a point: eval_solution( u, { t, x } ), x the physical coordinate; eval_coordinate_map; val_time (t = 0.5, 201 uniform x)\n" );
  { ReadRes const F = read_mol( -1, 1 ), A = read_mol( 2, 1, 5 ), A5 = read_mol( 2, 5 ), M = read_mol( 3, 1 ), O = read_ocfe( 3 ), OA = read_ocfe( 2 );
    for( ReadRes const* r : { &F, &A, &A5, &M, &O, &OA } ) if( !r->ok ) std::printf( "    a run failed: %s\n", r->why.substr( 0, 200 ).c_str() );
    std::printf( "    the method of lines, at the 80 nodes: |read in the reference coordinate - val_state|, |read at the node's image - val_state|, the nodal error\n" );
    std::printf( "      the fixed mesh %.1e %.1e %.2e;   x = xi + a t xi (1 - xi) %.1e %.1e %.2e;   set_moving_mesh (TAU = 2, at rest at the start) %.1e %.1e %.2e\n",
                 F.dref, F.dphys, F.enod, A.dref, A.dphys, A.enod, M.dref, M.dphys, M.enod );
    check( F.ok && F.times.size() == 2 && F.times[0] == 0. && F.times[1] == TF && A5.ok && A5.times.size() == 6 && std::fabs( A5.times[2] - 0.2 ) < 1e-15
           && A.ok && A.times.size() == 2 && A.times[1] == TF && A.stages.size() >= 6 && std::fabs( A.stages[2] - 0.2 ) < 1e-15,
           "val_time(): the stage times, one per row of val_state() -- 2 for one stage, whatever the records (their times are in results_solve)" );
    check( F.ok && F.dref < 1e-13 && F.dphys < 1e-13, "the fixed mesh: a field read at its nodes is val_state, to 1e-13", std::max( F.dref, F.dphys ) );
    check( A.ok && M.ok && std::max( A.dref, M.dref ) < 1e-13, "a mapped direction, reference_frame = true: the nodes are where they were declared -- val_state, to 1e-13", std::max( A.dref, M.dref ) );
    check( A.ok && M.ok && std::max( A.dphys, M.dphys ) < 1e-12, "... and the physical coordinate (the default): read at the image of each node, the nodal value, to 1e-12", std::max( A.dphys, M.dphys ) );
    std::printf( "    the analytic map against its closed form: eval_coordinate_map %.1e;  the read at x against the read at the inverse xi( x ) %.1e\n", A.dmap, A.dinv );
    check( A.ok && A.dmap < 1e-13 && A.dinv < 1e-12, "a map that is not affine in an element (a bracketed secant): the image to 1e-13, the inverse to 1e-12", std::max( A.dmap, A.dinv ) );
    std::printf( "    max |u - exact| on the uniform grid: the fixed mesh %.2e;   the analytic map %.2e (read as the reference coordinate: %.2e);   set_moving_mesh %.2e (%.2e)\n",
                 F.egrid, A.egrid, A.eref, M.egrid, M.eref );
    check( F.ok && A.ok && M.ok && std::max( F.egrid, std::max( A.egrid, M.egrid ) ) < 1e-7,
           "between the nodes: the element's interpolant, within 1e-7 on the three meshes (the nodal values are 15 to 40 times closer)", std::max( F.egrid, std::max( A.egrid, M.egrid ) ) );
    check( A.ok && M.ok && A.eref > 1e3*A.egrid && M.eref > 1e3*M.egrid, "... where the coordinate read as the reference one (OCFESLV's reading until now) is more than 1000x off",
           std::min( A.eref/A.egrid, M.eref/M.egrid ) );
    check( M.ok && M.sgrid.size() == 11 && M.dbnd == 0., "a lumped state (an element boundary, FFModel::moving_mesh): its value at the time, the entry of val_state" );
    std::printf( "    OCFESLV, marching, 10 x 6 Radau nodes in t: max |u - exact| %.2e (as the reference coordinate %.2e), the analytic map %.2e (%.2e);  OCFESLV - the method of lines %.1e, %.1e\n",
                 O.egrid, O.eref, OA.egrid, OA.eref, gdiff( O, M ), gdiff( OA, A ) );
    check( O.ok && OA.ok && O.egrid < 1e-5 && OA.egrid < 1e-6 && O.eref > 1e3*O.egrid, "OCFESLV::eval_solution reads the physical coordinate: within 1e-5 (moving mesh) and 1e-6 (analytic map) of the exact solution", O.egrid );
    check( gdiff( O, M ) < 1e-5 && gdiff( OA, A ) < 1e-6, "... and the two solvers agree at the same physical points, to OCFESLV's time error", std::max( gdiff( O, M ), gdiff( OA, A ) ) );
    check( O.ok && OA.ok && std::max( O.dphys, OA.dphys ) < 1e-12, "OCFESLV: eval_coordinate_map then eval_solution = the read in the reference coordinate, to 1e-12", std::max( O.dphys, OA.dphys ) );
    std::printf( "    a record: u( 0.2, 0.3 ) = %.10f from 5 records over one stage, %.10f with 0.2 a stage time\n", A.urec, A5.urec );
    check( A.ok && A5.ok && A.r_time.empty() && std::fabs( A.urec - A5.urec ) < 1e-8, "a time that is a record (OUTPUT.RESRECORD) is read as a stage time is, to 1e-8", std::fabs( A.urec - A5.urec ) );
    std::printf( "    refused:  %s\n              %s\n              %s\n              OCFESLV: %s\n", line1( F.r_time ).c_str(), line1( M.r_out ).c_str(), line1( M.r_var ).c_str(), line1( O.r_out ).c_str() );
    check( F.ok && F.r_time.find( "is not a time the solve kept" ) != std::string::npos, "refused by name: a time between two the solve kept" );
    check( M.ok && O.ok && M.r_out.find( "outside the image" ) != std::string::npos && O.r_out.find( "outside the image" ) != std::string::npos && F.r_out.find( "outside the direction" ) != std::string::npos,
           "refused by name: a point outside the direction, or outside its image by the map (both solvers)" );
    check( M.ok && M.r_var.find( "is not a state of the model" ) != std::string::npos, "refused by name: a variable that is not a state (the evolution variable is read: its time)" ); }

  std::printf( "\n(G) two fields on a moving mesh: Burgers' u and an uncoupled diffusion w, 10 x 8 (4 Dec 2026)\n" );
  { TwoRes const GM = two_fields( true, true ), CM = two_fields( false, true ), GF = two_fields( true, false );
    auto line = []( char const* what, TwoRes const& R ){
      if( R.ok ) std::printf( "    %-34s %zu unknowns;  max |u - exact| %.2e, max |w - exact| %.2e\n", what, R.n, R.erru, R.errw );
      else       std::printf( "    %-34s failed -- %.160s\n", what, R.why.c_str() ); };
    line( "Galerkin closure, moving mesh:", GM );  line( "collocated closure, moving mesh:", CM );  line( "Galerkin closure, fixed mesh:", GF );
    check( GM.ok, "the Galerkin closure sets up and solves with two fields on a moving mesh (refused until 4 Dec 2026: structural index)" );
    check( GM.ok && GM.errw < 1e-7 && GM.erru < 1e-5, "the diffusion field to 1e-7 of its closed form, Burgers' to 1e-5 of Cole-Hopf", GM.ok? std::max( GM.errw, GM.erru ): -1. );
    check( CM.ok && CM.errw < 1e-6 && CM.erru < 1e-4, "the collocated closure: the same model to 1e-6 and 1e-4", CM.ok? std::max( CM.errw, CM.erru ): -1. );
  }

  std::printf( "\n  DAESLV_molmove: %d passed, %d failed -- %s\n", npass, nfail, nfail? "FAILURES": "ALL PASS" );
  return nfail? 1: 0;
}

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

  std::printf( "\n  DAESLV_molmove: %d passed, %d failed -- %s\n", npass, nfail, nfail? "FAILURES": "ALL PASS" );
  return nfail? 1: 0;
}

// OCFE_inpcolloc (sandbox test, 2026-09-11): the case rev193a's gates missed --
//  (a) an input with its own collocation order/type on its domain's grid,
//  (b) setup() run TWICE (which re-runs _reset(): declared data must survive it),
//  (c) a deep copy that must carry the declaration,
//  (d) a domain redeclared AFTER its inputs (semantics recorded in NOTES_20260911m Sec.3).
//  (e) THE DERIVATIVE OF AN INPUT IN A ROW (3 Dec 2026), checked: it is the derivative of the input's own collocated
//      values, along a space direction or along t.  (The order reduction's chain rule took the coordinate and the
//      STATES for its leaves: a bare OpP( g, z ) was ZERO in a row, a product lost the input's part -- silently.  The
//      high-index reduction lost the input's rate the same way, and its audit counted input columns as unknowns.)
//  (f) AN INPUT ON MORE NODES THAN THE STATE (3 Dec 2026), checked: the row is written on the ROW's nodes.  (The input's
//      finer grid became the residual's: "attempted to emit more residual rows than _nCollEqn", setup failed.  With as
//      many nodes of another family the row was collocated at the input's nodes when written input first, silently.)
#include <iostream>
#include <iomanip>
#include <cmath>
#include "ffunc.hpp"
#include OCFE_OCFESLV_HEADER
using namespace mc;

static void report( char const* tag, OCFESLV& oc, FFVar const& u, FFVar const& x )
{
  // node_colloc() returns one entry per collocation node (each a coordinate tuple).  The input shares the
  // domain's ELEMENTS with the state and differs only in how many nodes sit on each, so the node COUNTS show
  // the declared orders: nelem*n_node_input against nelem*n_node_state.
  auto const un = oc.node_colloc( u );
  auto const xn = oc.node_colloc( x );
  std::cout << "  " << std::left << std::setw(30) << tag << std::right
            << " input nodes=" << un.size() << "  state nodes=" << xn.size()
            << "  n_colloc_inp=" << oc.n_colloc_inp();
  if( !un.empty() && !xn.empty() )
    std::cout << "  first/last input node=" << un.front().front() << "/" << un.back().front()
              << "  last state node=" << xn.back().front();
  std::cout << std::endl;
}

static int n_pass = 0, n_fail = 0;
static void check( char const* w, double got, double want, double tol )
{
  double const d = std::fabs( got - want );
  ( d <= tol )? ++n_pass: ++n_fail;
  std::cout << "    " << std::left << std::setw( 58 ) << w << std::right << " got=" << std::setprecision( 10 ) << got
            << " want=" << want << " |d|=" << std::setprecision( 2 ) << d << ( d <= tol? "  PASS\n": "  FAIL\n" );
}

// (e) the derivative of an input in a row
static void derivatives_of_inputs()
{
  std::cout << "\n(e) the derivative of an input in a row: the derivative of its own collocated values\n";
  FFPartial OpP; FFEval OpE;
  OCFESLV::EqnOptions const io( OCFESLV::EqnRole::INTERIOR, 0 ), ib( OCFESLV::EqnRole::BOUNDARY, 0 ), ii( OCFESLV::EqnRole::INITIAL, 0 );
  auto solved = []( OCFESLV& S, FFVar const& x, FFVar const& dir, double at, double& val ){
    S.options.DISPLAY_LEVEL = 0;  S.options.SOLVE.RES_TOL = 1e-13;
    if( !S.setup() ) return false;
    std::vector<double> var, inp;  S.init( var, inp );
    if( !S.solve( var.data(), inp.data(), nullptr ).converged ) return false;
    OCFESLV::t_Coord c;  c[dir] = at;
    val = S.n_colloc_fct()? S.val_function().at( 0 ): S.eval_solution( x, c );
    return true; };
  // along a space direction, g = 1 + z (the product forms) or 1 + z^2
  char const* nmz[7] = { "( g u )' = 0, u(0) = 1, g = 1 + z: u(1) = 1/2", "... written g OpP( u, z ) + u OpP( g, z )",
                         "u - OpP( g, z ) = 0, g = 1 + z^2: u(.5) = 1", "... g on its own nodes", "output OpE( OpP( g, z ), z, .5 ) = 1",
                         "u - OpP( g, {z,2} ) = 0: u(.5) = 2", "u - OpP( sqr( g ), z ) = 0: u(.5) = 2.5" };
  double const wantz[7] = { .5, .5, 1., 1., 1., 2., 2.5 }, tolz[7] = { 1e-6, 1e-6, 1e-10, 1e-10, 1e-10, 1e-8, 1e-10 };
  for( int form = 0; form < 7; ++form ){
    FFGraph G; OCFESLV S( &G );
    FFVar z = G.add_var( "z" ), u = G.add_var( "u" ), g = G.add_var( "g" );
    S.add_domain( z, FFDom( 0., 1., 4, FFDom::LGL, 6 ) );
    S.add_state( u, {z} ); S.update_ref( u, 1. );
    if( form == 3 ) S.add_input( g, {z}, FFDom::LGL, 4 ); else S.add_input( g, {z} );
    bool const lin = form < 2;
    S.update_ref( g, [z,lin]( OCFESLV::t_Coord const& c ){ return lin? 1. + c.at( z ): 1. + c.at( z )*c.at( z ); } );
    switch( form ){
      case 0: S.add_equation( OpP( g*u, z ), {z}, { FFDom::ALL - FFDom::LB }, io ); S.add_equation( u - 1., {z}, { FFDom::LB }, ib ); break;
      case 1: S.add_equation( g*OpP( u, z ) + u*OpP( g, z ), {z}, { FFDom::ALL - FFDom::LB }, io ); S.add_equation( u - 1., {z}, { FFDom::LB }, ib ); break;
      case 2: case 3: S.add_equation( u - OpP( g, z ), {z}, { FFDom::ALL }, io ); break;
      case 4: S.add_equation( u - z, {z}, { FFDom::ALL }, io ); S.add_output( OpE( OpP( g, z ), z, .5 ) ); break;
      case 5: S.add_equation( u - OpP( g, {{z,2}} ), {z}, { FFDom::ALL }, io ); break;
      case 6: S.add_equation( u - OpP( sqr( g ), z ), {z}, { FFDom::ALL }, io ); break;
    }
    double val = -1.;
    if( !solved( S, u, z, form < 2? 1.: .5, val ) ){ std::cout << "    " << nmz[form] << ": setup or solve failed\n"; ++n_fail; continue; }
    check( nmz[form], val, wantz[form], tolz[form] );
  }
  // along t: x' = OpP( g, t ), x(0) = 0, g = sin 3t on its own nodes -- 5 per element, or one (piecewise constant)
  for( int form = 0; form < 3; ++form ){
    FFGraph G; OCFESLV S( &G );
    FFVar t = G.add_var( "t" ), x = G.add_var( "x" ), g = G.add_var( "g" );
    S.add_domain( t, FFDom( 0., 1., 4, FFDom::LGR, 5 ) ); S.set_evolution_domain( t );
    S.add_state( x, {t} ); S.update_ref( x, 0. );
    S.add_input( g, {t}, FFDom::LGL, form == 2? 1: 5 );
    S.update_ref( g, [t]( OCFESLV::t_Coord const& c ){ return std::sin( 3.*c.at( t ) ); } );
    S.add_equation( OpP( x, t ) - OpP( g, t ), {t}, { FFDom::ALL - FFDom::LB }, io ); S.add_equation( x, {t}, { FFDom::LB }, ii );
    S.options.SOLVE.MARCHING = ( form == 1 );
    char const* nmt[3] = { "x' = OpP( g, t ), monolithic: x(1) = g(1) - g(0)", "... marching", "... g piecewise constant: 0, its derivative on each element" };
    double val = -1.;
    if( !solved( S, x, t, 1., val ) ){ std::cout << "    " << nmt[form] << ": setup or solve failed\n"; ++n_fail; continue; }
    check( nmt[form], val, form == 2? 0.: std::sin( 3. ), 1e-8 );
  }
  // a constraint that reads g(t), reduced from index 2: x' = v, 0 = x - g(t)  ->  x = g, v = g'
  for( int form = 0; form < 2; ++form ){
    FFGraph G; OCFESLV S( &G );
    FFVar t = G.add_var( "t" ), x = G.add_var( "x" ), v = G.add_var( "v" ), g = G.add_var( "g" );
    S.add_domain( t, FFDom( 0., 1., 4, FFDom::LGR, 5 ) ); S.set_evolution_domain( t );
    S.add_state( x, {t} ); S.update_ref( x, 0. ); S.add_state( v, {t} ); S.update_ref( v, 3. );
    S.add_input( g, {t}, FFDom::LGL, 5 );
    S.update_ref( g, [t]( OCFESLV::t_Coord const& c ){ return std::sin( 3.*c.at( t ) ); } );
    S.add_equation( OpP( x, t ) - v, {t}, { FFDom::ALL - FFDom::LB }, io );
    S.add_equation( x - g, {t}, { FFDom::ALL }, io );
    S.add_equation( x, {t}, { FFDom::LB }, ii );
    S.options.REDUCE.DUMMY_DERIV = ( form == 1 );
    double xv = -1., vv = 0.;
    char const* nmr[2] = { "x' = v, 0 = x - g(t), substitution: x(1) = g(1)", "... dummy derivatives" };
    if( !solved( S, x, t, 1., xv ) ){ std::cout << "    " << nmr[form] << ": setup or solve failed\n"; n_fail += 2; continue; }
    OCFESLV::t_Coord c;  c[t] = 1.;  vv = S.eval_solution( v, c );
    check( nmr[form], xv, std::sin( 3. ), 1e-9 );
    check( "... v(1) = g'(1), the derivative of g's interpolant", vv, 3.*std::cos( 3. ), 2e-3 );
  }
  std::cout << "  (e): " << n_pass << " passed, " << n_fail << " failed\n";
}

// (f) an input on more nodes than the state
static void finer_inputs()
{
  std::cout << "\n(f) an input on more nodes than the state: the row is written on the row's nodes\n";
  FFPartial OpP; FFEval OpE; FFIntegral OpI;
  OCFESLV::EqnOptions const io( OCFESLV::EqnRole::INTERIOR, 0 ), ib( OCFESLV::EqnRole::BOUNDARY, 0 ), ii( OCFESLV::EqnRole::INITIAL, 0 );
  // x' = -x + w(t), x(0) = 0, w = t^2: x(1) = 1 - 2/e.  x on 5 Radau nodes; w on 7 of its own, or on the states'
  double xs[4] = { -1., -1., -1., -1. };
  for( int form = 0; form < 4; ++form ){
    FFGraph G; OCFESLV S( &G );
    FFVar t = G.add_var( "t" ), x = G.add_var( "x" ), w = G.add_var( "w" );
    S.add_domain( t, FFDom( 0., 1., 4, FFDom::LGR, 5 ) ); S.set_evolution_domain( t );
    S.add_state( x, {t} ); S.update_ref( x, 0. );
    if( form < 2 ) S.add_input( w, {t}, FFDom::LGL, 7 ); else S.add_input( w, {t} );
    S.update_ref( w, [t]( OCFESLV::t_Coord const& c ){ return c.at( t )*c.at( t ); } );
    S.add_equation( OpP( x, t ) + x - w, {t}, { FFDom::ALL - FFDom::LB }, io ); S.add_equation( x, {t}, { FFDom::LB }, ii );
    S.options.DISPLAY_LEVEL = 0;  S.options.SOLVE.RES_TOL = 1e-13;  S.options.SOLVE.MARCHING = ( form & 1 );
    if( !S.setup() ){ std::cout << "    form " << form << ": setup failed\n"; continue; }
    std::vector<double> var, inp;  S.init( var, inp );
    if( !S.solve( var.data(), inp.data(), nullptr ).converged ) continue;
    OCFESLV::t_Coord c;  c[t] = 1.;  xs[form] = S.eval_solution( x, c );
  }
  check( "x' = -x + w, w = t^2 on 7 nodes (x on 5), monolithic: 1 - 2/e", xs[0], 1. - 2./std::exp( 1. ), 1e-6 );
  check( "... marching", xs[1], 1. - 2./std::exp( 1. ), 1e-6 );
  check( "... = w on the states' nodes (t^2 is exact on both), monolithic", xs[0], xs[2], 1e-12 );
  check( "... marching", xs[1], xs[3], 1e-12 );
  // a coefficient on more nodes than the field: u_t = ( w u_z )_z, w = 1 + z, u = 0 at both ends, u(0,z) = sin pi z
  double us[2] = { -1., -2. };
  for( int form = 0; form < 2; ++form ){
    FFGraph G; OCFESLV S( &G );
    FFVar t = G.add_var( "t" ), z = G.add_var( "z" ), u = G.add_var( "u" ), w = G.add_var( "w" );
    S.add_domain( t, FFDom( 0., .2, 2, FFDom::LGR, 3 ) ); S.add_domain( z, FFDom( 0., 1., 3, FFDom::LGL, 5 ) ); S.set_evolution_domain( t );
    S.add_state( u, {t,z} ); S.update_ref( u, .5 );
    if( form == 0 ) S.add_input( w, {z}, FFDom::LGL, 7 ); else S.add_input( w, {z} );
    S.update_ref( w, [z]( OCFESLV::t_Coord const& c ){ return 1. + c.at( z ); } );
    int const TI = FFDom::ALL - FFDom::LB, ZI = FFDom::ALL - FFDom::LB - FFDom::UB;
    S.add_equation( OpP( u, t ) - OpP( w*OpP( u, z ), z ), {t,z}, {TI, ZI}, io );
    S.add_equation( u, {t,z}, {TI, FFDom::LB}, ib ); S.add_equation( u, {t,z}, {TI, FFDom::UB}, ib );
    S.add_equation( u - sin( 3.14159265358979*z ), {t,z}, {FFDom::LB, FFDom::ALL}, ii );
    S.add_output( OpE( OpI( u, z ), t, .2 ) );
    S.options.DISPLAY_LEVEL = 0;  S.options.SOLVE.RES_TOL = 1e-12;
    if( !S.setup() ){ std::cout << "    coefficient form " << form << ": setup failed\n"; continue; }
    std::vector<double> var, inp;  S.init( var, inp );
    if( !S.solve( var.data(), inp.data(), nullptr ).converged ) continue;
    us[form] = S.val_function().at( 0 );
  }
  check( "u_t = ( w u_z )_z, w = 1 + z on 7 nodes (u on 5) = w on the states' nodes", us[0], us[1], 1e-10 );
  // as many nodes as the state, of another family: the row does not depend on the order it is written in
  double xo[3] = { -1., -2., -3. };
  for( int form = 0; form < 3; ++form ){
    FFGraph G; OCFESLV S( &G );
    FFVar t = G.add_var( "t" ), x = G.add_var( "x" ), w = G.add_var( "w" );
    S.add_domain( t, FFDom( 0., 1., 4, FFDom::LGR, 5 ) ); S.set_evolution_domain( t );
    S.add_state( x, {t} ); S.update_ref( x, 0. );
    if( form < 2 ) S.add_input( w, {t}, FFDom::LGL, 5 ); else S.add_input( w, {t} );
    S.update_ref( w, [t]( OCFESLV::t_Coord const& c ){ return c.at( t )*c.at( t ); } );
    S.add_equation( form == 1? w - x - OpP( x, t ): OpP( x, t ) + x - w, {t}, { FFDom::ALL - FFDom::LB }, io );
    S.add_equation( x, {t}, { FFDom::LB }, ii );
    S.options.DISPLAY_LEVEL = 0;  S.options.SOLVE.RES_TOL = 1e-13;
    if( !S.setup() ){ std::cout << "    order form " << form << ": setup failed\n"; continue; }
    std::vector<double> var, inp;  S.init( var, inp );
    if( !S.solve( var.data(), inp.data(), nullptr ).converged ) continue;
    OCFESLV::t_Coord c;  c[t] = 1.;  xo[form] = S.eval_solution( x, c );
  }
  check( "w on 5 Lobatto nodes (x on 5 Radau): the row written input first = state first", xo[1], xo[0], 1e-12 );
  check( "... = w on the states' nodes", xo[1], xo[2], 1e-12 );
  std::cout << "  (e) + (f): " << n_pass << " passed, " << n_fail << " failed\n";
}

int main()
{
  std::cout << "OCFESLV ** header: " << OCFESLV::HEADER_ID << "\n";
  FFGraph D; OCFESLV oc( &D );
  FFVar t; t.set( &D ); FFVar x; x.set( &D ); FFVar u; u.set( &D );
  oc.add_domain( t, FFDom( 0., 1., 4, FFDom::LGL, 3 ) );
  oc.add_state( x, { t } );
  oc.add_input( u, { t }, FFDom::LGR, 1 );          // piecewise-constant control on the same grid
  oc.add_equation( x - u, std::vector<FFVar>{ t }, std::vector<int>{} );
  oc.add_equation( x - 1., std::vector<FFVar>{ t }, std::vector<int>{ FFDom::LB }, OCFESLV::EqnOptions( OCFESLV::EqnRole::INITIAL, 0 ) );
  std::cout << "setup #1: " << oc.setup() << "\n";  report( "after setup #1", oc, u, x );
  std::cout << "setup #2: " << oc.setup() << "\n";  report( "after setup #2", oc, u, x );
  OCFESLV cp( oc );
  std::cout << "copy setup: " << cp.setup() << "\n"; report( "copy after setup", cp, u, x );
  oc.add_domain( t, FFDom( 0., 1., 2, FFDom::LGL, 5 ) );   // redeclared coarser, higher order
  std::cout << "setup #3: " << oc.setup() << "\n";  report( "after domain redeclared", oc, u, x );
  derivatives_of_inputs();
  finer_inputs();
  return n_fail? 1: 0;
}

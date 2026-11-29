// DAESLV_icblocks -- the consistent-initialisation systems solved by their BLOCK LOWER-TRIANGULAR form
// (INITIAL.DECOMPOSITION = BLOCK_TRIANGULAR, ODESLV and DAESLV; 26 Nov 2026 -- the default since 28 Nov 2026).
// =====================================================================================================
// The system at the start, at a stop and at a transition is decomposed at SETUP (FFBLOCK::block_triangular: HSL
// MC21+MC13, or SuiteSparse BTF): its diagonal blocks are grouped in LEVELS -- a block's level is one more than the
// highest level of a block it reads -- and at each solve the levels are solved in order, each by its own Newton
// iteration with the levels before it fixed, then the whole system (the polish to the integrator's weights, and
// the acceptance test).  Measured before it was built: the structure across the corpus (all or nearly all 1x1
// blocks under the method of lines; DAESLV_mol's 5998 unknowns are 5998 blocks), and the one stall of the corpus --
// DAESLV_molburger_move (F) -- solved level by level with the line search on.
//   (A) an index-1 DAE with a nonlinear algebraic pair:  x' = -x + y,  0 = y + z^3 - x,  0 = z - y/2 - 0.1,  x(0) = p,
//       on [0,2] in 4 elements (3 stops): the start system's form (3 blocks, 3 levels, the largest 2); the states at
//       the stage times, the output and its forward and adjoint gradients equal to the monolithic solve's (to 1e-8:
//       the two consistent points agree to the corrector's tolerance, not to round-off);
//   (B) the same with a transition x(1+) = 2 x(1-): the same equality across the stop that carries it;
//   (C) an ODE with IMPLICIT initial rows, x0 + x1^3 = 2, x0 = x1 (ODESLV): 3 blocks in 2 levels, the exact solution;
//   (D) a level that fails (the corrector allowed one iteration from a seed far from the algebraic pair): the failure
//       names the level and its unknowns;
//   (E) the default is BLOCK_TRIANGULAR (since 28 Nov 2026; every run of this driver sets the form it tests): with
//       the option not set, (A)'s and (C)'s decompositions are built at setup; MONOLITHIC builds none.
// THE SCALAR BLOCKS (26 Nov 2026) are solved without KINSOL: a row affine in its unknown -- FFInv, at setup: linear, or
// linear with a coefficient that reads other unknowns -- by one Newton step; any other by a safeguarded Newton iteration
// within its BOUNDS (FFModel::set_state_bounds, set_rate_bounds; none by default).  Measured first: 51 515 of the 51 517
// scalar blocks of 21 runs are affine.
//   (F) the scalar blocks of (A)'s start system and what FFInv says of them; x' = -x, 0 = w^2 - x, x(0) = 4 -- a scalar
//       with two roots: from the seed w = -1 the root is -2; within the bounds [0, 10] (a sign change across them: a
//       bracket) and within [0.5, inf) (a bracket found between two iterates) it is +2; within [3, 10], where there is
//       none, the failure names w;
//   (G) INITIAL.CHECK_BOUNDS (off by default): a solution outside the bounds the model asserts is a failure naming the
//       state or the rate -- the monolithic solve of (F) within [0, 10], a rate, ODESLV's explicit initial state;
//   (H) the declarations: one state, several with the same bounds, several with their own; the accessors; the resets;
//       a variable that is no state refused;
//   (I) the method of lines: a field's bounds hold at each of its nodes, and a violation names the field and the node.
// 28 Nov 2026, from the corpus sweep under CRONOS_IC_DECOMPOSITION:
//   (J) plain Newton (INITIAL.KIN.LINESEARCH off): a level's step is bounded as the whole system's would be, not by the
//       norm of its own unknowns -- a pair seeded at zero that moves by 70 was refused (KINSOL's bound: 1);
//   (K) a scalar at its root where its row's derivative vanishes (0 = w^2 - x at x = 0) is a rank-deficient root: said,
//       as the whole-system iteration says it when it factorises there (DAESLV_test2 (B)).  Where EVERY row is at its
//       root the whole-system solve factorises nothing and says nothing: printed, not asserted.
// 28 Nov 2026, from the cost of the default (DAESLV_molburger_elem: an initialisation by levels twice the whole solve's):
//   (L) the method of lines: the derivative of a level's scalar blocks is ONE tangent sweep of the residual
//       (OCFEMOL::tangent_residual through FFTanMOLRES) -- it was entries of the system's Jacobian, each evaluation of a
//       level's scalars a sweep of the residual's whole Jacobian.
// 29 Nov 2026, from the whole-system solve that ends an initialisation (three of its five residuals were repeats):
//   (M) BASE_KINSOL::solve evaluates a residual once at a point: its own test at the start, KINSOL's first evaluation and
//       the polish's restart ask at the same point, KINSOL and the acceptance test at the polished one.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include "daeslv_idas.hpp"
#include "odeslv_cvodes.hpp"

using namespace mc;

static int n_pass = 0, n_fail = 0;
static void check( std::string const& w, bool ok, double v = -1. )
{
  ok? ++n_pass: ++n_fail;
  std::cout << "  " << ( ok? "PASS": "FAIL" ) << "  " << w;
  if( v >= 0. ) std::cout << "   (" << std::scientific << std::setprecision( 2 ) << v << ")";
  std::cout << "\n";
}

struct DaeRes { bool setup = false, ok = false;  std::string why;  std::vector< std::vector<double> > X;  std::vector<double> F, Gf, Ga;
                BASE_DE::ICDecomposition D; };

// (A), (B), (D), (E): jump 1 adds the transition; far 1 seeds y at 50 and allows the corrector one iteration; set 0
// leaves INITIAL.DECOMPOSITION as the options declare it
static DaeRes dae( bool blocks, bool jump, bool far = false, bool set = true )
{
  DaeRes R;
  FFGraph G;  DAESLV_IDAS M;  M.set_dag( &G );
  FFPartial OpP;  FFEval OpE;
  FFVar t = G.add_var( "t" ), x = G.add_var( "x" ), y = G.add_var( "y" ), z = G.add_var( "z" ), p = G.add_var( "p" );
  int const TI = FFDom::ALL - FFDom::LB;
  auto io = FFModel::EqnOptions( FFModel::EqnRole::INTERIOR, 0 ), ii = FFModel::EqnOptions( FFModel::EqnRole::INITIAL, 0 );
  M.add_domain( t, FFDom( 0., 2., 4, FFDom::LGR, 3 ) );  M.set_evolution_domain( t );
  M.add_state( x, { t } );  M.add_state( y, { t } );  M.add_state( z, { t } );  M.add_input( p );
  M.update_ref( x, 1. );  M.update_ref( y, 0.5 );  M.update_ref( z, 0.3 );  M.update_ref( p, 1. );
  M.add_equation( OpP( x, t ) + x - y,         { t }, { TI }, io );
  M.add_equation( y + z*z*z - x,               { t }, { FFDom::ALL }, io );
  M.add_equation( z - 0.5*y - 0.1,             { t }, { FFDom::ALL }, io );
  M.add_equation( x - p,                       { t }, { FFDom::LB }, ii );
  if( jump ) M.add_transition( 2.*x, x, t, 1. );                 // 2 x(1-) = x(1+)
  M.add_output( OpE( x, t, 2. ) );
  M.options.SOLVE.RTOL = M.options.SOLVE.ATOL = 1e-10;
  M.options.SOLVE.RTOLS = M.options.SOLVE.ATOLS = M.options.SOLVE.RTOLB = M.options.SOLVE.ATOLB = 1e-10;
  M.options.DISPLAY_LEVEL = 0;  M.options.SOLVE.VERBOSE = 0;
  if( far ){ M.update_ref( y, 50. );  M.options.INITIAL.KIN.MAXIT = 1; }
  if( set ) M.options.INITIAL.DECOMPOSITION = blocks? BASE_IDAS::Options::t_Initial::BLOCK_TRIANGULAR: BASE_IDAS::Options::t_Initial::MONOLITHIC;
  R.setup = M.setup();
  if( !R.setup ){ R.why = M.extract_error();  return R; }
  R.D = M.ic_decomposition();
  std::vector<double> const P{ 1.3 };
  if( M.solve( P ) != DAESLV_IDAS::NORMAL ){ R.why = M.extract_error();  return R; }
  R.X = M.val_state();  R.F = M.val_function();
  if( M.solve_fsens( P ) != DAESLV_IDAS::NORMAL ){ R.why = "fsens: " + M.extract_error();  return R; }
  R.Gf = M.val_function_gradient().at( 0 );
  if( M.solve_asens( P ) != DAESLV_IDAS::NORMAL ){ R.why = "asens: " + M.extract_error();  return R; }
  R.Ga = M.val_function_gradient().at( 0 );
  R.ok = true;
  return R;
}

static double diff( DaeRes const& a, DaeRes const& b )
{
  if( !a.ok || !b.ok || a.X.size() != b.X.size() ) return 9.;
  double d = 0.;
  for( size_t k = 0; k < a.X.size(); ++k ) for( size_t i = 0; i < a.X[k].size() && i < b.X[k].size(); ++i ) d = std::max( d, std::fabs( a.X[k][i] - b.X[k][i] ) );
  for( size_t i = 0; i < a.F.size(); ++i ) d = std::max( d, std::fabs( a.F[i] - b.F[i] ) );
  for( size_t i = 0; i < a.Gf.size(); ++i ) d = std::max( d, std::fabs( a.Gf[i] - b.Gf[i] ) );
  for( size_t i = 0; i < a.Ga.size(); ++i ) d = std::max( d, std::fabs( a.Ga[i] - b.Ga[i] ) );
  return d;
}

int main()
{
  std::cout << "(A) x' = -x + y, 0 = y + z^3 - x, 0 = z - y/2 - 0.1, x(0) = p: 4 elements on [0,2], 3 stops\n";
  { DaeRes const M = dae( false, false ), B = dae( true, false );
    std::cout << "    the start system: " << B.D.unknowns << " unknowns, " << B.D.blocks << " blocks in " << B.D.levels << " levels, the largest "
              << B.D.largest << ";  x(2) = " << std::setprecision( 12 ) << ( B.ok? B.F[0]: 0. ) << ( B.ok? "": "  " + B.why ) << "\n";
    check( "the start system's block-triangular form, built at setup: x, then the algebraic pair (y, z), then dx/dt -- 3 blocks, 3 levels, the largest 2",
           B.setup && B.D.unknowns == 4 && B.D.blocks == 3 && B.D.levels == 3 && B.D.largest == 2 );
    check( "the states at the stage times, x(2) and its forward and adjoint gradients: the monolithic solve's, to 1e-8", diff( M, B ) < 1e-8, diff( M, B ) ); }

  std::cout << "(B) the same with a transition x(1+) = 2 x(1-)\n";
  { DaeRes const M = dae( false, true ), B = dae( true, true );
    std::cout << "    x(2) = " << std::setprecision( 12 ) << ( B.ok? B.F[0]: 0. ) << ( B.ok? "": "  " + B.why ) << "\n";
    check( "across the stop that carries the transition: the monolithic solve's values and gradients, to 1e-8", diff( M, B ) < 1e-8, diff( M, B ) ); }

  std::cout << "(C) ODESLV, implicit initial rows x0 + x1^3 = 2, x0 = x1;  x0' = -x0, x1' = -2 x1\n";
  BASE_DE::ICDecomposition Cdef;                                   // (E): the option not set
  for( int form : { 0, 1, 2 } ){
    bool const blocks = form == 1;
    FFGraph G;  ODESLV_CVODES I;  I.set_dag( &G );
    FFPartial OpP;  FFEval OpE;
    FFVar t = G.add_var( "t" ), x0 = G.add_var( "x0" ), x1 = G.add_var( "x1" );
    int const TI = FFDom::ALL - FFDom::LB;
    auto io = FFModel::EqnOptions( FFModel::EqnRole::INTERIOR, 0 ), ii = FFModel::EqnOptions( FFModel::EqnRole::INITIAL, 0 );
    I.add_domain( t, FFDom( 0., 1., 1, FFDom::LGR, 4 ) );  I.set_evolution_domain( t );
    I.add_state( x0, { t } );  I.add_state( x1, { t } );  I.update_ref( x0, 0.5 );  I.update_ref( x1, 0.5 );
    I.add_equation( OpP( x0, t ) + x0,     { t }, { TI }, io );
    I.add_equation( OpP( x1, t ) + 2.*x1,  { t }, { TI }, io );
    I.add_equation( x0 + x1*x1*x1 - 2.,    { t }, { FFDom::LB }, ii );
    I.add_equation( x0 - x1,               { t }, { FFDom::LB }, ii );
    I.add_output( OpE( x0, t, 1. ) );  I.add_output( OpE( x1, t, 1. ) );
    I.options.SOLVE.RTOL = I.options.SOLVE.ATOL = 1e-11;  I.options.DISPLAY_LEVEL = 0;  I.options.SOLVE.VERBOSE = 0;
    if( form < 2 ) I.options.INITIAL.DECOMPOSITION = blocks? ODESLV_CVODES::Options::t_Initial::BLOCK_TRIANGULAR: ODESLV_CVODES::Options::t_Initial::MONOLITHIC;
    bool const ok = I.setup() && I.solve( std::vector<double>{} ) == ODESLV_CVODES::NORMAL;
    auto const D = I.ic_decomposition();
    if( form == 2 ){ Cdef = D;  continue; }
    double const e = ok? std::max( std::fabs( I.val_function().at( 0 ) - std::exp( -1. ) ), std::fabs( I.val_function().at( 1 ) - std::exp( -2. ) ) ): 9.;
    std::cout << "    " << ( blocks? "BLOCK_TRIANGULAR": "MONOLITHIC      " ) << ": " << D.blocks << " blocks in " << D.levels << " levels (largest " << D.largest
              << ");  max error at t = 1: " << std::scientific << std::setprecision( 2 ) << e << ( ok? "": "  " + I.extract_error() ) << "\n";
    if( blocks ){
      check( "ODESLV: (x0, x1) one block, then dx0/dt and dx1/dt in one level -- 3 blocks, 2 levels, the largest 2", D.blocks == 3 && D.levels == 2 && D.largest == 2 );
      check( "... and the exact solution, to 1e-9", e < 1e-9, e ); }
    else check( "MONOLITHIC builds no decomposition at setup", D.blocks == 0 && D.levels == 0 && ok && e < 1e-9 );
  }

  std::cout << "(D) the algebraic pair seeded at y = 50, the corrector allowed one iteration\n";
  { DaeRes const B = dae( true, false, true ), M = dae( false, false, true );
    std::cout << "    BLOCK_TRIANGULAR: " << B.why.substr( 0, 260 ) << "\n    MONOLITHIC:       " << M.why.substr( 0, 160 ) << "\n";
    check( "the failure names the level of the block-triangular form, its unknowns, and the option that solves the system as one", !B.ok && B.why.find( "level 2 of 3" ) != std::string::npos
           && B.why.find( "2 unknown(s):" ) != std::string::npos && B.why.find( " y" ) != std::string::npos && B.why.find( " z" ) != std::string::npos
           && B.why.find( "INITIAL.DECOMPOSITION = MONOLITHIC" ) != std::string::npos ); }

  std::cout << "(E) the default: INITIAL.DECOMPOSITION not set\n";
  { DaeRes const N = dae( true, false, false, false ), B = dae( true, false );
    std::cout << "    DAESLV, (A): " << N.D.blocks << " blocks in " << N.D.levels << " levels (largest " << N.D.largest << ");  ODESLV, (C): " << Cdef.blocks << " blocks in "
              << Cdef.levels << " levels (largest " << Cdef.largest << ")\n";
    check( "DAESLV: the decomposition of (A) is built at setup, and the run is BLOCK_TRIANGULAR's to the bit",
           N.setup && N.D.blocks == 3 && N.D.levels == 3 && N.D.largest == 2 && diff( N, B ) == 0., diff( N, B ) );
    check( "ODESLV: the decomposition of (C) is built at setup", Cdef.blocks == 3 && Cdef.levels == 2 && Cdef.largest == 2 ); }

  double const INF = std::numeric_limits<double>::infinity();
  // x' = -x, 0 = w^2 - x, x(0) = 4: w(0) from the seed, within [lo, up] if given; mode 0 by blocks, 1 monolithic, 2 CHECK_BOUNDS too
  struct Root { bool setup = false, ok = false;  std::string why;  double w0 = 0.;  BASE_DE::ICDecomposition D; };
  auto root = [&]( double seed, bool bounded, double lo, double up, int mode = 0, bool rate = false ){
    Root R;
    FFGraph G;  DAESLV_IDAS M;  M.set_dag( &G );
    FFPartial OpP;
    FFVar t = G.add_var( "t" ), x = G.add_var( "x" ), w = G.add_var( "w" );
    int const TI = FFDom::ALL - FFDom::LB;
    auto io = FFModel::EqnOptions( FFModel::EqnRole::INTERIOR, 0 ), ii = FFModel::EqnOptions( FFModel::EqnRole::INITIAL, 0 );
    M.add_domain( t, FFDom( 0., 1., 1, FFDom::LGR, 3 ) );  M.set_evolution_domain( t );
    M.add_state( x, { t } );  M.add_state( w, { t } );  M.update_ref( x, 4. );  M.update_ref( w, seed );
    M.add_equation( OpP( x, t ) + x, { t }, { TI }, io );
    M.add_equation( w*w - x,         { t }, { FFDom::ALL }, io );
    M.add_equation( x - 4.,          { t }, { FFDom::LB }, ii );
    if( bounded ) M.set_state_bounds( w, lo, up );
    if( rate ) M.set_rate_bounds( x, 0., INF );
    M.options.SOLVE.RTOL = M.options.SOLVE.ATOL = 1e-10;  M.options.DISPLAY_LEVEL = 0;  M.options.SOLVE.VERBOSE = 0;
    M.options.INITIAL.DECOMPOSITION = mode == 0? BASE_IDAS::Options::t_Initial::BLOCK_TRIANGULAR: BASE_IDAS::Options::t_Initial::MONOLITHIC;
    if( mode == 2 ) M.options.INITIAL.CHECK_BOUNDS = true;
    R.setup = M.setup();
    if( !R.setup ){ R.why = M.extract_error();  return R; }
    R.D = M.ic_decomposition();
    if( M.solve( std::vector<double>{} ) != DAESLV_IDAS::NORMAL ){ R.why = M.extract_error();  return R; }
    R.w0 = M.val_state().front().at( 1 );  R.ok = true;
    return R; };

  std::cout << "(F) the scalar blocks: one Newton step where the row is affine in its unknown, within its bounds otherwise\n";
  { DaeRes const A = dae( true, false );
    std::cout << "    (A)'s start system: " << A.D.scalars << " scalar blocks, " << A.D.affine << " affine in their unknown (FFInv, at setup)\n";
    check( "(A)'s start system: x and dx/dt are scalar blocks, both affine in their unknown", A.D.scalars == 2 && A.D.affine == 2 );
    Root const N = root( -1., false, 0., 0. ), B = root( -1., true, 0., 10. ), H = root( -1., true, 0.5, INF ), X = root( -1., true, 3., 10. );
    std::cout << "    0 = w^2 - x, x = 4, from the seed w = -1: " << N.D.scalars << " scalar blocks, " << N.D.affine << " affine;  no bounds: w = " << std::setprecision( 12 ) << N.w0
              << ";  within [0, 10]: " << B.w0 << ";  within [0.5, inf): " << H.w0 << "\n    within [3, 10]: " << ( X.ok? "solved": X.why.substr( 0, 230 ) ) << "\n";
    check( "a scalar that is not affine in its unknown: 3 scalar blocks, 2 affine; with no bounds the root nearest the seed, w = -2",
           N.ok && N.D.scalars == 3 && N.D.affine == 2 && std::fabs( N.w0 + 2. ) < 1e-9 );
    check( "within the bounds [0, 10] -- a sign change across them brackets the root: w = +2 from the same seed", B.ok && std::fabs( B.w0 - 2. ) < 1e-9 );
    check( "within [0.5, inf) -- no bracket at the start, one found between two iterates: w = +2", H.ok && std::fabs( H.w0 - 2. ) < 1e-9 );
    check( "within [3, 10], where there is no root: the failure names the scalar block's unknown and its bound",
           !X.ok && X.why.find( "a scalar block: w = 3" ) != std::string::npos && X.why.find( "bound" ) != std::string::npos ); }

  std::cout << "(G) INITIAL.CHECK_BOUNDS: a solution outside the bounds the model asserts is a failure, named\n";
  { Root const off = root( -1., true, 0., 10., 1 ), on = root( -1., true, 0., 10., 2 ), rt = root( 1., false, 0., 0., 2, true );
    std::cout << "    monolithic, w within [0, 10], seed -1: CHECK_BOUNDS off: w = " << off.w0 << ";  on: " << on.why.substr( 0, 160 )
              << "\n    the rate of x within [0, inf): " << rt.why.substr( 0, 160 ) << "\n";
    check( "off (CHECK_BOUNDS's default): the monolithic solve does not read the bounds, w = -2", off.ok && std::fabs( off.w0 + 2. ) < 1e-9 );
    check( "on: the failure names the state, its value and its bounds", !on.ok && on.why.find( "the state w = -2" ) != std::string::npos
           && on.why.find( "outside its bounds [0, 10]" ) != std::string::npos && on.why.find( "CHECK_BOUNDS" ) != std::string::npos );
    check( "... and a rate outside its bounds: dx/dt(0) = -4 against [0, inf)", !rt.ok && rt.why.find( "the rate of x = -4" ) != std::string::npos );
    bool st[2] = { false, false };
    for( int c = 0; c < 2; ++c ){
      FFGraph G;  ODESLV_CVODES I;  I.set_dag( &G );  FFPartial OpP;  FFEval OpE;
      FFVar t = G.add_var( "t" ), x = G.add_var( "x" );
      I.add_domain( t, FFDom( 0., 1., 1, FFDom::LGR, 4 ) );  I.set_evolution_domain( t );
      I.add_state( x, { t } );  I.update_ref( x, 1. );
      I.add_equation( OpP( x, t ) + x, { t }, { FFDom::ALL - FFDom::LB }, FFModel::EqnOptions( FFModel::EqnRole::INTERIOR, 0 ) );
      I.add_equation( x - 1.,          { t }, { FFDom::LB }, FFModel::EqnOptions( FFModel::EqnRole::INITIAL, 0 ) );
      I.add_output( OpE( x, t, 1. ) );
      I.set_state_bounds( x, 2., 3. );
      I.options.DISPLAY_LEVEL = 0;  I.options.SOLVE.VERBOSE = 0;  I.options.INITIAL.CHECK_BOUNDS = c == 1;
      std::ostringstream os;  auto* old = std::cerr.rdbuf( os.rdbuf() );
      st[c] = I.setup() && I.solve( std::vector<double>{} ) == ODESLV_CVODES::NORMAL;
      std::cerr.rdbuf( old );
      if( c ) std::cout << "    ODESLV, x(0) = 1 against [2, 3]: " << os.str().substr( 0, 150 );
    }
    check( "ODESLV's explicit initial state: integrated when off, refused when on", st[0] && !st[1] ); }

  std::cout << "(H) the declarations\n";
  { FFGraph G;  DAESLV_IDAS M;  M.set_dag( &G );
    FFVar t = G.add_var( "t" ), a = G.add_var( "a" ), b = G.add_var( "b" ), c = G.add_var( "c" ), p = G.add_var( "p" );
    M.add_domain( t, FFDom( 0., 1., 1, FFDom::LGR, 3 ) );  M.set_evolution_domain( t );
    M.add_state( a, { t } );  M.add_state( b, { t } );  M.add_state( c, { t } );  M.add_input( p );
    auto none = M.state_bounds( a );
    M.set_state_bounds( a, -1., 1. );
    M.set_state_bounds( std::vector<FFVar>{ b, c }, 0., 5. );
    M.set_rate_bounds( std::vector<FFVar>{ a, b }, std::vector<double>{ -2., -3. }, std::vector<double>{ 2., INF } );
    bool const set = M.state_bounds( a ) == std::make_pair( -1., 1. ) && M.state_bounds( b ) == std::make_pair( 0., 5. ) && M.state_bounds( c ) == std::make_pair( 0., 5. )
                  && M.rate_bounds( a ) == std::make_pair( -2., 2. ) && M.rate_bounds( b ) == std::make_pair( -3., INF ) && M.rate_bounds( c ) == std::make_pair( -INF, INF );
    check( "no bounds by default; one state, several with the same bounds, several with their own; states and rates", none == std::make_pair( -INF, INF ) && set );
    bool thrown = false, thrown2 = false, thrown3 = false;
    try{ M.set_state_bounds( p, 0., 1. ); } catch( ... ){ thrown = true; }
    try{ M.set_state_bounds( a, 1., 0. ); } catch( ... ){ thrown2 = true; }
    try{ M.set_rate_bounds( std::vector<FFVar>{ a, b }, std::vector<double>{ 0. }, std::vector<double>{ 1., 2. } ); } catch( ... ){ thrown3 = true; }
    check( "refused: a variable that is no state, lo > up, a pair missing", thrown && thrown2 && thrown3 );
    M.reset_state_bounds();  M.reset_rate_bounds();
    check( "reset_state_bounds, reset_rate_bounds: none left", M.state_bounds( a ) == std::make_pair( -INF, INF ) && M.rate_bounds( a ) == std::make_pair( -INF, INF ) ); }

  std::cout << "(I) the method of lines: u_t = u_zz on (0,1), zero flux at both ends, u(0,z) = 2, u within [0, 1]\n";
  { std::string why[2];  bool ok[2] = { false, false };
    for( int c = 0; c < 2; ++c ){
      FFGraph G;  DAESLV_IDAS M;  M.set_dag( &G );  FFPartial OpP;
      FFVar t = G.add_var( "t" ), z = G.add_var( "z" ), u = G.add_var( "u" );
      int const ALL = FFDom::ALL, LB = FFDom::LB, UB = FFDom::UB;
      M.add_domain( t, FFDom( 0., 0.1, 1, FFDom::LGR, 2 ) );  M.add_domain( z, FFDom( 0., 1., 2, FFDom::LGL, 4 ) );  M.set_evolution_domain( t );
      M.add_state( u, { t, z } );  M.update_ref( u, 2. );
      M.add_equation( OpP( u, t ) - OpP( u, { { z, 2 } } ), { t, z }, { ALL-LB, ALL-LB-UB }, FFModel::EqnRole::INTERIOR );
      M.add_equation( u - 2.,      { t, z }, { LB, ALL },    FFModel::EqnRole::INITIAL );
      M.add_equation( OpP( u, z ), { t, z }, { ALL-LB, LB }, FFModel::EqnRole::BOUNDARY );
      M.add_equation( OpP( u, z ), { t, z }, { ALL-LB, UB }, FFModel::EqnRole::BOUNDARY );
      M.set_state_bounds( u, 0., 1. );
      M.options.INTERFACE.IMPOSITION = OCFEMOL::Options::IC_STRONG;
      M.options.DISPLAY_LEVEL = 0;  M.options.SOLVE.VERBOSE = 0;  M.options.INITIAL.CHECK_BOUNDS = c == 1;
      std::ostringstream os;  auto* old = std::cerr.rdbuf( os.rdbuf() );
      ok[c] = M.setup() && M.solve( std::vector<double>{} ) == DAESLV_IDAS::NORMAL;
      std::cerr.rdbuf( old );
      why[c] = M.extract_error();
    }
    std::cout << "    CHECK_BOUNDS on: " << why[1].substr( 0, 200 ) << "\n";
    check( "a field's bounds hold at each of its nodes: integrated when the check is off, refused when on", ok[0] && !ok[1] );
    check( "... and the violation names the field and the node", why[1].find( "the state u(z = " ) != std::string::npos && why[1].find( "outside its bounds [0, 1]" ) != std::string::npos ); }

  // x' = -x, x(0) = x0;  mode 0: 0 = y + z - 100, 0 = y - z (a pair, seeded at zero);  mode 1: 0 = w^2 - x (a scalar)
  struct Ic { bool setup = false;  BASE_KINSOL::Report R;  std::vector<double> y; };
  auto ic = [&]( int mode, bool blocks, bool linesearch, double x0, double wseed = 0. ){
    Ic O;
    FFGraph G;  DAESLV_IDAS M;  M.set_dag( &G );
    FFPartial OpP;
    FFVar t = G.add_var( "t" ), x = G.add_var( "x" ), y = G.add_var( "y" ), z = G.add_var( "z" ), w = G.add_var( "w" );
    int const TI = FFDom::ALL - FFDom::LB;
    auto io = FFModel::EqnOptions( FFModel::EqnRole::INTERIOR, 0 ), ii = FFModel::EqnOptions( FFModel::EqnRole::INITIAL, 0 );
    M.add_domain( t, FFDom( 0., 1., 1, FFDom::LGR, 3 ) );  M.set_evolution_domain( t );
    M.add_state( x, { t } );  M.update_ref( x, x0 );
    M.add_equation( OpP( x, t ) + x, { t }, { TI }, io );
    M.add_equation( x - x0,          { t }, { FFDom::LB }, ii );
    if( mode == 0 ){
      M.add_state( y, { t } );  M.add_state( z, { t } );  M.update_ref( y, 0. );  M.update_ref( z, 0. );
      M.add_equation( y + z - 100., { t }, { FFDom::ALL }, io );
      M.add_equation( y - z,        { t }, { FFDom::ALL }, io ); }
    else{
      M.add_state( w, { t } );  M.update_ref( w, wseed );
      M.add_equation( w*w - x, { t }, { FFDom::ALL }, io ); }
    M.options.DISPLAY_LEVEL = 0;  M.options.SOLVE.VERBOSE = 0;  M.options.INITIAL.KIN.LINESEARCH = linesearch;
    M.options.INITIAL.DECOMPOSITION = blocks? BASE_IDAS::Options::t_Initial::BLOCK_TRIANGULAR: BASE_IDAS::Options::t_Initial::MONOLITHIC;
    O.setup = M.setup();
    if( !O.setup ) return O;
    std::vector<double> yp;
    O.R = M.solve_ic( O.y, yp );
    return O; };

  std::cout << "(J) plain Newton: x(0) = 1, 0 = y + z - 100, 0 = y - z, the pair seeded at zero\n";
  { Ic const B = ic( 0, true, false, 1. ), M = ic( 0, false, false, 1. );
    std::cout << "    BLOCK_TRIANGULAR: " << B.R.message.substr( 0, 150 ) << ( B.y.size() > 2? ";  y = " + std::to_string( B.y[1] ): std::string() )
              << "\n    MONOLITHIC:       " << M.R.message.substr( 0, 150 ) << "\n";
    check( "the whole system converges under plain Newton (its step bound: 1000 times the norm of the iterate)", M.setup && M.R.status == BASE_KINSOL::OK );
    check( "... and so does the level of the pair: y = z = 50 (its bound was 1, the norm of its own unknowns being zero: refused)",
           B.setup && B.R.status == BASE_KINSOL::OK && B.y.size() == 3 && std::fabs( B.y[1] - 50. ) < 1e-9 && std::fabs( B.y[2] - 50. ) < 1e-9 ); }

  std::cout << "(K) a rank-deficient root: x(0) = 0, 0 = w^2 - x, w seeded at zero\n";
  { Ic const B = ic( 1, true, true, 0. ), R = ic( 1, true, true, 4., 1. ), W = ic( 1, false, true, 0. );
    std::cout << "    x(0) = 0: " << B.R.message.substr( 0, 200 ) << "\n    x(0) = 4, w seeded at 1: " << R.R.message.substr( 0, 80 )
              << "\n    (MONOLITHIC at x(0) = 0, every row at its root, nothing factorised: " << W.R.message.substr( 0, 80 ) << ")\n";
    check( "w at its root with a zero derivative: reported RANK_DEFICIENT, naming w", B.setup && B.R.status == BASE_KINSOL::RANK_DEFICIENT
           && B.R.message.find( "w = 0" ) != std::string::npos && B.R.message.find( "SINGULAR" ) != std::string::npos );
    check( "... and not where the root is simple (x(0) = 4, w = 2): converged", R.setup && R.R.status == BASE_KINSOL::OK ); }

  std::cout << "(L) the method of lines: u_t = u_zz - u^2 on (0,1), u(0,z) = 2 -- what the start costs; one element with u = 2 at z = 0\n"
            << "    and zero flux at z = 1, then four elements with zero flux at both ends\n";
  { struct Mol { bool ok = false;  BASE_KINSOL::Report R;  std::vector<double> y, yp;  OCFEMOL::t_Sweeps sw;  size_t scalars = 0, unknowns = 0; };
    auto mol = [&]( bool blocks, int nel ){
      Mol O;
      FFGraph G;  DAESLV_IDAS M;  M.set_dag( &G );  FFPartial OpP;
      FFVar t = G.add_var( "t" ), z = G.add_var( "z" ), u = G.add_var( "u" );
      int const ALL = FFDom::ALL, LB = FFDom::LB, UB = FFDom::UB;
      M.add_domain( t, FFDom( 0., 0.1, 1, FFDom::LGR, 2 ) );  M.add_domain( z, FFDom( 0., 1., nel, FFDom::LGL, 5 ) );  M.set_evolution_domain( t );
      M.add_state( u, { t, z } );  M.update_ref( u, 1. );
      M.add_equation( OpP( u, t ) - OpP( u, { { z, 2 } } ) + u*u, { t, z }, { ALL-LB, ALL-LB-UB }, FFModel::EqnRole::INTERIOR );
      M.add_equation( u - 2.,      { t, z }, { LB, ALL },    FFModel::EqnRole::INITIAL );
      M.add_equation( nel == 1? u - 2.: OpP( u, z ), { t, z }, { ALL-LB, LB }, FFModel::EqnRole::BOUNDARY );
      M.add_equation( OpP( u, z ), { t, z }, { ALL-LB, UB }, FFModel::EqnRole::BOUNDARY );
      M.options.INTERFACE.IMPOSITION = OCFEMOL::Options::IC_STRONG;
      M.options.DISPLAY_LEVEL = 0;  M.options.SOLVE.VERBOSE = 0;
      M.options.INITIAL.DECOMPOSITION = blocks? BASE_IDAS::Options::t_Initial::BLOCK_TRIANGULAR: BASE_IDAS::Options::t_Initial::MONOLITHIC;
      if( !M.setup() || !M.semidiscrete_model() ) return O;
      O.scalars = M.ic_decomposition().scalars;  O.unknowns = M.ic_decomposition().unknowns;
      M.semidiscrete_model()->reset_sweeps();
      O.R = M.solve_ic( O.y, O.yp );
      O.sw = M.semidiscrete_model()->sweeps();
      O.ok = true;
      return O; };
    for( int nel : { 1, 4 } ){
    Mol const B = mol( true, nel ), W = mol( false, nel );
    double d = 0.;
    if( B.ok && W.ok && B.y.size() == W.y.size() && B.yp.size() == W.yp.size() ){
      for( size_t i = 0; i < B.y.size(); ++i )  d = std::max( d, std::fabs( B.y[i] - W.y[i] ) );
      for( size_t i = 0; i < B.yp.size(); ++i ) d = std::max( d, std::fabs( B.yp[i] - W.yp[i] ) ); }
    else d = 1.;
    std::cout << "    " << nel << ( nel == 1? " element": " elements" ) << ", by levels (" << B.scalars << " scalar blocks of " << B.unknowns << " unknowns): " << B.sw.residual << " residual, " << B.sw.tangent
              << " tangent, " << B.sw.jacobian << " Jacobian sweeps;  as one system: " << W.sw.residual << " residual, " << W.sw.tangent << " tangent, "
              << W.sw.jacobian << " Jacobian sweeps;  the two points differ by " << d << "\n";
    // the Jacobian sweeps left by levels are the Newton iterations' (a level's larger blocks, the whole system at the end)
    check( nel == 1? "every block a scalar: their derivatives are tangent sweeps -- no more Jacobian sweeps by levels than as one system"
                   : "a block of six among the scalars: likewise",
           B.ok && B.R.status == BASE_KINSOL::OK && ( nel == 1? B.scalars == B.unknowns: B.scalars < B.unknowns )
           && B.sw.tangent > 0 && B.sw.jacobian <= W.sw.jacobian );
    check( "... and the point is the whole-system solve's, which sweeps the Jacobian", W.ok && W.R.status == BASE_KINSOL::OK && W.sw.jacobian > 0 && d < 1e-9 ); } }

  std::cout << "(M) the Newton solver: 0 = y1^2 - 4, 0 = y2 - y1 from (3, 0), polished to the integrator's tolerances\n";
  { struct Ctx { long calls = 0, repeats = 0;  std::vector<double> last; } C;
    auto res = []( int n, double const* y, double* f, void* u )->int{
      Ctx& c = *static_cast<Ctx*>( u );  ++c.calls;
      if( (int)c.last.size() == n && std::equal( y, y + n, c.last.begin() ) ) ++c.repeats;
      c.last.assign( y, y + n );
      f[0] = y[0]*y[0] - 4.;  f[1] = y[1] - y[0];  return 0; };
    auto jac = []( int, double const* y, double* J, void* )->int{ J[0] = 2.*y[0];  J[1] = -1.;  J[2] = 0.;  J[3] = 1.;  return 0; };
    std::vector<double> y{ 3., 0. };
    BASE_KINSOL::Knobs k;  k.RTOL = 1e-8;  k.ATOL = 1e-10;
    BASE_KINSOL::Report const R = BASE_KINSOL::solve( 2, res, jac, &C, y, k );
    std::cout << "    " << R.message << ": " << R.iterations << " iterations, " << C.calls << " residual evaluations, " << C.repeats
              << " of them at the point of the one before\n";
    check( "converged to (2, 2), polished", R.status == BASE_KINSOL::OK && std::fabs( y[0] - 2. ) < 1e-12 && std::fabs( y[1] - 2. ) < 1e-12 );
    check( "no residual is evaluated twice in a row at one point (three were: the start twice more, the polished point once more)", C.repeats == 0 ); }

  std::cout << "\n  DAESLV_icblocks: " << n_pass << " passed, " << n_fail << " failed -- " << ( n_fail? "FAILURES": "ALL PASS" ) << "\n";
  return n_fail? 1: 0;
}

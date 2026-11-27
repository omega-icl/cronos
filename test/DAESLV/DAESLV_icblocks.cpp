// DAESLV_icblocks -- the consistent-initialisation systems solved by their BLOCK LOWER-TRIANGULAR form
// (INITIAL.DECOMPOSITION = BLOCK_TRIANGULAR, ODESLV and DAESLV; 26 Nov 2026).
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
//   (E) the default is MONOLITHIC: no decomposition is built at setup.
#include <cmath>
#include <iomanip>
#include <iostream>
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

// (A), (B), (D): jump 1 adds the transition; far 1 seeds y at 50 and allows the corrector one iteration
static DaeRes dae( bool blocks, bool jump, bool far = false )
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
  if( blocks ) M.options.INITIAL.DECOMPOSITION = BASE_IDAS::Options::t_Initial::BLOCK_TRIANGULAR;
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
  for( bool blocks : { false, true } ){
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
    if( blocks ) I.options.INITIAL.DECOMPOSITION = ODESLV_CVODES::Options::t_Initial::BLOCK_TRIANGULAR;
    bool const ok = I.setup() && I.solve( std::vector<double>{} ) == ODESLV_CVODES::NORMAL;
    auto const D = I.ic_decomposition();
    double const e = ok? std::max( std::fabs( I.val_function().at( 0 ) - std::exp( -1. ) ), std::fabs( I.val_function().at( 1 ) - std::exp( -2. ) ) ): 9.;
    std::cout << "    " << ( blocks? "BLOCK_TRIANGULAR": "MONOLITHIC      " ) << ": " << D.blocks << " blocks in " << D.levels << " levels (largest " << D.largest
              << ");  max error at t = 1: " << std::scientific << std::setprecision( 2 ) << e << ( ok? "": "  " + I.extract_error() ) << "\n";
    if( blocks ){
      check( "ODESLV: (x0, x1) one block, then dx0/dt and dx1/dt in one level -- 3 blocks, 2 levels, the largest 2", D.blocks == 3 && D.levels == 2 && D.largest == 2 );
      check( "... and the exact solution, to 1e-9", e < 1e-9, e ); }
    else check( "the default (MONOLITHIC) builds no decomposition at setup", D.blocks == 0 && D.levels == 0 && ok && e < 1e-9 );
  }

  std::cout << "(D) the algebraic pair seeded at y = 50, the corrector allowed one iteration\n";
  { DaeRes const B = dae( true, false, true ), M = dae( false, false, true );
    std::cout << "    BLOCK_TRIANGULAR: " << B.why.substr( 0, 260 ) << "\n    MONOLITHIC:       " << M.why.substr( 0, 160 ) << "\n";
    check( "the failure names the level of the block-triangular form and its unknowns", !B.ok && B.why.find( "level 2 of 3" ) != std::string::npos
           && B.why.find( "2 unknown(s):" ) != std::string::npos && B.why.find( " y" ) != std::string::npos && B.why.find( " z" ) != std::string::npos ); }

  std::cout << "\n  DAESLV_icblocks: " << n_pass << " passed, " << n_fail << " failed -- " << ( n_fail? "FAILURES": "ALL PASS" ) << "\n";
  return n_fail? 1: 0;
}

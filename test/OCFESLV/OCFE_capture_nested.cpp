// ============================================================================
//  OCFE_capture_nested.cpp  --  consolidated coverage for NESTED evolution-
//  direction reductions in the captured-reduction form.  Supersedes
//  OCFE_march_nested.cpp (diagnostic) and OCFE_capture_nested_refuse.cpp.
//
//  Two regimes, distinguished by whether the inner reduction lives on the SAME
//  domain as the outer (evolution) reduction:
//
//   REFUSED (same evolution direction) -- the inner reduction's value is a
//   POST-solve captured input, so the outer's IN-solve materialised operand
//   would read a window-lagged value.  setup() must reject with
//   CAPTURE_NESTED_REFUSED (was silently wrong: 0.593 vs 1, 0.139 vs 1/4).
//     [1] INT_t ( x + INT_t' x dt' ) dt      (OpI in OpI)
//     [2] INT_t ( x * x(1/2) ) dt            (OpEval in OpI)
//
//   WORKS (inner on a SEPARATE, spatial domain) -- the inner INT_z is an
//   in-solve quantity (fctacc-summed output, or an aux/user STATE), available to
//   the outer evolution reduction.  No capture-into-in-solve-state, so no refusal.
//     [3] INT_t ( INT_z x dz ) dt              = 1/2   (linear; rides fctacc)
//     [4] S = INT_z x dz (state);  INT_t S dt  = 1/2   (outer captured over a state)
//                                  (INT_t S)^2 = 1/4   (nonlinear wrapper over the capture)
//
//   MOVED INSIDE (an operation in SPACE applied to a reduction along t, in an output; 1 Dec 2026) -- the reduction
//   along t is a post-solve value, so the operation in space cannot be a row of the solve (it was: 0 in a monolithic
//   solve, the windows before the last under marching).  setup() rewrites the output to the commuted form:
//     [5] x(t,z) = z t:  ( INT_t x )(z=.3) = .15;  exp( x(1,.) )(z=.3) = e^.3;  d/dz ( INT_t x ) (z=.3) = 1/2;
//         INT_z ( INT_t x )^2 dz = 1/12 (an integral in space of a deferred profile: evaluated after the solve, as before)
//   and what cannot be moved is REFUSED by name:
//     [6] d/dz ( ( INT_t x )^2 ) (z=.3)        (a derivative in space of an EXPRESSION of the reduction)
//
//   SUMS AND FUNCTIONS OF INTEGRALS (2 Dec 2026) -- an output is assembled element by element and summed, exact only for
//   a sum of integrals of one kind.  With B = INT_t INT_z x = 1/4, K = INT_t x(.,.3) = .15, C = INT_z ( INT_t x )^2 = 1/12
//   on two elements of z and three of t:
//     [7] B^2 (was the sum of the elements' squares), 2 B + 1 (the 1 on every element), B K (under marching B was summed
//         window by window, K as it then stood), ( 2 INT_z x + 1 )(t=1), ( INT_z x )(t=1) + B;  C + K, C / B;
//         exp( C ), C K (refused: a hidden row held the integral over t).
//         What is in-solve is LIFTED into a hidden state (the integral over t and space as INT_t J, J its spatial
//         integral); what exists after the solve only (C) is a PART of the output, summed over its own elements, and
//         the output is evaluated once over the parts' values.
//     [8] steady, u'' = -1, u(0) = u(1) = 0 on three elements:  2 INT u + 1 = 7/6,  INT u + u(.3) = 1/12 + .105
//
//  x(t)   = t          (1-D cases [1],[2];  x from dx/dt=1, x(0)=0)
//  x(t,z) = t          (2-D cases [3],[4];  z in [0,1] so INT_z x dz = t)
//  x(t,z) = z t        (2-D cases [5],[6],[7];  x from dx/dt=z, x(0,z)=0)
//
//  Build: -DOCFE_OCFESLV_HEADER='"ocfeslv.hpp"'
// ============================================================================
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>

#include OCFE_OCFESLV_HEADER

using namespace mc;

static int g_fail = 0;
static void ok_flag( char const* nm, bool pass )
{
  if( !pass ) ++g_fail;
  std::cout << "    " << std::left << std::setw(40) << nm << std::right
            << "  " << ( pass ? "PASS" : "FAIL" ) << "\n";
}
static void ok_near( char const* nm, double got, double want, double tol = 1e-7 )
{
  bool const p = ( std::fabs( got - want ) < tol );
  if( !p ) ++g_fail;
  std::cout << "    " << std::left << std::setw(40) << nm << std::right
            << std::scientific << std::setprecision(8)
            << " got=" << std::setw(15) << got << " want=" << std::setw(15) << want
            << "  " << ( p ? "PASS" : "FAIL" ) << "\n";
}

// ---- shared 1-D evolution model:  x(t)=t on 3 march windows -------------------
static void build_1d( FFGraph& DAG, OCFESLV& oc, FFVar& t, FFVar& x )
{
  t = DAG.add_var( "t" );
  x = DAG.add_var( "x(t)" );
  FFPartial OpP;
  oc.set_evolution_domain( t );
  oc.add_domain( t, FFDom( 0., 1., 3, FFDom::LGR, 4 ) );
  oc.add_state ( x, { t } );
  oc.add_equation( OpP( x, t ) - 1., { t }, { FFDom::ALL - FFDom::LB },
                   OCFESLV::EqnOptions( OCFESLV::EqnRole::INTERIOR, 0 ) );
  oc.add_equation( x, { t }, { FFDom::LB },
                   OCFESLV::EqnOptions( OCFESLV::EqnRole::INITIAL, 0 ) );
}

// ---- shared 2-D model:  x(t,z)=t,  t evolution (3 windows), z spatial ---------
static void build_2d( FFGraph& DAG, OCFESLV& oc, FFVar& t, FFVar& z, FFVar& x )
{
  t = DAG.add_var( "t" );
  z = DAG.add_var( "z" );
  x = DAG.add_var( "x(t,z)" );
  FFPartial OpP;
  oc.set_evolution_domain( t );
  oc.add_domain( t, FFDom( 0., 1., 3, FFDom::LGR, 4 ) );
  oc.add_domain( z, FFDom( 0., 1., 1, FFDom::LGR, 4 ) );
  oc.add_state ( x, { t, z } );
  oc.add_equation( OpP( x, t ) - 1., { t, z }, { FFDom::ALL - FFDom::LB, FFDom::ALL },
                   OCFESLV::EqnOptions( OCFESLV::EqnRole::INTERIOR, 0 ) );
  oc.add_equation( x, { t, z }, { FFDom::LB, FFDom::ALL },
                   OCFESLV::EqnOptions( OCFESLV::EqnRole::INITIAL, 0 ) );
}

// ---- shared 2-D model with a profile in z:  x(t,z)=z t,  t evolution (3 windows), z spatial --
static void build_2d_profile( FFGraph& DAG, OCFESLV& oc, FFVar& t, FFVar& z, FFVar& x, size_t const nez = 1, size_t const nnz = 4 )
{
  t = DAG.add_var( "t" );
  z = DAG.add_var( "z" );
  x = DAG.add_var( "x(t,z)" );
  FFPartial OpP;
  oc.set_evolution_domain( t );
  oc.add_domain( t, FFDom( 0., 1., 3, FFDom::LGR, 4 ) );
  oc.add_domain( z, FFDom( 0., 1., nez, FFDom::LGL, nnz ) );
  oc.add_state ( x, { t, z } );
  oc.add_equation( OpP( x, t ) - z, { t, z }, { FFDom::ALL - FFDom::LB, FFDom::ALL },
                   OCFESLV::EqnOptions( OCFESLV::EqnRole::INTERIOR, 0 ) );
  oc.add_equation( x, { t, z }, { FFDom::LB, FFDom::ALL },
                   OCFESLV::EqnOptions( OCFESLV::EqnRole::INITIAL, 0 ) );
}

static void set_opts( OCFESLV& oc )
{
  oc.options.REDUCE.ORDER   = OCFESLV::Options::RED_FULL;
  oc.options.CLASSIFY.MODE       = OCFESLV::Options::CLASS_AUTO;
  oc.options.SOLVE.MARCHING = true;
  oc.options.DISPLAY_LEVEL  = 0;
}

// ============================================================================
//  [1] REFUSE: OpI inside OpI, same evolution direction
// ============================================================================
static void test_refuse_opi_in_opi()
{
  std::cout << "\n[1] REFUSE  INT_t ( x + INT_t' x ) dt  (OpI in OpI, same direction)\n";
  FFGraph DAG; OCFESLV oc( &DAG ); FFVar t, x; build_1d( DAG, oc, t, x );
  FFIntegral OpI;
  FFVar I_in = OpI( x, t );
  oc.add_output( OpI( x + I_in, t ) );
  set_opts( oc );
  bool const s = oc.setup();
  ok_flag( "setup rejected", !s );
  ok_flag( "status == CAPTURE_NESTED_REFUSED",
           oc.setup_status() == OCFESLV::SetupStatus::CAPTURE_NESTED_REFUSED );
}

// ============================================================================
//  [2] REFUSE: OpEval inside OpI, same evolution direction
// ============================================================================
static void test_refuse_opeval_in_opi()
{
  std::cout << "\n[2] REFUSE  INT_t ( x * x(1/2) ) dt  (OpEval in OpI, same direction)\n";
  FFGraph DAG; OCFESLV oc( &DAG ); FFVar t, x; build_1d( DAG, oc, t, x );
  FFIntegral OpI; FFEval OpEval;
  FFVar E_in = OpEval( x, t, 0.5 );
  oc.add_output( OpI( x * E_in, t ) );
  set_opts( oc );
  bool const s = oc.setup();
  ok_flag( "setup rejected", !s );
  ok_flag( "status == CAPTURE_NESTED_REFUSED",
           oc.setup_status() == OCFESLV::SetupStatus::CAPTURE_NESTED_REFUSED );
}

// ============================================================================
//  [3] WORKS: INT_t ( INT_z x dz ) dt  -- two domains, linear (fctacc path)
// ============================================================================
static void test_two_domain_linear()
{
  std::cout << "\n[3] WORKS   INT_t ( INT_z x dz ) dt = 1/2  (two domains, linear)\n";
  FFGraph DAG; OCFESLV oc( &DAG ); FFVar t, z, x; build_2d( DAG, oc, t, z, x );
  FFIntegral OpI;
  oc.add_output( OpI( OpI( x, z ), t ) );        // INT_t ( INT_z x dz ) dt
  set_opts( oc );
  if( !oc.setup() ){ ok_flag( "setup ok", false ); return; }
  ok_flag( "setup ok (not refused)", true );
  std::vector<double> vi, ii; oc.init( vi, ii, nullptr );
  std::vector<double> xv = vi;
  OCFESLV::SolveReport r = oc.solve( xv.data(), nullptr, nullptr );
  ok_flag( "converged", r.converged );
  std::vector<double> const& F = oc.val_functions();
  ok_near( "INT_t INT_z x == 1/2", F.empty() ? -1. : F[0], 0.5 );
}

// ============================================================================
//  [4] WORKS: S = INT_z x (state); INT_t S dt and (INT_t S)^2 -- capture path
// ============================================================================
static void test_two_domain_capture()
{
  std::cout << "\n[4] WORKS   S=INT_z x;  INT_t S dt = 1/2,  (INT_t S)^2 = 1/4  (two domains, capture)\n";
  FFGraph DAG; OCFESLV oc( &DAG ); FFVar t, z, x; build_2d( DAG, oc, t, z, x );
  FFIntegral OpI;
  FFVar S = DAG.add_var( "S(t)" );
  oc.add_state( S, { t } );
  oc.add_equation( S - OpI( x, z ), { t }, { FFDom::ALL },     // S(t) = INT_z x dz  (spatial reduction)
                   OCFESLV::EqnOptions( OCFESLV::EqnRole::INTERIOR, 0 ) );
  FFVar It = OpI( S, t );                                      // outer evolution integral over a STATE
  oc.add_output( It      );                                    // linear   -> 1/2
  oc.add_output( It * It );                                    // nonlinear-> 1/4  (capture, not fctacc)
  set_opts( oc );
  if( !oc.setup() ){ ok_flag( "setup ok", false ); return; }
  ok_flag( "setup ok (not refused)", true );
  std::vector<double> vi, ii; oc.init( vi, ii, nullptr );
  std::vector<double> xv = vi;
  OCFESLV::SolveReport r = oc.solve( xv.data(), nullptr, nullptr );
  ok_flag( "converged", r.converged );
  std::vector<double> const& F = oc.val_functions();
  ok_near( "INT_t S     == 1/2", F.size() < 1 ? -1. : F[0], 0.5  );
  ok_near( "(INT_t S)^2 == 1/4", F.size() < 2 ? -1. : F[1], 0.25 );
}

// ============================================================================
//  [5] MOVED INSIDE: an evaluation or a derivative in space of a reduction along t
// ============================================================================
static void test_space_of_evolution( bool const marching )
{
  std::cout << "\n[5] MOVED INSIDE  operations in space of reductions along t, x = z t  ("
            << ( marching ? "marching" : "monolithic" ) << ")\n";
  {
    FFGraph DAG; OCFESLV oc( &DAG ); FFVar t, z, x; build_2d_profile( DAG, oc, t, z, x );
    FFIntegral OpI; FFEval OpE;
    oc.add_output( OpE( OpI( x, t ), z, 0.3 ) );                    // ( INT_t x )( z = .3 )      = .15
    oc.add_output( OpE( exp( OpE( x, t, 1. ) ), z, 0.3 ) );         // exp( x(1,.) )( z = .3 )    = e^.3
    oc.add_output( OpI( sqr( OpI( x, t ) ), z ) );                  // INT_z ( INT_t x )^2 dz     = 1/12
    set_opts( oc );  oc.options.SOLVE.MARCHING = marching;
    if( !oc.setup() ){ ok_flag( "setup ok", false ); return; }
    ok_flag( "setup ok (not refused)", true );
    std::vector<double> vi, ii; oc.init( vi, ii, nullptr );
    std::vector<double> xv = vi, iv = ii;
    OCFESLV::SolveReport r = oc.solve( xv.data(), iv.empty() ? nullptr : iv.data(), nullptr );
    ok_flag( "converged", r.converged );
    std::vector<double> const& F = oc.val_functions();
    ok_near( "(INT_t x)(z=.3)        == 0.15",  F.size() < 1 ? -1. : F[0], 0.15 );
    ok_near( "exp(x(1,.))(z=.3)      == e^.3",  F.size() < 2 ? -1. : F[1], std::exp( 0.3 ) );
    ok_near( "INT_z (INT_t x)^2 dz   == 1/12",  F.size() < 3 ? -1. : F[2], 1./12. );
  }
  {
    FFGraph DAG; OCFESLV oc( &DAG ); FFVar t, z, x; build_2d_profile( DAG, oc, t, z, x );
    FFIntegral OpI; FFEval OpE; FFPartial OpP;
    oc.add_output( OpE( OpP( OpI( x, t ), z ), z, 0.3 ) );          // d/dz ( INT_t x ) ( z = .3 ) = 1/2
    set_opts( oc );  oc.options.SOLVE.MARCHING = marching;
    if( !oc.setup() ){ ok_flag( "d/dz of a reduction: setup ok", false ); return; }
    std::vector<double> vi, ii; oc.init( vi, ii, nullptr );
    std::vector<double> xv = vi, iv = ii;
    OCFESLV::SolveReport r = oc.solve( xv.data(), iv.empty() ? nullptr : iv.data(), nullptr );
    std::vector<double> const& F = oc.val_functions();
    ok_near( "d/dz(INT_t x)(z=.3)    == 1/2",   r.converged && !F.empty() ? F[0] : -1., 0.5 );
  }
}

// ============================================================================
//  [6] REFUSE: a derivative in space of an EXPRESSION of a reduction along t
// ============================================================================
static void test_refuse_space_of_evolution()
{
  std::cout << "\n[6] REFUSE  d/dz ( ( INT_t x )^2 ) (z=.3)  (not moved inside: no row may read a deferred value)\n";
  FFGraph DAG; OCFESLV oc( &DAG ); FFVar t, z, x; build_2d_profile( DAG, oc, t, z, x );
  FFIntegral OpI; FFEval OpE; FFPartial OpP;
  oc.add_output( OpE( OpP( sqr( OpI( x, t ) ), z ), z, 0.3 ) );
  set_opts( oc );
  bool const s = oc.setup();
  ok_flag( "setup rejected", !s );
  ok_flag( "status == CAPTURE_NESTED_REFUSED",
           oc.setup_status() == OCFESLV::SetupStatus::CAPTURE_NESTED_REFUSED );
}

// ============================================================================
//  [7] SUMS AND FUNCTIONS OF INTEGRALS: lifted, or composed over its parts
// ============================================================================
static void test_sums_of_integrals( bool const marching )
{
  std::cout << "\n[7] SUMS AND FUNCTIONS OF INTEGRALS, x = z t on 3 x 2 elements  ("
            << ( marching ? "marching" : "monolithic" ) << ")\n";
  FFIntegral OpI; FFEval OpE;
  auto solve = [&]( OCFESLV& oc, size_t const nf, std::vector<double>& F ){
    F.assign( nf, -1. );
    set_opts( oc );  oc.options.SOLVE.MARCHING = marching;
    if( !oc.setup() ) return false;
    std::vector<double> vi, ii; oc.init( vi, ii, nullptr );
    std::vector<double> xv = vi, iv = ii;
    OCFESLV::SolveReport r = oc.solve( xv.data(), iv.empty() ? nullptr : iv.data(), nullptr );
    if( !r.converged || oc.val_functions().size() != nf ) return false;
    F = oc.val_functions();
    return true; };
  std::vector<double> F;
  {   // what is in-solve: lifted
    FFGraph DAG; OCFESLV oc( &DAG ); FFVar t, z, x; build_2d_profile( DAG, oc, t, z, x, 2, 3 );
    FFVar const B = OpI( OpI( x, t ), z ), K = OpI( OpE( x, z, 0.3 ), t );
    oc.add_output( sqr( B ) );
    oc.add_output( 2.*B + 1. );
    oc.add_output( B*K );
    oc.add_output( OpE( 2.*OpI( x, z ) + 1., t, 1. ) );
    oc.add_output( OpE( OpI( x, z ), t, 1. ) + B );
    ok_flag( "five outputs over B: set up, converged", solve( oc, 5, F ) );
    ok_near( "B^2                    == 1/16",  F[0], 1./16. );
    ok_near( "2 B + 1                == 3/2",   F[1], 1.5 );
    ok_near( "B K                    == .0375", F[2], 0.0375 );
    ok_near( "(2 INT_z x + 1)(t=1)   == 2",     F[3], 2. );
    ok_near( "(INT_z x)(t=1) + B     == 3/4",   F[4], 0.75 );
  }
  {   // what exists after the solve only: a part of the output
    FFGraph DAG; OCFESLV oc( &DAG ); FFVar t, z, x; build_2d_profile( DAG, oc, t, z, x, 2, 3 );
    FFVar const B = OpI( OpI( x, t ), z ), K = OpI( OpE( x, z, 0.3 ), t ), C = OpI( sqr( OpI( x, t ) ), z );
    oc.add_output( C + K );
    oc.add_output( C / B );
    ok_flag( "C + K, C / B: set up, converged", solve( oc, 2, F ) );
    ok_near( "C + K                  == 1/12+.15", F[0], 1./12. + 0.15 );
    ok_near( "C / B                  == 1/3",      F[1], 1./3. );
  }
  {
    FFGraph DAG; OCFESLV oc( &DAG ); FFVar t, z, x; build_2d_profile( DAG, oc, t, z, x, 2, 3 );
    FFVar const K = OpI( OpE( x, z, 0.3 ), t ), C = OpI( sqr( OpI( x, t ) ), z );
    oc.add_output( exp( C ) );
    oc.add_output( C*K );
    ok_flag( "exp( C ), C K: set up, converged", solve( oc, 2, F ) );
    ok_near( "exp( C )               == e^(1/12)", F[0], std::exp( 1./12. ) );
    ok_near( "C K                    == .0125",    F[1], 0.0125 );
  }
}

// ============================================================================
//  [8] the same in a steady model: a remainder beside an integral
// ============================================================================
static void test_steady_remainder()
{
  std::cout << "\n[8] STEADY  u'' = -1, u(0) = u(1) = 0 on 3 elements: 2 INT u + 1, INT u + u(.3)\n";
  FFGraph DAG; OCFESLV oc( &DAG );
  FFVar z = DAG.add_var( "z" ), u = DAG.add_var( "u(z)" );
  FFPartial OpP; FFIntegral OpI; FFEval OpE;
  oc.add_domain( z, FFDom( 0., 1., 3, FFDom::LGL, 4 ) );
  oc.add_state ( u, { z } );
  oc.add_equation( OpP( OpP( u, z ), z ) + 1., { z }, { FFDom::ALL - FFDom::LB - FFDom::UB }, OCFESLV::EqnOptions( OCFESLV::EqnRole::INTERIOR, 0 ) );
  oc.add_equation( u, { z }, { FFDom::LB }, OCFESLV::EqnOptions( OCFESLV::EqnRole::BOUNDARY, 0 ) );
  oc.add_equation( u, { z }, { FFDom::UB }, OCFESLV::EqnOptions( OCFESLV::EqnRole::BOUNDARY, 0 ) );
  oc.add_output( 2.*OpI( u, z ) + 1. );
  oc.add_output( OpI( u, z ) + OpE( u, z, 0.3 ) );
  oc.options.DISPLAY_LEVEL = 0;
  bool ok = oc.setup();
  std::vector<double> F( 2, -1. );
  if( ok ){
    std::vector<double> vi, ii; oc.init( vi, ii, nullptr );
    std::vector<double> xv = vi;
    OCFESLV::SolveReport r = oc.solve( xv.data(), nullptr, nullptr );
    ok = r.converged && oc.val_functions().size() == 2;
    if( ok ) F = oc.val_functions();
  }
  ok_flag( "set up, converged", ok );
  ok_near( "2 INT u + 1            == 7/6",       F[0], 7./6. );
  ok_near( "INT u + u(.3)          == 1/12+.105", F[1], 1./12. + 0.105 );
}

int main()
{
  std::cout << "===============================================================\n"
            << "  nested reductions: same-direction REFUSED, two-domain WORKS\n"
            << "===============================================================\n";

  test_refuse_opi_in_opi();
  test_refuse_opeval_in_opi();
  test_two_domain_linear();
  test_two_domain_capture();
  test_space_of_evolution( true );
  test_space_of_evolution( false );
  test_refuse_space_of_evolution();
  test_sums_of_integrals( true );
  test_sums_of_integrals( false );
  test_steady_remainder();

  std::cout << "\n  RESULT: " << ( g_fail == 0 ? "ALL PASS" : "FAIL" )
            << "  (" << g_fail << " failing checks)\n";
  return g_fail == 0 ? 0 : 1;
}

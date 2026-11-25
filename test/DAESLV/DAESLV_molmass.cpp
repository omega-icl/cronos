// DAESLV_molmass -- mass coefficients that are not numbers, under the method of lines (13 Nov 2026): the row
//   M( z, u, q, p ) u_t = R
// of a model distributed in space, its coefficient reading a coordinate, an input, the row's own state or an algebraic
// one.  Refused until now ("this hand-over takes constant mass coefficients only"); the coefficient is now composed at
// the row's node (OCFEMOL::mass_expression) and the integrator takes  M( x ) d_t x + R = 0  as it takes any DAE.
//
// The reference of every case is the SAME model divided by its coefficient, u_t = R / M -- a constant mass, the path
// every model took before.  Within an element the two are the same equations node by node (each row scaled by a
// number that is not zero); at an interface the row is the SUM of the two sides' rows (the fold of the exact
// elimination), M_l u_t + M_r u_t = R_l + R_r, the same again where the coefficient is continuous across it -- so the
// solutions agree to the integration tolerance -- and another discretisation of the interface where it jumps.
//   (A) a capacity c( z ) = 1 + z/2 on the rod  c u_t = alpha u_zz:  written with the coordinate; as an input on the
//       field's nodes; as an input on its OWN collocation (2 nodes per element: its interpolant at the field's nodes);
//       and a capacity that JUMPS at an interface, where the two forms differ and converge to one limit;
//   (B) a coefficient reading states:  (1 + u^2) u_t = alpha u_zz,  and in first-order form, q = u_z an algebraic
//       state,  (1 + q^2) u_t = alpha q_z;
//   (C) sensitivities:  (1 + p u^2) u_t = alpha u_zz + s,  J = int u dz at T: forward, adjoint, central difference;
//       the adjoint under both interpolants of the forward solution (SOLVE.ASAINTERP);
//   (D) a derivative in the coefficient has a value from the unknowns of the node's ELEMENT (the operand at its nodes, by
//       the differentiation matrix): (1 + u_z^2) u_t = alpha u_zz is taken, and is (B)'s first-order form on one element.
//       An integral or a point evaluation in the coefficient is named as a state by the order reduction, and read as one.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include "daeslv_idas.hpp"
using namespace mc;

static int npass = 0, nfail = 0;
static void check( bool c, std::string const& w, double v = -1. )
{ std::printf( "  %s  %-100s", c? "PASS": "FAIL", w.c_str() ); if( v >= 0. ) std::printf( " (%.2e)", v ); std::printf( "\n" ); c? ++npass: ++nfail; }
static double const kPI = 3.14159265358979323846, ALPHA = 0.1, TEND = 0.5;

struct Res { bool ok = false; size_t nfold = 0; std::string why; std::vector<double> u, J; std::vector< std::vector<double> > G; };
// what: 0 the reference (divided), 1 the coordinate, 2 an input on the field's nodes, 3 an input on 2 nodes per element,
//       4 (1 + u^2), 5 its reference, 6 (1 + q^2) in first-order form, 7 its reference, 8 a derivative in the coefficient,
//       9 (1 + p u^2) with a source, 10 its reference, 11 a capacity that jumps at z = 1/2 (an input on 2 nodes per
//       element), 12 its reference;  mode: 0 values, 1 forward, 2 adjoint
static Res run( int what, size_t nel, size_t nnd, int mode = 0, double P = 0.8, double tol = 1e-11, bool poly = false )
{
  Res R;
  FFGraph G;  DAESLV_IDAS S( &G );  FFPartial OpP;  FFIntegral OpI;  FFEval OpE;
  FFVar t = G.add_var( "t" ), z = G.add_var( "z" ), u = G.add_var( "u" ), q = G.add_var( "q" ), c = G.add_var( "c" ), p = G.add_var( "p" );
  S.add_domain( t, FFDom( 0., TEND, 1, FFDom::LGR, 2 ) );  S.add_domain( z, FFDom( 0., 1., nel, FFDom::LGL, nnd ) );  S.set_evolution_domain( t );
  int const ALL = FFDom::ALL, LB = FFDom::LB, UB = FFDom::UB, TI = ALL - LB, ZI = ALL - LB - UB;
  FFModel::EqnOptions io( FFModel::EqnRole::INTERIOR, 0 ), ib( FFModel::EqnRole::BOUNDARY, 0 ), ii( FFModel::EqnRole::INITIAL, 0 );
  S.add_state( u, { t, z } );  S.update_ref( u, 0.5 );
  std::vector<FFModel::InputVal> in;
  auto const cap = []( FFModel::t_Coord const& x, FFVar const& zz ){ return 1. + 0.5*x.at( zz ); };
  FFVar const diff = OpP( ALPHA*OpP( u, z ), z );
  switch( what ){
    case 0: S.add_equation( OpP( u, t ) - diff/( 1. + 0.5*z ), { t, z }, { TI, ZI }, io );  break;
    case 1: S.add_equation( ( 1. + 0.5*z )*OpP( u, t ) - diff, { t, z }, { TI, ZI }, io );  break;
    case 2: case 3:
      if( what == 2 ) S.add_input( c, { z } ); else S.add_input( c, { z }, FFDom::LGL, 2 );
      S.update_ref( c, 1. );
      in.push_back( FFModel::InputVal( c, FFModel::t_Fun( [=]( FFModel::t_Coord const& x ){ return cap( x, z ); } ) ) );
      S.add_equation( c*OpP( u, t ) - diff, { t, z }, { TI, ZI }, io );  break;
    case 4: S.add_equation( ( 1. + u*u )*OpP( u, t ) - diff, { t, z }, { TI, ZI }, io );  break;
    case 5: S.add_equation( OpP( u, t ) - diff/( 1. + u*u ), { t, z }, { TI, ZI }, io );  break;
    case 6: case 7:
      S.add_state( q, { t, z } );  S.update_ref( q, 0.5 );
      S.add_equation( q - OpP( u, z ), { t, z }, { ALL, ALL }, io );
      if( what == 6 ) S.add_equation( ( 1. + q*q )*OpP( u, t ) - ALPHA*OpP( q, z ), { t, z }, { TI, ZI }, io );
      else            S.add_equation( OpP( u, t ) - ALPHA*OpP( q, z )/( 1. + q*q ), { t, z }, { TI, ZI }, io );
      break;
    case 8: S.add_equation( ( 1. + sqr( OpP( u, z ) ) )*OpP( u, t ) - diff, { t, z }, { TI, ZI }, io );  break;
    case 13: S.add_equation( ( 1. + OpI( u*u, z ) )*OpP( u, t ) - diff, { t, z }, { TI, ZI }, io );  break;
    case 14: S.add_equation( OpP( u, t ) - diff/( 1. + OpI( u*u, z ) ), { t, z }, { TI, ZI }, io );  break;
    case 15: S.add_equation( ( 1. + sqr( OpE( u, z, 0.5 ) ) )*OpP( u, t ) - diff, { t, z }, { TI, ZI }, io );  break;
    case 16: S.add_equation( OpP( u, t ) - diff/( 1. + sqr( OpE( u, z, 0.5 ) ) ), { t, z }, { TI, ZI }, io );  break;
    case 9: case 10:
      S.add_input( p, {} );  S.update_ref( p, P );  in.push_back( { p, { P } } );
      if( what == 9 ) S.add_equation( ( 1. + p*u*u )*OpP( u, t ) - diff - z*( 1. - z ), { t, z }, { TI, ZI }, io );
      else            S.add_equation( OpP( u, t ) - ( diff + z*( 1. - z ) )/( 1. + p*u*u ), { t, z }, { TI, ZI }, io );
      break;
    case 11: case 12: {
      S.add_input( c, { z }, FFDom::LGL, 2 );  S.update_ref( c, 1. );
      std::vector<double> cv;  for( size_t e = 0; e < nel; ++e ){ cv.push_back( 2*e < nel? 1.: 2. );  cv.push_back( 2*e < nel? 1.: 2. ); }
      in.push_back( { c, cv } );
      if( what == 11 ) S.add_equation( c*OpP( u, t ) - diff, { t, z }, { TI, ZI }, io );
      else             S.add_equation( OpP( u, t ) - diff/c, { t, z }, { TI, ZI }, io );
      break; }
  }
  S.add_equation( u, { t, z }, { TI, LB }, ib );  S.add_equation( u, { t, z }, { TI, UB }, ib );
  S.add_equation( u - sin( kPI*z ), { t, z }, { LB, ALL }, ii );
  S.add_output( OpI( u, z ), { t }, { TEND } );
  S.options.DISPLAY_LEVEL = 0;  S.options.SOLVE.VERBOSE = 0;  S.options.SOLVE.NMAX = 20000;
  if( poly ) S.options.SOLVE.ASAINTERP = DAESLV_IDAS::Options::POLYNOMIAL;
  S.options.SOLVE.RTOL = S.options.SOLVE.ATOL = S.options.SOLVE.RTOLB = S.options.SOLVE.ATOLB = S.options.SOLVE.RTOLS = S.options.SOLVE.ATOLS = tol;
  std::ostringstream os;  auto* olde = std::cerr.rdbuf( os.rdbuf() );  auto* oldo = std::cout.rdbuf( os.rdbuf() );
  bool su = false;
  try{ su = S.setup(); } catch( std::exception const& e ){ R.why = std::string( "setup threw: " ) + e.what(); }
  if( su ){
    for( auto const& e : S.semidiscrete_model()->mass() ) if( e.terms.size() > 1 ) ++R.nfold;
    try{ auto const st = mode == 0? S.solve( in ): mode == 1? S.solve_fsens( in ): S.solve_asens( in );
         if( st == DAESLV_IDAS::NORMAL ){
           auto const& X = S.val_state().back();
           for( size_t k : S.semidiscrete_model()->field_columns( u ) ) R.u.push_back( X[k] );
           R.J = S.val_function();  if( mode ) R.G = S.val_function_gradient();  R.ok = true; }
         else R.why = "solve: " + S.extract_error(); }
    catch( std::exception const& e ){ R.why = std::string( "solve threw: " ) + e.what(); } }
  else if( R.why.empty() ){ R.why = S.extract_error();  size_t const k = R.why.find( "(method of lines): " );  if( k != std::string::npos ) R.why = R.why.substr( k + 19 ); }
  std::cerr.rdbuf( olde );  std::cout.rdbuf( oldo );
  return R;
}
static double gap( Res const& a, Res const& b )
{
  if( !a.ok || !b.ok || a.u.size() != b.u.size() || a.u.empty() ) return 1.;
  double d = 0.;  for( size_t k = 0; k < a.u.size(); ++k ) d = std::max( d, std::fabs( a.u[k] - b.u[k] ) );
  return d;
}
static void say( char const* what, Res const& R, double g = -1. )
{
  if( !R.ok ){ std::printf( "    %-58s %s\n", what, R.why.substr( 0, 200 ).c_str() ); return; }
  std::printf( "    %-58s int u dz (T) = %.10f", what, R.J.at( 0 ) );  if( g >= 0. ) std::printf( ";  max |u - reference| at the nodes %.2e", g );  std::printf( "\n" );
}

int main()
{
  std::printf( "(A) a capacity c( z ) = 1 + z/2:  c u_t = alpha u_zz, against  u_t = alpha u_zz / c\n" );
  { Res const R0 = run( 0, 1, 12 ), R1 = run( 1, 1, 12 ), R2 = run( 2, 1, 12 ), R3 = run( 3, 1, 12 );
    double const g1 = gap( R1, R0 ), g2 = gap( R2, R0 ), g3 = gap( R3, R0 );
    say( "one element of 12 nodes, the reference:", R0 );  say( "the coordinate in the coefficient:", R1, g1 );
    say( "an input on the field's nodes:", R2, g2 );      say( "an input on 2 nodes per element (interpolated):", R3, g3 );
    check( R0.ok && R1.ok && g1 < 1e-9, "the coordinate in the coefficient: the reference's solution to 1e-9 (refused before)", g1 );
    check( R2.ok && g2 < 1e-9, "the capacity as an input on the field's nodes: the same to 1e-9", g2 );
    check( R3.ok && g3 < 1e-9, "the capacity as an input on its own 2 nodes per element (exact for a linear c): the same to 1e-9", g3 );
    Res const M0 = run( 0, 4, 6 ), M1 = run( 1, 4, 6 ), M3 = run( 3, 4, 6 );
    double const h1 = gap( M1, M0 ), h3 = gap( M3, M1 );
    say( "4 elements of 6 nodes, the reference:", M0 );  say( "the coordinate in the coefficient:", M1, h1 );
    check( M1.ok && M1.nfold == 3, "across elements, each of the 3 interface rows adds two coefficients: its own and the folded row's, each at its node" );
    check( M0.ok && M1.ok && h1 < 1e-9 && std::fabs( M1.J.at( 0 ) - R0.J.at( 0 ) ) < 1e-6,
           "... and the solution is the reference's to 1e-9 (the coefficient is the same on both sides of an interface)", h1 );
    check( M3.ok && h3 < 1e-9, "the input on 2 nodes per element = the coordinate, across elements, to 1e-9", h3 );
    // a capacity that JUMPS at an interface: the two sides' coefficients differ, so the interface row of  c u_t = R  (the
    // sum of the two sides) and that of  u_t = R / c  are different discretisations of the same interface condition
    std::printf( "    a capacity 1 left of z = 1/2 and 2 right of it (an input on 2 nodes per element), elements of 6 nodes:\n" );
    double Ju[3], Jd[3];  bool ok = true;  size_t k = 0;
    for( size_t nel : { 2, 4, 8 } ){ Res const U = run( 11, nel, 6 ), D = run( 12, nel, 6 );  ok = ok && U.ok && D.ok;  Ju[k] = U.ok? U.J[0]: 0.;  Jd[k] = D.ok? D.J[0]: 0.;  ++k;
      if( U.ok && D.ok ) std::printf( "      %zu elements:  c u_t = R  int u dz (T) = %.10f;   u_t = R / c  %.10f;   max |u - u| at the nodes %.2e\n", nel, U.J[0], D.J[0], gap( U, D ) );
      else std::printf( "      %zu elements: %s\n", nel, ( U.ok? D.why: U.why ).substr( 0, 200 ).c_str() ); }
    check( ok && std::fabs( Ju[1] - Ju[2] ) < std::fabs( Ju[0] - Ju[2] ) && std::fabs( Ju[1] - Ju[2] ) < 1e-5,
           "the jump: c u_t = R converges under refinement (|J4 - J8| < |J2 - J8|, below 1e-5)", ok? std::fabs( Ju[1] - Ju[2] ): 1. );
    check( ok && std::fabs( Ju[2] - Jd[2] ) < 1e-5, "... to the limit of its divided form (8 elements: within 1e-5)", ok? std::fabs( Ju[2] - Jd[2] ): 1. ); }

  std::printf( "\n(B) a coefficient reading states\n" );
  { Res const R4 = run( 4, 1, 12 ), R5 = run( 5, 1, 12 ), R6 = run( 6, 1, 12 ), R7 = run( 7, 1, 12 );
    double const g4 = gap( R4, R5 ), g6 = gap( R6, R7 );
    say( "(1 + u^2) u_t = alpha u_zz, one element:", R4, g4 );  say( "(1 + q^2) u_t = alpha q_z, q = u_z, one element:", R6, g6 );
    check( R4.ok && R5.ok && g4 < 1e-9, "(1 + u^2) u_t = alpha u_zz: the solution of u_t = alpha u_zz / (1 + u^2) to 1e-9", g4 );
    check( R6.ok && R7.ok && g6 < 1e-9, "(1 + q^2) u_t = alpha q_z, q an algebraic state: the solution of its divided form to 1e-9", g6 );
    Res const M4 = run( 4, 4, 6 ), M5 = run( 5, 4, 6 ), M6 = run( 6, 4, 6 ), M7 = run( 7, 4, 6 );
    double const h4 = gap( M4, M5 ), h6 = gap( M6, M7 );
    say( "(1 + u^2) u_t = alpha u_zz, 4 elements of 6 nodes:", M4, h4 );  say( "(1 + q^2) u_t = alpha q_z, 4 elements of 6 nodes:", M6, h6 );
    check( M4.ok && M5.ok && h4 < 1e-9 && std::fabs( M4.J.at( 0 ) - R4.J.at( 0 ) ) < 1e-5, "(1 + u^2): across elements, the divided form's solution to 1e-9", h4 );
    check( M6.ok && M7.ok && h6 < 1e-9 && std::fabs( M6.J.at( 0 ) - R6.J.at( 0 ) ) < 1e-3, "(1 + q^2): across elements, the divided form's solution to 1e-9 (q is continuous too)", h6 ); }

  std::printf( "\n(C) sensitivities:  (1 + p u^2) u_t = alpha u_zz + z (1 - z),  J = int u dz at T,  p = 0.8, 4 elements of 6 nodes\n" );
  { double const P = 0.8, h = 1e-4, tol = 1e-10;
    Res const F = run( 9, 4, 6, 1, P, tol ), A = run( 9, 4, 6, 2, P, tol ), Vp = run( 9, 4, 6, 0, P + h, tol ), Vm = run( 9, 4, 6, 0, P - h, tol ), D = run( 10, 4, 6, 1, P, tol );
    bool const ok = F.ok && A.ok && Vp.ok && Vm.ok && D.ok;
    if( !ok ) std::printf( "    %s\n", ( F.ok? A.ok? Vp.ok? Vm.ok? D.why: Vm.why: Vp.why: A.why: F.why ).substr( 0, 200 ).c_str() );
    double const fd = ok? ( Vp.J[0] - Vm.J[0] )/( 2*h ): 0., gf = ok? F.G.at( 0 ).at( 0 ): 0., ga = ok? A.G.at( 0 ).at( 0 ): 0., gd = ok? D.G.at( 0 ).at( 0 ): 0.;
    if( ok ) std::printf( "    dJ/dp: forward % .9e, adjoint % .9e, central difference % .9e;  the divided form's forward % .9e\n", gf, ga, fd, gd );
    check( ok && std::fabs( gf - fd ) < 1e-6*std::fabs( gf ), "the forward gradient = the central difference of the values, to 1e-6", ok? std::fabs( gf - fd )/std::fabs( gf ): 1. );
    check( ok && std::fabs( ga - gf ) < 1e-7*std::fabs( gf ), "the adjoint gradient = the forward one, to 1e-7", ok? std::fabs( ga - gf )/std::fabs( gf ): 1. );
    check( ok && std::fabs( gd - gf ) < 1e-7*std::fabs( gf ), "the forward gradient = the divided form's, to 1e-7", ok? std::fabs( gd - gf )/std::fabs( gf ): 1. );
    // the adjoint of  M( x ) x_t + R = 0  reads the forward solution's RATE, interpolated between the stored steps:
    // SOLVE.ASAINTERP chooses the interpolant (DAESLV took HERMITE whatever it was set to, until 13 Nov 2026)
    Res const Ap = run( 9, 4, 6, 2, P, tol, true );
    double const gp = Ap.ok? Ap.G.at( 0 ).at( 0 ): 0.;
    if( Ap.ok ) std::printf( "    SOLVE.ASAINTERP = POLYNOMIAL: adjoint % .9e;  |POLYNOMIAL - HERMITE| / |HERMITE| = %.1e\n", gp, std::fabs( gp - ga )/std::fabs( ga ) ); else std::printf( "    POLYNOMIAL: %s\n", Ap.why.substr( 0, 200 ).c_str() );
    check( ok && Ap.ok && std::fabs( gp - gf ) < 1e-7*std::fabs( gf ) && gp != ga,
           "SOLVE.ASAINTERP = POLYNOMIAL is taken: the same gradient to 1e-7, by another interpolant (not the same digits)", Ap.ok? std::fabs( gp - gf )/std::fabs( gf ): 1. ); }

  std::printf( "\n(D) a derivative in the coefficient: through the nodes of the row's element (refused until 14 Nov 2026)\n" );
  { Res const R8 = run( 8, 1, 12 ), R6 = run( 6, 1, 12 ), M8 = run( 8, 4, 6 ), M6 = run( 6, 4, 6 );
    double const g8 = gap( R8, R6 ), h8 = gap( M8, M6 );
    say( "(1 + u_z^2) u_t = alpha u_zz, one element:", R8, g8 );  say( "... 4 elements of 6 nodes:", M8, h8 );
    check( R8.ok && R6.ok && g8 < 1e-8, "one element: the solution of (B)'s first-order form, where q = u_z is a state, to 1e-8", g8 );
    check( M8.ok && M6.ok && h8 < 1e-3, "4 elements: within 1e-3 of it, as two discretisations -- the derivative is one-sided at an element boundary, the state q"
           " continuous (1e-5; 3e-4 under CRONOS_GALERKIN, where the reduction's auxiliary of u_zz is one-sided and (B)'s q is not)", h8 );
    Res const R13 = run( 13, 4, 6 ), R14 = run( 14, 4, 6 );  double const g13 = gap( R13, R14 );
    say( "(1 + int u^2 dz) u_t = alpha u_zz, 4 elements of 6 nodes:", R13, g13 );
    check( R13.ok && R14.ok && g13 < 1e-8, "an integral in the coefficient (the order reduction names it as a state): the solution of the divided form, to 1e-8", g13 );
    Res const R15 = run( 15, 4, 6 ), R16 = run( 16, 4, 6 );  double const g15 = gap( R15, R16 );
    say( "(1 + u(0.5)^2) u_t = alpha u_zz, 4 elements of 6 nodes:", R15, g15 );
    check( R15.ok && R16.ok && g15 < 1e-8, "a point evaluation in the coefficient (named as a state too): the solution of the divided form, to 1e-8", g15 ); }

  std::printf( "\n  DAESLV_molmass: %d passed, %d failed -- %s\n", npass, nfail, nfail? "FAILURES": "ALL PASS" );
  return nfail? 1: 0;
}

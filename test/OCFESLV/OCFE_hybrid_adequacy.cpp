// ============================================================================
//  OCFE_hybrid_adequacy.cpp  --  exercise the Option C three-way stall attribution
//
//  WHY THIS DRIVER EXISTS.
//  rev44 added a three-way attribution to the IC_STRONG pivot-search stall in
//  _build_frozen_strong_tau_elimination:
//
//      stalled_at < rank(B_eliminated)   -> PIVOT SEARCH DEFECT
//      rank(B_eliminated) < ntrace       -> SELECTION INADEQUATE  (the Option A / beta trigger)
//      otherwise                         -> STRUCTURAL
//
//  NO SETUP OF THE CORPUS FAILS THERE.  When one does, that attribution is the ONLY evidence
//  about which mechanism failed -- a message that blames the model when the SELECTION is at
//  fault would send the investigation the wrong way.  This driver makes a setup fail there on
//  demand.  (The branch itself does run in successful setups since rev281: where the
//  multiplier block is rank deficient and the selection keeps too little explicit, the first
//  pass stalls, the trace projection promotes the multipliers of the null space to explicit
//  and the plan is rebuilt.  Model [1] below does exactly that, at DISPLAY_LEVEL 2 in sight.)
//
//  HOW.  CRONOS_FORCE_BAD_KEEP_EXPLICIT=1 (rev45) spoils the keep-explicit selection: where
//  the rank scan of the plan (ocplan.hpp) meets a claim that DEPENDS on the claims before it
//  -- the one to keep explicit -- it keeps the last independent one instead, once; and the
//  promotion that would rescue the plan (STRONG_PROJECT) is suppressed.  The dependent claim
//  is left to the Schur elimination, which cannot cover it: the search stalls, and nothing
//  rebuilds the plan.
//
//  THE INJECTION NEEDS A DEPENDENT CLAIM.  It acts only where two or more claims share
//  receiving rows and one of them depends on the others.  A model with no such claim sets up
//  under the flag exactly as without it, and says nothing about the branch.
//
//  WHAT THIS DOES AND DOES NOT VALIDATE.
//    DOES     -- that a setup can fail there; that the attribution is written (at
//                DISPLAY_LEVEL 2 and above; the driver's level was 1 and its lines were never
//                seen), names the selection, not the model, and that its figures agree with
//                one another.
//    DOES NOT -- reproduce the failure Option A exists for.  A genuinely inadequate selection
//                arises from the plan's own choice; this one is forced.  Do NOT read a run
//                under this flag as evidence about the hybrid's adequacy.
//
//  MODELS.
//    [1], [2]  OCFE_strongcorner's ladder 2 on one element in t and two in z:
//                  dc/dt - D d2c/dz2 = s      (reduce_order -> Dz_c)
//                  P - Rg c = 0               (a value-slaved state)
//                  u + K dP/dz = 0            (a derivative-slaved state)
//              Its multiplier block is rank deficient (rank 11 of 15) and the plan ends with
//              8 multipliers explicit: the dependent claims the injection needs.
//    [3]       The scalar_nest geometry (two 1-D fields a(z), b(y), 2 elements x 6 CGL each),
//              this driver's only model until 5 Dec 2026.  Along y it has two auxiliaries,
//              Dy_b and the derivative of the integral field int a b dz.  Each definition row
//              took the continuity of BOTH fields, the multiplier block had rank 5 of 6 and
//              one claim was kept explicit.  Since a definition row takes the continuity of
//              the field its own auxiliary differentiates (OCFEBASE::_sat_coupling, 4 Dec
//              2026) no claim depends on another there: nothing is kept explicit, and the
//              injection has nothing to act on.  Kept as the check of exactly that.
//
//  Run:
//    ./OCFE_hybrid_adequacy      # sets and unsets the flag itself; exit 0 when every check passes
// ============================================================================
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#ifndef OCFE_OCFESLV_HEADER
#define OCFE_OCFESLV_HEADER "ocfeslv.hpp"
#endif
#include OCFE_OCFESLV_HEADER

using namespace mc;

enum Fixture { DARCY, NEST };

struct Run
{
  bool        ok = false;                      // setup() succeeded
  size_t      nvar = 0, neqn = 0, ntrace = 0;  // collocation unknowns, rows, multipliers kept explicit
  std::string log;                             // what setup() wrote on std::cout
  bool square() const { return ok && nvar == neqn; }
};

static void common_options( OCFESLV& oc, int const display, double const sigma0 )
{
  oc.options.REDUCE.ORDER         = OCFESLV::Options::RED_FULL;
  oc.options.CLASSIFY.MODE        = OCFESLV::Options::CLASS_AUTO;
  oc.options.INTERFACE.IMPOSITION = OCFESLV::Options::IC_STRONG;   // the mode under test
  oc.options.INTERFACE.TYPE       = OCFESLV::Options::IC_AUTO;
  oc.options.INTERFACE.SAT_SIGMA0 = sigma0;
  oc.options.DISPLAY_LEVEL        = display;
}

static void sizes( OCFESLV const& oc, Run& r )
{
  r.ok = true; r.nvar = oc.n_colloc_sta(); r.neqn = oc.n_colloc_eqn(); r.ntrace = oc.n_colloc_trace();
}

// OCFE_strongcorner's ladder 2, one element in t, two in z, 4 LGL nodes.
static void setup_darcy( Run& r, int const display )
{
  double const Kperm = 0.5, Rg = 1.0, D_ax = 0.1, a_c = 0.3, b_c = 0.2;

  FFGraph DAG;
  FFVar t = DAG.add_var( "t" ), z = DAG.add_var( "z" );
  FFVar c = DAG.add_var( "c(t,z)" ), P = DAG.add_var( "P(t,z)" ), u = DAG.add_var( "u(t,z)" );
  FFPartial OpP;

  FFVar HEAT  = OpP( c, t ) - D_ax * OpP( OpP( c, z ), z ) - ( b_c - D_ax * ( 2.0 * a_c ) );
  FFVar EOS   = P - Rg * c;
  FFVar DARCY = u + Kperm * OpP( P, z );
  FFVar IC_c  = c - ( 1.0 + a_c * ( 1.0 - z ) * ( 1.0 - z ) );
  FFVar BC_Lc = c - ( 1.0 + a_c + b_c * t );
  FFVar BC_Uc = OpP( c, z );

  OCFESLV oc( &DAG );
  oc.add_domain( t, FFDom( 0., 1., 1, FFDom::LGL, 4 ) );
  oc.add_domain( z, FFDom( 0., 1., 2, FFDom::LGL, 4 ) );
  oc.add_state( c, { t, z } );
  oc.add_state( P, { t, z } );
  oc.add_state( u, { t, z } );
  oc.update_ref( c, [&]( OCFESLV::t_Coord const& cr ){ return 1.0 + a_c * std::pow( 1.0 - cr.at( z ), 2 ) + b_c * cr.at( t ); } );
  oc.update_ref( P, [&]( OCFESLV::t_Coord const& cr ){ return Rg * ( 1.0 + a_c * std::pow( 1.0 - cr.at( z ), 2 ) + b_c * cr.at( t ) ); } );
  oc.update_ref( u, [&]( OCFESLV::t_Coord const& cr ){ return 2.0 * Kperm * Rg * a_c * ( 1.0 - cr.at( z ) ); } );
  oc.set_evolution_domain( t );

  int const T_NO_LB = FFDom::ALL - FFDom::LB;
  int const Z_INT   = FFDom::ALL - FFDom::LB - FFDom::UB;
  oc.add_equation( HEAT,  { t, z }, { T_NO_LB,    Z_INT },      OCFESLV::EqnOptions( OCFESLV::EqnRole::INTERIOR, 0 ) );
  oc.add_equation( EOS,   { t, z }, { FFDom::ALL, FFDom::ALL }, OCFESLV::EqnOptions( OCFESLV::EqnRole::INTERIOR, 0 ) );
  oc.add_equation( DARCY, { t, z }, { FFDom::ALL, FFDom::ALL }, OCFESLV::EqnOptions( OCFESLV::EqnRole::INTERIOR, 0 ) );
  oc.add_equation( IC_c,  { t, z }, { FFDom::LB,  FFDom::ALL }, OCFESLV::EqnOptions( OCFESLV::EqnRole::INITIAL,  0 ) );
  oc.add_equation( BC_Lc, { t, z }, { T_NO_LB,    FFDom::LB },  OCFESLV::EqnOptions( OCFESLV::EqnRole::BOUNDARY, 0 ) );
  oc.add_equation( BC_Uc, { t, z }, { T_NO_LB,    FFDom::UB },  OCFESLV::EqnOptions( OCFESLV::EqnRole::BOUNDARY, 0 ) );

  common_options( oc, display, 10.0 );
  if( oc.setup() ) sizes( oc, r );
}

// The scalar_nest geometry: two 1-D fields, 2 elements x 6 CGL each, four lumped reductions.
static void setup_nest( Run& r, int const display )
{
  FFGraph DAG;
  FFVar z  = DAG.add_var( "z" ),    y  = DAG.add_var( "y" );
  FFVar a  = DAG.add_var( "a(z)" ), b  = DAG.add_var( "b(y)" );
  FFVar p1 = DAG.add_var( "p1" ),   p2 = DAG.add_var( "p2" ), p3 = DAG.add_var( "p3" ), p4 = DAG.add_var( "p4" );

  FFPartial  OpP;
  FFEval     OpEval;
  FFIntegral OpI;

  OCFESLV oc( &DAG );
  oc.add_domain( z, FFDom( 0., 1., 2, FFDom::CGL, 6 ) );
  oc.add_domain( y, FFDom( 0., 1., 2, FFDom::CGL, 6 ) );
  oc.add_state( a,  { z } );
  oc.add_state( b,  { y } );
  oc.add_state( p1, {} );
  oc.add_state( p2, {} );
  oc.add_state( p3, {} );
  oc.add_state( p4, {} );

  int const INT = FFDom::ALL - FFDom::LB - FFDom::UB;

  FFVar PDE_a = OpP( OpP( a, z ), z ) + 2.;
  FFVar PDE_b = OpP( OpP( b, y ), y ) + 2.;
  FFVar E1 = p1 - OpEval( OpI( a * b, z ), y, 0.5 );
  FFVar E2 = p2 - OpI( OpI( a * b, z ), y );
  FFVar E3 = p3 - OpEval( OpP( a, z ), z, 0.25 );
  FFVar E4 = p4 - OpEval( OpP( OpI( a * b, z ), y ), y, 0.25 );

  oc.add_equation( PDE_a, { z }, { INT },       OCFESLV::EqnOptions( OCFESLV::EqnRole::INTERIOR, 0 ) );
  oc.add_equation( a,     { z }, { FFDom::LB }, OCFESLV::EqnOptions( OCFESLV::EqnRole::BOUNDARY, 0 ) );
  oc.add_equation( a,     { z }, { FFDom::UB }, OCFESLV::EqnOptions( OCFESLV::EqnRole::BOUNDARY, 0 ) );
  oc.add_equation( PDE_b, { y }, { INT },       OCFESLV::EqnOptions( OCFESLV::EqnRole::INTERIOR, 0 ) );
  oc.add_equation( b,     { y }, { FFDom::LB }, OCFESLV::EqnOptions( OCFESLV::EqnRole::BOUNDARY, 0 ) );
  oc.add_equation( b,     { y }, { FFDom::UB }, OCFESLV::EqnOptions( OCFESLV::EqnRole::BOUNDARY, 0 ) );
  oc.add_equation( E1, {}, {}, OCFESLV::EqnOptions( OCFESLV::EqnRole::INTERIOR, 0 ) );
  oc.add_equation( E2, {}, {}, OCFESLV::EqnOptions( OCFESLV::EqnRole::INTERIOR, 0 ) );
  oc.add_equation( E3, {}, {}, OCFESLV::EqnOptions( OCFESLV::EqnRole::INTERIOR, 0 ) );
  oc.add_equation( E4, {}, {}, OCFESLV::EqnOptions( OCFESLV::EqnRole::INTERIOR, 0 ) );

  common_options( oc, display, 1.0 );
  if( oc.setup() ) sizes( oc, r );
}

// Set a model up with the flag set or not.  What setup() writes on std::cout is kept, then passed on: all of it,
// or the attribution lines alone (DISPLAY_LEVEL 2 also writes the timings of the setup, which no two runs share).
static Run setup( Fixture const fix, bool const inject, int const display, bool const attribution_only = false )
{
  Run r;
  if( inject ) ::setenv( "CRONOS_FORCE_BAD_KEEP_EXPLICIT", "1", 1 );
  else         ::unsetenv( "CRONOS_FORCE_BAD_KEEP_EXPLICIT" );
  std::ostringstream os;
  std::streambuf* const out = std::cout.rdbuf( os.rdbuf() );
  try{ if( fix == DARCY ) setup_darcy( r, display ); else setup_nest( r, display ); }
  catch( ... ){ r.ok = false; }
  std::cout.rdbuf( out );
  ::unsetenv( "CRONOS_FORCE_BAD_KEEP_EXPLICIT" );
  r.log = os.str();
  if( !attribution_only ) std::cout << r.log;
  else{
    std::istringstream is( r.log );
    for( std::string line; std::getline( is, line ); )
      if( line.find( "[hybrid-adequacy]" ) != std::string::npos ) std::cout << line << "\n";
  }
  return r;
}

// A figure of the LAST attribution line, "key=value"; -1 when the line or the key is not there.
static long figure( std::string const& log, std::string const& key )
{
  size_t const at = log.rfind( "[hybrid-adequacy] pivot stall:" );
  if( at == std::string::npos ) return -1;
  size_t const k = log.find( " " + key + "=", at );
  if( k == std::string::npos || k > log.find( '\n', at ) ) return -1;
  return std::strtol( log.c_str() + k + key.size() + 2, nullptr, 10 );
}

static int npass = 0, nfail = 0;
static void check( bool const ok, std::string const& what )
{
  std::cout << "  " << ( ok ? "PASS" : "FAIL" ) << "  " << what << "\n";
  ( ok ? npass : nfail )++;
}

static void report( char const* name, Run const& r )
{
  std::cout << "\n  " << name << ": setup=" << ( r.ok ? "ok" : "failed" );
  if( r.ok ) std::cout << " nvar=" << r.nvar << " neqn=" << r.neqn << " kept explicit=" << r.ntrace;
  std::cout << "\n";
}

int main()
{
  std::cout << "================================================================\n"
            << "  hybrid-adequacy attribution: exercise the IC_STRONG stall branch\n"
            << "================================================================\n";

  // ---- 1. baseline: the plan's own selection --------------------------------------------
  std::cout << "\n---- [1] BASELINE (CRONOS_FORCE_BAD_KEEP_EXPLICIT unset): c, P = Rg c, u = -K dP/dz ----\n\n";
  Run const b = setup( DARCY, false, 1 );
  report( "baseline", b );
  check( b.ok && b.square(), "the baseline sets up, square" );
  check( b.ok && b.ntrace > 0, "its plan ends with multipliers explicit: the model has the dependent claims the injection needs" );

  // ---- 2. injected: the selection spoiled; the elimination must stall ---------------------
  std::cout << "\n---- [2] FAULT INJECTED (CRONOS_FORCE_BAD_KEEP_EXPLICIT=1), DISPLAY_LEVEL 2: the attribution lines, one pair a pass ----\n"
            << "  NOTE: setup failing here is the PASS condition, not a regression.\n\n";
  Run const f = setup( DARCY, true, 2, true );
  report( "injected", f );
  bool const stalled = !f.ok && f.log.find( "[hybrid-adequacy] pivot stall" ) != std::string::npos;
  check( !f.ok, "the injected setup fails" );
  check( stalled, "at the pivot search of the IC_STRONG elimination, with its attribution written" );
  check( stalled && f.log.find( "SELECTION INADEQUATE" ) != std::string::npos
                 && f.log.find( "PIVOT SEARCH DEFECT" ) == std::string::npos
                 && f.log.find( "** STRUCTURAL" ) == std::string::npos,
         "and it names the selection, not the pivot search or the model" );
  long const at = figure( f.log, "stalled_at" ),  re = figure( f.log, "rank(B_eliminated)" ), ne = figure( f.log, "ntrace_elim" ),
             ra = figure( f.log, "rank(B_all)" ), ma = figure( f.log, "m_all_tau" ), kk = figure( f.log, "k" ),
             nx = figure( f.log, "n_explicit" );
  check( stalled && at >= 0 && at == re && re < ne && ma == ne + nx && kk == ma - ra,
         "its figures agree: stalled at rank(B_eliminated) < ntrace_elim; m_all_tau = ntrace_elim + n_explicit; k = m_all_tau - rank(B_all)" );
  if( f.ok && !( b.ok && b.ntrace > 0 ) )
    std::cout << "    The baseline has no multiplier explicit: no claim depends on another, the injection had\n"
                 "    nothing to act on.  The MODEL lost what this driver needs; this says nothing about the flag\n"
                 "    or the branch.  Give [1], [2] a model with a rank-deficient multiplier block.\n";
  else if( f.ok )
    std::cout << "    The injected setup did NOT fail although the baseline has multipliers explicit: either the\n"
                 "    flag is not read (the keep-explicit scan of ocplan.hpp, the promotion of the trace\n"
                 "    projection) or another path now rescues the plan -- worth knowing.\n";

  // ---- 3. a model without a dependent claim: the injection is not felt ---------------------
  std::cout << "\n---- [3] NO DEPENDENT CLAIM: the scalar_nest geometry, with and without the flag ----\n\n";
  Run const n0 = setup( NEST, false, 1 );
  report( "baseline", n0 );
  Run const n1 = setup( NEST, true, 1 );
  report( "injected", n1 );
  check( n0.ok && n0.square() && n0.ntrace == 0,
         "square with no multiplier kept explicit: each definition row takes the continuity of its own field" );
  check( n0.ok && n1.ok && n1.nvar == n0.nvar && n1.neqn == n0.neqn && n1.ntrace == n0.ntrace,
         "the flag changes nothing where no claim depends on another" );

  std::cout << "\n================================================================\n"
            << "  OCFE_hybrid_adequacy: " << npass << " passed, " << nfail << " failed"
            << ( nfail ? "" : " -- ALL PASS" ) << "\n";
  std::cout << "================================================================\n";
  return nfail ? 1 : 0;
}

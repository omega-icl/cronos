// ODESLV_LIFTcopies.cpp -- what a solver leaves behind: in the user DAG at its setup, and on the heap when it goes.
// ====================================================================================================================
//   dx/dt = -(p0 + p1) x,  x(0) = 1:  x(t) = exp( -(p0 + p1) t );  NE interior times t_k = k/(NE+1), c = 0.5
//   A  F = sum_k ( x(t_k) - c )^2          NONLINEAR in the point values: lifted into NE hidden states, one transition
//                                          and one stop system per t_k (BASE_DE::_lift_nonlinear_outputs)
//   B  F = sum_k ( ( x - c )^2 )( t_k )    the same number, AFFINE in its point evaluations: not lifted
// A DAG that holds an FFODESLV operation holds a COPY of the solver, and FFGraph::veval makes one per thread at every
// call: whatever a copy leaves in the user DAG or on the heap is left once per thread and per call.  Two defects, found
// on the misfit of a neural ODE written as A over 240 point values (10 Dec 2026: 313 MB per veval call on 2 threads):
//   - the stop systems of the transitions were raw pointers that no destructor deleted;
//   - the test "is the output affine in its reductions?" was made in the user DAG, which kept its placeholders, the
//     output over them and its derivatives at every setup -- of every copy too.
//     A1, B1  value and adjoint gradient == closed form
//     A2, B2  the setup of a copy adds NOTHING to the user DAG; that of B's original neither (an affine output)
//     A3, B3  a copy set up, solved and destroyed returns every heap block it took (live blocks: operator new counted)
//     C1      FFODESLV on A in a DAG, FFGraph::veval on 2 threads == serial, bitwise
//     C2      repeated veval calls: no heap block more after a call than after the one before

#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <new>
#include <string>
#include <vector>
#include "ffde.hpp"

// every allocation of the program is counted: the number of blocks alive is what the checks compare
static std::atomic<long long> nlive{ 0 };
void* operator new( std::size_t n ){ void* p = std::malloc( n? n: 1 ); if( !p ) throw std::bad_alloc(); ++nlive; return p; }
void operator delete( void* p ) noexcept { if( p ){ --nlive; std::free( p ); } }
void operator delete( void* p, std::size_t ) noexcept { operator delete( p ); }

using namespace mc;
static int npass = 0, nfail = 0;
static void check( bool c, std::string const& w ){ std::printf( "  %s  %s\n", c? "PASS": "FAIL", w.c_str() ); c? ++npass: ++nfail; }
static std::string num( double v ){ char b[32]; std::snprintf( b, sizeof b, "%.2e", v ); return b; }

unsigned const NE = 6, NCOPY = 4;
double const c0 = 0.5;
static double tk( unsigned k ){ return k/( NE + 1. ); }
static void closed( double p0, double p1, double& F, double& dF ){          // F and dF/dp0 = dF/dp1
  F = dF = 0.;
  for( unsigned k = 1; k <= NE; ++k ){ double const x = std::exp( -( p0 + p1 )*tk( k ) ); F += ( x - c0 )*( x - c0 ); dF += -2.*tk( k )*x*( x - c0 ); } }

struct Model { FFGraph DAG; ODESLVS_CVODES IVP{ &DAG }; FFVar t, x, p0, p1; };
static void declare( Model& M, bool const lifted )
{
  auto& G = M.DAG;  auto& I = M.IVP;  FFPartial OpP;  FFEval OpE;
  M.t = G.add_var( "t" );  M.x = G.add_var( "x(t)" );  M.p0 = G.add_var( "p0" );  M.p1 = G.add_var( "p1" );
  I.add_domain( M.t, FFDom( 0., 1., 1 ) );  I.set_evolution_domain( M.t );
  I.add_state( M.x, {M.t} );  I.add_input( M.p0 );  I.add_input( M.p1 );
  I.add_equation( OpP( M.x, M.t ) + ( M.p0 + M.p1 )*M.x, {M.t}, {FFDom::ALL - FFDom::LB}, FFModel::EqnOptions( FFModel::EqnRole::INTERIOR, 0 ) );
  I.add_equation( M.x - 1.,                              {M.t}, {FFDom::LB},              FFModel::EqnOptions( FFModel::EqnRole::INITIAL,  0 ) );
  FFVar F = 0.;
  for( unsigned k = 1; k <= NE; ++k ) F += lifted? sqr( OpE( M.x, M.t, tk( k ) ) - c0 ): OpE( sqr( M.x - c0 ), M.t, tk( k ) );
  I.add_output( F );
  I.options.SOLVE.VERBOSE = false;
  I.options.SOLVE.ATOL = I.options.SOLVE.ATOLB = I.options.SOLVE.RTOL = I.options.SOLVE.RTOLB = 1e-11;
}

static void part( char const tag, bool const lifted )
{
  std::string const T( 1, tag );
  std::printf( "\n--- PART %c: %s\n", tag, lifted? "F = sum_k ( x(t_k) - c )^2, lifted into hidden states": "F = sum_k ( (x - c)^2 )(t_k), affine in its evaluations" );
  Model M;  declare( M, lifted );
  size_t const nv0 = M.DAG.Vars().size(), no0 = M.DAG.Ops().size();
  bool const ok = M.IVP.setup();
  check( ok && M.IVP.nx() == ( lifted? 1 + NE: 1 ), T + "0 sets up, with " + std::to_string( lifted? 1 + NE: 1 ) + " state(s)" );
  if( !ok ){ std::printf( "  %s\n", M.IVP.extract_error().c_str() ); return; }
  size_t const nv1 = M.DAG.Vars().size(), no1 = M.DAG.Ops().size();
  if( !lifted ) check( nv1 == nv0 && no1 == no0, T + "2 the setup of an affine output adds nothing to the user DAG ("
                       + std::to_string( nv0 ) + " -> " + std::to_string( nv1 ) + " variables)" );

  double const P0 = 0.7, P1 = 0.4;  double F0, dF0;  closed( P0, P1, F0, dF0 );
  std::vector<double> Q( M.IVP.np() );
  size_t const i0 = M.IVP.parameter_index( M.p0 )[0], i1 = M.IVP.parameter_index( M.p1 )[0];  Q[i0] = P0;  Q[i1] = P1;
  bool const oa = M.IVP.solve_asens( Q ) == ODESLVS_CVODES::STATUS::NORMAL;
  double const F = oa? M.IVP.val_function()[0]: 0.;  auto const Ga = M.IVP.val_function_gradient();
  double const eF = oa? std::fabs( F - F0 ): 1., eG = oa? std::max( std::fabs( Ga[i0][0] - dF0 ), std::fabs( Ga[i1][0] - dF0 ) ): 1.;
  check( eF < 1e-8, T + "1 value == closed form (" + num( eF ) + ")" );
  check( eG < 1e-7, T + "1 adjoint gradient == closed form (" + num( eG ) + ")" );

  // copies: set up from the original, solved, destroyed
  std::vector<long long> live;  live.reserve( NCOPY );  bool same = true;
  for( unsigned c = 0; c < NCOPY; ++c ){
    { ODESLVS_CVODES C;
      bool const oc = C.setup( M.IVP ) && C.solve_asens( Q ) == ODESLVS_CVODES::STATUS::NORMAL;
      same = same && oc && C.val_function()[0] == F && C.val_function_gradient() == Ga; }
    live.push_back( nlive.load() );
  }
  check( same, T + "1 " + std::to_string( NCOPY ) + " copies: value and gradient BITWISE those of the original" );
  check( M.DAG.Vars().size() == nv1 && M.DAG.Ops().size() == no1, T + "2 the setup of a copy adds nothing to the user DAG ("
         + std::to_string( nv1 ) + " -> " + std::to_string( M.DAG.Vars().size() ) + " variables after " + std::to_string( NCOPY ) + " copies)" );
  long long grow = 0;  for( unsigned c = 1; c < NCOPY; ++c ) grow = std::max( grow, std::llabs( live[c] - live[c-1] ) );
  check( grow == 0, T + "3 a copy set up, solved and destroyed returns its heap blocks (" + std::to_string( live[1] - live[0] )
         + " more blocks alive after a copy than after the one before)" );
}

int main()
{
  std::printf( "================================================================\n"
               "  ODESLV_LIFTcopies: what a solver leaves in the user DAG and on the heap\n"
               "================================================================\n" );
  part( 'A', true );
  part( 'B', false );

  std::printf( "\n--- PART C: FFODESLV on A in a DAG, FFGraph::veval on 2 threads\n" );
  { Model M;  declare( M, true );
    if( !M.IVP.setup() ){ check( false, "C0 sets up" ); }
    else{
      FFGraph NLP;  std::vector<FFVar> P{ NLP.add_var( "P0" ), NLP.add_var( "P1" ) };
      FFODESLV Op;
      std::vector<FFVar> const Y = Op( { { M.p0, std::vector<FFVar>{ P[0] } }, { M.p1, std::vector<FFVar>{ P[1] } } }, &M.IVP, FFODESLV::COPY );
      std::vector<FFVar> dep( Y );
      { auto const dY = NLP.BAD( Y, P );  dep.insert( dep.end(), dY.begin(), dY.end() ); }     // value, then the gradient
      unsigned const NS = 6;
      std::vector<std::vector<double>> scen( NS ), ser( NS ), thr;
      for( unsigned s = 0; s < NS; ++s ){ scen[s] = { 0.5 + 0.1*s, 0.4 };  ser[s].resize( dep.size() );  NLP.eval( dep, ser[s], P, scen[s] ); }
      double eF = 0.;
      for( unsigned s = 0; s < NS; ++s ){ double F0, dF0;  closed( scen[s][0], scen[s][1], F0, dF0 );  eF = std::max( eF, std::fabs( ser[s][0] - F0 ) + std::fabs( ser[s][1] - dF0 ) ); }
      check( eF < 1e-7, "C0 serial eval of the operation and its gradient == closed form, " + std::to_string( NS ) + " scenarios (" + num( eF ) + ")" );
      NLP.options.MAXTHREAD = 2;
      std::vector<long long> live;  live.reserve( NCOPY );  bool same = true;
      for( unsigned c = 0; c < NCOPY; ++c ){
        thr.clear();  NLP.veval( dep, thr, P, scen );
        same = same && thr == ser;
        thr.clear();  thr.shrink_to_fit();
        live.push_back( nlive.load() );
      }
      check( same, "C1 veval on 2 threads == serial, BITWISE, at each of " + std::to_string( NCOPY ) + " calls" );
      long long grow = 0;  for( unsigned c = 1; c < NCOPY; ++c ) grow = std::max( grow, std::llabs( live[c] - live[c-1] ) );
      check( grow == 0, "C2 repeated veval calls keep no heap block (" + std::to_string( live[1] - live[0] ) + " more blocks alive after a call than after the one before)" );
    }
  }

  std::printf( "\n  ODESLV_LIFTcopies: %d passed, %d failed -- %s\n", npass, nfail, nfail? "FAILURES": "ALL PASS" );
  return nfail? 1: 0;
}

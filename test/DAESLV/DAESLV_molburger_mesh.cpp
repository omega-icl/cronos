////////////////////////////////////////////////////////////////////////
// DAESLV_molburger_mesh -- Burgers' equation u_t + u u_x = eps u_xx on (0,1), u = 0 at both ends,
// u(0,x) = sin(2 pi x) + 0.5 sin(pi x), by the method of lines (IC_STRONG, CLOSURE_GALERKIN), on a fixed mesh
// and on a moving mesh (FFModel::set_moving_mesh, MMPDE5 with the arc-length monitor of u). Writes, for plotting:
//   burger_fixed.dat    t  x  u          one line per node, a blank line after each output time
//   burger_moving.dat   t  x  u          x the node's position at time t
//   burger_mesh.dat     t  s_0 ... s_N   the element boundaries of the moving mesh
// Usage: DAESLV_molburger_mesh [eps [elements]]   (defaults: 1e-2, 10 elements of 8 nodes; t in [0, 0.5])
////////////////////////////////////////////////////////////////////////

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include "daeslv_idas.hpp"
using namespace mc;

static void burger( double const eps, size_t const N, bool const moving )
{
  double const PI = 3.14159265358979323846, TF = 0.5;
  size_t const NT = 50;                                             // output times: the ends of the NT elements in t
  FFGraph G;  DAESLV_IDAS S( &G );  FFPartial OpP;
  FFVar t = G.add_var( "t" ), x = G.add_var( "x" ), u = G.add_var( "u" ), Eps = G.add_var( "eps" );
  S.add_domain( t, FFDom( 0., TF, NT, FFDom::LGR, 2 ) );
  S.add_domain( x, FFDom( 0., 1., N, FFDom::LGL, 8 ) );
  S.set_evolution_domain( t );
  S.set_constant( { Eps }, { eps } );                              // the viscosity: a constant of the model, with its value
  int const ALL = FFDom::ALL, LB = FFDom::LB, UB = FFDom::UB;
  S.add_state( u, { t, x } );
  S.add_equation( OpP( u, t ) + u*OpP( u, x ) - Eps*OpP( u, { { x, 2 } } ), { t, x }, { ALL-LB, ALL-LB-UB }, FFModel::EqnRole::INTERIOR );
  S.add_equation( u - ( sin( 2.*PI*x ) + 0.5*sin( PI*x ) ), { t, x }, { LB, ALL }, FFModel::EqnRole::INITIAL );
  S.add_equation( u, { t, x }, { ALL-LB, LB }, FFModel::EqnRole::BOUNDARY );
  S.add_equation( u, { t, x }, { ALL-LB, UB }, FFModel::EqnRole::BOUNDARY );
  S.update_ref( u, [x, PI]( FFModel::t_Coord const& c ){ return std::sin( 2.*PI*c.at( x ) ) + 0.5*std::sin( PI*c.at( x ) ); } );
  if( moving ){ FFModel::MovingMesh mm;  mm.TAU = 2.;  mm.SIGMA = 1.;  mm.STATES = { u };  S.set_moving_mesh( x, mm ); }

  S.options.INTERFACE.IMPOSITION = OCFEMOL::Options::IC_STRONG;
  S.options.INTERFACE.CLOSURE    = OCFEMOL::Options::CLOSURE_GALERKIN;
  S.options.SOLVE.RTOL = S.options.SOLVE.ATOL = 1e-8;  S.options.SOLVE.NMAX = 20000;
  S.options.DISPLAY_LEVEL = 0;  S.options.SOLVE.VERBOSE = 0;
  if( !S.setup() || S.solve( { { Eps, { eps } } } ) != DAESLV_IDAS::NORMAL ){   // the constant by name, as for any model
    std::printf( "%s mesh: failed -- %s\n", moving? "moving": "fixed", S.extract_error().c_str() );  return; }

  // the nodal values of u at each output time, and the element boundaries (fixed: the declared ones)
  auto const& VS = S.val_state();  auto const* M = S.semidiscrete_model();
  auto const& cu = M->field_columns( u );  auto const& nod = M->field_nodes( u );
  std::vector<FFVar> const s = S.moving_mesh( x );                 // empty on the fixed mesh
  FILE* fu = std::fopen( moving? "burger_moving.dat": "burger_fixed.dat", "w" );
  FILE* fs = moving? std::fopen( "burger_mesh.dat", "w" ): nullptr;
  for( size_t k = 0; k < VS.size(); ++k ){
    double const tk = TF*k/( VS.size() - 1. );
    std::vector<double> b( N + 1 );
    for( size_t j = 0; j <= N; ++j )
      b[j] = !moving? (double)j/N: s[j].cst()? s[j].num().val(): VS[k][ M->field_columns( s[j] ).at( 0 ) ];
    if( fs ){ std::fprintf( fs, "%.6e", tk );  for( double v : b ) std::fprintf( fs, " %.10e", v );  std::fprintf( fs, "\n" ); }
    for( size_t i = 0; i < cu.size(); ++i ){
      double xi = 0.;  for( auto const& [dv, z] : nod[i] ) if( dv.id() == x.id() ) xi = z;
      size_t const e = std::min<size_t>( N - 1, (size_t)std::max( 0., std::floor( N*xi - 1e-9 ) ) );
      double const xk = b[e] + ( b[e+1] - b[e] )*( N*xi - e );    // the map is affine in each element
      std::fprintf( fu, "%.6e %.10e %.10e\n", tk, xk, VS[k][ cu[i] ] ); }
    std::fprintf( fu, "\n" ); }
  std::fclose( fu );  if( fs ) std::fclose( fs );
  std::printf( "%s mesh: %zu unknowns, %zu integration steps, %zu output times written\n",
               moving? "moving": "fixed ", (size_t)S.nx(), (size_t)S.stats_solve.numSteps, VS.size() );
}

int main( int argc, char** argv )
{
  double const eps = argc > 1? std::atof( argv[1] ): 1e-2;
  size_t const N   = argc > 2? (size_t)std::atoi( argv[2] ): 10;
  std::printf( "Burgers, eps = %g, %zu elements of 8 nodes\n", eps, N );
  burger( eps, N, false );
  burger( eps, N, true );
  return 0;
}

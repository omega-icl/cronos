////////////////////////////////////////////////////////////////////////
// DAESLV_molnatural -- INTERFACE.CLOSURE = CLOSURE_GALERKIN in two and three space directions (14 Nov 2026): the closure
// where four (eight) elements meet, and THE NODE RULE for flux boundary conditions at edges and corners.
//   u_t + U . grad u - D lap u = f on the unit square / cube, D = 0.02, manufactured: u = exp(-t) ( 1 + sin(2 pi x + 0.7)
//   cos(2 pi y + 0.4) [ cos(2 pi z + 0.2) ] ), U = (1.3, 0.7 [, 0.4]); tensor Gauss-Lobatto elements; max nodal error at t = 0.5.
// The numbers gated are those of an emulator of the scheme -- the spectral-element weak form with quadrature at the nodes,
// solved exactly in time -- written before the library was changed (convdiff2d_boundary_closure.py, convdiff_nd_weak.py).
//   (A) 2-D, Dirichlet on the four sides: the closure where four elements meet.  One of the four flux jumps was left out
//       there by the plan's corner rule (1.321e-2 on 2 x 2 for 1.312e-2; 5.16e-4 on 4 x 4 for 3.62e-4).
//   (B) 2-D, a Robin condition on x = 0, a Neumann condition on y = 0, Dirichlet on x = 1 and y = 1, declared as a collocated
//       model would (the x faces on the interior of y, the y faces on all of x: the masks give the three corners to the
//       y faces).  The corner (0,0) is on two flux faces: its row is the balance row with BOTH conditions.  The corner (1,0)
//       is on a flux face and a Dirichlet face: it is the Dirichlet condition's.  The method of lines.
//   (C) the same on OCFESLV, and under IC_TRACE.
//   (D) refused by name: a flux condition declared on a corner alone.
//   (E) 3-D: Dirichlet on the six faces (eight elements meet at a point), then Robin on x = 0, Neumann on y = 0 and z = 0
//       (a corner on three flux faces, edges on two).  Skipped with --no3d (about 100 s).
//   (F) a direction no row differentiates along (24 Nov 2026):  u_t - D u_xx = f  on the square, y a parameter of the data,
//       elements in both directions; OCFESLV.  The claims of u across the faces of y are received by no row: under either
//       closure they consume a row copy (OCPlan).  Until 24 Nov the closure made them multipliers -- with nothing to
//       receive them IC_STRONG's elimination stalled (OCFE_autoelim under CRONOS_GALERKIN = 1) and IC_TRACE kept 66
//       multipliers nothing determined, a Jacobian with as many empty columns (SuperLU may not survive it).
//       [The method of lines refuses this model under either closure -- structural index > 1 -- as before.]
//   (G) an essential condition that READS ANOTHER STATE on a face the elements of the other direction cross: u = w(t,y)
//       on x = 0 (OCFE_PDE2: the liquid's surface value given by the gas).  At a node of that face on a face of y, both
//       copies of u have that condition as their row; the claim of u there has no row to receive it and no copy to
//       consume, and is not made (OCPlan).  Until 24 Nov it was a multiplier with an empty column: IC_STRONG stalled.
//   (H) the closure on Chebyshev-Gauss-Lobatto elements (24 Nov 2026): (A) and (B) on 4 x 4.
//   (I) Gauss and Radau elements along a direction (25 Nov 2026), OCFESLV: (A) and (B) on 4 x 4 with a family per direction.
//       Where a face of a direction without nodes at its faces crosses a face of the other: an end-most node that is not on
//       its face is no corner (the plan's corner rule would consume a balance row there), and a flux condition of the other
//       face is not cut at it.  Refused by name: Gauss elements along one direction with a second direction without a
//       node at each end.  [The method of lines does not take such elements with a second-order operator: (H) of
//       DAESLV_molburger.]
////////////////////////////////////////////////////////////////////////
#include <cstdio>
#include <cstring>
#include <sstream>
#include <iostream>
#include "ocfeslv.hpp"
#include "daeslv_idas.hpp"
using namespace mc;

static int npass = 0, nfail = 0;
static void check( bool ok, std::string const& w ){ std::printf( "  %s  %s\n", ok? "PASS": "FAIL", w.c_str() );  if( ok ) ++npass; else ++nfail; }
static double const DC = 0.02, UX = 1.3, UY = 0.7, UZ = 0.4, TEND = 0.5, P2 = 2.*M_PI;
static double exact( double t, double x, double y, double z, bool d3 ){ return std::exp( -t )*( 1. + std::sin( P2*x + 0.7 )*std::cos( P2*y + 0.4 )*( d3? std::cos( P2*z + 0.2 ): 1. ) ); }

static FFDom::TYPE NODES = FFDom::LGL;                     // the family of the space elements (F)
static int NODESY = -1;                                    // ... along y, where it is another one (I)
struct Run { bool ok = false;  double err = -1., e00 = 0., e10 = 0.;  size_t nx = 0;  std::string why;  std::vector<double> u; };
enum { STRONG = 0, GALERKIN, GTRACE };

// bc: 0 Dirichlet on every side; 1 Robin on x = 0, Neumann on the lower faces of y (and z), Dirichlet on the upper faces;
//     2 as 1 in 2-D, with the corner (0,0) declared alone as a flux condition (to be refused);
//     3 (2-D) the equation  u_t - D u_xx = f  with u given on x = 0 and x = 1 for every y: nothing is differentiated along y
//     4 (2-D) as 0, with the value on x = 0 given by ANOTHER STATE, w(t,y) = the exact solution there:  u - w = 0
template <typename SLV> static void declare( SLV& S, FFGraph& G, FFVar& t, FFVar& x, FFVar& y, FFVar& z, FFVar& U, size_t nex, size_t ney, size_t nn, int bc, bool d3, size_t net, size_t nnt )
{
  FFPartial OpP;
  t = G.add_var("t"); x = G.add_var("x"); y = G.add_var("y"); if( d3 ) z = G.add_var("z"); U = G.add_var("U");
  FFVar const sx = sin( P2*x + 0.7 ), cx = cos( P2*x + 0.7 ), sy = sin( P2*y + 0.4 ), cy = cos( P2*y + 0.4 ), et = exp( -t );
  FFVar sz = 0., cz = 1.;  if( d3 ){ sz = sin( P2*z + 0.2 );  cz = cos( P2*z + 0.2 ); }
  FFVar const UE = et*( 1. + sx*cy*cz ), UEx = et*P2*cx*cy*cz, UEy = -et*P2*sx*sy*cz, UEz = -et*P2*sx*cy*sz, LAP = -( d3? 3.: 2. )*P2*P2*et*sx*cy*cz;
  FFVar FE = -UE + UX*UEx + UY*UEy - DC*LAP, PDE = OpP(U,t) + UX*OpP(U,x) + UY*OpP(U,y) - DC*( OpP(U,{x,2}) + OpP(U,{y,2}) );
  if( d3 ){ FE = FE + UZ*UEz;  PDE = PDE + UZ*OpP(U,z) - DC*OpP(U,{z,2}); }
  PDE = PDE - FE;
  if( bc == 3 ) PDE = OpP(U,t) - DC*OpP(U,{x,2}) - ( -UE + DC*P2*P2*et*sx*cy );
  S.add_domain( t, FFDom( 0., TEND, net, FFDom::LGR, nnt ) );  S.add_domain( x, FFDom( 0., 1., nex, NODES, nn ) );  S.add_domain( y, FFDom( 0., 1., ney, NODESY < 0? NODES: (FFDom::TYPE)NODESY, nn ) );
  if( d3 ) S.add_domain( z, FFDom( 0., 1., nex, NODES, nn ) );
  S.set_evolution_domain( t );
  std::vector<FFVar> dv = { t, x, y };  if( d3 ) dv.push_back( z );
  S.add_state( U, dv );  S.update_ref( U, 1. );
  int const ALL = FFDom::ALL, LB = FFDom::LB, UB = FFDom::UB, TI = ALL - LB, II = ALL - LB - UB;
  typename SLV::EqnOptions io( SLV::EqnRole::INTERIOR, 0 ), ib( SLV::EqnRole::BOUNDARY, 0 ), ii( SLV::EqnRole::INITIAL, 0 );
  auto add = [&]( FFVar const& e, int mx, int my, int mz, typename SLV::EqnOptions const& o, int mt ){
    std::vector<int> m = { mt, mx, my };  if( d3 ) m.push_back( mz );  S.add_equation( e, dv, m, o ); };
  add( U - UE, ALL, ALL, ALL, ii, LB );
  if( bc == 3 ){ add( PDE, II, ALL, ALL, io, TI );  add( U - UE, LB, ALL, ALL, ib, TI );  add( U - UE, UB, ALL, ALL, ib, TI );  return; }
  add( PDE, II, II, II, io, TI );
  // the x faces on the interior of y (and z); the y faces on all of x (and the interior of z); the z faces on all of x and y
  FFVar const robin = UX*U - DC*OpP(U,x) - ( UX*UE - DC*UEx ), neuy = OpP(U,y) - UEy, dir = U - UE;
  if( bc == 4 ){                                                  // the surface value read from a state along y
    FFVar W = G.add_var("W");  S.add_state( W, { t, y } );  S.update_ref( W, 1. );
    S.add_equation( W - et*( 1. + std::sin( 0.7 )*cy ), { t, y }, { ALL, ALL }, io );
    add( U - W, LB, II, II, ib, TI );  add( dir, ALL, LB, II, ib, TI );  add( dir, UB, II, II, ib, TI );  add( dir, ALL, UB, II, ib, TI );  return; }
  add( bc? robin: dir, LB, II, II, ib, TI );
  if( bc == 2 ){ add( neuy, ALL - LB, LB, II, ib, TI );  add( neuy, LB, LB, II, ib, TI ); }
  else add( bc? neuy: dir, ALL, LB, II, ib, TI );
  if( d3 ){ FFVar const neuz = OpP(U,z) - UEz;  add( bc? neuz: dir, ALL, ALL, LB, ib, TI ); }
  add( dir, UB, II, II, ib, TI );  add( dir, ALL, UB, II, ib, TI );  if( d3 ) add( dir, ALL, ALL, UB, ib, TI );
}
static std::string refusal( std::string const& m ){ size_t p = m.find( "CLOSURE_GALERKIN:" );  if( p == std::string::npos ) p = m.find( "**" );  return p == std::string::npos? std::string( "setup failed" ): m.substr( p, 400 ); }
static void tally( Run& R, double xv, double yv, double zv, double v, bool d3 ){
  double const e = std::fabs( v - exact( TEND, xv, yv, zv, d3 ) );  R.err = std::max( R.err, e );  R.u.push_back( v );
  bool const x0 = xv < 1e-12, x1 = xv > 1. - 1e-12, y0 = yv < 1e-12, z0 = !d3 || zv < 1e-12;
  if( x0 && y0 && z0 ) R.e00 = std::max( R.e00, e );  if( x1 && y0 && z0 ) R.e10 = std::max( R.e10, e ); }

static Run mol( size_t nex, size_t ney, size_t nn, int bc, int imp, bool d3 = false, double tol = 1e-10 )
{
  Run R;  std::ostringstream os;  auto* old = std::cerr.rdbuf( os.rdbuf() );
  try{
    FFGraph G;  DAESLV_IDAS S( &G );  FFVar t, x, y, z, U;  declare( S, G, t, x, y, z, U, nex, ney, nn, bc, d3, 1, 2 );
    S.options.INTERFACE.IMPOSITION = imp == GTRACE? OCFEMOL::Options::IC_TRACE: OCFEMOL::Options::IC_STRONG;
    if( imp != STRONG ) S.options.INTERFACE.CLOSURE = OCFEMOL::Options::CLOSURE_GALERKIN;
    S.options.DISPLAY_LEVEL = 0;  S.options.SOLVE.VERBOSE = 0;  S.options.SOLVE.RTOL = S.options.SOLVE.ATOL = tol;  S.options.SOLVE.NMAX = 500000;
    if( !S.setup() ) R.why = refusal( os.str() );
    else if( S.solve( std::vector<FFModel::InputVal>{} ) != DAESLV_IDAS::NORMAL ) R.why = "solve: " + S.extract_error();
    else{ auto const& X = S.val_state().back();  auto const* M = S.semidiscrete_model();  auto const& col = M->field_columns( U );  auto const& nod = M->field_nodes( U );
      R.nx = S.nx();  R.err = 0.;
      for( size_t k = 0; k < col.size(); ++k ){ double xv = 0., yv = 0., zv = 0.;
        for( auto const& [dv, c] : nod[k] ){ if( dv.id() == x.id() ) xv = c;  else if( dv.id() == y.id() ) yv = c;  else if( d3 && dv.id() == z.id() ) zv = c; }
        tally( R, xv, yv, zv, X[col[k]], d3 ); }
      R.ok = true; }
  }
  catch( std::exception const& e ){ R.why = std::string( "threw: " ) + e.what(); }
  catch( ... ){ R.why = "threw"; }
  std::cerr.rdbuf( old );  return R;
}
static Run ocfe( size_t ne, size_t nn, int bc, size_t net, int imp = GALERKIN, size_t ney = 0 )
{
  Run R;  std::ostringstream os;  auto* old = std::cerr.rdbuf( os.rdbuf() );
  try{
    if( !ney ) ney = ne;
    FFGraph G;  OCFESLV S( &G );  FFVar t, x, y, z, U;  declare( S, G, t, x, y, z, U, ne, ney, nn, bc, false, net, 4 );
    S.options.INTERFACE.IMPOSITION = imp == GTRACE? OCFESLV::Options::IC_TRACE: OCFESLV::Options::IC_STRONG;  if( imp != STRONG ) S.options.INTERFACE.CLOSURE = OCFESLV::Options::CLOSURE_GALERKIN;
    S.options.DISPLAY_LEVEL = 0;  S.options.SOLVE.MARCHING = true;  S.options.SOLVE.RES_TOL = 1e-10;  S.options.SOLVE.MAX_ITER = 60;
    if( !S.setup() ) R.why = refusal( os.str() );
    else{ std::vector<double> var, inp;  S.init( var, inp );  R.nx = var.size();
      if( !S.solve( var.data(), nullptr, nullptr ).converged ) R.why = "not converged";
      else{ static double const l5[5] = { -1., -0.6546536707079771, 0., 0.6546536707079771, 1. };  R.err = 0.;
        for( size_t ex = 0; ex < ne && nn == 5; ++ex ) for( size_t i = 0; i < nn; ++i ) for( size_t ey = 0; ey < ney; ++ey ) for( size_t j = 0; j < nn; ++j ){
          double const xv = ( ex + 0.5 + 0.5*l5[i] )/ne, yv = ( ey + 0.5 + 0.5*l5[j] )/ney;  typename OCFESLV::t_Coord pt;  pt[t] = TEND;  pt[x] = xv;  pt[y] = yv;
          tally( R, xv, yv, 0., S.eval_colloc<double>( U, pt, var.data(), nullptr, nullptr ), false ); }
        R.ok = !R.u.empty(); } }
  }
  catch( std::exception const& e ){ R.why = std::string( "threw: " ) + e.what(); }
  catch( ... ){ R.why = "threw"; }
  std::cerr.rdbuf( old );  return R;
}
static bool near( Run const& R, double ref, double rel = 1e-3 ){ return R.ok && std::fabs( R.err - ref ) <= rel*ref; }
static std::string show( Run const& R ){ char b[160];  if( R.ok ) std::snprintf( b, sizeof b, "%.4e", R.err ); else std::snprintf( b, sizeof b, "failed (%.110s)", R.why.c_str() );  return b; }

int main( int argc, char** argv )
{
  bool no3d = false;  for( int i = 1; i < argc; ++i ) if( !std::strcmp( argv[i], "--no3d" ) ) no3d = true;

  std::printf( "(A) CLOSURE_GALERKIN where four elements meet: 2-D, Dirichlet on the four sides, 5 x 5 nodes per element\n" );
  { Run const a = mol( 2, 2, 5, 0, GALERKIN ), b = mol( 3, 3, 5, 0, GALERKIN ), c = mol( 4, 2, 5, 0, GALERKIN ), d = mol( 4, 4, 5, 0, GALERKIN ), e = mol( 4, 4, 5, 0, STRONG );
    std::printf( "    2 x 2, 3 x 3, 4 x 2, 4 x 4 elements:  CLOSURE_GALERKIN %s %s %s %s;  CLOSURE_COLLOCATION on 4 x 4: %s\n", show( a ).c_str(), show( b ).c_str(), show( c ).c_str(), show( d ).c_str(), show( e ).c_str() );
    check( near( a, 1.31232e-2 ) && near( b, 1.81517e-3 ) && near( c, 9.80997e-3 ) && near( d, 3.62139e-4 ), "the spectral-element scheme: 1.3123e-2, 1.8152e-3, 9.8100e-3, 3.6214e-4 to 0.1% (the emulator)" );
    check( d.ok && e.ok && d.err < 0.3*e.err, "4 x 4: more than 3x below CLOSURE_COLLOCATION" ); }

  std::printf( "(B) flux conditions on two adjacent faces: Robin on x = 0, Neumann on y = 0, Dirichlet on x = 1 and y = 1; the method of lines\n" );
  Run const b22 = mol( 2, 2, 5, 1, GALERKIN ), b33 = mol( 3, 3, 5, 1, GALERKIN ), b42 = mol( 4, 2, 5, 1, GALERKIN ), b44 = mol( 4, 4, 5, 1, GALERKIN ), s44 = mol( 4, 4, 5, 1, STRONG );
  std::printf( "    2 x 2, 3 x 3, 4 x 2, 4 x 4 elements:  CLOSURE_GALERKIN %s %s %s %s;  CLOSURE_COLLOCATION on 4 x 4: %s\n", show( b22 ).c_str(), show( b33 ).c_str(), show( b42 ).c_str(), show( b44 ).c_str(), show( s44 ).c_str() );
  std::printf( "    3 x 3: the corner on two flux faces %.4e; the corner on a flux face and a Dirichlet face %.1e\n", b33.e00, b33.e10 );
  check( near( b22, 5.63622e-2 ) && near( b33, 6.00907e-3 ) && near( b42, 5.46012e-2 ) && near( b44, 9.20871e-4 ), "the natural conditions with the node rule: 5.6362e-2, 6.0091e-3, 5.4601e-2, 9.2087e-4 to 0.1% (the emulator)" );
  check( b33.ok && std::fabs( b33.e00 - 4.8968e-4 ) < 1e-2*4.8968e-4, "the corner on two flux faces carries both conditions: 4.897e-4 there on 3 x 3, to 1%" );
  check( b33.ok && b44.ok && b33.e10 < 1e-9 && b44.e10 < 1e-9, "the corner on a flux face and a Dirichlet face is the Dirichlet condition's (error < 1e-9), whatever the masks say" );
  check( b44.ok && s44.ok && b44.err < 0.25*s44.err, "4 x 4: more than 4x below CLOSURE_COLLOCATION" );

  std::printf( "(C) the same on OCFESLV (marching, 10 x 4 Radau nodes in t), and under IC_TRACE\n" );
  { Run const o = ocfe( 2, 5, 1, 10 ), o3 = ocfe( 3, 5, 1, 10 ), g = mol( 3, 3, 5, 1, GTRACE );
    double dt = -1.;  if( g.ok && b33.ok && g.u.size() == b33.u.size() ){ dt = 0.;  for( size_t k = 0; k < g.u.size(); ++k ) dt = std::max( dt, std::fabs( g.u[k] - b33.u[k] ) ); }
    std::printf( "    OCFESLV 2 x 2, 3 x 3: %s %s;  IC_TRACE on 3 x 3: %s, max difference to IC_STRONG at the nodes %.2e\n", show( o ).c_str(), show( o3 ).c_str(), show( g ).c_str(), dt );
    check( near( o, 5.63622e-2 ) && near( o3, 6.00907e-3, 5e-3 ), "OCFESLV: the same scheme (to 0.1% on 2 x 2, 0.5% on 3 x 3: its time discretisation)" );
    check( near( g, 6.00907e-3 ) && dt >= 0. && dt < 1e-8, "IC_TRACE = IC_STRONG under the closure, to 1e-8 at the nodes" ); }

  std::printf( "(D) refused by name\n" );
  { Run const r = mol( 2, 2, 5, 2, GALERKIN );
    std::printf( "    %s\n", r.ok? "(not refused)": r.why.substr( 0, 230 ).c_str() );
    check( !r.ok && r.why.find( "an edge or a corner alone" ) != std::string::npos, "a flux condition declared on a corner alone" ); }

  if( !no3d ){
    std::printf( "(E) 3-D, 2 x 2 x 2 elements of 4 x 4 x 4 nodes\n" );
    Run const d = mol( 2, 2, 4, 0, GALERKIN, true, 1e-9 ), f = mol( 2, 2, 4, 1, GALERKIN, true, 1e-9 );
    std::printf( "    Dirichlet on the six faces: %s;  Robin on x = 0, Neumann on y = 0 and z = 0: %s (the corner on three flux faces %.4e)\n", show( d ).c_str(), show( f ).c_str(), f.e00 );
    check( near( d, 1.27491e-1 ), "where eight elements meet: 1.2749e-1 to 0.1% (the emulator)" );
    check( near( f, 1.00282e-1 ) && std::fabs( f.e00 - 8.80e-2 ) < 1e-2*8.80e-2, "faces, edges on two flux faces and a corner on three: 1.0028e-1 to 0.1%, 8.80e-2 at the corner to 1% (the emulator)" );
  }
  std::printf( "(F) a direction no row differentiates along: u_t - D u_xx = f on 3 x 3 elements of 5 x 5 nodes, y a parameter of the data; OCFESLV, marching, 10 x 4 Radau nodes in t\n" );
  { Run const g = ocfe( 3, 5, 3, 10, GALERKIN ), c = ocfe( 3, 5, 3, 10, STRONG ), gt = ocfe( 3, 5, 3, 10, GTRACE ), g1 = ocfe( 3, 5, 3, 10, GALERKIN, 1 );
    double dt = -1.;  if( g.ok && gt.ok && g.u.size() == gt.u.size() ){ dt = 0.;  for( size_t k = 0; k < g.u.size(); ++k ) dt = std::max( dt, std::fabs( g.u[k] - gt.u[k] ) ); }
    std::printf( "    CLOSURE_GALERKIN %s (one element in y: %s);  CLOSURE_COLLOCATION %s;  under IC_TRACE %s, IC_TRACE - IC_STRONG %.1e\n", show( g ).c_str(), show( g1 ).c_str(), show( c ).c_str(), show( gt ).c_str(), dt );
    check( g.ok && c.ok && g.err < 0.1*c.err, "the claims no row receives consume a copy: the closure sets up under IC_STRONG, more than 10x below CLOSURE_COLLOCATION" + ( g.ok? std::string(): " -- " + g.why.substr( 0, 120 ) ) );
    check( g.ok && gt.ok && dt >= 0. && dt < 1e-8, "IC_TRACE = IC_STRONG, to 1e-8 at the nodes" + ( gt.ok? std::string(): " -- " + gt.why.substr( 0, 120 ) ) );
    check( g.ok && g1.ok && std::fabs( g.err - g1.err ) < 0.35*g.err, "the faces of y cost nothing: within 35% of one element in y (the same scheme in x, on other lines of y)" ); }

  std::printf( "(G) an essential condition that reads another state: u = w(t,y) on x = 0, w a state along y; 3 x 3 elements, OCFESLV as in (F)\n" );
  { Run const g = ocfe( 3, 5, 4, 10, GALERKIN ), gt = ocfe( 3, 5, 4, 10, GTRACE ), d = ocfe( 3, 5, 0, 10, GALERKIN );
    double dt = -1.;  if( g.ok && gt.ok && g.u.size() == gt.u.size() ){ dt = 0.;  for( size_t k = 0; k < g.u.size(); ++k ) dt = std::max( dt, std::fabs( g.u[k] - gt.u[k] ) ); }
    std::printf( "    CLOSURE_GALERKIN under IC_STRONG %s, under IC_TRACE %s (difference at the nodes %.1e);  with the value given as data: %s\n", show( g ).c_str(), show( gt ).c_str(), dt, show( d ).c_str() );
    check( g.ok && d.ok && std::fabs( g.err - d.err ) < 1e-3*d.err, "the claims of u on that face have no row to act in and are not made: IC_STRONG sets up, the error is the Dirichlet problem's to 0.1%" + ( g.ok? std::string(): " -- " + g.why.substr( 0, 120 ) ) );
    check( g.ok && gt.ok && dt >= 0. && dt < 1e-8, "IC_TRACE = IC_STRONG, to 1e-8 at the nodes" + ( gt.ok? std::string(): " -- " + gt.why.substr( 0, 120 ) ) ); }

  std::printf( "(H) the closure on Chebyshev-Gauss-Lobatto elements (the Clenshaw-Curtis end weights), 5 x 5 nodes: (A) and (B) again\n" );
  { NODES = FFDom::CGL;
    Run const a = mol( 4, 4, 5, 0, GALERKIN ), ac = mol( 4, 4, 5, 0, STRONG ), b = mol( 4, 4, 5, 1, GALERKIN ), bc = mol( 4, 4, 5, 1, STRONG ), b3 = mol( 3, 3, 5, 1, GALERKIN ), t3 = mol( 3, 3, 5, 1, GTRACE );
    NODES = FFDom::LGL;
    double dt = -1.;  if( b3.ok && t3.ok && b3.u.size() == t3.u.size() ){ dt = 0.;  for( size_t k = 0; k < b3.u.size(); ++k ) dt = std::max( dt, std::fabs( b3.u[k] - t3.u[k] ) ); }
    std::printf( "    4 x 4, Dirichlet sides:  CLOSURE_GALERKIN %s, CLOSURE_COLLOCATION %s;   Robin / Neumann / Dirichlet:  %s, %s  (corner on a flux and a Dirichlet face %.1e; IC_TRACE - IC_STRONG on 3 x 3 %.1e)\n",
                 show( a ).c_str(), show( ac ).c_str(), show( b ).c_str(), show( bc ).c_str(), b.e10, dt );
    check( a.ok && ac.ok && a.err < ac.err/1.5, "where four elements meet, on CGL: more than 1.5x below CLOSURE_COLLOCATION (Gauss-Lobatto: 4.5x)" );
    check( b.ok && bc.ok && b.err < bc.err/3. && b.e10 < 1e-9, "the natural conditions with the node rule, on CGL: more than 3x below CLOSURE_COLLOCATION (Gauss-Lobatto: 4.9x); the Dirichlet corner exact" );
    check( b3.ok && t3.ok && dt >= 0. && dt < 1e-8, "IC_TRACE = IC_STRONG on CGL, to 1e-8 at the nodes" ); }

  std::printf( "(I) Gauss and Radau elements along a direction (the terms of its faces lifted into every row of an element): (A) and (B) on 4 x 4 x (5 x 5), OCFESLV, 2 x 4 Radau nodes in t\n" );
  { struct Pair { FFDom::TYPE fx, fy;  char const* name;  double a, b; };          // the bounds: 1.15 x the errors measured, Dirichlet sides | Robin / Neumann / Dirichlet
    bool first = true;
    for( Pair const& P : { Pair{ FFDom::LGL, FFDom::LGR, "LGL x LGR", 3.6e-4, 6.6e-4 }, Pair{ FFDom::LGL, FFDom::LG, "LGL x LG ", 7.2e-4, 5.9e-4 }, Pair{ FFDom::LGR, FFDom::LGL, "LGR x LGL", 4.4e-4, 9.1e-4 },
                           Pair{ FFDom::LGR, FFDom::LGR, "LGR x LGR", 4.9e-4, 5.1e-4 }, Pair{ FFDom::LG, FFDom::LGL, "LG  x LGL", 3.9e-4, 8.6e-4 } } ){
      NODES = P.fx;  NODESY = P.fy;
      Run const a = ocfe( 4, 5, 0, 2, GALERKIN ), ac = ocfe( 4, 5, 0, 2, STRONG ), b = ocfe( 4, 5, 1, 2, GALERKIN ), bc = ocfe( 4, 5, 1, 2, STRONG );
      std::printf( "    %s (x, y):  Dirichlet sides  CLOSURE_GALERKIN %s, CLOSURE_COLLOCATION %s;   Robin / Neumann / Dirichlet  %s, %s;  %zu unknowns (CLOSURE_COLLOCATION %zu)\n",
                   P.name, show( a ).c_str(), show( ac ).c_str(), show( b ).c_str(), show( bc ).c_str(), b.nx, bc.nx );
      check( a.ok && ac.ok && a.err < P.a && ac.err > 3.*a.err, std::string( P.name ) + ", u given on the four sides: within the bound, more than 3x below CLOSURE_COLLOCATION" + ( a.ok? std::string(): " -- " + a.why.substr( 0, 120 ) ) );
      check( b.ok && bc.ok && b.err < P.b && bc.err > 3.*b.err, std::string( P.name ) + ", flux conditions on two faces: within the bound, more than 3x below CLOSURE_COLLOCATION" + ( b.ok? std::string(): " -- " + b.why.substr( 0, 120 ) ) );
      check( a.ok && b.ok && a.nx == 4800 && b.nx == 4800, "no multiplier is kept: 4800 unknowns, the nodal values of u and its two auxiliaries" );
      if( first ){ first = false;
        Run const t = ocfe( 4, 5, 1, 2, GTRACE );
        double dt = -1.;  if( b.ok && t.ok && b.u.size() == t.u.size() ){ dt = 0.;  for( size_t k = 0; k < b.u.size(); ++k ) dt = std::max( dt, std::fabs( b.u[k] - t.u[k] ) ); }
        check( t.ok && dt >= 0. && dt < 1e-8, "IC_TRACE = IC_STRONG, to 1e-8 at the points of evaluation" + ( t.ok? std::string(): " -- " + t.why.substr( 0, 120 ) ) ); } }
    std::printf( "    refused by setup(), the reason on the error stream:\n" );
    for( Pair const& P : { Pair{ FFDom::LG, FFDom::LGR, "LG  x LGR", 0., 0. }, Pair{ FFDom::LGR, FFDom::LG, "LGR x LG ", 0., 0. }, Pair{ FFDom::LG, FFDom::LG, "LG  x LG ", 0., 0. } } ){
      NODES = P.fx;  NODESY = P.fy;
      Run const r = ocfe( 2, 5, 0, 2, GALERKIN );
      std::printf( "      %s: %s\n", P.name, r.ok? "NOT refused": r.why.substr( 0, 170 ).c_str() );
      check( !r.ok && r.why.find( "Gauss elements" ) != std::string::npos, std::string( P.name ) + ": refused by name -- Gauss elements with a second direction without a node at each end" ); }
    NODES = FFDom::LGL;  NODESY = -1; }

  std::printf( "\n  DAESLV_molnatural: %d passed, %d failed -- %s\n", npass, nfail, nfail? "FAILURES": "ALL PASS" );
  return nfail? 1: 0;
}

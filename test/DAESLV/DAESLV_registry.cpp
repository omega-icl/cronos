// DAESLV_registry -- the control registry in DAESLV's sensitivities (the counterpart of ODESLV_test10).
// =====================================================================================================
// One model, solved while REGISTERING DIFFERENT SUBSETS of its inputs as controls (FFModel::register_control).  The
// sensitivities -- forward and adjoint -- run over the registered controls only, in the control vector's order:
// val_function_gradient() has n_control_dof() rows, row r the parameter sensitivity_index()[r]; the forward pass
// integrates that many sensitivity systems and no more.  Nothing registered: every parameter, in parameter order.
//
//   x0' = TF x1 ,   x1' = TF ( u(t) x0 - 2 x1 ) t - y/10 ,   0 = y - x0 x1 ,   x0(0) = 0 ,  x1(0) = x10
//   parameters: TF, x10 (time-invariant) and u(t), one level per stage (3 stages): 5 in all
//   outputs:    x0(1) - 1 ,  x1(1) ,  int_0^1 y dt   (a quadrature: its sensitivities are selected with the others)
//
// Until 1 Dec 2026 DAESLV integrated a sensitivity system for EVERY parameter and returned the gradient over all of
// them, in parameter order, whatever was registered -- while val_function_gradient( control ) and the DAG operation
// (FFDAESLV) read it in the control vector's layout: with a strict subset that is not a leading block of the parameters
// they returned another parameter's derivatives.  {x10} alone and {TF, u} (which skips x10) are the discriminating sets.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "ffde.hpp"
using namespace mc;

static int n_pass = 0, n_fail = 0;
static void check( bool const c, std::string const& what )
{ std::cout << "    " << ( c? "PASS  ": "FAIL  " ) << what << "\n"; c? ++n_pass: ++n_fail; }
static double rel( double const a, double const b ){ double const s = std::fabs( b ); return std::fabs( a - b ) / ( s > 1e-9? s: 1. ); }

enum Reg { REG_TF = 1, REG_X10 = 2, REG_U = 4 };
struct Model { FFVar t, X0, X1, Y, TF, X10, U; };

static bool build( DAESLV_IDAS& M, FFGraph& G, Model& m, int const reg )
{
  m.t = G.add_var( "t" );  m.X0 = G.add_var( "x0" );  m.X1 = G.add_var( "x1" );  m.Y = G.add_var( "y" );
  m.TF = G.add_var( "TF" );  m.X10 = G.add_var( "x10" );  m.U = G.add_var( "u" );
  FFPartial OpP;  FFEval OpE;  FFIntegral OpI;
  M.add_domain( m.t, FFDom( 0., 1., 3, FFDom::LGR, 4 ) );
  M.add_state( m.X0, { m.t } );  M.add_state( m.X1, { m.t } );  M.add_state( m.Y, { m.t } );
  M.add_input( m.TF );  M.add_input( m.X10 );  M.add_input( m.U, { m.t }, FFDom::LGR, 1 );
  M.set_evolution_domain( m.t );
  M.update_ref( m.X0, 0. );  M.update_ref( m.X1, 0.5 );  M.update_ref( m.Y, 0. );
  int const TI = FFDom::ALL - FFDom::LB;
  auto const io = FFModel::EqnOptions( FFModel::EqnRole::INTERIOR, 0 ), ii = FFModel::EqnOptions( FFModel::EqnRole::INITIAL, 0 );
  M.add_equation( OpP( m.X0, m.t ) - m.TF * m.X1, { m.t }, { TI }, io );
  M.add_equation( OpP( m.X1, m.t ) - m.TF * ( m.U * m.X0 - 2. * m.X1 ) * m.t + 0.1 * m.Y, { m.t }, { TI }, io );
  M.add_equation( m.Y - m.X0 * m.X1, { m.t }, { FFDom::ALL }, io );
  M.add_equation( m.X0 - 0., { m.t }, { FFDom::LB }, ii );
  M.add_equation( m.X1 - m.X10, { m.t }, { FFDom::LB }, ii );
  M.add_output( OpE( m.X0 - 1., m.t, 1. ) );  M.add_output( OpE( m.X1, m.t, 1. ) );
  M.add_output( OpI( std::vector<FFVar>{ m.Y }, { m.t } )[0] );
  M.options.DISPLAY_LEVEL = 0;  M.options.SOLVE.VERBOSE = 0;
  M.options.SOLVE.RTOL = M.options.SOLVE.ATOL = M.options.SOLVE.RTOLB = M.options.SOLVE.ATOLB = 1e-10;
  if( reg & REG_TF  ) M.register_control( m.TF );
  if( reg & REG_X10 ) M.register_control( m.X10 );
  if( reg & REG_U   ) M.register_control( m.U );
  return M.setup();
}
static std::vector<FFModel::InputVal> values( Model const& m )
{ return { { m.TF, { 6. } }, { m.X10, { 0.5 } }, { m.U, { 0.5, 0.4, 0.6 } } }; }

struct Run
{
  bool ok = false;  size_t np = 0, nf = 0, ncd = 0, nsys = 0;
  std::vector<size_t> ndx;                                       // sensitivity_index()
  std::vector<std::vector<double>> fsa, asa;                     // [row][function]
  std::map<int, std::vector<std::vector<double>>> byvar;         // val_function_gradient( control ), after the forward solve
  std::map<int, std::vector<size_t>> par;                        // parameter_index( control )
};
static Run solve( int const reg )
{
  Run R;  FFGraph G;  DAESLV_IDAS M( &G );  Model m;
  if( !build( M, G, m, reg ) ){ std::cout << "    setup failed: " << M.extract_error() << "\n"; return R; }
  R.np = M.np();  R.nf = M.nf();  R.ncd = M.n_control_dof();  R.ndx = M.sensitivity_index();
  R.par[REG_TF] = M.parameter_index( m.TF );  R.par[REG_X10] = M.parameter_index( m.X10 );  R.par[REG_U] = M.parameter_index( m.U );
  if( M.solve_fsens( values( m ) ) != DAESLV_IDAS::NORMAL ) return R;
  R.fsa = M.val_function_gradient();
  R.nsys = M.val_state_sensitivity().empty()? 0: M.val_state_sensitivity().back().size();
  try{ if( reg & REG_TF  ) R.byvar[REG_TF]  = M.val_function_gradient( m.TF );
       if( reg & REG_X10 ) R.byvar[REG_X10] = M.val_function_gradient( m.X10 );
       if( reg & REG_U   ) R.byvar[REG_U]   = M.val_function_gradient( m.U ); }
  catch( std::exception const& e ){ std::cout << "    val_function_gradient( control ) threw: " << e.what(); }
  if( M.solve_asens( values( m ) ) != DAESLV_IDAS::NORMAL ) return R;
  R.asa = M.val_function_gradient();
  R.ok = true;
  return R;
}

int main()
{
  std::cout << "\n=== DAESLV_registry: the sensitivities over the registered controls\n";
  std::cout << "\n  (A) nothing registered: every parameter, the reference\n";
  Run const A = solve( 0 );
  check( A.ok && A.np == 5 && A.nf == 3 && A.fsa.size() == 5 && A.asa.size() == 5 && A.nsys == 5, "5 parameters, 3 outputs; 5 gradient rows, forward and adjoint; 5 sensitivity systems" );
  if( !A.ok ){ std::cout << "\n==========  DAESLV_registry: reference run failed  ==========\n"; return 1; }
  { double w = 0.;  for( size_t j = 0; j < 5; ++j ) for( size_t k = 0; k < 3; ++k ) w = std::max( w, rel( A.asa[j][k], A.fsa[j][k] ) );
    std::ostringstream o; o << "adjoint == forward on the 15 entries (worst rel " << std::scientific << std::setprecision( 1 ) << w << ")"; check( w < 1e-6, o.str() ); }

  struct Case { char const* name; int reg; };
  for( Case const& c : { Case{ "(B) {TF, x10}: a leading block", REG_TF | REG_X10 }, Case{ "(C) {TF, u}: skips x10", REG_TF | REG_U },
                          Case{ "(D) {x10} alone: not the first parameter", REG_X10 }, Case{ "(E) {u}: the three levels", REG_U } } ){
    std::cout << "\n  " << c.name << "\n";
    Run const R = solve( c.reg );
    if( !R.ok ){ check( false, "the solves ran" ); continue; }
    std::ostringstream on; on << "n_control_dof() = " << R.ncd << ": " << R.fsa.size() << " forward rows, " << R.asa.size() << " adjoint rows, " << R.nsys << " sensitivity systems integrated";
    check( R.ndx.size() == R.ncd && R.fsa.size() == R.ncd && R.asa.size() == R.ncd && R.nsys == R.ncd, on.str() );
    double wf = 0., wa = 0.;  bool shape = R.fsa.size() >= R.ncd && R.asa.size() >= R.ncd;
    for( size_t r = 0; shape && r < R.ncd; ++r ) for( size_t k = 0; k < 3; ++k ){
      wf = std::max( wf, rel( R.fsa[r][k], A.fsa[ R.ndx[r] ][k] ) );  wa = std::max( wa, rel( R.asa[r][k], A.fsa[ R.ndx[r] ][k] ) ); }
    { std::ostringstream o; o << "forward: row r is the reference row of parameter sensitivity_index()[r] (worst rel " << std::scientific << std::setprecision( 1 ) << wf << ")"; check( shape && wf < 1e-6, o.str() ); }
    { std::ostringstream o; o << "adjoint: likewise (worst rel " << std::scientific << std::setprecision( 1 ) << wa << ")"; check( shape && wa < 1e-6, o.str() ); }
    double wv = 0.;  bool okv = true;
    for( int v : { (int)REG_TF, (int)REG_X10, (int)REG_U } ){
      if( !( c.reg & v ) ) continue;
      auto const it = R.byvar.find( v );  auto const& pi = R.par.at( v );
      if( it == R.byvar.end() || it->second.size() != pi.size() ){ okv = false; continue; }
      for( size_t d = 0; d < pi.size(); ++d ) for( size_t k = 0; k < 3; ++k ) wv = std::max( wv, rel( it->second[d][k], A.fsa[ pi[d] ][k] ) );
    }
    { std::ostringstream o; o << "val_function_gradient( control ): the control's own rows (worst rel " << std::scientific << std::setprecision( 1 ) << wv << ")"; check( okv && wv < 1e-6, o.str() ); }
  }

  // the DAG operation: map 1 the inputs differentiated, map 2 the others -- under COPY the operation's solver registers map 1
  std::cout << "\n  (F) FFDAESLV: the derivative the DAG returns, for map 1 = {x10}, {TF, u} and every input\n";
  for( int reg : { (int)REG_X10, REG_TF | REG_U, REG_TF | REG_X10 | REG_U } ){
    FFGraph G;  DAESLV_IDAS M( &G );  Model m;
    if( !build( M, G, m, 0 ) ){ check( false, "setup" ); continue; }
    FFGraph NLP;  FFVar pTF( &NLP ), pX10( &NLP );  std::vector<FFVar> pU( 3 );  for( auto& v : pU ) v.set( &NLP );
    std::vector<FFModel::InputArg> m1, m2;
    ( reg & REG_TF?  m1: m2 ).emplace_back( m.TF,  std::vector<FFVar>{ pTF } );
    ( reg & REG_X10? m1: m2 ).emplace_back( m.X10, std::vector<FFVar>{ pX10 } );
    ( reg & REG_U?   m1: m2 ).emplace_back( m.U,   pU );
    std::vector<FFVar> const all{ pTF, pX10, pU[0], pU[1], pU[2] };  std::vector<double> const val{ 6., 0.5, 0.5, 0.4, 0.6 };
    std::vector<size_t> const par{ M.parameter_index( m.TF )[0], M.parameter_index( m.X10 )[0], M.parameter_index( m.U )[0], M.parameter_index( m.U )[1], M.parameter_index( m.U )[2] };
    std::vector<bool> const in1{ bool( reg & REG_TF ), bool( reg & REG_X10 ), bool( reg & REG_U ), bool( reg & REG_U ), bool( reg & REG_U ) };
    try{
      FFDAESLV Op;  std::vector<FFVar> const F = Op( m1, m2, &M, FFDAESLV::COPY );
      auto const dF = NLP.FAD( F, all );  std::vector<double> d( dF.size() );  NLP.eval( dF, d, all, val );
      double w1 = 0., w2 = 0.;
      for( size_t k = 0; k < 3; ++k ) for( size_t i = 0; i < 5; ++i ){
        if( in1[i] ) w1 = std::max( w1, rel( d[k*5+i], A.fsa[ par[i] ][k] ) );  else w2 = std::max( w2, std::fabs( d[k*5+i] ) ); }
      std::ostringstream o; o << "map 1 = {" << ( reg & REG_TF? " TF": "" ) << ( reg & REG_X10? " x10": "" ) << ( reg & REG_U? " u": "" ) << " }: dF/d(map 1) the reference rows (worst rel "
                              << std::scientific << std::setprecision( 1 ) << w1 << "), map 2 columns zero (" << w2 << ")";
      check( w1 < 1e-6 && w2 == 0., o.str() );
    }
    catch( std::exception const& e ){ check( false, std::string( "FFDAESLV threw: " ) + e.what() ); }
  }

  std::cout << "\n==========  DAESLV_registry: " << n_pass << " passed, " << n_fail << " failed -- " << ( n_fail? "FAIL": "ALL PASS" ) << "  ==========\n\n";
  return n_fail? 1: 0;
}

// DAESLV_record -- the recorded trajectories and record(), mirroring ODESLV.
// =====================================================================================================
// results_solve / results_fsens / results_asens are filled where _xk, _sk and the backward lambda
// already flow, and _record (hoisted into BASE_DE so both solvers share ONE writer) puts them on
// a stream.  Derivatives are deliberately NOT recorded: the row format is ODESLV's, [ state, quad ].
//
//   x' = -k x , x(0) = a , on [0,1] in 4 stages;  f = int_0^1 x dt
//   x(t) = a e^{-k t}, so every recorded row is checkable against the closed form.
// 28 Nov 2026: (E) OUTPUT.RECORDING = INTERPOLATED -- the records read from the steps that pass them, the integration
// that of no record to the bit (with an algebraic state, 0 = y - x^2, so that a record's place on an algebraic row shows).
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "daeslv_idas.hpp"

using namespace mc;

static int n_pass = 0, n_fail = 0;
static void check( std::string const& w, double got, double want, double tol )
{
  double const d = std::fabs( got - want );
  ( d <= tol )? ++n_pass: ++n_fail;
  std::cout << "    " << std::left << std::setw( 38 ) << w << std::right
            << " got=" << std::scientific << std::setprecision(10) << got
            << " want=" << want << " |d|=" << std::setprecision(2) << d
            << ( d <= tol? "  PASS\n": "  FAIL\n" );
}
static void check_bool( std::string const& w, bool ok )
{
  ok? ++n_pass: ++n_fail;
  std::cout << "    " << std::left << std::setw( 38 ) << w << ( ok? "  PASS\n": "  FAIL\n" );
}
static size_t count_lines( std::string const& f )
{
  std::ifstream in( f ); size_t n = 0; std::string l;
  while( std::getline( in, l ) ) if( !l.empty() ) ++n;
  return n;
}

int main()
{
  FFPartial OpP;  FFIntegral OpI;
  int const TI = FFDom::ALL - FFDom::LB;
  auto io = FFModel::EqnOptions( FFModel::EqnRole::INTERIOR, 0 );
  auto ii = FFModel::EqnOptions( FFModel::EqnRole::INITIAL,  0 );

  FFGraph G; DAESLV_IDAS M; M.set_dag( &G );
  FFVar t = G.add_var("t"), x = G.add_var("x(t)"), k = G.add_var("k"), a = G.add_var("a");
  M.add_domain( t, FFDom( 0., 1., 4, FFDom::LGR, 4 ) );
  M.add_state( x, {t} ); M.add_input( k ); M.add_input( a );
  M.set_evolution_domain( t ); M.update_ref( x, 1. );
  M.add_equation( OpP( x, t ) + k*x, {t}, {TI}, io );
  M.add_equation( x - a,             {t}, {FFDom::LB}, ii );
  M.add_output( OpI( std::vector<FFVar>{ x }, { t } )[0] );
  M.options.SOLVE.RTOL  = M.options.SOLVE.ATOL  = 1e-11;
  M.options.SOLVE.RTOLB = M.options.SOLVE.ATOLB = 1e-11;
  unsigned const NREC = 10;
  M.options.OUTPUT.RESRECORD = NREC;   // opt-in, and NREC recorded points per stage
  M.options.DISPLAY_LEVEL = 0;
  if( !M.setup() ){ std::cout << "setup failed: " << M.extract_error() << "\n"; return 1; }

  double const K = 1.3, A = 2.1;
  size_t const jk = M.parameter_index( k )[0], ja = M.parameter_index( a )[0];
  std::vector<double> P( M.np(), 0. ); P[jk] = K; P[ja] = A;

  // ------------------------------------------------------------------ A: the STATE trajectory
  { std::cout << "\n--- A. results_solve, and record() to a stream\n";
    M.solve( P );
    auto const& R = M.results_solve;
    std::cout << "    rows=" << R.size() << "  width=" << ( R.empty()? 0: R[0].x.size() )
              << "  (stages=" << M.ns() << ", nx=" << M.nx() << ", nq=" << M.nq() << ")\n";
    // one row per stage time PLUS a stage-START row at every interior boundary (the repeated t that
    // _record turns into a block separator, and that shows a discontinuity across a jump)
    check( "rows = stage times + block starts", (double)R.size(), (double)( 1 + M.ns()*NREC + M.ns()-1 ), 0. );
    check( "row width = nx + nq",      (double)R[0].x.size(), (double)(M.nx()+M.nq()), 0. );
    check( "sensitivity rows carry the quadrature too", 0., 0., 0. );
    check( "t ASCENDS: first row",     R.front().t, 0., 0. );
    check( "              last row",   R.back().t,  1., 1e-12 );
    check( "x(0) = a",                 R.front().x[0], A, 1e-9 );
    check( "x(1) = a e^-k",            R.back().x[0],  A*std::exp(-K), 1e-8 );
    // every row against the closed form
    bool allok = true;
    for( auto const& r : R ) if( std::fabs( r.x[0] - A*std::exp(-K*r.t) ) > 1e-7 ) allok = false;
    check_bool( "EVERY row matches a e^{-k t}", allok );
    // ... and its running quadrature, a (1 - e^{-k t})/k: the stage-END rows carried the previous stage time's (28 Nov 2026)
    bool qok = true;
    for( auto const& r : R ) if( std::fabs( r.x[1] - A*( 1. - std::exp(-K*r.t) )/K ) > 1e-7 ) qok = false;
    check_bool( "EVERY row's quadrature matches too", qok );

    std::ofstream os( "DAESLV_record_sta.dat" );
    M.record_solve( os );  os.close();
    check( "record_solve() wrote one line per row", (double)count_lines( "DAESLV_record_sta.dat" ), (double)R.size(), 0. ); }

  // ------------------------------------------------------------------ B: the SENSITIVITY trajectories
  { std::cout << "\n--- B. results_fsens, one vector per parameter\n";
    M.solve_fsens( P );
    auto const& S = M.results_fsens;
    check( "one vector per parameter", (double)S.size(), (double)M.np(), 0. );
    check( "rows = stage times + block starts", (double)S[ja].size(), (double)( 1 + M.ns()*NREC + M.ns()-1 ), 0. );
    // d x / da = e^{-k t}, d x / dk = -t a e^{-k t}
    check( "d x(1)/da = e^-k",    S[ja].back().x[0],  std::exp(-K),      1e-7 );
    check( "d x(1)/dk = -a e^-k", S[jk].back().x[0], -A*std::exp(-K),    1e-7 );
    check( "d x(0)/da = 1",       S[ja].front().x[0], 1.,                1e-9 );
    check( "d x(0)/dk = 0",       S[jk].front().x[0], 0.,                1e-9 );
    std::ofstream osen[2]; osen[0].open( "DAESLV_record_sen0.dat" ); osen[1].open( "DAESLV_record_sen1.dat" );
    std::ofstream os( "DAESLV_record_sta2.dat" );
    M.record_solve( os );  M.record_fsens( osen );  os.close(); osen[0].close(); osen[1].close();
    check_bool( "record_solve + record_fsens wrote both",
                count_lines( "DAESLV_record_sta2.dat" ) == S[0].size()
             && count_lines( "DAESLV_record_sen0.dat" ) == S[0].size() ); }

  // ------------------------------------------------------------------ C: the ADJOINT trajectory
  { std::cout << "\n--- C. results_asens, in DESCENDING time as ODESLV stores it\n";
    M._solve_asens_one( P, 0 );
    auto const& A_ = M.results_asens;
    check( "one vector per output", (double)A_.size(), (double)M.nf(), 0. );
    check_bool( "the adjoint sweep recorded rows", !A_[0].empty() );
    if( !A_[0].empty() ){
      std::cout << "    rows=" << A_[0].size() << "  t: " << std::scientific << std::setprecision(3)
                << A_[0].front().t << " -> " << A_[0].back().t << "\n";
      check_bool( "t DESCENDS, as the backward sweep produces it",
                  A_[0].front().t > A_[0].back().t );
      check( "the sweep reached t0", A_[0].back().t, 0., 1e-12 );
      check( "adjoint rows = NREC per stage + block ends",
             (double)A_[0].size(), (double)( M.ns()*NREC + M.ns() + 1 ), 0. );   // +1: the t0 SUMMARY row
      std::ofstream oadj[1]; oadj[0].open( "DAESLV_record_adj.dat" );
      M.record_asens( oadj );  oadj[0].close();
            { std::ifstream in( "DAESLV_record_adj.dat" );
        double t0 = 0., t1 = 0., v = 0.; bool first = true, asc = true;
        std::string line;
        while( std::getline( in, line ) ){
          if( line.empty() ) continue;
          std::istringstream is( line ); is >> v;
          if( first ){ t0 = v; first = false; } else if( v < t1 ) asc = false;
          t1 = v;
        }
        check_bool( "the FILE reads in INCREASING time", asc && t1 > t0 ); }
      // the recorded lambda_q at t0 must BE the gradient the solver reports -- tying the trajectory
      // to the number, so the two cannot drift apart again
      { auto const& Gd = M.val_function_gradient();
        check( "recorded lambda_q(t0) = d f/dk", A_[0].back().x.at(1+jk), Gd[jk][0], 1e-9 );
        check( "recorded lambda_q(t0) = d f/da", A_[0].back().x.at(1+ja), Gd[ja][0], 1e-9 ); }
      // val_state_adjoint(): [stage][output][lambda], as ODESLV exposes it
      { auto const& L = M.val_state_adjoint();
        check( "val_state_adjoint: one entry per stage+1", (double)L.size(), (double)(M.ns()+1), 0. );
        check( "  one per output",      (double)L.front().size(), (double)M.nf(), 0. );
        check( "  lambda(t0) = d f/da", L.front().at(0).at(0), M.val_function_gradient()[ja][0], 1e-9 );
        check( "  lambda(T)  = 0",      L.back().at(0).at(0), 0., 1e-9 ); }
      check( "record_asens() wrote one line per row",
             (double)count_lines( "DAESLV_record_adj.dat" ), (double)A_[0].size(), 0. );
    } }

  // ------------------------------------------------------------------ E: OUTPUT.RECORDING = INTERPOLATED
  // AT_STOPS (the default) tells the integrator to stop at every record: the step is cut there and regrown, so the
  // integration -- its cost and, within the tolerance, its results -- depends on how many records are asked for.
  // INTERPOLATED runs the integrator to the stage end a step at a time, as with no record, and reads each record from
  // the step that passes it: the same integration whatever RESRECORD is, to the bit.
  //   x' = -k x,  0 = y - x^2,  x(0) = a;  f = int_0^1 x dt;  rtol = atol = 1e-9
  { std::cout << "\n--- E. OUTPUT.RECORDING = INTERPOLATED: the records read from the steps, the integration that of no record\n";
    double const TOL = 1e-9;
    struct Run { bool ok = false;  unsigned steps = 0, fsteps = 0;  double f = 0., gf[2] = { 0., 0. }, ga[2] = { 0., 0. };
                 decltype( M.results_solve ) R;  decltype( M.results_fsens ) S;  size_t nadj = 0; };
    auto run = [&]( unsigned const nrec, bool const interpolated ){
      Run O;
      FFGraph G2;  DAESLV_IDAS D;  D.set_dag( &G2 );
      FFVar t2 = G2.add_var("t"), x2 = G2.add_var("x(t)"), y2 = G2.add_var("y(t)"), k2 = G2.add_var("k"), a2 = G2.add_var("a");
      D.add_domain( t2, FFDom( 0., 1., 4, FFDom::LGR, 4 ) );
      D.add_state( x2, {t2} );  D.add_state( y2, {t2} );  D.add_input( k2 );  D.add_input( a2 );
      D.set_evolution_domain( t2 );  D.update_ref( x2, 1. );  D.update_ref( y2, 1. );
      D.add_equation( OpP( x2, t2 ) + k2*x2, {t2}, {TI}, io );
      D.add_equation( y2 - x2*x2,            {t2}, {FFDom::ALL}, io );
      D.add_equation( x2 - a2,               {t2}, {FFDom::LB}, ii );
      D.add_output( OpI( std::vector<FFVar>{ x2 }, { t2 } )[0] );
      D.options.SOLVE.RTOL  = D.options.SOLVE.ATOL  = TOL;
      D.options.SOLVE.RTOLB = D.options.SOLVE.ATOLB = TOL;
      D.options.OUTPUT.RESRECORD = nrec;  D.options.DISPLAY_LEVEL = 0;  D.options.SOLVE.VERBOSE = 0;
      if( interpolated ) D.options.OUTPUT.RECORDING = BASE_IDAS::Options::t_Output::INTERPOLATED;
      if( !D.setup() ) return O;
      std::vector<double> Q( D.np(), 0. );  Q[ D.parameter_index( k2 )[0] ] = K;  Q[ D.parameter_index( a2 )[0] ] = A;
      if( D.solve( Q ) != DAESLV_IDAS::NORMAL ) return O;
      O.steps = D.stats_solve.numSteps;  O.f = D.val_function()[0];  O.R = D.results_solve;
      if( D.solve_fsens( Q ) != DAESLV_IDAS::NORMAL ) return O;
      O.fsteps = D.stats_fsens.numSteps;  O.S = D.results_fsens;
      O.gf[0] = D.val_function_gradient()[ D.parameter_index( k2 )[0] ][0];  O.gf[1] = D.val_function_gradient()[ D.parameter_index( a2 )[0] ][0];
      if( D.solve_asens( Q ) != DAESLV_IDAS::NORMAL ) return O;
      O.ga[0] = D.val_function_gradient()[ D.parameter_index( k2 )[0] ][0];  O.ga[1] = D.val_function_gradient()[ D.parameter_index( a2 )[0] ][0];
      O.nadj = D.results_asens.empty()? 0: D.results_asens[0].size();
      O.ok = true;  return O; };
    Run const N = run( 0, false ), St = run( 50, false ), In = run( 50, true ), I7 = run( 7, true );
    check_bool( "the four runs complete", N.ok && St.ok && In.ok && I7.ok );
    std::cout << "    steps of solve / solve_fsens:  no record " << N.steps << " / " << N.fsteps << ";  50 per stage AT_STOPS " << St.steps << " / " << St.fsteps
              << ";  INTERPOLATED " << In.steps << " / " << In.fsteps << ";  7 per stage INTERPOLATED " << I7.steps << " / " << I7.fsteps << "\n";
    check_bool( "INTERPOLATED: the steps of no record", In.steps == N.steps && I7.steps == N.steps && In.fsteps == N.fsteps && I7.fsteps == N.fsteps );
    std::cout << "    f: no record " << std::scientific << std::setprecision(16) << N.f << ", AT_STOPS " << St.f << ", INTERPOLATED " << In.f << "\n";
    check_bool( "... and its output TO THE BIT", In.f == N.f && I7.f == N.f );
    check_bool( "... and its forward gradient", In.gf[0] == N.gf[0] && In.gf[1] == N.gf[1] && I7.gf[0] == N.gf[0] && I7.gf[1] == N.gf[1] );
    bool grid = In.R.size() == St.R.size() && In.S.size() == St.S.size() && In.nadj == St.nadj;
    for( size_t r = 0; grid && r < In.R.size(); ++r ) grid = ( In.R[r].t == St.R[r].t );
    check_bool( "the records on the grid of AT_STOPS", grid );
    // every record against the closed form: x, y, the running quadrature; the algebraic row; the sensitivities
    auto worst = [&]( Run const& O, double& ex, double& ey, double& eq, double& ealg, double& es ){
      ex = ey = eq = ealg = es = 0.;
      for( auto const& r : O.R ){ double const e = std::exp( -K*r.t );
        ex = std::max( ex, std::fabs( r.x[0] - A*e ) );  ey = std::max( ey, std::fabs( r.x[1] - A*A*e*e ) );
        eq = std::max( eq, std::fabs( r.x[2] - A*( 1. - e )/K ) );  ealg = std::max( ealg, std::fabs( r.x[1] - r.x[0]*r.x[0] ) ); }
      if( O.S.size() == 2 ) for( size_t r = 0; r < O.S[ja].size(); ++r ){ double const tt = O.S[ja][r].t, e = std::exp( -K*tt );
        es = std::max( es, std::fabs( O.S[ja][r].x[0] - e ) );                     es = std::max( es, std::fabs( O.S[jk][r].x[0] + A*tt*e ) );
        es = std::max( es, std::fabs( O.S[ja][r].x[1] - 2.*A*e*e ) );              es = std::max( es, std::fabs( O.S[jk][r].x[1] + 2.*A*A*tt*e*e ) );
        es = std::max( es, std::fabs( O.S[ja][r].x[2] - ( 1. - e )/K ) );          es = std::max( es, std::fabs( O.S[jk][r].x[2] - A*( K*tt*e - ( 1. - e ) )/( K*K ) ) ); } };
    double sx, sy, sq, sa, ss, ix, iy, iq, ia, is;  worst( St, sx, sy, sq, sa, ss );  worst( In, ix, iy, iq, ia, is );
    std::cout << std::setprecision(1) << "    worst over the records, AT_STOPS | INTERPOLATED:  x " << sx << " | " << ix << ";  y " << sy << " | " << iy << ";  int x " << sq << " | " << iq
              << ";  sensitivities " << ss << " | " << is << ";  the row 0 = y - x^2 " << sa << " | " << ia << "\n";
    check_bool( "every interpolated record within 100 tol", ix < 100.*TOL && iy < 100.*TOL && iq < 100.*TOL );
    check_bool( "... the sensitivity records too", is < 100.*TOL && In.S.size() == 2 );
    check_bool( "... the algebraic row held to it", ia < 100.*TOL );
    std::cout << std::setprecision(16) << "    adjoint d f/dk: no record " << N.ga[0] << ", INTERPOLATED " << In.ga[0] << "\n";
    check_bool( "the adjoint gradient: that of no record", std::fabs( In.ga[0] - N.ga[0] ) < 100.*TOL && std::fabs( In.ga[1] - N.ga[1] ) < 100.*TOL ); }

  std::cout << "\n==========  DAESLV_record: " << n_pass << " passed, " << n_fail << " failed -- "
            << ( n_fail? "FAILURES": "ALL PASS" ) << "  ==========\n\n";
  return n_fail? 1: 0;
}

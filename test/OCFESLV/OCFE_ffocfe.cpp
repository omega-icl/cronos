// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later
//
// OCFE_ffipdae.cpp
// ---------------------
// Regression test for FFOCFERES as an external DAG operation.
//
// The test builds one OCFESLV for a first-order advection PDE with two lumped
// inputs, then compares:
//
//   1) direct OCFESLV::eval / OCFESLV::deriv;
//   2) DAG evaluation of FFOCFERES with SHALLOW policy;
//   3) DAG sparse automatic differentiation of FFOCFERES with SHALLOW policy;
//   4) DAG evaluation of FFOCFERES with COPY policy;
//   5) DAG sparse automatic differentiation of FFOCFERES with COPY policy;
//   then outputs along t and over space (monolithic), and the map of the whole horizon of a MARCHING solver.
//
// Derivative testing deliberately uses FFGraph::SFAD(row_ext,xp), followed by
// FFGraph::eval() on the derivative DAG returned by SFAD.  The test does not
// instantiate FFGradOCFERES directly; FFGradOCFERES is created only through
// FFOCFERES::deriv() during SFAD.
//
// No constants are used deliberately.  The FFOCFERES::eval<FFDep> path in the
// current header can only use numeric constants, whereas this test focuses on
// state/input coupling and the external-operation derivative hook.

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#ifndef OCFE_OCFESLV_HEADER
#define OCFE_OCFESLV_HEADER "ocfeslv.hpp"
#endif
#include OCFE_OCFESLV_HEADER

#include "ffocfe.hpp"

using namespace mc;

static double u_exact
( double t, double x, double c, double u0, double xf )
{
  return u0 * std::sin( 2. * PI / xf * ( x - c * t ) );
}

static double max_abs_diff
( std::vector<double> const& a, std::vector<double> const& b )
{
  if( a.size() != b.size() ) return std::numeric_limits<double>::infinity();
  double out = 0.;
  for( size_t i=0; i<a.size(); ++i )
    out = std::max( out, std::abs( a[i] - b[i] ) );
  return out;
}

static void print_check
( std::string const& label, double const err, double const tol, bool& ok )
{
  bool const pass = std::isfinite(err) && err <= tol;
  ok &= pass;
  std::cout << std::left << std::setw(66) << label
            << " maxerr=" << std::scientific << std::setprecision(6) << err
            << " tol=" << tol << "  " << ( pass? "PASS": "FAIL" ) << "\n";
}

static void print_bool_check
( std::string const& label, bool const pass, bool& ok )
{
  ok &= pass;
  std::cout << std::left << std::setw(66) << label
            << ( pass? " PASS": " FAIL" ) << "\n";
}

static std::set<size_t> dep_cols
( FFDep const& d )
{
  std::set<size_t> out;
  for( auto const& kv : d.dep() ) out.insert( static_cast<size_t>( kv.first ) );
  return out;
}

static bool run_external_policy
( std::string const& label, int const policy, OCFESLV& oc,
  size_t const nVar, size_t const nInp, size_t const nRows, size_t const nCol,
  size_t const nNnz,
  std::vector<double> const& xAll,
  std::vector<double> const& row_ref,
  std::vector<double> const& jac_ref,
  std::vector< std::vector<size_t> > const& col_store,
  std::vector<size_t> const& nnz )
{
  bool ok = true;
  std::cout << "\n-- FFOCFERES policy: " << label << " --\n";

  FFGraph DAGext;
  std::vector<FFVar> z( nVar );
  std::vector<FFVar> p( nInp );
  for( size_t i=0; i<nVar; ++i ){
    std::ostringstream os; os << label << "_z" << i;
    z[i] = DAGext.add_var( os.str() );
  }
  for( size_t i=0; i<nInp; ++i ){
    std::ostringstream os; os << label << "_p" << i;
    p[i] = DAGext.add_var( os.str() );
  }

  std::vector<FFVar> xp;
  xp.reserve( nCol );
  xp.insert( xp.end(), z.begin(), z.end() );
  xp.insert( xp.end(), p.begin(), p.end() );

  FFOCFERES OpColl;
  std::vector<FFVar> row_ext = OpColl( z, p, {}, &oc, policy, label );
  if( row_ext.size() != nRows ){
    std::cerr << "ERROR: FFOCFERES(" << label << ") returned "
              << row_ext.size() << " rows, expected " << nRows << "\n";
    return false;
  }

  std::vector<double> row_val( nRows, 0.0 );
  DAGext.eval( row_ext, row_val, xp, xAll );
  print_check( "FFOCFERES value [" + label + "] vs OCFESLV::eval",
               max_abs_diff( row_val, row_ref ), 1e-10, ok );

  // Differentiate the external operation sparsely, then evaluate the derivative
  // DAG.  This is the path that should create FFGradOCFERES internally via
  // FFOCFERES::deriv(); the test does not instantiate FFGradOCFERES.
  auto sJac = DAGext.SFAD( row_ext, xp );
  std::vector<unsigned> const& irow = std::get<0>( sJac );
  std::vector<unsigned> const& jcol = std::get<1>( sJac );
  std::vector<FFVar>    const& drow = std::get<2>( sJac );

  print_bool_check( "SFAD nonzero count [" + label + "]",
                    drow.size() == nNnz, ok );
  if( irow.size() != drow.size() || jcol.size() != drow.size() ){
    std::cerr << "ERROR: inconsistent SFAD tuple sizes for " << label << "\n";
    return false;
  }

  std::vector<double> dval( drow.size(), 0.0 );
  DAGext.eval( drow, dval, xp, xAll );

  std::map< std::pair<unsigned,unsigned>, double > sfad_map;
  bool indices_ok = true;
  for( size_t k=0; k<drow.size(); ++k ){
    if( irow[k] >= nRows || jcol[k] >= nCol ){
      indices_ok = false;
      continue;
    }
    auto const key = std::make_pair( irow[k], jcol[k] );
    if( sfad_map.count( key ) ) indices_ok = false;
    sfad_map[key] = dval[k];
  }
  print_bool_check( "SFAD indices unique/in range [" + label + "]", indices_ok, ok );

  std::vector<double> jac_val( nRows*nCol, 0.0 );
  for( auto const& kv : sfad_map )
    jac_val[ size_t(kv.first.first)*nCol + size_t(kv.first.second) ] = kv.second;

  print_check( "SFAD derivative DAG eval [" + label + "] vs OCFESLV::deriv",
               max_abs_diff( jac_val, jac_ref ), 1e-10, ok );

  bool pattern_ok = true;
  for( size_t i=0; i<nRows; ++i ){
    std::set<unsigned> got;
    for( auto const& kv : sfad_map )
      if( kv.first.first == i ) got.insert( kv.first.second );

    std::set<unsigned> ref;
    for( size_t j=0; j<nnz[i]; ++j ) ref.insert( static_cast<unsigned>( col_store[i][j] ) );

    if( got != ref ){
      pattern_ok = false;
      std::cerr << "SFAD sparsity mismatch [" << label << "] at row " << i
                << ": got nnz=" << got.size()
                << " ref nnz=" << ref.size() << "\n";
      break;
    }
  }
  print_bool_check( "SFAD sparsity pattern [" + label + "] vs OCFESLV cached pattern",
                    pattern_ok, ok );

  // options.SYMDIFF is the reduced operation's (FFOCFESLV); the home shares it with every operation on the solver in
  // the DAG.  The residual does not read it: its derivative is the numeric one whatever the option holds (it threw
  // "Symbolic differentiation not yet implemented").
  {
    OpColl.options.SYMDIFF = { p[0] };
    bool same = false;  std::string why;
    try{
      auto sJ2 = DAGext.SFAD( row_ext, xp );
      std::vector<double> d2( std::get<2>( sJ2 ).size(), 0.0 );
      DAGext.eval( std::get<2>( sJ2 ), d2, xp, xAll );
      same = ( std::get<0>( sJ2 ) == irow && std::get<1>( sJ2 ) == jcol && d2 == dval );
    }
    catch( std::exception const& e ){ why = e.what(); }
    OpColl.options.SYMDIFF.clear();
    if( !why.empty() ) std::cout << "    threw: " << why;
    print_bool_check( "SFAD with options.SYMDIFF set [" + label + "]: the same numeric derivative", same, ok );
  }

  // Check FFDep propagation through the value operation as a separate sparsity
  // route; this does not differentiate the DAG, but catches value-op dependency
  // regressions for both OCFESLV ownership policies.
  std::vector<FFDep> xdep( nCol );
  for( size_t i=0; i<nCol; ++i ) xdep[i].indep( static_cast<int>( i ) );
  std::vector<FFDep> row_dep( nRows );
  DAGext.eval( row_ext, row_dep, xp, xdep );

  bool dep_pattern_ok = true;
  for( size_t i=0; i<nRows; ++i ){
    std::set<size_t> got = dep_cols( row_dep[i] );
    std::set<size_t> ref( col_store[i].begin(), col_store[i].end() );
    if( got != ref ){
      dep_pattern_ok = false;
      std::cerr << "FFDep sparsity mismatch [" << label << "] at row " << i
                << ": got nnz=" << got.size()
                << " ref nnz=" << ref.size() << "\n";
      break;
    }
  }
  print_bool_check( "FFOCFERES FFDep sparsity [" + label + "] vs OCFESLV cached pattern",
                    dep_pattern_ok, ok );

  return ok;
}

// Outputs with a reduction along the evolution direction: an evaluation at a time, an integral over it.  Such a value
// is held in an input that setup creates and that a monolithic eval() writes from the states, so the output rows of
// FFOCFERES are functions of the STATES -- and their derivative must be: it was d f/d(that input) in the input's
// column and nothing on the states, for every such output.  x' = -p x, x(0) = 1 on [0,1], 2 elements of 3 Lobatto
// nodes; outputs x(1), x(0.25), int x dt, p x(1)^2; the derivative against central differences of the value.
static bool outputs_along_t
()
{
  bool ok = true;
  std::cout << "\n-- FFOCFERES: outputs with a reduction along the evolution direction --\n";
  FFGraph M;  OCFESLV oc( &M );  FFPartial OpP;  FFEval OpE;  FFIntegral OpI;
  FFVar t = M.add_var( "t" ), x = M.add_var( "x" ), p = M.add_var( "p" );
  oc.add_domain( t, FFDom( 0., 1., 2, FFDom::LGL, 3 ) );  oc.set_evolution_domain( t );
  oc.add_state( x, {t} );  oc.update_ref( x, 1. );  oc.add_input( p, {} );  oc.update_ref( p, .7 );
  oc.add_equation( OpP( x, t ) + p * x, {t}, {FFDom::ALL - FFDom::LB}, OCFESLV::EqnOptions( OCFESLV::EqnRole::INTERIOR, 0 ) );
  oc.add_equation( x - 1., {t}, {FFDom::LB}, OCFESLV::EqnOptions( OCFESLV::EqnRole::INITIAL, 0 ) );
  oc.add_output( OpE( x, t, 1. ) );  oc.add_output( OpE( x, t, .25 ) );
  oc.add_output( OpI( std::vector<FFVar>{ x }, { t } )[0] );  oc.add_output( p * sqr( OpE( x, t, 1. ) ) );
  oc.options.SOLVE.MARCHING = false;  oc.options.SOLVE.RES_TOL = 1e-12;  oc.options.DISPLAY_LEVEL = 0;
  std::vector<double> var, inp;
  if( !oc.setup() || !oc.init( var, inp, nullptr ) ){ std::cerr << "ERROR: setup of the model with outputs along t\n"; return false; }
  oc.set_input_values( p, { .7 }, inp.data() );
  if( !oc.solve( var.data(), inp.data(), nullptr ).converged ){ std::cerr << "ERROR: solve of the model with outputs along t\n"; return false; }
  size_t const nv = oc.n_colloc_sta(), ni = oc.n_colloc_inp(), ne = oc.n_colloc_eqn(), nf = oc.n_colloc_fct(), nc = nv + ni;

  FFGraph G;  std::vector<FFVar> X( nv ), U( ni ), XU;
  for( size_t i = 0; i < nv; ++i ) XU.push_back( X[i] = G.add_var( "X" + std::to_string( i ) ) );
  for( size_t i = 0; i < ni; ++i ) XU.push_back( U[i] = G.add_var( "U" + std::to_string( i ) ) );
  FFOCFERES Op;
  std::vector<FFVar> R = Op( X, U, {}, &oc, FFOCFERES::SHALLOW, "along_t" );
  std::vector<double> z0( var );  z0.insert( z0.end(), inp.begin(), inp.end() );

  // central differences of the value, every column
  std::vector<double> FD( ( ne + nf ) * nc, 0. ), rp( ne + nf ), rm( ne + nf );
  double const h = 1e-6;
  for( size_t j = 0; j < nc; ++j ){
    std::vector<double> zp( z0 ), zm( z0 );  zp[j] += h;  zm[j] -= h;
    G.eval( R, rp, XU, zp );  G.eval( R, rm, XU, zm );
    for( size_t i = 0; i < ne + nf; ++i ) FD[ i * nc + j ] = ( rp[i] - rm[i] ) / ( 2. * h );
  }
  auto dense = [&]( std::vector<unsigned> const& ir, std::vector<unsigned> const& jc, std::vector<FFVar> const& d ){
    std::vector<double> dv( d.size(), 0. ), J( ( ne + nf ) * nc, 0. );
    if( !d.empty() ) G.eval( d, dv, XU, z0 );
    for( size_t k = 0; k < d.size(); ++k ) J[ size_t( ir[k] ) * nc + jc[k] ] = dv[k];
    return J; };
  auto rows_err = [&]( std::vector<double> const& J, size_t r0, size_t r1 ){
    double e = 0.;  for( size_t i = r0; i < r1; ++i ) for( size_t j = 0; j < nc; ++j ) e = std::max( e, std::fabs( J[ i*nc+j ] - FD[ i*nc+j ] ) );
    return e; };
  auto sF = G.SFAD( R, XU );
  std::vector<double> const JF = dense( std::get<0>( sF ), std::get<1>( sF ), std::get<2>( sF ) );
  auto sB = G.SBAD( R, XU );
  std::vector<double> const JB = dense( std::get<0>( sB ), std::get<1>( sB ), std::get<2>( sB ) );
  print_check( "residual rows: forward derivative vs central differences", rows_err( JF, 0, ne ), 1e-6, ok );
  print_check( "output rows (x(1), x(.25), int x dt, p x(1)^2): forward vs FD", rows_err( JF, ne, ne + nf ), 1e-6, ok );
  print_check( "output rows: reverse derivative vs central differences", rows_err( JB, ne, ne + nf ), 1e-6, ok );

  // the inputs that setup created for the values along t: no derivative of an output row with respect to them, by
  // the differences and by the derivative; and the dependencies of the output rows name states
  std::set<size_t> deferred;
  for( auto const& kv : oc.deferred_value_weights() ) deferred.insert( nv + kv.first );
  double dcap = 0.;
  for( size_t i = ne; i < ne + nf; ++i ) for( size_t j : deferred ) dcap = std::max( { dcap, std::fabs( JF[ i*nc+j ] ), std::fabs( FD[ i*nc+j ] ) } );
  print_bool_check( "three inputs hold the values along t (x(1), x(.25), int x dt)", deferred.size() == 3, ok );
  print_check( "... and no output row has a derivative with respect to them", dcap, 0., ok );
  std::vector<FFDep> xdep( nc );  for( size_t i = 0; i < nc; ++i ) xdep[i].indep( static_cast<int>( i ) );
  std::vector<FFDep> rdep( ne + nf );
  G.eval( R, rdep, XU, xdep );
  bool dep_ok = true;
  for( size_t i = ne; i < ne + nf; ++i ){
    std::set<size_t> const got = dep_cols( rdep[i] );
    std::set<size_t> ref;
    for( size_t j = 0; j < nc; ++j ) if( std::fabs( FD[ i*nc+j ] ) > 1e-9 ) ref.insert( j );
    if( got != ref ) dep_ok = false;
  }
  print_bool_check( "the output rows depend on the columns the differences find", dep_ok, ok );
  return ok;
}

// Outputs over a value reduced along t and DISTRIBUTED OVER SPACE (2 Dec 2026): x' = -p x at every z, x(0,z) = 1 + z, on
// 2 x 3 Lobatto nodes in t and in z -- the node z = 1/2 is shared by two elements, and the value has one degree of
// freedom there per element.  Each must be written from ITS OWN element's states: written from one element for both, the
// value was the same on a continuous state, but the output rows' derivative (taken through the adjoint's scatters, which
// give each copy its own element) had half the weight on each copy of the shared node where the differences have it all on
// one.  Also an output COMPOSED over such an integral (a sum with another reduction, a function of it): each reduction a
// part summed over its own elements, the output evaluated once.
static bool outputs_over_space
()
{
  bool ok = true;
  std::cout << "\n-- FFOCFERES: outputs over a value reduced along t and distributed over space --\n";
  for( int composed = 0; composed < 2; ++composed ){
    FFGraph M;  OCFESLV oc( &M );  FFPartial OpP;  FFEval OpE;  FFIntegral OpI;
    FFVar t = M.add_var( "t" ), z = M.add_var( "z" ), x = M.add_var( "x" ), p = M.add_var( "p" );
    oc.add_domain( t, FFDom( 0., 1., 2, FFDom::LGL, 3 ) );  oc.set_evolution_domain( t );
    oc.add_domain( z, FFDom( 0., 1., 2, FFDom::LGL, 3 ) );
    oc.add_state( x, {t,z} );  oc.update_ref( x, 1. );  oc.add_input( p, {} );  oc.update_ref( p, .7 );
    oc.add_equation( OpP( x, t ) + p * x, {t,z}, {FFDom::ALL - FFDom::LB, FFDom::ALL}, OCFESLV::EqnOptions( OCFESLV::EqnRole::INTERIOR, 0 ) );
    oc.add_equation( x - 1. - z, {t,z}, {FFDom::LB, FFDom::ALL}, OCFESLV::EqnOptions( OCFESLV::EqnRole::INITIAL, 0 ) );
    FFVar const It = OpI( x, t ), C = OpI( sqr( It ), z ), K = OpI( OpE( x, z, .3 ), t );
    oc.add_output( C );                                      // the integral over space of a squared profile
    if( !composed ) oc.add_output( OpI( z * OpE( x, t, 1. ), z ) );   // of a profile at a time, weighted
    else{
      oc.add_output( K );
      oc.add_output( C + K );                                // composed: a sum with another reduction
      oc.add_output( exp( C ) );                             // composed: a function of it
    }
    oc.options.SOLVE.MARCHING = false;  oc.options.SOLVE.RES_TOL = 1e-12;  oc.options.DISPLAY_LEVEL = 0;
    std::vector<double> var, inp;
    if( !oc.setup() || !oc.init( var, inp, nullptr ) ){ std::cerr << "ERROR: setup of the model with outputs over space\n"; return false; }
    oc.set_input_values( p, { .7 }, inp.data() );
    if( !oc.solve( var.data(), inp.data(), nullptr ).converged ){ std::cerr << "ERROR: solve of the model with outputs over space\n"; return false; }
    size_t const nv = oc.n_colloc_sta(), ni = oc.n_colloc_inp(), ne = oc.n_colloc_eqn(), nf = oc.n_colloc_fct(), nc = nv + ni;
    std::vector<double> const F = oc.val_functions();
    if( composed ){     // a composed output is the sum / the function of its parts' own values
      double const eC = F.size() == 4? std::max( std::fabs( F[2] - ( F[0] + F[1] ) ), std::fabs( F[3] - std::exp( F[0] ) ) ): 1.;
      print_check( "C + K, exp( C ) = sum / function of the parts' values", eC, 1e-12, ok );
    }

    FFGraph G;  std::vector<FFVar> X( nv ), U( ni ), XU;
    for( size_t i = 0; i < nv; ++i ) XU.push_back( X[i] = G.add_var( "X" + std::to_string( i ) ) );
    for( size_t i = 0; i < ni; ++i ) XU.push_back( U[i] = G.add_var( "U" + std::to_string( i ) ) );
    FFOCFERES Op;
    std::vector<FFVar> R = Op( X, U, {}, &oc, FFOCFERES::SHALLOW, composed? "over_space_composed": "over_space" );
    std::vector<double> z0( var );  z0.insert( z0.end(), inp.begin(), inp.end() );
    std::vector<double> r0( ne + nf );  G.eval( R, r0, XU, z0 );
    double ev = 0.;  for( size_t i = 0; i < nf && i < F.size(); ++i ) ev = std::max( ev, std::fabs( r0[ne+i] - F[i] ) );
    print_check( std::string( composed? "composed": "profile" ) + ": output rows at the solution = the solver's values", ev, 1e-10, ok );

    std::vector<double> FD( ( ne + nf ) * nc, 0. ), rp( ne + nf ), rm( ne + nf );
    double const h = 1e-6;
    for( size_t j = 0; j < nc; ++j ){
      std::vector<double> zp( z0 ), zm( z0 );  zp[j] += h;  zm[j] -= h;
      G.eval( R, rp, XU, zp );  G.eval( R, rm, XU, zm );
      for( size_t i = 0; i < ne + nf; ++i ) FD[ i * nc + j ] = ( rp[i] - rm[i] ) / ( 2. * h );
    }
    auto dense = [&]( std::vector<unsigned> const& ir, std::vector<unsigned> const& jc, std::vector<FFVar> const& d ){
      std::vector<double> dv( d.size(), 0. ), J( ( ne + nf ) * nc, 0. );
      if( !d.empty() ) G.eval( d, dv, XU, z0 );
      for( size_t k = 0; k < d.size(); ++k ) J[ size_t( ir[k] ) * nc + jc[k] ] = dv[k];
      return J; };
    auto rows_err = [&]( std::vector<double> const& J, size_t r0_, size_t r1_ ){
      double e = 0.;  for( size_t i = r0_; i < r1_; ++i ) for( size_t j = 0; j < nc; ++j ) e = std::max( e, std::fabs( J[ i*nc+j ] - FD[ i*nc+j ] ) );
      return e; };
    auto sF = G.SFAD( R, XU );
    std::vector<double> const JF = dense( std::get<0>( sF ), std::get<1>( sF ), std::get<2>( sF ) );
    auto sB = G.SBAD( R, XU );
    std::vector<double> const JB = dense( std::get<0>( sB ), std::get<1>( sB ), std::get<2>( sB ) );
    if( !composed ){
      print_check( "output rows over a profile (C, int z x(1,.) dz): forward vs FD", rows_err( JF, ne, ne + nf ), 1e-6, ok );
      print_check( "output rows over a profile: reverse vs FD", rows_err( JB, ne, ne + nf ), 1e-6, ok );
    }
    else{
      print_check( "composed output rows (C + K, exp C): forward vs FD", rows_err( JF, ne + 2, ne + nf ), 1e-6, ok );
      print_check( "composed output rows: reverse vs FD", rows_err( JB, ne + 2, ne + nf ), 1e-6, ok );
    }
  }
  return ok;
}

// A MARCHING solver (2 Dec 2026): the operation is the solver's map of the whole horizon -- the windows' states and
// residuals stacked as march_trajectory() lays them out, each window's residuals those the march solves (its start read
// from the previous window's states, through a transition where there is one), the outputs accumulated as the march
// accumulates them.  It was the map of ONE window (the template the march slides), whichever the last solve had left in
// place.  Checks, under SHALLOW and COPY: the sizes; at the march's own solution the residual rows vanish and the output
// rows are val_function(), and they equal the monolithic solver's; the forward and reverse derivatives against central
// differences, and the dependencies against the columns the differences find.  Then the same solver set up a second
// time (a transition's marching map was kept from the first setup: a segmentation fault at the solve).
static bool marching_horizon
()
{
  bool ok = true;
  std::cout << "\n-- FFOCFERES on a marching solver: the map of the whole horizon --\n";
  for( int model = 0; model < 2; ++model ){
    auto declare = [&]( FFGraph& M, OCFESLV& oc, FFVar& p ){
      FFPartial OpP;  FFEval OpE;  FFIntegral OpI;
      FFVar t = M.add_var( "t" );  p = M.add_var( "p" );
      OCFESLV::EqnOptions io( OCFESLV::EqnRole::INTERIOR, 0 ), ib( OCFESLV::EqnRole::BOUNDARY, 0 ), ii( OCFESLV::EqnRole::INITIAL, 0 );
      int const TI = FFDom::ALL - FFDom::LB;
      oc.add_domain( t, FFDom( 0., 1., 4, FFDom::LGR, 3 ) );  oc.set_evolution_domain( t );
      oc.add_input( p, {} );  oc.update_ref( p, .7 );
      if( !model ){                                  // x' = -p t x: outputs at two times, an integral over t, a function of one
        FFVar x = M.add_var( "x" );
        oc.add_state( x, {t} );  oc.update_ref( x, 1. );
        oc.add_equation( OpP( x, t ) + p * t * x, {t}, {TI}, io );  oc.add_equation( x - 1., {t}, {FFDom::LB}, ii );
        oc.add_output( OpE( x, t, 1. ) );  oc.add_output( OpE( x, t, .25 ) );
        oc.add_output( OpI( std::vector<FFVar>{ x }, { t } )[0] );  oc.add_output( p * sqr( OpE( x, t, 1. ) ) );
      }
      else{                                          // u_t = .1 u_zz - p u, zero flux, a transition u(.5+) = u(.5-)/2 + p
        FFVar z = M.add_var( "z" ), u = M.add_var( "u" );
        int const ZI = FFDom::ALL - FFDom::LB - FFDom::UB;
        oc.add_domain( z, FFDom( 0., 1., 2, FFDom::LGL, 4 ) );
        oc.add_state( u, {t,z} );  oc.update_ref( u, 1. );
        oc.add_equation( OpP( u, t ) - .1 * OpP( OpP( u, z ), z ) + p * u, {t,z}, {TI, ZI}, io );
        oc.add_equation( OpP( u, z ), {t,z}, {TI, FFDom::LB}, ib );  oc.add_equation( OpP( u, z ), {t,z}, {TI, FFDom::UB}, ib );
        oc.add_equation( u - 1. - .5 * cos( PI * z ), {t,z}, {FFDom::LB, FFDom::ALL}, ii );
        oc.add_transition( { .5 * u + p }, { u }, t, .5 );
        oc.add_output( OpI( std::vector<FFVar>{ OpE( u, t, 1. ) }, { z } )[0] );
      }
      oc.options.SOLVE.RES_TOL = 1e-12;  oc.options.DISPLAY_LEVEL = 0; };
    std::string const name = model? "PDE with a transition": "ODE with outputs along t";
    FFGraph M;  OCFESLV oc( &M );  FFVar p;  declare( M, oc, p );
    std::vector<double> var, inp;
    if( !oc.setup() || !oc.init( var, inp, nullptr ) || !oc.solve( var.data(), inp.data(), nullptr ).converged ){
      std::cerr << "ERROR: marching solve, " << name << "\n";  return false; }
    FFGraph M2;  OCFESLV mono( &M2 );  FFVar p2;  declare( M2, mono, p2 );  mono.options.SOLVE.MARCHING = false;
    std::vector<double> var2, inp2;
    if( !mono.setup() || !mono.init( var2, inp2, nullptr ) || !mono.solve( var2.data(), inp2.data(), nullptr ).converged ){
      std::cerr << "ERROR: monolithic solve, " << name << "\n";  return false; }
    size_t const ns = oc.n_horizon_sta(), ni = oc.n_horizon_inp(), ne = oc.n_horizon_eqn(), nf = oc.n_horizon_fct(), nc = ns + ni;
    print_bool_check( name + ": the horizon is the windows stacked", oc.is_marching()
                      && ns == oc.n_march_steps() * oc.n_colloc_sta() && ne == oc.n_march_steps() * oc.n_colloc_eqn(), ok );
    std::vector<double> z0;
    for( auto const& b : oc.march_trajectory() ) z0.insert( z0.end(), b.var.begin(), b.var.end() );
    z0.insert( z0.end(), inp.begin(), inp.end() );
    for( int policy : { (int)FFOCFERES::SHALLOW, (int)FFOCFERES::COPY } ){
      std::string const pol = policy == FFOCFERES::COPY? " [COPY]": " [SHALLOW]";
      FFGraph G;  std::vector<FFVar> X( ns ), U( ni ), XU;
      for( size_t i = 0; i < ns; ++i ) XU.push_back( X[i] = G.add_var( "X" + std::to_string( i ) ) );
      for( size_t i = 0; i < ni; ++i ) XU.push_back( U[i] = G.add_var( "U" + std::to_string( i ) ) );
      FFOCFERES Op;
      std::vector<FFVar> R = Op( X, U, {}, &oc, policy, "horizon" );
      if( R.size() != ne + nf ){ print_bool_check( name + pol + ": the operation's rows", false, ok );  continue; }
      std::vector<double> r0( ne + nf );
      G.eval( R, r0, XU, z0 );
      double rres = 0., rfct = 0., rmono = 0.;
      for( size_t i = 0; i < ne; ++i ) rres = std::max( rres, std::fabs( r0[i] ) );
      for( size_t i = 0; i < nf; ++i ){ rfct = std::max( rfct, std::fabs( r0[ne+i] - oc.val_function()[i] ) );
                                         rmono = std::max( rmono, std::fabs( r0[ne+i] - mono.val_function()[i] ) ); }
      print_check( name + pol + ": residual rows at the march's solution", rres, 1e-10, ok );
      print_check( name + pol + ": output rows there = val_function()", rfct, 1e-12, ok );
      print_check( name + pol + ": ... = the monolithic solver's outputs", rmono, 1e-9, ok );
      // the derivatives at a point off the solution, against central differences
      std::vector<double> z1( z0 );
      for( size_t j = 0; j < ns; ++j ) z1[j] += .03 * std::sin( 1. + 2.3 * j );
      std::vector<double> FD( ( ne + nf ) * nc, 0. ), rp( ne + nf ), rm( ne + nf );
      double const h = 1e-6;
      for( size_t j = 0; j < nc; ++j ){
        std::vector<double> zp( z1 ), zm( z1 );  zp[j] += h;  zm[j] -= h;
        G.eval( R, rp, XU, zp );  G.eval( R, rm, XU, zm );
        for( size_t i = 0; i < ne + nf; ++i ) FD[ i * nc + j ] = ( rp[i] - rm[i] ) / ( 2. * h );
      }
      auto dense = [&]( std::vector<unsigned> const& ir, std::vector<unsigned> const& jc, std::vector<FFVar> const& d ){
        std::vector<double> dv( d.size(), 0. ), J( ( ne + nf ) * nc, 0. );
        if( !d.empty() ) G.eval( d, dv, XU, z1 );
        for( size_t k = 0; k < d.size(); ++k ) J[ size_t( ir[k] ) * nc + jc[k] ] = dv[k];
        return J; };
      auto err = [&]( std::vector<double> const& J, size_t r0_, size_t r1_ ){
        double e = 0.;  for( size_t i = r0_; i < r1_; ++i ) for( size_t j = 0; j < nc; ++j )
          e = std::max( e, std::fabs( J[ i*nc+j ] - FD[ i*nc+j ] ) / std::max( 1., std::fabs( FD[ i*nc+j ] ) ) );
        return e; };
      auto sF = G.SFAD( R, XU );
      std::vector<double> const JF = dense( std::get<0>( sF ), std::get<1>( sF ), std::get<2>( sF ) );
      auto sB = G.SBAD( R, XU );
      std::vector<double> const JB = dense( std::get<0>( sB ), std::get<1>( sB ), std::get<2>( sB ) );
      print_check( name + pol + ": residual rows, forward derivative vs FD", err( JF, 0, ne ), 1e-6, ok );
      print_check( name + pol + ": output rows, forward derivative vs FD", err( JF, ne, ne + nf ), 1e-6, ok );
      print_check( name + pol + ": all rows, reverse derivative vs FD", err( JB, 0, ne + nf ), 1e-6, ok );
      print_bool_check( name + pol + ": sparse -- the derivative's " + std::to_string( std::get<0>( sF ).size() ) + " entries (of "
                        + std::to_string( ( ne + nf ) * nc ) + ") are the horizon map's pattern", std::get<0>( sF ).size() == std::get<0>( sB ).size()
                        && std::get<0>( sF ).size() == oc.n_horizon_eqn_nnz() + oc.n_horizon_fct_nnz(), ok );
      std::vector<FFDep> xdep( nc );  for( size_t i = 0; i < nc; ++i ) xdep[i].indep( static_cast<int>( i ) );
      std::vector<FFDep> rdep( ne + nf );
      G.eval( R, rdep, XU, xdep );
      size_t miss = 0;
      for( size_t i = 0; i < ne + nf; ++i ){
        std::set<size_t> const got = dep_cols( rdep[i] );
        for( size_t j = 0; j < nc; ++j ) if( std::fabs( FD[ i*nc+j ] ) > 1e-9 && !got.count( j ) ) ++miss;
      }
      print_bool_check( name + pol + ": the dependencies hold every column the differences find", miss == 0, ok );
    }
  }
  // the same solver set up a second time
  {
    FFGraph M;  OCFESLV oc( &M );  FFPartial OpP;  FFEval OpE;
    FFVar t = M.add_var( "t" ), x = M.add_var( "x" ), p = M.add_var( "p" );
    oc.add_domain( t, FFDom( 0., 1., 4, FFDom::LGR, 3 ) );  oc.set_evolution_domain( t );
    oc.add_state( x, {t} );  oc.update_ref( x, 1. );  oc.add_input( p, {} );  oc.update_ref( p, .7 );
    oc.add_equation( OpP( x, t ) + p * x, {t}, {FFDom::ALL - FFDom::LB}, OCFESLV::EqnOptions( OCFESLV::EqnRole::INTERIOR, 0 ) );
    oc.add_equation( x - 1., {t}, {FFDom::LB}, OCFESLV::EqnOptions( OCFESLV::EqnRole::INITIAL, 0 ) );
    oc.add_transition( { 2. * x }, { x }, t, .5 );
    oc.add_output( OpE( x, t, 1. ) );
    oc.options.DISPLAY_LEVEL = 0;
    double f[2] = { 0., 0. };
    for( int run = 0; run < 2; ++run ){
      std::vector<double> var, inp;
      if( !oc.setup() || !oc.init( var, inp, nullptr ) || !oc.solve( var.data(), inp.data(), nullptr ).converged ) break;
      f[run] = oc.val_function()[0];
    }
    print_check( "a marching solver with a transition set up twice: x(1) ~ 2 e^-.7",  std::fabs( f[0] - 2. * std::exp( -.7 ) ), 1e-3, ok );
    print_check( "... the same both times", f[0]? std::fabs( f[1] - f[0] ): 1., 0., ok );
  }
  return ok;
}

int main()
{
  bool ok = true;

  std::cout << "\n========== OCFE_ffipdae: external DAG PDE collocation =========="
            << "\n";

  // ---------------------------------------------------------------------
  // 1. Build the reference OCFESLV.
  // ---------------------------------------------------------------------
  FFGraph DAG;
  FFVar c   = DAG.add_var( "c" );
  FFVar u0v = DAG.add_var( "u0" );
  FFVar t   = DAG.add_var( "t" );
  FFVar x   = DAG.add_var( "x" );
  FFVar u   = DAG.add_var( "u(t,x)" );

  double const tf = 1.;
  double const xf = 1.;
  double const c_ref  = 0.5;
  double const u0_ref = 1.25;

  FFPartial OpP;
  FFVar PDE  = OpP( u, t ) + c * OpP( u, x );
  FFVar INI  = u - u0v * sin( 2. * PI / xf * x );
  FFVar BCIN = u + u0v * sin( 2. * PI * c / xf * t );

  size_t const n_el_t = 1;
  size_t const n_nd_t = 4;
  size_t const n_el_x = 1;
  size_t const n_nd_x = 4;

  FFDom dom_t( 0., tf, n_el_t, FFDom::LGR, n_nd_t );
  FFDom dom_x( 0., xf, n_el_x, FFDom::LGL, n_nd_x );
  if( !dom_t.set_nodes() || !dom_x.set_nodes() ){
    std::cerr << "ERROR: node construction failed\n";
    return 1;
  }

  auto phys_node = []( FFDom const& dom, size_t const iel, size_t const inode ){
    return dom.lo_dom + dom.w_elem * ( static_cast<double>( iel )
         + 0.5 * ( dom.lgnodes()[inode] + 1.0 ) );
  };
  double const t_obs = phys_node( dom_t, 0, 2 );
  double const x_obs = phys_node( dom_x, 0, 3 );

  OCFESLV oc( &DAG );
  oc.options.DISPLAY_LEVEL   = 0;
  oc.options.REDUCE.ORDER    = OCFESLV::Options::RED_NONE;
  oc.options.CLASSIFY.MODE        = OCFESLV::Options::CLASS_AUTO;
  oc.options.INTERFACE.IMPOSITION = OCFESLV::Options::IC_STRONG;
  oc.options.INTERFACE.TYPE  = OCFESLV::Options::IC_AUTO;

  oc.add_domain( t, dom_t );
  oc.add_domain( x, dom_x );
  oc.add_state ( u, {t,x} );
  oc.add_input ( {c,u0v} );
  oc.update_ref( c,   c_ref );
  oc.update_ref( u0v, u0_ref );
  oc.update_ref( u, [&]( OCFESLV::t_Coord const& coord ){
    return u_exact( coord.at( t ), coord.at( x ), c_ref, u0_ref, xf );
  } );
  oc.set_evolution_domain( t );

  oc.add_equation( PDE,  {t,x}, {FFDom::ALL-FFDom::LB,FFDom::ALL-FFDom::LB},
                   OCFESLV::EqnOptions( OCFESLV::EqnRole::INTERIOR, 0 ) );
  oc.add_equation( INI,  {t,x}, {FFDom::LB,FFDom::ALL},
                   OCFESLV::EqnOptions( OCFESLV::EqnRole::INITIAL, 0 ) );
  oc.add_equation( BCIN, {t,x}, {FFDom::ALL-FFDom::LB,FFDom::LB},
                   OCFESLV::EqnOptions( OCFESLV::EqnRole::BOUNDARY, 0 ) );

  // Output rows are included to test that FFOCFERES stacks equation rows
  // followed by scalar output rows exactly like OCFESLV::n_colloc_rows().
  oc.add_output( u,   {t,x}, {t_obs,x_obs} );
  oc.add_output( u*u, {t,x}, {t_obs,x_obs} );

  if( !oc.setup() ){
    std::cerr << "ERROR: OCFESLV::setup failed\n";
    return 1;
  }

  size_t const nVar  = oc.n_colloc_sta();
  size_t const nInp  = oc.n_colloc_inp();
  size_t const nEqn  = oc.n_colloc_eqn();
  size_t const nFct  = oc.n_colloc_fct();
  size_t const nRows = oc.n_colloc_rows();
  size_t const nCol  = nVar + nInp;
  size_t const nNnz  = oc.n_colloc_eqn_nnz() + oc.n_colloc_fct_nnz();

  std::cout << "OCFESLV sizes: nVar=" << nVar
            << " nInp=" << nInp
            << " nEqn=" << nEqn
            << " nFct=" << nFct
            << " nRows=" << nRows
            << " nnz=" << nNnz << "\n";

  if( nInp != 2 || nRows != nEqn+nFct ){
    std::cerr << "ERROR: unexpected OCFESLV dimensions\n";
    return 1;
  }

  // ---------------------------------------------------------------------
  // 2. Create a nontrivial test point: initialise from references, then
  //    perturb states and inputs so residuals and input sensitivities are nonzero.
  // ---------------------------------------------------------------------
  std::vector<double> var, inp;
  if( !oc.init( var, inp, nullptr ) ){
    std::cerr << "ERROR: OCFESLV::init failed\n";
    return 1;
  }
  if( var.size() != nVar || inp.size() != nInp ){
    std::cerr << "ERROR: OCFESLV::init returned inconsistent vector sizes\n";
    return 1;
  }

  for( size_t i=0; i<var.size(); ++i )
    var[i] += 1e-3 * std::cos( 0.31 * double(i) + 0.7 );
  inp[0] += 1.25e-2;
  inp[1] -= 8.0e-2;

  std::vector<double> xAll;
  xAll.reserve( nCol );
  xAll.insert( xAll.end(), var.begin(), var.end() );
  xAll.insert( xAll.end(), inp.begin(), inp.end() );

  // ---------------------------------------------------------------------
  // 3. Direct OCFESLV evaluation and derivatives.
  // ---------------------------------------------------------------------
  std::vector<double> eqn_ref( nEqn, 0.0 );
  std::vector<double> fct_ref( nFct, 0.0 );
  if( !oc.eval( eqn_ref.data(), fct_ref.data(), var.data(), inp.data(), nullptr ) ){
    std::cerr << "ERROR: OCFESLV::eval failed\n";
    return 1;
  }

  std::vector<double> row_ref;
  row_ref.reserve( nRows );
  row_ref.insert( row_ref.end(), eqn_ref.begin(), eqn_ref.end() );
  row_ref.insert( row_ref.end(), fct_ref.begin(), fct_ref.end() );

  std::vector<size_t> nnz( nRows, 0 );
  if( !oc.deriv( nnz.data(), nullptr ) ){
    std::cerr << "ERROR: OCFESLV::deriv sparsity count failed\n";
    return 1;
  }
  std::vector< std::vector<size_t> > col_store( nRows );
  std::vector<size_t*> col_ptr( nRows, nullptr );
  for( size_t i=0; i<nRows; ++i ){
    col_store[i].resize( nnz[i] );
    col_ptr[i] = col_store[i].data();
  }
  if( !oc.deriv( nnz.data(), col_ptr.data() ) ){
    std::cerr << "ERROR: OCFESLV::deriv sparsity columns failed\n";
    return 1;
  }

  size_t nnz_sum = std::accumulate( nnz.begin(), nnz.end(), size_t(0) );
  if( nnz_sum != nNnz ){
    std::cerr << "ERROR: n_colloc_*_nnz mismatch: rows sum " << nnz_sum
              << " vs reported " << nNnz << "\n";
    return 1;
  }

  std::vector<double> grad_eqn( oc.n_colloc_eqn_nnz(), 0.0 );
  std::vector<double> grad_fct( oc.n_colloc_fct_nnz(), 0.0 );
  if( !oc.deriv( grad_eqn.data(), grad_fct.data(), var.data(), inp.data(), nullptr ) ){
    std::cerr << "ERROR: OCFESLV::deriv values failed\n";
    return 1;
  }

  std::vector<double> grad_ref;
  grad_ref.reserve( nNnz );
  grad_ref.insert( grad_ref.end(), grad_eqn.begin(), grad_eqn.end() );
  grad_ref.insert( grad_ref.end(), grad_fct.begin(), grad_fct.end() );

  std::vector<double> jac_ref( nRows * nCol, 0.0 );
  size_t kflat = 0;
  for( size_t i=0; i<nRows; ++i ){
    for( size_t j=0; j<nnz[i]; ++j, ++kflat ){
      if( col_store[i][j] >= nCol ){
        std::cerr << "ERROR: sparsity column out of range at row " << i
                  << ": " << col_store[i][j] << " >= " << nCol << "\n";
        return 1;
      }
      jac_ref[i*nCol + col_store[i][j]] = grad_ref[kflat];
    }
  }

  // ---------------------------------------------------------------------
  // 4. External operation graphs for SHALLOW and COPY policies.
  // ---------------------------------------------------------------------
  ok &= run_external_policy( "SHALLOW", FFOCFERES::SHALLOW, oc,
                             nVar, nInp, nRows, nCol, nNnz,
                             xAll, row_ref, jac_ref, col_store, nnz );

  ok &= run_external_policy( "COPY", FFOCFERES::COPY, oc,
                             nVar, nInp, nRows, nCol, nNnz,
                             xAll, row_ref, jac_ref, col_store, nnz );

  ok &= outputs_along_t();
  ok &= outputs_over_space();
  ok &= marching_horizon();

  std::cout << "\nExternal collocation operation checks: "
            << ( ok? "PASS": "FAIL" ) << "\n";
  return ok? 0: 1;
}

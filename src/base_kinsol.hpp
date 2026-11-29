// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

#ifndef CRONOS__BASE_KINSOL_HPP
#define CRONOS__BASE_KINSOL_HPP

#include <sstream>
#include <cmath>
#include <string>
#include <limits>
#include <vector>
#include <cstring>

#include <kinsol/kinsol.h>
#include <kinsol/kinsol_ls.h>
#include <nvector/nvector_serial.h>
#include <sunmatrix/sunmatrix_dense.h>
#include <sunlinsol/sunlinsol_dense.h>
#include <sunmatrix/sunmatrix_sparse.h>
#include "sunlinsol_cronos.hpp"
#if defined (CRONOS__WITH_KLU)
  #include <sunmatrix/sunmatrix_sparse.h>
  #include <sunlinsol/sunlinsol_klu.h>
#endif

#include "base_sundials.hpp"

namespace mc
{
//! @brief C++ base class wrapping SUNDIALS KINSOL for the consistent initial-condition solve
////////////////////////////////////////////////////////////////////////
//! mc::BASE_KINSOL is the corrector behind an initial-condition SOLVE: the INITIAL rows together with
//! the INTERIOR rows at t0, in the unknowns (x, dx/dt).  It is shared -- an ODE consumer with implicit
//! initial rows wants it as much as a DAE consumer does -- and it deliberately owns NO options object:
//! its knobs are a plain struct a solver embeds in its own INITIAL group, so there is one `options` per
//! solver, as everywhere else.
//!
//! WHAT IT KNOWS THAT PLAIN KINSOL DOES NOT (plan §3.12).  Newton converges LINEARLY at a rank-deficient
//! root -- the error halves per iteration, so ~24 iterations reach ~6e-8 and then stall -- and no
//! corrector fixes that; it needs rank-revealing linear algebra.  The pendulum released horizontally is
//! such a root BY CONSTRUCTION (the position constraint's gradient collapses onto the row pinning x), and
//! the DOF COUNT passes while the Jacobian is singular.  So a stall is REPORTED as a rank diagnosis, not
//! retried, and the caller decides whether to hand off to a rank-revealing path.
//!
//! Also handled explicitly: starting AT a root.  KINSOL's linear-solver setup fails (-11) on a zero
//! residual, and a reinitialisation after a discontinuity frequently starts at or near consistency.
//!
//! A RESIDUAL IS EVALUATED ONCE AT A POINT.  A solve asks for the residual at its starting point three times -- the
//! test above, KINSOL's first evaluation, and again KINSOL's when the polish restarts it where the first iteration
//! ended -- and twice at the polished point (KINSOL's, then the acceptance test): the last evaluation is kept, and
//! returned when the residual is asked again at the same point, bit for bit.
////////////////////////////////////////////////////////////////////////
class BASE_KINSOL
: public virtual BASE_SUNDIALS
{
public:
  //! @brief The knobs of the IC solve, to be EMBEDDED in a solver's INITIAL option group
  struct Knobs
  {
    //! @brief stopping tolerance on the scaled residual norm
    double FTOL = 1e-10;
    //! @brief stopping tolerance on the scaled step -- what stops a slowly converging iteration
    double STEPTOL = 1e-14;
    //! @brief maximum scaled length of a Newton step (KINSetMaxNewtonStep).  0 (default) = AUTOMATIC: with the line
    //! search on, effectively unbounded (1e8) -- the line search, not the bound, keeps a step from overshooting;
    //! with it off, KINSOL's own default, since the bound is then the only safeguard.  KINSOL's default is
    //! 1000 ||u0|| clamped below at 1, which from a seed near zero clips every step to length 1 and exits with
    //! KIN_MXNEWT_5X_EXCEEDED (-7) whenever the consistent state is more than a few units away (found by the MoL
    //! gate, 2 Nov 2026: a flux auxiliary that must move from 0 to 10).  A positive value is used as given.
    double MAXNEWTONSTEP = 0.;
    //! @brief iteration cap
    int MAXIT = 200;
    //! @brief The INTEGRATOR's tolerances, when the consistent point is to be polished to them (both 0: no polish).
    //! A residual below FTOL pins an ill-conditioned algebraic unknown only to ~FTOL / its row scale, and an
    //! integrator that error-tests that unknown at ATOL then rejects every first step (DAESLV_mol at 5x7, atol 1e-13:
    //! a 1.8e-12 correction weighted 1e13).  The polish runs KINSOL's scaled-step criterion with the integrator's
    //! error weights 1 / (RTOL |y| + ATOL) as the scaling -- IDACalcIC's own test -- until the weighted Newton
    //! correction is below WSTEPTOL.
    double RTOL = 0., ATOL = 0.;
    //! @brief the polish's bound on the weighted Newton correction (IDACalcIC's epsIC)
    double WSTEPTOL = 0.01;
    //! @brief use the line-search globalisation (KIN_LINESEARCH) rather than plain Newton (KIN_NONE).
    //! Made no measurable difference on the §3.12 systems; kept because it costs nothing where it does not help
    bool LINESEARCH = true;
    //! @brief Jacobian refresh interval: 1 = every iteration (KINSetMaxSetupCalls)
    int MAXSETUP = 1;
    //! @brief use a sparse direct linear solver (SPARSE_SOLVER, below) rather than dense LU
    bool SPARSE = false;
    //! @brief Under SPARSE, the direct solver factorising the CSC Jacobian: KLU (SUNDIALS' own, the default), or one of
    //! CRONOS' SUNLinearSolvers (sunlinsol_cronos.hpp) -- SuperLU, UMFPACK, SPQR -- each where its build flag is set.
    //! (10 Nov 2026; SuperLU_MT, which SUNDIALS wraps natively, kept as a future option.)
    //! SUPERLU_SPQR: sparse LU, the rank-revealing QR for a setup whose LU is singular (OCFESLV's SOLVE_SPQR tiers).
    enum SparseSolver { KLU = 0, SUPERLU, UMFPACK, SPQR, SUPERLU_SPQR };
    SparseSolver SPARSE_SOLVER = KLU;
    //! @brief iteration count above which a CONVERGED solve is read as linearly convergent, i.e. the
    //! rank-deficiency signature.  Newton at a simple root is quadratic -- a handful of iterations from any
    //! sane guess (4 on the §3.12 full-rank system from far away) -- while at a double root it halves the
    //! error each step.  The residual is NO guide: there F ~ y^2, so |F| meets FTOL while the SOLUTION is
    //! only accurate to sqrt(FTOL).  Measured: 17 iterations to |F| = 1e-10 with |y| ~ 1e-5.
    int SLOW_ITERS = 12;
  };

  //! @brief How the solve ended
  enum Status {
    OK = 0,          //!< converged to FTOL
    AT_ROOT,         //!< the starting point already satisfied FTOL: nothing was solved
    RANK_DEFICIENT,  //!< converged LINEARLY (or stalled): the Jacobian is rank-deficient at this root and the
                     //!< solution is accurate only to about sqrt(FTOL), whatever the residual says
    FAILED           //!< KINSOL returned an error that is not the plateau signature
  };

  //! @brief What happened, for the caller's diagnosis
  struct Report
  {
    Status status = FAILED;
    int kin_flag = 0;          //!< KINSOL's own return code
    long iterations = 0;
    double fnorm = 0.;         //!< final scaled residual norm
    std::string message;
  };

  //! @brief Residual callback: F(y) into f, both of size n.  Returns 0 on success.
  typedef int (*ResFn)( int n, double const* y, double* f, void* user );
  //! @brief Dense Jacobian callback, column-major J[i + n*j] = dF_i/dy_j.  Returns 0 on success.
  typedef int (*JacFn)( int n, double const* y, double* J, void* user );
  //! @brief Sparse Jacobian callback: fills the CSC VALUE array in the order of the pattern below.
  typedef int (*SpJacFn)( int n, double const* y, double* val, void* user );

  //! @brief The CSC pattern and its callback, as the integrator's KLU path carries them.  Supply this and
  //! set Knobs::SPARSE to factorize with SUNLinSol_KLU instead of dense LU; without it SPARSE would select
  //! KLU for the solve while leaving KINSOL to difference-quotient the Jacobian, which is worse than dense.
  struct Sparsity
  {
    std::vector<sunindextype> colptr, rowidx;
    SpJacFn jac = nullptr;
  };

  //! @brief Solve F(y) = 0 from the starting point in @p y, which holds the solution on return
  //! @p uscale, @p fscale: KINSOL's scalings of the unknowns and of the residual (all 1 when absent); @p what: the
  //! system named in the messages ("initial-condition" for the consistent initialisation, its first caller).
  static Report solve
    ( int const n, ResFn res, JacFn jac, void* user, std::vector<double>& y, Knobs const& k,
      Sparsity const* sp = nullptr, std::vector<double> const* uscale = nullptr,
      std::vector<double> const* fscale = nullptr, char const* what = "initial-condition" );

  //! @brief The margin over eps sum_j |J_ij| |y_j| within which a row's residual counts as rounding (see at_roundoff)
  static constexpr double ROUNDOFF_MARGIN = 10.;
  //! @brief Whether F(y) is zero TO ROUNDING: every row below @p ftol, or within ROUNDOFF_MARGIN of the rounding of
  //! the terms it cancels, eps sum_j |J_ij| |y_j| (the componentwise backward-error bound; the Jacobian at @p y, sparse
  //! or dense as supplied).  @p worst: the largest |F_i| over that bound among the rows above @p ftol.  False when no
  //! analytic Jacobian is at hand, or a callback fails.
  static bool at_roundoff
    ( int const n, ResFn res, JacFn jac, void* user, std::vector<double> const& y, Sparsity const* sp, double const ftol,
      double& worst )
    {
      worst = 0.;
      std::vector<double> f( n ), fl( n, 0. );
      if( res( n, y.data(), f.data(), user ) ) return false;
      if( sp && sp->jac && !sp->colptr.empty() ){
        std::vector<double> val( sp->rowidx.size() );
        if( sp->jac( n, y.data(), val.data(), user ) ) return false;
        for( int j = 0; j < n; ++j ) for( sunindextype e = sp->colptr[j]; e < sp->colptr[j+1]; ++e ) fl[ sp->rowidx[e] ] += std::fabs( val[e]*y[j] ); }
      else if( jac ){
        std::vector<double> J( (size_t)n*n );
        if( jac( n, y.data(), J.data(), user ) ) return false;
        for( int j = 0; j < n; ++j ) for( int i = 0; i < n; ++i ) fl[i] += std::fabs( J[ i + (size_t)n*j ]*y[j] ); }
      else return false;
      for( int i = 0; i < n; ++i ){
        if( !( std::fabs( f[i] ) > ftol ) ) continue;
        double const bound = std::numeric_limits<double>::epsilon()*fl[i];
        worst = std::max( worst, bound > 0.? std::fabs( f[i] )/bound: std::numeric_limits<double>::infinity() ); }
      return worst <= ROUNDOFF_MARGIN;
    }

protected:
  BASE_KINSOL() {}
  virtual ~BASE_KINSOL() {}

private:
  //! @brief The last residual evaluation of a solve: its point and its values (see the class: once at a point)
  struct Last { std::vector<double> y, f;  bool set = false; };
  //! @brief The residual at @p y: the last evaluation's values where @p y is its point bit for bit, the callback's
  //! otherwise -- kept if it succeeded
  static int _eval( ResFn res, void* user, int const n, double const* y, double* f, Last& last )
    { if( last.set && !std::memcmp( y, last.y.data(), (size_t)n*sizeof( double ) ) ){
        std::copy( last.f.begin(), last.f.end(), f );  return 0; }
      int const rc = res( n, y, f, user );
      last.set = !rc;
      if( !rc ){ last.y.assign( y, y + n );  last.f.assign( f, f + n ); }
      return rc; }
  struct Shim { ResFn res; JacFn jac; SpJacFn spjac; void* user; int n; std::vector<double> Jbuf;
                std::vector<sunindextype> colptr, rowidx; Last* last; };
  static int _res( N_Vector uu, N_Vector ff, void* p )
    { Shim* s = static_cast<Shim*>( p );
      return _eval( s->res, s->user, s->n, N_VGetArrayPointer( uu ), N_VGetArrayPointer( ff ), *s->last ); }
  static int _spjac( N_Vector uu, N_Vector, SUNMatrix J, void* p, N_Vector, N_Vector )
    { Shim* s = static_cast<Shim*>( p );
      // the PATTERN has to be rewritten every call: KINSOL zeroes the matrix first, which clears the
      // index arrays along with the data.  The integrator's sparse Jacobian does the same.
      for( int c = 0; c <= s->n; ++c )           SM_INDEXPTRS_S( J )[c] = s->colptr[c];
      for( size_t e = 0; e < s->rowidx.size(); ++e ) SM_INDEXVALS_S( J )[e] = s->rowidx[e];
      return s->spjac( s->n, N_VGetArrayPointer( uu ), SM_DATA_S( J ), s->user ); }
  static int _jac( N_Vector uu, N_Vector, SUNMatrix J, void* p, N_Vector, N_Vector )
    { Shim* s = static_cast<Shim*>( p );
      int const rc = s->jac( s->n, N_VGetArrayPointer( uu ), s->Jbuf.data(), s->user );
      if( rc ) return rc;
      for( int j = 0; j < s->n; ++j ) for( int i = 0; i < s->n; ++i ) SM_ELEMENT_D( J, i, j ) = s->Jbuf[ i + s->n*j ];
      return 0; }
};

inline
BASE_KINSOL::Report
BASE_KINSOL::solve
( int const n, ResFn res, JacFn jac, void* user, std::vector<double>& y, Knobs const& k, Sparsity const* sp,
  std::vector<double> const* uscale, std::vector<double> const* fscale, char const* what )
{
  Report R;
  bool const polish = ( k.RTOL > 0. || k.ATOL > 0. );
  // AT the root already?  KINSOL's setup fails (-11) on a zero residual, and a reinitialisation after a
  // discontinuity often starts consistent; this is the common case, not the odd one.  (With a polish requested,
  // residual consistency is not the criterion: only an exactly zero residual is at the root.)
  Last last;
  { std::vector<double> f( n );
    if( _eval( res, user, n, y.data(), f.data(), last ) == 0 ){
      double nrm = 0.; for( double const v : f ) nrm = std::max( nrm, std::fabs( v ) );
      if( nrm <= ( polish? 0.: k.FTOL ) ){ R.status = AT_ROOT; R.fnorm = nrm; R.message = "already consistent"; return R; }
    } }

  SUNContext ctx = nullptr;
  if( SUNContext_Create( SUN_COMM_NULL, &ctx ) < 0 ){ R.message = "SUNContext_Create failed"; return R; }
  // Silence SUNDIALS' own error banner on THIS context: a failure here is INTERPRETED below -- a singular
  // Jacobian is reported as a rank diagnosis naming the model -- so "[ERROR] ... failed in an unrecoverable
  // manner" is noise above a passing suite, and misleading about the cause.  We own the context, so the
  // handler is cleared only for the IC solve.
  SUNContext_ClearErrHandlers( ctx );
  N_Vector uu = N_VNew_Serial( n, ctx ), sc = N_VNew_Serial( n, ctx );
  N_VConst( 1., sc );
  for( int i = 0; i < n; ++i ) N_VGetArrayPointer( uu )[i] = y[i];
  bool const sparse = ( k.SPARSE && sp && sp->jac && !sp->colptr.empty() );
  // (the dense Jacobian's buffer for a dense solve only: n x n zeros were allocated for a sparse one too)
  Shim shim{ res, jac, sparse? sp->jac: nullptr, user, n, std::vector<double>( sparse? 0: (size_t)n * n ),
             sparse? sp->colptr: std::vector<sunindextype>(),
             sparse? sp->rowidx: std::vector<sunindextype>(), &last };

  void* mem = KINCreate( ctx );
  KINInit( mem, _res, uu );
  KINSetUserData( mem, &shim );
  KINSetFuncNormTol( mem, k.FTOL );
  KINSetScaledStepTol( mem, k.STEPTOL );
  if( k.MAXNEWTONSTEP > 0. )  KINSetMaxNewtonStep( mem, k.MAXNEWTONSTEP );
  else if( k.LINESEARCH )      KINSetMaxNewtonStep( mem, 1e8 );       // automatic: the line search governs
  KINSetNumMaxIters( mem, k.MAXIT );
  KINSetMaxSetupCalls( mem, k.MAXSETUP );
  SUNMatrix A = nullptr; SUNLinearSolver LS = nullptr;
  if( sparse ){
    // the same shape the integrator's KLU path uses: CSC, pattern copied in, analytic values per call
    sunindextype const nnz = sp->rowidx.size();
    A = SUNSparseMatrix( n, n, nnz? nnz: 1, CSC_MAT, ctx );
    for( int c = 0; c <= n; ++c )      SM_INDEXPTRS_S( A )[c] = sp->colptr[c];
    for( sunindextype e = 0; e < nnz; ++e ) SM_INDEXVALS_S( A )[e] = sp->rowidx[e];
    if( k.SPARSE_SOLVER == Knobs::KLU ){
#if defined (CRONOS__WITH_KLU)
      LS = SUNLinSol_KLU( uu, A, ctx );
#endif
    }
    else{
      SunLinSolCronos::Backend const be = k.SPARSE_SOLVER == Knobs::SUPERLU? SunLinSolCronos::SUPERLU:
                                          k.SPARSE_SOLVER == Knobs::UMFPACK? SunLinSolCronos::UMFPACK:
                                          k.SPARSE_SOLVER == Knobs::SPQR?    SunLinSolCronos::SPQR: SunLinSolCronos::SUPERLU_SPQR;
      LS = SunLinSolCronos::create( uu, A, be, ctx );
    }
    if( !LS ){
      R.message = std::string( "the sparse direct solver " ) + ( k.SPARSE_SOLVER == Knobs::KLU? "KLU":
                  SunLinSolCronos::name( k.SPARSE_SOLVER == Knobs::SUPERLU? SunLinSolCronos::SUPERLU:
                  k.SPARSE_SOLVER == Knobs::UMFPACK? SunLinSolCronos::UMFPACK:
                  k.SPARSE_SOLVER == Knobs::SPQR? SunLinSolCronos::SPQR: SunLinSolCronos::SUPERLU_SPQR ) ) + " is not available in this build";
      SUNMatDestroy( A );  N_VDestroy( uu );  N_VDestroy( sc );  KINFree( &mem );  SUNContext_Free( &ctx );
      return R;
    }
  }
  else
  { A = SUNDenseMatrix( n, n, ctx ); LS = SUNLinSol_Dense( uu, A, ctx ); }
  KINSetLinearSolver( mem, LS, A );
  if( sparse )        KINSetJacFn( mem, _spjac );        // analytic, CSC
  else if( jac )      KINSetJacFn( mem, _jac );          // analytic, dense

  N_Vector sf = N_VClone( sc );  N_VScale( 1., sc, sf );
  if( uscale && (int)uscale->size() == n ) for( int i = 0; i < n; ++i ) N_VGetArrayPointer( sc )[i] = (*uscale)[i];
  if( fscale && (int)fscale->size() == n ) for( int i = 0; i < n; ++i ) N_VGetArrayPointer( sf )[i] = (*fscale)[i];
  R.kin_flag = KINSol( mem, uu, k.LINESEARCH? KIN_LINESEARCH: KIN_NONE, sc, sf );
  KINGetNumNonlinSolvIters( mem, &R.iterations );
  KINGetFuncNorm( mem, &R.fnorm );
  for( int i = 0; i < n; ++i ) y[i] = N_VGetArrayPointer( uu )[i];

  bool const converged = ( R.kin_flag == KIN_SUCCESS || R.kin_flag == KIN_INITIAL_GUESS_OK );
  if( converged && R.iterations <= k.SLOW_ITERS ){ R.status = OK; R.message = "converged"; }
  else if( R.kin_flag == KIN_LINSOLV_NO_RECOVERY || R.kin_flag == KIN_LSETUP_FAIL ){
    // The LU setup itself failed: the Jacobian is SINGULAR at this point, not merely ill-conditioned.
    // That is the same rank deficiency as the plateau below, seen earlier and more plainly.
    R.status = RANK_DEFICIENT;
    R.message = "the linear solve failed (" + std::to_string( R.kin_flag ) + "): the " + std::string( what )
              + " Jacobian is SINGULAR at this configuration"
              + ( std::string( what ) == "initial-condition"? " -- the free initial data is degenerate here": "" );
  }
  else if( converged || ( ( R.kin_flag == KIN_STEP_LT_STPTOL || R.kin_flag == KIN_MAXITER_REACHED ) && R.fnorm <= std::sqrt( k.FTOL ) ) ){
    // the §3.12 signature: the error has been HALVING rather than squaring.  At a double root F ~ y^2, so a
    // residual that meets FTOL says nothing about the solution, which is accurate only to ~sqrt(FTOL).
    // The Jacobian is rank-deficient at this root; no corrector does better, and the caller should know.
    // A stall is this signature only NEAR a root: a point "accurate to about sqrt(FTOL)" has a residual no larger than
    // that.  An iteration that ran out of steps far from one -- a line search crawling on rows of very different scales,
    // |F| = 40 after 200 iterations -- is a failure, below; read as this diagnosis (until 13 Nov 2026) it was handed to
    // the integrator as a usable point.
    R.status = RANK_DEFICIENT;
    R.message = std::string( converged? "converged LINEARLY": "stalled" ) + " (" + std::to_string( R.iterations )
              + " iterations, |F| = " + std::to_string( R.fnorm ) + "): the " + std::string( what ) + " Jacobian is"
                " rank-deficient at this configuration -- the free initial data is degenerate here, and the"
                " solution is accurate only to about sqrt(FTOL)";
  }
  else {
    // The ROUND-OFF FLOOR of the rows: a residual cannot be driven below the rounding of the terms it cancels, about
    // eps sum_j |J_ij| |y_j| for row i (the componentwise backward-error bound).  A row carrying large terms -- one
    // divided by a small time constant, say -- has a floor above an ABSOLUTE FTOL: KINSOL then reaches the root to the
    // last bit, cannot decrease |F| any further, and reports a line-search failure where it has converged (measured:
    // |F| = 2.4e-10 .. 2.5e-8 for FTOL = 1e-10, the rows above FTOL at 0.07 .. 0.43 of that bound).  Such a point is
    // the root: every row is below FTOL or within ROUNDOFF_MARGIN of its floor.  Only what was a FAILURE comes here.
    // The test is for an iteration that GAVE UP -- the line search, the iteration or step bounds -- not for one the
    // system function stopped (OCFESLV ends its KINSOL solves that way, at its own criterion: nothing to evaluate there).
    bool const gave_up = R.kin_flag == KIN_LINESEARCH_NONCONV || R.kin_flag == KIN_LINESEARCH_BCFAIL || R.kin_flag == KIN_MAXITER_REACHED
                      || R.kin_flag == KIN_STEP_LT_STPTOL || R.kin_flag == KIN_MXNEWT_5X_EXCEEDED;
    double worst = 0.;
    if( gave_up && at_roundoff( n, res, jac, user, y, sp, k.FTOL, worst ) ){
      std::ostringstream m;  m << "converged to the round-off of its rows (|F| = " << R.fnorm << ", " << worst << " of eps sum |J||y|; KINSol " << R.kin_flag << ")";
      R.status = OK; R.message = m.str(); }
    else{
      std::ostringstream m;
      if( R.kin_flag == KIN_MAXITER_REACHED )     m << "no convergence in " << R.iterations << " iterations, |F| = " << R.fnorm;
      else if( R.kin_flag == KIN_STEP_LT_STPTOL ) m << "stalled away from a root after " << R.iterations << " iteration(s), |F| = " << R.fnorm;
      else m << "KINSol returned " << R.kin_flag << " after " << R.iterations << " iteration(s), |F| = " << R.fnorm;
      if( k.LINESEARCH && ( R.kin_flag == KIN_MAXITER_REACHED || R.kin_flag == KIN_STEP_LT_STPTOL || R.kin_flag == KIN_LINESEARCH_NONCONV ) )
        m << " -- under the line search; plain Newton (the solve's LINESEARCH knob off) may converge where the line search shortens every step";
      if( worst > 0. && worst < std::numeric_limits<double>::infinity() ) m << " (" << worst << " of the round-off of its rows, eps sum |J||y|)";
      R.status = FAILED; R.message = m.str(); } }

  // THE POLISH: from the residual-consistent point, KINSOL's scaled-step criterion in the integrator's error-weighted
  // norm, the weights from this point (near the solution, so they are the integrator's own).  The residual tolerance
  // is made negligible so it cannot stop the iteration first; convergence is the step below WSTEPTOL (KIN_SUCCESS
  // or KIN_STEP_LT_STPTOL), told from a stall by the residual still meeting FTOL.
  if( polish && R.status == OK ){
    for( int i = 0; i < n; ++i ) N_VGetArrayPointer( sc )[i] = 1./( k.RTOL*std::fabs( y[i] ) + k.ATOL );
    KINSetFuncNormTol( mem, 1e-300 );
    KINSetScaledStepTol( mem, k.WSTEPTOL );
    int const flag2 = KINSol( mem, uu, KIN_NONE, sc, sc );
    long it2 = 0;  KINGetNumNonlinSolvIters( mem, &it2 );
    std::vector<double> f( n ), y2( n );
    for( int i = 0; i < n; ++i ) y2[i] = N_VGetArrayPointer( uu )[i];
    double nrm = std::numeric_limits<double>::infinity();
    if( _eval( res, user, n, y2.data(), f.data(), last ) == 0 ){ nrm = 0.; for( double const v : f ) nrm = std::max( nrm, std::fabs( v ) ); }
    double w2 = 0.;                                    // (a root accepted at the round-off of its rows stays one under the polish)
    bool const polished = ( flag2 == KIN_SUCCESS || flag2 == KIN_INITIAL_GUESS_OK || flag2 == KIN_STEP_LT_STPTOL )
                       && ( nrm <= k.FTOL || ( !converged && at_roundoff( n, res, jac, user, y2, sp, k.FTOL, w2 ) ) );
    if( polished ){ y = y2;  R.iterations += it2;  R.fnorm = nrm; }
    else{
      R.status = RANK_DEFICIENT;
      R.message = "the polish to the integrator's tolerance stalled (KINSol " + std::to_string( flag2 ) + ", " + std::to_string( it2 )
                + " iterations, |F| = " + std::to_string( nrm ) + "): the consistent point is accurate only to the residual";
    }
  }
  SUNLinSolFree( LS ); SUNMatDestroy( A ); N_VDestroy( uu ); N_VDestroy( sc ); N_VDestroy( sf );
  KINFree( &mem ); SUNContext_Free( &ctx );
  return R;
}

} // end namespace mc

#endif

// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

#ifndef CRONOS__DAESLV_IDAS_HPP
#define CRONOS__DAESLV_IDAS_HPP

#include <map>
#include <set>
#include <string>
#include <tuple>
#include <vector>

#include <memory>
#include "daeslv_base.hpp"
#include "base_idas.hpp"
#include "base_kinsol.hpp"
#include "ffocfemol.hpp"     // a model distributed in space: the method of lines (MoL 7'b)

namespace mc
{
//! @brief C++ class integrating a model's DAE form with SUNDIALS IDAS
////////////////////////////////////////////////////////////////////////
//! mc::DAESLV_IDAS is the IDAS counterpart of mc::ODESLV_CVODES.  It takes the general mass-matrix form
//! that DAESLV_BASE extracts,
//!
//!     sum over _mMASS[0][k] of ( coefficient * dy[index] )  +  _mRES[0][k]  =  0 ,
//!
//! and hands it to IDAS as the residual, with the id vector marking which unknowns are differential.
//!
//! What it provides:
//!   * consistent initialisation by the shared KINSOL corrector (mc::BASE_KINSOL), at the initial time and at every
//!     stage boundary, the high-index hidden constraints included, so a model declares only its free initial data;
//!   * an analytic Jacobian, dense or sparse (KLU): SOLVE.LINSOL = DENSE or SPARSE, or DENSEDQ for IDAS's own
//!     difference quotient;
//!   * inputs varying in time, piecewise per stage -- the integrator restarts where their pieces change --,
//!     transitions at stage boundaries, and point, integral and trajectory outputs;
//!   * forward sensitivities (solve_fsens), and adjoint sensitivities of several outputs in one backward sweep
//!     (solve_asens), across stops and transitions;
//!   * a model DISTRIBUTED IN SPACE, by the method of lines: setup() semi-discretises it (mc::OCFEMOL) and the
//!     semi-discrete DAE becomes this solver's working model -- see @ref page_MOL.
//!
//! The residual is evaluated in the MODEL's dag rather than a solver-local copy, so nothing is inserted
//! or renamed; the coefficients and remainders come out of one subgraph in a single eval, and the
//! derivative values are folded in afterwards.
////////////////////////////////////////////////////////////////////////
class DAESLV_IDAS
: public virtual DAESLV_BASE
, public virtual BASE_IDAS
{
public:
  //! @brief Tag the DAG operation prints: "DAE[...]" and "GRAD_DAE[...]".
  static constexpr char const* FFTAG = "DAE";

  DAESLV_IDAS()
    : _nres(0), _ncoef(0)
    {}

  //! @brief Construct on the user DAG @p dag, as ODESLV_CVODES does.  Equivalent to the default
  //! constructor followed by set_dag(); it exists because consumers -- the Python binder, fdiff's
  //! factory -- construct a solver from a dag and should not have to know which solver they hold.
  DAESLV_IDAS
    ( FFGraph* dag )
    : DAESLV_IDAS()
    { set_dag( dag ); }
  virtual ~DAESLV_IDAS()
    { unregistration(); delete _dag; }

  //! @brief The solver's options: FFModel's groups (DISPLAY_LEVEL, CLASSIFY, REDUCE, FATAL, TTOL) together
  //! with the integrator's SOLVE and INITIAL.  This SHADOWS FFModel::options, exactly as OCFESLV's does, and
  //! _apply_options() is the single moment the two are reconciled -- without that override a caller's
  //! REDUCE/CLASSIFY settings would be written here and never read by the model.
  struct Options
  : public OCFEBASE::Options                 // the collocation groups (INTERFACE, OUTPUT, AUDIT, DETERMINACY, FATAL) at the SAME path as OCFESLV's
  , public BASE_IDAS::Options
  {
    //! @brief The method of lines' own group, for a model distributed in space (see setup): what a flux boundary node is
    //! in the semi-discrete DAE and whether a high-index model is reduced first.  The collocation groups are this
    //! struct's own, declared once for either solver (phase 7, 6 Nov 2026: they sat in a second copy under MOL).
    OCFEMOL::Options::t_Imposition MOL;
    //! @brief OUTPUT is the INTEGRATOR's group (RESRECORD, ...), as always on DAESLV; the collocation base's OUTPUT
    //! group (marching storage, the distributed-output grid policy) is not read by the semi-discretisation.
    using BASE_IDAS::Options::OUTPUT;
    Options()
      { OCFEMOL::Options const d;  MOL = d.IMPOSITION; }
  } options;


  //! @brief Statistics of the last solve
  Stats stats;          //!< the LIVE counters, incremented by the callbacks during a solve

  //! @brief Statistics of the last plain solve / solve_fsens / solve_asens, as ODESLV keeps them:
  //! one per solve KIND, so a forward run does not overwrite what the adjoint reported.
  Stats stats_solve;
  Stats stats_fsens;
  Stats stats_asens;

  //! @brief Apply the caller's options to the model before setup() reads any of them (ocfeslv.hpp:1383).
  void _apply_options
    ()
    override
    {
      FFModel::Options::_force_display_from_env( options.DISPLAY_LEVEL );
      FFModel::options = static_cast<FFModel::Options const&>( options );
    }

  //! @brief Extract the model as a DAE and build the evaluation plan.  False with err() set.
  //! A model DISTRIBUTED IN SPACE (a state declared over a direction other than the evolution one) is taken by
  //! the method of lines: an OCFEMOL, given this model's declarations, collocates the spatial directions, and its
  //! semi-discrete system -- one state per nodal unknown, on the declared t domain -- becomes THIS solver's working
  //! model, while the declared model stays the user's.  Solve, sensitivities, results and statistics are then this
  //! solver's own; val_state() holds the nodal unknowns, in the order of semidiscrete_states().  Setup sets
  //! SOLVE.LINSOL = SPARSE, INITIAL.KIN.SPARSE and SOLVE.SUPPRESSALG, which a semi-discrete system needs.  Inputs are
  //! set by name as for any model -- time-invariant ones are the integrator's parameters --, and transitions and
  //! outputs are taken as declared; what the method of lines does not take is refused by name (@ref page_MOL).
  bool setup
    ();

  //! @brief For a model distributed in space after setup(): the semi-discretisation (field_columns() and
  //! field_nodes() map a field to its nodal unknowns), and those unknowns -- the working model's states, in the
  //! order of val_state().  Null and empty otherwise.
  OCFEMOL const*            semidiscrete_model () const { return _mol.get(); }
  std::vector<FFVar> const& semidiscrete_states() const { return _molXc; }

protected:
  // the method of lines (see setup): the semi-discretisation and the DAG its semi-discrete system is declared on
  std::unique_ptr<OCFEMOL>      _mol;
  std::unique_ptr<FFGraph>      _molDag;
  std::vector<FFVar>            _molXc;
  FFVar                         _molT;
  bool                          _molSetupRunning = false;   //!< setup() on the semi-discrete declarations
  //! each declared input (by id) -> its working parameters, in input_dofs() order
  std::map< long, std::vector<size_t> > _molParam;   //!< declared input -> its working PARAMETER INDICES, in input_dofs order
  std::vector<size_t>                   _molGradRow; //!< declared DOF row r (declared inputs in order) -> working parameter
  bool _setup_mol
    ();
  typedef OCFEMOL::t_InputLayout const* t_InputLayoutRef;

public:

  //! @brief How many of the np() parameters are per-stage INPUT LEVELS rather than model parameters.  They
  //! are passed in solve()'s parameter vector like any other.  Non-zero exactly when the model has
  //! time-varying inputs, which is also when the rows differ stage by stage and the integrator restarts.
  size_t n_input_levels
    ()
    const
    { return _vInpLvl.size(); }

  //! @brief Computes solution of parametric DAEs over the DECLARED horizon.  Mirrors
  //! ODESLV_CVODES::solve: the model's domain already fixes the horizon, so no output times are passed --
  //! the state at every stage time is left in val_state().
  STATUS solve
    ( std::vector<double> const& p, std::vector<double> const& c=std::vector<double>(),
      std::ostream& os=std::cout );

  //! @brief Computes solution of parametric DAEs
  STATUS solve
    ( double const* p, double const* c=nullptr, std::ostream& os=std::cout )
    { std::vector<double> P, C;                 // assign() rather than the range constructor: with p or c
      if( p && _np ) P.assign( p, p + _np );    // null, or the count zero, the constructor forms a pointer
      if( c && _nc ) C.assign( c, c + _nc );    // GCC cannot prove is in bounds, and warns under -Wall
      return solve( P, C, os ); }

  //! @brief Solve with the input and constant values given BY NAME, as ODESLV_CVODES does:
  //! { {u, {v1,...,vn}}, ..., {K, {k}} }.  assemble_values() validates the list and names the offender.
  STATUS solve
    ( std::vector<FFModel::InputVal> const& vIn, std::ostream& os=std::cout )
    {
      std::vector<double> P, c;  std::string err;
      if( !_assemble_by_name( vIn, P, c, err ) ) throw std::invalid_argument( "DAESLV::solve ** " + err + "\n" );
      return solve( P, c, os );
    }

  //! @brief The parameter indices of the DOFs of declared input @p w.  For a model distributed in space the declared
  //! input is not the working model's: its DOFs are its working parameters through the bijection setup built
  //! (_molParam, in input_dofs order) -- so the control registry, fdiff's seeding and the legacy fdiff by parameter all
  //! read the declared model as such.  Otherwise, and for a working input, BASE_DE's.
  std::vector<size_t> parameter_index
    ( FFVar const& w ) const override
    {
      if( _mol && !_molSetupRunning && w.dag() && w.dag() == _usr._dagUsr ){   // not during the working model's own setup
        auto const itp = _molParam.find( w.id().second );
        if( itp != _molParam.end() ) return itp->second;
      }
      return BASE_DE::parameter_index( w );
    }

  //! @brief With no control registered the gradient's rows are every parameter in the DECLARED DOFs' order: for a model
  //! distributed in space the bijection of _setup_mol (declared DOF -> working parameter), the parameters' own otherwise.
  std::vector<size_t> _sensitivity_default
    ()
    const override
    { if( _mol && !_molSetupRunning && _molGradRow.size() == _np ) return _molGradRow;
      return BASE_DE::_sensitivity_default(); }

  //! @brief The by-name values @p vIn as the working model's parameters @p P and constants @p C -- ONE resolution for
  //! solve, solve_fsens and solve_asens.  For a model distributed in space each declared input maps to its working
  //! parameters (_molParam), which setup lays out in the declared inputs' DOF order (checked there), so P and the
  //! gradient's rows both read as the declared DOFs; otherwise BASE_DE::assemble_values.
  bool _assemble_by_name
    ( std::vector<FFModel::InputVal> const& vIn, std::vector<double>& P, std::vector<double>& C, std::string& err )
    {
      if( !_mol ) return assemble_values( vIn, P, C, err );
      P.assign( _np, 0. );  C.assign( var_declared_constant().size(), 0. );   // the working constants: the declared, in order
      return resolve_values( vIn,
        [&]( FFVar const& u, std::vector<double> const& v, std::string& e ){
          auto const itp = _molParam.find( u.id().second );
          if( itp == _molParam.end() ){ e = u.name() + " is neither an input nor a constant of the model"; return false; }
          if( v.size() != itp->second.size() ){
            e = u.name() + " has " + std::to_string( itp->second.size() ) + " DOFs, but " + std::to_string( v.size() ) + " values were given";
            return false; }
          for( size_t k = 0; k < v.size(); ++k ) P[ itp->second[k] ] = v[k];
          return true; },
        [&]( size_t k, double v ){ C[k] = v; }, err );
    }

  //! @brief Solve the consistent-initialisation system.  A thin forward to the SHARED solve in
  //! BASE_DE -- the system is the same for an ODE and a DAE, so it is built and solved there; this
  //! only supplies the knobs from INITIAL.KIN and the current parameter values.
  BASE_KINSOL::Report solve_ic
    ( std::vector<double>& y, std::vector<double>& yp )
    { std::vector<double> par( _np, 0. );
      for( size_t j = 0; j < _np && 1 + 2*_nx + j < _dVAR.size(); ++j ) par[j] = _dVAR[ 1 + 2*_nx + j ];
      return BASE_DE::solve_ic( y, yp, _ic_knobs(), par ); }

  //! @brief DAESLV implements transitions: a jump is a ROW of the stop system, replacing the continuity
  //! of the state it determines.  Not lifted -- the stop IS where it is applied, and BASE_DE puts a stage
  //! boundary at every transition time, so a tau need not be an element boundary (12 Nov 2026, as ODESLV;
  //! until then DAESLV took OCFESLV's rule).  The transitions' form is still validated, unlifted.
  bool _transitions_supported
    ()
    const
    override
    { return true; }

  bool _validate_transition_tau_unlifted
    ()
    const
    override
    { return true; }

  //! @brief A stop is a consistent initialisation, solved (restart_ic): the state after it -- the jumps applied, the
  //! algebraic states re-solved on the new rows -- is that system's solution, and the outputs read on its PLUS side
  //! are evaluated there (BASE_DE::_mFCTp).
  bool _stop_is_solved
    ()
    const
    override
    { return true; }

  bool _transition_derivatives_supported
    ()
    const
    override
    { return true; }

  //! @brief Whether the IC systems are solved by their block lower-triangular form; see BASE_DE's hook.
  bool _ic_block_triangular
    ()
    const
    override
    { return options.INITIAL.DECOMPOSITION == BASE_IDAS::Options::t_Initial::BLOCK_TRIANGULAR; }

  //! @brief A working state in a message: under the method of lines, the field and the node the unknown is
  //! ("u(x = 0.25)"), or the unknown itself where it is no field's (a multiplier).  A node two elements share holds
  //! one unknown of each: the working name tells them apart ("u(x = 0.5; xc_12)").
  std::string _ic_state_name
    ( size_t const i )
    const
    override
    {
      std::string const nm = BASE_DE::_ic_state_name( i );
      if( !_mol ) return nm;
      for( size_t c = 0; c < _molXc.size(); ++c ){
        if( _molXc[c].name() != nm ) continue;
        FFVar fld;  double ref = 0.;
        if( !_mol->column_field( c, fld, ref ) ) return nm;
        auto const& cols = _mol->field_columns( fld );  auto const& nodes = _mol->field_nodes( fld );
        std::ostringstream os;  os << fld.name();
        for( size_t j = 0; j < cols.size() && j < nodes.size(); ++j ){
          if( cols[j] != c ) continue;
          // the node as it is written; another node of the field written the same is the other side of an element boundary
          auto at = [&]( size_t const k ){ std::ostringstream on;
            for( size_t d = 0; d < nodes[k].size(); ++d ) on << ( d? ", ": "" ) << nodes[k][d].first.name() << " = " << nodes[k][d].second;
            return on.str(); };
          std::string const here = at( j );  bool shared = false;
          for( size_t k = 0; k < cols.size() && k < nodes.size() && !shared; ++k ) shared = k != j && at( k ) == here;
          os << "(" << here;  if( shared ) os << "; " << nm;  os << ")";
          break; }
        return os.str();
      }
      return nm;
    }

  //! @brief Whether a solution outside its bounds is a failure; see BASE_DE's hook.
  bool _ic_check_bounds
    ()
    const
    override
    { return options.INITIAL.CHECK_BOUNDS; }

  //! @brief The IC knobs, from this solver's INITIAL group.
  BASE_KINSOL::Knobs _ic_knobs
    ()
    const
    override
    { // the INTEGRATOR's tolerances in the knobs: the consistent point, at t0 and at every stop, is polished to
      // IDAS's own error-weighted criterion (BASE_KINSOL::Knobs::RTOL / ATOL), as IDACalcIC's was
      BASE_KINSOL::Knobs k = options.INITIAL.KIN;
      if( k.RTOL <= 0. && k.ATOL <= 0. ){ k.RTOL = options.SOLVE.RTOL;  k.ATOL = options.SOLVE.ATOL; }
      // ... and the integrator's LINEAR ALGEBRA: a sparse integration gets a sparse (KLU) consistent initialisation.
      // (DAESLV_mol's leg 1 drives a 12 000-unknown space-time system through DAESLV: its IC solve factorised that
      // DENSE, 230 s per solve, the whole of the driver's time -- measured 6 Nov 2026.)
      if( options.SOLVE.LINSOL == BASE_IDAS::Options::SPARSE ) k.SPARSE = true;
      return k; }


  //! @brief Nonzeros of the Jacobian IDAS factorizes -- the UNION of the dF/dy and dF/dy' patterns.
  size_t nnz_jac
    ()
    const
    { return _nnzjac; }

  //! @brief Retreive state values at stage times -- one entry for the initial point and one per stage, as
  //! ODESLV_CVODES's _xk is filled, so val_state().back() is the state at the end of the horizon.
  //! @brief The output functions, in add_output() order via function_block().  A term is accumulated at
  //! each stage time it belongs to, so a distributed output contributes once per stage.
  std::vector<double> const& val_function
    ()
    const
    { return _dF; }

  //! @brief Write the recorded STATE trajectory: one row per stage time, [ state, quadrature ].
  //! One writer per results_* container, named for it -- record_solve/record_fsens/record_asens.
  void record_solve
    ( std::ofstream& ores, unsigned const iprec=5 )
    const
    { _record( ores, results_solve, iprec ); }

  //! @brief Write the recorded SENSITIVITY trajectories, one stream per parameter.
  void record_fsens
    ( std::ofstream* osen, unsigned const iprec=5 )
    const
    { if( !osen ) return;
      for( size_t j = 0; j < results_fsens.size(); ++j ) _record( osen[j], results_fsens[j], iprec ); }

  //! @brief Write the recorded ADJOINT trajectories, one stream per output, in DESCENDING time.
  void record_asens
    ( std::ofstream* oadj, unsigned const iprec=5 )
    const
    { if( !oadj ) return;
      for( size_t r = 0; r < results_asens.size(); ++r ){
        // the container holds the order the BACKWARD sweep produced -- descending.  The FILE reads in
        // increasing time, like every other recorded trajectory, so the writer reverses rather than the
        // sweep storing against its own grain.
        std::vector<Results> asc( results_asens[r].rbegin(), results_asens[r].rend() );
        _record( oadj[r], asc, iprec );
      } }


  // ------------------------------------------------------------------------------------------
  // fdiff: the solver as a DIRECTIONAL DERIVATIVE of itself.  Mirrored from ODESLV_CVODES on
  // 2026-10-22, returning DAESLV_IDAS* as agreed.  The work is FFModel::fdiff's -- these forms
  // map the caller's parameters back to the INPUTS they belong to, seed one direction per
  // parameter, and carry constants through with their own seeds.  This is what FFDAESLV needs.
  // ------------------------------------------------------------------------------------------
  //! @brief The solver as a DIRECTIONAL DERIVATIVE of itself.  The six forms live in BASE_DE
  //! (_fdiff); these supply the factory, which is all that differed between the two solvers.
  DAESLV_IDAS* fdiff( std::vector<FFVar> const& vU, size_t const nDir,
      std::vector<std::vector<FFVar>>& vDU, std::vector<std::vector<FFVar>>& vS, std::string& err ) const
    { return _fdiff<DAESLV_IDAS>( [this]{ auto* s = new DAESLV_IDAS( _usr._dagUsr ); s->options = options; return s; }, vU, nDir, vDU, vS, err ); }
  DAESLV_IDAS* fdiff( size_t const nPar, FFVar const* pPar, std::string& err ) const
    { return _fdiff<DAESLV_IDAS>( [this]{ auto* s = new DAESLV_IDAS( _usr._dagUsr ); s->options = options; return s; }, nPar, pPar, err ); }
  DAESLV_IDAS* fdiff( size_t const nPar, FFVar const* pPar ) const
    { return _fdiff<DAESLV_IDAS>( [this]{ auto* s = new DAESLV_IDAS( _usr._dagUsr ); s->options = options; return s; }, nPar, pPar ); }
  DAESLV_IDAS* fdiff( std::vector<FFVar> const& vPar ) const
    { return _fdiff<DAESLV_IDAS>( [this]{ auto* s = new DAESLV_IDAS( _usr._dagUsr ); s->options = options; return s; }, vPar ); }
  DAESLV_IDAS* fdiff( std::vector<FFVar> const& vU, std::string& err ) const
    { return _fdiff<DAESLV_IDAS>( [this]{ auto* s = new DAESLV_IDAS( _usr._dagUsr ); s->options = options; return s; }, vU, err ); }
  DAESLV_IDAS* fdiff( std::vector<std::vector<FFVar>>& vDU, std::vector<std::vector<FFVar>>& vS,
                std::string& err ) const
    { return _fdiff<DAESLV_IDAS>( [this]{ auto* s = new DAESLV_IDAS( _usr._dagUsr ); s->options = options; return s; }, vDU, vS, err ); }

  //! @brief Adjoint values at every stage time, [stage][output][lambda], as ODESLV exposes them.
  std::vector< std::vector< std::vector<double> > > const& val_state_adjoint
    ()
    const
    { return _lk; }

  //! @brief Quadrature sensitivities at every stage time, [ time ][ direction ][ quadrature ], as
  //! ODESLV_CVODES exposes them.  Filled by solve_fsens where the state sensitivities are.
  std::vector< std::vector< std::vector<double> > > const& val_quadrature_sensitivity
    ()
    const
    { return _qpk; }

  //! @brief Gradient of the outputs, [ direction ][ function ], after solve_fsens() or solve_asens(): row r is the
  //! parameter sensitivity_index()[r] -- the registered controls' DOFs in the control vector's order, n_control_dof()
  //! rows; every parameter where no control is registered.
  std::vector< std::vector<double> > const& val_function_gradient
    ()
    const
    { return _fp; }

  //! @brief The per-stage trace printed under SOLVE.VERBOSE, in ODESLV_BASE::_print_interm's format.
  //! DAESLV carried the FLAG -- added for symmetry on 2026-10-23 -- and nothing that read it, so the
  //! option was true on both solvers while only ODESLV printed anything.  Written here rather than
  //! hoisted: ODESLV_BASE::_print_interm is an overload set of three function TEMPLATES with separate
  //! out-of-class definitions, and moving it belongs in its own commit.
  static void _print_stage
    ( double const t, size_t const n, double const* v, std::string const& var,
      std::ostream& os = std::cout )
    { if( !v ) return;
      os << " @t = " << std::scientific << std::setprecision(6) << std::left << t << " :" << std::endl;
      for( size_t i = 0; i < n; ++i )
        os << " " << var << "[" << i << "] = " << v[i] << std::endl; }

  //! @brief Forward sensitivities with the inputs given BY NAME, as ODESLV_CVODES has it.
  STATUS solve_fsens
    ( std::vector<FFModel::InputVal> const& vIn, std::ostream& os=std::cout )
    { std::vector<double> P, C;  std::string err;
      if( !_assemble_by_name( vIn, P, C, err ) )
        throw std::invalid_argument( "DAESLV::solve_fsens ** " + err );
      return solve_fsens( P, C, os ); }

  //! @brief ... and the adjoint likewise.
  STATUS solve_asens
    ( std::vector<FFModel::InputVal> const& vIn, std::ostream& os=std::cout )
    { std::vector<double> P, C;  std::string err;
      if( !_assemble_by_name( vIn, P, C, err ) )
        throw std::invalid_argument( "DAESLV::solve_asens ** " + err );
      return solve_asens( P, C, os ); }

  //! @brief The gradient rows of control @p var: [dof][function], its DOFs in input_dofs() order, from the last
  //! solve_fsens() or solve_asens().  Throws if @p var is not a registered control (it then has no
  //! sensitivity direction) or no sensitivity solve has been run.
  std::vector< std::vector< double > > val_function_gradient
    ( FFVar const& var )
    const
    {
      auto const b = control_block( var );
      auto const& G = val_function_gradient();
      if( !b.ndof )
        throw std::invalid_argument( "DAESLV::val_function_gradient ** " + var.name() + " is not a registered control\n" );
      if( G.size() < b.offset + b.ndof )
        throw std::invalid_argument( "DAESLV::val_function_gradient ** no sensitivity solve over the current controls\n" );
      return std::vector< std::vector< double > >( G.begin()+b.offset, G.begin()+b.offset+b.ndof );
    }

  //! @brief The gradient rows of control @p var on ONE element: [node][function], the n_node DOFs of element
  //! @p ndx_el (keyed by the evolution domain, as pos_input takes it).  A time-invariant control ignores @p ndx_el.
  std::vector< std::vector< double > > val_function_gradient
    ( FFVar const& var, std::map<FFVar,size_t,lt_FFVar> const& ndx_el )
    const
    {
      auto const all = val_function_gradient( var );
      size_t const nn = size_input( var );
      if( all.size() == 1 ) return all;                                   // time-invariant
      size_t e = 0;
      if( !_mT.empty() ){ auto const it = ndx_el.find( _mT[0] ); if( it != ndx_el.cend() ) e = it->second; }
      if( (e+1)*nn > all.size() )
        throw std::invalid_argument( "DAESLV::val_function_gradient ** element out of range for " + var.name() + "\n" );
      return std::vector< std::vector< double > >( all.begin()+e*nn, all.begin()+(e+1)*nn );
    }

  //! @brief Forward sensitivities at every stage time: [time][direction][state].  Empty unless the last
  //! call was solve_fsens().
  std::vector< std::vector< std::vector<double> > > const& val_state_sensitivity
    ()
    const
    { return _sk; }

  //! @brief Setup as an INDEPENDENT COPY of @p IVP: the same description, this solver's options, then
  //! a full setup().  The user DAG @p IVP was declared on must outlive this solver.  As ODESLV's.
  bool setup
    ( DAESLV_IDAS const& IVP )
    { std::lock_guard<std::recursive_mutex> dag_lock_( dag_mutex() );  _copy_description( IVP );
      options = IVP.options;
      if( !setup() ) return false;
      _uid_from( IVP );            // the same content: the stamps of the original (BASE_DE::uid)
      return true; }

  //! @brief Pointer forms of the sensitivity solves, which the FF operations call.  They forward to
  //! the vector forms; the sizes are np() and the number of constants.
  STATUS solve_fsens
    ( double const* p, double const* c = nullptr, std::ostream& os = std::cout )
    { return solve_fsens( std::vector<double>( p, p + np() ),
                          c? std::vector<double>( c, c + var_constant().size() ): std::vector<double>(), os ); }
  STATUS solve_asens
    ( double const* p, double const* c = nullptr, std::ostream& os = std::cout )
    { return solve_asens( std::vector<double>( p, p + np() ),
                          c? std::vector<double>( c, c + var_constant().size() ): std::vector<double>(), os ); }

  //! @brief Integrate WITH forward sensitivities w.r.t. every parameter.  The sensitivity initial data
  //! comes from ic_sens() -- the same system the state's did -- so the two cannot disagree.
  STATUS solve_fsens
    ( std::vector<double> const& p, std::vector<double> const& c = std::vector<double>(),
      std::ostream& os = std::cout )
    { _fsa = true;  STATUS const st = solve( p, c, os );  _fsa = false;  return st; }

  //! @brief Integrate and obtain the gradient of INTEGRAL output @p ifct by ADJOINT sensitivity.
  //! The result lands in val_function_gradient(), where solve_fsens() puts the forward one, so the
  //! two are directly comparable.
  //! @brief The adjoint of ONE output.  solve_asens() repeats it over every output; call it directly
  //! when only one gradient is wanted and nf is large.
  STATUS _solve_asens_one
    ( std::vector<double> const& p, size_t const ifct,
      std::vector<double> const& c = std::vector<double>(), std::ostream& os = std::cout )
    { return _solve_asens_set( p, std::vector<size_t>{ ifct }, c, os ); }

  //! @brief The adjoint of the outputs in @p fcts, every backward problem registered up front and
  //! advanced TOGETHER by one IDASolveB per target, over a single forward solve.  This is the engine;
  //! solve_asens() passes every output, _solve_asens_one() passes one.
  STATUS _solve_asens_set
    ( std::vector<double> const& p, std::vector<size_t> const& fcts,
      std::vector<double> const& c = std::vector<double>(), std::ostream& os = std::cout )
    { _asa = true;
      _asaP.assign( fcts.size(), AdjProblem() );
      _asaIdx.resize( fcts.size() );
      for( size_t b = 0; b < fcts.size(); ++b ){ _asaP[b].ifct = fcts[b];  _asaIdx[b] = b; }
      _asaCur = 0;
      STATUS const st = solve( p, c, os );
      _asa = false;  _asaCur = 0;  return st; }

  //! @brief The adjoint of EVERY output, in one call -- ODESLV_CVODES's signature and behaviour:
  //! nf backward problems registered up front and advanced together, one forward solve, one set of
  //! checkpoints.  The gradient of every output lands in val_function_gradient().
  STATUS solve_asens
    ( std::vector<double> const& p, std::vector<double> const& c = std::vector<double>(),
      std::ostream& os = std::cout )
    { std::vector<size_t> all( _nf? _nf: 1 );
      for( size_t r = 0; r < all.size(); ++r ) all[r] = r;
      return _solve_asens_set( p, all, c, os ); }

  //! @brief Quadratures at every stage time, one row per time, _nq wide.  Each row is that STAGE's
  //! increment, not a running total: a quadrature restarts at zero on every stage, and summing them is
  //! val_function()'s job.  Row 0 is zero.
  std::vector< std::vector<double> > const& val_quadrature
    ()
    const
    { return _qk; }

  std::vector< std::vector<double> > const& val_state
    ()
    const
    { return _xk; }

  //! @brief The stage times, as setup() made them from the model: the initial time, then the end of each stage -- the
  //! ends of the elements of the evolution direction, and any stop between them (an output or a transition at a
  //! time off the elements).  One per row of val_state() after a solve that reached the end; a solve that stopped
  //! early has fewer rows than there are stage times.  (The records between stage times, OUTPUT.RESRECORD, are in
  //! results_solve, with their times.)
  std::vector<double> const& val_time
    ()
    const
    { return _dT; }

  //! @brief The value of @p state at the point @p pt in the last solve (30 Nov 2026) -- the name and the arguments of
  //! OCFESLV::eval_solution.  @p pt is keyed by the model's directions: the evolution one, at a time the solve kept --
  //! a stage time (val_time()) or a record (OUTPUT.RESRECORD; results_solve) --, and, for a state distributed in
  //! space (the method of lines), its spatial ones: the state is interpolated on its element, as the collocation defines it there.
  //! Along a direction that has a MAP (set_moving_mesh(), set_coordinate_map()) the coordinate is the PHYSICAL one, as
  //! on a fixed mesh: the reference coordinate is found by inverting the map at that time; @p reference_frame = true
  //! reads the coordinate as the reference one instead -- the declared one, where the nodes stay (eval_coordinate_map()
  //! says where such a point is).  @p side: per direction, FFDom::MINUS (the default) or FFDom::PLUS -- along the
  //! evolution direction the state before or after a stop (a transition, a restart), in space the element at an
  //! element boundary.  A lumped state (an element boundary of a moving mesh: FFModel::moving_mesh()) takes the time
  //! alone.  Throws std::invalid_argument, by name: a time the solve did not keep (the solution between two of them
  //! is the integrator's, not stored: record it), a variable that is not a state, a point outside the direction.
  double eval_solution
    ( FFVar const& state, t_Coord const& pt, t_Side const* side = nullptr, bool reference_frame = false )
    const
    {
      double t = 0.;  t_Coord sp;
      std::vector<double> const& x = _solution_at( pt, side, t, sp, "DAESLV::eval_solution" );
      if( _mol ) return _mol->eval_state( state, sp, t, x.data(), side, reference_frame );
      // a pointwise model: the state's entry
      for( size_t i = 0; i < _mX.size() && i < x.size(); ++i ) if( _mX[i].id().second == state.id().second ) return x[i];
      for( size_t i = 0; i < _mX.size() && i < x.size(); ++i ) if( _mX[i].name() == state.name() ) return x[i];
      throw std::invalid_argument( "DAESLV::eval_solution ** " + state.name() + " is not a state of the model\n" );
    }

  //! @brief Where the reference point @p pt of the moving direction @p x is, at the time pt holds: its image by the
  //! map of @p x (set_moving_mesh(), set_coordinate_map()) in the last solve -- the position of a node declared at
  //! pt[x].  pt[x] itself where @p x has no map.
  double eval_coordinate_map
    ( FFVar const& x, t_Coord const& pt, t_Side const* side = nullptr )
    const
    {
      double t = 0.;  t_Coord sp;
      std::vector<double> const& y = _solution_at( pt, side, t, sp, "DAESLV::eval_coordinate_map" );
      if( _mol ) return _mol->eval_coordinate_map( x, sp, t, y.data(), side );
      auto const it = _coord_of( sp, x );
      if( it == sp.end() ) throw std::invalid_argument( "DAESLV::eval_coordinate_map ** the point has no coordinate along " + x.name() + "\n" );
      return it->second;
    }

  //! @brief The state vector right after consistent initialisation, before any step.
  std::vector<double> const& val_state_init
    ()
    const
    { return _dX0; }

  //! @brief The derivative vector right after consistent initialisation.
  std::vector<double> const& val_deriv_init
    ()
    const
    { return _dXP0; }

protected:

  size_t _nres;                              //!< rows of the residual (== _nx)
  size_t _ncoef;                             //!< mass-matrix entries actually present
  size_t _offJy, _offJyp;                    //!< where the dF/dy and dF/dy' entries start in _dEVAL
  size_t _offJypdot = 0;  bool _hasJypdot = false;   //!< the time derivative of dF/dy' beside it (state-dependent mass)
  //! SOLVER-LOCAL dag, as ODESLV_BASE::_SETUP builds one: the model's description is INSERTED here and
  //! everything downstream -- residual, Jacobian blocks, evaluation -- happens in this graph.  Note the
  //! model's dag is never mutated: the mass coefficients and remainders are inserted FIRST and the
  //! derivative variables created HERE, so dy/dt exists only in the solver's own graph.
  FFGraph* _dag = nullptr;
  std::vector<FFVar> _pT, _pX, _pP, _pC, _pYP;    //!< the inserted variables, and dy/dt, all local
  struct StagePlan {
    std::vector<FFVar> Q;                    //!< this stage's _nq quadrature integrands, in _dag
    size_t             nFp = 0, offFp = 0;   //!< dF/dp: SFAD entries, and where they start in eval
    std::vector<int>   rFp, cFp;             //!< their (row, parameter) indices
    //!< dg/dy, dg/dy' and dg/dp for the quadrature integrands g, so a quadrature can be differentiated
    //!< by the same contraction the residual uses:  dq_j/dt = dg/dy . s_j + dg/dy' . s'_j + dg/dp_j
    size_t             nQy = 0, nQyp = 0, nQp = 0, offQy = 0, offQyp = 0, offQp = 0;
    std::vector<int>   rQy, cQy, rQyp, cQyp, rQp, cQp;
    std::vector<int>   rJy, cJy, rJyp, cJyp; //!< (row, state) of each dF/dy and dF/dy' entry.  ixJy/ixJyp
                                             //!< give where they land in the CSC value array, which the
                                             //!< Jacobian needs; the SENSITIVITY residual needs the
                                             //!< indices themselves, to contract against s and s'.
    std::vector<FFVar> F;                    //!< the residual rows of this stage
    std::vector<FFVar> eval;                 //!< [ F, dF/dy entries, dF/dy' entries ]
    std::vector<int>   ixJy, ixJyp;          //!< where each entry lands in the CSC value array
    std::vector<sunindextype> colptr, rowidx;
    size_t nJy = 0, nJyp = 0, nnz = 0, offJy = 0, offJyp = 0;
    size_t offJypdot = 0;                      //!< d(dF/dy')/dt, one entry per Jyp entry, same (row, state); 0 size when Jyp is constant
    bool   hasJypdot = false;
  };
  //! The consistent-IC system, assembled at setup from pieces that already exist: the stage-0 residual
  //! rows (the INTERIOR rows, which relate dx/dt to x) TOGETHER WITH the INITIAL rows, in the unknowns
  //! x and the DIFFERENTIAL dx/dt -- an algebraic state's derivative appears in no row.  Square when the
  //! INITIAL rows number the differential states, which is what initial_data() already audits.
  std::vector<StagePlan> _plan;              //!< one per stage (one entry when the rows do not change)
  //! @brief The subgraphs of each stage's rows, kept with its plan: those of the stage in use are in _opRES, _opEVAL
  //! and _opQUAD, the others parked here and swapped with them when their stage comes (_build_rows) -- as ODESLV
  //! keeps the sets of its stages (ODESLV_BASE::t_StaPlan).  They were built again at every stage of every solve
  //! where the rows change from stage to stage: transitions, outputs lifted into hidden states (11 Dec 2026).
  struct StageOps { FFSubgraph res, eval, quad; };
  std::vector<StageOps> _planOps;
  size_t _rowsOf = (size_t)-1;               //!< the stage whose subgraphs are in use
  std::vector<FFVar> _vYP;                   //!< unused; kept so older call sites still compile
  size_t _nJy = 0, _nJyp = 0;                //!< entry counts of the two blocks, for the active stage
  std::vector<int> _ixJy, _ixJyp;            //!< where each block entry lands in the CSC value array
  std::vector<sunindextype> _colptr, _rowidx;//!< the union pattern, CSC
  std::vector<sunindextype> _colptrB, _rowidxB;//!< its TRANSPOSE, the backward Jacobian's pattern (phase 8)
  size_t _asaNB = 1;                           //!< the adjoined outputs STACKED into one backward problem (6 Nov 2026)
  std::vector<size_t>       _transpB;          //!< forward pattern slot k -> its slot in the transpose
  size_t _nnzjac = 0;                        //!< nonzeros of dF/dy + c_j dF/dy' for the CURRENT stage
  size_t _nnzjacmax = 0;                     //!< the worst stage's count, which the matrix is sized on
  SUNMatrix _sun_mat = nullptr;              //!< kept so a restart can reinitialize KLU on it
  SUNLinearSolver _sun_ls = nullptr;
  std::vector<FFVar>  _vInpLvl;              //!< the per-stage input LEVEL variables, in declaration order
  std::vector< std::pair<size_t,size_t> > _coefAt;  //!< (row, state) of each coefficient, in eval order
  //! @brief The function-evaluation context.  Its OWN variable list rather than _vVAR's, because a
  //! function term may reference a QUADRATURE (an INTEGRAL capture is carried as one) and the residual
  //! path has no quadrature variables in scope -- and because _vVAR is the hot path of every residual
  //! and Jacobian call, which this is not.
  std::vector<FFVar>  _pQv;                  //!< quadrature variables (_mQ), in _dag
  std::vector<FFVar>  _vFVAR;                //!< [ t, states, quadratures, parameters, constants ]
  std::vector<double> _dFVAR;                //!< their values
  std::vector< std::vector<FFVar> > _vFCT;   //!< function terms, one entry per stage time
  std::vector<double> _dF;                   //!< the accumulated function values, val_function() order
  std::vector< std::vector<FFVar> > _vFJac;  //!< df/d(x,q,p) per stage time, and its index pairs
  std::vector< std::vector<int> >   _rFJ, _cFJ;
  //! @brief The same for the terms read at tau_k^+ (BASE_DE::_mFCTp), evaluated after the stop at the start of stage
  //! k; an entry is empty where no output reads that side of that stage time.
  std::vector< std::vector<FFVar> > _vFCTp, _vFJacP;
  std::vector< std::vector<int> >   _rFJp, _cFJp;
  //! @brief What evaluates the terms of one stage time on one side, kept: the subgraphs of the terms and of their
  //! Jacobian, and the values of that Jacobian at the point it was asked at last (the whole of _dFVAR).  The Jacobians
  //! are derived at setup; they were EVALUATED by the plain FFGraph::eval -- a subgraph and an index of every variable
  //! at each call -- and, in the adjoint, once per backward problem at the same point: with 402 parameters and 60
  //! stage times, 130 k heap blocks a solve (11 Dec 2026).  As ODESLV's stage ends (ODESLV_BASE::t_FctPlan).
  struct t_FctEval { FFSubgraph opF, opJ;  std::vector<double> jac, at; };
  std::vector<t_FctEval> _fctEv[2];          //!< [ side: tau^-, tau^+ ][ stage time ]
  std::unordered_map<FFVar::pt_idVar, std::pair<size_t,size_t>, hash_FFVarId> _ndxFVAR;   //!< the index of _vFVAR
  std::vector<double> _dWRKfct;
  std::vector<double> _dFGrad;               //!< the accumulated gradient, row-major: _nf x _nsen (the directions) after a forward sensitivity solve, _nf x _np after an adjoint one (internal)
  std::vector< std::vector<double> > _fp;    //!< the same as [ parameter ][ function ], the shape
                                             //!< ODESLV exposes and the FF operations index

  size_t              _nFp = 0, _offFp = 0;  //!< this stage's dF/dp block within _vEVAL
  std::vector<int>    _rFp, _cFp, _rJy, _cJy, _rJyp, _cJyp;
  //! @brief The sensitivity direction of each parameter, -1 where it is none: the inverse of sensitivity_index(), set
  //! by the forward sensitivity solve.  The forward sensitivities run over the DIRECTIONS (_nsen), not the parameters.
  std::vector<int>    _dirOfPar;
  int _dir_of( int const par ) const { return par >= 0 && (size_t)par < _dirOfPar.size()? _dirOfPar[par]: -1; }
  size_t              _nQy = 0, _nQyp = 0, _nQp = 0, _offQy = 0, _offQyp = 0, _offQp = 0;
  std::vector<int>    _rQy, _cQy, _rQyp, _cQyp, _rQp, _cQp;

  std::vector<FFVar>  _vQUAD;                //!< this stage's quadrature integrands, in _dag
  std::vector<double> _dQUAD;                //!< their values
  bool                _fsa = false;          //!< this solve carries forward sensitivities
  bool                _asa = false;          //!< ... or runs the adjoint instead
  //! @brief One BACKWARD PROBLEM: the adjoint of one output.  Held per output so that every problem
  //! can be registered up front and advanced TOGETHER by a single IDASolveB, as ODESLV_CVODES does
  //! with CVodeB -- rather than re-running the whole solve once per output (2026-10-23).  A callback
  //! reaches its own entry through IDASetUserDataB; see _asaIdx.
  struct AdjProblem
  {
    size_t              ifct  = (size_t)-1;  //!< which OUTPUT this problem is the adjoint of
    size_t              iq    = (size_t)-1;  //!< the quadrature it reads, if it is an integral output
    size_t              wqcol = 0;           //!< the stage time the quadrature coefficient sits at
    bool                hasx  = false;       //!< the output has a TERMINAL part, so lambda(T) is seeded
    double              wq    = 1.;          //!< df/dq: the weight the running term enters with
    std::vector<double> hx;                  //!< (df/dx)(T) -- the terminal seed
    int                 indexB = -1;         //!< IDAS's handle for this backward problem
  };
  // memo for _eval_rows: see its body
  bool                _evalMemoValid = false, _evalMemoFull = false;
  FFSubgraph          _opRES;             //!< the residual rows alone, for _eval_residual
  std::vector<FFVar>  _pivD;               //!< the dummy-pivot matrix on the private DAG (empty: no dummies)
  //! @brief Determinant of the dummy-pivot matrix at (t, y): the reduced system is index 1 only while it is
  //! nonzero.  Evaluated at stage boundaries under DISPLAY_LEVEL >= 2 and on an IDASolve failure, so a
  //! degenerate STATIC pivot is reported by name rather than as an mxstep failure at some t.
  double _dummy_pivot_det( double const t, double const* y )
  {
    size_t const n = dummy_derivatives().size();
    if( _pivD.size() != n*n || !n ) return 0.;
    _dVAR[0] = t;
    for( size_t i = 0; i < _nx; ++i ) _dVAR[1+i] = y[i];
    std::vector<double> D( n*n, 0. );
    _dag->eval( n*n, _pivD.data(), D.data(), _vVAR.size(), _vVAR.data(), _dVAR.data() );
    double det = 1.;                                         // Gaussian elimination with partial pivoting
    for( size_t r = 0; r < n; ++r ){
      size_t p = r;  for( size_t rr = r+1; rr < n; ++rr ) if( std::fabs( D[rr*n+r] ) > std::fabs( D[p*n+r] ) ) p = rr;
      if( p != r ){ for( size_t k = 0; k < n; ++k ) std::swap( D[r*n+k], D[p*n+k] ); det = -det; }
      if( D[r*n+r] == 0. ) return 0.;
      det *= D[r*n+r];
      for( size_t rr = r+1; rr < n; ++rr ){ double const f = D[rr*n+r] / D[r*n+r]; for( size_t k = r; k < n; ++k ) D[rr*n+k] -= f * D[r*n+k]; }
    }
    return det;
  }
  std::vector<double> _dWRKres;
  //! @brief The variable binding of the evaluation calls, cached: FFGraph::eval's plain overload builds a
  //! hash map of every variable on EVERY call; the overload taking this map builds it once (MC++ 5.1) and
  //! looks variables up in it.  One per (subgraph, variable list) pair; cleared when _vVAR is rebound.
  std::unordered_map<FFVar::pt_idVar, std::pair<size_t,size_t>, hash_FFVarId> _ndxRES, _ndxEVAL;
  FFSubgraph          _opEVAL;             //!< the rows and every Jacobian entry, for _eval_rows
  FFSubgraph          _opQUAD;             //!< the quadrature integrands of the stage, for IDQUAD__
  std::unordered_map<FFVar::pt_idVar, std::pair<size_t,size_t>, hash_FFVarId> _ndxQUAD;
  std::vector<double> _dWRKquad;
  double              _evalMemoT = 0.;
  size_t              _evalMemoStage = 0, _evalStageTag = 0;
  std::vector<double> _evalMemoY, _evalMemoYp;
  std::vector<AdjProblem> _asaP;              //!< one per output while the adjoint runs
  std::vector<size_t>     _asaIdx;            //!< stable addresses for IDASetUserDataB
  size_t                  _asaCur = 0;        //!< the problem the scalar accessors below refer to

  // Step (a) of the refactor: the six per-output members are now fields of AdjProblem, reached through
  // these names so that nothing else moves in this commit.  _asaCur is 0 throughout while _asaP holds
  // one problem; steps (b)-(d) replace these with per-problem lookups at the call sites.
  size_t&              _asaF_()     { return _asaP[_asaCur].ifct; }
  size_t&              _asaQ_()     { return _asaP[_asaCur].iq; }
  size_t&              _asaWqCol_() { return _asaP[_asaCur].wqcol; }
  bool&                _asaHasX_()  { return _asaP[_asaCur].hasx; }
  double&              _asaWq_()    { return _asaP[_asaCur].wq; }
  std::vector<double>& _asaHx_()    { return _asaP[_asaCur].hx; }

  std::vector< std::vector< std::vector<double> > > _sk;   //!< sensitivities at every stage time

  std::vector< std::vector< std::vector<double> > > _qpk;  //!< quadrature sensitivities per stage time
  std::vector< std::vector< std::vector<double> > > _lk;   //!< [stage][output][lambda], as ODESLV's
  std::vector< std::vector<double> > _xpk;   //!< state derivatives at every stage time (LEFT limit)
  std::vector< std::vector<double> > _xplus, _xpplus;   //!< the stop solutions (x+, dx+) at each stage start

  //! @brief The state vector the last solve kept at the time @p pt holds along the evolution direction (eval_solution):
  //! at a stage time the row of val_state() -- the state after the stop where @p side asks FFDom::PLUS along the
  //! evolution direction and the stage starting there was restarted --, else the record at that time.  @p t the time,
  //! @p sp the other coordinates of @p pt.  Throws std::invalid_argument naming @p who.
  std::vector<double> const& _solution_at
    ( t_Coord const& pt, t_Side const* side, double& t, t_Coord& sp, char const* who )
    const
    {
      auto fail = [&]( std::string const& why ) -> std::vector<double> const& { throw std::invalid_argument( std::string( who ) + " ** " + why + "\n" ); };
      if( !_evolution_dom_set ) return fail( "the model has no evolution direction" );
      auto const itt = _coord_of( pt, _evolution_dom_var );
      if( itt == pt.end() ) return fail( "the point has no time: a coordinate along " + _evolution_dom_var.name() + " is to be given" );
      t = itt->second;  sp = pt;  sp.erase( itt->first );
      if( _xk.empty() ) return fail( "no solve has been made" );
      double const tol = 1e-12*( 1. + std::fabs( t ) );
      bool const plus = side && _coord_of_side( *side, _evolution_dom_var ) == (int)FFDom::PLUS;
      for( size_t k = 0; k < _dT.size(); ++k ){
        if( std::fabs( _dT[k] - t ) > tol ) continue;
        if( plus && k < _xplus.size() && !_xplus[k].empty() ) return _xplus[k];
        if( k < _xk.size() ) return _xk[k];
        return fail( "the last solve did not reach " + _evolution_dom_var.name() + " = " + std::to_string( t ) ); }
      for( auto const& r : results_solve ) if( std::fabs( r.t - t ) <= tol && r.x.size() >= _nx ) return r.x;
      // not kept: say between which
      double lo = -std::numeric_limits<double>::infinity(), up = std::numeric_limits<double>::infinity();
      auto note = [&]( double const s ){ if( s <= t && s > lo ) lo = s;  if( s >= t && s < up ) up = s; };
      for( size_t k = 0; k < _dT.size() && k < _xk.size(); ++k ) note( _dT[k] );
      for( auto const& r : results_solve ) note( r.t );
      std::ostringstream os;  os << std::setprecision( 10 ) << _evolution_dom_var.name() << " = " << t << " is not a time the solve kept";
      if( std::isfinite( lo ) && std::isfinite( up ) ) os << " (the nearest: " << lo << " and " << up << ")";
      else if( std::isfinite( lo ) ) os << " (the last: " << lo << ")";
      else if( std::isfinite( up ) ) os << " (the first: " << up << ")";
      os << ": a stage time (val_time()) or a record (OUTPUT.RESRECORD; results_solve)";
      return fail( os.str() );
    }
  std::vector< std::vector<double> > _qk;    //!< quadratures at every stage time, val_quadrature() order

 public:
  //! @brief Recorded state trajectory of the last solve, for record().  Derivatives are NOT recorded:
  //! the format matches ODESLV's exactly, [ state, quadrature ] per row.
  std::vector< Results > results_solve;
  //! @brief Recorded sensitivity trajectories, one vector per parameter, as ODESLV indexes by direction.
  std::vector< std::vector< Results > > results_fsens;
  //! @brief Recorded adjoint trajectories, one vector per OUTPUT, in DESCENDING time -- the order the
  //! backward sweep produces them, which is what ODESLV stores too.
  std::vector< std::vector< Results > > results_asens;
 protected:
  std::vector< std::vector<double> > _fk;    //!< function values, per stage, val_function() order

  std::vector<FFVar>  _vEVAL;                //!< [ every coefficient, then every remainder ]
  std::vector<FFVar>  _vVAR;                 //!< [ t, states..., parameters... ]
  std::vector<double> _dVAR;                 //!< values of _vVAR
  std::vector<double> _dEVAL;                //!< values of _vEVAL
  std::vector<double> _dWRK;                 //!< eval work array
  std::vector<FFVar>  _vIC;                  //!< initial values, as expressions
  std::vector< std::vector<double> > _xk;    //!< state at the initial point and at each stage time
  std::vector<double> _dX, _dX0, _dXP0;      //!< state now, and (state, derivative) at t0
  size_t _numIC0 = 0;                        //!< the consistent initialisations at t0, before stats exist

  //! @brief The DAE residual: F = M(t,y,p) * yp + R(t,y,p).
  int IDRES__
    ( sunrealtype tt, N_Vector yy, N_Vector yp, N_Vector rr, void* user_data )
    override;

  //! @brief The quadrature integrands of the current stage.  IDAS hands this BOTH yy and yp, where the
  //! CVODES counterpart gets only y, so an integrand may depend on the state derivative -- strictly more
  //! than ODESLV can express.  Nothing uses that yet; the point is that the mass matrix costs nothing
  //! here, because the integrand is evaluated, never solved.
  int IDQUAD__
    ( sunrealtype tt, N_Vector yy, N_Vector yp, N_Vector rrQ, void* user_data )
    override
    { if( !_nq ) return -1;
      double const* y = N_VGetArrayPointer( yy ); double const* ypv = N_VGetArrayPointer( yp );
      _dVAR[0] = tt;
      for( size_t i = 0; i < _nx; ++i ){ _dVAR[1+i] = y[i]; _dVAR[1+_nx+i] = ypv[i]; }
      // with the subgraph and the index of the variables kept, as the rows are (_eval_rows): the plain eval built
      // both at every call -- one integral output on 402 parameters: a third of a solve (11 Dec 2026)
      { std::vector<size_t> const ln{ _vVAR.size() };  std::vector<FFVar const*> const lp{ _vVAR.data() };  std::vector<double const*> const lv{ _dVAR.data() };
        _dag->eval( _opQUAD, _ndxQUAD, _dWRKquad, (unsigned)_vQUAD.size(), _vQUAD.data(), _dQUAD.data(), ln, lp, lv ); }
      double* q = N_VGetArrayPointer( rrQ );
      for( size_t i = 0; i < _nq; ++i ) q[i] = _dQUAD[i];
      return 0; }

  //! @brief v0 uses the IDAS difference-quotient Jacobian; this is never installed.
  //! @brief The analytic Jacobian  dF/dy + c_j dF/dy' .  With F = M(t,y,p) y' + R(t,y,p),
  //!     dF_k/dy_j  =  sum_i ( dM_ki/dy_j ) y'_i  +  dR_k/dy_j        and   dF_k/dy'_i = M_ki ,
  //! so every piece comes from the same symbolic rows the residual uses -- nothing is re-derived.
  int IDJAC__
    ( sunrealtype t, sunrealtype c_j, N_Vector yy, N_Vector yp, N_Vector rr, SUNMatrix Jac,
      void* user_data, N_Vector tmp1, N_Vector tmp2, N_Vector tmp3 )
    override;

  //! @brief Adjoint sensitivity is phase 6; refusing beats a silent wrong gradient.
  //! @brief The ADJOINT residual.  Read off IDAS's own idasAkzoNob_ASAi_dns example rather than
  //! derived:
  //!     resB = (dF/dy')^T . lambda'  -  (dF/dy)^T . lambda  +  (dg/dy)^T
  //! Its row 6 -- the ALGEBRAIC one -- carries no lambda' term at all, which is the general case
  //! working itself out: where dF/dy' has a zero row the derivative term drops and that row of the
  //! adjoint is algebraic in lambda, inheriting the index structure exactly as IDASetId does forward.
  //! Jyp and Jy are the SAME stage-plan blocks the state residual and the sensitivity residual use.
  int IDRESB__
    ( sunrealtype tt, N_Vector yy, N_Vector yp, N_Vector yyB, N_Vector ypB, N_Vector rrB, void* ud )
    override
    {
      // which backward problem this call belongs to.  IDAS hands back the pointer given to
      // IDASetUserDataB, as CVODES does for ODESLV's _ifct; the void* was discarded before.
      (void)ud;
      // ONE backward problem for every adjoined output (6 Nov 2026): lambda stacked by output, the forward rows and
      // Jacobian evaluated ONCE per call and contracted per block -- each output had its own IDA instance, its own
      // step sequence and so its own full evaluation at every backward residual (nB x the dominant cost).
      _eval_rows( tt, N_VGetArrayPointer( yy ), N_VGetArrayPointer( yp ) );
      for( size_t b = 0; b < _asaNB; ++b ){
      _asaCur = b;
      double const* lam = N_VGetArrayPointer( yyB ) + b * _nx;
      double const* lap = N_VGetArrayPointer( ypB ) + b * _nx;
      double* r = N_VGetArrayPointer( rrB ) + b * _nx;
      for( size_t i = 0; i < _nx; ++i ) r[i] = 0.;
      for( size_t e = 0; e < _nJyp; ++e ) r[ _cJyp[e] ] += _dEVAL[ _offJyp + e ] * lap[ _rJyp[e] ];
      for( size_t e = 0; e < _nJy;  ++e ) r[ _cJy[e]  ] -= _dEVAL[ _offJy  + e ] * lam[ _rJy[e]  ];
      if( _hasJypdot )                                     // + (dF_y'/dt)^T lambda: see _build_plans
        for( size_t e = 0; e < _nJyp; ++e ) r[ _cJyp[e] ] += _dEVAL[ _offJypdot + e ] * lam[ _rJyp[e] ];
      // (dg/dy)^T for the objective's integrand: the quadrature this backward problem is the adjoint of
      if( _asaQ_() < _nq )
        for( size_t e = 0; e < _nQy; ++e )
          if( (size_t)_rQy[e] == _asaQ_() ) r[ _cQy[e] ] += _asaWq_() * _dEVAL[ _offQy + e ];
      }
      return 0;
    }

  //! @brief Consistent initialisation of the ADJOINT at a point, by its own extended system
  //!
  //!      [ Jyp^T    0   ] [ lambda  ]   [   v    ]
  //!      [ -Jy^T   Jyp^T ] [ lambda' ] = [ -g_y^T ]
  //!
  //! given the costate @p v = dJ/dx there and the integrand gradient @p gy, after _eval_rows() at that
  //! point.  Linear in both unknowns, solved by structure in three square dense solves; see the body.
  //! Used at the TERMINAL time, at an interior IMPULSE (v = Jyp^T lambda + h_x) and after a JUMP
  //! (v = v^- from ic_adjoint), which were three copies of a dense Jyp^T inversion that is singular on
  //! any model with an algebraic row (2026-10-23).
  bool _adjoint_seed
    ( SUNContext ctx, double const tt, std::vector<double> const& v_in, std::vector<double> const& gy,
      double* lamv, double* lampv, std::string& why, std::vector<double>* dGdp_direct = nullptr )
    {
    std::vector<double> v = v_in;
    // The terminal seed ( lambda(T), lambda'(T) ) of the adjoint, from its own rows at T, which are
    // LINEAR in both -- the extended system
    //      [ Jyp^T    0   ] [ lambda  ]   [  h_x   ]
    //      [ -Jy^T   Jyp^T ] [ lambda' ] = [ -g_y^T ]
    // in the same (value, derivative) shape the forward side initialises in.  Index reduction has
    // left the forward system index 1, so its adjoint is index 1 and these rows are complete.
    //
    // Solved by STRUCTURE, generally (2026-10-25).  The first cut took the "differential block" of Jyp
    // -- derivative-carrying rows by differential states -- to be square, true of every model then in
    // the corpus and false of every dummy-reduced one: the level d_nA + nB' = 0 carries nB' as well as
    // nB's own row does, so ne > nd.  It is also false of the substitution-reduced index-3 pendulum.
    // Squareness is not needed:
    //   (A) a differential-state row i of the first block,  sum_j Jyp[j][i] lam_j = h_x[i]  -- nd rows;
    //   (B) an algebraic-state row i of the second block carries NO lambda' (that column of Jyp is
    //       zero), so it reads  sum_j Jy[j][i] lam_j = g_y[i]  -- na rows;
    //   together, n rows in the n unknowns lambda: ONE square dense solve.
    //   (C) the differential-state rows of the second block then give lambda' of the derivative-
    //       carrying equations:  sum_j Jyp[j][i] lam'_j = sum_j Jy[j][i] lam_j - g_y[i]  -- nd rows in
    //       ne >= nd unknowns, solved in the minimum-norm sense through its normal equations when
    //       ne > nd (lambda' of an equation beyond the differential count is free; the smallest
    //       consistent choice is taken).  lambda' of an algebraic equation is undetermined and unused.
    // An algebraic-state row of the FIRST block is a compatibility condition, 0 = h_x[i]: a point
    // output on an algebraic state cannot be seeded, as before.
    std::vector<bool> eqDif( _nx, false ), stDif( _nx, false );
    for( size_t e = 0; e < _nJyp; ++e ){
      eqDif[ (size_t)_rJyp[e] ] = true;  stDif[ (size_t)_cJyp[e] ] = true;
    }
    std::vector<size_t> eqIx, stIx;
    for( size_t j = 0; j < _nx; ++j ) if( eqDif[j] ) eqIx.push_back( j );
    for( size_t i = 0; i < _nx; ++i ) if( stDif[i] ) stIx.push_back( i );
    size_t const nd = stIx.size(), ne = eqIx.size();
    bool okT = true;
    // A point output that reads an ALGEBRAIC state.  An algebraic-state row of the first block would
    // read 0 = h_x[i] -- the seed was refused on it until 2026-10-25.  The index-1 theory does not require
    // that: at T, given the differential states y_d, the n rows F(y_d, y_d', y_a, p) = 0 determine the n
    // unknowns z = (y_d', y_a) -- square however the derivative-carrying rows outnumber the differential
    // states, which they do on a dummy-reduced block -- so the output's TOTAL derivative w.r.t. y_d is
    //     h_d - F_{y_d}^T w,   with   (dF/dz)^T w = [ 0 ; h_a ],   and a direct term   -F_p^T w
    // (Cao, Li & Petzold's terminal condition, with z in place of y_a alone).  Project, zero h_a, and
    // hand the direct term back for the gradient quadrature.  The ordinary index-1 adjoint for everyone;
    // dummy derivatives make it reachable, since they turn states algebraic.
    { bool reads_alg = false;
      for( size_t i = 0; i < _nx; ++i ) if( !stDif[i] && std::fabs( v[i] ) > 0. ) reads_alg = true;
      if( reads_alg ){
        std::vector<size_t> zPos( _nx, (size_t)-1 );        // state -> its column in z (y_d' first, then y_a)
        size_t nz = 0;
        for( size_t i = 0; i < _nx; ++i ) if( stDif[i] )  zPos[i] = nz++;
        for( size_t i = 0; i < _nx; ++i ) if( !stDif[i] ) zPos[i] = nz++;
        if( nz != _nx ){ why = "the adjoint seed: z is not square"; return false; }
        SUNMatrix AT = SUNDenseMatrix( (sunindextype)_nx, (sunindextype)_nx, ctx );  N_Vector w = N_VNew_Serial( (sunindextype)_nx, ctx );
        for( size_t c = 0; c < _nx; ++c ) for( size_t r = 0; r < _nx; ++r ) SM_ELEMENT_D( AT, r, c ) = 0.;
        // (dF/dz)^T: row = z component, column = equation
        for( size_t e = 0; e < _nJyp; ++e )                   // y_d' columns of z, from Jyp
          SM_ELEMENT_D( AT, (sunindextype)zPos[ (size_t)_cJyp[e] ], (sunindextype)_rJyp[e] ) += _dEVAL[ _offJyp + e ];
        for( size_t e = 0; e < _nJy; ++e )                    // y_a columns of z, from Jy
          if( !stDif[ (size_t)_cJy[e] ] )
            SM_ELEMENT_D( AT, (sunindextype)zPos[ (size_t)_cJy[e] ], (sunindextype)_rJy[e] ) += _dEVAL[ _offJy + e ];
        for( size_t i = 0; i < _nx; ++i ) N_VGetArrayPointer( w )[ zPos[i] ] = stDif[i]? 0.: v[i];
        SUNLinearSolver LS = SUNLinSol_Dense( w, AT, ctx );
        bool ok = LS && ( SUNLinSolSetup( LS, AT ) == 0 ) && ( SUNLinSolSolve( LS, AT, w, w, 0. ) == 0 );
        if( LS ) SUNLinSolFree( LS );
        if( !ok ){ SUNMatDestroy( AT ); N_VDestroy( w ); why = "the adjoint seed: dF/d(y_d', y_a) is singular at t=" + std::to_string( tt ) + " (the system is not index 1 there)"; return false; }
        double const* wv = N_VGetArrayPointer( w );          // w is indexed by EQUATION
        for( size_t e = 0; e < _nJy; ++e )                    // h_d <- h_d - F_{y_d}^T w
          if( stDif[ (size_t)_cJy[e] ] ) v[ (size_t)_cJy[e] ] -= _dEVAL[ _offJy + e ] * wv[ (size_t)_rJy[e] ];
        for( size_t i = 0; i < _nx; ++i ) if( !stDif[i] ) v[i] = 0.;
        if( dGdp_direct ){                                    // -F_p^T w
          dGdp_direct->assign( _np, 0. );
          for( size_t e = 0; e < _nFp; ++e ) (*dGdp_direct)[ (size_t)_cFp[e] ] -= _dEVAL[ _offFp + e ] * wv[ (size_t)_rFp[e] ];
        }
        SUNMatDestroy( AT ); N_VDestroy( w );
      }
    }
    auto dense = [&]( size_t n ){ return SUNDenseMatrix( (sunindextype)n, (sunindextype)n, ctx ); };
    auto solve_square = [&]( SUNMatrix A, N_Vector b, std::string const& what ) -> bool {
      SUNLinearSolver LS = SUNLinSol_Dense( b, A, ctx );
      bool ok = LS && ( SUNLinSolSetup( LS, A ) == 0 ) && ( SUNLinSolSolve( LS, A, b, b, 0. ) == 0 );
      if( LS ) SUNLinSolFree( LS );
      if( !ok ) why = "the adjoint seed: " + what;
      return ok;
    };
    // ---- (A)+(B): lambda
    { SUNMatrix A = dense( _nx );  N_Vector b = N_VNew_Serial( (sunindextype)_nx, ctx );
      if( !A || !b ){ why = "the adjoint seed: allocation"; if( A ) SUNMatDestroy( A ); if( b ) N_VDestroy( b ); return false; }
      for( size_t c = 0; c < _nx; ++c ) for( size_t r = 0; r < _nx; ++r ) SM_ELEMENT_D( A, r, c ) = 0.;
      // row i = STATE i; column j = EQUATION j
      for( size_t e = 0; e < _nJyp; ++e )                          // (A): differential states, Jyp
        SM_ELEMENT_D( A, (sunindextype)_cJyp[e], (sunindextype)_rJyp[e] ) += _dEVAL[ _offJyp + e ];
      for( size_t e = 0; e < _nJy; ++e )                           // (B): algebraic states, Jy
        if( !stDif[ (size_t)_cJy[e] ] )
          SM_ELEMENT_D( A, (sunindextype)_cJy[e], (sunindextype)_rJy[e] ) += _dEVAL[ _offJy + e ];
      if( _hasJypdot )                                             // (B) carries -(dF_y'/dt)^T lambda too
        for( size_t e = 0; e < _nJyp; ++e )
          if( !stDif[ (size_t)_cJyp[e] ] )                       // (a state with a y' column is differential: never here)
            SM_ELEMENT_D( A, (sunindextype)_cJyp[e], (sunindextype)_rJyp[e] ) -= _dEVAL[ _offJypdot + e ];
      for( size_t i = 0; i < _nx; ++i ) N_VGetArrayPointer( b )[i] = stDif[i]? v[i]: gy[i];
      okT = solve_square( A, b, "the (lambda) system of the extended seed is singular" );
      if( okT ) for( size_t i = 0; i < _nx; ++i ) lamv[i] = N_VGetArrayPointer( b )[i];
      SUNMatDestroy( A );  N_VDestroy( b );
      if( !okT ) return false;
    }
    // ---- (C): lambda' of the derivative-carrying equations, from the differential-state rows
    for( size_t i = 0; i < _nx; ++i ) lampv[i] = 0.;
    if( nd ){
      std::vector<size_t> stPos( _nx, (size_t)-1 ), eqPos( _nx, (size_t)-1 );
      for( size_t m = 0; m < nd; ++m ) stPos[ stIx[m] ] = m;
      for( size_t m = 0; m < ne; ++m ) eqPos[ eqIx[m] ] = m;
      // M (nd x ne): M[r][c] = Jyp[eqIx[c]][stIx[r]];  rhs[r] = sum_j Jy[j][stIx[r]] lam_j - gy[stIx[r]]
      std::vector<double> M( nd * ne, 0. ), rhs( nd, 0. );
      for( size_t e = 0; e < _nJyp; ++e )
        M[ stPos[ (size_t)_cJyp[e] ] * ne + eqPos[ (size_t)_rJyp[e] ] ] += _dEVAL[ _offJyp + e ];
      for( size_t m = 0; m < nd; ++m ) rhs[m] = -gy[ stIx[m] ];
      for( size_t e = 0; e < _nJy; ++e )
        if( stDif[ (size_t)_cJy[e] ] ) rhs[ stPos[ (size_t)_cJy[e] ] ] += _dEVAL[ _offJy + e ] * lamv[ (size_t)_rJy[e] ];
      if( _hasJypdot )                                             // (C): Jyp^T lam' = (Jy - Jypdot)^T lam - g_y
        for( size_t e = 0; e < _nJyp; ++e )
          if( stDif[ (size_t)_cJyp[e] ] ) rhs[ stPos[ (size_t)_cJyp[e] ] ] -= _dEVAL[ _offJypdot + e ] * lamv[ (size_t)_rJyp[e] ];
      if( ne == nd ){
        SUNMatrix A = dense( nd );  N_Vector b = N_VNew_Serial( (sunindextype)nd, ctx );
        for( size_t r = 0; r < nd; ++r ){ for( size_t c = 0; c < nd; ++c ) SM_ELEMENT_D( A, r, c ) = M[ r*ne + c ]; N_VGetArrayPointer( b )[r] = rhs[r]; }
        okT = solve_square( A, b, "the differential block of Jyp is singular" );
        if( okT ) for( size_t m = 0; m < nd; ++m ) lampv[ eqIx[m] ] = N_VGetArrayPointer( b )[m];
        SUNMatDestroy( A );  N_VDestroy( b );
      }
      else{                                   // minimum-norm: lam' = M^T z,  (M M^T) z = rhs
        SUNMatrix A = dense( nd );  N_Vector b = N_VNew_Serial( (sunindextype)nd, ctx );
        for( size_t r = 0; r < nd; ++r ){
          for( size_t c = 0; c < nd; ++c ){ double a = 0.; for( size_t k = 0; k < ne; ++k ) a += M[ r*ne + k ] * M[ c*ne + k ]; SM_ELEMENT_D( A, r, c ) = a; }
          N_VGetArrayPointer( b )[r] = rhs[r];
        }
        okT = solve_square( A, b, "the normal equations of the lambda' seed are singular" );
        if( okT ) for( size_t m = 0; m < ne; ++m ){ double a = 0.; for( size_t r = 0; r < nd; ++r ) a += M[ r*ne + m ] * N_VGetArrayPointer( b )[r]; lampv[ eqIx[m] ] = a; }
        SUNMatDestroy( A );  N_VDestroy( b );
      }
    }
    return okT;
    }

  //! @brief The gradient quadrature of the backward problem, integrated from T back to t0:  its integrand is
  //! (dF/dp_j)^T lambda - w dg/dp_j, so that qB(t0) = int_t0^T ( w dg/dp_j - (dF/dp_j)^T lambda ) dt -- w the output's
  //! weight on the quadrature, g its integrand.  The g_p term carried the wrong sign until 12 Nov 2026: an integral
  //! whose integrand reads a parameter directly (int u dt, int u x dt) had its direct part negated (DAESLV_sides (A)).
  //! dF/dp is the same SFAD block the forward sensitivity residual uses as its inhomogeneous term; this
  //! is that block transposed, which is the whole of what ASA costs once FSA exists.
  int IDQUADB__
    ( sunrealtype tt, N_Vector yy, N_Vector yp, N_Vector yyB, N_Vector, N_Vector rrQB, void* ud )
    override
    {
      // which backward problem this call belongs to.  IDAS hands back the pointer given to
      // IDASetUserDataB, as CVODES does for ODESLV's _ifct; the void* was discarded before.
      (void)ud;
      _eval_rows( tt, N_VGetArrayPointer( yy ), N_VGetArrayPointer( yp ) );
      for( size_t b = 0; b < _asaNB; ++b ){                   // stacked: block b's integrand from block b's lambda
        _asaCur = b;
        double const* lam = N_VGetArrayPointer( yyB ) + b * _nx;
        double* q = N_VGetArrayPointer( rrQB ) + b * _np;
        for( size_t j = 0; j < _np; ++j ) q[j] = 0.;
        for( size_t e = 0; e < _nFp; ++e ) q[ _cFp[e] ] += _dEVAL[ _offFp + e ] * lam[ _rFp[e] ];
        if( _asaQ_() < _nq )
          for( size_t e = 0; e < _nQp; ++e )
            if( (size_t)_rQp[e] == _asaQ_() ) q[ _cQp[e] ] -= _asaWq_() * _dEVAL[ _offQp + e ];
      }
      return 0;
    }
  //! @brief Adjoint Jacobian; phase 6, refuses for now.
  //! @brief The BACKWARD residual's Jacobian in IDAS's convention, d rB/d lambda + cjB d rB/d lambda': the backward
  //! residual is LINEAR in (lambda, lambda') with the forward Jacobian transposed as its coefficients (IDRESB__), so
  //!     J_B = -Jy^T + Jypdot^T + cjB Jyp^T
  //! scattered from the entries _eval_rows just produced.  (Unregistered until 6 Nov 2026, IDAS built it by
  //! difference quotients: n backward residuals per Jacobian -- 62 000 of the 62 110 backward residual calls of
  //! DAESLV_molsens's column, the adjoint 11x the value solve.)
  int IDJACB__
    ( sunrealtype tt, sunrealtype cjB, N_Vector yy, N_Vector yp, N_Vector, N_Vector, N_Vector, SUNMatrix JacB, void*,
      N_Vector, N_Vector, N_Vector )
    override
    {
      _eval_rows( tt, N_VGetArrayPointer( yy ), N_VGetArrayPointer( yp ) );
      if( SUNMatGetID( JacB ) == SUNMATRIX_SPARSE ){                        // KLU: the transposed union pattern
        std::vector<double> v( _nnzjac, 0. );
        for( size_t e = 0; e < _nJy;  ++e ) v[ _transpB[ _ixJy[e]  ] ] -= _dEVAL[ _offJy  + e ];
        for( size_t e = 0; e < _nJyp; ++e ) v[ _transpB[ _ixJyp[e] ] ] += cjB * _dEVAL[ _offJyp + e ];
        if( _hasJypdot )
          for( size_t e = 0; e < _nJyp; ++e ) v[ _transpB[ _ixJyp[e] ] ] += _dEVAL[ _offJypdot + e ];
        sunindextype* cp = SUNSparseMatrix_IndexPointers( JacB );
        sunindextype* ri = SUNSparseMatrix_IndexValues( JacB );
        sunrealtype*  d  = SUNSparseMatrix_Data( JacB );
        // the stacked problem's Jacobian is BLOCK DIAGONAL, _asaNB copies of J_B: sparse by construction once stacked
        for( size_t b = 0; b < _asaNB; ++b ){
          for( size_t c = 0; c < _nx; ++c ) cp[ b*_nx + c ] = (sunindextype)( b*_nnzjac ) + _colptrB[c];
          for( size_t e = 0; e < _nnzjac; ++e ){ ri[ b*_nnzjac + e ] = (sunindextype)( b*_nx ) + _rowidxB[e]; d[ b*_nnzjac + e ] = v[e]; }
        }
        cp[ _asaNB*_nx ] = (sunindextype)( _asaNB*_nnzjac );
        return 0;
      }
      SUNMatZero( JacB );
      sunrealtype* J = SUNDenseMatrix_Data( JacB );
      sunindextype const n = SUNDenseMatrix_Rows( JacB );                   // column-major: (i, j) at J[ i + n j ]
      for( size_t b = 0; b < _asaNB; ++b ){
        size_t const o = b * _nx;
        for( size_t e = 0; e < _nJy;  ++e ) J[ o + _cJy[e]  + n * ( o + _rJy[e]  ) ] -= _dEVAL[ _offJy  + e ];
        for( size_t e = 0; e < _nJyp; ++e ) J[ o + _cJyp[e] + n * ( o + _rJyp[e] ) ] += cjB * _dEVAL[ _offJyp + e ];
        if( _hasJypdot )
          for( size_t e = 0; e < _nJyp; ++e ) J[ o + _cJyp[e] + n * ( o + _rJyp[e] ) ] += _dEVAL[ _offJypdot + e ];
      }
      return 0;
    }

  //! @brief Forward sensitivity is phase 5.
  //! @brief The FORWARD SENSITIVITY residual, one per direction:
  //!     F_s,j = dF/dy . s_j  +  dF/dy' . s'_j  +  dF/dp_j
  //! One system per sensitivity DIRECTION -- the registered controls' DOFs, BASE_DE::sensitivity_index(), every
  //! parameter where none is registered -- p_j the parameter of direction j.
  //! All three blocks are SFAD entries of the SAME stage plan the state residual uses, evaluated in one
  //! pass -- so the sensitivity equations cannot drift from the equations they differentiate, which is
  //! the failure mode this module has already paid for once on the initial conditions.
  int IDRESF__
    ( int Ns, sunrealtype tt, N_Vector yy, N_Vector yp, N_Vector, N_Vector* yyS,
      N_Vector* ypS, N_Vector* resvalS, void*, N_Vector, N_Vector, N_Vector )
    override
    {
      _eval_rows( tt, N_VGetArrayPointer( yy ), N_VGetArrayPointer( yp ) );
      size_t const nr = _nx;
      for( int j = 0; j < Ns; ++j ){
        double const* sj  = N_VGetArrayPointer( yyS[j] );
        double const* spj = N_VGetArrayPointer( ypS[j] );
        double* rj = N_VGetArrayPointer( resvalS[j] );
        for( size_t i = 0; i < nr; ++i ) rj[i] = 0.;
        for( size_t e = 0; e < _nJy;  ++e ) rj[ _rJy[e]  ] += _dEVAL[ _offJy  + e ] * sj [ _cJy[e]  ];
        for( size_t e = 0; e < _nJyp; ++e ) rj[ _rJyp[e] ] += _dEVAL[ _offJyp + e ] * spj[ _cJyp[e] ];
      }
      // dF/dp_j, j the PARAMETER of the direction (_dirOfPar): one pass over the entries, each to its direction if any
      for( size_t e = 0; e < _nFp; ++e ){
        int const d = _dir_of( _cFp[e] );
        if( d >= 0 && d < Ns ) N_VGetArrayPointer( resvalS[d] )[ _rFp[e] ] += _dEVAL[ _offFp + e ];
      }
      return 0;
    }
  //! @brief The QUADRATURE sensitivity integrands:  dq_j/dt = dg/dy . s_j + dg/dy' . s'_j + dg/dp_j.
  //! The same contraction as the sensitivity residual, over the same stage plan -- so a quadrature's
  //! sensitivity is differentiated from the integrand the quadrature itself uses, never from a copy.
  int IDQUADF__
    ( int Ns, sunrealtype tt, N_Vector yy, N_Vector yp, N_Vector* yyS, N_Vector* ypS, N_Vector,
      N_Vector* rhsQS, void*, N_Vector, N_Vector, N_Vector )
    override
    {
      if( !_nq ) return -1;
      // through the MEMOISED full evaluation: IDAS asks for the quadrature sensitivities at the point the state and
      // sensitivity residuals have just converged on, so the rows and entries are already in _dEVAL.  This evaluated
      // the whole set itself, unmemoised, on every call -- 848 calls, 2.3 ms each, 1.9 of the 4.7 s of solve_fsens
      // on the PSA column at 480 states (6 Nov 2026), and the same count of full sweeps on any model.
      _eval_rows( tt, N_VGetArrayPointer( yy ), N_VGetArrayPointer( yp ) );
      for( int j = 0; j < Ns; ++j ){
        double const* sj  = N_VGetArrayPointer( yyS[j] );
        double const* spj = N_VGetArrayPointer( ypS[j] );
        double* rj = N_VGetArrayPointer( rhsQS[j] );
        for( size_t i = 0; i < _nq; ++i ) rj[i] = 0.;
        for( size_t e = 0; e < _nQy;  ++e ) rj[ _rQy[e]  ] += _dEVAL[ _offQy  + e ] * sj [ _cQy[e]  ];
        for( size_t e = 0; e < _nQyp; ++e ) rj[ _rQyp[e] ] += _dEVAL[ _offQyp + e ] * spj[ _cQyp[e] ];
      }
      for( size_t e = 0; e < _nQp; ++e ){
        int const d = _dir_of( _cQp[e] );
        if( d >= 0 && d < Ns ) N_VGetArrayPointer( rhsQS[d] )[ _rQp[e] ] += _dEVAL[ _offQp + e ];
      }
      return 0;
    }

  //! @brief Evaluate the rows and their y-derivatives at (t, y, p) into _dEVAL.
  void _eval_rows
    ( double const t, double const* y, double const* yp );
  //! @brief Evaluate the residual rows ONLY; see the definition for why.
  void _eval_residual
    ( double const t, double const* y, double const* yp );

  //! @brief Accumulate the function terms of stage time @p k -- those read at tau_k^-, or at tau_k^+ with @p plus.
  void _eval_fct
    ( size_t const k, double const t, double const* y, double const* q,
      std::vector< std::vector<double> > const& sfct = std::vector< std::vector<double> >(),
      std::vector< std::vector<double> > const& sqfct = std::vector< std::vector<double> >(), bool const plus = false );
  //! @brief df/d(x,q,p) of the terms of stage time @p k on side @p plus, evaluated at the state @p y there: the entries
  //! of _vFJac[k] (_vFJacP[k]), in the order of its index pairs.
  std::vector<double> const& _fct_jac
    ( size_t const k, bool const plus, double const* y );
  //! @brief ... at the point loaded in _dFVAR: evaluated unless that is where they were evaluated last
  std::vector<double> const& _fct_jac_vals
    ( size_t const k, bool const plus );

  //! @brief Build the evaluation plan for stage @p s: the residual as ONE expression in (t, y, y', p), and
  //! its two sparse Jacobian blocks by SFAD, mirroring ODESLV_BASE's _pJAC = _dag->SFAD( nx, RHS, nx, X ).
  bool _build_rows
    ( size_t const s );

  //! @brief Build the solver-local dag and every stage's residual + Jacobian plan.
  bool _build_plans
    ();

  //! @brief Mass-matrix entries of stage @p s.
  size_t _ncoefOf
    ( size_t const s )
    const
    { size_t n = 0; for( auto const& row : _mMASS[s] ) n += row.size(); return n; }
};

//! @brief C trampolines for the ADJOINT residual and its gradient quadrature.
inline
int
MC_IDRESB__
( sunrealtype tt, N_Vector yy, N_Vector yp, N_Vector yyB, N_Vector ypB, N_Vector rrB, void* ud )
{
  return ( BASE_IDAS::PTR_BASE_IDAS->*PTR_IDRESB )( tt, yy, yp, yyB, ypB, rrB, ud );
}

inline
int
MC_IDQUADB__
( sunrealtype tt, N_Vector yy, N_Vector yp, N_Vector yyB, N_Vector ypB, N_Vector rrQB, void* ud )
{
  return ( BASE_IDAS::PTR_BASE_IDAS->*PTR_IDQUADB )( tt, yy, yp, yyB, ypB, rrQB, ud );
}

//! @brief C trampoline for the quadrature-sensitivity integrands, reaching the solver's IDQUADF__.
inline
int
MC_IDQUADF__
( int Ns, sunrealtype tt, N_Vector yy, N_Vector yp, N_Vector* yyS, N_Vector* ypS, N_Vector rrQ,
  N_Vector* rhsQS, void* user_data, N_Vector t1, N_Vector t2, N_Vector t3 )
{
  return ( BASE_IDAS::PTR_BASE_IDAS->*PTR_IDQUADF )( Ns, tt, yy, yp, yyS, ypS, rrQ, rhsQS,
                                                     user_data, t1, t2, t3 );
}

//! @brief C trampoline for the backward residual's Jacobian, reaching the solver's IDJACB__.
inline
int
MC_IDJACB__
( sunrealtype tt, sunrealtype cjB, N_Vector yy, N_Vector yp, N_Vector yyB, N_Vector ypB, N_Vector rrB,
  SUNMatrix JacB, void* ud, N_Vector t1, N_Vector t2, N_Vector t3 )
{
  return ( BASE_IDAS::PTR_BASE_IDAS->*PTR_IDJACB )( tt, cjB, yy, yp, yyB, ypB, rrB, JacB, ud, t1, t2, t3 );
}

//! @brief C trampoline for the forward-sensitivity residual, reaching the solver's IDRESF__.
inline
int
MC_IDRESF__
( int Ns, sunrealtype tt, N_Vector yy, N_Vector yp, N_Vector resval, N_Vector* yyS,
  N_Vector* ypS, N_Vector* resvalS, void* user_data, N_Vector t1, N_Vector t2, N_Vector t3 )
{
  return ( BASE_IDAS::PTR_BASE_IDAS->*PTR_IDRESF )( Ns, tt, yy, yp, resval, yyS, ypS, resvalS,
                                                    user_data, t1, t2, t3 );
}

//! @brief C trampoline for the quadrature integrands, reaching the registered solver's IDQUAD__.
inline
int
MC_IDQUAD__
( sunrealtype tt, N_Vector yy, N_Vector yp, N_Vector rrQ, void* user_data )
{
  return ( BASE_IDAS::PTR_BASE_IDAS->*PTR_IDQUAD )( tt, yy, yp, rrQ, user_data );
}

//! @brief C trampoline for the residual: IDAS calls this, which reaches the registered solver's IDRES__.
//! Named as ODESLV_CVODES names its own (MC_CVRHS__, MC_CVJAC__).
inline
int
MC_IDRES__
( sunrealtype tt, N_Vector yy, N_Vector yp, N_Vector rr, void* user_data )
{
  return ( BASE_IDAS::PTR_BASE_IDAS->*PTR_IDRES )( tt, yy, yp, rr, user_data );
}

//! @brief C trampoline for the analytic Jacobian.
inline
int
MC_IDJAC__
( sunrealtype tt, sunrealtype c_j, N_Vector yy, N_Vector yp, N_Vector rr, SUNMatrix Jac, void* user_data,
  N_Vector tmp1, N_Vector tmp2, N_Vector tmp3 )
{
  return ( BASE_IDAS::PTR_BASE_IDAS->*PTR_IDJAC )( tt, c_j, yy, yp, rr, Jac, user_data, tmp1, tmp2, tmp3 );
}

inline
bool
DAESLV_IDAS::_build_plans
()
{
  auto _bt = std::chrono::steady_clock::now();
  auto _blap = [&]( char const* what ){
    if( options.DISPLAY_LEVEL >= 2 ){
      auto now = std::chrono::steady_clock::now();
      std::cerr << "  _build_plans [timing] " << std::left << std::setw(28) << what << std::right
                << std::fixed << std::setprecision(1) << std::setw(10)
                << std::chrono::duration<double,std::milli>( now - _bt ).count() << " ms\n";
      _bt = now;
    }
  };
  delete _dag; _dag = new FFGraph;
  _pT.assign( 1, FFVar() );   _dag->insert( FFModel::_dag, 1,   _mT.data(), _pT.data() );
  _pX.assign( _nx, FFVar() ); _dag->insert( FFModel::_dag, _nx, _mX.data(), _pX.data() );
  _pP.assign( _np, FFVar() );
  if( _np ) _dag->insert( FFModel::_dag, _np, _mP.data(), _pP.data() );
  _pC.assign( _nc, FFVar() );
  if( _nc ) _dag->insert( FFModel::_dag, _nc, _mC.data(), _pC.data() );
  // the function context: quadrature variables, then the terms per stage time, exactly as ODESLV
  // assembles _vFCT -- the shared extraction already split every output into INTEGRAL and POINT parts
  _pQv.assign( _nq, FFVar() );
  if( _nq ) _dag->insert( FFModel::_dag, _nq, _mQ.data(), _pQv.data() );
  _pivD.clear();
  if( !dummy_pivot().empty() ){
    _pivD.assign( dummy_pivot().size(), FFVar() );
    _dag->insert( FFModel::_dag, dummy_pivot().size(), const_cast<FFVar*>( dummy_pivot().data() ), _pivD.data() );
  }
  _vFVAR.clear();
  _vFVAR.push_back( _pT[0] );
  for( auto const& v : _pX  ) _vFVAR.push_back( v );
  for( auto const& v : _pQv ) _vFVAR.push_back( v );
  for( auto const& v : _pP  ) _vFVAR.push_back( v );
  for( auto const& v : _pC  ) _vFVAR.push_back( v );
  _dFVAR.assign( _vFVAR.size(), 0. );
  _dFGrad.assign( _nf * _np, 0. );
  _vFCT.clear();  _vFCTp.clear();  _vFJacP.clear();  _rFJp.clear();  _cFJp.clear();
  if( _nf ){
    if( _mFCT.size() == 1 ){                 // not distributed: the terms belong to the final time
      _vFCT.assign( _ns+1, std::vector<FFVar>() );
      _vFCT[_ns].assign( _nf, FFVar( 0. ) );
      _dag->insert( FFModel::_dag, _mFCT[0], _vFCT[_ns] );
    }
    else{
      _vFCT.assign( _mFCT.size(), std::vector<FFVar>( _nf, FFVar( 0. ) ) );
      size_t k = 0;
      for( auto const& mFCTk : _mFCT ) _dag->insert( FFModel::_dag, mFCTk, _vFCT[k++] );
    }
    // the terms read at tau_k^+, where a stage time has any
    _vFCTp.assign( _vFCT.size(), std::vector<FFVar>() );
    for( size_t k = 0; k < _mFCTp.size() && k < _vFCTp.size(); ++k ){
      if( _mFCTp[k].empty() ) continue;
      _vFCTp[k].assign( _nf, FFVar( 0. ) );
      _dag->insert( FFModel::_dag, _mFCTp[k], _vFCTp[k] );
    }
    // df/d(x, q, p) per stage time and side: the gradient of an output is the chain rule over what it reads --
    // the states, the quadratures it was built from, and the parameters it mentions directly.
    std::vector<FFVar> wrt;
    for( auto const& v : _pX  ) wrt.push_back( v );
    for( auto const& v : _pQv ) wrt.push_back( v );
    for( auto const& v : _pP  ) wrt.push_back( v );
    auto jacobians = [&]( std::vector< std::vector<FFVar> > const& F, std::vector< std::vector<FFVar> >& Jv,
                          std::vector< std::vector<int> >& rJ, std::vector< std::vector<int> >& cJ ){
      Jv.assign( F.size(), std::vector<FFVar>() );  rJ.assign( F.size(), std::vector<int>() );  cJ.assign( F.size(), std::vector<int>() );
      for( size_t k = 0; k < F.size(); ++k ){
        if( F[k].empty() || wrt.empty() ) continue;
        auto J = _dag->SFAD( F[k].size(), F[k].data(), wrt.size(), wrt.data() );
        size_t const n = std::get<0>(J);
        rJ[k].resize(n); cJ[k].resize(n);
        for( unsigned e = 0; e < n; ++e ){ rJ[k][e] = (int)std::get<1>(J)[e]; cJ[k][e] = (int)std::get<2>(J)[e]; }
        Jv[k].assign( std::get<3>(J), std::get<3>(J) + n );
        delete[] std::get<1>(J); delete[] std::get<2>(J); delete[] std::get<3>(J);
      } };
    jacobians( _vFCT,  _vFJac,  _rFJ,  _cFJ );
    jacobians( _vFCTp, _vFJacP, _rFJp, _cFJp );
  }
  for( auto& E : _fctEv ) E.clear();
  _fctEv[0].resize( _vFCT.size() );  _fctEv[1].resize( _vFCTp.size() );  _ndxFVAR.clear();

  _pYP.clear();
  for( size_t i = 0; i < _nx; ++i ) _pYP.push_back( _dag->add_var( "d" + _mX[i].name() + "/dt" ) );

  _vVAR.clear();  _ndxRES.clear();  _ndxEVAL.clear();  _ndxQUAD.clear();  _opEVAL.clear();  _opQUAD.clear();
  _vVAR.push_back( _pT[0] );
  for( auto const& v : _pX  ) _vVAR.push_back( v );
  for( auto const& v : _pYP ) _vVAR.push_back( v );
  for( auto const& v : _pP  ) _vVAR.push_back( v );
  for( auto const& v : _pC  ) _vVAR.push_back( v );   // constants are variables of the eval, with fixed values
  _dVAR.assign( _vVAR.size(), 0. );
_blap( "vars + outputs" );

  _plan.assign( _mMASS.size(), StagePlan() );
  _planOps.clear();  _planOps.resize( _plan.size() );  _rowsOf = (size_t)-1;  _opRES.clear();
  _nnzjacmax = 0;
  for( size_t sg = 0; sg < _mMASS.size(); ++sg ){
    StagePlan& P = _plan[sg];
    // insert this stage's coefficients and remainders, then build F HERE
    std::vector<FFVar> M( _ncoefOf( sg ) ), R( _mRES[sg].size() );
    std::vector<FFVar> Msrc;
    std::vector< std::pair<size_t,size_t> > at;
    for( size_t k = 0; k < _mMASS[sg].size(); ++k )
      for( auto const& [ ix, co ] : _mMASS[sg][k] ){ at.emplace_back( k, ix ); Msrc.push_back( co ); }
    if( !Msrc.empty() ) _dag->insert( FFModel::_dag, Msrc.size(), Msrc.data(), M.data() );
    _dag->insert( FFModel::_dag, _mRES[sg].size(), const_cast<FFVar*>( _mRES[sg].data() ), R.data() );
_blap( "stage: insert M,R" );
    // the quadrature integrands of this stage, from the SAME per-stage forms ODESLV uses: INTEGRAL
    // captures were turned into quadratures by the shared extraction, so there is nothing to re-derive
    if( _nq ){
      auto const& mq = _mQUAD[ sg < _mQUAD.size()? sg: _mQUAD.size()-1 ];
      P.Q.assign( _nq, FFVar() );
      _dag->insert( FFModel::_dag, _nq, const_cast<FFVar*>( mq.data() ), P.Q.data() );
    }
    P.F = R;
    for( size_t c = 0; c < at.size(); ++c ) P.F[ at[c].first ] += M[c] * _pYP[ at[c].second ];
_blap( "stage: assemble F" );

    std::tuple<unsigned,unsigned*,unsigned*,FFVar*> Jy, Jyp, Fp;
    bool haveFp = false;
    try{
      // dF/dy by SFAD, which since MC++ 5.1 sweeps each column's cone only, O(nnz x depth).  (CRONOS carried
      // its own per-row loop, BASE_DE::_sfad_by_row, while SFAD swept the whole subgraph once per
      // independent; retired 2026-10-26 once the two measured the same.)
      // ... and dF/dp with it, by ONE differentiation over [y | p]: the plan evaluates the two together (the sensitivity
      // residual, the adjoint's quadratures), and an operation that propagates tangents itself (FFOp::has_tangent: the
      // method of lines' residual) decides by what goes through it as a whole.  Differentiated apart, dF/dp in ONE
      // parameter would be its tangent operation -- a sweep ADDED at every evaluation to the Jacobian it gives dF/dy
      // from, whose entries hold dF/dp already (DAESLV_molsens (A), 29 Nov 2026: 2210 tangent sweeps for 47).
      if( _np ){
        std::vector<FFVar> yp( _pX.begin(), _pX.end() );  yp.insert( yp.end(), _pP.begin(), _pP.begin() + _np );
        auto const J = _dag->SFAD( (unsigned)P.F.size(), P.F.data(), (unsigned)yp.size(), yp.data() );
        unsigned const n = std::get<0>(J), nx = (unsigned)_pX.size();
        unsigned ny = 0;  for( unsigned e = 0; e < n; ++e ) if( std::get<2>(J)[e] < nx ) ++ny;
        auto split = [&]( bool const states, unsigned const m ){
          unsigned* rr = new unsigned[ m ];  unsigned* cc = new unsigned[ m ];  FFVar* vv = new FFVar[ m ];
          for( unsigned e = 0, i = 0; e < n; ++e ){
            unsigned const c = std::get<2>(J)[e];
            if( ( c < nx ) != states ) continue;
            rr[i] = std::get<1>(J)[e];  cc[i] = states? c: c - nx;  vv[i++] = std::get<3>(J)[e]; }
          return std::make_tuple( m, rr, cc, vv ); };
        Jy = split( true, ny );  Fp = split( false, n - ny );  haveFp = true;
        delete[] std::get<1>(J);  delete[] std::get<2>(J);  delete[] std::get<3>(J);
      }
      else
        Jy = _dag->SFAD( (unsigned)P.F.size(), P.F.data(), (unsigned)_pX.size(), _pX.data() );
      // dF/dy' needs NO differentiation: F = R + sum_c M_c y'_{at[c].second} with R free of y', so
      // the Jacobian w.r.t. y' is exactly the mass coefficients M, each at its (row, state) -- the
      // pairs _extract_from_model already peeled off the rows.  Assembled here in the triplet form
      // SFAD returns.
      { unsigned const nnz = (unsigned)at.size();
        unsigned* rr = new unsigned[ nnz ];  unsigned* cc = new unsigned[ nnz ];  FFVar* vv = new FFVar[ nnz ];
        for( unsigned c = 0; c < nnz; ++c ){ rr[c] = (unsigned)at[c].first;  cc[c] = (unsigned)at[c].second;  vv[c] = M[c]; }
        Jyp = std::make_tuple( nnz, rr, cc, vv ); }
_blap( "stage: SFAD Jy, Jyp" );
      // dF/dp (above, with dF/dy) is the inhomogeneous term of the sensitivity residual
      //     F_s,j = dF/dy . s_j + dF/dy' . s'_j + dF/dp_j
      // sparse like the other two: a parameter touches few rows, and the dense form would build
      // rows x np expressions to find that out.
    }
    catch( ... ){ _extractError = "SFAD failed on the DAE residual"; return false; }

    std::set< std::pair<size_t,size_t> > pat;                       // (col, row)
    for( unsigned e = 0; e < std::get<0>(Jy);  ++e ) pat.emplace( std::get<2>(Jy)[e],  std::get<1>(Jy)[e]  );
_blap( "stage: SFAD Fp" );
    for( unsigned e = 0; e < std::get<0>(Jyp); ++e ) pat.emplace( std::get<2>(Jyp)[e], std::get<1>(Jyp)[e] );
    P.nnz = pat.size();
    P.colptr.assign( _nx + 1, 0 );
    P.rowidx.clear();
    std::map< std::pair<size_t,size_t>, int > where;
    for( auto const& [ c, r ] : pat ){ where[{c,r}] = (int)P.rowidx.size(); P.rowidx.push_back( (sunindextype)r ); }
    for( auto const& [ c, r ] : pat ) ++P.colptr[ c + 1 ];
    for( size_t c = 0; c < _nx; ++c ) P.colptr[c+1] += P.colptr[c];
    P.nJy = std::get<0>(Jy);   P.ixJy.resize( P.nJy );  P.rJy.resize( P.nJy );  P.cJy.resize( P.nJy );
    for( unsigned e = 0; e < P.nJy;  ++e ){
      P.ixJy[e] = where[{ std::get<2>(Jy)[e], std::get<1>(Jy)[e] }];
      P.rJy[e]  = (int)std::get<1>(Jy)[e];  P.cJy[e] = (int)std::get<2>(Jy)[e];
    }
    P.nJyp = std::get<0>(Jyp); P.ixJyp.resize( P.nJyp ); P.rJyp.resize( P.nJyp ); P.cJyp.resize( P.nJyp );
    for( unsigned e = 0; e < P.nJyp; ++e ){
      P.ixJyp[e] = where[{ std::get<2>(Jyp)[e], std::get<1>(Jyp)[e] }];
      P.rJyp[e]  = (int)std::get<1>(Jyp)[e]; P.cJyp[e] = (int)std::get<2>(Jyp)[e];
    }

    P.eval = P.F;
    P.offJy  = P.eval.size();  P.eval.insert( P.eval.end(), std::get<3>(Jy),  std::get<3>(Jy)  + P.nJy  );
    P.offJyp = P.eval.size();  P.eval.insert( P.eval.end(), std::get<3>(Jyp), std::get<3>(Jyp) + P.nJyp );
    // d(dF/dy')/dt.  The adjoint of F(t,y,y') = 0 is d/dt( F_y'^T lambda ) - F_y^T lambda + g_y = 0, and
    // when F_y' depends on y the derivative is F_y'^T lambda' + (dF_y'/dt)^T lambda: the second term is
    // sum_k (dM/dy_k) y'_k per entry, zero for a constant mass matrix -- every model in the corpus until
    // dummy derivatives, whose level rows carry 2x x' and 2u x' (2026-10-25: the dummy-reduced pendulum's
    // adjoint was wrong by this term while the constant-mass reactor's was right).  Formed only when some
    // coefficient is not a constant; the block has Jyp's indices.
    { bool any = false;
      std::vector<FFVar> dot( P.nJyp );
      for( unsigned e = 0; e < P.nJyp; ++e ){
        FFVar const& Me = std::get<3>(Jyp)[e];
        dot[e] = 0.;
        if( Me.cst() ) continue;
        auto d = _dag->FAD( std::vector<FFVar>{ Me }, _pX );
        for( size_t k = 0; k < _nx; ++k )
          if( !( d[k].cst() && d[k].num().val() == 0. ) ){ dot[e] += d[k] * _pYP[k]; any = true; }
      }
      P.hasJypdot = any;
      if( any ){ P.offJypdot = P.eval.size();  P.eval.insert( P.eval.end(), dot.begin(), dot.end() ); }
    }
    if( haveFp ){
      P.nFp = std::get<0>(Fp);
      P.rFp.resize( P.nFp ); P.cFp.resize( P.nFp );
      for( unsigned e = 0; e < P.nFp; ++e ){ P.rFp[e] = (int)std::get<1>(Fp)[e]; P.cFp[e] = (int)std::get<2>(Fp)[e]; }
      P.offFp = P.eval.size();
      P.eval.insert( P.eval.end(), std::get<3>(Fp), std::get<3>(Fp) + P.nFp );
      delete[] std::get<1>(Fp); delete[] std::get<2>(Fp); delete[] std::get<3>(Fp);
    }
    // the quadrature integrands differentiated the same three ways, appended to the same eval vector
    // so one pass values the residual, its Jacobian, and everything the sensitivities need
    if( _nq && !P.Q.empty() ){
      auto app = [&]( std::tuple<unsigned,unsigned*,unsigned*,FFVar*> J, size_t& n, size_t& off,
                      std::vector<int>& r, std::vector<int>& c ){
        n = std::get<0>(J);
        r.resize(n); c.resize(n);
        for( unsigned e = 0; e < n; ++e ){ r[e] = (int)std::get<1>(J)[e]; c[e] = (int)std::get<2>(J)[e]; }
        off = P.eval.size();
        P.eval.insert( P.eval.end(), std::get<3>(J), std::get<3>(J) + n );
        delete[] std::get<1>(J); delete[] std::get<2>(J); delete[] std::get<3>(J); };
      app( _dag->SFAD( P.Q.size(), P.Q.data(), _nx, _pX.data()  ), P.nQy,  P.offQy,  P.rQy,  P.cQy  );
      app( _dag->SFAD( P.Q.size(), P.Q.data(), _nx, _pYP.data() ), P.nQyp, P.offQyp, P.rQyp, P.cQyp );
      if( _np ) app( _dag->SFAD( P.Q.size(), P.Q.data(), _np, _pP.data() ), P.nQp, P.offQp, P.rQp, P.cQp );
    }
    for( auto* t : { &Jy, &Jyp } ){ delete[] std::get<1>(*t); delete[] std::get<2>(*t); delete[] std::get<3>(*t); }
    if( P.nnz > _nnzjacmax ) _nnzjacmax = P.nnz;
  }
  // The IC system.  Its rows live in the SAME local dag as everything else, so no cross-graph insert.
  return _build_rows( 0 );
}

inline
bool
DAESLV_IDAS::_build_rows
( size_t const s )
{
  ++_evalStageTag;  _evalMemoValid = false;      // the rows change: the memo must not survive

  size_t const ss = ( s < _plan.size() )? s: _plan.size() - 1;
  StagePlan const& P = _plan[ss];
  _vEVAL = P.eval;
  // the subgraphs of the stage in use go back to their plan, and those of this stage come in its place
  auto swap_ops = [&]( StageOps& O ){ std::swap( _opRES, O.res );  std::swap( _opEVAL, O.eval );  std::swap( _opQUAD, O.quad ); };
  if( _rowsOf < _planOps.size() ) swap_ops( _planOps[_rowsOf] );
  _rowsOf = ss;  swap_ops( _planOps[ss] );
  if( _opRES.l_op.empty() ) _opRES = _dag->subgraph( P.F.size(), _vEVAL.data() );   // residual rows only: P.F leads P.eval
  // (_opEVAL -- the full rows -- and _opQUAD: built by the first _eval_rows and IDQUAD__ of the stage, kept with it)
  _vQUAD = P.Q;  _dQUAD.assign( _nq, 0. );
  _nFp = P.nFp;  _offFp = P.offFp;  _rFp = P.rFp;  _cFp = P.cFp;
  _rJy = P.rJy;  _cJy = P.cJy;  _rJyp = P.rJyp;  _cJyp = P.cJyp;
  _nQy = P.nQy; _offQy = P.offQy; _rQy = P.rQy; _cQy = P.cQy;
  _nQyp = P.nQyp; _offQyp = P.offQyp; _rQyp = P.rQyp; _cQyp = P.cQyp;
  _nQp = P.nQp; _offQp = P.offQp; _rQp = P.rQp; _cQp = P.cQp;
  _offJy = P.offJy;  _offJyp = P.offJyp;  _offJypdot = P.offJypdot;  _hasJypdot = P.hasJypdot;
  _nJy = P.nJy;      _nJyp = P.nJyp;
  _ixJy = P.ixJy;    _ixJyp = P.ixJyp;
  _colptr = P.colptr; _rowidx = P.rowidx;
  _nnzjac = P.nnz;
  // the TRANSPOSED union pattern, for the backward Jacobian J_B = -Jy^T + Jypdot^T + cjB Jyp^T (IDJACB__): forward
  // slot k at (row _rowidx[k], column c) sits in the backward CSC at (row c, column _rowidx[k]) -- a fixed permutation
  // of the same slots, so the backward integration factorises with KLU as the forward does (phase 8, 6 Nov 2026)
  { std::vector<sunindextype> cnt( _nx + 1, 0 );
    for( size_t c = 0; c < _nx; ++c ) for( sunindextype e = _colptr[c]; e < _colptr[c+1]; ++e ) ++cnt[ _rowidx[e] + 1 ];
    _colptrB.assign( _nx + 1, 0 );
    for( size_t c = 0; c < _nx; ++c ) _colptrB[c+1] = _colptrB[c] + cnt[c+1];
    _rowidxB.assign( _nnzjac, 0 );  _transpB.assign( _nnzjac, 0 );
    std::vector<sunindextype> next( _colptrB.begin(), _colptrB.end() - 1 );
    for( size_t c = 0; c < _nx; ++c )
      for( sunindextype e = _colptr[c]; e < _colptr[c+1]; ++e ){
        size_t const pos = (size_t)next[ _rowidx[e] ]++;
        _rowidxB[pos] = (sunindextype)c;  _transpB[e] = pos;
      }
  }
  _dEVAL.assign( _vEVAL.size(), 0. );
  return true;
}

inline
int
DAESLV_IDAS::IDJAC__
( sunrealtype t, sunrealtype c_j, N_Vector yy, N_Vector yp, N_Vector, SUNMatrix Jac, void*, N_Vector,
  N_Vector, N_Vector )
{
  _eval_rows( t, N_VGetArrayPointer( yy ), N_VGetArrayPointer( yp ) );
  std::vector<double> v( _nnzjac, 0. );
  for( size_t e = 0; e < _nJy;  ++e ) v[ _ixJy[e]  ] += _dEVAL[ _offJy  + e ];
  for( size_t e = 0; e < _nJyp; ++e ) v[ _ixJyp[e] ] += c_j * _dEVAL[ _offJyp + e ];
  if( SUNMatGetID( Jac ) == SUNMATRIX_SPARSE ){
    sunindextype* cp = SUNSparseMatrix_IndexPointers( Jac );
    sunindextype* ri = SUNSparseMatrix_IndexValues( Jac );
    sunrealtype*  d  = SUNSparseMatrix_Data( Jac );
    for( size_t c = 0; c <= _nx; ++c ) cp[c] = _colptr[c];
    for( size_t e = 0; e < _nnzjac; ++e ){ ri[e] = _rowidx[e]; d[e] = v[e]; }
  }
  else{
    SUNMatZero( Jac );
    for( size_t c = 0; c < _nx; ++c )
      for( sunindextype e = _colptr[c]; e < _colptr[c+1]; ++e )
        SM_ELEMENT_D( Jac, _rowidx[e], c ) = v[e];
  }
  ++stats.numJAC;
  return 0;
}

inline
bool
DAESLV_IDAS::_setup_mol
()
{
  auto refuse = [&]( std::string const& why ){
    _extractError = "a model distributed in space (method of lines): " + why;  _mol.reset();  _molDag.reset();  _molXc.clear();
    return false; };
  // The declared model is validated first, as by any solver: FFModel::setup's opening -- the options applied, then
  // its model checks on the user's declarations (a transition's form, an evaluation that would break causality) --
  // and only then is what the method of lines does not take yet refused.  A model that is wrong is told why; one
  // that is right but not yet supported is told when.
  _apply_options();
  Options::_force_display_from_env( FFModel::options.DISPLAY_LEVEL );
  if( !_check_transitions() || !_check_equation_reductions() ){
    _setupStatus = SetupStatus::INCONSISTENT_MODEL;
    _extractError = "the model is inconsistent (see the refusal above)";
    return false;
  }
  if( !_usr._evolution_dom_setUsr ) return refuse( "the evolution direction must be declared (set_evolution_domain)" );
  auto const itd = _usr._mDomUsr.find( _usr._evolution_dom_varUsr );
  if( itd == _usr._mDomUsr.end() ) return refuse( "the evolution direction has no declared domain" );
  FFDom const tdom = itd->second;                                    // the stages: the declared t domain's elements

  // the semi-discretisation, from this model's own declarations
  _mol.reset( new OCFEMOL( _usr._dagUsr ) );
  _mol->copy_declarations_from( *this );
  // The constants take their values by name at each solve, as for a pointwise model (2 Dec 2026: the semi-
  // discretisation took the DECLARED values, composed as numbers into what it declares -- 0 where none was declared,
  // silently -- and a value by name was refused).  Each is a time-invariant input of the semi-discretisation, an operand
  // of its rows like any parameter, and its slot a constant of the working model; the declared value, if any, is its
  // reference there and its value at setup.
  std::vector<FFVar> const cst = _usr._vCstUsr;
  std::vector<double> const cstval = _usr._vCstValUsr;
  _mol->set_constant( {} );
  for( size_t i = 0; i < cst.size(); ++i )
    _mol->add_input( cst[i], {}, i < cstval.size()? std::optional<double>( cstval[i] ): std::nullopt );
  static_cast<OCFEBASE::Options&>( _mol->options ) = options;  // the collocation groups, declared once
  _mol->options.IMPOSITION = options.MOL;                        // the method of lines' own                                       // the semi-discretisation's own options ...
  static_cast<FFModel::Options&>( _mol->options ) = static_cast<FFModel::Options const&>( options );   // ... the model's are this solver's
  if( !_mol->setup() )
    return refuse( "its semi-discretisation did not set up" + ( _mol->setup_error().empty()? std::string( " (OCFEMOL::setup)" ): ": " + _mol->setup_error() ) );
  adopt_moving_meshes( *_mol );                                  // set_moving_mesh(): the element boundaries its setup wrote

  // its semi-discrete system, declared into a record on its own DAG, seeded for DAESLV's consistent init
  _molDag.reset( new FFGraph );
  FFModel semi;
  std::string err;
  std::vector<FFVar> uc;
  if( !declare_semidiscrete( *_mol, *_molDag, semi, tdom, _molXc, _molT, &err, &uc, &cst ) )
    return refuse( "its semi-discrete system could not be declared: " + err );
  // A FIXED declared input is a constant of the declared model, so its working slots are fixed to its values and the
  // working model holds them as constants too (fix_input was silently lost under the method of lines until 12 Nov
  // 2026: the slots stayed parameters, valued 0 unless given by name).  A time-invariant input's slot k is its DOF k.
  auto layout_of = [&]( FFVar const& u ) -> t_InputLayoutRef {       // a declared input's slots in the semi-discretisation
    for( auto const& l : _mol->inputs_layout() ) if( l.input.id() == u.id() ) return &l;
    for( auto const& l : _mol->inputs_layout() ) if( l.input.name() == u.name() ) return &l;
    return nullptr; };
  std::vector<FFVar> cslot;                                          // the constants' slots: constants of the working model
  for( auto const& c : cst ){
    t_InputLayoutRef const L = layout_of( c );
    if( !L || L->time_varying || L->cols.size() != 1 ) return refuse( "its constant " + c.name() + " has no slot in the semi-discretisation" );
    cslot.push_back( uc.at( L->cols[0] ) );
  }
  if( !cslot.empty() ) semi.set_constant( cslot, cstval );
  for( auto const& [u, dom] : _usr._mInpUsr ){
    std::vector<double> const* fv = fixed_input( u );
    if( !fv ) continue;
    t_InputLayoutRef const L = layout_of( u );
    if( !L ) return refuse( "its fixed input " + u.name() + " has no counterpart in the semi-discretisation" );
    if( L->time_varying )
      return refuse( "its input " + u.name() + " is FIXED and varies in time, which the method of lines does not take yet"
                     " -- give its values by name instead" );
    if( L->cols.size() != fv->size() ) return refuse( "its fixed input " + u.name() + " has " + std::to_string( fv->size() )
                                                      + " values for " + std::to_string( L->cols.size() ) + " slots" );
    for( size_t k = 0; k < L->cols.size(); ++k )
      if( !semi.fix_input( uc.at( L->cols[k] ), std::vector<double>{ (*fv)[k] } ) )
        return refuse( "the slot " + std::to_string( k ) + " of its fixed input " + u.name() + " could not be fixed" );
  }
  std::vector<double> x0( _mol->semi_discrete().n_states, 0. );
  _mol->init_seed( tdom.lo_dom, x0.data() );
  for( size_t i = 0; i < x0.size() && i < _molXc.size(); ++i ) semi.update_ref( _molXc[i], x0[i] );
  configure_semidiscrete( *this );

  // THIS solver's working model, set up from those declarations; the declared model -- the user's -- is restored
  _swap_declarations( semi );
  _molSetupRunning = true;
  bool const ok = setup();
  _molSetupRunning = false;
  _swap_declarations( semi );
  if( !ok ) return refuse( "its semi-discrete DAE did not set up: " + _extractError );

  // Each declared input -> its working PARAMETERS, one per declared DOF in input_dofs order: a BIJECTION declared DOF
  // <-> working parameter, through which by-name values enter the parameter vector and the gradient's rows come back
  // in declared order.  A time-invariant input's slot IS its parameter (the identity, slot by slot).  A time-varying
  // input's declared DOFs interleave t with the spatial directions (input_dofs: element blocks outer, nodes inner, the
  // first direction fastest), while the semi-discretisation holds one input over t per spatial SLOT, its levels in a
  // block: a declared DOF's spatial (element, node) picks the slot, its (element, node) in t picks the level.
  _molParam.clear();  _molGradRow.clear();
  std::vector<bool> used( _np, false );
  for( auto const& [u, dom] : _usr._mInpUsr ){
    if( fixed_input( u ) ) continue;                                // a constant: no parameter, as for a pointwise model
    t_InputLayoutRef const L = layout_of( u );
    if( !L ) return refuse( "its input " + u.name() + " has no counterpart in the semi-discretisation" );
    std::vector<DofIndex> const dofs = input_dofs( u );                 // the DECLARED input's DOFs (t included)
    auto& v = _molParam[ u.id().second ];
    if( !L->time_varying ){
      if( L->cols.size() != dofs.size() )
        return refuse( "its input " + u.name() + " has " + std::to_string( dofs.size() ) + " DOFs, the semi-discretisation "
                       + std::to_string( L->cols.size() ) );
      for( size_t c : L->cols ){
        auto const ix = parameter_index( uc.at( c ) );
        if( ix.size() != 1 ) return refuse( "the working parameter of " + u.name() + " is missing" );
        v.push_back( ix[0] );
      }
    }
    else{
      FFVar const& tv = _usr._evolution_dom_varUsr;
      auto const itt = _usr._mDomUsr.find( tv );
      size_t const nel_t = itt == _usr._mDomUsr.cend()? 0: itt->second.n_elem;
      std::vector< std::vector<size_t> > lev( L->cols.size() );         // per slot: its levels' parameter indices
      for( size_t k = 0; k < L->cols.size(); ++k ){
        lev[k] = parameter_index( uc.at( L->cols[k] ) );
        if( lev[k].empty() || !nel_t || lev[k].size() % nel_t ) return refuse( "the levels of " + u.name() + " are missing" );
      }
      size_t const nn_t = lev[0].size() / nel_t;
      for( auto const& d : dofs ){
        size_t k = L->cols.size();
        for( size_t kk = 0; kk < L->cols.size() && k == L->cols.size(); ++kk ){
          bool same = true;
          for( auto const& [dv, e] : L->dof[kk].element ){ auto it = d.element.find( dv );  if( it == d.element.end() || it->second != e ){ same = false; break; } }
          for( auto const& [dv, n] : L->dof[kk].node ){ if( !same ) break;  auto it = d.node.find( dv );  if( it == d.node.end() || it->second != n ) same = false; }
          if( same ) k = kk;
        }
        auto const ite = d.element.find( tv ), itn = d.node.find( tv );
        if( k == L->cols.size() || ite == d.element.end() || itn == d.node.end() )
          return refuse( "a DOF of " + u.name() + " matches no slot of the semi-discretisation" );
        size_t const m = ite->second * nn_t + itn->second;
        if( m >= lev[k].size() ) return refuse( "a DOF of " + u.name() + " matches no level of its slot" );
        v.push_back( lev[k][m] );
      }
    }
    for( size_t ix : v ){
      if( ix >= _np || used[ix] ) return refuse( "the working parameters of " + u.name() + " are not a bijection with its DOFs" );
      used[ix] = true;  _molGradRow.push_back( ix );
    }
  }
  if( _molGradRow.size() != _np ) return refuse( "it has " + std::to_string( _np ) + " working parameters for " + std::to_string( _molGradRow.size() ) + " declared input DOFs" );
  // the declared controls' sensitivity directions, now that their working parameters are known (the working model's
  // own setup ran with the registry swapped out: it holds none of the declared inputs)
  if( !_resolve_sensitivity_index() ) return refuse( _extractError );
  return true;
}

inline
bool
DAESLV_IDAS::setup
()
{
  // Serialise the EXTRACTION, as ODESLV_CVODES::setup() does.  FFModel::dag_mutex() states the
  // contract: setups are locked -- recursively, because they nest -- while solves are not, each
  // solver evaluating on its own working DAG afterwards.  A DAG operation builds one solver per
  // thread (the copy of its home in each DAG, mc::ffde_copy: a new SOLVER, then setup( other )), and every one of
  // those setups extracts into the user DAG the threads SHARE.  DAESLV took this lock in
  // setup( IVP ) only, so the nested setup() ran unserialised and a multi-threaded veval of an
  // FFDAESLV raced -- fine at MAXTHREAD=1, throwing above it, where the same sweep over an
  // FFODESLV was fine (reported 2026-10-24).
  std::lock_guard<std::recursive_mutex> dag_lock_( dag_mutex() );   // see FFModel::dag_mutex()
  _uid_reset();                    // another setup: another content for the DAG operations (BASE_DE::uid)
  if( !_molSetupRunning ){
    _mol.reset();  _molDag.reset();  _molXc.clear();  _molParam.clear();
    if( distributed_in_space() ) return _setup_mol();                // the method of lines
  }
  auto _tick = std::chrono::steady_clock::now();
  auto _lap = [&]( char const* what ){
    if( options.DISPLAY_LEVEL >= 2 ){
      auto now = std::chrono::steady_clock::now();
      std::cerr << "DAESLV_IDAS::setup [timing] " << std::left << std::setw(30) << what << std::right
                << std::fixed << std::setprecision(2) << std::setw(10)
                << std::chrono::duration<double,std::milli>( now - _tick ).count() << " ms\n";
      _tick = now;
    }
  };
  if( !_lift_nonlinear_outputs() ) return false;                 // nonlinear outputs into hidden states, before the model sets up
  if( !FFModel::setup() ){ _extractError = "FFModel::setup() failed"; return false; }
  _lap( "FFModel::setup" );
  if( !_extract_dae() ) return false;
  _lap( "extract_dae" );
  _nres = n_residual();
  // the sensitivity directions, from the registered controls -- as ODESLV resolves them after its own
  // extraction.  The FF operations check sensitivity_index().size() against n_control_dof().
  if( !_resolve_sensitivity_index() ) return false;
  _lap( "resolve_sensitivity_index" );

  if( !_build_plans() ) return false;
  _lap( "build_plans" );
  _vInpLvl.clear();
  for( auto const& [ name, levels ] : _mInpLevels )
    for( auto const& lv : levels ) _vInpLvl.push_back( lv );
  _vIC.assign( _mIC[0].size(), FFVar() );
  _dag->insert( FFModel::_dag, _mIC[0].size(), const_cast<FFVar*>( _mIC[0].data() ), _vIC.data() );
  _dX.assign( _nx, 0. );
  _dX0.assign( _nx, 0. );
  _dXP0.assign( _nx, 0. );
  registration();
  _lap( "registration (+InpLvl)" );
  return true;
}

//! Accumulate the function terms of stage time @p k on one side -- tau_k^- (the end of stage k-1), or tau_k^+ with
//! @p plus (the start of stage k, after the stop).  The eval ADDS (the trailing unit scalar), because a function can
//! take contributions at several stage times and on both sides of one -- a distributed output has one per stage.
inline
void
DAESLV_IDAS::_eval_fct
( size_t const k, double const t, double const* y, double const* q,
  std::vector< std::vector<double> > const& sfct, std::vector< std::vector<double> > const& sqfct, bool const plus )
{
  auto const& F  = plus? _vFCTp: _vFCT;
  auto const& Jv = plus? _vFJacP: _vFJac;
  auto const& rJ = plus? _rFJp: _rFJ;
  auto const& cJ = plus? _cFJp: _cFJ;
  if( !_nf || k >= F.size() || F[k].empty() ) return;
  _dFVAR[0] = t;
  for( size_t i = 0; i < _nx; ++i ) _dFVAR[1+i] = y[i];
  for( size_t i = 0; i < _nq; ++i ) _dFVAR[1+_nx+i] = q? q[i]: 0.;
  for( size_t j = 0; j < _np; ++j ) _dFVAR[1+_nx+_nq+j] = _dVAR[ 1 + 2*_nx + j ];
  for( size_t j = 0; j < _nc; ++j ) _dFVAR[1+_nx+_nq+_np+j] = _dVAR[ 1 + 2*_nx + _np + j ];
  static double const one = 1.;
  { std::vector<size_t> const ln{ _vFVAR.size() };  std::vector<FFVar const*> const lp{ _vFVAR.data() };  std::vector<double const*> const lv{ _dFVAR.data() };
    _dag->eval( _fctEv[plus][k].opF, _ndxFVAR, _dWRKfct, (unsigned)_nf, F[k].data(), _dF.data(), ln, lp, lv, &one ); }

  // ... and the GRADIENT, by the same accumulation: df/dp_j = df/dx . s_j + df/dq . sq_j + df/dp_j, over the directions
  if( _fsa && _nsen && k < Jv.size() && !Jv[k].empty() ){
    std::vector<double> const& dj = _fct_jac_vals( k, plus );
    for( size_t e = 0; e < dj.size(); ++e ){
      size_t const r = (size_t)rJ[k][e], c = (size_t)cJ[k][e];
      if( r >= _nf ) continue;
      for( size_t j = 0; j < _nsen; ++j ){                               // j a DIRECTION, of parameter _ndxSEN[j]
        double w = 0.;
        if( c < _nx )                 w = ( j < sfct.size() && c < sfct[j].size() )? sfct[j][c]: 0.;
        else if( c < _nx + _nq )      w = ( j < sqfct.size() && (c-_nx) < sqfct[j].size() )? sqfct[j][c-_nx]: 0.;
        else if( c - _nx - _nq == _ndxSEN[j] ) w = 1.;
        _dFGrad[ r*_nsen + j ] += dj[e] * w;
      }
    }
  }
}

//! df/d(x,q,p) of the terms of stage time @p k on side @p plus, at the state @p y: the quadratures as recorded there
//! (_qk, continuous across a stop), the parameters and constants as in the solve.
inline
std::vector<double> const&
DAESLV_IDAS::_fct_jac
( size_t const k, bool const plus, double const* y )
{
  _dFVAR[0] = k < _dT.size()? _dT[k]: _dT.back();
  for( size_t i = 0; i < _nx; ++i ) _dFVAR[1+i] = y[i];
  for( size_t m = 0; m < _nq; ++m ) _dFVAR[1+_nx+m] = k < _qk.size() && m < _qk[k].size()? _qk[k][m]: 0.;
  for( size_t j = 0; j < _np; ++j ) _dFVAR[1+_nx+_nq+j] = _dVAR[ 1 + 2*_nx + j ];
  for( size_t j = 0; j < _nc; ++j ) _dFVAR[1+_nx+_nq+_np+j] = _dVAR[ 1 + 2*_nx + _np + j ];
  return _fct_jac_vals( k, plus );
}

inline
std::vector<double> const&
DAESLV_IDAS::_fct_jac_vals
( size_t const k, bool const plus )
{
  static std::vector<double> const none;
  auto const& Jv = plus? _vFJacP: _vFJac;
  if( k >= Jv.size() || Jv[k].empty() ) return none;
  t_FctEval& E = _fctEv[plus][k];
  if( E.jac.size() == Jv[k].size() && E.at == _dFVAR ) return E.jac;   // every backward problem asks at the same point
  E.jac.assign( Jv[k].size(), 0. );
  std::vector<size_t> const ln{ _vFVAR.size() };  std::vector<FFVar const*> const lp{ _vFVAR.data() };  std::vector<double const*> const lv{ _dFVAR.data() };
  _dag->eval( E.opJ, _ndxFVAR, _dWRKfct, (unsigned)Jv[k].size(), Jv[k].data(), E.jac.data(), ln, lp, lv );
  E.at = _dFVAR;
  return E.jac;
}

inline
void
DAESLV_IDAS::_eval_rows
( double const t, double const* y, double const* yp )
{
  // Memo: with several backward problems registered, IDAS calls each one's residual at the SAME
  // (t, y, y') in turn, and every call re-evaluated the forward Jacobians -- six problems, six
  // identical evaluations per step, which is where the adjoint's cost went after the sweep was made
  // simultaneous (measured 2026-10-24: 3.6x at nf=6, against ODESLV's 2.1x).  Skip when nothing has
  // changed since the last evaluation; the stage tag is part of the key because _build_rows() changes
  // what the rows mean without touching (t, y, y').
  if( _evalMemoValid && _evalMemoFull && _evalMemoT == t && _evalMemoStage == _evalStageTag
      && std::equal( _evalMemoY.begin(), _evalMemoY.end(), y )
      && std::equal( _evalMemoYp.begin(), _evalMemoYp.end(), yp ) )
    return;
  _evalMemoT = t;  _evalMemoStage = _evalStageTag;
  _evalMemoY.assign( y, y + _nx );  _evalMemoYp.assign( yp, yp + _nx );
  _evalMemoValid = true;

  _dVAR[0] = t;
  for( size_t i = 0; i < _nx; ++i ) _dVAR[1+i] = y[i];
  for( size_t i = 0; i < _nx; ++i ) _dVAR[1+_nx+i] = yp[i];
  { std::vector<size_t> const ln{ _vVAR.size() };  std::vector<FFVar const*> const lp{ _vVAR.data() };  std::vector<double const*> const lv{ _dVAR.data() };
    _dag->eval( _opEVAL, _ndxEVAL, _dWRK, (unsigned)_vEVAL.size(), _vEVAL.data(), _dEVAL.data(), ln, lp, lv ); }
  _evalMemoFull = true;
}

inline
void
DAESLV_IDAS::_eval_residual
( double const t, double const* y, double const* yp )
{
  // The RESIDUAL alone.  _eval_rows evaluates one combined vector -- the residual rows followed by every
  // entry of dF/dy, dF/dy', dF/dp and the output Jacobians -- and IDRES__ called it on every residual
  // evaluation, so each of IDAS's ~850 residual calls at 4800 states also computed ~25,000 Jacobian
  // entries that IDAS asked for 46 times.  That was the whole of the staggering gap to CVODES in
  // DAESLV_scaling (2026-10-25): 106 s against 0.6 s at 9600 states, and KLU barely helping because the
  // cost was never in the factorisation.  The ODE path evaluates its RHS alone and its Jacobian only in
  // the Jacobian callback; this is the same split.  Shares the memo, so a Jacobian call right after a
  // residual call at the same point -- the usual order -- costs one full evaluation, not two.
  if( _evalMemoValid && _evalMemoT == t && _evalMemoStage == _evalStageTag
      && std::equal( _evalMemoY.begin(), _evalMemoY.end(), y )
      && std::equal( _evalMemoYp.begin(), _evalMemoYp.end(), yp ) )
    return;                                     // full or residual-only, the rows are already in _dEVAL
  _evalMemoT = t;  _evalMemoStage = _evalStageTag;
  _evalMemoY.assign( y, y + _nx );  _evalMemoYp.assign( yp, yp + _nx );
  _evalMemoValid = true;  _evalMemoFull = false;
  _dVAR[0] = t;
  for( size_t i = 0; i < _nx; ++i ) _dVAR[1+i] = y[i];
  for( size_t i = 0; i < _nx; ++i ) _dVAR[1+_nx+i] = yp[i];
  { std::vector<size_t> const ln{ _vVAR.size() };  std::vector<FFVar const*> const lp{ _vVAR.data() };  std::vector<double const*> const lv{ _dVAR.data() };
    _dag->eval( _opRES, _ndxRES, _dWRKres, (unsigned)_nres, _vEVAL.data(), _dEVAL.data(), ln, lp, lv ); }
}

inline
int
DAESLV_IDAS::IDRES__
( sunrealtype tt, N_Vector yy, N_Vector yp, N_Vector rr, void* )
{
  sunrealtype const* y  = N_VGetArrayPointer( yy );
  sunrealtype const* dy = N_VGetArrayPointer( yp );
  sunrealtype*       r  = N_VGetArrayPointer( rr );
  _eval_residual( tt, y, dy );
  for( size_t k = 0; k < _nres; ++k ) r[k] = _dEVAL[k];
  ++stats.numRES;
  return 0;
}

inline
DAESLV_IDAS::STATUS
DAESLV_IDAS::solve
( std::vector<double> const& p, std::vector<double> const& c, std::ostream& os )
{
  if( _vEVAL.empty() ){ _extractError = "solve() before a successful setup()"; return FATAL; }
  if( p.size() != _np ){
    _extractError = std::to_string( p.size() ) + " parameter value(s) for " + std::to_string( _np )
                  + " parameter(s)";
    return FATAL;
  }
  if( c.size() != _nc ){
    _extractError = std::to_string( c.size() ) + " constant value(s) for " + std::to_string( _nc );
    return FATAL;
  }
  for( size_t j = 0; j < _np; ++j ) _dVAR[ 1 + 2*_nx + j ] = p[j];
  for( size_t j = 0; j < _nc; ++j ) _dVAR[ 1 + 2*_nx + _np + j ] = c[j];
  _dIcCst.assign( c.begin(), c.begin() + _nc );   // the IC system is evaluated in its own graph
  _xk.clear();  _xk.reserve( _ns + 1 );

  // Initial values: the INITIAL rows, which may depend on the parameters AND on the states -- a
  // materialised hidden constraint becomes ic[i] = -R/L with R carrying other states.  Seed from the
  // declared references first, so the result does not depend on what the previous call left in _dVAR.
  std::vector<double> y0( _nx, 0. );
  // Stage 0's rows are built by setup(), but the stage loop leaves them at the LAST stage, so a second
  // solve() on the same object started stage 0 with the previous run's final input levels -- measured at
  // 3.4e-02 on an 8-element model, reproducibly.  Rebuilt HERE, before the IDAS memory and its linear
  // solver are sized from the rows, not after.  Invisible to a single-stage model, which is why the
  // idempotence check in DAESLV_test1 passed throughout: with one stage the rows never change.
  if( _mMASS.size() > 1 && !_build_rows( 0 ) ){ _extractError = "_build_rows(0)"; return FAILURE; }

  _dVAR[0] = _dT[0];
  { // _classification_reference() is the canonical reference point and is VIRTUAL -- OCFESLV overrides it
    // to sample the collocated field -- so take the seed from it rather than re-deriving one here.
    std::vector<double> sref, iref, cref, dref;
    _classification_reference( sref, iref, cref, dref );
    for( size_t i = 0; i < _nx; ++i ){ _dVAR[1+i] = i < sref.size()? sref[i]: 0.; _dVAR[1+_nx+i] = 0.; } }
  // The DIVIDED form is only usable where each INITIAL row is affine in the state it pins AND free of
  // derivatives: _split_in leaves anything else in the remainder, so ic[x] can carry z and dx/dt and
  // cannot be evaluated at all.  With a solve available the divided form is not needed -- the reference
  // seed goes straight to solve_ic, which takes the rows as they are.
  for( size_t i = 0; i < _nx; ++i ) y0[i] = _dVAR[1+i];      // the reference seed, already in _dVAR

  // The seed is only a SEED: solve_ic() resolves the INITIAL rows together with the interior rows at t0, which is
  // what rows implicit in each other need -- one evaluation cannot resolve them, and _mIC's divided form cannot
  // even represent them.  It yields y(t0) AND y'(t0) from the one solve; IDAS starts from that pair.
  {
    for( size_t i = 0; i < _nx; ++i ) _dVAR[1+i] = y0[i];
    std::vector<double> yv, ypv;
    BASE_KINSOL::Report const r = solve_ic( yv, ypv );
    if( r.status == BASE_KINSOL::FAILED ){ _extractError = "initial-condition solve: " + r.message; return FAILURE; }
    if( r.status == BASE_KINSOL::RANK_DEFICIENT )
      os << "DAESLV_IDAS ** " << r.message << std::endl;   // a warning: the point is usable, just inexact
    y0 = yv;
    _dXP0 = ypv;
    ++_numIC0;                                   // counted in stats.numIC below
    // a declared INITIAL row the high-index reduction set aside as IMPLIED by its materialised hidden constraints
    // (FFModel::initial_set_aside): the hidden constraints hold at the consistent point, so check the declared value
    // against it and say so when it is contradicted -- as OCFESLV does after its solve (8 Nov 2026)
    if( !_mol && !initial_set_aside().empty() && !_dT.empty() && options.DISPLAY_LEVEL >= 1 ) try{
      FFGraph* mdag = FFModel::_dag;                               // the rows and _mX live in the MODEL's DAG, not BASE_DE's
      for( auto const& e : initial_set_aside() ){
        auto sg = mdag->subgraph( 1, &e.var );
        std::vector<FFVar> vars;  std::vector<double> vals;  bool ok = true;
        for( auto const* v : sg.v_indep ){
          if( !v ) continue;
          if( _evolution_dom_set && v->id() == _evolution_dom_var.id() ){ vars.push_back( *v );  vals.push_back( _dT[0] );  continue; }
          size_t k = 0;  for( ; k < _mX.size(); ++k ) if( _mX[k].id() == v->id() ) break;
          if( k < _mX.size() && k < y0.size() ){ vars.push_back( *v );  vals.push_back( y0[k] );  continue; }
          ok = false;  break;                                        // a parameter or constant: not checked here
        }
        if( !ok ) continue;
        std::vector<double> r( 1, 0. );
        mdag->eval( std::vector<FFVar>{ e.var }, r, vars, vals );
        if( std::fabs( r[0] ) > 1e-6 )
          os << "DAESLV_IDAS ** a declared initial condition set aside by the high-index reduction is NOT consistent with its"
                " hidden constraints: |0 = " << _expr_text( mdag, e.var ) << "| = " << std::fabs( r[0] ) << " at the initial point"
                " -- the hidden constraints hold there, the declared value does not" << std::endl;
      }
    }
    catch( ... ){}                                                 // a diagnostic: never fails the solve
    // a model distributed in space: an INITIAL row at an algebraic node was set aside (the node is held by its
    // boundary row), so the consistent point may differ from the declared profile there -- say by how much
    if( _mol && !_dT.empty() ){
      double const defect = _mol->initial_consistency_defect( _dT[0], y0.data() );
      double scale = 1.;  for( double v : y0 ) scale = std::max( scale, std::fabs( v ) );
      if( defect > 1e-6 * scale && options.DISPLAY_LEVEL >= 1 )
        os << "DAESLV_IDAS ** the consistent initialisation moved a node held by a boundary or algebraic row by "
           << defect << " from its declared initial value: the declared profile is not consistent with that row there"
           << " (or the row has several roots)" << std::endl;
    }
  }

  _init_stats( stats );
  stats.numIC += _numIC0;  _numIC0 = 0;
  SUNContext ctx = nullptr;
  if( SUNContext_Create( SUN_COMM_NULL, &ctx ) < 0 ){ _extractError = "SUNContext_Create failed"; return FATAL; }
  N_Vector yy = N_VNew_Serial( (sunindextype)_nx, ctx );
  N_Vector yp = N_VNew_Serial( (sunindextype)_nx, ctx );
  N_Vector id = N_VNew_Serial( (sunindextype)_nx, ctx );
  for( size_t i = 0; i < _nx; ++i ){
    N_VGetArrayPointer( yy )[i] = y0[i];
    N_VGetArrayPointer( yp )[i] = _dXP0[i];     // KINSOL's y'(t0), from the same solve as y(t0) (it was 0 until 5 Nov 2026)
    N_VGetArrayPointer( id )[i] = _mID[i];
  }

  bool ok = true;
  std::string why;
  N_Vector Nq = nullptr;                       // the quadrature vector, null when the model has none
  N_Vector* yS = nullptr; N_Vector* ypS = nullptr;   // the sensitivity vectors, null without FSA
  N_Vector* yQS = nullptr;                           // and the quadrature sensitivities
  void* mem = IDACreate( ctx );
  // mirrors ODESLV_CVODES's switch, minus DIAG, which IDAS does not have
#if !defined( CRONOS__WITH_KLU )
  if( options.SOLVE.LINSOL == BASE_IDAS::Options::SPARSE ){
    std::cerr << "DAESLV_IDAS ** LINSOL = SPARSE requires KLU, which this build does not include"
              << "; choose DENSE or DENSEDQ, or use a build with KLU" << std::endl;
    // this branch runs BEFORE the sensitivity arrays are cloned, so only the base vectors exist
    N_VDestroy( yy ); N_VDestroy( yp ); N_VDestroy( id ); if( Nq ) N_VDestroy( Nq );
    IDAFree( &mem ); SUNContext_Free( &ctx );
    _extractError = "LINSOL = SPARSE without KLU";
    return FATAL;
  }
#endif
  SUNMatrix A = nullptr;
  SUNLinearSolver LS = nullptr;
#if defined( CRONOS__WITH_KLU )
  if( options.SOLVE.LINSOL == BASE_IDAS::Options::SPARSE ){
    A  = SUNSparseMatrix( (sunindextype)_nx, (sunindextype)_nx, (sunindextype)_nnzjacmax, CSC_MAT, ctx );
    LS = SUNLinSol_KLU( yy, A, ctx );
  }
  else
#endif
  {
    A  = SUNDenseMatrix( (sunindextype)_nx, (sunindextype)_nx, ctx );
    LS = SUNLinSol_Dense( yy, A, ctx );
  }
  _sun_mat = A; _sun_ls = LS;
  reregistration();
  do{
    if( IDAInit( mem, MC_IDRES__, _dT[0], yy, yp ) != IDA_SUCCESS ){ ok = false; why = "IDAInit"; break; }
    IDASStolerances( mem, options.SOLVE.RTOL, options.SOLVE.ATOL );

    // Forward sensitivities.  yS0/ypS0 come from ic_sens(), which solved
    //     ( dF/dz ) . ( dz/dp ) = - dF/dp
    // against the Jacobian the state IC solve had just factorised -- so the sensitivity initial data
    // is the derivative OF the initial data, not of some other object that resembles it.
    // ONE system per sensitivity DIRECTION (BASE_DE::sensitivity_index(): the registered controls' DOFs, in the
    // control vector's order; every parameter where none is registered), not per parameter: ic_sens answers for
    // every parameter, and direction j takes the row of its own, _ndxSEN[j].
    if( _fsa && _nsen ){
      _dirOfPar.assign( _np, -1 );
      for( size_t j = 0; j < _nsen; ++j ) if( _ndxSEN[j] < _np ) _dirOfPar[ _ndxSEN[j] ] = (int)j;
      std::vector< std::vector<double> > dxdp, ddxdp;
      if( !ic_sens( dxdp, ddxdp ) ){ ok = false; why = "ic_sens for the sensitivity initial data"; break; }
      yS  = N_VCloneVectorArray( (int)_nsen, yy );
      ypS = N_VCloneVectorArray( (int)_nsen, yp );
      if( !yS || !ypS ){ ok = false; why = "N_VCloneVectorArray"; break; }
      for( size_t j = 0; j < _nsen; ++j )
        for( size_t i = 0; i < _nx; ++i ){
          N_VGetArrayPointer( yS[j]  )[i] = _ndxSEN[j] < dxdp.size()?  dxdp[ _ndxSEN[j] ][i]:  0.;
          N_VGetArrayPointer( ypS[j] )[i] = _ndxSEN[j] < ddxdp.size()? ddxdp[ _ndxSEN[j] ][i]: 0.;
        }
      int const ism = ( options.SOLVE.FSACORR == BASE_IDAS::Options::SIMULTANEOUS )? IDA_SIMULTANEOUS: IDA_STAGGERED;
      if( IDASensInit( mem, (int)_nsen, ism, MC_IDRESF__, yS, ypS ) != IDA_SUCCESS ){
        ok = false; why = "IDASensInit"; break; }
      if( IDASensEEtolerances( mem ) != IDA_SUCCESS ){ ok = false; why = "IDASensEEtolerances"; break; }
      IDASetSensErrCon( mem, options.SOLVE.FSAERR );
    }

    // Quadratures, mirroring ODESLV's CVodeQuad* block.  Ordering is deliberate and was measured, not
    // assumed: IDAQuadInit AFTER IDAInit and the tolerances, and the ReInit at a restart AFTER
    // IDAReInit, because both allocate against the memory the preceding call sized.
    if( _nq ){
      Nq = N_VNew_Serial( (sunindextype)_nq, ctx );
      for( size_t i = 0; i < _nq; ++i ) N_VGetArrayPointer( Nq )[i] = 0.;
      if( IDAQuadInit( mem, MC_IDQUAD__, Nq ) != IDA_SUCCESS ){ ok = false; why = "IDAQuadInit"; break; }
      IDASetQuadErrCon( mem, options.SOLVE.QERR );
      if( options.SOLVE.QERR
       && IDAQuadSStolerances( mem, options.SOLVE.RTOL, options.SOLVE.ATOL ) != IDA_SUCCESS ){
        ok = false; why = "IDAQuadSStolerances"; break; }
      // Quadrature SENSITIVITIES, after IDASensInit (which allocated the sensitivity vectors this
      // reads) and after IDAQuadInit (which sized the quadrature this differentiates).  The same
      // ordering rule as everywhere else here: init against the memory the preceding call sized.
      if( _fsa && _nsen ){
        yQS = N_VCloneVectorArray( (int)_nsen, Nq );
        if( !yQS ){ ok = false; why = "N_VCloneVectorArray for the quadrature sensitivities"; break; }
        for( size_t j = 0; j < _nsen; ++j ) N_VConst( 0., yQS[j] );
        if( IDAQuadSensInit( mem, MC_IDQUADF__, yQS ) != IDA_SUCCESS ){
          ok = false; why = "IDAQuadSensInit"; break; }
        IDASetQuadSensErrCon( mem, options.SOLVE.QERRS );
        if( options.SOLVE.QERRS && IDAQuadSensEEtolerances( mem ) != IDA_SUCCESS ){
          ok = false; why = "IDAQuadSensEEtolerances"; break; }
      }
    }
    if( IDASetLinearSolver( mem, LS, A ) != IDA_SUCCESS ){ ok = false; why = "IDASetLinearSolver"; break; }
    IDASetId( mem, id );
    if( options.SOLVE.LINSOL != BASE_IDAS::Options::DENSEDQ )
      IDASetJacFn( mem, MC_IDJAC__ );         // analytic; DENSEDQ leaves IDAS its difference quotient
    // A dummy derivative is a derivative -- dv stands for v', an acceleration -- and the local-error
    // estimate BDF's predictor gives for it is meaningless, so with the dummies in the error test the
    // step collapses: 1749 steps on the index-3 pendulum against 179 with algebraics excluded, and the
    // forward sensitivities stalled outright (DAESLV_dummy, 2026-10-25).  IDAS offers only the global
    // switch; a model that minted dummies gets it regardless of the option.
    bool const suppress = options.SOLVE.SUPPRESSALG || !dummy_derivatives().empty();
    if( suppress && !options.SOLVE.SUPPRESSALG && options.DISPLAY_LEVEL >= 1 )
      std::cerr << "DAESLV_IDAS ** algebraic states excluded from the error test: the model carries "
                << dummy_derivatives().size() << " dummy derivative(s)\n";
    IDASetSuppressAlg( mem, suppress );
    IDASetMaxOrd( mem, options.SOLVE.MAXORD );
    if( options.SOLVE.NMAX ) IDASetMaxNumSteps( mem, (long)options.SOLVE.NMAX );
    if( options.SOLVE.HMAX > 0. ) IDASetMaxStep( mem, options.SOLVE.HMAX );
    if( options.SOLVE.H0 > 0. ) IDASetInitStep( mem, options.SOLVE.H0 );
    for( size_t i = 0; i < _nx; ++i ){
      _dX0[i]  = N_VGetArrayPointer( yy )[i];
      _dXP0[i] = N_VGetArrayPointer( yp )[i];
    }
    if( options.OUTPUT.RESRECORD ){
    }
    _xk.push_back( _dX0 );                       // the initial point, as ODESLV_CVODES records it
    // clear only what THIS solve refills: ODESLV keeps the three records separate, so a solve_asens
    // does not discard what solve_fsens recorded.  Clearing all three on every call is what
    // check_daeslv caught -- no C++ driver reads two kinds from one solver.
    results_solve.clear();
    if( _fsa ) results_fsens.clear();
    if( _asa ) results_asens.clear();
    bool const rec = options.OUTPUT.RESRECORD;     // opt-in, as in ODESLV: recording costs a copy
    if( rec && ( _fsa || _asa ) ){ results_fsens.resize( _nsen );  results_asens.resize( _nf ); }
    _xpk.clear();  _xpk.push_back( _dXP0 );
    _xplus.assign( _ns, std::vector<double>() );  _xpplus.assign( _ns, std::vector<double>() );
    _qk.clear();  _qk.push_back( std::vector<double>( _nq, 0. ) );   // quadratures start at zero
    _sk.clear();  _qpk.clear();
    if( _fsa && yS ){
      std::vector< std::vector<double> > s0( _nsen, std::vector<double>( _nx, 0. ) );
      for( size_t j = 0; j < _nsen; ++j )
        for( size_t i = 0; i < _nx; ++i ) s0[j][i] = N_VGetArrayPointer( yS[j] )[i];
      _sk.push_back( s0 );
      if( rec ) for( size_t j = 0; j < _nsen; ++j )
        results_fsens[j].push_back( Results( _dT[0], _nx, s0[j].data(),
                                             _nq, yQS? N_VGetArrayPointer( yQS[j] ): nullptr ) );
    }
    if( rec ) results_solve.push_back( Results( _dT[0], _nx, _dX0.data(), _nq, _qk.back().data() ) );
    if( options.SOLVE.VERBOSE ){
      _print_stage( _dT[0], _nx, _dX0.data(), " x", os );
      if( _nq ) _print_stage( _dT[0], _nq, _qk.back().data(), " q", os );
    }
    _dF.assign( _nf, 0. );                                           // the function accumulator
    _dFGrad.assign( _nf * _nsen, 0. );
    { std::vector< std::vector<double> > s0, sq0;
      if( _fsa && yS ){
        s0.assign( _nsen, std::vector<double>( _nx, 0. ) );
        for( size_t j = 0; j < _nsen; ++j )
          for( size_t i = 0; i < _nx; ++i ) s0[j][i] = N_VGetArrayPointer( yS[j] )[i];
        sq0.assign( _nsen, std::vector<double>( _nq, 0. ) );            // quadratures start at zero
      }
      _eval_fct( 0, _dT[0], _dX0.data(), _qk.back().data(), s0, sq0 ); }   // the t0 contribution

    // The rows differ stage by stage exactly when an input is time-varying -- _mMASS then holds _ns
    // entries rather than one.  At such a boundary the BDF history describes a problem that no longer
    // exists (ODESLV's _stage_restart rule), AND, unlike an ODE, the state itself is no longer
    // consistent: the DIFFERENTIAL components carry over, but the ALGEBRAIC ones are whatever the new
    // constraints say and generally JUMP.  So the restart is a consistent initialisation (restart_ic, the
    // stop system) followed by IDAReInit -- it holds the differential components and re-solves the algebraic ones and the
    // derivatives -- the split the id vector already carries.  Merely re-initialising would resume from
    // an inconsistent point, and with SUPPRESSALG on that first step can look plausible rather than fail.
    // A stop exists wherever the rows change OR a transition was declared: without the second clause a
    // jump on a model with no time-varying input was never applied, the loop never restarting there.
    // ASA is armed BEFORE any step: IDAAdjInit'd memory must be driven by IDASolveF, never by a plain
    // IDASolve.  Multi-stage backward solving mirrors ODESLV's per-stage scheme -- re-integrate each
    // stage forward on its own checkpoints, then adjoin across it -- and is NOT done yet, so a model
    // with more than one stage is REFUSED rather than silently given the last stage's adjoint.
    bool const restarts = ( _mMASS.size() > 1 ) || !var_transition().empty();

    // ASA is armed BEFORE any step: IDAAdjInit'd memory must be driven by IDASolveF, never by a plain
    // IDASolve.  The restriction is RESTARTS, not stages: a stage boundary that neither changes the
    // rows nor carries a transition is not reinitialised, so the forward sweep runs continuously and
    // IDASolveF checkpoints the whole horizon -- the backward solve crosses it with nothing to do.
    // Where the forward DOES reinitialise, the checkpoints do not span the boundary and the backward
    // sweep must go stage by stage, re-integrating each on its own checkpoints as ODESLV does, with
    // the stop transpose applied between them.  That is not written, so it is REFUSED.
    if( _asa ){
      // Which kind of output is this?  Its own Jacobian says: a column in the QUADRATURE block makes it
      // an integral (a running g_y term, lambda(T) = 0); a column in the STATE block at the final stage
      // time makes it a point value (no running term, lambda(T) seeded from df/dx there).  Detected
      // rather than declared, so a caller cannot mislabel it.
      // Classify EVERY registered output -- its quadrature, its terminal part, its seed vector --
      // not only problem 0; each problem's fields are its own.
      for( _asaCur = 0; _asaCur < _asaP.size() && ok; ++_asaCur ){
        _asaQ_() = (size_t)-1;  _asaHx_().assign( _nx, 0. );
        if( _asaF_() >= _nf ){ ok = false; why = "solve_asens: no such output"; continue; }
        // An output that reads neither a state nor a quadrature -- an input's value at a time, say -- has a zero
        // costate: its whole gradient is the direct term df/dp (below, after the sweep), as for ODESLV.  The terms
        // on the PLUS side of a stage time are interior, so they arrive as impulses like the other interior ones.
        { bool anyT = false;
          size_t const kT = _vFCT.empty()? 0: _vFCT.size()-1;
          for( size_t k = 0; k < _rFJ.size(); ++k )
            for( size_t e = 0; e < _rFJ[k].size(); ++e ){
              if( (size_t)_rFJ[k][e] != _asaF_() ) continue;
              size_t const col = (size_t)_cFJ[k][e];
              if( col >= _nx && col < _nx + _nq ){ _asaQ_() = col - _nx; _asaWqCol_() = k; }
              else if( col < _nx && k == kT ) anyT = true;
            }
          _asaHasX_() = anyT;      // the TERMINAL seed; interior terms arrive as impulses in the sweep
        }
      }
      _asaCur = 0;
      if( !ok ) break;
      if( IDAAdjInit( mem, (int)options.SOLVE.ASACHKPT, (int)options.SOLVE.ASAINTERP ) != IDA_SUCCESS ){
        ok = false; why = "IDAAdjInit"; break; }
    }
    for( size_t sg = 0; sg < _ns && ok; ++sg ){
      double const ta = _dT[sg], tb = _dT[sg+1];
      if( sg && restarts ){
        if( !_build_rows( sg ) ){ ok = false; why = "_build_rows"; break; }
        if( IDAReInit( mem, ta, yy, yp ) != IDA_SUCCESS ){ ok = false; why = "IDAReInit"; break; }
#if defined( CRONOS__WITH_KLU )
        // the stage's rows changed, so the Jacobian's nonzero count or structure may have too: force a new
        // SYMBOLIC and numeric factorization, exactly as ODESLV_CVODES does at its own restarts
        if( options.SOLVE.LINSOL == BASE_IDAS::Options::SPARSE
         && SUNLinSol_KLUReInit( _sun_ls, _sun_mat, (sunindextype)_nnzjacmax, 2 ) ){
          ok = false; why = "SUNLinSol_KLUReInit"; break;
        }
#endif
        {
          // A stage boundary is a consistent initialisation: the stage's rows together with CONTINUITY on
          // the differential states, the left state as data.  Same solve as t0 (plan §3.13), and it reports
          // WHY it failed -- a degenerate configuration is named, not just flagged.
          std::vector<double> const xL( N_VGetArrayPointer( yy ), N_VGetArrayPointer( yy ) + _nx );
          std::vector<double> xp, dxp, par( _np, 0. );
          for( size_t j = 0; j < _np; ++j ) par[j] = _dVAR[ 1 + 2*_nx + j ];
          std::vector<double> const dxL( N_VGetArrayPointer( yp ), N_VGetArrayPointer( yp ) + _nx );
          if( _fsa && yS ){        // (s^-, s'^-): the jump law reads x^-, so its sensitivity reads s^-
            // (the stop system reads them per PARAMETER: the directions' rows; the others are not carried, nor read)
            std::vector< std::vector<double> > sL( _np, std::vector<double>( _nx, 0. ) ),
                                               sdL( _np, std::vector<double>( _nx, 0. ) );
            for( size_t j = 0; j < _nsen; ++j )
              for( size_t i = 0; i < _nx; ++i ){
                sL[ _ndxSEN[j] ][i]  = N_VGetArrayPointer( yS[j]  )[i];
                sdL[ _ndxSEN[j] ][i] = N_VGetArrayPointer( ypS[j] )[i];
              }
            set_ic_left_sens( sL, sdL );
          }
          BASE_KINSOL::Report const R = restart_ic( ta, xL, xp, dxp, _ic_knobs(), par, dxL );
          _xplus[sg] = xp;  _xpplus[sg] = dxp;
          if( R.status == BASE_KINSOL::FAILED ){ ok = false; why = "restart_ic: " + R.message; break; }
          if( R.status == BASE_KINSOL::RANK_DEFICIENT )
            os << "DAESLV_IDAS ** at the stage boundary: " << R.message << std::endl;
          for( size_t i = 0; i < _nx; ++i ){
            N_VGetArrayPointer( yy )[i] = xp[i];
            N_VGetArrayPointer( yp )[i] = dxp[i];
          }
          if( IDAReInit( mem, ta, yy, yp ) != IDA_SUCCESS ){ ok = false; why = "IDAReInit after restart_ic"; break; }
          ++stats.numIC;
          // The sensitivities are reinitialised from the SAME stop system the state just used, by the
          // same linear solve: ic_sens() linearises about whatever restart_ic() converged to, so the
          // closing rows that applied there -- continuity, or a declared jump -- apply to s and s'
          // too, with no separate derivation of the jump law.  Carrying BOTH s^- and s'^- is what
          // plan 3.13 requires, and the stop system has both because dx/dt is one of its unknowns.
          if( _fsa && yS ){
            std::vector< std::vector<double> > dxdp, ddxdp;
            if( !ic_sens( dxdp, ddxdp ) ){ ok = false; why = "ic_sens at the stop"; break; }
            for( size_t j = 0; j < _nsen; ++j )
              for( size_t i = 0; i < _nx; ++i ){
                N_VGetArrayPointer( yS[j]  )[i] = _ndxSEN[j] < dxdp.size()?  dxdp[ _ndxSEN[j] ][i]:  0.;
                N_VGetArrayPointer( ypS[j] )[i] = _ndxSEN[j] < ddxdp.size()? ddxdp[ _ndxSEN[j] ][i]: 0.;
              }
            int const ism2 = ( options.SOLVE.FSACORR == BASE_IDAS::Options::SIMULTANEOUS )? IDA_SIMULTANEOUS: IDA_STAGGERED;
            if( IDASensReInit( mem, ism2, yS, ypS ) != IDA_SUCCESS ){ ok = false; why = "IDASensReInit"; break; }
          }
        }
      }
      // The quadrature ACCUMULATES over the whole horizon: an integral over the evolution direction is its value at
      // the end (extraction puts one term, at the final stage).  It is never reset at a stage boundary.  Where the
      // states restart (IDAReInit above), IDAS's history starts afresh, so the quadrature -- and its sensitivity --
      // are re-initialised there WITH THEIR CURRENT VALUES; elsewhere IDAS simply carries on.  (Until 4 Nov 2026 it
      // was zeroed at every stage, a residue of the retired description path's per-stage quadrature terms: without a
      // state restart that left IDAS's quadrature history inconsistent with the zeroed value, and the next step's
      // error test failed once the integrand was large against ATOL -- an integrand of 10 at ATOL 1e-12.)
      if( ok && _nq && sg && restarts ){
        double tq = ta;
        if( IDAGetQuad( mem, &tq, Nq ) != IDA_SUCCESS ){ ok = false; why = "IDAGetQuad at a restart"; break; }
        if( IDAQuadReInit( mem, Nq ) != IDA_SUCCESS ){ ok = false; why = "IDAQuadReInit"; break; }
        if( _fsa && yQS ){
          double tqs = ta;
          if( IDAGetQuadSens( mem, &tqs, yQS ) != IDA_SUCCESS ){ ok = false; why = "IDAGetQuadSens at a restart"; break; }
          if( IDAQuadSensReInit( mem, yQS ) != IDA_SUCCESS ){ ok = false; why = "IDAQuadSensReInit"; break; }
        }
      }

      // Stop AT the boundary rather than stepping past it and interpolating back, as ODESLV does with
      // CVodeSetStopTime.  Without it IDAS leaves its internal time beyond tb, so zeroing the quadrature
      // at the next stage zeroes it at that later instant and the interval [tb, tn] is lost from the
      // stage increment -- measured as 4.6e-03 on a two-stage model, i.e. as if stage 2 began at 0.4069
      // rather than 0.4.  The state was unaffected, being interpolated back to tb, which is why only the
      // quadrature showed it.
      // The STAGE-START row, at the same t as the previous stage's last: _record writes a blank line
      // when it sees a repeated time, which separates the blocks -- and across a declared jump the two
      // rows ARE the discontinuity, x(tau^-) then x(tau^+).  ODESLV pushes the same pair.
      if( ok && rec && sg ){
        results_solve.push_back( Results( ta, _nx, N_VGetArrayPointer( yy ),
                                          _nq, _nq? N_VGetArrayPointer( Nq ): nullptr ) );
        if( _fsa && yS ){
          sunrealtype ts0 = ta;
          if( IDAGetSens( mem, &ts0, yS ) == IDA_SUCCESS )
            for( size_t j = 0; j < _nsen; ++j )
              results_fsens[j].push_back( Results( ta, _nx, N_VGetArrayPointer( yS[j] ),
                                                   _nq, yQS? N_VGetArrayPointer( yQS[j] ): nullptr ) );
        }
      }

      // The terms read at tau_sg^+ (BASE_DE::_mFCTp): on the state just after the stop -- the stop system's solution
      // where the stage restarted, the continuing state where it did not -- with the sensitivities there, which the
      // same stop system reinitialised.  The quadratures are continuous across a stop.
      if( ok && sg && sg < _vFCTp.size() && !_vFCTp[sg].empty() ){
        std::vector< std::vector<double> > sp, sqp;
        if( _fsa && yS ){
          sp.assign( _nsen, std::vector<double>( _nx, 0. ) );  sqp.assign( _nsen, std::vector<double>( _nq, 0. ) );
          for( size_t j = 0; j < _nsen; ++j ){
            for( size_t i = 0; i < _nx; ++i ) sp[j][i] = N_VGetArrayPointer( yS[j] )[i];
            if( yQS ) for( size_t m = 0; m < _nq; ++m ) sqp[j][m] = N_VGetArrayPointer( yQS[j] )[m];
          }
        }
        _eval_fct( sg, ta, N_VGetArrayPointer( yy ), _qk.back().data(), sp, sqp, true );
      }

      // RESRECORD intermediate points: the solver is told to STOP at each of them, as ODESLV does with
      // CVodeSetStopTime, rather than being run to the boundary and interpolated back afterwards -- so a
      // recorded row is a point the integrator actually landed on.  The last stop is forced exactly onto
      // tb, as ODESLV forces its own, so no accumulation of TSTEP can drift off the boundary.
      // OUTPUT.RECORDING = INTERPOLATED: ONE stop time, the stage end, and the integrator advanced a step at a time,
      // exactly as it runs with no record; each record is read from the step that passes it (IDAGetDky and its
      // quadrature and sensitivity counterparts).  The stops cost: a step cut at each record and regrown by at most 2x
      // per step -- the vented reactor of DAESLV_reduction at rtol 1e-10 takes 187 steps with no record and 411 to 749
      // with 50 per stage, the count and the error (1e-10 to 3.7e-9) decided by round-off (28 Nov 2026).
      sunrealtype tret = ta;
      if( ok && tret < tb ){
        unsigned const NSTEP = ( rec && options.OUTPUT.RESRECORD )? options.OUTPUT.RESRECORD: 1;
        double const TSTEP = ( tb - ta ) / (double)NSTEP;
        double TSTOP = ta + TSTEP;
        bool const interp = NSTEP > 1 && _record_interpolated( options.OUTPUT.RECORDING == BASE_IDAS::Options::t_Output::INTERPOLATED );
        sunrealtype tn = ta;  bool at_end = false;     // INTERPOLATED: the integrator's own time, and whether it has landed on tb
        N_Vector yr = interp? N_VClone( yy ): nullptr;  // an interior record; yy and yp stay what the integrator returned
        if( interp && IDASetStopTime( mem, tb ) != IDA_SUCCESS ){ ok = false; why = "IDASetStopTime"; }
        for( unsigned st = 0; st < NSTEP && ok; ++st, TSTOP += TSTEP ){
          if( st+1 == NSTEP ) TSTOP = tb;
          bool const inner = interp && st+1 < NSTEP;    // an interior record of the interpolated kind
          // IDA_TSTOP_RETURN, not IDA_SUCCESS, is what a solve that lands ON the stop time returns.
          int ncheck = 0, fl = IDA_SUCCESS;
          if( interp ){
            while( fl >= 0 && !at_end && ( !inner || tn < TSTOP ) ){
              fl = _asa? IDASolveF( mem, tb, &tn, yy, yp, IDA_ONE_STEP, &ncheck )
                       : IDASolve ( mem, tb, &tn, yy, yp, IDA_ONE_STEP );
              at_end = ( fl == IDA_TSTOP_RETURN );
            }
            tret = ( inner && fl >= 0 )? TSTOP: tn;
            if( inner && fl >= 0 && IDAGetDky( mem, TSTOP, 0, yr ) != IDA_SUCCESS ){ ok = false; why = "IDAGetDky"; break; }
          }
          else{
            if( IDASetStopTime( mem, TSTOP ) != IDA_SUCCESS ){ ok = false; why = "IDASetStopTime"; break; }
            fl = _asa? IDASolveF( mem, TSTOP, &tret, yy, yp, IDA_NORMAL, &ncheck )
                     : IDASolve ( mem, TSTOP, &tret, yy, yp, IDA_NORMAL );
          }
          N_Vector const yrec = ( inner && fl >= 0 )? yr: yy;   // the state at tret
          if( fl != IDA_SUCCESS && fl != IDA_TSTOP_RETURN ){
            ok = false; why = "IDASolve to the stage boundary";
            if( !dummy_derivatives().empty() ){
              double const det = _dummy_pivot_det( tret, N_VGetArrayPointer( yrec ) ), ref = dummy_pivot_ref();
              std::ostringstream o;
              o << " -- the dummy-derivative pivot at t=" << tret << " is " << std::scientific << std::setprecision(2) << det
                << " against " << ref << " at the reference (" << std::fixed << std::setprecision(1) << ( ref != 0.? 100.*std::fabs( det/ref ): 0. )
                << "%): the STATIC pivot chosen at setup has degenerated along the trajectory; a reference nearer"
                   " this state, or a stage boundary before it, re-selects the dummies";
              why += o.str();
            }
            break; }
          if( !dummy_derivatives().empty() ){
            // A degenerate STATIC pivot is not a slow solve but a WRONG one: at the singular point the
            // algebraic constraint fixes the dummied state only up to a branch -- x^2 + y^2 = 1 gives y
            // up to sign where y = 0 -- and the integrator steps across and may take the other branch.
            // The pendulum swung through four such points to x(3) = 0.825 against 0.789, with the
            // constraint held to 1e-12 throughout (2026-10-25).  The determinant 4y^2 touches zero
            // without changing sign, so a sign test cannot see it: the solve FAILS when it falls below
            // a thousandth of its reference, and says where.
            double const det = _dummy_pivot_det( tret, N_VGetArrayPointer( yrec ) ), ref = dummy_pivot_ref();
            if( options.DISPLAY_LEVEL >= 2 )
              std::cerr << "DAESLV_IDAS ** dummy-derivative pivot at t=" << tret << ": " << std::scientific << std::setprecision(2)
                        << det << " (reference " << ref << ")\n";
            if( ref != 0. && std::fabs( det ) < 1e-3 * std::fabs( ref ) ){
              ok = false;
              std::ostringstream o;
              o << "the dummy-derivative pivot has degenerated at t=" << tret << ": " << std::scientific << std::setprecision(2)
                << det << " against " << ref << " at the reference.  The STATIC pivot chosen at setup is singular here and"
                   " the dummied state's branch is ambiguous beyond it; the solve is stopped rather than continued to a"
                   " wrong answer.  A reference nearer this state, or a stage boundary before it, re-selects the dummies;"
                   " substitution (REDUCE.DUMMY_DERIV off) has no pivot";
              why = o.str();  break;
            }
          }
          if( !rec || st+1 == NSTEP ) continue;        // the boundary row is pushed below, beside _xk
          if( _nq && IDAGetQuadDky( mem, TSTOP, 0, Nq ) != IDA_SUCCESS ){ ok = false; why = "IDAGetQuadDky"; break; }
          results_solve.push_back( Results( TSTOP, _nx, N_VGetArrayPointer( yrec ),
                                            _nq, _nq? N_VGetArrayPointer( Nq ): nullptr ) );
          if( _fsa && yS ){
            // (IDAGetSens and IDAGetQuadSens give the values at the last RETURN time: the record's own where the
            // integrator stopped at it, the end of the step that passed it where it did not)
            sunrealtype ts2 = TSTOP;
            if( ( inner? IDAGetSensDky( mem, TSTOP, 0, yS ): IDAGetSens( mem, &ts2, yS ) ) != IDA_SUCCESS ){ ok = false; why = "IDAGetSens"; break; }
            sunrealtype tq3 = TSTOP;
            if( yQS && ( inner? IDAGetQuadSensDky( mem, TSTOP, 0, yQS ): IDAGetQuadSens( mem, &tq3, yQS ) ) != IDA_SUCCESS ){ ok = false; why = "IDAGetQuadSens"; break; }
            for( size_t j = 0; j < _nsen; ++j )
              results_fsens[j].push_back( Results( TSTOP, _nx, N_VGetArrayPointer( yS[j] ),
                                                   _nq, yQS? N_VGetArrayPointer( yQS[j] ): nullptr ) );
          }
        }
        if( yr ) N_VDestroy( yr );
      }
      // The quadrature at tret FIRST: the stage-end row and the stage print below read _qk.back().  (Until 28 Nov 2026
      // they came before it and so carried the quadrature of the PREVIOUS stage time -- 0 at the end of the first
      // stage; the stage-start row that follows, and val_function, were right.)
      if( ok && _nq ){
        // Dky rather than IDAGetQuad, as ODESLV uses CVodeGetQuadDky: with the stop time set the two
        // agree, but Dky asks for the value AT tret instead of at whatever the last internal step was,
        // which is what the caller means.
        if( IDAGetQuadDky( mem, tret, 0, Nq ) != IDA_SUCCESS ){ ok = false; why = "IDAGetQuadDky"; break; }
        if( _fsa && yQS ){
          sunrealtype tq2 = tret;
          if( IDAGetQuadSens( mem, &tq2, yQS ) != IDA_SUCCESS ){ ok = false; why = "IDAGetQuadSens"; break; }
        }
        _qk.push_back( std::vector<double>( N_VGetArrayPointer( Nq ), N_VGetArrayPointer( Nq ) + _nq ) );
      }
      else if( ok ) _qk.push_back( std::vector<double>( _nq, 0. ) );
      if( ok ){
        _xk.push_back( std::vector<double>( N_VGetArrayPointer( yy ), N_VGetArrayPointer( yy ) + _nx ) );
        _xpk.push_back( std::vector<double>( N_VGetArrayPointer( yp ), N_VGetArrayPointer( yp ) + _nx ) );
        // the recorded row, beside the vector it mirrors.  Hooking this to a neighbouring line
        // instead is how the first attempt recorded only t0.
        if( rec ) results_solve.push_back( Results( tret, _nx, N_VGetArrayPointer( yy ),
                                                   _nq, _nq? _qk.back().data(): nullptr ) );
        if( options.SOLVE.VERBOSE ){
          _print_stage( tret, _nx, N_VGetArrayPointer( yy ), " x", os );
          if( _nq ) _print_stage( tret, _nq, _qk.back().data(), " q", os );
        }
      }
      if( ok && _fsa && yS ){
        if( IDAGetSens( mem, &tret, yS ) != IDA_SUCCESS ){ ok = false; why = "IDAGetSens"; break; }
        std::vector< std::vector<double> > sk( _nsen, std::vector<double>( _nx, 0. ) );
        for( size_t j = 0; j < _nsen; ++j )
          for( size_t i = 0; i < _nx; ++i ) sk[j][i] = N_VGetArrayPointer( yS[j] )[i];
        _sk.push_back( sk );
        { std::vector< std::vector<double> > qk( _nsen, std::vector<double>( _nq, 0. ) );
          if( yQS ) for( size_t j = 0; j < _nsen; ++j )
            for( size_t m = 0; m < _nq; ++m ) qk[j][m] = N_VGetArrayPointer( yQS[j] )[m];
          _qpk.push_back( qk ); }
        // the BOUNDARY row; the RESRECORD loop above records only the intermediate ones
        if( rec ) for( size_t j = 0; j < _nsen; ++j )
          results_fsens[j].push_back( Results( tret, _nx, sk[j].data(),
                                               _nq, yQS? N_VGetArrayPointer( yQS[j] ): nullptr ) );
        // (the stale note below is what the loop does NOT cover)
      }
      if( ok ){
        std::vector< std::vector<double> > sf, sqf;
        if( _fsa && yS ){
          sf.assign( _nsen, std::vector<double>( _nx, 0. ) );
          for( size_t j = 0; j < _nsen; ++j )
            for( size_t i = 0; i < _nx; ++i ) sf[j][i] = N_VGetArrayPointer( yS[j] )[i];
          sqf.assign( _nsen, std::vector<double>( _nq, 0. ) );
          if( yQS ) for( size_t j = 0; j < _nsen; ++j )
            for( size_t i = 0; i < _nq; ++i ) sqf[j][i] = N_VGetArrayPointer( yQS[j] )[i];
        }
        _eval_fct( sg+1, tret, N_VGetArrayPointer( yy ), _qk.back().data(), sf, sqf );
      }
    }
    if( !ok ) break;
    for( size_t i = 0; i < _nx; ++i ) _dX[i] = N_VGetArrayPointer( yy )[i];
    long n = 0;
    IDAGetNumSteps( mem, &n );    stats.numSteps = (unsigned)n;
    IDAGetNumJacEvals( mem, &n ); stats.numJAC   = (unsigned)n;
  } while( false );

  // ---- the BACKWARD sweep.  lambda(T) = 0 for an objective that is a pure quadrature: there is no
  // terminal term to seed it with.  One backward problem per adjoined output; a single stage here, so
  // no re-integration is needed -- the forward sweep's checkpoints still cover it.
  if( ok && _asa ){
    // One set of vectors PER BACKWARD PROBLEM.  _asaP still holds a single entry here, so this is the
    // same storage as before, reached through the current index; step (d) registers nf of them and a
    // single IDASolveB advances them all, as CVodeB does for ODESLV.
    size_t const nB = _asaP.size();
    // ONE backward problem for every adjoined output (6 Nov 2026): the blocks stacked by output in yBS / ypBS / qBS,
    // one IDA instance, one step sequence, one block-diagonal matrix -- so the forward rows and Jacobian are
    // evaluated once per backward residual, not once per output.  The per-block vectors stay as scratch for the
    // seeds, the impulses, the stops and the gradient; gather() / scatter() move them across.
    _asaNB = nB;
    size_t const nxS = nB * _nx, npS = std::max<size_t>( _np, 1 ), nqS = nB * npS;
    std::vector<N_Vector> yBv( nB, nullptr ), ypBv( nB, nullptr ), qBv( nB, nullptr );
    for( size_t b = 0; b < nB; ++b ){
      yBv[b]  = N_VNew_Serial( (sunindextype)_nx, ctx );
      ypBv[b] = N_VNew_Serial( (sunindextype)_nx, ctx );
      qBv[b]  = N_VNew_Serial( (sunindextype)npS, ctx );
      N_VConst( 0., yBv[b] );  N_VConst( 0., ypBv[b] );  N_VConst( 0., qBv[b] );
    }
    N_Vector yBS = N_VNew_Serial( (sunindextype)nxS, ctx ), ypBS = N_VNew_Serial( (sunindextype)nxS, ctx ),
             qBS = N_VNew_Serial( (sunindextype)nqS, ctx );
    N_VConst( 0., yBS );  N_VConst( 0., ypBS );  N_VConst( 0., qBS );
    auto gather = [&](){
      for( size_t b = 0; b < nB; ++b ){
        std::copy_n( N_VGetArrayPointer( yBv[b] ),  _nx, N_VGetArrayPointer( yBS )  + b*_nx );
        std::copy_n( N_VGetArrayPointer( ypBv[b] ), _nx, N_VGetArrayPointer( ypBS ) + b*_nx );
        std::copy_n( N_VGetArrayPointer( qBv[b] ),  npS, N_VGetArrayPointer( qBS )  + b*npS );
      } };
    auto scatter = [&](){
      for( size_t b = 0; b < nB; ++b ){
        std::copy_n( N_VGetArrayPointer( yBS )  + b*_nx, _nx, N_VGetArrayPointer( yBv[b] ) );
        std::copy_n( N_VGetArrayPointer( ypBS ) + b*_nx, _nx, N_VGetArrayPointer( ypBv[b] ) );
        std::copy_n( N_VGetArrayPointer( qBS )  + b*npS, npS, N_VGetArrayPointer( qBv[b] ) );
      } };
    // the names the body already uses, RE-BOUND per problem.  These were references, which bind once
    // and would have kept pointing at problem 0 as _asaCur advanced -- harmless while nB is 1 and
    // wrong the moment step (d) registers more, so they are values re-assigned by _asaBind().
    int      indexB = -1;                   // the ONE stacked backward problem
    N_Vector yB = nullptr, ypB = nullptr, qB = nullptr;
    auto _asaBind = [&]( size_t const b ){
      yB = yBv[b];  ypB = ypBv[b];  qB = qBv[b];
    };
    _asaBind( _asaCur );
    SUNMatrix AB = nullptr; SUNLinearSolver LSB = nullptr;
    double const tEnd = _dT.back(), tBeg = _dT.front();
    // df/dq, the weight the running term enters with.  1 for a bare integral output, and read from the
    // same Jacobian that classified the output rather than assumed.  Evaluated at the final stage time:
    // a coefficient that is itself state-dependent AND sits at an earlier stage time would want
    // re-evaluating there, which no output in the corpus does.
    // Register EVERY backward problem before the sweep: its weight, its vectors, its linear solver
    // and its consistent terminal seed.  _asaCur selects which one the accessors and the callbacks
    // refer to, so the body below is the single-problem code, run once per output.
    if( _lk.size() != _ns+1 ) _lk.assign( _ns+1, std::vector<std::vector<double>>( _nf ) );
    for( _asaCur = 0; _asaCur < nB && ok; ++_asaCur ){     // per block: the weight, the terminal seed, the direct term
      _asaBind( _asaCur );
    _asaWq_() = 0.;
    if( _asaQ_() < _nq && _asaWqCol_() < _vFJac.size() && !_vFJac[_asaWqCol_()].empty() ){
      std::vector<double> const& dj = _fct_jac_vals( _asaWqCol_(), false );
      for( size_t e = 0; e < dj.size(); ++e )
        if( (size_t)_rFJ[_asaWqCol_()][e] == _asaF_() && (size_t)_cFJ[_asaWqCol_()][e] == _nx + _asaQ_() )
          _asaWq_() += dj[e];
    }
        if( _asaHasX_() && !_vFJac.empty() && !_vFJac[ _vFJac.size()-1 ].empty() ){
          size_t const kT = _vFJac.size()-1;
          std::vector<double> const& dj = _fct_jac_vals( kT, false );
          for( size_t e = 0; e < dj.size(); ++e )
            if( (size_t)_rFJ[kT][e] == _asaF_() && (size_t)_cFJ[kT][e] < _nx )
              _asaHx_()[ _cFJ[kT][e] ] += dj[e];
        }
        // Jyp^T lambda = h_x, densely, at the final time.  Singular where Jyp has zero rows, which is
        // exactly where lambda is algebraic -- IDACalcICB resolves those below.
        _eval_rows( tEnd, N_VGetArrayPointer( yy ), N_VGetArrayPointer( yp ) );
        // The terminal condition is  Jyp^T lambda(T) = h_x.  Jyp^T is SINGULAR whenever the model has an
        // algebraic equation -- index 1 is enough -- because that equation contributes a zero ROW to Jyp,
        // hence a zero COLUMN to Jyp^T, and its multiplier lambda_j never appears.  Inverting the whole
        // thing, as this did, therefore fails on every DAE and not only on high-index ones.
        //
        // The system is still CONSISTENT, and its structure says which part to solve.  Write
        //    eqDif[j]  <=>  row j of Jyp has an entry   (equation j is differential)
        //    stDif[i]  <=>  col i of Jyp has an entry   (state i is differential)
        // Row i of Jyp^T lambda = h_x reads  sum_j Jyp[j][i] lambda_j = h_x[i]:
        //   * for an ALGEBRAIC state i the left side is identically zero, so the row is a COMPATIBILITY
        //     condition, h_x[i] = 0 -- the objective may not depend directly on an algebraic state at T;
        //   * for a DIFFERENTIAL state i it determines the lambda_j of the differential equations, and
        //     that square sub-block is the invertible one.
        // The multipliers of the algebraic equations are left to IDACalcICB below, which is what the
        // forward side does too: solve what the structure determines, let consistent initialisation find
        // the rest.
        std::vector<double> gyT( _nx, 0. );
        if( _asaQ_() < _nq )
          for( size_t e = 0; e < _nQy; ++e )
            if( (size_t)_rQy[e] == _asaQ_() ) gyT[ _cQy[e] ] += _asaWq_() * _dEVAL[ _offQy + e ];
        std::vector<double> dGdpT;
        if( !_adjoint_seed( ctx, tEnd, _asaHx_(), gyT, N_VGetArrayPointer( yB ), N_VGetArrayPointer( ypB ), why, &dGdpT ) ){
          ok = false; break; }
        if( !dGdpT.empty() && _np )                            // the direct term enters the block's quadrature
          for( size_t j = 0; j < _np; ++j ) N_VGetArrayPointer( qB )[j] += dGdpT[j];
    }
    _asaCur = 0;  _asaBind( 0 );
    if( ok ) do{                                               // ONE registration: the stacked problem
      gather();
      if( IDACreateB( mem, &indexB ) != IDA_SUCCESS ){ ok = false; why = "IDACreateB"; break; }
      if( IDAInitB( mem, indexB, MC_IDRESB__, tEnd, yBS, ypBS ) != IDA_SUCCESS ){
        ok = false; why = "IDAInitB"; break; }
      if( IDASStolerancesB( mem, indexB, options.SOLVE.RTOLB, options.SOLVE.ATOLB ) != IDA_SUCCESS ){
        ok = false; why = "IDASStolerancesB"; break; }
      if( ( options.SOLVE.NMAX && IDASetMaxNumStepsB( mem, indexB, (long)options.SOLVE.NMAX ) != IDA_SUCCESS )
       || ( options.SOLVE.HMAX > 0. && IDASetMaxStepB( mem, indexB, options.SOLVE.HMAX ) != IDA_SUCCESS )
       || IDASetMaxOrdB( mem, indexB, options.SOLVE.MAXORD ) != IDA_SUCCESS ){
        ok = false; why = "the backward problem's step controls"; break; }
      // the matrix: block diagonal, nB copies of J_B -- sparse by construction once stacked, so KLU whenever there is
      // more than one block or the forward factorises sparse; dense only for ONE output under LINSOL = DENSE
#if defined( CRONOS__WITH_KLU )
      if( nB > 1 || options.SOLVE.LINSOL == BASE_IDAS::Options::SPARSE ){
        AB  = SUNSparseMatrix( (sunindextype)nxS, (sunindextype)nxS, (sunindextype)( nB * _nnzjacmax ), CSC_MAT, ctx );
        LSB = SUNLinSol_KLU( yBS, AB, ctx );
      }
      else
#endif
      { AB = SUNDenseMatrix( (sunindextype)nxS, (sunindextype)nxS, ctx );
        LSB = SUNLinSol_Dense( yBS, AB, ctx ); }
      if( !AB || !LSB || IDASetLinearSolverB( mem, indexB, LSB, AB ) != IDA_SUCCESS
       || IDASetJacFnB( mem, indexB, MC_IDJACB__ ) != IDA_SUCCESS ){
        ok = false; why = "IDASetLinearSolverB"; break; }
      if( _np && IDAQuadInitB( mem, indexB, MC_IDQUADB__, qBS ) != IDA_SUCCESS ){
        ok = false; why = "IDAQuadInitB"; break; }
      { N_Vector idB = N_VNew_Serial( (sunindextype)nxS, ctx );
        N_VConst( 0., idB );
        for( size_t b = 0; b < nB; ++b )
          for( size_t e = 0; e < _nJyp; ++e ) N_VGetArrayPointer( idB )[ b*_nx + _cJyp[e] ] = 1.;
        int const rc = IDASetIdB( mem, indexB, idB );
        N_VDestroy( idB );
        if( rc != IDA_SUCCESS ){ ok = false; why = "IDASetIdB"; break; }
        if( IDAGetConsistentICB( mem, indexB, yBS, ypBS ) != IDA_SUCCESS ){
          ok = false; why = "IDAGetConsistentICB"; break; }
        scatter();
      }
      if( _np && options.SOLVE.QERRB ){
        IDASetQuadErrConB( mem, indexB, SUNTRUE );
        if( IDAQuadSStolerancesB( mem, indexB, options.SOLVE.RTOLB, options.SOLVE.ATOLB ) != IDA_SUCCESS ){
          ok = false; why = "IDAQuadSStolerancesB"; break; }
      }
    } while( false );
    _asaCur = 0;  _asaBind( 0 );
    if( !ok ) goto backward_done;
    do{
      sunrealtype tb2 = tBeg;
      if( _lk.size() != _ns+1 ) _lk.assign( _ns+1, std::vector<std::vector<double>>( _nf ) );
      if( _asaF_() < _nf )                       // lambda(T), at the TERMINAL -- as ODESLV fills _lk[_ns]
        _lk[_ns][_asaF_()].assign( N_VGetArrayPointer( yB ), N_VGetArrayPointer( yB ) + _nx );
      for( size_t kk = _ns; kk > 0 && ok; --kk ){
        if( kk < _ns ){
          // The IMPULSES at this stage time, PER PROBLEM, each on ITS side of the stop -- as the forward sweep reads
          // them.  A term read at tau^+ seeds the costate where the backward sweep arrives: on stage kk's rows, at
          // the stop's solution.  A term read at tau^- seeds it beyond the stop's transpose (Phase 3 below): on stage
          // kk-1's rows, at the end of that stage.  Where nothing stopped here the two sides are one point, and the
          // impulses are added together.  Each re-seed is the extended system's, which keeps the algebraic multipliers
          // consistent and returns the direct term -F_p^T w of an impulse on an algebraic state -- as at the final
          // time; without it an interior value of an algebraic state lost its parameter derivative through its row.
          bool const restarts_bwd = ( _mMASS.size() > 1 ) || !var_transition().empty();
          bool const stopped_here = restarts_bwd && kk < _xplus.size() && !_xplus[kk].empty();
          std::vector<double> const& xPl  = stopped_here? _xplus[kk]:  _xk[kk];
          std::vector<double> const& xpPl = stopped_here? _xpplus[kk]: _xpk[kk];
          // h_x of the current problem from the terms of one side, at the state y there
          auto impulse = [&]( bool const plus, std::vector<double> const& y, std::vector<double>& hx ){
            std::vector<double> const& dj = _fct_jac( kk, plus, y.data() );
            auto const& rJ = plus? _rFJp: _rFJ;  auto const& cJ = plus? _cFJp: _cFJ;
            bool anyh = false;
            for( size_t e = 0; e < dj.size(); ++e )
              if( (size_t)rJ[kk][e] == _asaF_() && (size_t)cJ[kk][e] < _nx ){ hx[ cJ[kk][e] ] += dj[e];  anyh = anyh || dj[e] != 0.; }
            return anyh; };
          // ( lambda, lambda' ) from the costate v + h_x on the rows evaluated last, the direct term into qB
          auto reseed = [&]( std::vector<double> v, std::vector<double> const& hx ){
            for( size_t i = 0; i < _nx; ++i ) v[i] += hx[i];
            std::vector<double> gy( _nx, 0. ), dGdp;
            if( _asaQ_() < _nq )
              for( size_t e = 0; e < _nQy; ++e )
                if( (size_t)_rQy[e] == _asaQ_() ) gy[ _cQy[e] ] += _asaWq_() * _dEVAL[ _offQy + e ];
            if( !_adjoint_seed( ctx, _dT[kk], v, gy, N_VGetArrayPointer( yB ), N_VGetArrayPointer( ypB ), why, &dGdp ) ) return false;
            if( !dGdp.empty() && _np ) for( size_t j = 0; j < _np; ++j ) N_VGetArrayPointer( qB )[j] += dGdp[j];
            return true; };
          bool any = false;
          _eval_rows( _dT[kk], xPl.data(), xpPl.data() );                 // stage kk's rows, at tau^+
          for( _asaCur = 0; _asaCur < nB && ok; ++_asaCur ){
            _asaBind( _asaCur );
            std::vector<double> hx( _nx, 0. );
            bool anyB = impulse( true, xPl, hx );
            if( !stopped_here ) anyB = impulse( false, _xk[kk], hx ) || anyB;
            if( !anyB ) continue;
            any = true;
            std::vector<double> vk( _nx, 0. );                               // the costate before the impulse, Jyp^T lambda
            { double const* l = N_VGetArrayPointer( yB );
              for( size_t e = 0; e < _nJyp; ++e ) vk[ _cJyp[e] ] += _dEVAL[ _offJyp + e ] * l[ _rJyp[e] ]; }
            if( !reseed( vk, hx ) ){ ok = false; break; }
          }
          _asaCur = 0;  _asaBind( 0 );
          if( !ok ) break;
          // A RESTARTING boundary: the forward solved a stop system here, so the co-state must cross it
          // by that system's TRANSPOSE -- v^- from v^+ -- and the stop contributes its own -dF/dp^T mu
          // to the gradient.  Then lambda^- solves Jyp^-^T lambda^- = v^-.  ODESLV does the same through
          // _CC_D_SEN, the transpose of its divided map; here the map is a system, so it is a solve.
          if( stopped_here ){
            // Phase 1, on stage kk's rows, PER PROBLEM: the costate v^+ from lambda^+, the stop
            // system's transpose to v^-, and its -dF/dp^T mu into that problem's gradient.
            std::vector< std::vector<double> > vminusB( nB );
            for( _asaCur = 0; _asaCur < nB && ok; ++_asaCur ){
              _asaBind( _asaCur );
              // v^+ = Jyp^+^T lambda^+ at the start of stage kk, plus whatever impulse was just added
              _eval_rows( _dT[kk], _xplus[kk].data(), _xpplus[kk].data() );
              std::vector<double> vplus( _nx, 0. );
              double const* l = N_VGetArrayPointer( yB );
              for( size_t e = 0; e < _nJyp; ++e ) vplus[ _cJyp[e] ] += _dEVAL[ _offJyp + e ] * l[ _rJyp[e] ];
              std::vector<double>& vminus = vminusB[_asaCur];  std::vector<double> dvminus, dGdp( _np, 0. );
              std::vector<double> parv( _np, 0. );
              for( size_t j = 0; j < _np; ++j ) parv[j] = _dVAR[ 1 + 2*_nx + j ];
              if( !ic_adjoint( _dT[kk], _xk[kk], _xpk[kk], _xplus[kk], _xpplus[kk], vplus, parv,
                               vminus, dvminus, dGdp ) ){ ok = false; why = "ic_adjoint at a stop"; break; }
              for( size_t j = 0; j < _np; ++j ) N_VGetArrayPointer( qB )[j] += dGdp[j];
              // lambda^- from v^-: the rows of stage kk-1 at its END, where Jyp^- is evaluated
            }
            _asaCur = 0;  _asaBind( 0 );
            if( !ok ) break;
            // Phase 2, ONCE: switch to the left stage's rows
            if( !_build_rows( kk-1 ) ){ ok = false; why = "_build_rows for the adjoint stop"; break; }
            _eval_rows( _dT[kk], _xk[kk].data(), _xpk[kk].data() );
            // Phase 3, on stage kk-1's rows, PER PROBLEM: lambda^- from v^- and the impulses read at tau^-
            for( _asaCur = 0; _asaCur < nB && ok; ++_asaCur ){
              _asaBind( _asaCur );
              std::vector<double> hx( _nx, 0. );
              impulse( false, _xk[kk], hx );
              if( !reseed( vminusB[_asaCur], hx ) ){ ok = false; break; }
              // The forward sweep's checkpoints do not span a reinitialisation.  Re-integrate THIS stage
              // forward on its own, as ODESLV does, so the backward solve across it has checkpoints.
            }
            _asaCur = 0;  _asaBind( 0 );
            if( !ok ) break;
            // Phase 4, ONCE: the forward re-integration to this stop (below)
            if( IDAAdjReInit( mem ) != IDA_SUCCESS ){ ok = false; why = "IDAAdjReInit"; break; }
            for( size_t i = 0; i < _nx; ++i ){
              N_VGetArrayPointer( yy )[i] = kk-1 < _xplus.size() && !_xplus[kk-1].empty()? _xplus[kk-1][i]: _xk[kk-1][i];
              N_VGetArrayPointer( yp )[i] = kk-1 < _xpplus.size() && !_xpplus[kk-1].empty()? _xpplus[kk-1][i]: _xpk[kk-1][i];
            }
            if( IDAReInit( mem, _dT[kk-1], yy, yp ) != IDA_SUCCESS ){ ok = false; why = "IDAReInit for the re-integration"; break; }
            // the rows changed with _build_rows: a sparse factorisation must be redone on the new
            // pattern, exactly as the forward restart does after ITS _build_rows
#if defined( CRONOS__WITH_KLU )
            if( options.SOLVE.LINSOL == BASE_IDAS::Options::SPARSE
             && SUNLinSol_KLUReInit( _sun_ls, _sun_mat, (sunindextype)_nnzjacmax, 2 ) ){
              ok = false; why = "SUNLinSol_KLUReInit (re-integration)"; break; }
#endif
            { int nck = 0; sunrealtype tr = _dT[kk-1];
              if( IDASetStopTime( mem, _dT[kk] ) != IDA_SUCCESS ){ ok = false; why = "IDASetStopTime (re-integration)"; break; }
              int const fl = IDASolveF( mem, _dT[kk], &tr, yy, yp, IDA_NORMAL, &nck );
              if( fl != IDA_SUCCESS && fl != IDA_TSTOP_RETURN ){ ok = false; why = "IDASolveF (re-integration)"; break; } }
            any = true;      // lambda changed: the backward problem must be reinitialised below
          }
          // Reinitialise ONLY where lambda actually jumped.  Doing it at every stage time restarts the
          // backward BDF history for nothing and cost three orders: 5e-08 where the single-sweep
          // version had 8e-11.  qB is passed back so the accumulated gradient carries across.
          if( any ){
            // EVERY problem is reinitialised: IDAS holds its own copy of each lambda, and a problem
            // whose lambda changed in yBv without an IDAReInitB simply carries on from the old one --
            // which is what left the interior outputs at zero in the first cut of this step
            gather();
#if defined( CRONOS__WITH_KLU )
            // the stage's rows may change the pattern: KLU re-analyses, as the forward restart does after ITS _build_rows
            if( AB && LSB && SUNMatGetID( AB ) == SUNMATRIX_SPARSE
             && SUNLinSol_KLUReInit( LSB, AB, (sunindextype)( nB * _nnzjacmax ), 2 ) ){ ok = false; why = "KLU reinit of the backward problem"; break; }
#endif
            if( IDAReInitB( mem, indexB, _dT[kk], yBS, ypBS ) != IDA_SUCCESS ){
              ok = false; why = "IDAReInitB at an interior stage time"; break; }
            if( _np && IDAQuadReInitB( mem, indexB, qBS ) != IDA_SUCCESS ){
              ok = false; why = "IDAQuadReInitB"; break; }
          }
        }
        // The backward sweep sub-samples by RESRECORD as the forward one does, and pushes the STAGE-END row first so
        // the repeated t separates the blocks -- the same pair that shows a discontinuity forward.  Its records are
        // INTERPOLATED whatever OUTPUT.RECORDING says: IDASolveB puts the backward problems' stop time at the check
        // point, not at the time it is asked for (read in idaa.c and measured 28 Nov 2026: the backward step count
        // does not move with RESRECORD on one forward run; this comment said "stopping at each recorded time").
        bool const brec = options.OUTPUT.RESRECORD && !results_asens.empty();
        if( brec ){
          // the STAGE-END row, for EVERY problem -- the first cut pushed it for problem 0 only, which
          // left an integral output four rows short of a point output and the binder refusing them
          if( _np && IDAGetQuadB( mem, indexB, &tb2, qBS ) != IDA_SUCCESS ){ ok = false; why = "IDAGetQuadB"; }
          else scatter();
          for( size_t b = 0; b < nB && ok; ++b ){
            if( _asaP[b].ifct < results_asens.size() )
              results_asens[ _asaP[b].ifct ].push_back( Results( _dT[kk], _nx, N_VGetArrayPointer( yBv[b] ),
                                                                 _np, _np? N_VGetArrayPointer( qBv[b] ): nullptr ) );
          }
          if( !ok ) break;
        }
        { unsigned const NB = options.OUTPUT.RESRECORD? options.OUTPUT.RESRECORD: 1;
          double const TB = ( _dT[kk] - _dT[kk-1] ) / (double)NB;
          double tgt = _dT[kk] - TB;
          for( unsigned st = 0; st < NB && ok; ++st, tgt -= TB ){
            if( st+1 == NB ) tgt = _dT[kk-1];           // land exactly on the stage start
            // ONE call advances EVERY registered backward problem, as CVodeB does for ODESLV --
            // over a single forward solve and a single set of checkpoints
            if( IDASolveB( mem, tgt, IDA_NORMAL ) < 0 ){ ok = false; why = "IDASolveB"; break; }
            if( IDAGetB( mem, indexB, &tb2, yBS, ypBS ) != IDA_SUCCESS ){ ok = false; why = "IDAGetB"; break; }
            if( _np && IDAGetQuadB( mem, indexB, &tb2, qBS ) != IDA_SUCCESS ){ ok = false; why = "IDAGetQuadB"; break; }
            scatter();
            _asaBind( _asaCur );
            // the t0 row waits: qB there is only the RUNNING part of the gradient, and the
            // initial-condition term is added below -- recording it early is what left ODESLV's
            // d f/da = 0.5596 against a column of zeros here, for a parameter that acts only
            // through x(0)
            for( size_t b = 0; b < nB; ++b ){
              if( brec )
                results_asens[ _asaP[b].ifct ].push_back( Results( tgt, _nx, N_VGetArrayPointer( yBv[b] ),
                                                         _np, _np? N_VGetArrayPointer( qBv[b] ): nullptr ) );
              if( st+1 == NB && _asaP[b].ifct < _nf )          // the stage boundary, as ODESLV records it
                _lk[kk-1][ _asaP[b].ifct ].assign( N_VGetArrayPointer( yBv[b] ), N_VGetArrayPointer( yBv[b] ) + _nx );
            }
          }
        }
        if( !ok ) break;
      }
      if( !ok ) break;
      // the gradient of the adjoined output lands in the same place the forward one does, so the two
      // are directly comparable -- which is the gate
      // The quadrature covers only what the parameters do INSIDE the horizon.  A parameter that enters
      // through the initial data -- x(0) = a, say -- has no dF/dp anywhere and would read as having no
      // influence at all.  Its contribution is the adjoint of what ic_sens() supplies forward:
      //     dG/dp += ( Jyp^T lambda )( t0 ) . dx0/dp
      // Jyp^T rather than lambda alone because the mass matrix maps the adjoint onto the state, and
      // dx0/dp from the SAME system the state's initial condition came from.
      // An output may mention the parameters DIRECTLY, and its value may sit at ANY stage time, not
      // only the last: a distributed output contributes one value per stage time, and the one at t0
      // has no trajectory behind it at all -- its whole gradient is this term.  Reading _vFJac at the
      // final stage time alone, as this did, left d x(t0)/dk = 0 where the closed form says 2.
      // ... PER PROBLEM: each output's own direct term (computed once, for the problem bound last, it was added to every
      // problem's gradient), on both sides of every stage time -- the terms read at tau^+ at the stop's solution
      auto direct = [&](){
        std::vector<double> dp( _np, 0. );
        for( bool const plus : { false, true } ){
          auto const& Jv = plus? _vFJacP: _vFJac;  auto const& rJ = plus? _rFJp: _rFJ;  auto const& cJ = plus? _cFJp: _cFJ;
          for( size_t k = 0; k < Jv.size(); ++k ){
            if( Jv[k].empty() || k >= _xk.size() ) continue;
            bool const st = plus && k < _xplus.size() && !_xplus[k].empty();
            std::vector<double> const& dj = _fct_jac( k, plus, ( st? _xplus[k]: _xk[k] ).data() );
            for( size_t e = 0; e < dj.size(); ++e ){
              size_t const col = (size_t)cJ[k][e];
              if( (size_t)rJ[k][e] == _asaF_() && col >= _nx + _nq && col - _nx - _nq < _np )
                dp[ col - _nx - _nq ] += dj[e];
            }
          }
        }
        return dp; };
      // Per backward problem: its t0 term, its initial-condition term, its summary row and its
      // gradient row.  Each problem's lambda and qB are its own; _asaBind selects them.
      _dFGrad.assign( _nf * _np, 0. );
      for( _asaCur = 0; _asaCur < nB; ++_asaCur ){
        _asaBind( _asaCur );
        // An output VALUE sitting at t0 has no backward sweep behind it -- the loop runs kk = _ns..1 and never makes
        // stage time 0 an impulse point.  Its (df/dx)(t0) is a costate in STATE space, so it joins Jyp^T lambda(t0)
        // in the initial-condition term below, every component of it -- an algebraic state's too, dx0/dp covering it.
        // (Added to lambda, in EQUATION space, it was scaled by the mass matrix and an algebraic state's was lost.)
        std::vector<double> h0( _nx, 0. );
        if( !_vFJac.empty() && !_vFJac[0].empty() && !_xk.empty() ){
          std::vector<double> const& dj = _fct_jac( 0, false, _xk[0].data() );
          for( size_t e = 0; e < dj.size(); ++e )
            if( (size_t)_rFJ[0][e] == _asaF_() && (size_t)_cFJ[0][e] < _nx ) h0[ _cFJ[0][e] ] += dj[e];
        }

        std::vector<double> ic( _np, 0. );   // one per PARAMETER -- sized by _nx it aliased across them
        { std::vector< std::vector<double> > dxdp, ddxdp;
          // the START system, explicitly: ic_sens() linearises whatever was solved LAST, which after a
          // restart is the last STOP -- and dx+/dp at a jump is not dx0/dp.  Measured: on x(1+) = a x(1-)
          // the term came out as lambda(t0).x(1-) = 0.1075 on top of the right 0.1653.
          _icLast = &_icStart;
          if( ic_sens( dxdp, ddxdp ) && !dxdp.empty() ){
            _eval_rows( tBeg, _dX0.data(), _dXP0.data() );
            std::vector<double> Ml( _nx, 0. );
            double const* l0 = N_VGetArrayPointer( yB );
            for( size_t e = 0; e < _nJyp; ++e ) Ml[ _cJyp[e] ] += _dEVAL[ _offJyp + e ] * l0[ _rJyp[e] ];
            for( size_t i = 0; i < _nx; ++i ) Ml[i] += h0[i];
            for( size_t j = 0; j < _np && j < dxdp.size(); ++j ){
              double acc = 0.;
              for( size_t i = 0; i < _nx && i < dxdp[j].size(); ++i ) acc += Ml[i] * dxdp[j][i];
              ic[j] = acc;
            }
          } }
        // qB becomes the WHOLE gradient, not just its running part, so the recorded lambda_q at t0 IS
        // what val_function_gradient() reports rather than a piece of it
        std::vector<double> const dp = direct();
        for( size_t j = 0; j < _np; ++j ) N_VGetArrayPointer( qB )[j] += ic[j] + dp[j];
        // A SECOND row at t0, carrying the whole gradient.  It repeats t0, so _record gives it a block
        // of its own at the head of the file -- ODESLV writes the same pair, the summary row then the
        // trajectory's own t0 row with the running part alone.
        if( options.OUTPUT.RESRECORD && _asaF_() < results_asens.size() )
          results_asens[_asaF_()].push_back( Results( tBeg, _nx, N_VGetArrayPointer( yB ),
                                                   _np, _np? N_VGetArrayPointer( qB ): nullptr ) );
        // this sweep adjoined VALUE _asaF_(), so it writes that row.  The guard here was
        // blk_fct(r).first == r, which reads r as an OUTPUT index where _nf counts VALUES: for a
        // DISTRIBUTED output (blk_fct(0) = (0,5)) it holds only at r = 0, so rows 1..4 stayed zero and
        // every adjoint gradient of such an output came back 0 while the forward one was exact.
        if( _asaF_() < _nf )
          for( size_t j = 0; j < _np; ++j ) _dFGrad[ _asaF_()*_np + j ] = N_VGetArrayPointer( qB )[j];
      }
      _asaCur = 0;  _asaBind( 0 );
    } while( false );
    backward_done:
    if( LSB ) SUNLinSolFree( LSB );
    if( AB )  SUNMatDestroy( AB );
    N_VDestroy( yBS );  N_VDestroy( ypBS );  N_VDestroy( qBS );
    for( size_t b = 0; b < nB; ++b ){
      if( yBv[b] ) N_VDestroy( yBv[b] );
      if( ypBv[b] ) N_VDestroy( ypBv[b] );
      if( qBv[b] ) N_VDestroy( qBv[b] );
    }
  }

  // The forward linear solver is freed HERE, after the backward sweep: the re-integration of a stage
  // drives the FORWARD problem again (IDAReInit + IDASolveF) and needs it.  Freeing it before the
  // backward block -- as it was -- left every backward call working against a dead linear solver whose
  // memory the backward vectors then reused: an int 1 (their length) over its vtable, then 0.0, then
  // x(1^-) itself.  Found by tracing _sun_mat->ops, not by reading.
  SUNLinSolFree( LS );
  SUNMatDestroy( A );
  // val_function_gradient() is [ direction ][ function ], ODESLV's shape -- the FF operations read
  // gradient()[ op input i ][ output k ] and both solvers must agree on which index is which.  Row r is the parameter
  // sensitivity_index()[r]: the registered controls' DOFs in the control vector's order; with none registered every
  // parameter, in the declared DOFs' order (_sensitivity_default: for a model distributed in space the bijection of
  // _setup_mol).  The forward pass accumulated over the directions; the adjoint's quadrature runs over every parameter
  // and its columns are selected here.
  _fp.assign( _nsen, std::vector<double>( _nf, 0. ) );
  if( _asa && _dFGrad.size() == _nf*_np ){
    for( size_t r = 0; r < _nf; ++r ) for( size_t j = 0; j < _nsen; ++j ) if( _ndxSEN[j] < _np ) _fp[j][r] = _dFGrad[ r*_np + _ndxSEN[j] ];
  }
  else if( !_asa && _dFGrad.size() == _nf*_nsen )
    for( size_t r = 0; r < _nf; ++r ) for( size_t j = 0; j < _nsen; ++j ) _fp[j][r] = _dFGrad[ r*_nsen + j ];
  // file the counters under the kind of solve this was
  if     ( _asa ) stats_asens = stats;
  else if( _fsa ) stats_fsens = stats;
  else            stats_solve = stats;

  N_VDestroy( yy ); N_VDestroy( yp ); N_VDestroy( id );
  if( Nq ) N_VDestroy( Nq );
  // the sensitivity vector arrays: cloned above, and freed on the ERROR paths only until now
  if( yS )  N_VDestroyVectorArray( yS,  (int)_nsen );
  if( ypS ) N_VDestroyVectorArray( ypS, (int)_nsen );
  if( yQS ) N_VDestroyVectorArray( yQS, (int)_nsen );
  IDAFree( &mem );
  SUNContext_Free( &ctx );
  _final_stats( stats );
  if( !ok ){ _extractError = why + " failed"; os << "DAESLV_IDAS ** " << _extractError << std::endl; }
  return ok? NORMAL: FAILURE;
}

} // end namespace mc

#endif

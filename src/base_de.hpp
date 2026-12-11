// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

#ifndef CRONOS__BASE_DE_HPP
#define CRONOS__BASE_DE_HPP

#include <set>
#include <map>
#include <string>
#include <vector>
#include <functional>
#include <memory>

#include "base_kinsol.hpp"
#include "ffblock.hpp"
#include "ffinv.hpp"
#include "ffmodel.hpp"
#include "ffhome.hpp"

namespace mc
{
//! @brief C++ base class holding the DYNAMIC MODEL DESCRIPTION an integrator extracts from an FFModel.
////////////////////////////////////////////////////////////////////////
//! mc::BASE_DE is a base class holding the working copy of a model as an integrator reads it:
//! the states, parameters, constants, quadratures, the (coefficient, remainder) pair of each
//! evolution row, the initial values, the quadrature integrands and the functions.  It carries NO
//! solver and NO extraction policy -- how a row is read into those members is the derived class's
//! business, and the two consumers differ: ODESLV_BASE divides each row by its coefficient to get
//! an explicit right-hand side, while a DAE consumer on IDAS wants the undivided pair as a residual.
//! Hoisted out of ODESLV_BASE when that second consumer arrived, exactly as the note there said.
////////////////////////////////////////////////////////////////////////
class BASE_DE
: public virtual FFModel
{
 protected:

  // ---- NAMING CONVENTION, and it matters: _m* below live in the MODEL's dag (FFModel::_dag); _v* and _p* live
  // ---- in THIS class's own _dag, which _SETUP() creates.  An unqualified _dag resolves to the SOLVER's, so any
  // ---- code touching an _m* vector must say FFModel::_dag explicitly.  Mixing them does not fail loudly: the two
  // ---- graphs can carry the same indices, so the wrong one reads whatever sits there (it segfaulted inside
  // ---- set_sparse until that call was qualified).
  // ---- the model description, extracted from FFModel and still in ITS dag ---------------------------------
  // _SETUP() inserts these into this class's own _dag, exactly as it used to insert the old base class's.
  std::vector<double>                  _dT;     //!< stage times, from the evolution domain's elements -- plus
                                                //!< the time points of any function evaluated off that partition
  std::vector<FFVar>                   _mT;     //!< the evolution variable
  std::vector<FFVar>                   _mX;     //!< states
  std::vector<FFVar>                   _mP;     //!< parameters
  std::vector<FFVar>                   _mC;     //!< constants
  std::vector<FFVar>                   _mQ;     //!< quadrature variables
  std::map<std::string,std::vector<FFVar>> _mInpLevels;
  //! @brief The FIXED time-invariant inputs and their values: constants of the extracted model, substituted into every
  //! expression read from the declaration -- the transitions' rows of a solved stop too, which _assemble_ic reads
  //! from the declaration after extraction (a transition reading a fixed input left it a free variable there).
  std::vector<FFVar> _mFixTgt, _mFixRep;

  //! @brief Per time-varying input, its node positions WITHIN an element, normalised to [0,1].  Size 1 and
  //! value 0 for a piecewise-constant control, in which case the interpolant is just the nodal value.
  std::map<std::string,std::vector<double>> _mInpNodes;  //!< a time-varying input -> its per-element levels, which
                                                         //!< enter as PARAMETERS (see _extract_from_model)
  //! the coefficient multiplying each derivative (1 if explicit), PER STAGE exactly like _mDE below: one entry
  //! when no input is time-varying, else _ns entries with that stage's input levels composed in.  A coefficient
  //! can depend on a time-varying input (a control-dependent holdup, say), so it needs the same substitution the
  //! right-hand side gets -- it was a flat vector while nothing read it, which would have silently handed a DAE
  //! consumer the wrong stage's levels.
  std::vector<std::vector<FFVar>>      _mLHS;

  //! GENERAL MASS-MATRIX FORM of the evolution rows, for a consumer that wants them UNDIVIDED (a DAE on
  //! IDAS).  Row k of stage s reads   sum over _mMASS[s][k] of (coefficient * d _mX[index] / dt)  +  _mRES[s][k] = 0 .
  //! The per-row list is SPARSE -- only the derivatives actually present -- so a COUPLED mass matrix is
  //! representable here, which _mLHS (one coefficient per state) cannot do: _mLHS is the DIAGONAL projection
  //! ODESLV needs, this is the general form.  Filled only when _wants_mass_rows(), so ODESLV never pays for it.
  std::vector< std::vector< std::vector< std::pair<size_t,FFVar> > > > _mMASS;
  //! The INITIAL rows as RESIDUALS, undivided, in declaration order.  _mIC holds the same rows reduced to
  //! one value per state, which is only faithful when each row is affine in the state it pins; these are what
  //! an initial-condition SOLVE needs.  Filled only when _wants_initial_rows().
  std::vector<FFVar>                   _mICRES;

  //! The model's derivative handle for each state, d _mX[i] / dt, in extraction order.  An INITIAL row may
  //! depend on dx/dt(0) in ANY way -- h( x(0), y(0), dx/dt(0) ) = 0 is the general form -- so a consumer
  //! SUBSTITUTES these for its own dx/dt variables (FFGraph::substitute handles auxiliary nodes, which a
  //! derivative is) rather than splitting the row, which would assume it is AFFINE in each derivative.
  std::vector<FFVar>                   _mDOT;

  //! @brief Plain DAG variables standing for the state time-derivatives, and for the LEFT state at a
  //! stop.  Created ONCE with the rest of the local model, beside _mDOT, because they are part of it:
  //! the IC system is the rows with every FFPartial(.,t) node substituted for one of these, so minting
  //! them per _build_ic_system() call accumulated ~4 variables in the model's dag per restart.  They
  //! are rebuilt whenever the model is, which is the point -- a set held across a re-extraction would
  //! name variables of the PREVIOUS dag.
  std::vector<FFVar>                   _mDotVar;
  std::vector<FFVar>                   _mLftVar;

  //! The CONSISTENT-INITIALISATION system, built once at extraction and owned here because it is the same
  //! for every consumer: the INTERIOR rows at t0 together with the INITIAL rows, with every FFPartial(.,t)
  //! SUBSTITUTED for a plain variable, in its own graph.  Nothing in it is ODE- or DAE-specific -- it never
  //! asks what FORM the rows are in, only that derivative nodes become unknowns -- so neither the mass-row
  //! decomposition nor a solver's local graph is involved.  The derivative unknowns are exactly those that
  //! survive substitution: an algebraic state contributes none because its derivative appears nowhere.
  //! @brief One assembled system: its graph, rows, unknowns and the sparsity KINSOL factorises.  TWO of
  //! these are built, ONCE each, at the end of extraction -- never per call, and never per stage:
  //!   _icStart  the INTERIOR rows at t0 together with the INITIAL rows;
  //!   _icStop   the INTERIOR rows together with CONTINUITY on the differential states, for every stop.
  //! They differ only in which rows arrive, which is §3.13's point that a stage restart IS a consistent
  //! initialisation.  Neither carries a stage index: the time-varying inputs are left as the placeholders
  //! _mUpVar and BOUND per stop, because stages do not carry different equations -- they carry the same
  //! rows at a different instant.  One build, one SFAD pattern, one CSC structure, so KLU keeps its
  //! SYMBOLIC factorisation across every restart.
  struct t_ICSys
  {
    FFGraph*                           dag = nullptr;
    std::vector<FFVar>                 row;      //!< the rows, in dag
    std::vector<FFVar>                 unk;      //!< the states, then the derivatives that appear
    std::vector<size_t>                dotOf;    //!< state index of each derivative unknown
    std::vector<FFVar>                 eval;     //!< [ rows ; the SFAD Jacobian entries ]
    std::vector<FFVar>                 all;      //!< every variable, in dVar order
    std::vector<double>                dEval, dVar, wrk;
    size_t                             nnz = 0;  //!< structural nonzeros of the Jacobian
    std::vector<size_t>                jrow, jcol, at;   //!< at[e]: CSC slot of SFAD entry e
    BASE_KINSOL::Sparsity              sp;
    std::vector<FFVar>                 evalL;    //!< the SFAD entries of dF/d(left state), and of
    std::vector<double>                dEvalL;   //!< dF/d(left derivative) after them
    std::vector<size_t>                jrowL, jcolL;
    size_t                             nnzL = 0, nLftCol = 0;
    std::vector<FFVar>                 evalP;    //!< the SFAD entries of dF/dp
    std::vector<FFVar>                 evalQ;    //!< the SFAD entries of dF/dq, q the input PLACEHOLDERS of both sides
    std::vector<double>                dEvalQ;   //!< (u(tau^+) then u(tau^-)): the chain to the levels is ic_sens's
    std::vector<size_t>                jrowQ, jcolQ;
    size_t                             nnzQ = 0;
    std::vector<double>                dEvalP;
    std::vector<size_t>                jrowP, jcolP;
    size_t                             nnzP = 0;
    //! @brief One LEVEL of the block lower-triangular form (INITIAL.DECOMPOSITION = BLOCK_TRIANGULAR): the diagonal
    //! blocks that read no unknown of a block at the same or a later level -- independent of each other, so solved
    //! together, by one Newton iteration whose Jacobian is block diagonal.  Built at setup with the system.
    struct t_Level
    {
      std::vector<size_t>              row, unk;  //!< indices into row / unk: the blocks of two unknowns or more
      size_t                           nblk = 0, big = 0;   //!< its diagonal blocks, the largest of them
      //! The SCALAR blocks of the level -- one row, one unknown -- solved without KINSOL (_ic_scalars): srow[i] in
      //! sunk[i].  saff[i]: the row is AFFINE in its unknown (FFInv, at setup: linear, or linear with a coefficient
      //! that reads other unknowns) -- one Newton step is its solution.  evalS: the rows, then their derivatives.
      std::vector<size_t>              srow, sunk;
      std::vector<char>                saff;
      std::vector<FFVar>               evalS;
      FFSubgraph                       sgS;
      std::vector<double>              dS;
      std::vector<FFVar>               evalF, evalJ;        //!< its rows; its rows and the SFAD entries within it
      FFSubgraph                       sgF, sgJ;            //!< their subgraphs, built at setup
      std::vector<double>              dF, dJ;
      std::vector<size_t>              jr, jc, at;          //!< local row, column and CSC slot of each entry
      BASE_KINSOL::Sparsity            sp;
    };
    std::vector<t_Level>               lev;      //!< the levels in order; empty: solved as one system
    size_t                             nblk = 0; //!< diagonal blocks of the block lower-triangular form
    size_t                             nscal = 0, naff = 0;   //!< its scalar blocks, those affine in their unknown
    std::string                        whyMono;  //!< why the system has no levels, when it was asked to
    std::vector<FFVar>                 hid;      //!< hidden levels, for DIAGNOSIS only -- never rows of the system
    std::vector<double>                dHid;
    size_t                             nLft = 0; //!< left-state placeholders in dVar, after the derivatives
    bool                               ok = false;
    //! @brief What evaluates the system, kept from one evaluation to the next: where each variable of `all` is (the
    //! index that FFGraph::eval otherwise builds at every call, one entry per variable -- the parameters among them),
    //! and the subgraph of each evaluation vector.  A stop of DAESLV evaluates its system a dozen times, and so does
    //! the adjoint of each output: with 402 parameters and 60 stops, 1.2 M heap blocks a solve (11 Dec 2026).
    std::unordered_map<FFVar::pt_idVar, std::pair<size_t,size_t>, hash_FFVarId> ndx;
    FFSubgraph                         sgRow, sgEval, sgP, sgQ, sgL, sgHid;
    //! @brief Evaluate @p n dependents @p pDep of subgraph @p sg at dVar
    void ev
      ( FFSubgraph& sg, size_t const n, FFVar const* pDep, double* vDep )
      { std::vector<size_t> const ln{ all.size() };  std::vector<FFVar const*> const lp{ all.data() };  std::vector<double const*> const lv{ dVar.data() };
        dag->eval( sg, ndx, wrk, (unsigned)n, pDep, vDep, ln, lp, lv ); }
    t_ICSys() = default;
    t_ICSys( t_ICSys const& ) = delete;               // owns its DAG
    t_ICSys& operator=( t_ICSys const& ) = delete;
    ~t_ICSys(){ delete dag; }
  };
  t_ICSys                              _icStart, _icStop;

  //! @brief Stop systems for the taus that carry a TRANSITION.  A transition replaces the continuity of
  //! exactly the post-jump states S+ that _transition_jumps() matched, so those stops have different
  //! ROWS from a plain stage boundary and cannot share _icStop.  One system per tau, each built once at
  //! extraction -- the parameterisation over inputs is unchanged, only the closing block differs.  OWNED: they were
  //! raw pointers deleted at the next extraction only, so every solver destroyed leaked its systems, each with a DAG
  //! of the rows -- one per interior point value of an output lifted by _lift_nonlinear_outputs, and one set per copy
  //! of the solver that a DAG makes for an FFODESLV / FFDAESLV operation (10 Dec 2026).
  std::vector< std::pair<double,std::unique_ptr<t_ICSys>> > _icStopAt;

  //! @brief The system the KINSOL callbacks are currently evaluating.  Set by _ic_solve() before the call;
  //! the callbacks are static trampolines and have nothing else to go on.
  t_ICSys*                             _icCur = nullptr;

  //! @brief The evolution rows BEFORE the per-stage input substitution, kept because the IC systems are
  //! built from them: once subst_inputs() has run, the input variable is gone from the expression and there
  //! is nothing left to parameterise.  _mMASS/_mRES stay as they are, per stage, for the integrator.
  std::vector< std::vector< std::pair<size_t,FFVar> > > _mMASSraw;
  std::vector<FFVar>                   _mRESraw;

  //! @brief The time-varying inputs, and one placeholder variable per input standing for its value at the
  //! instant the system is being solved at -- u(tau^+) at a stop, u(t0) at the start.  A jump row needing
  //! u(tau^-) as well gets a second set when transitions land; nothing reads one yet, so none is minted.
  std::vector<FFVar>                   _mTVInp, _mUpVar;

  //! @brief The LEFT-limit placeholders a transition may read: u(tau^-) per time-varying input, and
  //! dx/dt(tau^-) per differential state.  Same mechanism as _mLftVar, differing only in where the number
  //! comes from: u^- is the same Lagrange evaluation as u^+ on the element ENDING at tau, where x^- and
  //! dx^- are DATA the solver carries into the stop.  Only a jump reads them; a plain restart does not.
  std::vector<FFVar>                   _mUmVar, _mDotLftVar;

  //! @brief The system the last solve_ic()/restart_ic() used, for ic_sens() to linearise about.
  t_ICSys*                             _icLast = nullptr;

  // Hoisted from ODESLV_BASE 2026-10-22: it touches FFModel state only, and setup( IVP ) -- the
  // independent-copy form the FF operations use -- needs it of EITHER solver.
  //! @brief Take the model declaration of @p IVP (_usr and the control flags, shallow on the same user DAG, which
  //! is not owned) so that a following setup() yields an independent solver.  Everything extraction derives --
  //! dimensions, _ndxSEN, minted levels, the stage partition -- is recomputed by that setup(), not copied.
  //! (2026-09-29: the legacy description path -- set_dag/set_time/set_state/set_parameter/set_constant/
  //! set_differential/set_initial/set_quadrature/set_function -- is retired: a model is declared through FFModel.)
  void _copy_description
    ( BASE_DE const& IVP )
    {
      FFModel::set( IVP._usr._dagUsr );
      _usr = IVP._usr;
      _decisionFlag = IVP._decisionFlag;
    }

  //! @brief The parameter indices the sensitivity runs over, in FFModel's CANONICAL CONTROL ORDER, so
  //! direction j is DOF j of the control vector and control_columns() slices the gradient.  Empty registry
  //! -> 0.._np-1, i.e. every parameter, which is the behaviour before controls were honoured.
  std::vector<size_t> _ndxSEN;
  size_t _nsen = 0;      //!< number of sensitivity DIRECTIONS (_ndxSEN.size()); _np counts PARAMETERS
  // Hoisted from ODESLV_BASE 2026-10-23, with the resolver it calls: without it DAESLV never
  // re-resolves after register_control(), so sensitivity_index() stays as setup() left it and the
  // FF operations' nsen == n_control_dof() check fails on any map after the first.
  //! @brief The control registry changed.  If the model is already extracted, re-resolve the sensitivity
  //! directions: that reads only extraction outputs (_mP, _mInpLevels), and CVODES sizes its sensitivity memory
  //! per solve, so no re-extraction is needed.  Lets a DAG operation reset the registry after setup().
  void _on_controls_changed
    () override
    { if( _dag ) _resolve_sensitivity_index(); }

  bool _resolve_sensitivity_index();
  //! @brief The sensitivity directions where NO control is registered: every parameter, in the order in which the
  //! gradient's rows are returned -- the parameters' own.  A solver whose working parameters are not laid out as the
  //! declared DOFs (DAESLV, for a model distributed in space) answers with its bijection.
  virtual std::vector<size_t> _sensitivity_default
    ()
    const
    { std::vector<size_t> v( _np );  for( size_t i=0; i<_np; ++i ) v[i] = i;  return v; }

  //! @brief Stamps of the content of the solver, for the DAG operations that hold a copy of it (mc::FFHOME, see
  //! uid()): one per set of sensitivity directions resolved since the last setup.
  std::map<std::vector<size_t>,size_t> _uidOfDir;
  size_t _uid = 0;
  //! @brief The stamp of the directions just resolved: drawn on their first occurrence since the last setup.
  void _uid_stamp
    ()
    { auto it = _uidOfDir.find( _ndxSEN );
      if( it == _uidOfDir.end() ) it = _uidOfDir.emplace( _ndxSEN, ffhome_uid() ).first;
      _uid = it->second; }
  //! @brief A setup of the model: another content, other stamps.
  void _uid_reset
    ()
    { _uidOfDir.clear(); _uid = 0; }
  //! @brief An independent copy of @p IVP -- the same description, options and registered controls: its stamps.
  void _uid_from
    ( BASE_DE const& IVP )
    { _uidOfDir = IVP._uidOfDir; _uid_stamp(); }

  //! @brief Worst |hidden level| at the last stop that carried a declared jump; 0 where none applies.
  double                               _icHidRes = 0.;

  //! @brief Sensitivities of the LEFT state and its derivative at a stop, (s^-, s'^-) by parameter.
  //! Set by the consumer before restart_ic(); without them ic_sens() treats the left state as constant,
  //! which is wrong wherever a jump law reads it.
  std::vector< std::vector<double> > _icLeftSens, _icLeftSensDot;

  //! @brief Left-limit derivative values at a stop, alongside _icLeft.
  std::vector<double>                  _icLeftDot;

  //! @brief Element boundaries of the evolution domain, to find the element a stop falls in.
  std::vector<double>                  _mElemBnd;

  //! @brief Per time-varying input, the PARAMETER index of each of its level DOFs, so a stop can read the
  //! level values out of the parameter vector it is given.
  std::vector< std::vector<size_t> >   _mInpParNdx;

  //! Each evolution row with EVERY time derivative set to zero, per stage: _mRES[s][k].
  std::vector< std::vector<FFVar> >    _mRES;
  std::vector<std::vector<FFVar>>      _mIC;    //!< initial values (one entry: no state discontinuities)
  std::vector<std::vector<FFVar>>      _mDE;    //!< right-hand sides (one entry)
  std::vector<std::vector<FFVar>>      _mQUAD;  //!< quadrature integrands (one entry)
  std::vector<std::map<size_t,FFVar>>  _mFCT;   //!< functions, per stage time: index -> expression (tau_k^-)
  //! @brief Function terms read on the PLUS side of an interior stage time tau_k, where the stop is SOLVED
  //! (_stop_is_solved): evaluated on the stop system's solution, at the start of stage k.  Empty otherwise -- a
  //! mapped stop composes its map into the term, which then sits in _mFCT[k] -- and at t0 and the final time, whose
  //! two sides are one point.
  std::vector<std::map<size_t,FFVar>>  _mFCTp;

  //! @brief 4.10 (2026-10-09): a POINT-FORM output, add_output( f, {t}, {tau}, {side} ), becomes the evaluation
  //! FFEval( f, t, tau, side ) before the evolution-direction reduction, so it is served like the expression form
  //! add_output( OpE( f, t, tau, side ) ).  Before, the integrator ignored an output's point: it read f at the FINAL
  //! time (a state: silently the wrong value) or failed on a time-varying input ("missing variable").  Hoisted from
  //! ODESLV_BASE (2026-11-12): DAESLV had kept that defect.  Under the method of lines the working model's outputs
  //! are expressions already (declare_semidiscrete), so this finds nothing to do there.
  bool _on_before_reduction
    ()
    override
    {
      if( !_evolution_dom_var.dag() ) return true;
      FFEval OpE;
      for( auto& fct : _mFct ){
        auto const it = fct.point.find( _evolution_dom_var );
        if( it == fct.point.end() ) continue;
        if( fct.point.size() != 1 ){
          _extractError = "a point output fixes a coordinate other than the evolution direction (" + fct.var.name()
                        + "): the integrator has no other direction";
          return false;
        }
        auto const is = fct.side.find( _evolution_dom_var );
        int const side = ( is != fct.side.end() && is->second == FFDom::PLUS )? (int)FFDom::PLUS: (int)FFDom::MINUS;
        fct.var = OpE( fct.var, _evolution_dom_var, it->second, side );
        fct.point.clear();  fct.side.clear();
      }
      return true;
    }

  //! @brief Lift the NONLINEAR outputs of the DECLARATION into hidden STATES (7 Nov 2026): before FFModel::setup, an
  //! output that is a nonlinear function h of reductions in t -- integrals over the horizon, values at a time -- is
  //! rewritten as ONE point evaluation at the end of the horizon of h over hidden states: an integral int g dt
  //! becomes the quadrature state q' = g, q(0) = 0; a value e(x(tau)) at an interior tau the frozen state s' = 0,
  //! s(0) = 0 with the transition s(tau+) = e(x(tau-)); a value at the end stays in place; one hidden state per
  //! DISTINCT reduction, shared by the outputs reading it.  Everything downstream then sees a standard model: one
  //! record per output, the adjoint ONE backward problem per output seeded with dh/d(q, s) at the end, the forward
  //! sensitivities those of a point output, the value a state's.  An affine combination of reductions is left to the
  //! record machinery (OCFESLV's own capture of evolution-direction reductions in outputs -- f(INT R) as f(cap),
  //! evaluated once at completion -- is this mechanism's counterpart on the collocation side).  Called by the solvers'
  //! setup() on the declaration they set up -- the semi-discrete one under the method of lines.
  bool _lift_nonlinear_outputs();


  std::string _extractError;                    //!< why the last extraction failed

  size_t _ns = 0;        //!< number of stages: _dT.size()-1
  mutable bool _explicitIC_cached = false, _explicitIC = false;   //!< explicit_initial_conditions(), once per model
  size_t _nx = 0;        //!< number of states
  size_t _nx0 = 0;       //!< number of initial values
  size_t _nc = 0;        //!< number of constants
  size_t _np = 0;        //!< number of parameters
  size_t _nq = 0;        //!< number of quadratures
  size_t _nf = 0;        //!< number of state functions (ROWS of val_function(): a distributed output has one per stage time)
  //! the block [first, count] of each user output (in add_output() order) among the functions / val_function()
  std::vector< std::pair<size_t,size_t> > _blkFct;

  //! @brief POLICY HOOK.  One evolution row has been read as  L * dx_i/dt + R  by _split_in; decide what the
  //! consumer stores for state @p i.  Return false to skip the row.  The two consumers differ here and ONLY
  //! here: ODESLV_BASE refuses a vanishing L (that row is algebraic) and divides through to get an explicit
  //! right-hand side; a DAE consumer on IDAS keeps L == 0 as a constraint and stores the pair UNDIVIDED, so
  //! that the residual is  F_i = lhs[i] * dy_i/dt - de[i]  in both cases.
  virtual bool _read_evolution_row
    ( FFVar const& L, FFVar const& R, size_t i, std::vector<FFVar>& lhs, std::vector<FFVar>& de )
    = 0;

  //! @brief Whether to keep the evolution rows in their GENERAL mass-matrix form, M.dx + R, as well as
  //! divided.  Now TRUE by default: the undivided rows are what the shared consistent-initialisation
  //! system is built from, so every consumer holds them, and the divided form is being phased out.
  virtual bool _wants_mass_rows
    ()
    const
    { return true; }

  //! @brief Whether this consumer is stopped by the model's dynamic form.  The default refuses whatever
  //! dynamic_form() flags, which is what an explicit integrator wants.  A DAE consumer on IDAS accepts the
  //! two forms that exist precisely for it -- a coupled mass matrix (decoupled == false) and algebraic
  //! states -- and keeps the rest of the refusals; it decides that from the STRUCTURED fields, not the message.
  virtual bool _blocked_by_dynamic_form
    ()
    const
    { return !dynamic_form().blocker.empty(); }

  //! @brief Whether the consumer can SOLVE the INITIAL rows rather than evaluate them once.  False refuses
  //! rows implicit in each other at setup, which is right for a consumer that only evaluates _mIC; a
  //! consumer with an initial-condition solve overrides it and takes them.
  virtual bool _solves_initial_rows
    ()
    const
    { return true; }

  //! @brief Whether to keep the INITIAL rows as residuals as well as values.  Now TRUE by default: the
  //! divided form _mIC is being phased out in favour of solving the rows jointly with the dynamics
  //! residual at t0, in BOTH solvers, so the rows themselves are what every consumer should hold.  The
  //! hook stays virtual for a consumer that genuinely wants neither.
  virtual bool _wants_initial_rows
    ()
    const
    { return true; }

  //! @brief Where the DERIVATIVE unknowns start in an IC system's value array: after t, the states, the
  //! parameters, the constants and BOTH input placeholder blocks.  One accessor because this offset was
  //! recomputed in five places, and adding the u(tau^-) block shifted it in two of them only -- the
  //! symptom being a solve that silently read the derivatives one block early.
  size_t _ic_dot0
    ()
    const
    { return 1 + _nx + _np + _nc + _mUpVar.size() + _mUmVar.size(); }

  //! @brief The knobs of the IC solve, from the consumer's own INITIAL group.  A hook rather than a
  //! member: the knobs belong to the solver's one `options` object, as everywhere else, and BASE_DE
  //! has none.  The default is the plain KINSOL defaults, which is what a consumer with no INITIAL group
  //! would have got anyway.
  virtual BASE_KINSOL::Knobs _ic_knobs
    ()
    const
    { return BASE_KINSOL::Knobs(); }

  //! @brief Is the state just after a stop the SOLUTION of a stop system (DAESLV: the stage's rows, with continuity
  //! or the declared jumps as rows, the algebraic states re-solved) rather than an explicit map of the state just
  //! before it (ODESLV: the divided per-stage map _mIC)?  Two consequences, both read from here: a solved stop takes
  //! a transition as rows -- the divided form can only express an EXPLICIT map, so it refuses an implicit one, a
  //! refusal that must not reach a consumer with no use for _mIC -- and an output term on the PLUS side of a stage
  //! time reads that solution (_mFCTp), where a mapped stop composes its map into the term instead.
  virtual bool _stop_is_solved
    ()
    const
    { return false; }

  //! @brief Whether the consistent-initialisation systems are solved by their block lower-triangular form (the
  //! consumer's INITIAL.DECOMPOSITION = BLOCK_TRIANGULAR) rather than as one system.  A hook, as _ic_knobs.
  virtual bool _ic_block_triangular
    ()
    const
    { return false; }

  //! @brief _ic_block_triangular(), or CRONOS_IC_DECOMPOSITION = BLOCK_TRIANGULAR | MONOLITHIC when set (a corpus
  //! sweep without editing the drivers).  Read at setup, where the decomposition is built, and at each solve.
  bool _ic_decompose
    ()
    const
    {
      if( char const* e = std::getenv( "CRONOS_IC_DECOMPOSITION" ) ){
        std::string const v( e );
        if( v == "BLOCK_TRIANGULAR" ) return true;
        if( v == "MONOLITHIC" ) return false;
      }
      return _ic_block_triangular();
    }

  //! @brief Whether the records of OUTPUT.RESRECORD are INTERPOLATED (the consumer's OUTPUT.RECORDING) rather than
  //! points the integrator is told to stop at.  CRONOS_RECORDING = INTERPOLATED | AT_STOPS overrides the option, for a
  //! corpus-wide comparison of the two.
  static bool _record_interpolated
    ( bool const option )
    {
      if( char const* e = std::getenv( "CRONOS_RECORDING" ) ){
        std::string const v( e );
        if( v == "INTERPOLATED" ) return true;
        if( v == "AT_STOPS" ) return false;
      }
      return option;
    }

  //! @brief Whether to take the explicit fast path where every INITIAL row pins one state linearly with
  //! no derivative.  There the divided form is exact and a Newton iteration buys nothing, so this is on
  //! by default; a consumer exposes it so the solve can be forced for comparison.
  virtual bool _ic_bypass_explicit
    ()
    const
    { return true; }

  //! @brief Whether every state must be given its derivative EXPLICITLY by some row.  True for an explicit
  //! integrator; a DAE consumer overrides to false, since an algebraic state has no such row by definition.
  virtual bool _require_explicit_rows
    ()
    const
    { return true; }

  //! @brief Fill the description above from this model.  False, with _extractError set, when the model is not one
  //! an integrator can take (dynamic_form().blocker says why) or a row is not solvable for the derivative it
  //! defines.  Folded in here rather than put in a class of its own: these are THIS solver's working copies, and
  //! a second consumer -- a DAESLV on IDAS, which would want the _mLHS/_mDE pair as a residual -- is the moment
  //! to hoist them, not before.
  bool _extract_from_model
    ();

 public:

  //! @brief Integrator status (was BASE_DE::STATUS -- a solver's verdict, not a model's)
  enum STATUS{
     NORMAL=0,  //!< Normal execution
     FAILURE,   //!< Integration breakdown
     FATAL      //!< Interruption due to errors in third-party libraries
  };

  //! @brief Flat index, in the parameter vector (var_parameter() order -- the vector FFODESLV's operator() takes),
  //! of the START of element block @p ndx_el of the declared input @p var: the same contract as
  //! OCFESLV::pos_input.  A time-invariant input has a single block (@p ndx_el ignored).  A distributed input
  //! has one block per element of its evolution domain, keyed in @p ndx_el by that domain variable (element 0
  //! if absent); within a block its n_node nodal DOFs are contiguous, at pos_input(...) + j.  Throws if @p var
  //! is not an input of the extracted model or the element is out of range.  Valid after setup().
  size_t pos_input
    ( FFVar const& var, std::map<FFVar,size_t,lt_FFVar> const& ndx_el = std::map<FFVar,size_t,lt_FFVar>() )
    const
    {
      auto const ndx = parameter_index( var );
      if( ndx.empty() ) throw std::runtime_error( "ODESLV::pos_input ** " + var.name() + " is not a parameter-input of the extracted model\n" );
      auto const itn = _mInpNodes.find( var.name() );
      if( itn == _mInpNodes.cend() ) return ndx[0];               // time-invariant: one block
      size_t const n_node = itn->second.size()? itn->second.size(): 1;
      size_t e = 0;
      if( !_mT.empty() ){ auto const ite = ndx_el.find( _mT[0] ); if( ite != ndx_el.cend() ) e = ite->second; }
      if( (e+1)*n_node > ndx.size() ) throw std::runtime_error( "ODESLV::pos_input ** element out of range for " + var.name() + "\n" );
      return ndx[ e*n_node ];
    }

  //! @brief The nodal DOF count of one element block of input @p var (1 for a time-invariant input).
  size_t size_input
    ( FFVar const& var )
    const
    {
      auto const itn = _mInpNodes.find( var.name() );
      return ( itn == _mInpNodes.cend() || itn->second.empty() )? 1: itn->second.size();
    }

  //! @brief Write the DOF values of declared input @p w (input_dofs order) into the flat parameter vector @p P
  //! (size np(), var_parameter() order) -- the ODESLV counterpart of OCFESLV::set_input_values.  Returns false if
  //! @p w is not a parameter-input, the value count is wrong, or @p P is too short.  Valid after setup().
  bool set_parameter_values
    ( FFVar const& w, std::vector<double> const& vals, std::vector<double>& P )
    const
    {
      auto const ndx = parameter_index( w );
      if( ndx.empty() || vals.size() != ndx.size() || P.size() < _np ) return false;
      for( size_t k=0; k<ndx.size(); ++k ) P[ ndx[k] ] = vals[k];
      return true;
    }

  //! @brief Read the DOF values of declared input @p w (input_dofs order) from the flat parameter vector @p P.
  //! Empty if @p w is not a parameter-input or @p P is too short.
  std::vector<double> get_parameter_values
    ( FFVar const& w, std::vector<double> const& P )
    const
    {
      auto const ndx = parameter_index( w );
      std::vector<double> v;
      if( ndx.empty() || P.size() < _np ) return v;
      for( size_t k : ndx ) v.push_back( P[k] );
      return v;
    }

  //! @brief Build the flat parameter vector @p P and constant vector @p c from values given BY NAME: every declared
  //! input (except a fixed one) and every constant, exactly once, each a value list in input_dofs() order or a
  //! generator.  Returns false with the reason in @p err on an unknown or duplicate entry, a wrong count, or a
  //! missing input or constant.
  bool assemble_values
    ( std::vector<FFModel::InputVal> const& vIn, std::vector<double>& P, std::vector<double>& c, std::string& err )
    const
    {
      P.assign( _np, 0. );  c.assign( var_constant().size(), 0. );
      return resolve_values( vIn,
        [&]( FFVar const& u, std::vector<double> const& v, std::string& e ){
          if( parameter_index( u ).empty() ){
            e = u.name() + " is neither a parameter-input nor a constant of the extracted model"
              + std::string( fixed_input( u )? " (it is fixed)": "" );
            return false;
          }
          if( !set_parameter_values( u, v, P ) ){
            e = u.name() + " has " + std::to_string( parameter_index( u ).size() ) + " DOFs, but "
              + std::to_string( v.size() ) + " values were given";
            return false;
          }
          return true; },
        [&]( size_t k, double v ){ c[k] = v; },
        err );
    }
  //! @brief The declared input a parameter @p p belongs to, and p's DOF index within it (element-major for
  //! a distributed input, 0 for a time-invariant one): the inverse of parameter_index().  Returns false if
  //! @p p is not a parameter of the extracted model.  Valid after setup().
  bool input_of_parameter
    ( FFVar const& p, FFVar& w, size_t& dof ) const
    {
      for( auto const& [win, dom] : var_declared_input() ){
        auto const ndx = parameter_index( win );
        for( size_t j = 0; j < ndx.size(); ++j )
          if( _mP[ ndx[j] ].id().second == p.id().second ){ w = win; dof = j; return true; }
      }
      return false;
    }

  //! @brief The parameter indices (in var_parameter() order) of the DOFs of the declared input @p w: one
  //! for a time-invariant input, its minted levels for a distributed one, empty if @p w is not an input of
  //! the extracted model.  Valid after setup().  This is the layout query fdiff_seed_all() relies on --
  //! time-invariant parameters come FIRST in the extracted order, so no positional assumption holds.
  std::vector<size_t> parameter_index
    ( FFVar const& w ) const override
    {
      std::vector<FFVar> dofs;
      auto const itl = _mInpLevels.find( w.name() );
      if( itl != _mInpLevels.cend() ) dofs = itl->second; else dofs.assign( 1, w );
      std::vector<size_t> ndx;
      for( auto const& d : dofs )
        for( size_t i=0; i<_np; ++i ) if( _mP[i].id().second == d.id().second ){ ndx.push_back( i ); break; }
      return ndx;
    }
 public:

  /** @{
   */
  //! @brief Sizes of the extracted description, and why the last extraction failed.  These report members
  //! _extract_from_model() fills, so they belong beside them rather than in one consumer: an ODE and a DAE
  //! solver answer them identically.
  //! @brief Number of state functions (was BASE_DE::nf)
  size_t nf
    ()
    const
    { return _nf; }

  //! @brief The block of output @p ndx (in add_output() order) in val_function(): (first, count).  A scalar output
  //! takes ONE value; an output DISTRIBUTED over the evolution direction takes one value per kept STAGE TIME,
  //! in time order.  (max, 0) if setup() has not run or @p ndx is out of range -- the convention of
  //! OCFESLV::blk_fct, so a script reads the outputs of ANY solver alike (WORKPLAN 2.2, 1.7).  Here rather
  //! than in one solver, because _blkFct is built by the shared extraction and DAESLV has outputs too.
  std::pair<size_t,size_t> blk_fct
    ( size_t const ndx )
    const
    {
      return this->is_setup() && ndx < _blkFct.size()? _blkFct[ndx]
                                                     : std::make_pair( std::numeric_limits<size_t>::max(), size_t(0) );
    }


  //! @brief Number of states (was BASE_DE::nx)
  size_t nx
    ()
    const
    { return _nx; }

  //! @brief Rows of the consistent-initialisation system (INTERIOR at t0 + INITIAL), in _icDag.
  std::vector<FFVar> const& ic_rows
    ()
    const
    { return _icStart.row; }

  //! @brief Its unknowns: the states, then the state derivatives that appear in some row.
  //! @brief The block lower-triangular form of the START system as setup built it (INITIAL.DECOMPOSITION =
  //! BLOCK_TRIANGULAR): its diagonal blocks, its levels and its largest block; all 0 where none was built.
  struct ICDecomposition { size_t blocks = 0, levels = 0, largest = 0, unknowns = 0, scalars = 0, affine = 0; };
  ICDecomposition ic_decomposition
    ()
    const
    { ICDecomposition D;  D.blocks = _icStart.nblk;  D.levels = _icStart.lev.size();  D.unknowns = _icStart.unk.size();
      D.scalars = _icStart.nscal;  D.affine = _icStart.naff;
      for( auto const& L : _icStart.lev ) D.largest = std::max( D.largest, L.big );
      return D; }

  std::vector<FFVar> const& ic_unknowns
    ()
    const
    { return _icStart.unk; }

  //! @brief Whether every INITIAL row pins one state EXPLICITLY (x_i - c, no other state, no derivative).
  //! Then the divided form is exact and a Newton solve buys nothing -- the common case, worth bypassing.
  bool explicit_initial_conditions
    ()
    const;

  //! @brief Reinitialise consistently at a stop at time @p tau: the evolution rows in force after it,
  //! together with CONTINUITY on the differential states, the left state @p xleft as data.  The same solve
  //! as at t0 -- a stage restart is a consistent initialisation, not a separate mechanism (plan §3.13).
  //! The system is NOT rebuilt here: it was assembled once at extraction, and all that varies between
  //! stops is @p tau and the input values bound from it, so KLU keeps its symbolic factorisation across
  //! every restart.  Takes the stop TIME rather than a stage index, because a transition's tau need not
  //! fall on a stage boundary.
  BASE_KINSOL::Report restart_ic
    ( double const tau, std::vector<double> const& xleft, std::vector<double>& x, std::vector<double>& dx,
      BASE_KINSOL::Knobs const& k, std::vector<double> const& par = std::vector<double>(),
      std::vector<double> const& dxleft = std::vector<double>() )
    { _icLeftDot = dxleft;
      t_ICSys* S = &_icStop;                      // a stop that carries a TRANSITION has its own rows
      for( auto const& [t0,Sj] : _icStopAt )
        if( std::fabs( t0 - tau ) <= options.TTOL ){ S = Sj.get(); break; }
      if( !S->ok ){ BASE_KINSOL::Report R;
        R.message = _extractError.empty()? "no restart system was built": _extractError; return R; }
      _icLeft = xleft;
      BASE_KINSOL::Report const R = _ic_solve( *S, tau, x, dx, k, par );
      _icLeft.clear();  _icLeftDot.clear();
      // _icLeftSens is NOT cleared here: ic_sens() runs after this returns and needs it.  The consumer
      // sets it afresh at every stop, and solve_ic() clears it so t0 cannot inherit a stale one.
      return R; }

  //! @brief Hand ic_sens() the left-state sensitivities (s^-, s'^-) that a stop needs.  Cleared by
  //! restart_ic() once used, as _icLeft is.
  void set_ic_left_sens
    ( std::vector< std::vector<double> > const& s, std::vector< std::vector<double> > const& sd )
    { _icLeftSens = s;  _icLeftSensDot = sd; }

  // Hoisted from ODESLV_BASE 2026-10-22: _mP is BASE_DE's, and the FF operations need this of
  // EITHER solver -- DAESLV could not satisfy their contract without it.
  //! @brief The parameter vector the solver actually integrates against: the time-invariant inputs and,
  //! for each time-varying input, its minted per-element nodal values -- in _mP order, the order np()
  //! counts and the sensitivity directions index.  Exposed because fdiff() needs FFVars to differentiate
  //! against and the minted levels are reachable nowhere else.
  std::vector<FFVar> const& var_parameter
    () const
    { return _mP; }

  // Hoisted from ODESLV_BASE 2026-10-22: the FF operations check sensitivity_index().size() against
  // n_control_dof() for EITHER solver, and FFModel's default returns none -- so DAESLV's first map
  // could never resolve.
  //! @brief The parameter indices the sensitivity runs over -- FFModel's canonical control order, so
  //! direction j is DOF j of the control vector.  Every parameter when no control is registered.
  std::vector<size_t> const& sensitivity_index
    () const override
    { return _ndxSEN; }

  //! @brief Stamp of the content of the solver -- the model as set up and the sensitivity directions that its
  //! registered controls make -- by which a DAG that holds a COPY of the solver finds it again (mc::FFHOME,
  //! mc::ffhome_uid): drawn at setup for each set of directions, found again when the controls return to a set
  //! they had, and kept by a copy (setup( other )).  0 before setup.
  size_t uid
    () const
    { return _uid; }

  //! @brief One recorded point of a trajectory: a time and a flat value block.  Hoisted from
  //! ODESLV_BASE on 2026-10-21 so DAESLV records the SAME way rather than in parallel -- both
  //! solvers derive from this class, as they do for solve_ic/ic_sens/ic_adjoint.

  struct Results
  {
    //! @brief Constructors
    Results
      ( double const& tk, unsigned const nx1, double const* x1,
        unsigned const nx2=0, double const* x2=nullptr ):
      t( tk )
      { x.resize( nx1+nx2 );
        unsigned int ix=0;
        for( ; ix<nx1; ix++ )      x[ix] = x1[ix];
        for( ; ix<nx1+nx2; ix++ )  x[ix] = x2[ix-nx1]; }
    Results
      ( Results const& res ):
      t( res.t ), x( res.x )
      {}
    //! @brief Time point
    double t;
    //! @brief Solution point
    std::vector<double> x;
  };

  //! @brief Sensitivities of the consistent initial data w.r.t. the parameters, from the system LAST
  //! solved: @p dxdp[j][i] = d x_i / d p_j and @p ddxdp[j][i] = d (dx_i/dt) / d p_j.  Call it directly
  //! after solve_ic() or restart_ic(), whose solution it linearises about.
  //!
  //! It solves ( dF/dz ) . ( dz/dp ) = - dF/dp.  LINEAR, in the SAME Jacobian the state solve just
  //! used, with one right-hand side per parameter -- so no Newton, and no second derivation of the
  //! initial condition to drift from the first.  t0, a plain restart and a transition are the same
  //! system with different closing rows, so this is ONE routine for all three.
  bool ic_sens
    ( std::vector< std::vector<double> >& dxdp, std::vector< std::vector<double> >& ddxdp );

  //! @brief The ADJOINT of a stop: carry the co-state across it, backward.  Given v^+ = dG/dx^+ on the
  //! right of the stop at @p tau, with the stop's solution (@p xplus, @p dxplus) and its data (@p xleft,
  //! @p dxleft), it solves the TRANSPOSE of the system ic_sens() differentiates forward:
  //!     ( dF/dz )^T mu = [ v^+ ; 0 ]
  //!     v^-  = - ( dF/dx^- )^T mu        (and the dx^- block into @p dvminus)
  //!     dG/dp += - ( dF/dp )^T mu        (the stop's OWN contribution, as -dF/dp is forward)
  //! For a plain continuity stop this reduces to v^- = v^+ on the differential states.  The same
  //! Jacobian, the same dF/dx^- and dF/dp blocks: nothing is derived a second time.
  bool ic_adjoint
    ( double const tau, std::vector<double> const& xleft, std::vector<double> const& dxleft,
      std::vector<double> const& xplus, std::vector<double> const& dxplus,
      std::vector<double> const& vplus, std::vector<double> const& par,
      std::vector<double>& vminus, std::vector<double>& dvminus, std::vector<double>& dGdp );

  //! @brief The initial-condition system AT ITS SEED, for diagnosing a singular or failing solve:
  //! the seed @p z0, the residual @p F there, and the dense Jacobian @p J, COLUMN-major (J[r + n*c]),
  //! n = ic_unknowns().size().  It drives the very callbacks KINSOL drives, so what comes back is what
  //! the solver sees rather than a reconstruction of it.  False if no system was built.
  bool ic_probe
    ( std::vector<double>& z0, std::vector<double>& F, std::vector<double>& J,
      std::vector<double> const& par = std::vector<double>() );

  //! @brief Worst |hidden constraint level| at the last stop that carried a DECLARED JUMP, 0 if none.
  //! Zero on a reduced model whose jump respects the manifold, and on any index-0/1 model, which has no
  //! hidden levels at all.
  double ic_hidden_residual
    ()
    const
    { return _icHidRes; }

  //! @brief State index of each derivative unknown of the start system, i.e. which state the unknown
  //! after the first ic_unknowns().size() - nx entries differentiates.
  std::vector<size_t> const& ic_dot_of
    ()
    const
    { return _icStart.dotOf; }

  //! @brief Solve the consistent-initialisation system, leaving the result in @p x and @p dx.  The ONE
  //! entry point both solvers take at t0: ODESLV through _IC_D_STA, DAESLV through its setup, so the
  //! initial state and its derivative come from the same system on both sides rather than from two.
  BASE_KINSOL::Report solve_ic
    ( std::vector<double>& x, std::vector<double>& dx, BASE_KINSOL::Knobs const& k,
      std::vector<double> const& par = std::vector<double>() );

  //! @brief The model's d _mX[i] / dt handles, to substitute out of the INITIAL rows.
  std::vector<FFVar> const& state_derivatives
    ()
    const
    { return _mDOT; }

  //! @brief The INITIAL rows as residuals, undivided; empty unless the consumer asked for them.
  //! THE CONSISTENT-IC SYSTEM.  In general an INITIAL row may depend on a state's TIME DERIVATIVE at the
  //! initial point, so the solve cannot be posed over the states alone: its unknowns are (x, dx/dt) and its
  //! equations are these rows TOGETHER WITH the INTERIOR rows evaluated at t0, which are what relate dx/dt
  //! to x.  The dx/dt unknowns are only the DIFFERENTIAL ones -- an algebraic state's derivative appears in
  //! no row -- so the system is square when the number of INITIAL rows equals the number of differential
  //! states.  For the index-3 pendulum that is 4 rows against 4 differential states among 5, giving 9
  //! equations in 9 unknowns.  This is the same system IDACalcIC(IDA_YA_YDP_INIT) solves, with the id
  //! vector saying which half of x is given.
  //! CAUTION: these live in the WORKING model's dag, not necessarily FFModel::_dag -- the reduction mints
  //! its auxiliaries there -- so evaluate each through its OWN row.dag().  The two graphs can carry the
  //! same indices, which is the trap the naming-convention note above records.
  std::vector<FFVar> const& initial_rows
    ()
    const
    { return _mICRES; }

  //! @brief Number of constants
  size_t nc
    ()
    const
    { return _nc; }

  //! @brief Number of parameters (was BASE_DE::np)
  size_t np
    ()
    const
    { return _np; }

  //! @brief Number of quadratures (was BASE_DE::nq)
  size_t nq
    ()
    const
    { return _nq; }

  //! @brief Number of stages (was BASE_DE::ns)
  size_t ns
    ()
    const
    { return _ns; }

  //! @brief Why the last setup() failed to extract the model; empty after a successful one.  Usually the
  //! dynamic_form() blocker: the model is distributed, or a boundary-value problem in the evolution direction, or
  //! its derivatives are coupled through a mass matrix.
  std::string const& extract_error
    ()
    const
    { return _extractError; }
  /** @} */

 protected:

  //! @brief Residual and dense Jacobian of the IC system, for BASE_KINSOL.
  static void _ic_scatter( BASE_DE* M, int const n, double const* z );

  static int _ic_res
    ( int const n, double const* z, double* f, void* user );
  static int _ic_jac
    ( int const n, double const* z, double* J, void* user );
  static int _ic_spjac
    ( int const n, double const* z, double* val, void* user );
  //! @brief The IC system's Jacobian at @p z, FACTORISED for ic_sens / ic_adjoint: KLU on the system's own pattern
  //! (S.sp, the one the IC solve factorises) when the integrator's knobs say SPARSE, dense otherwise -- the rule the
  //! IC solve follows since 6 Nov 2026 (DAESLV_mol's 12 000-unknown system factorised dense, 230 s a solve).
  //! @p transposed for the adjoint.  @p F receives the matrix, solver and a work vector; the caller frees them.
  struct t_ICFactor { SUNMatrix A = nullptr; SUNLinearSolver LS = nullptr; N_Vector b = nullptr;
                      void free(){ if( LS ) SUNLinSolFree( LS ); if( A ) SUNMatDestroy( A ); if( b ) N_VDestroy( b ); LS = nullptr; A = nullptr; b = nullptr; } };
  bool _ic_factor
    ( t_ICSys& S, size_t const n, double const* z, SUNContext ctx, bool const transposed, t_ICFactor& F );

  //! @brief Every variable the IC rows are evaluated against, in _dIcVar order.
  std::vector<FFVar> const& _icUnkAll
    ()
    const
    { return _icCur? _icCur->all: _icStart.all; }

  //! @brief The starting point: the declared references (virtual, so OCFESLV's sampling is honoured).
  std::vector<double> _ic_seed
    ()
    const
    { // ref() is the EFFECTIVE reference -- the reference function at the domains' reference
      // coordinates, else the scalar reference, else 0 -- and it resolves against the working model and
      // the declared one alike.  _classification_reference() does not: it returned 0 for every state on a
      // model whose ref() returned exactly what update_ref() had set, which left every IC solve starting
      // at the ORIGIN.  Invisible while the INITIAL rows were linear, since Newton reaches the root from
      // anywhere; fatal once they are not (plan §3.16).
      std::vector<double> sref( _nx, 0. );
      for( size_t i = 0; i < _nx && i < _mX.size(); ++i ) sref[i] = ref( _mX[i] );
      return sref; }

  //! @brief The element-local Lagrange interpolant of @p nodal at @p sc, with @p sn the node positions
  //! normalised to [0,1].  Templated so there is ONE basis in the code: subst_inputs() instantiates it on
  //! FFVar to bake the interpolant into the rows, and a stop instantiates it on double to bind u(tau).
  //! A piecewise-constant input has a single node and the interpolant is its level, as it must be.
  template <typename T>
  static T _interp_level
    ( std::vector<double> const& sn, std::vector<T> const& nodal, T const& sc )
    {
      if( sn.size() < 2 || nodal.size() < sn.size() ) return nodal.at( 0 );
      T out( 0. );
      for( size_t j = 0; j < sn.size(); ++j ){
        T Lj( 1. );
        for( size_t k = 0; k < sn.size(); ++k )
          if( k != j ) Lj = Lj * ( ( sc - sn[k] ) / ( sn[j] - sn[k] ) );
        out = out + Lj * nodal[j];
      }
      return out;
    }

  //! @brief The element @p tau falls in, on the side @p side, from the stored boundaries.  The extraction
  //! lambda of the same name, kept as a member because a stop needs it long after extraction has returned.
  size_t _elem_of
    ( double const tau, int const side )
    const
    {
      if( _mElemBnd.size() < 2 ) return 0;
      size_t const ne = _mElemBnd.size() - 1;
      size_t e = (size_t)( std::upper_bound( _mElemBnd.begin(), _mElemBnd.end(), tau ) - _mElemBnd.begin() );
      e = e? e-1: 0;  if( e >= ne ) e = ne - 1;
      if( side == FFDom::MINUS ){ if( e > 0 && std::fabs( tau - _mElemBnd[e] ) <= options.TTOL ) --e; }
      else if( e+1 < ne && std::fabs( tau - _mElemBnd[e+1] ) <= options.TTOL ) ++e;
      return e;
    }

  //! @brief Is state @p i differential, i.e. does its derivative appear in some evolution row?
  bool _differential_state
    ( size_t const i )
    const
    { for( auto const& st : _mMASS ) for( auto const& row : st )
        for( auto const& [ ix, co ] : row ) if( ix == i ) return true;
      return false; }

  //! @brief Build BOTH consistent-initialisation systems, once, at the end of extraction.
  bool _build_ic_system
    ();

  //! @brief Assemble one of them: @p at_stop picks continuity rows over the INITIAL rows; @p G, when given,
  //! replaces the continuity of its post-jump states with that transition's rows.
  bool _assemble_ic
    ( t_ICSys& S, bool const at_stop, FFModel::t_TransitionJump const* G = nullptr );

  //! @brief The levels that placeholder @p j of @p side (0: u(tau^+), 1: u(tau^-)) is bound from at @p tau -- their
  //! parameter indices @p ndx -- and the interpolant's basis weights @p w over them: dq/dp for ic_sens, the same
  //! binding as _ic_bind's.
  void _ic_level_weights
    ( double const tau, int const side, size_t const j, std::vector<size_t>& ndx, std::vector<double>& w )
    const
    {
      ndx.clear();  w.clear();
      if( j >= _mTVInp.size() || j >= _mInpParNdx.size() ) return;
      size_t const e = _elem_of( tau, side? FFDom::MINUS: FFDom::PLUS );
      if( e + 1 >= _mElemBnd.size() ) return;
      double const te = _mElemBnd.at( e ), he = _mElemBnd.at( e+1 ) - te;
      double const sc = he > 0.? ( tau - te ) / he: 0.;
      auto const itn = _mInpNodes.find( _mTVInp[j].name() );
      if( itn == _mInpNodes.end() ) return;
      auto const& sn = itn->second;  auto const& pidx = _mInpParNdx[j];
      size_t const nn = sn.size();
      if( nn < 2 ){ if( e < pidx.size() ){ ndx.push_back( pidx[e] );  w.push_back( 1. ); }  return; }
      for( size_t q = 0; q < nn && e*nn+q < pidx.size(); ++q ){
        std::vector<double> unit( nn, 0. );  unit[q] = 1.;
        ndx.push_back( pidx[e*nn+q] );  w.push_back( _interp_level( sn, unit, sc ) );
      }
    }

  //! @brief Bind @p S's parameters, constants, input placeholders and seed for an evaluation at @p tau.
  void _ic_bind
    ( t_ICSys& S, double const tau, std::vector<double> const& par );

  //! @brief The block lower-triangular form of @p S, at setup: its diagonal blocks (FFBLOCK::block_triangular, HSL
  //! MC21+MC13 or SuiteSparse BTF), grouped into LEVELS -- a block's level is one more than the highest level of a
  //! block it reads -- each with its rows, its unknowns, its share of the Jacobian and their subgraphs.  A
  //! structurally singular system keeps no levels (it is solved as one, as before), the reason in whyMono.
  void _decompose_ic
    ( t_ICSys& S );

  //! @brief The SCALAR blocks of level @p L of @p S, each a row in one unknown, solved together WITHOUT KINSOL: one
  //! evaluation of the rows and of their derivatives per sweep serves them all (under the method of lines the
  //! residual is one operation), and each scalar converges on its own.  A row AFFINE in its unknown (FFInv, at
  //! setup) is solved by one Newton step, exactly.  Any other by a safeguarded Newton iteration WITHIN ITS BOUNDS
  //! (set_state_bounds / set_rate_bounds): the Newton step where it stays inside and reduces the residual; a
  //! bisection of the bracket once a sign change is known -- across finite bounds, looked for at the start, or
  //! between two iterates --, which cannot fail; a shortened step otherwise.  The root inside the bounds is the one
  //! found.  @p z holds the unknowns of the system; the report is KINSOL's kind (a failure names the unknown).
  BASE_KINSOL::Report _ic_scalars
    ( t_ICSys& S, t_ICSys::t_Level& L, std::vector<double>& z, BASE_KINSOL::Knobs const& k );

  //! @brief The bounds of unknown @p u of an IC system: a state's (set_state_bounds) or a rate's (set_rate_bounds).
  std::pair<double,double> _ic_bounds
    ( t_ICSys const& S, size_t const u )
    const
    { FFVar const& x = _mX.at( u < _nx? u: S.dotOf.at( u - _nx ) );
      return u < _nx? state_bounds( x ): rate_bounds( x ); }

  //! @brief The name of working state @p i in a message.  A hook: a solver whose working model is not the declared
  //! one says it in the declared model's terms (DAESLV under the method of lines: the field and its node).
  virtual std::string _ic_state_name
    ( size_t const i )
    const
    { return _mX.at( i ).name(); }
  //! @brief The name of unknown @p u of an IC system: a state, or "the rate of" one.
  std::string _ic_unknown_name
    ( t_ICSys const& S, size_t const u )
    const
    { return u < _nx? _ic_state_name( u ): "the rate of " + _ic_state_name( S.dotOf.at( u - _nx ) ); }

  //! @brief The first state of @p x (in _mX order) outside its bounds, as a message; empty if none.  For a consumer
  //! that evaluates its initial states rather than solves for them (ODESLV's explicit path).
  std::string _ic_state_violation
    ( double const* x, double const t )
    const
    {
      for( size_t i = 0; i < _nx; ++i ){
        auto const b = state_bounds( _mX[i] );
        double const tol = 1e2*std::numeric_limits<double>::epsilon()*( 1. + std::fabs( x[i] ) );
        if( x[i] >= b.first - tol && x[i] <= b.second + tol ) continue;
        std::ostringstream m;  m << "the state " << _ic_state_name( i ) << " = " << x[i] << " is outside its bounds [" << b.first << ", " << b.second
                                 << "] at t = " << t << " (INITIAL.CHECK_BOUNDS)";
        return m.str();
      }
      return std::string();
    }

  //! @brief Whether a solution outside its bounds is a failure (the consumer's INITIAL.CHECK_BOUNDS).  A hook.
  virtual bool _ic_check_bounds
    ()
    const
    { return false; }

  //! @brief The level KINSOL is solving, for the level callbacks (as _icCur for the whole system).
  t_ICSys::t_Level*                    _icLev = nullptr;
  static void _ic_lscatter( BASE_DE* M, int const n, double const* z );
  static int _ic_lres( int const n, double const* z, double* f, void* user );
  static int _ic_ljac( int const n, double const* z, double* J, void* user );
  static int _ic_lspjac( int const n, double const* z, double* val, void* user );

  //! @brief Solve @p S at @p tau, with the time-varying inputs bound to their values there.
  BASE_KINSOL::Report _ic_solve
    ( t_ICSys& S, double const tau, std::vector<double>& x, std::vector<double>& dx,
      BASE_KINSOL::Knobs const& k, std::vector<double> const& par );

  //! @brief Constant values for the IC system, in _mC order.  Filled by the consumer where it already
  //! receives them -- the constants are bound per solve(), so they cannot be baked in at build time.
  std::vector<double>                  _dIcCst;

  //! @brief Left-side state values at a stop, the data of the continuity rows.  Sized _nx; only the
  //! DIFFERENTIAL entries are read, since an algebraic state is re-determined by its own rows.
  std::vector<double>                  _icLeft;



  //! @brief Record results in file <a>bndrec</a>, with accuracy of <a>iprec</a> digits
  template <typename VRES>
  static void _record
    ( std::ofstream& ofile, VRES const& bnd, unsigned const iprec=5 );


  // ------------------------------------------------------------------------------------------
  // fdiff: the solver as a DIRECTIONAL DERIVATIVE of itself.  Hoisted here 2026-10-22: the six
  // forms were identical in ODESLV_CVODES and DAESLV_IDAS but for the class name and how the
  // dag arrives.  This class cannot construct either concrete type, so it takes a factory and
  // each solver keeps a one-line public fdiff that constructs and delegates -- no virtual
  // factory, and one body to maintain.
  // ------------------------------------------------------------------------------------------
  //! nullptr, with the reason in @p err, if the model cannot be differentiated.  The caller owns the result.
  template <class SOLVER>
  SOLVER* _fdiff
    ( std::function<SOLVER*()> const& mk,  std::vector<FFVar> const& vU, size_t const nDir,
      std::vector<std::vector<FFVar>>& vDU, std::vector<std::vector<FFVar>>& vS, std::string& err )
    const
    {
      SOLVER* sens = mk();
      // the solver's own Options are copied by the FACTORY: this class only sees FFModel::Options
      if( FFModel::fdiff( *sens, vU, nDir, vDU, vS, err ) ) return sens;
      delete sens;  return nullptr;
    }

  //! @brief LEGACY INTERFACE ON THE NEW ENGINE (2026-09-27).  Symbolic forward differentiation of this problem
  //! w.r.t. the PARAMETERS @p pPar -- entries of var_parameter(), minted levels included.  The product is a new
  //! solver on the same user DAG with EXACTLY this problem's parameters; its states are the originals plus one
  //! sensitivity set per parameter, and its nPar*nf functions are the gradient components
  //! f[i*nf+j] = d f_j / d p_i.  Built on FFModel::fdiff: each parameter is mapped back to its declared input
  //! and DOF, one direction is declared per parameter, and every direction input is FIXED to its unit seed so
  //! none survives extraction.  This is the form FFODESLV::deriv plugs into SYMDIFF.  Returns nullptr with the
  //! reason in @p err on failure; the caller owns the result.
  template <class SOLVER>
  SOLVER* _fdiff
    ( std::function<SOLVER*()> const& mk,  size_t const nPar, FFVar const* pPar, std::string& err )
    const
    {
      err.clear();
      // 1. each entry -> a parameter (declared input, DOF) or a CONSTANT; distinct inputs / constants in order
      std::vector<FFVar> vIn( nPar );  std::vector<size_t> vDof( nPar );  std::vector<int> vCi( nPar, -1 );
      std::vector<FFVar> vU, vC;
      auto const& vCst = var_constant();
      for( size_t i = 0; i < nPar; ++i ){
        if( input_of_parameter( pPar[i], vIn[i], vDof[i] ) ){
          bool seen = false; for( auto const& u : vU ) if( u.id().second == vIn[i].id().second ){ seen = true; break; }
          if( !seen ) vU.push_back( vIn[i] );
          continue;
        }
        int ic = -1;
        for( size_t c = 0; c < vCst.size(); ++c ) if( vCst[c].id().second == pPar[i].id().second ){ ic = (int)c; break; }
        if( ic < 0 ){ err = "fdiff: " + pPar[i].name() + " is neither a parameter nor a constant of the extracted model"; return nullptr; }
        FFVar const& cst_decl = _usr._vCstUsr[ic];            // constants are extracted in declared order
        int pos = -1; for( size_t c = 0; c < vC.size(); ++c ) if( vC[c].id().second == cst_decl.id().second ){ pos = (int)c; break; }
        if( pos < 0 ){ pos = (int)vC.size(); vC.push_back( cst_decl ); }
        vCi[i] = pos;
      }
      // 2. one direction per entry, legacy output layout; constant directions by literal seed
      std::vector<std::vector<double>> seedC( nPar, std::vector<double>( vC.size(), 0. ) );
      for( size_t i = 0; i < nPar; ++i ) if( vCi[i] >= 0 ) seedC[i][ vCi[i] ] = 1.;
      std::vector<std::vector<FFVar>> vDU, vS;
      SOLVER* sens = mk();
      // the solver's own Options are copied by the FACTORY: this class only sees FFModel::Options
      if( !FFModel::fdiff( *sens, vU, nPar, vDU, vS, err, /*keep_originals=*/false, vC, seedC ) ){ delete sens; return nullptr; }
      // 3. direction i: unit seed at its DOF if it is along an input, zero in every input otherwise
      for( size_t i = 0; i < nPar; ++i )
        for( size_t c = 0; c < vU.size(); ++c ){
          std::vector<double> e( sens->input_ndof( vDU[i][c] ), 0. );
          if( vCi[i] < 0 && vU[c].id().second == vIn[i].id().second && vDof[i] < e.size() ) e[ vDof[i] ] = 1.;
          if( !sens->fix_input( vDU[i][c], e ) ){ err = "fdiff: cannot fix the direction input " + vDU[i][c].name(); delete sens; return nullptr; }
        }
      return sens;
    }
  template <class SOLVER>
  SOLVER* _fdiff
    ( std::function<SOLVER*()> const& mk,  size_t const nPar, FFVar const* pPar )
    const
    { std::string err; SOLVER* p = _fdiff<SOLVER>( mk, nPar, pPar, err ); if( !p ) std::cerr << "  **ERROR: " << err << std::endl; return p; }
  template <class SOLVER>
  SOLVER* _fdiff
    ( std::function<SOLVER*()> const& mk,  std::vector<FFVar> const& vPar )
    const
    { return _fdiff<SOLVER>( mk, vPar.size(), vPar.data() ); }

  //! @brief The same, addressed by DECLARED INPUTS: every DOF of each input in @p vU, in order, resolved through
  //! parameter_index().
  template <class SOLVER>
  SOLVER* _fdiff
    ( std::function<SOLVER*()> const& mk,  std::vector<FFVar> const& vU, std::string& err )
    const
    {
      std::vector<FFVar> vPar;
      for( auto const& u : vU ){
        auto const ndx = parameter_index( u );
        if( ndx.empty() ){ err = "fdiff: " + u.name() + " is not an input of the extracted model (call setup() first)"; return nullptr; }
        for( size_t i : ndx ) vPar.push_back( _mP[i] );
      }
      return _fdiff<SOLVER>( mk, vPar.size(), vPar.data(), err );
    }

  //! @brief Same, along the REGISTERED CONTROLS, one direction per DOF: the full Jacobian in one solve.
  template <class SOLVER>
  SOLVER* _fdiff
    ( std::function<SOLVER*()> const& mk,  std::vector<std::vector<FFVar>>& vDU, std::vector<std::vector<FFVar>>& vS, std::string& err )
    const
    {
      std::vector<FFVar> vU;
      for( auto const& [u,spec] : controls() ) vU.push_back( u );
      return _fdiff<SOLVER>( mk, vU, 0, vDU, vS, err );
    }

  //! @brief Write the recorded STATE trajectory.  One writer per results_* container, named for it,
  //! as DAESLV does -- record_solve/record_fsens/record_asens.  The pair of record() overloads this
  //! replaces had no way to write results_asens at all, though it was being filled.

};

inline
bool
BASE_DE::_extract_from_model
()
{
  auto _xt = std::chrono::steady_clock::now();
  auto _xlap = [&]( char const* what ){
    if( options.DISPLAY_LEVEL >= 2 ){
      auto now = std::chrono::steady_clock::now();
      std::cerr << "  _extract_from_model [timing] " << std::left << std::setw(26) << what << std::right
                << std::fixed << std::setprecision(1) << std::setw(10)
                << std::chrono::duration<double,std::milli>( now - _xt ).count() << " ms\n";
      _xt = now;
    }
  };
  _dT.clear(); _mT.clear(); _mX.clear(); _mP.clear(); _mC.clear(); _mQ.clear(); _mLHS.clear();
  _mIC.clear(); _mDE.clear(); _mQUAD.clear(); _mFCT.clear(); _mFCTp.clear();
  if( distributed_in_space() ){                    // DAESLV takes such a model before extraction (method of lines)
    _extractError = "a state is declared over a direction other than the evolution one: the model is distributed in"
                    " space -- solve it with DAESLV, which semi-discretises it by the method of lines";
    return false;
  }
  _explicitIC_cached = false;
  _ns = _nx = _nx0 = _nc = _np = _nq = _nf = 0;
  _extractError.clear();

  if( !is_setup() ){ _extractError = "the model has not been set up"; return false; }
  // Every equation must be one ODESLV USES -- INTERIOR (it gives a derivative) or INITIAL (an initial value).  Any
  // other is REFUSED rather than silently ignored (2026-10-01: a BOUNDARY row on t = 0 used to be skipped, leaving the
  // state at 0 with solve() returning NORMAL); checked FIRST, so that the reason given is this one.  ODESLV does not
  // evaluate DIAGNOSTIC rows either.
  {
    size_t k = 0;
    for( auto const& eqn : var_equation() ){
      EqnRole const r = eqn.opt? eqn.opt->role: EqnRole::AUTO;
      if( r != EqnRole::INTERIOR && r != EqnRole::INITIAL ){
        static char const* const NAME[] = { "AUTO", "INTERIOR", "INITIAL", "BOUNDARY", "INTERFACE", "LINK", "SURFACE", "DIAGNOSTIC" };
        int const ir = (int)r;
        _extractError = "equation #" + std::to_string( k ) + " has role "
                      + ( ir >= 0 && ir < 8? NAME[ir]: "?" ) + ", which ODESLV does not use: an initial condition"
                        " has role INITIAL, the dynamics INTERIOR";
        return false;
      }
      ++k;
    }
  }
  if( _blocked_by_dynamic_form() ){ _extractError = dynamic_form().blocker; return false; }

  FFVar const& tvar = _evolution_dom_var;
  auto const itd = var_domain().find( tvar );
  if( itd == var_domain().cend() ){ _extractError = "the evolution direction has no domain"; return false; }
  FFDom const& tdom = itd->second;
  _mT.push_back( tvar );

  // The stage partition: the evolution domain's elements, PLUS the time point of every function evaluated off
  // that partition -- the solver already stops at stage boundaries and evaluates what is registered there, so a
  // function at an arbitrary tau costs nothing more than an extra boundary.
  // A point within options.TTOL of one already held is the SAME point and is dropped: the grid keeps its boundary
  // and the function is evaluated there.  A tolerant std::set comparator would be shorter and wrong -- `a < b-TTOL`
  // makes equivalence non-transitive once points cluster, which std::set does not permit -- so this scans.
  std::vector<double> stages;
  double snapped_to = 0.;
  auto add_time = [&]( double const v ) -> bool {
    for( double const s : stages )
      if( std::fabs( s - v ) <= options.TTOL ){ snapped_to = s; return false; }
    stages.push_back( v );
    return true;
  };
  // the domain's OWN element boundaries (2026-09-28: these used to be recomputed as uniform, which put the stages of
  // an FFDom( elem_bnd, ... ) domain at the wrong times)
  for( size_t k = 0; k <= tdom.n_elem; ++k )
    add_time( tdom.elem_bnd.at( k ) );
  for( auto const& C : var_deferred() ){
    if( C.accumulate || C.tau <= tdom.lo_dom || C.tau >= tdom.up_dom ) continue;
    if( !add_time( C.tau ) && options.DISPLAY_LEVEL >= 1 )
      std::cerr << "ODESLV_BASE:: function time point " << std::setprecision(16) << C.tau
                << " is within TTOL of the stage boundary " << snapped_to << std::setprecision(6)
                << "; it is evaluated there rather than splitting the stage" << std::endl;
  }
  for( auto const& tr : var_transition() )                   // a transition starts a stage (add_transition)
    if( tr.tau > tdom.lo_dom && tr.tau < tdom.up_dom ) add_time( tr.tau );
  std::sort( stages.begin(), stages.end() );
  _dT = stages;
  _ns = _dT.size() - 1;

  for( auto const& [var,dom] : var_state() ) _mX.push_back( var );
  _nx = _nx0 = _mX.size();

  // The parameters are the inputs the MODELLER declared (rev346's var_declared_input), so a deferred-value input
  // -- which setup() mints per captured output -- is never taken for a parameter: telling the two kinds apart is
  // the model's business now, not every consumer's.  The rows reference WORKING nodes, so each declared input is
  // matched to its counterpart there; for every model measured they are the SAME node, and a name match is the
  // fallback for a model that localises its inputs.
  std::vector<FFVar> tv_declared, fixed_scalar;
  for( auto const& [var,dom] : var_declared_input() ){
    FFVar const* w = nullptr;
    for( auto const& [wv,wd] : var_input() ) if( wv.id()   == var.id()   ){ w = &wv; break; }
    if( !w )
      for( auto const& [wv,wd] : var_input() ) if( wv.name() == var.name() ){ w = &wv; break; }
    if( !w ){
      _extractError = "the declared input " + var.name() + " has no counterpart in the working model";
      return false;
    }
    if( dom.empty() ){
      if( !fixed_input( *w ) ) _mP.push_back( *w ); // time-invariant: a parameter -- unless FIXED, then a
      else fixed_scalar.push_back( *w );            // constant substituted into the right-hand sides below
    }
    else              tv_declared.push_back( *w );  // time-varying: a profile, handled below
  }
  _np = _mP.size();

  _mC = var_constant();
  _nc = _mC.size();

  // A TIME-VARYING INPUT is not a parameter: an integrator needs a value, not a profile.  A PIECEWISE-CONSTANT one
  // (declared with one value per element) becomes ONE PARAMETER PER ELEMENT, and the right-hand sides become
  // stage-wise with that element's level substituted -- exactly the description the legacy wrote by hand (test2:
  // NP = 2 + NS, with RHS[k] using U[k]).  Any other profile needs its interpolant evaluated at the evolution
  // variable inside the right-hand side, which is not implemented, so it is REFUSED rather than left dangling.
  // Fixed time-invariant inputs are constants of the extracted model: substituted into EVERY expression that
  // is read from the declaration -- right-hand sides, initial conditions, functions and quadratures alike.
  std::vector<FFVar>& fx_tgt = _mFixTgt;  std::vector<FFVar>& fx_rep = _mFixRep;
  fx_tgt.clear();  fx_rep.clear();
  for( auto const& w : fixed_scalar ){ fx_tgt.push_back( w ); fx_rep.push_back( FFVar( (*fixed_input( w ))[0] ) ); }
  auto subst_fixed = [&]( std::vector<FFVar> const& v ){ return fx_tgt.empty()? v: FFModel::_dag->compose( v, fx_tgt, fx_rep ); };
  auto subst1 = [&]( FFVar const& f ){ if( fx_tgt.empty() ) return f; std::vector<FFVar> v{ f }; return FFModel::_dag->compose( v, fx_tgt, fx_rep )[0]; };
  _mInpLevels.clear();  _mInpNodes.clear();
  std::vector<FFVar> tv_inputs;
  for( auto const& var : tv_declared ){
    size_t n_node = 0;
    auto const iti = _usr._mInpDiscUsr.find( var );
    if( iti != _usr._mInpDiscUsr.cend() ){
      auto const itd = iti->second.find( tvar );
      if( itd != iti->second.cend() ) n_node = itd->second.n_node;
    }
    if( !n_node ){
      _extractError = "the input " + var.name() + " varies over " + tvar.name()
                    + " but declares no discretisation on it; give it one value per element to hold it"
                    + " piecewise constant, or n_node values for a polynomial profile";
      return false;
    }
    // The node FAMILY is the input's own where it declares one, the domain's otherwise -- the same
    // InpColloc{type,n_node} that FFModel::input_ndof() reads, so the DOF count and the interpolant
    // cannot disagree about the function space.
    int inp_type = (int)tdom.type;
    if( iti != _usr._mInpDiscUsr.cend() ){
      auto const itd2 = iti->second.find( tvar );
      if( itd2 != iti->second.cend() ) inp_type = (int)itd2->second.type;
    }
    std::vector<double> snode( 1, 0. );
    if( n_node > 1 ){
      BASE_OC quad;                                            // nodes only: the evaluation is symbolic below
      if( !quad.set_lgnodes( inp_type, n_node, -1., 1. ) ){
        _extractError = "cannot generate " + std::to_string( n_node ) + " collocation nodes of type "
                      + std::to_string( inp_type ) + " for the input " + var.name();
        return false;
      }
      snode = quad.lgnodes( 0., 1. );                          // element-local, in [0,1]
      if( snode.size() != n_node ){
        _extractError = "the node family for the input " + var.name() + " returned "
                      + std::to_string( snode.size() ) + " nodes, not " + std::to_string( n_node );
        return false;
      }
    }
    tv_inputs.push_back( var );
    _mInpNodes[ var.name() ] = snode;                          // documented as stored; it was not
    std::vector<FFVar> levels;
    for( size_t e = 0; e < tdom.n_elem; ++e )                  // element-major, as input_ndof() counts
      for( size_t j = 0; j < n_node; ++j ){                    // named, so the parameter vector is readable
        std::vector<double> const* fx = fixed_input( var );
        if( fx ){                                                 // FIXED: a constant level, not a parameter
          levels.push_back( FFVar( (*fx)[ e*n_node + j ] ) );
          continue;
        }
        FFVar lvl = FFModel::_dag->add_var( var.name() + "[" + std::to_string( e )
                  + ( n_node > 1? "," + std::to_string( j ): std::string() ) + "]" );
        levels.push_back( lvl );
        _mP.push_back( lvl );
      }
    _mInpLevels[ var.name() ] = levels;
    _mInpNodes [ var.name() ] = snode;
  }
  _np = _mP.size();

  // A DERIVATIVE ALONG THE EVOLUTION DIRECTION OF AN INPUT (3 Dec 2026).  An integrator holds an input over t as its
  // interpolant on each element, substituted into the rows, and has no rule for that interpolant's derivative: the
  // row is refused by name.  (Until then the order reduction differentiated the input as a constant: the derivative
  // was ZERO in the row, silently -- x' = OpP( g, t ) integrated to x(0).  OCFESLV collocates t and differentiates
  // the input from its values.)  The same for a row the high-index reduction derives from a constraint reading such
  // an input.
  { std::set<long> tv;
    for( auto const& u : tv_declared ) tv.insert( u.id().second );
    auto const refuse = [&]( FFVar const& expr, std::string const& what ) -> bool {
      if( tv.empty() || !expr.dag() ) return false;
      for( auto const* op : FFModel::_dag->subgraph( 1, &expr ).l_op ){
        if( !op || op->type != FFOp::EXTERN || !op->sameid( typeid(FFPartial) ) ) continue;
        if( !mc::type_cast<FFPartial const>( op )->Indep().expr.count( tvar ) ) continue;
        for( auto const* v : op->varin ){
          if( !v ) continue;
          for( FFVar const* l : FFModel::_dag->subgraph( 1, v ).v_indep ){
            if( !l || !tv.count( l->id().second ) ) continue;
            _extractError = what + " differentiates the input " + l->name() + " along " + tvar.name() + " (" + op->name()
                          + "): an integrator holds an input over " + tvar.name() + " as its interpolant on each element"
                          + " and does not differentiate it -- declare the rate as an input of its own, or solve the"
                          + " model with OCFESLV, which collocates " + tvar.name();
            return true;
          }
        }
      }
      return false; };
    for( auto const& eqn : var_equation() ) if( refuse( eqn.var, "a row" ) ) return false;
    for( auto const& fct : var_output() )   if( refuse( fct.var, "an output" ) ) return false;
  }

  FFPartial OpP;                                     // each state's row, read as L * dx/dt + R = 0
  _xlap( "A: stages/states/inputs" );
  std::vector<FFVar> rhs( _nx, FFVar( 0. ) );
  std::vector<FFVar> lhs( _nx, FFVar( 1. ) );   // kept undivided; _mLHS is filled per stage below
  std::vector<bool> got( _nx, false );
  // Which states' TIME DERIVATIVES does a row contain: FFModel::_derivs_in, one subgraph walk per row
  // (the alternative, trying _split_in for EVERY state, was 12.3 s of a 15.8 s setup at 200 mesh points,
  // 2026-10-25).  The peel itself is FFModel's since phase 2 of the MoL work: OCFEMOL reads a PDE row the
  // same way along its evolution direction, with the spatial derivatives left in the remainder.
  auto derivs_in = [&]( FFVar const& row ){ return _derivs_in( row, tvar, _mX ); };
  for( auto const& eqn : var_equation() ){
    if( !eqn.opt || eqn.opt->role != EqnRole::INTERIOR ) continue;
    for( size_t i : derivs_in( eqn.var ) ){
      if( got[i] ) continue;
      FFVar L, R;
      if( !_split_in( eqn.var, OpP( _mX[i], tvar ), L, R ) ) continue;
      if( !_read_evolution_row( L, R, i, lhs, rhs ) ) continue;
      got[i]   = true;
    }
  }
  // General mass-matrix form: peel each derivative off the row in turn -- _split_in returns the row with that
  // derivative SET TO ZERO, so feeding R back in exposes the next one, and what is left when every state has
  // been tried is the remainder.  Row-centric, so nothing here assumes a row belongs to one state.
  _xlap( "B: divided-form loop" );
  std::vector< std::vector< std::pair<size_t,FFVar> > > mass_raw;
  std::vector<FFVar> res_raw;
  if( _wants_mass_rows() ){
    for( auto const& eqn : var_equation() ){
      if( !eqn.opt || eqn.opt->role != EqnRole::INTERIOR ) continue;
      std::vector< std::pair<size_t,FFVar> > row;
      FFVar rest;
      _peel_row( eqn.var, tvar, _mX, row, rest );
      mass_raw.push_back( row );
      res_raw.push_back( _in_model_dag( rest ) );
    }
  }
  if( _require_explicit_rows() )
    for( size_t i = 0; i < _nx; ++i )
      if( !got[i] ){
        _extractError = "no row gives d/d" + tvar.name() + " of " + _mX[i].name()
                      + " explicitly; this model is a DAE for the consumer and belongs to IDAS";
        return false;
      }
  if( !fixed_scalar.empty() ) rhs = subst_fixed( rhs );        // fixed time-invariant inputs: substitute once
  // ... and into the UNDIVIDED rows as well, which DAESLV reads where ODESLV reads rhs.  Substituting
  // rhs alone -- as this did until 2026-10-22 -- left a fixed input a free variable of the mass matrix
  // and residual, so a direction input pinned by fix_input() came out of DAESLV's fdiff as
  // "missing variable d1[k]" at the first evaluation, while ODESLV's fdiff, on the divided form,
  // never saw the gap.
  if( !fixed_scalar.empty() ){
    for( auto& row : mass_raw ) for( auto& [ix,co] : row ){ std::vector<FFVar> v{ co }; co = subst_fixed( v )[0]; }
    res_raw = subst_fixed( res_raw );
  }
  // Time-varying inputs, element by element (2026-09-28: shared by the dynamics, the OUTPUT evaluations and the
  _xlap( "F: transitions" );
  // INTEGRANDS -- outputs and integrands used to keep the raw input variable, which failed at the first solve).
  auto elem_of_stage = [&]( size_t const k ){                // the element holding stage k
    double const mid = 0.5 * ( _dT[k] + _dT[k+1] );
    size_t e = (size_t)( std::upper_bound( tdom.elem_bnd.begin(), tdom.elem_bnd.end(), mid ) - tdom.elem_bnd.begin() );
    e = e? e-1: 0;  if( e >= tdom.n_elem ) e = tdom.n_elem - 1;
    return e; };
  auto elem_of_point = [&]( double const tau, int const side ){  // the element a point evaluation reads (FFDom::SIDE)
    size_t e = (size_t)( std::upper_bound( tdom.elem_bnd.begin(), tdom.elem_bnd.end(), tau ) - tdom.elem_bnd.begin() );
    e = e? e-1: 0;  if( e >= tdom.n_elem ) e = tdom.n_elem - 1;
    if( side == FFDom::MINUS ){ if( e > 0 && std::fabs( tau - tdom.elem_bnd[e] ) <= options.TTOL ) --e; }   // tau^-: ending there
    else if( e+1 < tdom.n_elem && std::fabs( tau - tdom.elem_bnd[e+1] ) <= options.TTOL ) ++e;              // tau^+: starting there
    return e; };
  auto subst_inputs = [&]( std::vector<FFVar> const& ex, size_t const elem ){
    if( tv_inputs.empty() ) return ex;
    double const te = tdom.elem_bnd.at( elem );
    double const he = tdom.elem_bnd.at( elem+1 ) - te;
    std::vector<FFVar> tgt, rep;
    for( auto const& u : tv_inputs ){
      tgt.push_back( u );
      auto const& lv = _mInpLevels[u.name()];
      auto const& sn = _mInpNodes [u.name()];
      size_t const nn = sn.size();
      if( nn < 2 ){ rep.push_back( lv[elem] ); continue; }   // piecewise constant: the level itself
      FFVar const sc = ( tvar - te ) / he;                   // element-local coordinate in [0,1]
      std::vector<FFVar> nodal;
      for( size_t j = 0; j < nn; ++j ) nodal.push_back( lv[elem*nn + j] );
      rep.push_back( _interp_level( sn, nodal, sc ) );
    }
    return FFModel::_dag->compose( ex, tgt, rep ); };
  auto subst_mass = [&]( size_t const elem ){            // the same input substitution, on the sparse rows
    std::vector<FFVar> flat;
    for( auto const& row : mass_raw ) for( auto const& [ix,co] : row ) flat.push_back( co );
    for( auto const& r : res_raw ) flat.push_back( r );
    std::vector<FFVar> const done = subst_inputs( flat, elem );
    std::vector< std::vector< std::pair<size_t,FFVar> > > M( mass_raw.size() );
    size_t n = 0;
    for( size_t k = 0; k < mass_raw.size(); ++k )
      for( auto const& [ix,co] : mass_raw[k] ) M[k].emplace_back( ix, done[n++] );
    std::vector<FFVar> R;
    for( size_t k = 0; k < res_raw.size(); ++k ) R.push_back( done[n++] );
    return std::make_pair( M, R ); };
  _mMASSraw = mass_raw;  _mRESraw = res_raw;   // the IC systems are built from these, not from _mRES
  _mTVInp   = tv_inputs;
  _mElemBnd.assign( tdom.elem_bnd.begin(), tdom.elem_bnd.end() );
  if( tv_inputs.empty() ){
    _mDE .assign( 1, rhs );
    _mLHS.assign( 1, lhs );
    _mMASS.assign( 1, mass_raw );
    _mRES .assign( 1, res_raw );
  }
  else{                                                    // one entry per stage, with that element's levels in
    _mDE .assign( _ns, std::vector<FFVar>( _nx ) );
    _mLHS.assign( _ns, std::vector<FFVar>( _nx ) );
    _mMASS.assign( _ns, mass_raw );
    _mRES .assign( _ns, res_raw );
    for( size_t k = 0; k < _ns; ++k ){
      std::vector<FFVar> const doneR = subst_inputs( rhs, elem_of_stage( k ) );
      std::vector<FFVar> const doneL = subst_inputs( lhs, elem_of_stage( k ) );
      for( size_t i = 0; i < _nx; ++i ){ _mDE[k][i] = doneR[i]; _mLHS[k][i] = doneL[i]; }
      if( _wants_mass_rows() ){ auto M = subst_mass( elem_of_stage( k ) ); _mMASS[k] = M.first; _mRES[k] = M.second; }
    }
  }



  std::vector<FFVar> ic( _nx, FFVar( 0. ) );
  _mICRES.clear();  _mDOT.clear();
  _mDotVar.clear();  _mLftVar.clear();
  if( _wants_initial_rows() ){
    _mDOT.resize( _nx );
    for( size_t i = 0; i < _nx; ++i ) _mDOT[i] = OpP( _mX[i], tvar );
  }
  _xlap( "C: undivided rows (res_raw)" );
  for( auto const& eqn : var_equation() ){
    if( !eqn.opt || eqn.opt->role != EqnRole::INITIAL ) continue;
    // Keep the row UNDIVIDED, as _mRES keeps the evolution rows.  _split_in factorises a row as
    // L * target + R with L = d(res)/d(target), which is the row only when it is AFFINE in that target;
    // a materialised hidden constraint is not -- x^2 + y^2 - 1 split on y gives ic[y] = (1+y^2-x^2)/(2y),
    // self-referential.  The divided form LOSES the row, so an IC solve has to work from these.
    if( _wants_initial_rows() ) _mICRES.push_back( _in_model_dag( subst1( eqn.var ) ) );
    // Try _split_in only against the states the row actually DEPENDS on.  The first cut tried every
    // state for every row -- n_IC x n_x calls, each a compose + FAD + compose -- which at 200 mesh
    // points of DAESLV_scaling was 320,000 symbolic differentiations to learn that u1_k - f pins u1_k:
    // 13.9 s of a 15.8 s setup, and super-quadratic beyond (2026-10-25).  One subgraph names the
    // row's independents; a row is affine in at most a few of them.
    FFVar const row = subst1( eqn.var );
    std::set<size_t> cand;
    { auto sg = FFModel::_dag->subgraph( 1, &row );
      for( auto const* v : sg.v_indep ){
        for( size_t i = 0; i < _nx; ++i ) if( v->id() == _mX[i].id() ){ cand.insert( i ); break; }
      }
    }
    for( size_t i : cand ){
      FFVar L, R;
      if( !_split_in( row, _mX[i], L, R ) ) continue;
      if( L.cst() && L.num().val() == 0. ) continue;
      ic[i] = ( L.cst() && L.num().val() == 1. )? _in_model_dag( -R ): _in_model_dag( -R / L );
    }
  }
  // An INITIAL row is IMPLICIT when its extracted value still depends on another STATE: _split_in leaves
  // the rest of the row in R, so two coupled initial conditions become ic[i] = f(x_j).  ONE evaluation
  // cannot resolve them, and the two consumers then fail differently and late -- ODESLV with a
  // missing-variable error out of the subgraph, a DAE consumer by reading whatever its working vector
  // happened to hold.  Neither names the model, so say it here, while the rows are in hand.
  _xlap( "D: INITIAL rows + split_in" );
  // This check REFUSES coupled initial conditions for a solver that cannot resolve them.  Two things
  // about how it was first written (2026-10-25):
  //   - it built the FULL nx x nx symbolic Jacobian of the initial conditions, FAD( ic, all states ),
  //     and only THEN asked whether the solver resolves coupled rows anyway -- inside the loop that
  //     consumed the Jacobian, where DAESLV's answer (yes) broke out on the first nonzero.  At 4800
  //     states that is 23 million FFVar nodes created in the user DAG to decide to do nothing: the
  //     minutes and the >10 GB that DAESLV_scaling found at N=800, and all of it AFTER every timed
  //     phase of FFModel::setup().
  //   - for the solver that does need the check, a dense Jacobian is the wrong instrument: the
  //     method of lines gives a tridiagonal one, and SFAD returns exactly its nonzeros.
  // So: ask the solver FIRST, and differentiate SPARSELY.
  if( !_solves_initial_rows() ){
    std::vector<FFVar> const vX( _mX.begin(), _mX.end() );
    try{
      auto J = FFModel::_dag->SFAD( ic.size(), ic.data(), vX.size(), vX.data() );
      unsigned const nnz = std::get<0>( J );
      unsigned* rows = std::get<1>( J );  unsigned* cols = std::get<2>( J );  FFVar* vals = std::get<3>( J );
      bool coupled = false;  size_t ri = 0, cj = 0;
      for( unsigned k = 0; k < nnz && !coupled; ++k ){
        FFVar const& d = vals[k];
        if( d.cst() && d.num().val() == 0. ) continue;
        coupled = true;  ri = rows[k];  cj = cols[k];
      }
      delete[] rows;  delete[] cols;  delete[] vals;
      if( coupled ){
        _extractError = "the initial condition for " + _mX[ri].name() + " still depends on "
                      + _mX[cj].name() + ": the INITIAL rows are implicit in each other, and resolving"
                        " them needs an initial-condition SOLVE, which this solver does not do";
        return false;
      }
    }
    catch( ... ){}
  }
  _xlap( "E: coupled-IC check" );
  _mIC.assign( 1, ic );
  // TRANSITIONS (add_transition, 2026-09-29): one initial-value entry PER STAGE -- stage 0 the INITIAL equations, the
  // stage starting at a transition's tau its EXPLICIT map x_i(tau^+) = left_i(x(tau^-), p) (right_i must be the state
  // x_i itself), identity elsewhere.  ODESLV evaluates entry k with the state reached at the end of stage k-1, i.e.
  // x(tau^-), and reinitialises the integrator with the result.  Implicit maps are refused (DAESLV's business).
  std::vector< std::pair< double, std::map<size_t,FFVar> > > jumps;   // (tau, state index -> x_i(tau^+)) for PLUS evaluations
  if( !var_transition().empty() && !_stop_is_solved() ){
    _mIC.assign( _ns, std::vector<FFVar>( _nx ) );
    _mIC[0] = ic;
    for( size_t k = 1; k < _ns; ++k ) for( size_t i = 0; i < _nx; ++i ) _mIC[k][i] = _mX[i];
    for( auto const& tr : var_transition() ){
      size_t ks = 0;
      for( size_t k = 1; k < _ns; ++k ) if( std::fabs( _dT[k] - tr.tau ) <= options.TTOL ){ ks = k; break; }
      if( !ks ){ std::ostringstream os; os << "transition at t = " << tr.tau << " is not a stage boundary"; _extractError = os.str(); return false; }
      size_t const el = elem_of_point( tr.tau, FFDom::MINUS );
      std::map<size_t,FFVar> mp;
      for( size_t c = 0; c < tr.right.size(); ++c ){
        FFVar const rw = _in_model_dag( tr.right[c] );
        size_t i = _nx;
        for( size_t j = 0; j < _nx; ++j ) if( _mX[j].id() == rw.id() ){ i = j; break; }
        if( i == _nx ){
          std::ostringstream os; os << "transition at t = " << tr.tau << ", component " << c << ": ODESLV accepts EXPLICIT maps"
            " only -- the right-hand side (evaluated at tau^+) must be a single state, x_i(tau^+) = g(x(tau^-), p)";
          _extractError = os.str(); return false;
        }
        for( auto const& [t0, m0] : jumps ) if( std::fabs( t0 - tr.tau ) <= options.TTOL && m0.count( i ) ){
          std::ostringstream os; os << "transition at t = " << tr.tau << ": state " << _mX[i].name() << " is mapped twice";
          _extractError = os.str(); return false; }
        if( mp.count( i ) ){ std::ostringstream os; os << "transition at t = " << tr.tau << ": state " << _mX[i].name() << " is mapped twice";
          _extractError = os.str(); return false; }
        FFVar const g = subst_inputs( { subst1( _in_model_dag( tr.left[c] ) ) }, el )[0];
        _mIC[ks][i] = g;  mp[i] = g;
      }
      jumps.emplace_back( tr.tau, mp );
    }
  }

  // ---- functions -------------------------------------------------------------------------------------------------
  // Every INTEGRAL record (the integral of its source over the evolution domain) is carried as a quadrature.  ODESLV
  // quadratures RESTART at every stage, so the integral over the domain is the SUM of the quadrature's values at the
  // end of every stage -- added to the function at every stage 1.._ns (before 2026-09-28 only the last stage was:
  // on a multi-stage model the integral covered the last stage alone).  Every EVALUATION record is its source at the stage boundary tau.
  // Functions are then assigned per OUTPUT, in declaration order: an output that IS one record is that record; an
  // output that COMBINES records must be AFFINE in them, g = sum_j a_j c_j + b, with coefficients a_j free of the
  // records (they may involve parameters and constants) -- it becomes ONE function whose terms a_j c_j sit in the
  // stage map at tau_j (an evaluation) or at the last stage (an integral); ODESLV sums the stage contributions of a
  // function, for the value and for the forward and adjoint sensitivities alike.  A NONLINEAR combination is refused.
  _mFCT.assign( _ns + 1, std::map<size_t,FFVar>() );
  _mFCTp.assign( _ns + 1, std::map<size_t,FFVar>() );
  auto const& vDef = var_deferred();
  std::vector<FFVar> quad;
  for( auto const& C : vDef ){
    if( !C.accumulate ) continue;
    quad.push_back( subst1( _in_model_dag( C.source ) ) );  _mQ.push_back( C.input );   // fixed inputs substituted here too
  }
  // the stage whose END is tau; an evaluation at any other time cannot be represented by ODESLV (functions are
  // evaluated at stage times) and is REFUSED below -- it used to fall back to the last stage, i.e. silently to tf
  auto stage_of = [&]( double const tau )->long {
    for( size_t k = 0; k <= _ns; ++k )               // TTOL, not an exact match: a snapped point must still find it
      if( std::fabs( _dT[k] - tau ) <= options.TTOL ) return (long)k;
    return -1; };
  for( auto const& C : vDef )
    if( !C.accumulate && stage_of( C.tau ) < 0 ){
      std::ostringstream os;  os << "an output evaluates at t = " << C.tau << ", which is not a stage time: ODESLV"
        " evaluates functions at stage times only -- add a stage boundary there (one more element in the domain)";
      _extractError = os.str();  return false;
    }
  auto add_in = [&]( std::vector<std::map<size_t,FFVar>>& set, size_t const stg, size_t const idx, FFVar const& term ){
    auto it = set[stg].find( idx );
    if( it == set[stg].end() ) set[stg][idx] = term;  else it->second = it->second + term; };
  auto add_to = [&]( size_t const stg, size_t const idx, FFVar const& term ){ add_in( _mFCT, stg, idx, term ); };
  // the term a * (value of record C) of function idx; a == nullptr for a unit coefficient.  An INTEGRAL with a
  // non-constant coefficient (a parameter or constant, never a state or time) is carried as its OWN quadrature of
  // a * source -- a int f dt = int a f dt -- because a function in which a parameter multiplies a quadrature
  // variable is not supported by the sensitivity machinery (its parameter derivative would need the quadrature).
  auto add_record = [&]( size_t const idx, t_DeferredValue const& C, FFVar const* a ){
    if( C.accumulate && a && !a->cst() ){
      FFVar const qa( FFModel::_dag, C.input.name() + "*" );
      quad.push_back( subst1( _in_model_dag( *a ) ) * _in_model_dag( C.source ) );  _mQ.push_back( qa );
      add_to( _ns, idx, qa );          // the quadrature accumulates over the horizon: its value at the end
      return;
    }
    FFVar v = C.accumulate? subst1( _in_model_dag( C.input ) )
            : subst_inputs( { subst1( _in_model_dag( C.source ) ) }, elem_of_point( C.tau, C.side ) )[0];
    // A value at tau^+ of an interior stage time reads the state JUST AFTER the stop.  Where the stop is SOLVED, that
    // state is the stop system's solution -- the term is evaluated there, at the start of stage k (_mFCTp).  Where it
    // is MAPPED, x(tau^+) is the map applied to x(tau^-), composed into the term, which is then evaluated at the end of
    // stage k-1 with the others.  At t0 and at the final time the two sides are one point.
    long const kst = C.accumulate? (long)_ns: stage_of( C.tau );
    bool const plus = !C.accumulate && C.side == FFDom::PLUS && kst > 0 && (size_t)kst < _ns;
    if( plus && !_stop_is_solved() )
      for( auto const& [t0, mp] : jumps )
        if( std::fabs( t0 - C.tau ) <= options.TTOL && !mp.empty() ){
          std::vector<FFVar> tgt, rep;  for( auto const& [i, g] : mp ){ tgt.push_back( _mX[i] ); rep.push_back( g ); }
          v = FFModel::_dag->compose( std::vector<FFVar>{ v }, tgt, rep )[0];
        }
    FFVar const term = !a? v: a->cst()? FFVar( a->num().val() * v ): subst1( _in_model_dag( *a ) ) * v;
    // an integral over the evolution direction is the quadrature's value at the END: the integrators accumulate it over
    // the whole horizon (no reset at stage boundaries), so it is one term, at the final stage
    add_in( plus && _stop_is_solved()? _mFCTp: _mFCT, (size_t)kst, idx, term ); };
  // the records whose inputs occur in expression e (full ids)
  auto records_in = [&]( FFVar const& e ){
    std::vector<size_t> r;
    if( !e.dag() ) return r;
    auto sg = e.dag()->subgraph( 1, &e );
    for( size_t k = 0; k < vDef.size(); ++k ){
      if( !vDef[k].input.dag() ) continue;
      bool in = false;
      for( auto const* op : sg.l_op ){ if( !op ) continue;
        for( auto const* v : op->varout ) if( v && v->id() == vDef[k].input.id() ){ in = true; break; }
        if( in ) break; }
      if( in ) r.push_back( k );
    }
    return r; };
  // An output DISTRIBUTED over the evolution direction (2026-10-06, WORKPLAN 1.7) is carried at the STAGE TIMES: one
  // function per kept stage time tau_k -- the output expression's value at the END of stage k (tau_k^-; the initial
  // state at k = 0) -- in time order, the mask selecting the times: ALL all of them, LB the initial time, UB the final
  // one, ALL-LB the stage ends (not the initial time), and so on.  Each row is an ordinary per-stage function, so the
  // values and the forward and adjoint sensitivities come from the machinery that already serves the point outputs.
  auto keep_stage = [&]( int const lim, size_t const k ){
    bool const lb = ( k == 0 ), ub = ( k == _ns );
    if( lim == FFDom::ALL )                         return true;
    if( lim == FFDom::ALL - FFDom::LB )             return !lb;
    if( lim == FFDom::ALL - FFDom::UB )             return !ub;
    if( lim == FFDom::ALL - FFDom::LB - FFDom::UB ) return !lb && !ub;
    if( lim == FFDom::LB )                          return lb;
    if( lim == FFDom::UB )                          return ub;
    return false; };
  std::vector<size_t> blk_first;
  for( auto const& fct : var_output() ){
    blk_first.push_back( _nf );
    if( fct.kind == FFModel::FctKind::DISTRIBUTED ){
      if( !fct.point.empty() || fct.grid.size() != 1 || fct.grid.begin()->first.id() != _evolution_dom_var.id() ){
        _extractError = "an output of an ODESLV can be distributed over the evolution direction only (" + fct.var.name() + ")";
        return false;
      }
      if( !records_in( fct.var ).empty() ){
        _extractError = "an output distributed over the evolution direction cannot involve an evaluation or an integral ("
                      + fct.var.name() + ")";
        return false;
      }
      int const lim = fct.grid.begin()->second;  size_t nrow = 0;
      for( size_t k = 0; k <= _ns; ++k ){
        if( !keep_stage( lim, k ) ) continue;
        add_to( k, _nf++, subst_inputs( { subst1( _in_model_dag( fct.var ) ) }, elem_of_point( _dT[k], FFDom::MINUS ) )[0] );
        ++nrow;
      }
      if( !nrow ){ _extractError = "the mask of a distributed output selects no stage time (" + fct.var.name() + ")";  return false; }
      continue;
    }
    int direct = -1;
    for( size_t k = 0; k < vDef.size(); ++k )
      if( vDef[k].input.dag() && fct.var.dag() && vDef[k].input.id() == fct.var.id() ){ direct = (int)k; break; }
    if( direct >= 0 ){ add_record( _nf++, vDef[direct], nullptr ); continue; }        // the output IS one record
    std::vector<size_t> const rec = records_in( fct.var );
    if( rec.empty() ){ _mFCT[_ns][ _nf++ ] = subst1( _in_model_dag( fct.var ) ); continue; }
    // a combination of records: split g = sum_j a_j c_j + b, and require every a_j (and b) free of the records
    FFGraph* const dag = mc::type_cast<FFGraph>( fct.var.dag() );
    if( !dag ){ _extractError = "an output's DAG is not an FFGraph (" + fct.var.name() + ")"; return false; }
    std::vector<FFVar> cin;  for( size_t k : rec ) cin.push_back( vDef[k].input );
    std::vector<FFVar> A, B;
    try{
      A = dag->FAD( std::vector<FFVar>{ fct.var }, cin );
      B = dag->compose( std::vector<FFVar>{ fct.var }, cin, std::vector<FFVar>( cin.size(), FFVar( 0. ) ) );
    }
    catch( ... ){ A.clear(); }
    bool affine = ( A.size() == cin.size() && B.size() == 1 );
    for( size_t j = 0; affine && j < A.size(); ++j ) if( !A[j].cst() && !records_in( A[j] ).empty() ) affine = false;
    if( affine && !B[0].cst() && !records_in( B[0] ).empty() ) affine = false;
    if( !affine ){
      _extractError = "an output combines evaluations/integrals NONLINEARLY (" + fct.var.name() + "): the integrator takes"
                      " one evaluation or integral, or an AFFINE combination of them -- a nonlinear combination of reductions"
                      " in t is lifted into hidden states before setup (_lift_nonlinear_outputs), so this one is of another kind";
      return false;
    }
    size_t const idx = _nf++;
    for( size_t j = 0; j < rec.size(); ++j ) add_record( idx, vDef[ rec[j] ], &A[j] );
    if( !( B[0].cst() && B[0].num().val() == 0. ) )
      add_to( _ns, idx, B[0].cst()? FFVar( B[0].num().val() ): subst1( _in_model_dag( B[0] ) ) );
  }
  blk_first.push_back( _nf );                             // the block of every output among the functions
  _blkFct.clear();
  for( size_t k = 0; k + 1 < blk_first.size(); ++k ) _blkFct.push_back( { blk_first[k], blk_first[k+1] - blk_first[k] } );

  if( tv_inputs.empty() || quad.empty() )                 // after the outputs: they may have added quadratures
    _mQUAD.assign( 1, quad );
  else{                                                    // integrands with time-varying inputs: per stage
    _mQUAD.assign( _ns, std::vector<FFVar>() );
    for( size_t k = 0; k < _ns; ++k ) _mQUAD[k] = subst_inputs( quad, elem_of_stage( k ) );
  }
  _nq = _mQ.size();
  // The IC system's placeholders are minted HERE, once, and not where _mDOT is built: they must be the
  _xlap( "G: integrands/outputs" );
  // LAST variables added to the model's dag.  Minting them mid-extraction -- before the parameters and
  // the initial rows are finalised -- segfaults FFODESLV's embedding, which is why the original code
  // created them inside _build_ic_system().  Hoisting them out of the per-call path is right; hoisting
  // them EARLIER is not.
  _mUpVar.clear();  _mInpParNdx.clear();
  if( _wants_initial_rows() ){
    _mDotVar.resize( _nx );  _mLftVar.resize( _nx );
    for( size_t i = 0; i < _nx; ++i ){
      _mDotVar[i] = FFModel::_dag->add_var( "ic_d"   + std::to_string(i) );
      _mLftVar[i] = FFModel::_dag->add_var( "ic_lft" + std::to_string(i) );
    }
    // one placeholder per time-varying input, standing for its value at the instant being solved at, and
    // the parameter indices of that input's levels so the value can be computed there
    for( size_t j = 0; j < _mTVInp.size(); ++j ){
      _mUpVar.push_back( FFModel::_dag->add_var( "ic_u" + std::to_string(j) ) );
      _mInpParNdx.push_back( parameter_index( _mTVInp[j] ) );
    }
    // The left-limit set a jump may read: u(tau^-) and dx/dt(tau^-).  Minted only where a transition
    // exists, since a plain restart reads neither.  The right-limit counterparts need no new variables:
    // u(tau^+) is _mUpVar and dx/dt(tau^+) is the derivative UNKNOWN the stop already solves for.
    if( !var_transition().empty() ){
      for( size_t j = 0; j < _mTVInp.size(); ++j )
        _mUmVar.push_back( FFModel::_dag->add_var( "ic_um" + std::to_string(j) ) );
      _mDotLftVar.resize( _nx );
      for( size_t i = 0; i < _nx; ++i )
        _mDotLftVar[i] = FFModel::_dag->add_var( "ic_dlft" + std::to_string(i) );
    }
  }
  _xlap( "H: ic placeholder vars" );
  if( !_build_ic_system() ) return false;
  _xlap( "I: _build_ic_system" );
  return true;
}

inline
bool
BASE_DE::_build_ic_system
()
{
  _icStart.ok = _icStop.ok = false;
  if( _mRESraw.empty() ) return true;
  // BOTH systems, once.  They share every row but the last block: the start takes the INITIAL rows, a stop
  // takes CONTINUITY on the differential states with the left state as data.  Built from the RAW rows, so
  // the time-varying inputs are still present to be replaced by _mUpVar and bound per stop -- that, and
  // nothing else, is what made this per-stage before.
  _icStopAt.clear();
  bool ok = _assemble_ic( _icStart, false );
  if( ok && _wants_initial_rows() ) ok = _assemble_ic( _icStop, true );
  if( ok && _wants_initial_rows() && !var_transition().empty() ){
    FFModel::t_TransitionJumps J;  std::string why;
    auto is_state = [&]( FFVar const& v ){ for( auto const& x : _mX ) if( x.id() == v.id() ) return true; return false; };
    if( !FFModel::_transition_jumps( var_transition(), is_state, J, why ) ){
      _extractError = "transition jumps: " + why;  return false; }
    for( auto const& G : J ){
      auto S = std::make_unique<t_ICSys>();
      if( !_assemble_ic( *S, true, &G ) ) return false;
      _icStopAt.emplace_back( G.tau, std::move( S ) );
    }
  }
  return ok;
}

inline
bool
BASE_DE::_assemble_ic
( t_ICSys& S, bool const at_stop, FFModel::t_TransitionJump const* G )
{
  delete S.dag;  S.dag = new FFGraph;
  S.row.clear(); S.unk.clear(); S.dotOf.clear(); S.eval.clear();
  S.ndx.clear();  for( FFSubgraph* sg : { &S.sgRow, &S.sgEval, &S.sgP, &S.sgQ, &S.sgL, &S.sgHid } ) sg->clear();
  if( !at_stop && _mICRES.empty() ) return true;

  // 1. the rows, in the MODEL's graph: the undivided evolution rows, then the closing block.
  std::vector<FFVar> rows;
  for( size_t k = 0; k < _mRESraw.size(); ++k ){
    FFVar r = _mRESraw[k];
    for( auto const& [ ix, co ] : _mMASSraw[k] ) r += co * _mDOT[ix];   // M.dx + R, undivided
    rows.push_back( r );
  }
  size_t const nDyn = rows.size();
  if( !at_stop ) rows.insert( rows.end(), _mICRES.begin(), _mICRES.end() );
  else{
    // Which states does this stop JUMP?  Their continuity is replaced, one row for one row, by the
    // transition's own -- that is what makes the count work out without a separate audit.
    std::set<long> jumped;
    if( G ) for( auto const& x : G->jump ) jumped.insert( x.id().second );
    for( size_t i = 0; i < _nx; ++i )
      if( _differential_state( i ) && !jumped.count( _mX[i].id().second ) )
        rows.push_back( _mX[i] - _mLftVar[i] );
    if( G ){
      // left is read at tau^-, right at tau^+: substitute the states of LEFT for the left-state
      // placeholders and leave RIGHT on the states themselves.  No restriction to an explicit map --
      // an implicit one is just a row, which is the whole reason this lives in DAESLV and not in _mIC.
      for( size_t k = 0; k < G->comp.size(); ++k ){
        size_t const it = G->comp[k] >> 16, ic = G->comp[k] & 0xffff;
        auto const& tr = var_transition().at( it );
        if( ic >= tr.left.size() || ic >= tr.right.size() ) continue;
        // LEFT is at tau^-: states, inputs and derivatives all take their left-limit placeholders, and
        // they are swapped HERE so the global passes below find nothing raw left in this row to rebind
        // to the tau^+ set.  RIGHT is at tau^+ and is left to those passes.
        std::vector<FFVar> lhs{ _in_model_dag( tr.left[ic] ) }, rhs{ _in_model_dag( tr.right[ic] ) };
        try{
          if( !_mFixTgt.empty() ){ lhs = FFModel::_dag->compose( lhs, _mFixTgt, _mFixRep );  rhs = FFModel::_dag->compose( rhs, _mFixTgt, _mFixRep ); }
          if( !_mDotLftVar.empty() ) lhs = FFModel::_dag->substitute( lhs, _mDOT, _mDotLftVar );
          if( !_mUmVar.empty() )     lhs = FFModel::_dag->compose( lhs, _mTVInp, _mUmVar );
          lhs = FFModel::_dag->compose( lhs, _mX, _mLftVar );
        }
        catch( ... ){ _extractError = "substituting the left limits of a transition failed"; return false; }
        rows.push_back( lhs[0] - rhs[0] );
      }
    }
  }

  // 2. the time-varying inputs become the placeholders u(tau), bound per stop.  compose(), not
  //    substitute(): an input is a plain VARIABLE, where a derivative is an auxiliary node.
  if( !_mTVInp.empty() ){
    try{ rows = FFModel::_dag->compose( rows, _mTVInp, _mUpVar ); }
    catch( ... ){ _extractError = "parameterising the time-varying inputs of the initial-condition rows failed";
                  return false; }
  }

  // 3. substitute every derivative node for a plain variable -- FFGraph::substitute takes auxiliary
  //    nodes, which a derivative is.  After this the rows are ordinary expressions.
  std::vector<FFVar> plain;
  try{ plain = FFModel::_dag->substitute( rows, _mDOT, _mDotVar ); }
  catch( ... ){ _extractError = "substituting the state derivatives in the initial-condition rows failed";
                return false; }

  // 4. which derivatives actually appear?  Those are the extra unknowns; an algebraic state has none.
  // SFAD, not FAD: this asks a purely STRUCTURAL question -- does state i's derivative appear at all --
  // and the dense form answers it by building rows*nx expressions and testing every one for being a
  // structural zero.  Invisible at nx = 5; quadratic on a discretised model, which is where this is
  // headed.  SFAD returns the non-zeros and nothing else.
  std::vector<bool> used( _nx, false );
  { auto const Js = FFModel::_dag->SFAD( (unsigned)plain.size(), plain.data(), (unsigned)_mDotVar.size(), _mDotVar.data() );
    for( unsigned e = 0; e < std::get<0>( Js ); ++e ){
      FFVar const& d = std::get<3>( Js )[e];
      if( d.cst() && d.num().val() == 0. ) continue;        // keep the old guard: a structural entry
      size_t const col = (size_t)std::get<2>( Js )[e];      // that simplifies to zero is not a use
      if( col < _nx ) used[col] = true;
    }
    delete[] std::get<1>( Js ); delete[] std::get<2>( Js ); delete[] std::get<3>( Js ); }
  // 5. move it all into this system's OWN graph
  std::vector<FFVar> srcV{ _mT[0] }, dstV( 1 );
  for( size_t i = 0; i < _nx; ++i ) srcV.push_back( _mX[i] );
  for( size_t j = 0; j < _np; ++j ) srcV.push_back( _mP[j] );
  for( size_t j = 0; j < _nc; ++j ) srcV.push_back( _mC[j] );
  for( auto const& v : _mUpVar ) srcV.push_back( v );
  for( auto const& v : _mUmVar ) srcV.push_back( v );
  for( size_t i = 0; i < _nx; ++i ) if( used[i] ) srcV.push_back( _mDotVar[i] );
  if( at_stop ){
    for( size_t i = 0; i < _nx; ++i ) srcV.push_back( _mLftVar[i] );
    for( auto const& v : _mDotLftVar ) srcV.push_back( v );
  }
  dstV.assign( srcV.size(), FFVar() );
  S.dag->insert( FFModel::_dag, srcV.size(), srcV.data(), dstV.data() );
  S.all = dstV;
  S.row.assign( plain.size(), FFVar() );
  S.dag->insert( FFModel::_dag, plain.size(), plain.data(), S.row.data() );

  for( size_t i = 0; i < _nx; ++i ) S.unk.push_back( dstV[ 1 + i ] );
  { size_t at = _ic_dot0();
    for( size_t i = 0; i < _nx; ++i ) if( used[i] ){ S.unk.push_back( dstV[at++] ); S.dotOf.push_back( i ); } }
  S.nLft = at_stop? _nx + _mDotLftVar.size(): 0;

  if( S.row.size() != S.unk.size() ){
    _extractError = "the consistent-initialisation system is not square: " + std::to_string( S.row.size() )
                  + " row(s) (" + std::to_string( nDyn ) + " dynamic + "
                  + std::to_string( S.row.size() - nDyn ) + ( at_stop? " continuity": " initial" )
                  + ") for " + std::to_string( S.unk.size() ) + " unknown(s)";
    S.row.clear(); S.unk.clear();
    return true;                                   // not fatal: the consumer reports it if it needs the solve
  }
  // SFAD, not FAD: the dense form builds n^2 expressions and evaluates them all, most of them structural
  // zeros.  This mirrors what the integrator already does for its own Jacobian, and is what lets a sparse
  // linear solver be offered under KINSOL rather than only a dense one.
  S.eval = S.row;
  { auto const Js = S.dag->SFAD( (unsigned)S.row.size(), S.row.data(), (unsigned)S.unk.size(), S.unk.data() );
    S.nnz = std::get<0>( Js );
    S.jrow.assign( S.nnz, 0 ); S.jcol.assign( S.nnz, 0 );
    for( unsigned e = 0; e < S.nnz; ++e ){
      S.jrow[e] = std::get<1>( Js )[e];
      S.jcol[e] = std::get<2>( Js )[e];
    }
    S.eval.insert( S.eval.end(), std::get<3>( Js ), std::get<3>( Js ) + S.nnz );
    delete[] std::get<1>( Js ); delete[] std::get<2>( Js ); delete[] std::get<3>( Js );
    // CSC, as the integrator's KLU path builds it, plus where each SFAD entry lands in the value array
    size_t const n = S.unk.size();
    std::vector< std::pair<size_t,size_t> > key;        // (col, row) ordered
    for( size_t e = 0; e < S.nnz; ++e ) key.emplace_back( S.jcol[e], S.jrow[e] );
    std::vector<size_t> ord( S.nnz );
    for( size_t e = 0; e < S.nnz; ++e ) ord[e] = e;
    std::sort( ord.begin(), ord.end(), [&]( size_t a, size_t b ){ return key[a] < key[b]; } );
    S.sp.colptr.assign( n + 1, 0 );
    S.sp.rowidx.assign( S.nnz, 0 );
    S.at.assign( S.nnz, 0 );
    for( size_t k2 = 0; k2 < S.nnz; ++k2 ){
      size_t const e = ord[k2];
      S.sp.rowidx[k2] = (sunindextype)S.jrow[e];
      S.at[e] = k2;
      ++S.sp.colptr[ S.jcol[e] + 1 ];
    }
    for( size_t c = 0; c < n; ++c ) S.sp.colptr[c+1] += S.sp.colptr[c];
    S.sp.jac = &BASE_DE::_ic_spjac; }
  // A declared JUMP breaks a state's continuity on purpose, so the inheritance argument that makes the
  // hidden levels safe at an ordinary stop -- the left state satisfied them, continuity carries them --
  // does not apply.  They are NOT imposed here: that would over-determine the stop unless the model
  // declared fewer jumps, which is a change to the degrees-of-freedom contract.  They are EVALUATED
  // after the solve instead, so a jump that leaves the manifold is reported rather than integrated from.
  if( G && !FFModel::hidden_levels().empty() ){
    std::vector<FFVar> h = FFModel::hidden_levels();
    try{
      if( !_mUpVar.empty() ) h = FFModel::_dag->compose( h, _mTVInp, _mUpVar );
      h = FFModel::_dag->substitute( h, _mDOT, _mDotVar );
    }
    catch( ... ){ h.clear(); }
    if( !h.empty() ){
      S.hid.assign( h.size(), FFVar() );
      S.dag->insert( FFModel::_dag, h.size(), h.data(), S.hid.data() );
      S.dHid.assign( h.size(), 0. );
    }
  }
  // dF/dp, for the SENSITIVITY initial conditions.  Differentiating F( z; p ) = 0 gives
  //     ( dF/dz ) . ( dz/dp ) = - dF/dp
  // a LINEAR system in the SAME Jacobian the state solve factorises, with one right-hand side per
  // parameter.  Built here so it shares this system's graph and its parameters, which are already
  // variables of it -- nothing is re-derived, which is the whole point: a separately derived
  // sensitivity IC is how the state IC and the sensitivity IC come to disagree silently.
  if( _np ){
    std::vector<FFVar> pv;
    for( size_t j = 0; j < _np; ++j ) pv.push_back( S.all[ 1 + _nx + j ] );
    auto const Jp = S.dag->SFAD( (unsigned)S.row.size(), S.row.data(), (unsigned)pv.size(), pv.data() );
    S.nnzP = std::get<0>( Jp );
    S.jrowP.assign( S.nnzP, 0 ); S.jcolP.assign( S.nnzP, 0 );
    for( unsigned e = 0; e < S.nnzP; ++e ){
      S.jrowP[e] = std::get<1>( Jp )[e];
      S.jcolP[e] = std::get<2>( Jp )[e];
    }
    S.evalP.assign( std::get<3>( Jp ), std::get<3>( Jp ) + S.nnzP );
    S.dEvalP.assign( S.nnzP, 0. );
    delete[] std::get<1>( Jp ); delete[] std::get<2>( Jp ); delete[] std::get<3>( Jp );
  }
  // dF/dq, q the input PLACEHOLDERS: a time-varying input enters the rows as its value at tau, bound by _ic_bind
  // from the LEVELS of the element at tau through the interpolant.  The levels are parameters, so dF/dp has a
  // second term, dF/dq . dq/dp, with dq/dp the interpolant's basis weights -- chained in ic_sens.  (Until 5 Nov
  // 2026 an INITIAL row x(0) = u(0) gave dx0/du = 0: the input's effect through the initial condition was lost.)
  { size_t const nUp = _mTVInp.size(), nLo = _mUmVar.size();
    if( _np && nUp + nLo ){
      std::vector<FFVar> qv;
      size_t const q0 = 1 + _nx + _np + _nc;
      for( size_t j = 0; j < nUp + nLo && q0 + j < S.all.size(); ++j ) qv.push_back( S.all[ q0 + j ] );
      auto const Jq = S.dag->SFAD( (unsigned)S.row.size(), S.row.data(), (unsigned)qv.size(), qv.data() );
      S.nnzQ = std::get<0>( Jq );
      S.jrowQ.assign( S.nnzQ, 0 ); S.jcolQ.assign( S.nnzQ, 0 );
      for( unsigned e = 0; e < S.nnzQ; ++e ){ S.jrowQ[e] = std::get<1>( Jq )[e];  S.jcolQ[e] = std::get<2>( Jq )[e]; }
      S.evalQ.assign( std::get<3>( Jq ), std::get<3>( Jq ) + S.nnzQ );
      S.dEvalQ.assign( S.nnzQ, 0. );
      delete[] std::get<1>( Jq ); delete[] std::get<2>( Jq ); delete[] std::get<3>( Jq );
    }
  }
  // dF/d(x^-, dx^-).  At a stop the system is F( z ; p, x^-, dx^- ) = 0 and the LEFT state depends on
  // the parameters as well, so the chain rule has a second term:
  //     ( dF/dz ) . ( dz/dp ) = - dF/dp - ( dF/dx^- ) . s^-  - ( dF/ddx^- ) . s'^-
  // Dropping it treats the left state as a constant, which silently halves the sensitivity through a
  // jump whose law carries the pre-jump value -- plan 3.13's "carry (s^-, s'^-), not s^- alone".
  if( at_stop && !_mLftVar.empty() ){
    size_t const lft0 = _ic_dot0() + S.dotOf.size();
    std::vector<FFVar> lv;
    for( size_t i = 0; i < _nx; ++i ) lv.push_back( S.all[ lft0 + i ] );
    for( size_t i = 0; i < _mDotLftVar.size(); ++i ) lv.push_back( S.all[ lft0 + _nx + i ] );
    S.nLftCol = lv.size();
    auto const Jl = S.dag->SFAD( (unsigned)S.row.size(), S.row.data(), (unsigned)lv.size(), lv.data() );
    S.nnzL = std::get<0>( Jl );
    S.jrowL.assign( S.nnzL, 0 ); S.jcolL.assign( S.nnzL, 0 );
    for( unsigned e = 0; e < S.nnzL; ++e ){
      S.jrowL[e] = std::get<1>( Jl )[e];
      S.jcolL[e] = std::get<2>( Jl )[e];
    }
    S.evalL.assign( std::get<3>( Jl ), std::get<3>( Jl ) + S.nnzL );
    S.dEvalL.assign( S.nnzL, 0. );
    delete[] std::get<1>( Jl ); delete[] std::get<2>( Jl ); delete[] std::get<3>( Jl );
  }
  S.dEval.assign( S.eval.size(), 0. );
  S.dVar.assign( _ic_dot0() + S.dotOf.size() + S.nLft, 0. );
  S.lev.clear();  S.nblk = 0;  S.whyMono.clear();
  if( _ic_decompose() ) _decompose_ic( S );                     // at setup: the solve only walks the levels
  S.ok = true;
  return true;
}

inline
void
BASE_DE::_decompose_ic
( t_ICSys& S )
{
  size_t const n = S.unk.size(), nr = S.row.size();
  if( !n || nr != n ) return;
  std::vector< std::vector<int> > pat( n );                    // row -> the unknowns it reads (0-based)
  for( size_t e = 0; e < S.nnz; ++e ) pat[ S.jrow[e] ].push_back( (int)S.jcol[e] );
  for( auto& r : pat ){ std::sort( r.begin(), r.end() );  r.erase( std::unique( r.begin(), r.end() ), r.end() ); }
  std::vector<int> IPERM( n ), IOR( n ), IB( n + 1 );  int NB = 0;
  if( !FFBLOCK::block_triangular( (unsigned)n, pat, IPERM.data(), IOR.data(), IB.data(), NB ) || NB <= 0 ){
    S.whyMono = "structurally singular (no transversal): solved as one system";
    FFModel::_disp( 1 ) << "BASE_DE::setup ** consistent initialisation" << ( &S == &_icStart? "": " at a stop" ) << ": " << S.whyMono << "\n";
    return; }
  auto first = [&]( int b ){ return (size_t)( IB[b] - 1 ); };
  auto last  = [&]( int b ){ return (size_t)( ( b + 1 < NB? IB[b+1]: (int)n + 1 ) - 1 ); };
  // position p of the permuted system: unknown IOR[p]-1, row IPERM[IOR[p]-1]-1 (FFBLOCK's convention)
  std::vector<int> blkOf( n, 0 ), lv( NB, 0 );
  for( int b = 0; b < NB; ++b ) for( size_t p = first( b ); p < last( b ); ++p ) blkOf[ IOR[p] - 1 ] = b;
  int nlev = 0;
  for( int b = 0; b < NB; ++b ){
    for( size_t p = first( b ); p < last( b ); ++p )
      for( int c : pat[ IPERM[ IOR[p] - 1 ] - 1 ] ){ int const bc = blkOf[c];  if( bc != b ) lv[b] = std::max( lv[b], lv[bc] + 1 ); }
    nlev = std::max( nlev, lv[b] + 1 );
  }
  S.nblk = NB;
  S.lev.clear();  S.lev.resize( nlev );
  for( int b = 0; b < NB; ++b ){
    auto& L = S.lev[ lv[b] ];  ++L.nblk;  L.big = std::max( L.big, last( b ) - first( b ) );
    if( last( b ) - first( b ) == 1 ){ size_t const p = first( b );  L.sunk.push_back( IOR[p] - 1 );  L.srow.push_back( IPERM[ IOR[p] - 1 ] - 1 );  continue; }
    for( size_t p = first( b ); p < last( b ); ++p ){ L.unk.push_back( IOR[p] - 1 );  L.row.push_back( IPERM[ IOR[p] - 1 ] - 1 ); }
  }
  std::vector<long> lrow( n, -1 ), lcol( n, -1 );
  S.nscal = S.naff = 0;
  size_t const dot0 = _ic_dot0();
  auto slot = [&]( size_t const u ){ return u < _nx? 1+u: dot0 + ( u - _nx ); };   // an unknown's place in S.all / S.dVar
  for( auto& L : S.lev ){
    // the scalar blocks: each row with its own derivative, and what FFInv says of the row in its unknown -- the
    // level's scalar unknowns the only independents (a row reads, among them, its own only).  The derivative is the
    // system's Jacobian entry, an expression already built -- unless the level's rows go through an operation that
    // propagates tangents itself (FFOp::has_tangent: the method of lines' residual), where that entry is an output of
    // the operation's whole Jacobian: there, since a row reads its own unknown only among the level's scalars, the
    // derivatives are ONE directional derivative of the rows, along the direction that is 1 on each of those
    // unknowns -- a single sweep through the operation
    if( !L.sunk.empty() ){
      size_t const m = L.sunk.size();
      L.evalS.assign( 2*m, FFVar( 0. ) );
      for( size_t i = 0; i < m; ++i ) L.evalS[i] = S.row[ L.srow[i] ];
      FFSubgraph sgR = S.dag->subgraph( m, L.evalS.data() );                // the rows alone
      bool tangent = false;
      for( auto const* op : sgR.l_op ) if( op->type >= FFOp::EXTERN && op->has_tangent( 1 ) ){ tangent = true;  break; }
      if( tangent ){
        std::vector<FFVar> unk( m ), one( m, FFVar( 1. ) );
        for( size_t i = 0; i < m; ++i ) unk[i] = S.all[ slot( L.sunk[i] ) ];
        FFVar const* const dS = S.dag->DFAD( m, L.evalS.data(), m, unk.data(), one.data() );
        for( size_t i = 0; i < m; ++i ) L.evalS[ m + i ] = dS[i];
        delete[] dS;
      }
      else{
        std::map< std::pair<size_t,size_t>, size_t > diag;
        for( size_t i = 0; i < m; ++i ) diag[ { L.srow[i], L.sunk[i] } ] = i;
        for( size_t e = 0; e < S.nnz; ++e ){ auto const it = diag.find( { S.jrow[e], S.jcol[e] } );  if( it != diag.end() ) L.evalS[ m + it->second ] = S.eval[ nr + e ]; }
      }
      L.dS.assign( 2*m, 0. );
      L.sgS = S.dag->subgraph( L.evalS.size(), L.evalS.data() );
      L.saff.assign( m, 0 );
      try{
        std::vector<FFInv> iv( S.all.size() ), irow( m );
        for( size_t i = 0; i < m; ++i ) iv[ slot( L.sunk[i] ) ].indep( (int)i );
        S.dag->eval( sgR, m, L.evalS.data(), irow.data(), S.all.size(), S.all.data(), iv.data() );
        for( size_t i = 0; i < m; ++i ){ auto const t = irow[i].inv( (int)i );  L.saff[i] = t.first && ( t.second == FFInv::L || t.second == FFInv::S ); }
      }
      catch( ... ){ L.saff.assign( m, 0 ); }                     // an operation FFInv cannot go through: none is known affine
      S.nscal += m;  for( char a : L.saff ) S.naff += a;
    }
    if( L.unk.empty() ) continue;
    for( size_t i = 0; i < L.row.size(); ++i ){ lrow[ L.row[i] ] = i;  lcol[ L.unk[i] ] = i; }
    for( size_t i : L.row ) L.evalF.push_back( S.row[i] );
    L.evalJ = L.evalF;
    for( size_t e = 0; e < S.nnz; ++e )
      if( lrow[ S.jrow[e] ] >= 0 && lcol[ S.jcol[e] ] >= 0 ){       // within the level: the blocks' own entries
        L.jr.push_back( lrow[ S.jrow[e] ] );  L.jc.push_back( lcol[ S.jcol[e] ] );  L.evalJ.push_back( S.eval[ nr + e ] ); }
    L.dF.assign( L.evalF.size(), 0. );  L.dJ.assign( L.evalJ.size(), 0. );
    L.sgF = S.dag->subgraph( L.evalF.size(), L.evalF.data() );
    L.sgJ = S.dag->subgraph( L.evalJ.size(), L.evalJ.data() );
    // CSC of the level's Jacobian, as the whole system's
    size_t const m = L.unk.size(), ne = L.jr.size();
    std::vector<size_t> ord( ne );  for( size_t e = 0; e < ne; ++e ) ord[e] = e;
    std::sort( ord.begin(), ord.end(), [&]( size_t a, size_t b ){ return std::make_pair( L.jc[a], L.jr[a] ) < std::make_pair( L.jc[b], L.jr[b] ); } );
    L.sp.colptr.assign( m + 1, 0 );  L.sp.rowidx.assign( ne, 0 );  L.at.assign( ne, 0 );
    for( size_t k2 = 0; k2 < ne; ++k2 ){ size_t const e = ord[k2];  L.sp.rowidx[k2] = (sunindextype)L.jr[e];  L.at[e] = k2;  ++L.sp.colptr[ L.jc[e] + 1 ]; }
    for( size_t c = 0; c < m; ++c ) L.sp.colptr[c+1] += L.sp.colptr[c];
    L.sp.jac = &BASE_DE::_ic_lspjac;
    for( size_t i = 0; i < L.row.size(); ++i ){ lrow[ L.row[i] ] = -1;  lcol[ L.unk[i] ] = -1; }
  }
  size_t big = 0;  for( auto const& L : S.lev ) big = std::max( big, L.big );
  FFModel::_disp( 1 ) << "BASE_DE::setup ** consistent initialisation" << ( &S == &_icStart? "": " at a stop" ) << ": " << n
                      << " unknowns, " << NB << " diagonal block(s) of the block-triangular form (largest " << big << ") in "
                      << nlev << " level(s); " << S.nscal << " scalar block(s), " << S.naff << " affine in their unknown\n";
}

inline
bool
BASE_DE::explicit_initial_conditions
()
const
{
  // Is every initial-condition row affine in exactly ONE state, with a constant coefficient, and free of
  // derivatives?  That decides whether the solver may set x(0) directly and skip KINSOL.
  //
  // This used to be answered with TWO dense nx x nx symbolic Jacobians -- FAD( ICRES, X ) and
  // FAD( ICRES, DOT ) -- O(n^2) DAG nodes built at EVERY solve, since _IC_D_STA asks on each call: at
  // 1600 states that was 730 ms per solve, more than the whole CVODES integration (0.44 s sparse), and
  // the reason sparse looked barely better than dense in DAESLV_scaling (2026-10-25).  The question is
  // structural: one subgraph walk per row names the states it depends on and whether a derivative node
  // sits in it; only the one coefficient that then matters is differentiated.  And the answer is a
  // property of the MODEL, so it is computed once and cached.
  if( _mICRES.empty() ) return false;
  if( _explicitIC_cached ) return _explicitIC;
  _explicitIC_cached = true;  _explicitIC = false;
  std::set<long> stateId;  for( auto const& x : _mX ) stateId.insert( x.id().second );
  std::set<long> tvId;     for( auto const& u : _mTVInp ) tvId.insert( u.id().second );
  for( auto const& u : _mUpVar ) tvId.insert( u.id().second );
  std::string const dname = "Partial[" + ( _mT.empty()? std::string(): _mT[0].name() ) + "]";
  for( auto const& row : _mICRES ){
    auto sg = FFModel::_dag->subgraph( 1, &row );
    for( auto const* op : sg.l_op )                                    // any derivative node at all?
      if( op && op->type >= FFOp::EXTERN && op->name() == dname ) return false;
    for( auto const* v : sg.v_indep )                                  // a TIME-VARYING input: its value at t0 is bound
      if( tvId.count( v->id().second ) ) return false;                 // by the solve, not evaluable from the divided form
    FFVar const* the_state = nullptr;  size_t nst = 0;
    for( auto const* v : sg.v_indep )
      if( stateId.count( v->id().second ) ){ ++nst; the_state = v; }
    if( nst != 1 ) return false;                                      // not pinned by one state
    FFVar const xs = *the_state;
    auto J = FFModel::_dag->SFAD( 1, &row, 1, &xs );                   // ONE entry: its coefficient
    bool ok = ( std::get<0>( J ) == 1 && std::get<3>( J )[0].cst() && std::get<3>( J )[0].num().val() != 0. );
    delete[] std::get<1>( J );  delete[] std::get<2>( J );  delete[] std::get<3>( J );
    if( !ok ) return false;                                           // coefficient not a nonzero constant
  }
  _explicitIC = true;
  return true;
}

inline
bool
BASE_DE::ic_probe
( std::vector<double>& z0, std::vector<double>& F, std::vector<double>& J,
  std::vector<double> const& par )
{
  t_ICSys& S = _icStart;
  if( S.row.empty() ) return false;
  _ic_bind( S, _dT.empty()? 0.: _dT[0], par );
  size_t const n = S.unk.size(), dot0 = _ic_dot0();
  z0.assign( n, 0. );
  for( size_t i = 0; i < _nx && i < n; ++i ) z0[i] = S.dVar[1+i];
  for( size_t d = 0; d < S.dotOf.size(); ++d ) z0[_nx+d] = S.dVar[ dot0 + d ];
  F.assign( n, 0. );  J.assign( n*n, 0. );
  _icCur = &S;
  _ic_res( (int)n, z0.data(), F.data(), this );
  _ic_jac( (int)n, z0.data(), J.data(), this );
  _icCur = nullptr;
  return true;
}

inline
bool
BASE_DE::ic_sens
( std::vector< std::vector<double> >& dxdp, std::vector< std::vector<double> >& ddxdp )
{
  dxdp.assign( _np, std::vector<double>( _nx, 0. ) );
  ddxdp.assign( _np, std::vector<double>( _nx, 0. ) );
  if( !_icLast || _icLast->row.empty() ) return false;
  if( !_np ) return true;
  t_ICSys& S = *_icLast;
  size_t const n = S.unk.size(), dot0 = _ic_dot0();

  // - dF/dp at the solved point.  S.dVar still holds it: the state solve scattered its last iterate,
  // and the caller is expected to come straight here.
  std::vector<double> rhs( n * _np, 0. );
  if( S.nnzP ){
    S.ev( S.sgP, S.evalP.size(), S.evalP.data(), S.dEvalP.data() );
    for( size_t e = 0; e < S.nnzP; ++e )
      if( S.jcolP[e] < _np && S.jrowP[e] < n ) rhs[ S.jcolP[e]*n + S.jrowP[e] ] = -S.dEvalP[e];
  }
  // ... the PLACEHOLDER term: dF/dq . dq/dp, dq/dp the interpolant's weights over the levels of the element at tau
  if( S.nnzQ ){
    S.ev( S.sgQ, S.evalQ.size(), S.evalQ.data(), S.dEvalQ.data() );
    double const tau = S.dVar[0];
    size_t const nUp = _mTVInp.size();
    for( size_t e = 0; e < S.nnzQ; ++e ){
      size_t const r = S.jrowQ[e], c = S.jcolQ[e];
      if( r >= n ) continue;
      int const side = c >= nUp? 1: 0;
      std::vector<size_t> ndx;  std::vector<double> w;
      _ic_level_weights( tau, side, c - ( side? nUp: 0 ), ndx, w );
      for( size_t q = 0; q < ndx.size() && q < w.size(); ++q )
        if( ndx[q] < _np ) rhs[ ndx[q]*n + r ] -= S.dEvalQ[e] * w[q];
    }
  }
  // ... and the LEFT-state term, where this is a stop and the caller carried (s^-, s'^-) in
  if( S.nnzL && !_icLeftSens.empty() ){
    S.ev( S.sgL, S.evalL.size(), S.evalL.data(), S.dEvalL.data() );
    for( size_t j = 0; j < _np; ++j )
      for( size_t e = 0; e < S.nnzL; ++e ){
        size_t const c = S.jcolL[e], r = S.jrowL[e];
        if( r >= n ) continue;
        double sv = 0.;
        if( c < _nx ){ if( j < _icLeftSens.size() && c < _icLeftSens[j].size() ) sv = _icLeftSens[j][c]; }
        else { size_t const d = c - _nx;
               if( j < _icLeftSensDot.size() && d < _icLeftSensDot[j].size() ) sv = _icLeftSensDot[j][d]; }
        rhs[ j*n + r ] -= S.dEvalL[e] * sv;
      }
  }

  // dF/dz at the same point, through the SAME callbacks KINSOL drove, factorised as the IC solve was
  std::vector<double> z( n, 0. );
  for( size_t i = 0; i < _nx && i < n; ++i ) z[i] = S.dVar[1+i];
  for( size_t d = 0; d < S.dotOf.size(); ++d ) z[_nx+d] = S.dVar[ dot0 + d ];
  // one factorisation, _np back-substitutions
  SUNContext ctx = nullptr;
  if( SUNContext_Create( SUN_COMM_NULL, &ctx ) < 0 ) return false;
  t_ICFactor F;
  bool ok = _ic_factor( S, n, z.data(), ctx, false, F );
  for( size_t j = 0; ok && j < _np; ++j ){
    double* bd = N_VGetArrayPointer( F.b );
    for( size_t r = 0; r < n; ++r ) bd[r] = rhs[ j*n + r ];
    ok = ( SUNLinSolSolve( F.LS, F.A, F.b, F.b, 0. ) == 0 );
    if( !ok ) break;
    for( size_t i = 0; i < _nx && i < n; ++i ) dxdp[j][i] = bd[i];
    for( size_t d = 0; d < S.dotOf.size(); ++d ) ddxdp[j][ S.dotOf[d] ] = bd[_nx+d];
  }
  F.free();
  SUNContext_Free( &ctx );
  return ok;
}

inline
bool
BASE_DE::ic_adjoint
( double const tau, std::vector<double> const& xleft, std::vector<double> const& dxleft,
  std::vector<double> const& xplus, std::vector<double> const& dxplus,
  std::vector<double> const& vplus, std::vector<double> const& par,
  std::vector<double>& vminus, std::vector<double>& dvminus, std::vector<double>& dGdp )
{
  vminus.assign( _nx, 0. );  dvminus.assign( _nx, 0. );
  if( dGdp.size() < _np ) dGdp.assign( _np, 0. );
  // the stop system at this tau, exactly as restart_ic() picks it
  t_ICSys* S = &_icStop;
  for( auto const& [t0,Sj] : _icStopAt ) if( std::fabs( t0 - tau ) <= options.TTOL ){ S = Sj.get(); break; }
  if( !S->ok || S->row.empty() ) return false;
  size_t const n = S->unk.size();

  // bind it as the forward solve was: parameters, inputs at tau, the LEFT data, then the solution
  _icLeft = xleft;  _icLeftDot = dxleft;
  _ic_bind( *S, tau, par );
  _icLeft.clear();  _icLeftDot.clear();
  std::vector<double> z( n, 0. );
  for( size_t i = 0; i < _nx && i < xplus.size(); ++i ) z[i] = xplus[i];
  for( size_t d = 0; d < S->dotOf.size(); ++d ) z[_nx+d] = S->dotOf[d] < dxplus.size()? dxplus[ S->dotOf[d] ]: 0.;
  _icCur = S;  _ic_scatter( this, (int)n, z.data() );

  // dF/dz at the solution, TRANSPOSED, against [ v^+ ; 0 ] -- factorised as the IC solve was
  _icCur = nullptr;
  SUNContext ctx = nullptr;
  if( SUNContext_Create( SUN_COMM_NULL, &ctx ) < 0 ) return false;
  t_ICFactor F;
  bool ok = _ic_factor( *S, n, z.data(), ctx, true, F );
  if( ok ){
    for( size_t r = 0; r < n; ++r ) N_VGetArrayPointer( F.b )[r] = r < _nx && r < vplus.size()? vplus[r]: 0.;
    ok = ( SUNLinSolSolve( F.LS, F.A, F.b, F.b, 0. ) == 0 );
  }
  if( ok ){
    double const* mu = N_VGetArrayPointer( F.b );
    // v^- = -( dF/dx^- )^T mu, the dx^- block likewise
    if( S->nnzL ){
      S->ev( S->sgL, S->evalL.size(), S->evalL.data(), S->dEvalL.data() );
      for( size_t e = 0; e < S->nnzL; ++e ){
        size_t const c = S->jcolL[e], r = S->jrowL[e];
        if( r >= n ) continue;
        if( c < _nx ) vminus[c] -= S->dEvalL[e] * mu[r];
        else if( c - _nx < _nx ) dvminus[ c - _nx ] -= S->dEvalL[e] * mu[r];
      }
    }
    // dG/dp += -( dF/dp )^T mu
    if( S->nnzP ){
      S->ev( S->sgP, S->evalP.size(), S->evalP.data(), S->dEvalP.data() );
      for( size_t e = 0; e < S->nnzP; ++e )
        if( S->jcolP[e] < _np && S->jrowP[e] < n ) dGdp[ S->jcolP[e] ] -= S->dEvalP[e] * mu[ S->jrowP[e] ];
    }
    // ... and the PLACEHOLDER term, the adjoint of ic_sens's: dG/dp += -( dF/dq . dq/dp )^T mu, dq/dp the interpolant's
    // weights over the levels of the element at tau.  Missing until 7 Nov 2026: a transition reading a time-varying
    // input had no adjoint gradient w.r.t. it (x(tau+) = x(tau-) + g: forward dJ/dg = (1, 0), adjoint (0, 0); ODESLV's
    // adjoint was right) -- found writing the MoL transition gate, then reproduced on a pointwise model.
    if( S->nnzQ ){
      S->ev( S->sgQ, S->evalQ.size(), S->evalQ.data(), S->dEvalQ.data() );
      double const tq = S->dVar[0];
      size_t const nUp = _mTVInp.size();
      for( size_t e = 0; e < S->nnzQ; ++e ){
        size_t const r = S->jrowQ[e], c = S->jcolQ[e];
        if( r >= n ) continue;
        int const side = c >= nUp? 1: 0;
        std::vector<size_t> ndx;  std::vector<double> w;
        _ic_level_weights( tq, side, c - ( side? nUp: 0 ), ndx, w );
        for( size_t q = 0; q < ndx.size() && q < w.size(); ++q )
          if( ndx[q] < _np ) dGdp[ ndx[q] ] -= S->dEvalQ[e] * w[q] * mu[r];
      }
    }
  }
  F.free();
  SUNContext_Free( &ctx );
  return ok;
}

inline
bool
BASE_DE::_ic_factor
( t_ICSys& S, size_t const n, double const* z, SUNContext ctx, bool const transposed, t_ICFactor& F )
{
  F.b = N_VNew_Serial( (sunindextype)n, ctx );
  if( !F.b ) return false;
  bool const sparse = _ic_knobs().SPARSE && !S.sp.colptr.empty() && S.sp.colptr.size() == n + 1;
#if defined( CRONOS__WITH_KLU )
  if( sparse ){
    size_t const nnz = S.sp.rowidx.size();
    std::vector<double> val( nnz, 0. );
    _icCur = &S;  _ic_spjac( (int)n, z, val.data(), this );  _icCur = nullptr;
    F.A = SUNSparseMatrix( (sunindextype)n, (sunindextype)n, (sunindextype)nnz, CSC_MAT, ctx );
    if( !F.A ) return false;
    sunindextype* cp = SUNSparseMatrix_IndexPointers( F.A );
    sunindextype* ri = SUNSparseMatrix_IndexValues( F.A );
    sunrealtype*  d  = SUNSparseMatrix_Data( F.A );
    if( !transposed ){
      for( size_t c = 0; c <= n; ++c ) cp[c] = S.sp.colptr[c];
      for( size_t e = 0; e < nnz; ++e ){ ri[e] = S.sp.rowidx[e];  d[e] = val[e]; }
    }
    else{                                                      // the CSC of the transpose: column = pattern row
      std::vector<sunindextype> cnt( n + 1, 0 );
      for( size_t c = 0; c < n; ++c ) for( sunindextype e = S.sp.colptr[c]; e < S.sp.colptr[c+1]; ++e ) ++cnt[ S.sp.rowidx[e] + 1 ];
      cp[0] = 0;  for( size_t c = 0; c < n; ++c ) cp[c+1] = cp[c] + cnt[c+1];
      std::vector<sunindextype> next( cp, cp + n );
      for( size_t c = 0; c < n; ++c )
        for( sunindextype e = S.sp.colptr[c]; e < S.sp.colptr[c+1]; ++e ){
          sunindextype const pos = next[ S.sp.rowidx[e] ]++;
          ri[pos] = (sunindextype)c;  d[pos] = val[e];
        }
    }
    F.LS = SUNLinSol_KLU( F.b, F.A, ctx );
    return F.LS && SUNLinSolSetup( F.LS, F.A ) == 0;
  }
#endif
  std::vector<double> J( n*n, 0. );
  _icCur = &S;  _ic_jac( (int)n, z, J.data(), this );  _icCur = nullptr;
  F.A = SUNDenseMatrix( (sunindextype)n, (sunindextype)n, ctx );
  if( !F.A ) return false;
  for( size_t c = 0; c < n; ++c )
    for( size_t r = 0; r < n; ++r ) SM_ELEMENT_D( F.A, r, c ) = transposed? J[ c + n*r ]: J[ r + n*c ];
  F.LS = SUNLinSol_Dense( F.b, F.A, ctx );
  return F.LS && SUNLinSolSetup( F.LS, F.A ) == 0;
}

inline
BASE_KINSOL::Report
BASE_DE::solve_ic
( std::vector<double>& x, std::vector<double>& dx, BASE_KINSOL::Knobs const& k,
  std::vector<double> const& par )
{
  _icLeft.clear();  _icLeftSens.clear();  _icLeftSensDot.clear();
  return _ic_solve( _icStart, _dT.empty()? 0.: _dT[0], x, dx, k, par );
}

inline
void
BASE_DE::_ic_bind
( t_ICSys& S, double const tau, std::vector<double> const& par )
{
  size_t const nUp = _mUpVar.size();
  S.dVar[0] = tau;                      // the instant this system is being solved at, NOT always t0
  for( size_t j = 0; j < _np && j < par.size(); ++j ) S.dVar[ 1 + _nx + j ] = par[j];
  for( size_t j = 0; j < _nc && j < _dIcCst.size(); ++j ) S.dVar[ 1 + _nx + _np + j ] = _dIcCst[j];

  // Bind each time-varying input to its value AT tau.  This is the whole of what used to require a system
  // per stage: the geometry lives in computing these numbers, never in the rows.  u(tau^+) -- the element
  // STARTING at tau -- because the rows being solved are those in force after the stop.
  // u(tau^-) sits at the same offset pattern, one block later: the element ENDING at tau, same basis.
  for( int side = 0; side < 2; ++side ){
    size_t const nThis = side? _mUmVar.size(): nUp;
    if( !nThis ) continue;
    size_t const e = _elem_of( tau, side? FFDom::MINUS: FFDom::PLUS );
    double const te = _mElemBnd.at( e ), he = _mElemBnd.at( e+1 ) - te;
    double const sc = he > 0.? ( tau - te ) / he: 0.;
    size_t const base = 1 + _nx + _np + _nc + ( side? nUp: 0 );
    for( size_t j = 0; j < nThis; ++j ){
      auto const& sn  = _mInpNodes[ _mTVInp[j].name() ];
      auto const& ndx = _mInpParNdx[j];
      size_t const nn = sn.size();
      std::vector<double> nodal;
      if( nn < 2 ){ if( e < ndx.size() ) nodal.push_back( par.at( ndx[e] ) ); }
      else for( size_t q = 0; q < nn && e*nn+q < ndx.size(); ++q ) nodal.push_back( par.at( ndx[e*nn+q] ) );
      S.dVar[ base + j ] = nodal.empty()? 0.: _interp_level( sn, nodal, sc );
    }
  }

  size_t const dot0 = _ic_dot0();
  { std::vector<double> const ref = _ic_seed();
    for( size_t i = 0; i < _nx; ++i ) S.dVar[1+i] = _icLeft.size() == _nx? _icLeft[i]: ref[i];
    for( size_t d = 0; d < S.dotOf.size(); ++d ) S.dVar[ dot0 + d ] = 0.;
    // the continuity rows read the LEFT state as data; seeding from it too is the best start there is
    size_t const lft0 = dot0 + S.dotOf.size();
    for( size_t i = 0; i < _nx && i < _icLeft.size() && i < S.nLft; ++i ) S.dVar[ lft0 + i ] = _icLeft[i];
    // and the left-limit DERIVATIVES, which arrive as data exactly as the left state does
    for( size_t i = 0; i < _mDotLftVar.size() && i < _icLeftDot.size(); ++i )
      S.dVar[ lft0 + _nx + i ] = _icLeftDot[i]; }

}

inline
BASE_KINSOL::Report
BASE_DE::_ic_solve
( t_ICSys& S, double const tau, std::vector<double>& x, std::vector<double>& dx,
  BASE_KINSOL::Knobs const& k, std::vector<double> const& par )
{
  BASE_KINSOL::Report R;
  if( S.row.empty() ){
    R.message = _extractError.empty()? "no consistent-initialisation system was built": _extractError;
    return R;
  }
  _ic_bind( S, tau, par );

  size_t const dot0 = _ic_dot0();
  std::vector<double> z( S.unk.size() );
  for( size_t i = 0; i < _nx; ++i ) z[i] = S.dVar[1+i];
  for( size_t d = 0; d < S.dotOf.size(); ++d ) z[_nx+d] = S.dVar[ dot0 + d ];

  _icLast = &S;
  _icCur = &S;
  // INITIAL.DECOMPOSITION = BLOCK_TRIANGULAR: the levels of the block lower-triangular form built at setup, in order,
  // each by its own Newton iteration with the levels before it fixed, then the whole system -- which polishes the
  // point to the integrator's error weights where asked, and is the acceptance test of either way.  A level that
  // fails is reported by name, with the option that solves the system as one; nothing is retried as one system.
  long itLev = 0;
  BASE_KINSOL::Report RLworst;  RLworst.status = BASE_KINSOL::AT_ROOT;   // the worst outcome among the levels
  if( !S.lev.empty() && _ic_decompose() ){
    BASE_KINSOL::Knobs kl = k;  kl.RTOL = kl.ATOL = 0.;          // the polish is the whole system's
    // The Newton step of a level is bounded as the whole system's would be.  With the line search off KINSOL bounds a
    // step by 1000 times the norm of the vector it is GIVEN (1 at least): for a level that is its own unknowns, which
    // are often seeded at zero while the rest of the iterate is not -- a bound of 1 where the whole solve has
    // thousands (DAESLV_molburger_move (F), 28 Nov 2026: level 4 of 8, 18 unknowns at zero that move by 18.7, five
    // steps of length 1 and KIN_MXNEWT_5X_EXCEEDED, where the whole system converges under plain Newton).
    if( !kl.LINESEARCH && kl.MAXNEWTONSTEP <= 0. ){
      double zn = 0.;  for( double const v : z ) zn += v*v;
      kl.MAXNEWTONSTEP = std::max( 1., 1e3*std::sqrt( zn ) ); }
    for( size_t l = 0; l < S.lev.size(); ++l ){
      auto& L = S.lev[l];
      _ic_scatter( this, (int)z.size(), z.data() );                  // the levels before this one, as they were solved
      BASE_KINSOL::Report RS;  RS.status = BASE_KINSOL::AT_ROOT;
      if( !L.sunk.empty() ){                                          // the scalar blocks: no KINSOL
        RS = _ic_scalars( S, L, z, kl );
        itLev += RS.iterations;
        if( RS.status == BASE_KINSOL::RANK_DEFICIENT || ( RS.status == BASE_KINSOL::OK && RLworst.status == BASE_KINSOL::AT_ROOT ) ) RLworst = RS;
      }
      if( RS.status != BASE_KINSOL::FAILED && L.unk.empty() ) continue;
      BASE_KINSOL::Report RL = RS;
      if( RS.status != BASE_KINSOL::FAILED ){
      _ic_scatter( this, (int)z.size(), z.data() );
      std::vector<double> y( L.unk.size() );
      for( size_t i = 0; i < y.size(); ++i ) y[i] = z[ L.unk[i] ];
      _icLev = &L;
      bool const sparse = kl.SPARSE && y.size() > 1;
      RL = BASE_KINSOL::solve( (int)y.size(), &BASE_DE::_ic_lres, &BASE_DE::_ic_ljac, this, y, kl, sparse? &L.sp: nullptr );
      _icLev = nullptr;
      for( size_t i = 0; i < y.size(); ++i ) z[ L.unk[i] ] = y[i];
      itLev += RL.iterations;
      if( RL.status == BASE_KINSOL::RANK_DEFICIENT || ( RL.status == BASE_KINSOL::OK && RLworst.status == BASE_KINSOL::AT_ROOT ) ) RLworst = RL;
      }
      if( RL.status == BASE_KINSOL::FAILED ){
        std::ostringstream m;
        m << "level " << l + 1 << " of " << S.lev.size() << " of the block-triangular form";
        if( RS.status == BASE_KINSOL::FAILED ) m << ", a scalar block: " << RL.message;
        else{
          m << " (" << L.nblk - L.sunk.size() << " block(s), " << L.unk.size() << " unknown(s):";
          for( size_t i = 0; i < L.unk.size() && i < 8; ++i ) m << ( i? ", ": " " ) << _ic_unknown_name( S, L.unk[i] );
          if( L.unk.size() > 8 ) m << ", ...";
          m << "): " << RL.message << " (INITIAL.DECOMPOSITION = MONOLITHIC solves the system as one)"; }
        _icCur = nullptr;
        BASE_KINSOL::Report F = RL;  F.message = m.str();  F.iterations = itLev;
        x.assign( _nx, 0. ); dx.assign( _nx, 0. );
        for( size_t i = 0; i < _nx; ++i ) x[i] = z[i];
        for( size_t d = 0; d < S.dotOf.size(); ++d ) dx[ S.dotOf[d] ] = z[_nx+d];
        return F;
      }
    }
  }
  R = BASE_KINSOL::solve( (int)z.size(), &BASE_DE::_ic_res, &BASE_DE::_ic_jac, this, z, k, &S.sp );
  // the report is the solve's as a whole: a level that converged makes it converged although the whole system then
  // starts at its root; a level that converged only linearly (a rank-deficient block) makes it rank-deficient
  if( R.status == BASE_KINSOL::AT_ROOT && RLworst.status != BASE_KINSOL::AT_ROOT ){ R.status = RLworst.status;  R.message = RLworst.message; }
  else if( R.status == BASE_KINSOL::OK && RLworst.status == BASE_KINSOL::RANK_DEFICIENT ){ R.status = RLworst.status;  R.message = RLworst.message; }
  R.iterations += itLev;
  _icCur = nullptr;
  // INITIAL.CHECK_BOUNDS: a solution outside the bounds the model asserts is a failure, named
  if( R.status != BASE_KINSOL::FAILED && _ic_check_bounds() ){
    std::ostringstream m;  size_t nout = 0;
    for( size_t u = 0; u < z.size(); ++u ){
      auto const [lo, up] = _ic_bounds( S, u );
      double const tol = 1e2*std::numeric_limits<double>::epsilon()*( 1. + std::fabs( z[u] ) );
      if( z[u] >= lo - tol && z[u] <= up + tol ) continue;
      if( !nout++ ) m << ( u < _nx? "the state ": "" ) << _ic_unknown_name( S, u ) << " = " << z[u]
                      << " is outside its bounds [" << lo << ", " << up << "]";
    }
    if( nout ){ if( nout > 1 ) m << " (and " << nout - 1 << " more)";  m << " at t = " << tau << " (INITIAL.CHECK_BOUNDS)";
      R.status = BASE_KINSOL::FAILED;  R.message = m.str(); }
  }

  x.assign( _nx, 0. ); dx.assign( _nx, 0. );
  for( size_t i = 0; i < _nx; ++i ) x[i] = z[i];
  for( size_t d = 0; d < S.dotOf.size(); ++d ) dx[ S.dotOf[d] ] = z[_nx+d];

  _icHidRes = 0.;
  if( !S.hid.empty() && R.status != BASE_KINSOL::FAILED ){
    _icCur = &S;  _ic_scatter( this, (int)z.size(), z.data() );  _icCur = nullptr;
    S.ev( S.sgHid, S.hid.size(), S.hid.data(), S.dHid.data() );
    for( double const v : S.dHid ) _icHidRes = std::max( _icHidRes, std::fabs( v ) );
    if( _icHidRes > options.TTOL )
      std::cerr << "** the declared jump at t = " << tau << " leaves the HIDDEN constraint manifold:"
                   " worst |level| = " << _icHidRes << ".  The reduced model's lower differentiation"
                   " levels are invariants of its flow, not rows of it, so nothing restores them -- the"
                   " integration from here is off the manifold.  Make the jump law consistent with them,"
                   " or declare fewer jumps and let them supply the rest." << std::endl;
  }
  return R;
}

//! Scatter the KINSOL iterate into the current system's value array: the states first, then the
//! derivative unknowns, which sit after the parameters, constants and input placeholders.
inline
void
BASE_DE::_ic_scatter
( BASE_DE* M, int const n, double const* z )
{
  t_ICSys& S = *M->_icCur;
  size_t const dot0 = M->_ic_dot0();
  for( int i = 0; i < n; ++i ) S.dVar[ i < (int)M->_nx? 1+i: dot0 + ( i - M->_nx ) ] = z[i];
}

inline
BASE_KINSOL::Report
BASE_DE::_ic_scalars
( t_ICSys& S, t_ICSys::t_Level& L, std::vector<double>& z, BASE_KINSOL::Knobs const& k )
{
  BASE_KINSOL::Report R;  R.status = BASE_KINSOL::AT_ROOT;  R.message = "already consistent";
  size_t const m = L.sunk.size(), dot0 = _ic_dot0();
  if( !m ) return R;
  double const inf = std::numeric_limits<double>::infinity();
  auto slot = [&]( size_t const u ){ return u < _nx? 1+u: dot0 + ( u - _nx ); };
  // one evaluation of the rows and of their derivatives, at the points y
  std::vector<double> y( m ), f( m ), J( m );
  auto eval = [&]( std::vector<double> const& at, std::vector<double>& fo, std::vector<double>& Jo ){
    for( size_t i = 0; i < m; ++i ) S.dVar[ slot( L.sunk[i] ) ] = at[i];
    S.ev( L.sgS, L.evalS.size(), L.evalS.data(), L.dS.data() );
    for( size_t i = 0; i < m; ++i ){ fo[i] = L.dS[i];  Jo[i] = L.dS[m+i]; } };
  auto name = [&]( size_t const i ){ return _ic_unknown_name( S, L.sunk[i] ); };
  auto fail = [&]( size_t const i, std::string const& why ){
    std::ostringstream os;  os << name( i ) << " = " << y[i] << " (residual " << f[i] << "): " << why;
    R.status = BASE_KINSOL::FAILED;  R.message = os.str(); };
  // the bounds; an iterate that starts outside them starts at the nearer one
  std::vector<double> lo( m, -inf ), up( m, inf );
  for( size_t i = 0; i < m; ++i ){
    y[i] = z[ L.sunk[i] ];
    if( L.saff[i] ) continue;
    std::tie( lo[i], up[i] ) = _ic_bounds( S, L.sunk[i] );
    y[i] = std::min( std::max( y[i], lo[i] ), up[i] );
  }
  eval( y, f, J );
  // 0: done; 1: iterating
  std::vector<char> act( m, 0 ), aff( m, 0 );  size_t nact = 0;  bool moved = false, slow = false, anyaff = false;
  // A scalar AT ITS ROOT where its row's derivative vanishes is not determined by its row there -- a multiple root, or
  // a coefficient that is zero: the Jacobian of the whole system is rank-deficient at this point.  The whole-system
  // iteration says so when it factorises on the way; a block at its root is never factorised, so it is said here,
  // from the derivative the evaluation gives anyway (DAESLV_test2 (B), the pendulum released horizontally).
  size_t nsing = 0, ising = 0;
  auto singular = [&]( size_t const i ){ if( !nsing++ ) ising = i; };
  for( size_t i = 0; i < m; ++i ){
    if( !std::isfinite( f[i] ) ){ fail( i, "its row is not finite here" );  break; }
    if( std::fabs( f[i] ) <= k.FTOL ){ if( J[i] == 0. || !std::isfinite( J[i] ) ) singular( i );  continue; }
    moved = true;
    if( L.saff[i] ){                                               // affine in its unknown: one step, exact
      if( J[i] == 0. || !std::isfinite( J[i] ) ){ fail( i, "its row is affine in it with a zero coefficient here: singular" );  break; }
      // (whether the rounding of this residual can leave the row above FTOL: see below)
      if( std::numeric_limits<double>::epsilon()*( std::fabs( f[i] ) + std::fabs( J[i]*y[i] ) ) > 0.1*k.FTOL ){ aff[i] = 1;  anyaff = true; }
      y[i] -= f[i]/J[i];  f[i] = 0.;
      continue;
    }
    act[i] = 1;  ++nact;
  }
  // The step of an affine row is its solution in exact arithmetic.  In floating point the residual it was computed
  // from carries the rounding of its terms, eps ( |f| + |J y| ) at least, and that is what the row is off by after
  // the step: an unknown that falls by orders of magnitude -- the flux through a valve that shuts at a stage boundary,
  // 3e6 to 4e3 (DAESLV_molcycle, 4 Dec 2026) -- is left above FTOL (1.2e-10 there), for the whole system's iteration
  // to remove, which under its line search cannot when other rows sit at a round-off far above it.  So where that
  // rounding can reach FTOL the row is evaluated again, and the step repeated from where it landed, where the residual
  // is the rounding of the value it has.  A repeated step that does not reduce the residual -- a row at its own
  // round-off -- is taken back.
  std::vector<double> ya( anyaff? m: 0 ), fa( anyaff? m: 0 );
  for( int pass = 0; anyaff && pass < 3 && R.status != BASE_KINSOL::FAILED; ++pass ){
    std::vector<double> ft( m ), Jt( m );
    eval( y, ft, Jt );
    anyaff = false;
    for( size_t i = 0; i < m; ++i ){
      if( !aff[i] ) continue;
      if( pass && !( std::fabs( ft[i] ) < std::fabs( fa[i] ) ) ){ y[i] = ya[i];  aff[i] = 0;  continue; }
      if( pass == 2 || !( std::fabs( ft[i] ) > k.FTOL ) || Jt[i] == 0. || !std::isfinite( Jt[i] ) ){ aff[i] = 0;  continue; }
      ya[i] = y[i];  fa[i] = ft[i];  y[i] -= ft[i]/Jt[i];  J[i] = Jt[i];  anyaff = true; }
  }
  long sweeps = 0;
  if( nact && R.status != BASE_KINSOL::FAILED ){
    // the bracket [a, b] of each iterating scalar, with the residuals at its ends: known where the residual changes
    // sign across finite bounds (two evaluations, at the lower then the upper bounds), or between two iterates
    std::vector<double> a( lo ), b( up ), fa( m, 0. ), fb( m, 0. );  std::vector<char> brk( m, 0 );
    bool anyfin = false;  for( size_t i = 0; i < m; ++i ) anyfin = anyfin || ( act[i] && std::isfinite( lo[i] ) && std::isfinite( up[i] ) );
    if( anyfin ){
      std::vector<double> yt( y ), ft( m ), Jt( m );
      for( size_t i = 0; i < m; ++i ) if( act[i] && std::isfinite( lo[i] ) && std::isfinite( up[i] ) ) yt[i] = lo[i];
      eval( yt, fa, Jt );
      for( size_t i = 0; i < m; ++i ) if( act[i] && std::isfinite( lo[i] ) && std::isfinite( up[i] ) ) yt[i] = up[i];
      eval( yt, fb, Jt );
      for( size_t i = 0; i < m; ++i ){
        if( !( act[i] && std::isfinite( lo[i] ) && std::isfinite( up[i] ) ) ) continue;
        if( std::isfinite( fa[i] ) && std::isfinite( fb[i] ) && fa[i]*fb[i] <= 0. ){
          brk[i] = 1;                                               // the iterate tightens it at once
          if( f[i]*fa[i] > 0. ){ a[i] = y[i];  fa[i] = f[i]; } else { b[i] = y[i];  fb[i] = f[i]; } }
      }
    }
    std::vector<double> yt( y ), ft( m ), Jt( m ), lam( m, 1. ), step( m, 0. );
    std::vector<long> its( m, 0 );
    for( size_t i = 0; i < m; ++i ) if( act[i] ) step[i] = J[i] != 0. && std::isfinite( J[i] )? -f[i]/J[i]: 0.;
    while( nact && sweeps < k.MAXIT && R.status != BASE_KINSOL::FAILED ){
      ++sweeps;
      // the trial points: the Newton step, shortened where the last one did not reduce the residual; the middle of
      // the bracket where the step leaves it, or where there is no step
      for( size_t i = 0; i < m; ++i ){
        if( !act[i] ) continue;
        double t = y[i] + lam[i]*step[i];
        if( brk[i] ){ if( step[i] == 0. || !( t > a[i] && t < b[i] ) || lam[i] < 1. ) t = 0.5*( a[i] + b[i] ); }
        else{
          if( step[i] == 0. ){ fail( i, "its row does not depend on it here, and no sign change is known" );  break; }
          t = std::min( std::max( t, lo[i] ), up[i] );
          if( t == y[i] ){ fail( i, lam[i] < 1e-12? "no step reduces its residual": "it is at a bound, and the step leaves its bounds" );  break; }
        }
        yt[i] = t;
      }
      if( R.status == BASE_KINSOL::FAILED ) break;
      eval( yt, ft, Jt );
      for( size_t i = 0; i < m; ++i ){
        if( !act[i] ) continue;
        ++its[i];
        if( !std::isfinite( ft[i] ) ){                               // outside the row's domain
          // inside a bracket the sign change may then be a pole, not a root: say so; with none, a shorter step
          if( brk[i] ){ std::ostringstream os;  os << "its row is not finite at " << yt[i] << ", between " << a[i] << " and " << b[i]
                                                   << " where its residual changes sign";  fail( i, os.str() );  break; }
          lam[i] *= 0.5;  if( lam[i] < 1e-12 ){ fail( i, "its row is not finite near here" );  break; }
          continue; }
        // a sign change between the iterate and the trial point is a bracket, kept from then on
        if( !brk[i] && f[i]*ft[i] < 0. ){ brk[i] = 1;
          if( y[i] < yt[i] ){ a[i] = y[i];  fa[i] = f[i];  b[i] = yt[i];  fb[i] = ft[i]; } else { a[i] = yt[i];  fa[i] = ft[i];  b[i] = y[i];  fb[i] = f[i]; } }
        else if( brk[i] ){ if( ft[i]*fa[i] > 0. ){ a[i] = yt[i];  fa[i] = ft[i]; } else { b[i] = yt[i];  fb[i] = ft[i]; } }
        // inside a bracket every trial point is taken (the bracket shrinks), and the next one is its middle unless the
        // residual was at least halved; with no bracket a point is taken only if it reduces the residual
        bool const accept = brk[i] || std::fabs( ft[i] ) < std::fabs( f[i] );
        if( accept ){ double const fprev = std::fabs( f[i] );
          y[i] = yt[i];  f[i] = ft[i];  J[i] = Jt[i];  lam[i] = brk[i] && std::fabs( ft[i] ) > 0.5*fprev? 0.5: 1.;
          step[i] = J[i] != 0. && std::isfinite( J[i] )? -f[i]/J[i]: 0.; }
        else lam[i] *= 0.5;
        if( std::fabs( f[i] ) <= k.FTOL ){ act[i] = 0;  --nact;  if( its[i] > k.SLOW_ITERS && !brk[i] ) slow = true;
                                           if( J[i] == 0. || !std::isfinite( J[i] ) ) singular( i );  continue; }
        // a bracket narrowed to the step tolerance: the root is located as well as it can be; whether the residual
        // there is small enough is the whole system's acceptance test
        if( brk[i] && b[i] - a[i] <= k.STEPTOL*( 1. + std::fabs( y[i] ) ) ){ act[i] = 0;  --nact; }
      }
    }
    if( nact && R.status != BASE_KINSOL::FAILED )
      for( size_t i = 0; i < m; ++i ) if( act[i] ){ fail( i, "no convergence in " + std::to_string( k.MAXIT ) + " iterations" );  break; }
  }
  for( size_t i = 0; i < m; ++i ) z[ L.sunk[i] ] = y[i];
  for( size_t i = 0; i < m; ++i ) S.dVar[ slot( L.sunk[i] ) ] = y[i];
  R.iterations = sweeps + ( moved && !sweeps? 1: 0 );
  if( R.status == BASE_KINSOL::FAILED ) return R;
  if( nsing ){ std::ostringstream os;
    os << name( ising ) << " = " << y[ising] << " is at a root of its row where the row's derivative vanishes";  if( nsing > 1 ) os << " (and " << nsing - 1 << " more)";
    os << ": the initial-condition Jacobian is SINGULAR at this configuration -- the free initial data is degenerate here";
    R.status = BASE_KINSOL::RANK_DEFICIENT;  R.message = os.str();  return R; }
  if( moved ){ R.status = slow? BASE_KINSOL::RANK_DEFICIENT: BASE_KINSOL::OK;
    R.message = slow? "converged slowly: a root where the row's derivative vanishes": "converged"; }
  return R;
}

//! Scatter a LEVEL's iterate into the current system's value array (the unknowns of the level only).
inline
void
BASE_DE::_ic_lscatter
( BASE_DE* M, int const n, double const* z )
{
  t_ICSys& S = *M->_icCur;  auto const& L = *M->_icLev;
  size_t const dot0 = M->_ic_dot0();
  for( int i = 0; i < n; ++i ){ size_t const u = L.unk[i];  S.dVar[ u < M->_nx? 1+u: dot0 + ( u - M->_nx ) ] = z[i]; }
}

inline
int
BASE_DE::_ic_lres
( int const n, double const* z, double* f, void* user )
{
  BASE_DE* M = static_cast<BASE_DE*>( user );
  t_ICSys& S = *M->_icCur;  auto& L = *M->_icLev;
  _ic_lscatter( M, n, z );
  S.ev( L.sgF, L.evalF.size(), L.evalF.data(), L.dF.data() );
  for( int i = 0; i < n; ++i ) f[i] = L.dF[i];
  return 0;
}

inline
int
BASE_DE::_ic_ljac
( int const n, double const* z, double* J, void* user )
{
  BASE_DE* M = static_cast<BASE_DE*>( user );
  t_ICSys& S = *M->_icCur;  auto& L = *M->_icLev;
  _ic_lscatter( M, n, z );
  S.ev( L.sgJ, L.evalJ.size(), L.evalJ.data(), L.dJ.data() );
  for( int i = 0; i < n*n; ++i ) J[i] = 0.;
  for( size_t e = 0; e < L.jr.size(); ++e ) J[ L.jr[e] + (size_t)n * L.jc[e] ] = L.dJ[ n + e ];
  return 0;
}

inline
int
BASE_DE::_ic_lspjac
( int const n, double const* z, double* val, void* user )
{
  BASE_DE* M = static_cast<BASE_DE*>( user );
  t_ICSys& S = *M->_icCur;  auto& L = *M->_icLev;
  _ic_lscatter( M, n, z );
  S.ev( L.sgJ, L.evalJ.size(), L.evalJ.data(), L.dJ.data() );
  for( size_t e = 0; e < L.jr.size(); ++e ) val[ L.at[e] ] = L.dJ[ n + e ];
  return 0;
}

inline
int
BASE_DE::_ic_res
( int const n, double const* z, double* f, void* user )
{
  BASE_DE* M = static_cast<BASE_DE*>( user );
  t_ICSys& S = *M->_icCur;
  _ic_scatter( M, n, z );
  S.ev( S.sgRow, S.row.size(), S.eval.data(), S.dEval.data() );
  for( int i = 0; i < n; ++i ) f[i] = S.dEval[i];
  return 0;
}

inline
int
BASE_DE::_ic_jac
( int const n, double const* z, double* J, void* user )
{
  BASE_DE* M = static_cast<BASE_DE*>( user );
  t_ICSys& S = *M->_icCur;
  _ic_scatter( M, n, z );
  S.ev( S.sgEval, S.eval.size(), S.eval.data(), S.dEval.data() );
  size_t const nr = S.row.size();
  for( int i = 0; i < n*n; ++i ) J[i] = 0.;                       // scatter the SFAD entries, column-major
  for( size_t e = 0; e < S.nnz; ++e )
    J[ S.jrow[e] + (size_t)n * S.jcol[e] ] = S.dEval[ nr + e ];
  return 0;
}

inline
int
BASE_DE::_ic_spjac
( int const n, double const* z, double* val, void* user )
{
  BASE_DE* M = static_cast<BASE_DE*>( user );
  t_ICSys& S = *M->_icCur;
  _ic_scatter( M, n, z );
  S.ev( S.sgEval, S.eval.size(), S.eval.data(), S.dEval.data() );
  size_t const nr = S.row.size();
  for( size_t e = 0; e < S.nnz; ++e ) val[ S.at[e] ] = S.dEval[ nr + e ];
  return 0;
}

template <typename VRES> 
inline
void
BASE_DE::_record
( std::ofstream& ofile, VRES const& res, unsigned const iprec )
{
  if( !ofile ) return;

  // Specify format
  ofile << std::right << std::scientific << std::setprecision(iprec);

  // Record computed states at stage times
  auto it = res.begin(), it0 = it;
  for( ; it != res.end(); ++it ){
    if( it != res.begin() && it->t == it0->t )
      ofile << std::endl;
    ofile << std::setw(iprec+9) << it->t;
    for( auto const& xi : it->x )
      ofile << std::setw(iprec+9) << xi;
    ofile << std::endl;
    it0 = it;
  }
}

//! @brief Resolve FFModel's control registry into parameter indices of _mP.  A control that is distributed
//! over the evolution variable contributes one parameter per element (_mInpLevels), in element order, which
//! is the same block FFModel::input_ndof() counts -- the two are cross-checked here rather than assumed.
inline bool
BASE_DE::_resolve_sensitivity_index
()
{
  _ndxSEN.clear();
  _uid = 0;                                       // no stamp until the directions are resolved
  if( controls().empty() ){                       // nothing registered: differentiate w.r.t. everything
    _ndxSEN = _sensitivity_default();
    _nsen = _ndxSEN.size();
    _uid_stamp();
    return true;
  }
  // A control's DOFs are its parameters, parameter_index() -- the one map from a declared input to the extracted
  // parameter vector, which a solver whose working model is not the declared one (DAESLV under the method of lines)
  // answers through its own bijection.
  for( auto const& [u,spec] : controls() ){       // canonical control order: offsets ascending
    std::vector<size_t> const ndx = parameter_index( u );
    if( ndx.empty() ){
      _extractError = "the registered control " + u.name() + " is not a parameter of the extracted model";
      return false;
    }
    if( ndx.size() != spec.ndof ){
      _extractError = "the control " + u.name() + " has " + std::to_string( spec.ndof )
                    + " DOFs in its declared function space but " + std::to_string( ndx.size() )
                    + " parameters in the extracted model";
      return false;
    }
    _ndxSEN.insert( _ndxSEN.end(), ndx.begin(), ndx.end() );
  }
  _nsen = _ndxSEN.size();
  _uid_stamp();
  return true;
}

inline bool
BASE_DE::_lift_nonlinear_outputs
()
{
  if( !_usr._evolution_dom_setUsr ) return true;
  FFVar const t = _usr._evolution_dom_varUsr;
  auto itd = _usr._mDomUsr.find( t );
  if( itd == _usr._mDomUsr.end() ) return true;
  double const tEnd = itd->second.up_dom;
  FFGraph* dag = _usr._dagUsr;
  if( !dag ) return true;
  auto is_t_reduction = [&]( FFOp const* op )->bool{
    if( auto const* pi = mc::type_cast<FFIntegral const>( op ) ) return pi->Indep().expr.size() == 1 && pi->Indep().expr.count( t );
    if( auto const* pe = mc::type_cast<FFEval const>( op ) )     return pe->Coord().size() == 1 && pe->Coord().count( t );
    return false; };
  size_t nlift = 0;
  std::map<FFVar::pt_idVar,FFVar> lifted;                        // reduction node -> its hidden state (or its operand at the end):
                                                                   // one per DISTINCT reduction, shared by every output reading it
  for( auto& fct : _usr._mFctUsr ){
    FFVar const E = fct.var;
    FFOp const* root = E.opdef().first;
    if( !root || is_t_reduction( root ) || fct.kind != FctKind::POINT ) continue;
    FFSubgraph const sg = dag->subgraph( 1, &E );
    std::vector<FFVar> cand;
    for( auto const* op : sg.l_op ) if( op && is_t_reduction( op ) ) for( auto const* vo : op->varout ) if( vo ) cand.push_back( *vo );
    if( cand.empty() ) continue;
    std::vector<FFVar> red;                                     // the OUTERMOST reductions in t
    for( size_t i = 0; i < cand.size(); ++i ){
      bool inner = false;
      for( size_t j = 0; j < cand.size() && !inner; ++j ){
        if( i == j ) continue;
        for( auto const* vo : dag->subgraph( 1, &cand[j] ).l_op )
          for( auto const* v : vo->varout ) if( v && v->id() == cand[i].id() && vo->varout[0]->id() != cand[j].id() ){ inner = true; break; }
      }
      if( !inner ) red.push_back( cand[i] );
    }
    // affine in the reductions?  then the record machinery takes it as before.  The test is made on a COPY of the
    // output in a scratch DAG -- the placeholders of the reductions, the output over them and its derivatives -- so
    // that the user DAG is left as it was unless the output is lifted: made there, the test added its nodes to the
    // user DAG at every setup, that of every copy of the solver included (10 Dec 2026).
    FFGraph scratch;
    std::vector<FFVar> src( red );  src.push_back( E );
    std::vector<FFVar> img( src.size() );
    scratch.insert( dag, src.size(), src.data(), img.data() );
    std::vector<FFVar> ph;
    for( size_t i = 0; i < red.size(); ++i ) ph.push_back( scratch.add_var( "lift_ph" + std::to_string( i ) ) );
    FFVar const h = scratch.substitute( std::vector<FFVar>{ img.back() }, std::vector<FFVar>( img.begin(), img.end()-1 ), ph )[0];
    // affine in the reductions -- every coefficient dh/dD_i FREE OF THEM, parameters and constants allowed, the record
    // machinery's own criterion -- is left to it.  (Constant coefficients only, as first written, lifted p int x and
    // w (x1 x2)(.45) needlessly: an extra state and, for the point value, an extra stop -- ODESLV_evalsum and
    // ODESLV_EVALadjoint moved at round-off on the 7 Nov sweep.)
    std::vector<FFVar> const dh = scratch.FAD( std::vector<FFVar>{ h }, ph );
    std::set<FFVar::pt_idVar> phid;  for( auto const& v : ph ) phid.insert( v.id() );
    bool affine = true;
    for( auto const& d : dh ){
      if( d.cst() ) continue;
      for( auto const* v : scratch.subgraph( 1, &d ).v_indep ) if( v && phid.count( v->id() ) ){ affine = false; break; }
      if( !affine ) break;
    }
    if( affine ) continue;
    // the hidden states, one per reduction
    std::vector<FFVar> sub;
    FFPartial OpP;
    for( auto const& r : red ){
      auto itl = lifted.find( r.id() );
      if( itl != lifted.end() ){ sub.push_back( itl->second ); continue; }
      FFOp const* op = r.opdef().first;
      FFVar const operand = *op->varin[0];
      std::string const nm = "lift_" + std::to_string( lifted.size() );
      if( mc::type_cast<FFIntegral const>( op ) ){                   // int_0^T g dt  ->  q' = g, q(0) = 0
        FFVar q = dag->add_var( nm );
        add_state( q, { t } );  update_ref( q, 0. );
        add_equation( OpP( q, t ) - operand, { t }, { FFDom::ALL - FFDom::LB }, EqnOptions( EqnRole::INTERIOR, 0 ) );
        add_equation( q,                     { t }, { FFDom::LB },              EqnOptions( EqnRole::INITIAL, 0 ) );
        lifted.emplace( r.id(), q );  sub.push_back( q );
      }
      else{                                                           // e(x(tau)): frozen after tau, or in place at the end
        auto const* pe = mc::type_cast<FFEval const>( op );
        double const tau = pe->Coord().at( t );
        if( std::fabs( tau - tEnd ) <= 1e-12 * std::max( 1., std::fabs( tEnd ) ) ){ lifted.emplace( r.id(), operand );  sub.push_back( operand );  continue; }
        FFVar sv = dag->add_var( nm );
        add_state( sv, { t } );  update_ref( sv, 0. );
        add_equation( OpP( sv, t ), { t }, { FFDom::ALL - FFDom::LB }, EqnOptions( EqnRole::INTERIOR, 0 ) );
        add_equation( sv,           { t }, { FFDom::LB },              EqnOptions( EqnRole::INITIAL, 0 ) );
        add_transition( { operand }, { sv }, t, tau );               // s(tau+) = e(x(tau-))
        lifted.emplace( r.id(), sv );  sub.push_back( sv );
      }
    }
    FFVar const hq = dag->substitute( std::vector<FFVar>{ E }, red, sub )[0];
    FFEval OpE;
    fct.var = OpE( hq, t, tEnd );                                   // ONE point evaluation at the end of the horizon
    ++nlift;
  }
  (void)nlift;
  return true;
}

} // end namespace mc

#endif
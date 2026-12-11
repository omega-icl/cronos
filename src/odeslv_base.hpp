// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

#ifndef CRONOS__ODESLV_BASE_HPP
#define CRONOS__ODESLV_BASE_HPP

#undef  CRONOS__ODESLV_BASE_DEBUG

#include <chrono>
#include <limits>
#include <utility>
#include <unordered_map>
#include <cstdint>
#include <new>
#include <sstream>
#include <stdexcept>
#include <cassert>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <fstream>
#include <algorithm>
#include <vector>
#include <list>

#include "ffmodel.hpp"
#include "base_de.hpp"

namespace mc
{

//! @brief Allocate an array of n FFVar (2026-10-03).  The bound makes the size computation of new[] provably free of
//! overflow: GCC (with LTO, -Walloc-size-larger-than) otherwise warns on its compiler-generated overflow branch,
//! which calls operator new[] with SIZE_MAX.  An impossible size throws std::bad_array_new_length, as new[] would.
inline FFVar*
odeslv_new_vars
( size_t const n )
{
  if( n > static_cast<size_t>( PTRDIFF_MAX ) / sizeof( FFVar ) - 1 ) throw std::bad_array_new_length();
  return new FFVar[n];
}
//! @brief C++ base class for computing solutions of parametric ODEs using continuous-time real-valued integration.
////////////////////////////////////////////////////////////////////////
//! mc::ODESLV_BASE is a C++ base class for computing solutions of
//! parametric ordinary differential equation (ODEs) using
//! continuous-time real-valued integration.
////////////////////////////////////////////////////////////////////////
class ODESLV_BASE
: public virtual BASE_DE
, public virtual FFModel
{
 protected:
  //! @brief ODE policy for one evolution row read as L * dx/dt + R: REFUSE a vanishing coefficient
  //! (that row is algebraic and the model belongs to IDAS), and DIVIDE so the integrator gets an
  //! explicit right-hand side.  Byte-for-byte what _extract_from_model did inline before the hook.
  bool _read_evolution_row
    ( FFVar const& L, FFVar const& R, size_t i, std::vector<FFVar>& lhs, std::vector<FFVar>& de )
    override
    { if( L.cst() && L.num().val() == 0. ) return false;
      lhs[i] = L;
      de[i]  = ( L.cst() && L.num().val() == 1. )? _in_model_dag( -R ): _in_model_dag( -R / L );
      return true; }

 public:
  /** @defgroup ODESLV Continuous-time real-valued integration of parametric ODEs
   *  @{
   */
  //! @brief Default constructor
  ODESLV_BASE();

  //! @brief Virtual destructor
  virtual ~ODESLV_BASE();

  //! @brief Integration results at a given time instant
  /** @} */

  //! @brief Set the RHS Jacobian sparsity size (was BASE_DE::set_sparse)
  bool set_sparse
    ();

  //! @brief Display intermediate results (was BASE_DE::_print_interm)
  template<typename U>
  static void _print_interm
    ( size_t const nx, U const* x, std::string const& var, std::ostream& os=std::cout );

  //! @brief Display intermediate results
  template<typename U>
  static void _print_interm
    ( double const& t, size_t const nx, U const* x, std::string const& var, std::ostream& os=std::cout );

  //! @brief Display intermediate results
  template<typename U, typename V>
  static void _print_interm
    ( double const& t, size_t const nx, U const* x, V const& r, std::string const& var,
      std::ostream& os=std::cout );

  //! @brief ODESLV implements EXPLICIT transitions (add_transition): x_i(tau^+) = g(x(tau^-), p)
  bool _transitions_supported() const override { return true; }


  //! @brief Number of parameters (was BASE_DE::np)


  //! @brief ODESLV substitutes fixed-input values at extraction (setup), not per call.
  bool _fixed_inputs_applied_per_call
    () const override
    { return false; }

  //! @brief Revision of the ODESLV headers (odeslv_base.hpp, odeslvs_base.hpp, odeslv_cvodes.hpp, odeslvs_cvodes.hpp,
  //! which change together): bump it with any change to one of them.  Since 2026-10-07, so that a sweep log can show
  //! which ODESLV headers it ran (ODESLV_revision prints it).
  static constexpr char const* HEADER_ID
    = "odeslv  rev1  2026-10-07";

  //! @brief The revision of the ODESLV headers (HEADER_ID), e.g. for a bug report
  static char const* revision() { return HEADER_ID; }

protected:
  // ---- what the old base class provided, now this class's own --------------------------------------------


  double _t = 0.;        //!< current time
  size_t _istg = 0;      //!< current stage
  size_t _nnzjac = 0;    //!< nonzeros in the Jacobian





  //! @brief local copy of DAG
  FFGraph* _dag;

  //! @brief local copy of initial value functions
  //! @brief Sensitivities of the consistent initial state, d x_i(0) / d p_j, from the SHARED system --
  //! filled only where the initial condition was SOLVED rather than divided.  Empty on the explicit
  //! fast path, where the divided form IS the initial condition and differentiating it is exact.
  std::vector<std::vector<double>> _dICSens, _dICSensDot;

  std::vector<std::vector<FFVar>> _vIC;

  //! @brief local copy of right-hand-side functions
  std::vector<std::vector<FFVar>> _vRHS;

  //! @brief local copy of quadrature functions
  std::vector<std::vector<FFVar>> _vQUAD;

  //! @brief local copy of output functions
  std::vector<std::vector<FFVar>> _vFCT;

  //! @brief local copy of constants
  FFVar* _pC;

  //! @brief local copy of parameters
  FFVar* _pP;

  //! @brief local copy of time/independent variable
  FFVar* _pT;

  //! @brief local copy of state variables
  FFVar* _pX;

  //! @brief local copy of quadrature variables
  FFVar* _pQ;

  //! @brief Sugraph of ODE RHS function
  FFSubgraph _opRHS;

  //! @brief Subgraph of ODE RHS Jacobian
  FFSubgraph _opJAC;

  //! @brief Subgraph of quadrature RHS function
  FFSubgraph _opQUAD;

  //! @brief const pointer to RHS function in current stage of ODE system
  FFVar const* _pRHS;

  //! @brief const pointer to quadrature integrand in current stage of ODE system
  FFVar const* _pQUAD;

  //! @brief const pointer to IC function in current stage of ODE system
  FFVar const* _pIC;

  //! @brief sparse representation of RHS Jacobian in current stage of ODE system
  std::tuple< unsigned, unsigned*, unsigned*, FFVar* > _pJAC;

  //! @brief sparse representation of RHS Jacobian in current stage of ODE system: i-th entry is the index in data where the first non-zero matrix entry of the i-th column is stored (length NEQ + 1), last entry is number of non-zeros
  std::vector< size_t > _pJACCOLNDX;

  //! @brief What a stage evaluates is DERIVED ONCE and kept until the next setup (11 Dec 2026).  The sparse Jacobian of
  //! the right-hand side (SFAD) and the subgraphs of a (right-hand side, quadrature) pair were made again at every
  //! stage of the backward loop of every adjoint solve, and at the first stage of every other solve -- as were the
  //! gradients of the adjoint's Hamiltonian (t_AsaPlan) and, per direction, the forward sensitivity equations (t_FsaPlan).
  //! None of them depends on the values of the parameters or of the constants, which the DAG reads at evaluation.
  //! The set in use lives in the members above -- _pJAC, _pJACCOLNDX, _opRHS, _opJAC, _opQUAD -- so that what
  //! evaluates it is unchanged; the others are PARKED here by key, and swapped with it when their stage comes.
  struct t_StaPlan
  {
    std::tuple< unsigned, unsigned*, unsigned*, FFVar* > jac{ 0, nullptr, nullptr, nullptr };
    std::vector< size_t > colndx;
    FFSubgraph opRHS, opJAC, opQUAD;
    t_StaPlan() = default;
    t_StaPlan( t_StaPlan const& ) = delete;               // owns the arrays of its Jacobian
    t_StaPlan& operator=( t_StaPlan const& ) = delete;
    ~t_StaPlan(){ delete[] std::get<1>(jac);  delete[] std::get<2>(jac);  delete[] std::get<3>(jac); }
  };
  std::map< std::pair<unsigned,unsigned>, t_StaPlan > _staParked;
  std::pair<unsigned,unsigned> _staKey{ 0, 0 };            //!< (right-hand side, quadrature) of the set in use
  bool _staLoaded = false;
  void _sta_swap
    ( t_StaPlan& P )
    { std::swap( _pJAC, P.jac );  std::swap( _pJACCOLNDX, P.colndx );
      std::swap( _opRHS, P.opRHS );  std::swap( _opJAC, P.opJAC );  std::swap( _opQUAD, P.opQUAD ); }
  //! @brief Forget every plan: the setup makes another DAG
  void _plans_clear
    ();

  //! @brief One block of a sparse Jacobian among the entries of an evaluation vector: entries off .. off+n-1, entry e
  //! at (r[e], c[e]); the entries of column j are byc[ p[j] .. p[j+1]-1 ], those of row i are byr[ q[i] .. q[i+1]-1 ]
  struct t_JacBlk
  {
    unsigned n = 0, off = 0;
    std::vector<unsigned> r, c, byc, p, byr, q;
  };
  //! @brief Append the sparse Jacobian of @p nDep dependents to the evaluation vector @p ev: one block per group of
  //! variables in @p vars, from ONE differentiation in all of them -- forward (SFAD) with @p fwd, otherwise in the
  //! direction with the fewer sweeps (SBAD where the dependents are fewer than the variables: a function, a gradient)
  void _jac_blocks
    ( std::vector<FFVar>& ev, std::vector<t_JacBlk*> const& blk, unsigned const nDep, FFVar const* pDep,
      std::vector< std::pair<unsigned,FFVar const*> > const& vars, bool const fwd );
  void _jac_block
    ( std::vector<FFVar>& ev, t_JacBlk& B, unsigned const nDep, FFVar const* pDep, unsigned const nVar, FFVar const* pVar )
    { _jac_blocks( ev, { &B }, nDep, pDep, { { nVar, pVar } }, true ); }

  //! @brief number of variables for DAG evaluation
  unsigned _nVAR;

  //! @brief number of variables for DAG evaluation (without quadratures)
  unsigned _nVAR0;

  //! @brief array of variables for DAG evaluation
  FFVar* _pVAR;

  //! @brief array of variable values for DAG evaluation
  double* _DVAR;

  //! @brief pointer to time value **DO NOT FREE**
  double* _Dt;

  //! @brief pointer to state values **DO NOT FREE**
  double* _Dx;

  //! @brief pointer to parameter values **DO NOT FREE**
  double* _Dp;

  //! @brief pointer to quadrature values **DO NOT FREE**
  double* _Dq;

  //! @brief vector to hold function values
  std::vector<double> _Df;

  //! @brief vector to hold Jacobian evaluation results
  std::vector<double> _DJAC;

  //! @brief storage vector for DAG evaluation
  std::vector<double> _DWRK;

  //! @brief Where FFGraph::eval finds the value of each variable of an evaluation array: id -> position, built at the
  //! first evaluation after the array is made (_INI_D_STA, _INI_D_SEN) and kept for those that the integrator repeats
  //! -- right-hand side, Jacobian, quadratures.  The plain eval builds that map at EVERY call, one insertion per
  //! variable: with a network of 448 parameters as the right-hand side, half of an adjoint solve (10 Dec 2026).
  typedef std::unordered_map<FFVar::pt_idVar, std::pair<size_t,size_t>, hash_FFVarId> t_VarNdx;
  struct t_EvalVars
  {
    t_VarNdx                    ndx;
    std::vector<size_t>         n;
    std::vector<FFVar const*>   p;
    std::vector<double const*>  d;
    void set( size_t const nVar, FFVar const* pVar, double const* dVar ){ ndx.clear(); n = { nVar }; p = { pVar }; d = { dVar }; }
  };
  //! @brief The state evaluation array (_pVAR over _nVAR0) and the sensitivity one (_pVARS over _nVAR0S, and over
  //! _nVARS: with the quadratures)
  t_EvalVars _evVAR, _evVARQ, _evVARS, _evVARSQ;
  //! @brief Evaluate @p nDep dependents of subgraph @p sg over the variables @p V -- added to @p vDep with @p add
  void _eval
    ( FFSubgraph& sg, std::vector<double>& wk, t_EvalVars& V, unsigned const nDep, FFVar const* pDep, double* vDep,
      bool const add=false )
    { static double const one = 1.;
      _dag->eval( sg, V.ndx, wk, nDep, pDep, vDep, V.n, V.p, V.d, add? &one: nullptr ); }
  //! @brief The subgraphs of what a stage END evaluates on the states -- the function sets (_vFCT) and the maps of the
  //! states (_vIC: the initial conditions, then the transitions) -- built at their first evaluation and kept until
  //! the next setup, as those of the right-hand side are.  They were evaluated by the plain FFGraph::eval: a subgraph
  //! and an index of every variable at each stage end of each solve.
  std::vector<FFSubgraph> _opFCT, _opIC;
  unsigned _iIC = 0;                                        //!< the map that _pIC points to

  //! @brief Function setting up local DAG
  bool _SETUP
    ();

  //! @brief Function setting up DAG of IVP
  bool _SETUP
    ( ODESLV_BASE const& IVP );

  //! @brief Function converting integrator array to internal format
  template <typename REALTYPE>
  static void _vec2D
    ( REALTYPE const* vec, unsigned const n, double* d );

  //! @brief Function converting integrator array to internal format
  template <typename REALTYPE>
  static void _D2vec
    ( double const* d, unsigned const n, REALTYPE* vec );

  //! @brief Function to initialize state integration
  bool _INI_D_STA
    ( double const* p, double const* c );

  //! @brief Function to finalize state integration
  bool _END_D_STA
    ();

  //! @brief Function to retreive state bounds
  template <typename REALTYPE>
  void _GET_D_STA
    ( REALTYPE const* x, REALTYPE const* q );

  //! @brief Function to set state/quadrature at initial time
  bool _IC_D_SET
    ();

  //! @brief Function to initialize quaratures
  template <typename REALTYPE>
  bool _IC_D_QUAD
    ( REALTYPE* vec );

  //! @brief Function to initialize states
  template <typename REALTYPE>
  bool _IC_D_STA
    ( double const& t, REALTYPE* vec );

  //! @brief Function to reset state at intermediate time
  bool _CC_D_SET
    ( unsigned const iIC );

  //! @brief Function to reinitialize state at intermediate time
  template <typename REALTYPE>
  bool _CC_D_STA
    ( double const& t, REALTYPE* vec );

  //! @brief Function to set RHS and QUAD pointers
  bool _RHS_D_SET
    ( unsigned const iRHS, unsigned const iQUAD );

  //! @brief Function to set RHS and QUAD pointers
  bool _RHS_D_SET
    ();

  //! @brief Function to calculate the ODE RHS
  template <typename REALTYPE>
  bool _RHS_D_STA
    ( double const& t, REALTYPE const* x, REALTYPE* xdot );

  //! @brief Function to calculate the ODE quadrature
  template <typename REALTYPE>
  bool _RHS_D_QUAD
    ( double const& t, REALTYPE const* x, REALTYPE* qdot );

  //! @brief Function to calculate the ODE Jacobian
  template <typename REALTYPE, typename INDEXTYPE>
  bool _JAC_D_STA
    ( double const& t, REALTYPE const* x, REALTYPE* jac, INDEXTYPE* ptrs, INDEXTYPE* vals );

  //! @brief Function to calculate the ODE Jacobian
  template <typename REALTYPE>
  bool _JAC_D_STA
    ( double const& t, REALTYPE const* x, REALTYPE** jac );

  //! @brief Function to calculate the functions at intermediate/end point
  bool _FCT_D_STA
    ( unsigned const iFCT, double const& t );


  //! @brief Block default compiler methods
  ODESLV_BASE( ODESLV_BASE const& ) = delete;
  ODESLV_BASE& operator=( ODESLV_BASE const& ) = delete;

  // ------------------------------------------------------------------------------------------
  // SENSITIVITY ANALYSIS.  Was class ODESLV_BASE until 2026-10-21.  It existed only to extend
  // this one; 33 of 34 drivers named the derived class, and the split cost a second set of
  // evaluation arrays that SHADOWED these -- renamed _pVARS, _DVARS, ... before this merge.
  // ------------------------------------------------------------------------------------------
public:
  /** @ingroup ODESLV
   *  @{
   */
  //! @brief Default constructor

  //! @brief Virtual destructor
  /** @} */

protected:

  //! @brief The sensitivity direction _IC_SET_FSA last prepared, for _IC_D_SEN to index ic_sens() by.
  unsigned _isenIC = 0;


  //using ODESLV_BASE::_pIC;

  //! @brief size of sensitivity variables
  unsigned _ny;

  //! @brief local copy of sensitivity variables
  FFVar* _pY;
  
  //! @brief size of sensitivity quadrature variables
  unsigned _nyq;

  //! @brief local copy of sensitivity quadrature variables
  FFVar* _pYQ;

  //! @brief array of subgraphs of sensitivity/adjoint RHS functions
  std::vector<FFSubgraph> _opSARHS;

  //! @brief subgraph of sensitivity/adjoint RHS Jacobian 
  FFSubgraph _opSAJAC;
  //! @brief The ADJOINT Jacobian pattern, OWNED here (2026-09-28): entry e is (row, column, node) of the adjoint
  //! matrix -- the forward entry transposed, its node negated when neg -- in CSR order, with its row pointers.  The
  //! FORWARD _pJAC / _pJACCOLNDX are never modified (they used to be swapped in place: see _RHS_SET_ASA).
  std::vector<unsigned> _JACB_row, _JACB_col;
  std::vector<FFVar>    _JACB_node;
  std::vector<size_t>   _JACB_rowptr;
  //! @brief Scratch for the dense ADJOINT Jacobian values -- its own buffer, NOT ODESLV_BASE::_DJAC, which the
  //! forward Jacobian (_JAC_D_STA, inherited) writes: the two used to share it (2026-09-28 audit)
  std::vector<double>   _DJACB;

  //! @brief array of subgraphs of sensitivity/adjoint quadrature functions
  std::vector<FFSubgraph> _opSAQUAD;

  //! @brief const pointer to RHS function in current stage of ODE system
  FFVar const* _pRHSS;

  //! @brief const pointer to quadrature integrand in current stage of ODE system
  FFVar const* _pQUADS;

  //! @brief vector of const pointers to sensitivity/adjoint RHS function in current stage of ODE system
  std::vector<FFVar const*> _vSARHS;

  //! @brief vector of const pointers to sensitivity/adjoint quadrature integrand in current stage of ODE system
  std::vector<FFVar const*> _vSAQUAD;

  //! @brief The ADJOINT set of a stage, kept as the state one is (t_StaPlan): the gradients of the Hamiltonian of each
  //! backward problem in the states and in the parameters (_vSARHS, _vSAQUAD: arrays owned here), their subgraphs
  //! and the adjoint Jacobian.  The set in use lives in the members above; the others are parked by key -- right-hand
  //! side, quadrature, the function set that weighs the quadratures (0: none), sign.
  struct t_AsaPlan
  {
    std::vector<FFVar const*> rhs, quad;
    std::vector<FFSubgraph>   opRHS, opQUAD;
    FFSubgraph                opJAC;
    std::vector<unsigned>     jrow, jcol;
    std::vector<FFVar>        jnode;
    std::vector<size_t>       jrowptr;
    t_AsaPlan() = default;
    t_AsaPlan( t_AsaPlan const& ) = delete;               // owns the arrays of rhs and quad
    t_AsaPlan& operator=( t_AsaPlan const& ) = delete;
    ~t_AsaPlan(){ for( auto a : rhs ) delete[] a;  for( auto a : quad ) delete[] a; }
  };
  //! What is differentiated in the selected parameters is of ONE set of directions: the registry of the controls
  //! may change between two solves without a setup (register_control, clear_controls), and the stamp of the directions
  //! resolved (_uid: one per set since the last setup) is in the key of every such set.
  typedef std::tuple<unsigned,unsigned,unsigned,bool,size_t> t_AsaKey;
  std::map< t_AsaKey, t_AsaPlan > _asaParked;
  t_AsaKey _asaKey{ 0, 0, 0, true, 0 };
  bool _asaLoaded = false;
  void _asa_swap
    ( t_AsaPlan& P )
    { std::swap( _vSARHS, P.rhs );  std::swap( _vSAQUAD, P.quad );  std::swap( _opSARHS, P.opRHS );
      std::swap( _opSAQUAD, P.opQUAD );  std::swap( _opSAJAC, P.opJAC );  std::swap( _JACB_row, P.jrow );
      std::swap( _JACB_col, P.jcol );  std::swap( _JACB_node, P.jnode );  std::swap( _JACB_rowptr, P.jrowptr ); }

  //! @brief A set of Jacobian blocks as ONE evaluation vector, with its subgraph and its values at the point where
  //! it was evaluated last: the solve (_senStamp), the time, and what of the states and quadratures it was asked at.
  //! Every derivative that a sensitivity solve reads at a point is such a set -- derived once, kept until the next
  //! setup, evaluated once per point (_jac_eval) and contracted NUMERICALLY with each direction or each adjoint.
  struct t_JacPlan
  {
    std::vector<FFVar>  ev;
    FFSubgraph          op;
    std::vector<double> val;
    size_t              stamp = 0;
    double              t = 0.;
    std::vector<double> at;
  };
  size_t _senStamp = 0;                                    //!< the sensitivity solve under way (_INI_D_SEN)
  //! @brief The values of @p P at the point loaded in the sensitivity array -- t, the states with @p atx, the
  //! quadratures with @p atq -- evaluated over @p V unless @p P holds them already
  void _jac_eval
    ( t_JacPlan& P, t_EvalVars& V, bool const atx, bool const atq );

  //! @brief The FORWARD SENSITIVITY set of a stage: the Jacobians of the right-hand side and of the quadrature
  //! integrands in the states and in the selected parameters,
  //!     ev = [ dRHS/dx | dRHS/dp | dQUAD/dx | dQUAD/dp ]
  //! evaluated once per (t, x) and contracted with each direction: s_j' = f_x s_j + f_p e_j, as DAESLV does.  The
  //! equations of each direction used to be a directional derivative of their own (DFAD), derived at every solve and
  //! evaluated one direction at a time, each evaluation going through the derivatives of the right-hand side again:
  //! 402 parameters, 22.7 s for the 0.23 s of DAESLV (11 Dec 2026).
  struct t_FsaPlan : t_JacPlan { t_JacBlk Fx, Fp, Qx, Qp; };
  std::map< std::tuple<unsigned,unsigned,size_t>, t_FsaPlan > _fsaPlans;   //!< per (right-hand side, quadrature, directions)
  t_FsaPlan* _fsa = nullptr;                               //!< the set of the stage

  //! @brief What a STAGE END differentiates, forward or adjoint: the function set @p iFCT in the states, the selected
  //! parameters and the quadratures (t_FctPlan), and the map of the states @p iIC -- the initial conditions (0), a
  //! transition -- in the states and the selected parameters (t_MapPlan).
  //!     forward   d F = F_x s + F_p e_j + F_q s_q            s(t+) = M_x s(t-) + M_p e_j            s(t0) = M_p e_j
  //!     adjoint   l(T) = F_x^T e_f     l(t-) = M_x^T l(t+) + F_x^T e_f     dG/dp += F_p^T e_f + M_p^T l(t+)
  //!               at t0:  dG/dp += F_p^T e_f + M_p^T ( l(t0) + F_x^T e_f )
  //! The forward ones were a directional derivative per direction (DFAD) and the adjoint ones a gradient per function
  //! (BAD) of F_f + l.M, each derived at every stage end of every solve and evaluated by the plain FFGraph::eval:
  //! with 402 parameters and 60 stage times, 32 M heap blocks a forward solve through transitions, 200 k an adjoint
  //! one.  The adjoint's terminal term also read its parameter derivatives at the positions of the FIRST nsen
  //! parameters: with a registered control that is not the leading parameter, the gradient of a terminal function
  //! explicit in it missed that term (F = b^2 x(T), control b: 0 for 1.81 -- ODESLV_STAGEends, 11 Dec 2026).
  struct t_FctPlan : t_JacPlan { t_JacBlk Fx, Fp, Fq; };
  struct t_MapPlan : t_JacPlan { t_JacBlk Mx, Mp; };
  std::map< std::pair<unsigned,size_t>, t_FctPlan > _fctPlans;             //!< per (function set, directions)
  std::map< std::pair<unsigned,size_t>, t_MapPlan > _mapPlans;             //!< per (map, directions)
  t_FctPlan* _fct = nullptr;                               //!< those of the stage end at hand: nullptr where there is
  t_MapPlan* _map = nullptr;                               //!< no function, or no map (the states are continuous)
  unsigned   _ifctASA = 0;                                 //!< the function of the adjoint at hand
  //! @brief The set of function set @p iFCT for the directions of the solve -- nullptr where the set is empty
  t_FctPlan* _fct_plan
    ( unsigned const iFCT );
  //! @brief The set of map @p iIC for the directions of the solve
  t_MapPlan* _map_plan
    ( unsigned const iIC );

  //! @brief The adjoint's initial-condition chain is taken from ic_sens on the start system: wherever the forward pass
  //! SOLVED that system, which binds time-varying inputs through placeholders and coupled rows through their solution
  //! -- neither of which the derivative of the divided IC expressions sees (A1, 10 Nov 2026: x(0) = u(t0) had a zero
  //! adjoint gradient in u; coupled rows, 11 Dec 2026).  Set by _IC_SET_ASA, read by _IC_D_QUAD_ASA.
  bool _icPhASA = false;
  //! @brief Whether the initial state comes from the shared consistent-initialisation solve (BASE_DE::solve_ic), which
  //! binds the start system, and not from the divided form of explicit initial conditions (INITIAL.BYPASS_EXPLICIT):
  //! the rule of _IC_D_STA, and what the adjoint's initial chain must follow (_IC_SET_ASA).
  bool _ic_start_solved
    ()
    const
    { return !( _ic_bypass_explicit() && explicit_initial_conditions() ) && !ic_rows().empty(); }

  //! @brief number of variables for DAG evaluation
  unsigned _nVARS;

  //! @brief number of variables for DAG evaluation (without quadratures)
  unsigned _nVAR0S;

  //! @brief pointer to variables for DAG evaluation
  FFVar* _pVARS;

  //! @brief pointer of variable values for DAG evaluation
  double* _DVARS;

  //! @brief pointer to time **DO NOT FREE**
  double* _DtS;

  //! @brief pointer to sensitivity/adjoint values **DO NOT FREE**
  double* _Dy;

  //! @brief pointer to state values **DO NOT FREE**
  double* _DxS;

  //! @brief pointer to parameter values **DO NOT FREE**
  double* _DpS;

  //! @brief pointer to quadrature values **DO NOT FREE**
  double* _DqS;

  //! @brief pointer to sensitivity/adjoint quadrature values **DO NOT FREE**
  double* _Dyq;

  //! @brief vector to hold function derivatives
  std::vector<double> _Dfp;

  //! @brief storage vector for sensitivity/adjoint DAG evaluation
  std::vector<double> _DWRKS;

  //! @brief Function setting up local DAG
  bool _SETUP_SEN
    ();

  //! @brief Function setting up DAG of IVP
  bool _SETUP_SEN
    ( ODESLV_BASE const& IVP );

  //! @brief Function to initialize sensitivity for parameter <a>isen</a>
  bool _IC_SET_FSA
    ( unsigned const isen );

  //! @brief Function to add initial state contribution to adjoint quadrature values
  bool _IC_SET_ASA
    ( unsigned const ifct ); // ();

  //! @brief Function to reinitialize sensitivity at stage times for parameter <a>isen</a>
  bool _CC_SET_FSA
    ( unsigned const pos_ic );

  //! @brief Function to reinitialize adjoint at stage times for function <a>ifct</a>
  bool _CC_SET_ASA
    ( unsigned const pos_ic, unsigned const pos_fct, unsigned const ifct );

  //! @brief Function to initial adjoint at terminal time for function <a>ifct</a>
  bool _TC_SET_ASA
    ( unsigned const pos_fct, unsigned const ifct );

  //! @brief Function to set sensitivity RHS pointer
  bool _RHS_SET_FSA
    ( unsigned const iRHS, unsigned const iQUAD );

  //! @brief Function to set adjoint RHS pointer
  bool _RHS_SET_ASA
    ( unsigned const iRHS, unsigned const iQUAD,
      unsigned const pos_fct, bool const neg=true );

  //! @brief Function to initialize sensitivity/adjoint values
  bool _INI_D_SEN
    ( double const* p, unsigned const nf, unsigned const nyq );

  //! @brief Function to retreive sensitivity/adjoint values
  template <typename REALTYPE>
  void _GET_D_SEN
    ( REALTYPE const* y, unsigned const nyq, REALTYPE const* yq );

  //! @brief Function to retreive state and sensitivity/adjoint values
  template <typename REALTYPE>
  void _GET_D_SEN
    ( REALTYPE const* x, REALTYPE const* y, REALTYPE const* q,
      unsigned const nyq, REALTYPE const* yq );

  //! @brief Function to initialize sensitivity/adjoint values at terminal time
  template <typename REALTYPE>
  bool _TC_D_SEN
    ( double const& t, REALTYPE const* x, REALTYPE* y );

  //! @brief Function to initialize adjoint quadrature values at terminal time
  template <typename REALTYPE>
  bool _TC_D_QUAD_ASA
   ( REALTYPE* yq ); 

//  //! @brief Function to add initial state contribution to sensitivity values
  template <typename REALTYPE>
  bool _IC_D_SEN
    ( double const& t, REALTYPE* y );

  //! @brief Function to add initial state contributionvto adjoint values
  template <typename REALTYPE>
  bool _IC_D_SEN
    ( double const& t, REALTYPE const* x, REALTYPE const* y );

  //! @brief Function to add initial state contribution to adjoint quadrature values
  template <typename REALTYPE>
  bool _IC_D_QUAD_ASA
    ( REALTYPE* yq );

  //! @brief Function to transition the sensitivity values of direction <a>is</a> at a stage time
  template <typename REALTYPE>
  bool _CC_D_FSA
    ( double const& t, REALTYPE const* x, REALTYPE* y, unsigned const is );

  //! @brief Function to transition adjoint values at stage times
  template <typename REALTYPE>
  bool _CC_D_ASA
    ( double const& t, REALTYPE const* x, REALTYPE* y );

  //! @brief Function to transition adjoint quadrature values at stage times
  template <typename REALTYPE>
  bool _CC_D_QUAD_ASA
    ( REALTYPE* yq );

  //! @brief Evaluate the Jacobians of the forward sensitivity set at (t, x), unless they are those of the memo
  template <typename REALTYPE>
  void _FSA_D_JAC
    ( double const& t, REALTYPE const* x );

  //! @brief Function to calculate the RHS of the forward sensitivity ODEs of direction <a>is</a>
  template <typename REALTYPE>
  bool _RHS_D_FSA
    ( double const& t, REALTYPE const* x, REALTYPE const* y, REALTYPE* ydot, unsigned const is );

  //! @brief Function to calculate the RHS of the forward sensitivity quadratures of direction <a>is</a>
  template <typename REALTYPE>
  bool _QUAD_D_FSA
    ( double const& t, REALTYPE const* x, REALTYPE const* y, REALTYPE* qdot, unsigned const is );

  //! @brief Function to calculate the RHS of sensitivity/adjoint ODEs
  template <typename REALTYPE>
  bool _RHS_D_SEN
  ( double const& t, REALTYPE const* x, REALTYPE const* y, REALTYPE* ydot,
    unsigned const ifct );

  //! @brief Function to calculate the Jacobian RHS of sensitivity/adjoint ODEs
  template <typename REALTYPE>
  bool _JAC_D_SEN
    ( double const& t, REALTYPE const* x, REALTYPE const* y, REALTYPE** jac );

  //! @brief Function to calculate the Jacobian RHS of sensitivity/adjoint ODEs
  template <typename REALTYPE, typename INDEXTYPE>
  bool _JAC_D_SEN
    ( double const& t, REALTYPE const* x, REALTYPE const* y, REALTYPE* jac,
      INDEXTYPE* ptrs, INDEXTYPE* vals );

  //! @brief Function to calculate the RHS of sensitivity/adjoint quadrature ODEs
  template <typename REALTYPE>
  bool _RHS_D_QUAD
    ( unsigned const nyq, REALTYPE* qdot, unsigned const ifct );

  //! @brief Function to calculate the function sensitivities at intermediate/end point
  bool _FCT_D_SEN
    ( unsigned const pos_fct, unsigned const isen, double const& t );

  //! @brief Block default compiler methods

};

inline 
ODESLV_BASE::ODESLV_BASE
()
: _dag(nullptr),
  _pC(nullptr), _pP(nullptr), _pT(nullptr), _pX(nullptr), _pQ(nullptr),
  _pJAC(0,nullptr,nullptr,nullptr),
  _nVAR(0), _nVAR0(0), _pVAR(nullptr),
  _DVAR(nullptr), _Dt(nullptr), _Dx(nullptr), _Dp(nullptr), _Dq(nullptr),
  _ny(0), _pY(nullptr), _nyq(0), _pYQ(nullptr),
  _pRHSS(nullptr), _pQUADS(nullptr),
  _nVARS(0), _nVAR0S(0), _pVARS(nullptr)
{
  _DVARS = _DtS = _DpS = _Dy = _DxS = _DqS = _Dyq = nullptr;
}

inline
ODESLV_BASE::~ODESLV_BASE
()
{
  /* DO NOT FREE _pRHS, _pQUAD, _pIC */
  _plans_clear();                 // the set in use and the parked ones, before the DAG they refer to
  delete[] _pVAR;
  delete[] _DVAR;
  delete[] _pX;
  delete[] _pQ;
  delete[] _pP;
  delete[] _pC;
  delete   _pT;
  delete   _dag;

  // merged from ~ODESLV_BASE, 2026-10-21
  delete[] _pVARS;
  delete[] _DVARS;
  /* DO NOT FREE _pRHSS, _pQUADS */
  delete[] _pY;
  delete[] _pYQ;
}

inline
void
ODESLV_BASE::_plans_clear
()
{
  _staParked.clear();  _staLoaded = false;
  delete[] std::get<1>(_pJAC);  delete[] std::get<2>(_pJAC);  delete[] std::get<3>(_pJAC);
  _pJAC = std::make_tuple( 0u, (unsigned*)nullptr, (unsigned*)nullptr, (FFVar*)nullptr );
  _pJACCOLNDX.clear();  _opRHS.clear();  _opJAC.clear();  _opQUAD.clear();

  _asaParked.clear();  _asaLoaded = false;
  for( auto a : _vSARHS )  delete[] a;
  for( auto a : _vSAQUAD ) delete[] a;
  _vSARHS.clear();  _vSAQUAD.clear();  _opSARHS.clear();  _opSAQUAD.clear();  _opSAJAC.clear();
  _JACB_row.clear();  _JACB_col.clear();  _JACB_node.clear();  _JACB_rowptr.clear();

  _fsaPlans.clear();  _fctPlans.clear();  _mapPlans.clear();
  _fsa = nullptr;  _fct = nullptr;  _map = nullptr;
  _opFCT.clear();  _opIC.clear();
}

inline
void
ODESLV_BASE::_jac_blocks
( std::vector<FFVar>& ev, std::vector<t_JacBlk*> const& blk, unsigned const nDep, FFVar const* pDep,
  std::vector< std::pair<unsigned,FFVar const*> > const& vars, bool const fwd )
{
  // the groups of variables side by side: block g holds the columns first[g] .. first[g+1]-1
  std::vector<FFVar> W;  std::vector<unsigned> first( 1, 0 );
  for( auto const& [n,v] : vars ){ if( n ) W.insert( W.end(), v, v+n );  first.push_back( W.size() ); }
  for( size_t g=0; g<blk.size(); ++g ){ *blk[g] = t_JacBlk();  blk[g]->p.assign( vars[g].first+1, 0 );  blk[g]->q.assign( nDep+1, 0 ); }
  if( !nDep || W.empty() ){ for( auto B : blk ) B->off = ev.size();  return; }
  auto J = ( fwd || nDep >= W.size() )? _dag->SFAD( nDep, pDep, W.size(), W.data() ): _dag->SBAD( nDep, pDep, W.size(), W.data() );
  unsigned const nnz = std::get<0>(J);
  for( size_t g=0; g<blk.size(); ++g ){
    t_JacBlk& B = *blk[g];
    B.off = ev.size();
    for( unsigned e=0; e<nnz; ++e ){
      unsigned const c = std::get<2>(J)[e];
      if( c < first[g] || c >= first[g+1] ) continue;
      B.r.push_back( std::get<1>(J)[e] );  B.c.push_back( c - first[g] );  ev.push_back( std::get<3>(J)[e] );
    }
    B.n = B.r.size();
    // the entries by column and by row, whatever the order they come in
    for( unsigned e=0; e<B.n; ++e ){ ++B.p[ B.c[e]+1 ];  ++B.q[ B.r[e]+1 ]; }
    for( unsigned j=0; j<vars[g].first; ++j ) B.p[j+1] += B.p[j];
    for( unsigned i=0; i<nDep; ++i )          B.q[i+1] += B.q[i];
    B.byc.resize( B.n );  B.byr.resize( B.n );
    std::vector<unsigned> atc( B.p.begin(), B.p.end()-1 ), atr( B.q.begin(), B.q.end()-1 );
    for( unsigned e=0; e<B.n; ++e ){ B.byc[ atc[ B.c[e] ]++ ] = e;  B.byr[ atr[ B.r[e] ]++ ] = e; }
  }
  delete[] std::get<1>(J);  delete[] std::get<2>(J);  delete[] std::get<3>(J);
}

inline
void
ODESLV_BASE::_jac_eval
( t_JacPlan& P, t_EvalVars& V, bool const atx, bool const atq )
{
  size_t const nx = atx? _nx: 0, nq = atq? _nq: 0;
  if( P.stamp == _senStamp && P.t == *_DtS && P.at.size() == nx+nq
   && std::equal( P.at.begin(), P.at.begin()+nx, _DxS ) && std::equal( P.at.begin()+nx, P.at.end(), _DqS ) ) return;
  P.val.resize( P.ev.size() );
  if( !P.ev.empty() ) _eval( P.op, _DWRKS, V, P.ev.size(), P.ev.data(), P.val.data() );
  P.at.assign( _DxS, _DxS+nx );  P.at.insert( P.at.end(), _DqS, _DqS+nq );
  P.t = *_DtS;  P.stamp = _senStamp;
}

inline
ODESLV_BASE::t_FctPlan*
ODESLV_BASE::_fct_plan
( unsigned const iFCT )
{
  if( !_nf || _vFCT.size() <= iFCT || _vFCT[iFCT].empty() ) return nullptr;
  std::pair<unsigned,size_t> const key( iFCT, _uid );
  auto itp = _fctPlans.find( key );
  if( itp == _fctPlans.end() ){
    itp = _fctPlans.emplace( std::piecewise_construct, std::forward_as_tuple( key ), std::forward_as_tuple() ).first;
    t_FctPlan& P = itp->second;
    std::vector<FFVar> Psen( _nsen );   // the selected parameters, in control order
    for( unsigned is=0; is<_nsen; ++is ) Psen[is] = _pP[_ndxSEN[is]];
    _jac_blocks( P.ev, { &P.Fx, &P.Fp, &P.Fq }, _nf, _vFCT[iFCT].data(), { { _nx, _pX }, { _nsen, Psen.data() }, { _nq, _pQ } }, false );
  }
  return &itp->second;
}

inline
ODESLV_BASE::t_MapPlan*
ODESLV_BASE::_map_plan
( unsigned const iIC )
{
  std::pair<unsigned,size_t> const key( iIC, _uid );
  auto itp = _mapPlans.find( key );
  if( itp == _mapPlans.end() ){
    itp = _mapPlans.emplace( std::piecewise_construct, std::forward_as_tuple( key ), std::forward_as_tuple() ).first;
    t_MapPlan& P = itp->second;
    std::vector<FFVar> Psen( _nsen );   // the selected parameters, in control order
    for( unsigned is=0; is<_nsen; ++is ) Psen[is] = _pP[_ndxSEN[is]];
    _jac_blocks( P.ev, { &P.Mx, &P.Mp }, _nx, _vIC.at( iIC ).data(), { { _nx, _pX }, { _nsen, Psen.data() } }, false );
  }
  return &itp->second;
}

inline
bool
ODESLV_BASE::_SETUP
()
{
  _plans_clear();                 // what was derived belongs to the model and the DAG that this setup replaces
  if( !_extract_from_model() ) return false;
  // The control registry -> parameter indices (without it _ndxSEN would be empty and _nsen zero, silently
  // disabling the sensitivity solve).
  if( !_resolve_sensitivity_index() ) return false;
  delete _dag; _dag = new FFGraph;
#ifdef CRONOS__ODESLV_BASE_DEBUG
  std::cout << "ODESLV_BASE:: Original DAG: " << FFModel::_dag << std::endl;
  std::cout << "ODESLV_BASE:: Copied DAG:   " << _dag << std::endl;
#endif

  delete[] _pC; _pC = nullptr;
  if( _nc ){
    _pC  = odeslv_new_vars( _nc );
    _dag->insert( FFModel::_dag, _nc, _mC.data(), _pC );
  }

  delete[] _pP; _pP = nullptr;
  if( _np ){
    _pP  = odeslv_new_vars( _np );
    _dag->insert( FFModel::_dag, _np, _mP.data(), _pP );
  }

  delete _pT; _pT = nullptr;
  if( _mT.size() ){
    _pT  = new FFVar;
    _dag->insert( FFModel::_dag, 1, _mT.data(), _pT );
  }

  delete[] _pX; _pX = nullptr;
  if( _nx ){
    _pX  = odeslv_new_vars( _nx );
    _dag->insert( FFModel::_dag, _nx, _mX.data(), _pX );
  }

  delete[] _pQ; _pQ = nullptr;
  if( _nq ){
    _pQ  = odeslv_new_vars( _nq );
    _dag->insert( FFModel::_dag, _nq, _mQ.data(), _pQ );
  }

  _vIC.assign( _mIC.size(), std::vector<FFVar>(_nx0) );
  size_t k = 0;
  for( auto const& vICk : _mIC )
    _dag->insert( FFModel::_dag, _nx0, vICk.data(), _vIC[k++].data() );

  _vRHS.assign( _mDE.size(), std::vector<FFVar>(_nx) );
  k = 0;
  for( auto const& vRHSk : _mDE )
    _dag->insert( FFModel::_dag, _nx, vRHSk.data(), _vRHS[k++].data() );

  _vQUAD.assign( _mQUAD.size(), std::vector<FFVar>(_nq) );
  k = 0;
  for( auto const& vQUADk : _mQUAD )
    _dag->insert( FFModel::_dag, _nq, vQUADk.data(), _vQUAD[k++].data() );

  if( _mFCT.size() == 1 ){
    _vFCT.assign( _ns+1, std::vector<FFVar>() ); // empty vectors except last stage
    _vFCT[_ns].resize( _nf );
    _dag->insert( FFModel::_dag, _mFCT[0], _vFCT[_ns] );
  }
  else{// if( _mFCT.size() == _ns+1 ){
    _vFCT.assign( _mFCT.size(), std::vector<FFVar>(_nf, 0. ) );
    k = 0;
    for( auto const& mFCTk : _mFCT )
      _dag->insert( FFModel::_dag, mFCTk, _vFCT[k++] );
  }

  return true;
}

inline
bool
ODESLV_BASE::_SETUP
( ODESLV_BASE const& IVP )
{
  _plans_clear();                 // as in _SETUP(): what was derived belongs to the DAG deleted here
  delete _dag; _dag = new FFGraph;
#ifdef CRONOS__ODESLV_BASE_DEBUG
  std::cout << "ODESLV_BASE:: IVP DAG:   " << IVP._dag << std::endl;
#endif
  
  delete _pT; _pT = nullptr;
  if( IVP._pT ){
    _pT  = new FFVar;
    _dag->insert( IVP._dag, 1, IVP._pT, _pT );
  }

  delete[] _pX; _pX = nullptr;
  if( _nx ){
    _pX  = odeslv_new_vars( _nx );
    _dag->insert( IVP._dag, _nx, IVP._pX, _pX );
  }

  delete[] _pQ; _pQ = nullptr;
  if( _nq ){
    _pQ  = odeslv_new_vars( _nq );
    _dag->insert( IVP._dag, _nq, IVP._pQ, _pQ );
  }

  delete[] _pC; _pC = nullptr;
  if( _nc ){
    _pC  = odeslv_new_vars( _nc );
    _dag->insert( IVP._dag, _nc, IVP._pC, _pC );
  }

  delete[] _pP; _pP = nullptr;
  if( _np ){
    _pP  = odeslv_new_vars( _np );
    _dag->insert( IVP._dag, _np, IVP._pP, _pP );
  }

  _vIC.assign( IVP._vIC.size(), std::vector<FFVar>(_nx0) );
  size_t k = 0;
  for( auto const& vICk : IVP._vIC )
    _dag->insert( IVP._dag, _nx0, vICk.data(), _vIC[k++].data() );
    
  _vQUAD.assign( IVP._vQUAD.size(), std::vector<FFVar>(_nq) );
  k = 0;
  for( auto const& vQUADk : IVP._vQUAD )
    _dag->insert( IVP._dag, _nq, vQUADk.data(), _vQUAD[k++].data() );

  _vRHS.assign( IVP._mDE.size(), std::vector<FFVar>(_nx) );
  k = 0;
  for( auto const& vRHSk : IVP._vRHS )
    _dag->insert( IVP._dag, _nx, vRHSk.data(), _vRHS[k++].data() );

  _vFCT.assign( IVP._vFCT.size(), std::vector<FFVar>(_nf, 0. ) );
  k = 0;
  for( auto const& vFCTk : IVP._vFCT )
    _dag->insert( IVP._dag, vFCTk, _vFCT[k++] );
  
  return true;
}


template <typename REALTYPE>
inline
void
ODESLV_BASE::_vec2D
( REALTYPE const* vec, unsigned const n, double* d )
{
  for( unsigned i=0; i<n; i++  ) d[i] = vec[i];
  return;
}

template <typename REALTYPE>
inline
void
ODESLV_BASE::_D2vec
( double const* d, unsigned const n, REALTYPE* vec )
{
  for( unsigned i=0; i<n; i++  ) vec[i] = d[i];
  return;
}

inline
bool
ODESLV_BASE::_INI_D_STA
( double const* p, double const* c )
{
  // Set constants
  for( unsigned ic=0; c && ic<_nc; ++ic ) _pC[ic].set( c[ic] );
  // and give the shared IC system its own copy: it is evaluated in _icDag, which these .set() values
  // do not reach
  _dIcCst.assign( _nc, 0. );
  for( unsigned ic=0; c && ic<_nc; ++ic ) _dIcCst[ic] = c[ic];

  // Size and set DAG evaluation arrays
  _nVAR0 = _nx+_np+1;
  _nVAR  = _nVAR0+_nq;
  delete[] _pVAR; _pVAR = odeslv_new_vars( _nVAR );
  delete[] _DVAR; _DVAR = new double[_nVAR];
  for( unsigned ix=0; ix<_nx; ix++ ) _pVAR[ix] = _pX[ix];
  for( unsigned ip=0; ip<_np; ip++ ) _pVAR[_nx+ip] = _pP[ip];
  _pVAR[_nx+_np] = (_pT? *_pT: 0. );
  for( unsigned iq=0; iq<_nq; iq++ ) _pVAR[_nx+_np+1+iq] = _pQ?_pQ[iq]:0.;

  _evVAR.set( _nVAR0, _pVAR, _DVAR );
  _evVARQ.set( _nVAR, _pVAR, _DVAR );
  _opFCT.resize( _vFCT.size() );  _opIC.resize( _vIC.size() );

  _Dx = _DVAR;
  _Dp = _Dx + _nx;
  _Dt = _Dp + _np;
  _Dq = _Dt + 1;
  for( unsigned ip=0; ip<_np; ip++ ) _Dp[ip] = p[ip];

  _Df.assign( _nf, 0. );

  return true;
}

inline
bool
ODESLV_BASE::_END_D_STA
()
{
  // Set constants
  for( unsigned ic=0; ic<_nc; ++ic ) _pC[ic].unset();

  return true;
}

template <typename REALTYPE>
inline
void
ODESLV_BASE::_GET_D_STA
( REALTYPE const* x, REALTYPE const* q )
{
  _vec2D( x, _nx, _Dx );
  if( q ) _vec2D( q, _nq, _Dq );
}

inline
bool
ODESLV_BASE::_IC_D_SET
()
{
  //std::cout << "ENTERING _IC_D_SET\n";
  //std::cout << _vIC.size() << " " << _nx0 << " " << _nx << std::endl;
  if( !_vIC.size() || _nx0 != _nx ) return false;
  _pIC = _vIC.at(0).data();  _iIC = 0;
  return true;
}

template <typename REALTYPE>
inline
bool
ODESLV_BASE::_IC_D_STA
( double const& t, REALTYPE* x )
{
  *_Dt = t; // current time
  // The DIVIDED form is exact only where every INITIAL row pins one state linearly with no derivative,
  // and the bypass is a KNOB (INITIAL.BYPASS_EXPLICIT) rather than a fixed rule, so the shared solve can
  // be forced on an explicit model and the two routes compared on one model.
  // Otherwise ic[i] carries other states, or a derivative, and cannot be evaluated at all -- so the rows
  // go to the SHARED consistent-initialisation solve in BASE_DE instead, which poses them jointly
  // with the dynamics residual at t0 over (x, dx/dt).  The explicit case stays on the fast path: a Newton
  // solve buys nothing there, and it is the common one.
  if( _ic_start_solved() ){
    std::vector<double> xv, dxv, par( _np, 0. );
    // _Dp, not an offset of my own: _INI_D_STA lays _DVAR out as [ x, p, t, q ], so the parameters
    // start at _nx and NOT at _nx+1.  Reading them one slot late gave the IC solve zeros for every
    // parameter -- a wrong ANSWER, not a failure.  Unreachable from the corpus until now, since the
    // only driver with implicit initial rows declares no parameters.
    for( size_t j = 0; j < _np; ++j ) par[j] = _Dp[j];
    BASE_KINSOL::Report const R = BASE_DE::solve_ic( xv, dxv, _ic_knobs(), par );
    if( R.status == BASE_KINSOL::FAILED ){ std::cerr << "ODESLV ** at the initial time: " << R.message << std::endl;  return false; }
    // A rank-deficient root is a DIAGNOSIS, not a failure: the iterate is accurate only to sqrt(FTOL)
    // there, so say which it is rather than returning it as if it were converged, exactly as DAESLV does
    // at its own stops.  Dropping it here was an asymmetry between the two consumers of one solve.
    if( R.status == BASE_KINSOL::RANK_DEFICIENT )
      std::cerr << "ODESLV ** at the initial time: " << R.message << std::endl;
    for( size_t i = 0; i < _nx; ++i ) ((double*)x)[i] = xv[i];
    // and the SENSITIVITY initial conditions from the same system, by the linear solve against the
    // Jacobian just factorised.  The divided form _vIC does not represent these rows, so differentiating
    // it -- which is what _IC_SET_FSA does -- gives a wrong answer here rather than a refusal.
    if( !BASE_DE::ic_sens( _dICSens, _dICSensDot ) ){ _dICSens.clear(); _dICSensDot.clear(); }
    return true;
  }
  _dICSens.clear();  _dICSensDot.clear();       // explicit: the divided form is exact, leave FSA alone
  _eval( _opIC[_iIC], _DWRK, _evVAR, _nx, _pIC, (double*)x );
  if( _ic_check_bounds() ){                                         // INITIAL.CHECK_BOUNDS, where the states are evaluated
    std::string const why = _ic_state_violation( (double const*)x, t );
    if( !why.empty() ){ std::cerr << "ODESLV ** at the initial time: " << why << std::endl;  return false; } }
  return true;
}

template <typename REALTYPE>
inline
bool
ODESLV_BASE::_IC_D_QUAD
( REALTYPE* q )
{
  for( unsigned iq=0; iq<_nq; iq++ ) q[iq] = 0.;
  return true;
}

inline
bool
ODESLV_BASE::_CC_D_SET
( unsigned const iIC )
{
  if( _vIC.size() <= iIC || _nx0 != _nx ) return false;
  _pIC = _vIC.at( iIC ).data();  _iIC = iIC;
  return true;
}

template <typename REALTYPE>
inline
bool
ODESLV_BASE::_CC_D_STA
( double const& t, REALTYPE* x )
{
  *_Dt = t; // current time
  _vec2D( x, _nx, _Dx ); // current state
  _eval( _opIC[_iIC], _DWRK, _evVAR, _nx, _pIC, (double*)x );
  return true;
}

inline
bool
ODESLV_BASE::_RHS_D_SET
( unsigned const iRHS, unsigned const iQUAD )
{
  if( _vRHS.size() <= iRHS ) return false;
  _pRHS = _vRHS.at( iRHS ).data();

  if( _nq && _vQUAD.size() <= iQUAD ) return false;
  _pQUAD = _nq? _vQUAD.at( iQUAD ).data(): nullptr;

  // The set of this (right-hand side, quadrature): the one in use, a parked one, or derived now (see t_StaPlan)
  std::pair<unsigned,unsigned> const key( iRHS, _nq? iQUAD: 0 );
  if( _staLoaded && key == _staKey ) return true;
  if( _staLoaded ) _sta_swap( _staParked[_staKey] );
  _staLoaded = true;  _staKey = key;
  auto const itp = _staParked.find( key );
  if( itp != _staParked.end() ){
    _sta_swap( itp->second );  _staParked.erase( itp );
    _DJAC.resize( std::get<0>(_pJAC) );
    return true;
  }

  // Generate Jacobian using sparse forward AD
  // SFAD, column-ordered as the pointer loop below requires; since MC++ 5.1 it sweeps each column's cone
  // only.  It ran at every solve: 1.8 s at 1600 states against a 0.44 s integration when SFAD was
  // quadratic (2026-10-25), which CRONOS's own per-row loop worked around until MC++ caught up.
  _pJAC = _dag->SFAD( _nx, _pRHS, _nx, _pX );
  _pJACCOLNDX.resize( _nx+1 );
  for( unsigned ie=0, ic=0; ie<std::get<0>(_pJAC); ++ie ){
#ifdef CRONOS__ODESLV_BASE_DEBUG
    std::cout << "  JAC[" << std::get<1>(_pJAC)[ie] << ", " << std::get<2>(_pJAC)[ie] << "]" << std::endl;
#endif
    for( ; std::get<2>(_pJAC)[ie] >= ic; ++ic ){
      _pJACCOLNDX[ic] = ie;
#ifdef CRONOS__ODESLV_BASE_DEBUG
      std::cout << "  JACCOLNDX[" << ic << "] = " << ie << std::endl;
#endif
    }
  }
  _pJACCOLNDX[_nx] = std::get<0>(_pJAC);
#ifdef CRONOS__ODESLV_BASE_DEBUG
  std::cout << "  JACCOLNDX[" << _nx << "] = " << std::get<0>(_pJAC) << std::endl;
  std::cout << "PAUSED - <1> TO CONTINUE"; int dum; std::cin >> dum;
#endif

  return _RHS_D_SET();
}

inline
bool
ODESLV_BASE::_RHS_D_SET
()
{
  _opRHS  = _dag->subgraph( _nx, _pRHS );

  if( _pQUAD ) _opQUAD = _dag->subgraph( _nq, _pQUAD );

  _opJAC = _dag->subgraph( std::get<0>(_pJAC), std::get<3>(_pJAC) );
  _DJAC.resize( std::get<0>(_pJAC) );

  return true;
}

template <typename REALTYPE>
inline
bool
ODESLV_BASE::_RHS_D_STA
( double const& t, REALTYPE const* x, REALTYPE* xdot )
{
  if( !_pRHS ) return false;
  *_Dt = t; // current time
  _vec2D( x, _nx, _Dx ); // current state
  _eval( _opRHS, _DWRK, _evVAR, _nx, _pRHS, (double*)xdot );
  return true;
}

template <typename REALTYPE>
inline
bool
ODESLV_BASE::_RHS_D_QUAD
( double const& t, REALTYPE const* x, REALTYPE* qdot )
{
  if( !_pQUAD ) return false;
  // 2026-09-28: load the callback's OWN (t, x) -- relying on the last RHS call made the Jacobian / quadrature
  // stale whenever another evaluation came in between (the forward replay inside CVodeB: wrong J, replay overrun)
  *_Dt = t;  _vec2D( x, _nx, _Dx );
  _eval( _opQUAD, _DWRK, _evVAR, _nq, _pQUAD, (double*)qdot );
  return true;
}

template <typename REALTYPE>
inline
bool
ODESLV_BASE::_JAC_D_STA
( double const& t, REALTYPE const* x, REALTYPE** jac )
{
  // 2026-09-28: load the callback's OWN (t, x) -- relying on the last RHS call made the Jacobian / quadrature
  // stale whenever another evaluation came in between (the forward replay inside CVodeB: wrong J, replay overrun)
  *_Dt = t;  _vec2D( x, _nx, _Dx );
  _eval( _opJAC, _DWRK, _evVAR, std::get<0>(_pJAC), std::get<3>(_pJAC), _DJAC.data() );
  for( unsigned ie=0; ie<std::get<0>(_pJAC); ++ie ){
    jac[std::get<2>(_pJAC)[ie]][std::get<1>(_pJAC)[ie]] = _DJAC[ie];
#ifdef CRONOS__ODESLV_BASE_DEBUG
    std::cout << "  jac[" << std::get<1>(_pJAC)[ie] << ", "
              << std::get<2>(_pJAC)[ie] << "] = " << _DJAC[ie] << std::endl;
#endif
  }
  return true;
}

#if defined( CRONOS__WITH_KLU )
template <typename REALTYPE, typename INDEXTYPE>
inline
bool
ODESLV_BASE::_JAC_D_STA
( double const& t, REALTYPE const* x, REALTYPE* jac, INDEXTYPE* ptrs, INDEXTYPE* vals )
{
  // 2026-09-28: load the callback's OWN (t, x) -- relying on the last RHS call made the Jacobian / quadrature
  // stale whenever another evaluation came in between (the forward replay inside CVodeB: wrong J, replay overrun)
  *_Dt = t;  _vec2D( x, _nx, _Dx );
  _eval( _opJAC, _DWRK, _evVAR, std::get<0>(_pJAC), std::get<3>(_pJAC), (double*)jac );
  for( unsigned ie=0; ie<std::get<0>(_pJAC); ++ie ){
    vals[ie] = (INDEXTYPE)std::get<1>(_pJAC)[ie];
#ifdef CRONOS__ODESLV_BASE_DEBUG
    std::cout << "  jac[" << ie << "] = " << jac[ie] << std::endl;
    std::cout << "  vals[" << ie << "] = " << vals[ie] << std::endl;
#endif
  }
  for( unsigned ic=0; ic<=_nx; ++ic ){
    ptrs[ic] = (INDEXTYPE) _pJACCOLNDX[ic];
#ifdef CRONOS__ODESLV_BASE_DEBUG
    std::cout << "  ptrs[" << ic << "] = " << ptrs[ic] << std::endl;
#endif
  }
  return true;
}
#endif

inline
bool
ODESLV_BASE::_FCT_D_STA
( unsigned const iFCT, double const& t )
{
  if( !_nf || _vFCT.at( iFCT ).empty() ) return true; // nothing to do if no function

  *_Dt = t; // current time
  FFVar const* pFCT = _vFCT.at( iFCT ).data();
  _eval( _opFCT[iFCT], _DWRK, _evVARQ, _nf, pFCT, _Df.data(), true );   // added to the terms of the other stage times
  
  return true;
}





template <typename U>
inline
void
ODESLV_BASE::_print_interm
( double const& t, size_t const nx, U const* x, std::string const& var,
  std::ostream& os )
{
  os << " @t = " << std::scientific << std::setprecision(6)
                 << std::left << t << " :" << std::endl;
  _print_interm( nx, x, var, os );
  return;
}

template <typename U, typename V>
inline
void
ODESLV_BASE::_print_interm
( double const& t, size_t const nx, U const* x, V const& r,
  std::string const& var, std::ostream& os )
{
  os << " @t = " << std::scientific << std::setprecision(6)
                 << std::left << t << " :" << std::endl;
  _print_interm( nx, x, var, os );
  os << " " << "R" << var << " =" << r << std::endl;
  return;
}

template <typename U>
inline
void
ODESLV_BASE::_print_interm
( size_t const nx, U const* x, std::string const& var, std::ostream& os )
{
  if( !x ) return;
  for( size_t ix=0; ix<nx; ix++ )
    os << " " << var << "[" << ix << "] = " << x[ix] << std::endl;
  return;
}


inline
bool
ODESLV_BASE::set_sparse
()
{
  _nnzjac = 0;
  // ODE systems only.  The old "_nd != _nx" half of this guard is gone: the extraction already refuses a model
  // whose rows are not explicitly solvable for their derivatives, so every extracted state IS differential.
  if( _nx0 != _nx ) return false;

  // Intermediates
  std::vector<FFVar> vVAR = _mX;
  vVAR.insert( vVAR.end(), _mP.cbegin(), _mP.cend() );
  vVAR.push_back( _mT.size()? _mT.front(): 0. );
  size_t const nVAR = vVAR.size();
  std::vector<FFDep> depSTA( nVAR, 0 ), depRHS( _nx );
  for( size_t ix=0; ix<_nx; ++ix ) depSTA[ix].indep( ix );

  // RHS dependencies
  for( size_t is=0; is<_ns; ++is ){
    size_t const pos_rhs  = ( _mDE.size()<=1?  0: is );
    FFVar const* pRHS  = ( _mDE.empty()? nullptr: _mDE[pos_rhs].data() );
    if( !pRHS ) return false;
    // FFModel::_dag, NOT _dag: the staging vectors live in the MODEL's graph, while _dag is this solver's own
    // working copy.  The two can carry the same indices, so evaluating one graph's expressions against the other
    // reads whatever happens to sit there -- which is the segfault valgrind caught inside this function.
    if( !_nc ) FFModel::_dag->eval( _nx, pRHS, depRHS.data(), nVAR, vVAR.data(), depSTA.data() );
    else       FFModel::_dag->eval( _nx, pRHS, depRHS.data(), nVAR, vVAR.data(), depSTA.data(),
                                    _nc, _mC.data(), std::vector<FFDep>(_nc, 0 ).data() );
    size_t nnz = 0;
    for( size_t ix=0; ix<_nx; ix++ ){
#ifdef CRONOS__DEBUG__BASE_DE
      std::cout << "RHS[" << is << "][" << ix << "]: " << depRHS[ix] << std::endl;
#endif
      nnz += depRHS[ix].dep().size();
    }

    if( _nnzjac < nnz ) _nnzjac = nnz;
#ifdef CRONOS__DEBUG__BASE_DE
    std::cout << "NNZ: " << nnz << "   MAX: " << _nnzjac << std::endl;
#endif
  }

  return true;
}

// 2026-09-28: over-alignment guard (GCC wrong-code with over-aligned virtual bases)
static_assert( alignof( ODESLV_BASE ) <= alignof( void* ), "ODESLV_BASE is a VIRTUAL base of the CRONOS solvers and must not be over-aligned (alignof > 8): GCC (6 to at least 16) emits aligned vector stores in base-object constructors assuming the full alignment, but a virtual-base subobject is only placed at its non-virtual alignment -> SIGSEGV at -O2/-O3 (see gccvb/pr_vbase_align.cpp). Keep over-aligned members (Armadillo/Eigen fixed-size types, alignas) behind a pointer, as FFModel::_pClassification does." );


inline
bool
ODESLV_BASE::_SETUP_SEN
()
{
  if( !ODESLV_BASE::_SETUP() ) return false;
  
  delete[] _pY; _pY = nullptr;
  _ny = _nx;
  if( _ny ){
    _pY  = odeslv_new_vars( _ny );
    for( unsigned iy=0; iy<_ny; ++iy ) _pY[iy].set( _dag );
  }
//  std::cerr << "_pY[" << _ny << "]: " << _pY << std::endl;

  delete[] _pYQ; _pYQ = nullptr;
  _nyq = ( _nsen<_nq? _nq: _nsen );
  if( _nyq ){
    _pYQ  = odeslv_new_vars( _nyq );
    for( unsigned iyq=0; iyq<_nyq; ++iyq ) _pYQ[iyq].set( _dag );
  }
//  std::cerr << "_pYQ[" << _nyq << "]: " << _pYQ << std::endl;
  
  return true;
}

inline
bool
ODESLV_BASE::_SETUP_SEN
( ODESLV_BASE const& IVP )
{
  if( !ODESLV_BASE::_SETUP( IVP) ) return false;

  delete[] _pY; _pY = nullptr;
  _ny = _nx;
  if( _ny ){
    _pY  = odeslv_new_vars( _ny );
    for( unsigned iy=0; iy<_ny; ++iy ) _pY[iy].set( _dag );
  }
//  std::cerr << "_pY[" << _ny << "]: " << _pY << std::endl;

  delete[] _pYQ; _pYQ = nullptr;
  _nyq = ( _nsen<_nq? _nq: _nsen );
  if( _nyq ){
    _pYQ  = odeslv_new_vars( _nyq );
    for( unsigned iyq=0; iyq<_nyq; ++iyq ) _pYQ[iyq].set( _dag );
  }
//  std::cerr << "_pYQ[" << _nyq << "]: " << _pYQ << std::endl;
  
  return true;
}

inline
bool
ODESLV_BASE::_INI_D_SEN
( double const* p, unsigned const nvec, unsigned const nyq )
{
  // Size and set DAG evaluation arrays
  if( nyq > _nyq ) return false;
  _nVAR0S = _ny + _nx + _np + 1;
  _nVARS  = _nVAR0S + _nq + nyq;
  delete[] _pVARS; _pVARS = odeslv_new_vars( _nVARS );
  delete[] _DVARS; _DVARS = new double[_nVARS];
  // (_vSARHS, _vSAQUAD: the adjoint set in use is kept from one solve to the next -- see t_AsaPlan)
  (void)nvec;
  ++_senStamp;                                    // other parameters: other values of the Jacobians (t_JacPlan)

  for( unsigned ix=0; ix<_nx; ix++ ) _pVARS[ix] = _pY[ix];
  for( unsigned ix=0; ix<_nx; ix++ ) _pVARS[_ny+ix] = _pX[ix];
  for( unsigned ip=0; ip<_np; ip++ ) _pVARS[_ny+_nx+ip] = _pP[ip];
  _pVARS[2*_nx+_np] = (_pT? *_pT: 0. );
  for( unsigned iq=0; iq<_nq; iq++ ) _pVARS[_ny+_nx+_np+1+iq] = _pQ?_pQ[iq]:0.;
  for( unsigned iyq=0; iyq<nyq; iyq++ ) _pVARS[_ny+_nx+_np+1+_nq+iyq] = _pYQ?_pYQ[iyq]:0.;
  _evVARS.set( _nVAR0S, _pVARS, _DVARS );
  _evVARSQ.set( _nVARS, _pVARS, _DVARS );
  _Dy = _DVARS;
  _DxS = _Dy + _ny;
  _DpS = _DxS + _nx;
  _DtS = _DpS + _np;
  _DqS = _DtS + 1;
  _Dyq = _DqS + _nq;
  for( unsigned ip=0; ip<_np; ip++ ) _DpS[ip] = p[ip];

  _Dfp.assign( _nf*_nsen, 0. );

  return true;
}

template <typename REALTYPE>
inline
void
ODESLV_BASE::_GET_D_SEN
( REALTYPE const* y, unsigned const nyq, REALTYPE const* yq )
{
  _vec2D( y, _ny, _Dy );
  if( yq ) _vec2D( yq, nyq, _Dyq );
}

template <typename REALTYPE>
inline
void
ODESLV_BASE::_GET_D_SEN
( REALTYPE const* x, REALTYPE const* y, REALTYPE const* q,
  unsigned const nyq, REALTYPE const* yq )
{
  _vec2D( x, _nx, _DxS );
  _vec2D( y, _ny, _Dy );
  if( q )  _vec2D( q, _nq, _DqS );
  if( yq ) _vec2D( yq, nyq, _Dyq );
}

inline
bool
ODESLV_BASE::_IC_SET_FSA
( unsigned const isen )
{
  _isenIC = isen;                               // which direction _IC_D_SEN is about to be asked for
  _map = _map_plan( 0 );                        // the initial conditions in the selected parameters
  return true;
}
inline
bool
ODESLV_BASE::_IC_SET_ASA
( unsigned const ifct )
{
  _ifctASA = ifct;
  _fct = _fct_plan( 0 );
  // Where the forward pass SOLVED the start system (_ic_start_solved), d x0/d p comes from that system (ic_sens, in
  // _IC_D_QUAD_ASA), as the forward sensitivities take it (_IC_D_STA) and as DAESLV does: the divided form is then not
  // the initial condition -- it reads the states where the rows couple them (x0 + x1 = 3 p, x0 - x1 = p), and sees no
  // input placeholder.  (Until 11 Dec 2026 only a system WITH placeholders took this route, and the adjoint gradient
  // of coupled initial rows was wrong: ODESLV_icsens recorded it.)  With explicit initial conditions the forward pass
  // sets the state from the divided form and the system is never bound -- ic_sens then read it at a zero state, and
  // a right-hand side that divides by a state gave a NaN gradient with status NORMAL (x' = u(t)/x, 1 Dec 2026); the
  // divided form holds no input over t there (explicit_initial_conditions), and its own derivative is exact.
  _icPhASA = _ic_start_solved() && _icStart.ok;
  _map = _icPhASA? nullptr: _map_plan( 0 );
  return true;
}

inline
bool
ODESLV_BASE::_CC_SET_FSA
( unsigned const pos_ic )
{
  _map = _map_plan( pos_ic );
  return true;
}

inline
bool
ODESLV_BASE::_CC_SET_ASA
( unsigned const pos_ic, unsigned const pos_fct, unsigned const ifct )
{
  _ifctASA = ifct;
  _fct = _fct_plan( pos_fct );
  _map = pos_ic? _map_plan( pos_ic ): nullptr;  // no map: the states are continuous there
  return true;
}

inline
bool
ODESLV_BASE::_TC_SET_ASA
( unsigned const pos_fct, unsigned const ifct )
{
  _ifctASA = ifct;
  _fct = _fct_plan( pos_fct );
  return true;
}

inline
bool
ODESLV_BASE::_RHS_SET_FSA
( unsigned const iRHS, unsigned const iQUAD )
{
  if( _vRHS.size() <= iRHS ) return false; 
  if( _nq && _vQUAD.size() <= iQUAD ) return false;

  _pRHSS =  _vRHS.at( iRHS ).data();
#ifdef CRONOS__ODESLVS_BASE_DEBUG
  std::ostringstream ofilename;
  ofilename << "vRHS.dot";
  std::ofstream ofile( ofilename.str(), std::ios_base::out );
  _dag->dot_script( _nx, _pRHSS, ofile );
  ofile.close();
#endif
  _pQUADS = _nq? _vQUAD.at( iQUAD ).data(): nullptr;

  // The Jacobians that every direction shares, derived once for this (right-hand side, quadrature): see t_FsaPlan
  std::tuple<unsigned,unsigned,size_t> const key( iRHS, _nq? iQUAD: 0, _uid );
  auto itp = _fsaPlans.find( key );
  if( itp == _fsaPlans.end() ){
    itp = _fsaPlans.emplace( std::piecewise_construct, std::forward_as_tuple( key ), std::forward_as_tuple() ).first;
    t_FsaPlan& P = itp->second;
    std::vector<FFVar> Psen( _nsen );   // the selected parameters, in control order
    for( unsigned is=0; is<_nsen; ++is ) Psen[is] = _pP[_ndxSEN[is]];
    _jac_block( P.ev, P.Fx, _nx, _pRHSS, _nx, _pX );
    _jac_block( P.ev, P.Fp, _nx, _pRHSS, _nsen, Psen.data() );
    _jac_block( P.ev, P.Qx, _nq, _pQUADS, _nx, _pX );
    _jac_block( P.ev, P.Qp, _nq, _pQUADS, _nsen, Psen.data() );
  }
  _fsa = &itp->second;

  return true;
}

inline
bool
ODESLV_BASE::_RHS_SET_ASA
( unsigned const iRHS, unsigned const iQUAD,
  unsigned const iFCT, bool const neg )
{
  if( _vRHS.size() <= iRHS ) return false; 
  if( _nq && _vQUAD.size() <= iQUAD ) return false;

  _pRHSS = _vRHS.at( iRHS ).data();
  _pQUADS  = _nq? _vQUAD.at( iQUAD ).data(): nullptr;

  // The set of this stage: the one in use, a parked one, or derived now (see t_AsaPlan).  The Hamiltonians read the
  // function set for the weights of the quadratures only.
  t_AsaKey const key( iRHS, _nq? iQUAD: 0, ( _nq && !_vFCT.at(iFCT).empty() )? iFCT+1: 0, neg, _uid );
  if( _asaLoaded && key == _asaKey ) return true;
  if( _asaLoaded ) _asa_swap( _asaParked[_asaKey] );
  _asaLoaded = true;  _asaKey = key;
  auto const itp = _asaParked.find( key );
  if( itp != _asaParked.end() ){
    _asa_swap( itp->second );  _asaParked.erase( itp );
    _DJACB.resize( _JACB_node.size() );
    return true;
  }
  _vSARHS.assign( _nf, nullptr );  _vSAQUAD.assign( _nf, nullptr );

  FFVar pHAM( 0. );
  for( unsigned ix=0; ix<_nx; ix++ ){
    if( neg ) pHAM -= _pY[ix] * _pRHSS[ix];
    else      pHAM += _pY[ix] * _pRHSS[ix];
  }
  std::vector<FFVar> vHAM( _nf, pHAM );
  
  if( _nq && !_vFCT.at(iFCT).empty() ){
    FFVar const* pFCT = _vFCT.at(iFCT).data();
    //FFVar const* pFCT = _vFCT.at(pos_fct).data();
    for( unsigned ifct=0; ifct<_nf; ifct++ ){
      std::unique_ptr<FFVar const[]> const dFdQ( _dag->BAD( 1, pFCT+ifct, _nq, _pQ ) );
      for( unsigned iq=0; iq<_nq; iq++ ){
        if( !dFdQ[iq].cst() ){ _asaLoaded = false; return false; } // quadrature appears nonlinearly in function
        if( neg ) vHAM[ifct] -= _pQUADS[iq] * dFdQ[iq];
        else      vHAM[ifct] += _pQUADS[iq] * dFdQ[iq];
      }
    }
  }
#ifdef CRONOS__ODESLVS_BASE_DEBUG
  _dag->output( _dag->subgraph( _nf, vHAM.data() ) );
#endif

  // The Hamiltonian of a backward problem is ONE function of the states and of the parameters: its gradients are taken
  // BACKWARD (FFGraph::BAD) -- one reverse sweep whatever their number, in which an external operation of the right-hand side that has an adjoint
  // inserts it (mc::FFMAP with Options::ADJOINT: FFAdjKANFit) rather than its Jacobian.  They were taken FORWARD unless
  // CRONOS__ODESLVS_USE_BAD was defined: a backward integration 4 times as long for a KANFit of 896 parameters
  // (ODESLV_ASAkan, 10 Dec 2026).
  for( unsigned ifct=0; ifct<_nf; ifct++ ){
    std::vector<FFVar> Psen( _nsen );   // the selected parameters, in control order
    for( unsigned is=0; is<_nsen; ++is ) Psen[is] = _pP[_ndxSEN[is]];
    delete[] _vSARHS[ifct];  _vSARHS[ifct]  = _dag->BAD( 1, vHAM.data()+ifct, _nx, _pX   );
    delete[] _vSAQUAD[ifct]; _vSAQUAD[ifct] = _dag->BAD( 1, vHAM.data()+ifct, _nsen, Psen.data() );
  }

  // The ADJOINT Jacobian pattern, built in its OWN storage (2026-09-28).  This used to std::swap the row and column
  // arrays of the FORWARD pattern _pJAC in place, negate its nodes, and overwrite _pJACCOLNDX with adjoint row
  // pointers -- so every FORWARD Jacobian assembled during CVodeB (the checkpoint replays in CVAdataStore) came out
  // TRANSPOSED: a wrong Newton matrix, a replay that departed from the forward pass, and CVODES' dt_mem overrun.
  // (The dense adjoint writer then transposed back, so the dense ADJOINT matrix was J, not J^T.)
  // SFAD orders the forward entries COLUMNWISE, i.e. by the adjoint's ROW: CSR order of the transpose, which is
  // what _INI_ASA declares (CSR_MAT).
  unsigned const nnzJ = std::get<0>(_pJAC);
  _JACB_row.resize( nnzJ );  _JACB_col.resize( nnzJ );  _JACB_node.resize( nnzJ );
  _JACB_rowptr.assign( _nx+1, 0 );
  unsigned ir = 0;
  for( unsigned ie=0; ie<nnzJ; ++ie ){
    _JACB_row[ie]  = std::get<2>(_pJAC)[ie];     // forward column -> adjoint row
    _JACB_col[ie]  = std::get<1>(_pJAC)[ie];     // forward row    -> adjoint column
    _JACB_node[ie] = neg? -std::get<3>(_pJAC)[ie]: std::get<3>(_pJAC)[ie];
    for( ; _JACB_row[ie] >= ir; ++ir ) _JACB_rowptr[ir] = ie;
#ifdef CRONOS__ODESLVS_BASE_DEBUG
    std::cout << "  JACB[" << _JACB_row[ie] << ", " << _JACB_col[ie] << "]" << std::endl;
#endif
  }
  for( ; ir<=_nx; ++ir ) _JACB_rowptr[ir] = nnzJ;  // empty trailing rows, and the end pointer

  // The subgraphs of the set
  _opSARHS.resize( _nf );  _opSAQUAD.resize( _nf );
  for( unsigned ifct=0; ifct<_nf; ifct++ ){
    _opSARHS[ifct]  = _dag->subgraph( _ny, _vSARHS[ifct] );
    _opSAQUAD[ifct] = _dag->subgraph( _nsen, _vSAQUAD[ifct] );
  }
  _opSAJAC = _dag->subgraph( _JACB_node.size(), _JACB_node.data() );
  _DJACB.resize( _JACB_node.size() );

  return true;
}

template <typename REALTYPE>
inline
bool
ODESLV_BASE::_TC_D_SEN
( double const& t, REALTYPE const* x, REALTYPE* y )
{
  *_DtS = t; // current time
  _vec2D( x, _nx, _DxS );
  for( unsigned iy=0; iy<_ny; ++iy ) y[iy] = 0.;
  if( !_fct ) return true;
  _jac_eval( *_fct, _evVARSQ, true, false );    // l(T) = F_x^T e_f
  auto const& B = _fct->Fx;
  for( unsigned k=B.q[_ifctASA]; k<B.q[_ifctASA+1]; ++k ) y[ B.c[ B.byr[k] ] ] = _fct->val[ B.off + B.byr[k] ];
  return true;
}

template <typename REALTYPE>
inline
bool
ODESLV_BASE::_TC_D_QUAD_ASA
( REALTYPE* yq )
{
  for( unsigned iy=0; iy<_nsen; ++iy ) yq[iy] = 0.;
  if( !_fct ) return true;
  auto const& B = _fct->Fp;                     // d G/d p = F_p^T e_f, in the SELECTED parameters
  for( unsigned k=B.q[_ifctASA]; k<B.q[_ifctASA+1]; ++k ) yq[ B.c[ B.byr[k] ] ] = _fct->val[ B.off + B.byr[k] ];
  return true;
}

template <typename REALTYPE>
inline
bool
ODESLV_BASE::_IC_D_SEN
( double const& t, REALTYPE* y )
{
  *_DtS = t; // current time
  // Where the initial condition was SOLVED, its sensitivities came from the same system (ic_sens) and the derivative
  // of the divided form is not the derivative of it.  Prefer the solved pair.
  if( !_dICSens.empty() ){
    size_t const j = _ndxSEN[_isenIC];
    if( j < _dICSens.size() && _dICSens[j].size() >= _nx ){
      for( unsigned i = 0; i < _nx; ++i ) ((double*)y)[i] = _dICSens[j][i];
      return true;
    }
  }
  _jac_eval( *_map, _evVARS, false, false );    // once per solve: the directions read their column of it
  auto const& B = _map->Mp;
  for( unsigned i=0; i<_nx; ++i ) ((double*)y)[i] = 0.;
  for( unsigned k=B.p[_isenIC]; k<B.p[_isenIC+1]; ++k ) ((double*)y)[ B.r[ B.byc[k] ] ] = _map->val[ B.off + B.byc[k] ];
  return true;
}

template <typename REALTYPE>
inline
bool
ODESLV_BASE::_IC_D_SEN
( double const& t, REALTYPE const* x, REALTYPE const* y )
{
  *_DtS = t; // current time
  _vec2D( x, _nx, _DxS );
  _vec2D( y, _ny, _Dy );
  return true;
}

template <typename REALTYPE>
inline
bool
ODESLV_BASE::_IC_D_QUAD_ASA
( REALTYPE* yq )
{
  _vec2D( yq, _nsen, _Dyq );
  // d G/d p += F_p^T e_f + ( d x0/d p )^T h,  h = l(t0) + F_x^T e_f: the costate of the initial STATE
  std::vector<double> h( _Dy, _Dy+_nx );
  if( _fct ){
    _jac_eval( *_fct, _evVARSQ, true, false );
    auto const& Bx = _fct->Fx;  auto const& Bp = _fct->Fp;
    for( unsigned k=Bx.q[_ifctASA]; k<Bx.q[_ifctASA+1]; ++k ) h[ Bx.c[ Bx.byr[k] ] ]  += _fct->val[ Bx.off + Bx.byr[k] ];
    for( unsigned k=Bp.q[_ifctASA]; k<Bp.q[_ifctASA+1]; ++k ) yq[ Bp.c[ Bp.byr[k] ] ] += _fct->val[ Bp.off + Bp.byr[k] ];
  }
  if( _icPhASA ){
    // d x0/d p from ic_sens on the START system, as DAESLV takes it -- which differentiates through the input
    // placeholders (A1, 10 Nov 2026)
    std::vector< std::vector<double> > dxdp, ddxdp;
    t_ICSys* const keep = _icLast;  _icLast = &_icStart;
    bool const ok = ic_sens( dxdp, ddxdp );
    _icLast = keep;
    if( !ok ) return false;
    for( unsigned is=0; is<_nsen; is++ ){
      size_t const j = _ndxSEN[is];
      if( j >= dxdp.size() ) continue;
      double acc = 0.;
      for( unsigned ix=0; ix<_nx && ix<dxdp[j].size(); ix++ ) acc += h[ix] * dxdp[j][ix];
      yq[is] += acc;
    }
  }
  else if( _map ){
    // ... or the derivative of the initial conditions themselves
    _jac_eval( *_map, _evVARS, false, false );
    auto const& B = _map->Mp;
    for( unsigned e=0; e<B.n; ++e ) yq[ B.c[e] ] += _map->val[ B.off+e ] * h[ B.r[e] ];
  }
  _vec2D( yq, _nsen, _Dyq );
  return true;
}

template <typename REALTYPE>
inline
bool
ODESLV_BASE::_CC_D_FSA
( double const& t, REALTYPE const* x, REALTYPE* y, unsigned const is )
{
  if( !_map || is >= _nsen ) return false;
  *_DtS = t; // current time
  _vec2D( x, _nx, _DxS );                       // the state BEFORE the map
  _vec2D( y, _ny, _Dy );
  _jac_eval( *_map, _evVARS, true, false );     // s(t+) = M_x s(t-) + M_p e_is
  auto const& Bx = _map->Mx;  auto const& Bp = _map->Mp;
  for( unsigned i=0; i<_ny; ++i ) y[i] = 0.;
  for( unsigned e=0; e<Bx.n; ++e ) y[ Bx.r[e] ] += _map->val[ Bx.off+e ] * _Dy[ Bx.c[e] ];
  for( unsigned k=Bp.p[is]; k<Bp.p[is+1]; ++k ) y[ Bp.r[ Bp.byc[k] ] ] += _map->val[ Bp.off + Bp.byc[k] ];
  return true;
}

template <typename REALTYPE>
inline
bool
ODESLV_BASE::_CC_D_ASA
( double const& t, REALTYPE const* x, REALTYPE* y )
{
  *_DtS = t; // current time
  _vec2D( x, _nx, _DxS );                       // the state BEFORE the map
  _vec2D( y, _ny, _Dy );                        // l(t+): _CC_D_QUAD_ASA reads it too
  if( _map ){                                   // l(t-) = M_x^T l(t+) + F_x^T e_f
    _jac_eval( *_map, _evVARS, true, false );
    auto const& B = _map->Mx;
    for( unsigned i=0; i<_ny; ++i ) y[i] = 0.;
    for( unsigned e=0; e<B.n; ++e ) y[ B.c[e] ] += _map->val[ B.off+e ] * _Dy[ B.r[e] ];
  }
  if( _fct ){
    _jac_eval( *_fct, _evVARSQ, true, false );
    auto const& B = _fct->Fx;
    for( unsigned k=B.q[_ifctASA]; k<B.q[_ifctASA+1]; ++k ) y[ B.c[ B.byr[k] ] ] += _fct->val[ B.off + B.byr[k] ];
  }
  return true;
}

template <typename REALTYPE>
inline
bool
ODESLV_BASE::_CC_D_QUAD_ASA
( REALTYPE* yq )
{
  _vec2D( yq, _nsen, _Dyq );
  if( _fct ){                                   // d G/d p += F_p^T e_f + M_p^T l(t+), at the point of _CC_D_ASA
    auto const& B = _fct->Fp;
    for( unsigned k=B.q[_ifctASA]; k<B.q[_ifctASA+1]; ++k ) yq[ B.c[ B.byr[k] ] ] += _fct->val[ B.off + B.byr[k] ];
  }
  if( _map ){
    auto const& B = _map->Mp;
    for( unsigned e=0; e<B.n; ++e ) yq[ B.c[e] ] += _map->val[ B.off+e ] * _Dy[ B.r[e] ];
  }
  return true;
}

template <typename REALTYPE>
inline
void
ODESLV_BASE::_FSA_D_JAC
( double const& t, REALTYPE const* x )
{
  // CVODES asks for the directions one after the other at the same (t, x): the Jacobians are evaluated for the first
  *_DtS = t;
  _vec2D( x, _nx, _DxS );
  _jac_eval( *_fsa, _evVARS, true, false );
}

template <typename REALTYPE>
inline
bool
ODESLV_BASE::_RHS_D_FSA
( double const& t, REALTYPE const* x, REALTYPE const* y, REALTYPE* ydot, unsigned const is )
{
  if( !_fsa || is >= _nsen ) return false;
  _FSA_D_JAC( t, x );
  t_FsaPlan const& P = *_fsa;                    // s' = f_x s + f_p e_is
  for( unsigned i=0; i<_nx; ++i ) ydot[i] = 0.;
  for( unsigned e=0; e<P.Fx.n; ++e ) ydot[ P.Fx.r[e] ] += P.val[ P.Fx.off+e ] * y[ P.Fx.c[e] ];
  for( unsigned k=P.Fp.p[is]; k<P.Fp.p[is+1]; ++k ) ydot[ P.Fp.r[ P.Fp.byc[k] ] ] += P.val[ P.Fp.off + P.Fp.byc[k] ];
  return true;
}

template <typename REALTYPE>
inline
bool
ODESLV_BASE::_QUAD_D_FSA
( double const& t, REALTYPE const* x, REALTYPE const* y, REALTYPE* qdot, unsigned const is )
{
  if( !_fsa || is >= _nsen ) return false;
  _FSA_D_JAC( t, x );
  t_FsaPlan const& P = *_fsa;                    // q_s' = g_x s + g_p e_is
  for( unsigned i=0; i<_nq; ++i ) qdot[i] = 0.;
  for( unsigned e=0; e<P.Qx.n; ++e ) qdot[ P.Qx.r[e] ] += P.val[ P.Qx.off+e ] * y[ P.Qx.c[e] ];
  for( unsigned k=P.Qp.p[is]; k<P.Qp.p[is+1]; ++k ) qdot[ P.Qp.r[ P.Qp.byc[k] ] ] += P.val[ P.Qp.off + P.Qp.byc[k] ];
  return true;
}

template <typename REALTYPE>
inline
bool
ODESLV_BASE::_RHS_D_SEN
( double const& t, REALTYPE const* x, REALTYPE const* y, REALTYPE* ydot,
  unsigned const ifct )
{
  if( !_vSARHS.size() || !_vSARHS[ifct] ) return false; // **error** ADJRHS not defined
  *_DtS = t; // set current time
  _vec2D( x, _nx, _DxS ); // set current state bounds
  _vec2D( y, _ny, _Dy ); // set current sensitivity/adjoint bounds
#ifdef CRONOS__ODESLVS_BASE_DEBUG
  _dag->output( _opSARHS[ifct] );
#endif
  _eval( _opSARHS[ifct], _DWRKS, _evVARS, _ny, _vSARHS[ifct], (double*)ydot );
  return true;
}

template <typename REALTYPE>
inline
bool
ODESLV_BASE::_JAC_D_SEN
( double const& t, REALTYPE const* x, REALTYPE const* y, REALTYPE** jac )
{
  // 2026-09-28: load the callback's OWN (t, x) -- relying on the last RHS call made the Jacobian / quadrature
  // stale whenever another evaluation came in between (the forward replay inside CVodeB: wrong J, replay overrun)
  *_DtS = t;  _vec2D( x, _nx, _DxS );  _vec2D( y, _ny, _Dy );
  _eval( _opSAJAC, _DWRKS, _evVARS, _JACB_node.size(), _JACB_node.data(), _DJACB.data() );
  for( unsigned ie=0; ie<_JACB_node.size(); ++ie ){
    jac[_JACB_col[ie]][_JACB_row[ie]] = _DJACB[ie];     // SM_COLS_D: jac[column][row]
#ifdef CRONOS__ODESLVS_BASE_DEBUG
    std::cout << "  jacB[" << _JACB_row[ie] << ", "
              << _JACB_col[ie] << "] = " << _DJACB[ie] << std::endl;
#endif
  }
  return true;
}

template <typename REALTYPE, typename INDEXTYPE>
inline
bool
ODESLV_BASE::_JAC_D_SEN
( double const& t, REALTYPE const* x, REALTYPE const* y, REALTYPE* jac,
  INDEXTYPE* ptrs, INDEXTYPE* vals )
{
  // 2026-09-28: load the callback's OWN (t, x) -- relying on the last RHS call made the Jacobian / quadrature
  // stale whenever another evaluation came in between (the forward replay inside CVodeB: wrong J, replay overrun)
  *_DtS = t;  _vec2D( x, _nx, _DxS );  _vec2D( y, _ny, _Dy );
  _eval( _opSAJAC, _DWRKS, _evVARS, _JACB_node.size(), _JACB_node.data(), (double*)jac );
  for( unsigned ie=0; ie<_JACB_node.size(); ++ie ){
    vals[ie] = (INDEXTYPE)_JACB_col[ie];             // CSR index values are COLUMNS
#ifdef CRONOS__ODESLVS_BASE_DEBUG
    std::cout << "  jac[" << ie << "] = " << jac[ie] << std::endl;
    std::cout << "  vals[" << ie << "] = " << vals[ie] << std::endl;
#endif
  }
  for( unsigned ic=0; ic<=_nx; ++ic ){
    ptrs[ic] = (INDEXTYPE) _JACB_rowptr[ic];         // CSR ROW pointers of the adjoint
#ifdef CRONOS__ODESLVS_BASE_DEBUG
    std::cout << "  ptrs[" << ic << "] = " << ptrs[ic] << std::endl;
#endif
  }
  return true;
}

template <typename REALTYPE>
inline
bool
ODESLV_BASE::_RHS_D_QUAD
( unsigned const nyq, REALTYPE* yqdot, unsigned const ifct )
{
  if( !_vSAQUAD.size() || !_vSAQUAD[ifct] ) return false;
  // _DVARS (t, x, y) is loaded by the CALLER, which has them (CVQUADB__, the sensitivity-quadrature callback)
  _eval( _opSAQUAD[ifct], _DWRKS, _evVARS, nyq, _vSAQUAD[ifct], (double*)yqdot );
  return true;
}

inline
bool
ODESLV_BASE::_FCT_D_SEN
( unsigned const iFCT, unsigned const isen, double const& t )
{
  t_FctPlan* const pP = _fct_plan( iFCT );
  if( !pP ) return true;                        // nothing to do if no function

  *_DtS = t; // set current time
  // The caller has loaded the states and the quadratures (_GET_D_SEN).  The Jacobians of the function set are
  // evaluated once at this stage time; each direction contracts them with its own sensitivities --
  // d F = F_x s + F_p e_isen + F_q s_q.  It was a directional derivative per direction, derived and evaluated here.
  t_FctPlan& P = *pP;
  _jac_eval( P, _evVARSQ, true, true );
  double* const dF = _Dfp.data() + isen*_nf;
  for( unsigned e=0; e<P.Fx.n; ++e ) dF[ P.Fx.r[e] ] += P.val[ P.Fx.off+e ] * _Dy[ P.Fx.c[e] ];
  for( unsigned k=P.Fp.p[isen]; k<P.Fp.p[isen+1]; ++k ) dF[ P.Fp.r[ P.Fp.byc[k] ] ] += P.val[ P.Fp.off + P.Fp.byc[k] ];
  for( unsigned e=0; e<P.Fq.n; ++e ) dF[ P.Fq.r[e] ] += P.val[ P.Fq.off+e ] * _Dyq[ P.Fq.c[e] ];

  return true;
}

// 2026-09-28: over-alignment guard (GCC wrong-code with over-aligned virtual bases)
static_assert( alignof( ODESLV_BASE ) <= alignof( void* ), "ODESLV_BASE is a VIRTUAL base of the CRONOS solvers and must not be over-aligned (alignof > 8): GCC (6 to at least 16) emits aligned vector stores in base-object constructors assuming the full alignment, but a virtual-base subobject is only placed at its non-virtual alignment -> SIGSEGV at -O2/-O3 (see gccvb/pr_vbase_align.cpp). Keep over-aligned members (Armadillo/Eigen fixed-size types, alignas) behind a pointer, as FFModel::_pClassification does." );

//! @brief ODESLV_BASE was merged into ODESLV_BASE on 2026-10-21; the alias keeps consumers compiling.
using ODESLVS_BASE = ODESLV_BASE;

} // end namescape mc

#endif


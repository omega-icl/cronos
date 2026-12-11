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
  //! at (r[e], c[e]); the entries of column j are byc[ p[j] .. p[j+1]-1 ]
  struct t_JacBlk
  {
    unsigned n = 0, off = 0;
    std::vector<unsigned> r, c, byc, p;
  };
  //! @brief Append the sparse Jacobian of @p nDep dependents in @p nVar variables to the evaluation vector @p ev
  void _jac_block
    ( std::vector<FFVar>& ev, t_JacBlk& B, unsigned const nDep, FFVar const* pDep, unsigned const nVar, FFVar const* pVar );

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
  t_EvalVars _evVAR, _evVARS, _evVARSQ;
  //! @brief Evaluate @p nDep dependents of subgraph @p sg over the variables @p V
  void _eval
    ( FFSubgraph& sg, std::vector<double>& wk, t_EvalVars& V, unsigned const nDep, FFVar const* pDep, double* vDep )
    { _dag->eval( sg, V.ndx, wk, nDep, pDep, vDep, V.n, V.p, V.d ); }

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

  //! @brief The FORWARD SENSITIVITY set of a stage: the Jacobians of the right-hand side and of the quadrature
  //! integrands in the states and in the selected parameters, as ONE evaluation vector
  //!     ev = [ dRHS/dx | dRHS/dp | dQUAD/dx | dQUAD/dp ]
  //! evaluated once per (t, x) and contracted with each direction: s_j' = f_x s_j + f_p e_j, as DAESLV does.  The
  //! equations of each direction used to be a directional derivative of their own (DFAD), derived at every solve and
  //! evaluated one direction at a time, each evaluation going through the derivatives of the right-hand side again:
  //! 402 parameters, 22.7 s for the 0.23 s of DAESLV (11 Dec 2026).
  struct t_FsaPlan
  {
    std::vector<FFVar> ev;
    FFSubgraph         op;
    t_JacBlk           Fx, Fp, Qx, Qp;
  };
  std::map< std::tuple<unsigned,unsigned,size_t>, t_FsaPlan > _fsaPlans;   //!< per (right-hand side, quadrature, directions)
  t_FsaPlan* _fsa = nullptr;                               //!< the set of the stage
  std::vector<double> _DFSA;                               //!< its values, at the point of the memo
  bool _fsaMemo = false;  double _fsaT = 0.;  std::vector<double> _fsaX;

  //! @brief The Jacobians of the function set @p iFCT in the states, the selected parameters and the quadratures --
  //! one evaluation at a stage time, contracted with each direction (_FCT_D_SEN); and of the initial conditions in
  //! the selected parameters (_IC_D_SEN).  Both were a derivative per direction, derived and evaluated at each solve.
  struct t_FctPlan
  {
    std::vector<FFVar> ev;
    FFSubgraph         op;
    t_JacBlk           Fx, Fp, Fq;
  };
  std::map< std::pair<unsigned,size_t>, t_FctPlan > _fctPlans;             //!< per (function set, directions)
  std::vector<double> _DFCT;
  bool _fctMemo = false;  unsigned _fctMemoKey = 0;  double _fctT = 0.;  std::vector<double> _fctXQ;
  struct t_IcPlan
  {
    std::vector<FFVar> ev;
    FFSubgraph         op;
    t_JacBlk           Ip;
  };
  std::map< size_t, t_IcPlan > _icPlans;                                   //!< per set of directions
  t_IcPlan* _ic = nullptr;                                 //!< the one of the solve
  std::vector<double> _DIC;
  bool _icMemo = false;

  //! @brief const pointer to adjoint TC function in current stage of ODE system
  FFVar const* _pSACFCT;

  //! @brief pointer to adjoint discontinuity function in current stage of ODE system
  FFVar* _pSAFCT;
  //! @brief The adjoint's initial-condition chain is taken NUMERICALLY, from ic_sens on the start system, because that
  //! system binds time-varying inputs through placeholders the symbolic derivative of the IC expressions does not see
  //! (A1, 10 Nov 2026: x(0) = u(t0) had a zero adjoint gradient in u).  Set by _IC_SET_ASA, read by _IC_D_QUAD_ASA.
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
    ( unsigned const pos_ic, unsigned const isen );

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

  //! @brief Function to set sensitivity/adjoint transitions at stage times
  bool _CC_D_SET
    ();

  //! @brief Function to transition sensitivity/adjoint values at stage times
  template <typename REALTYPE>
  bool _CC_D_SEN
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
  _pRHSS(nullptr), _pQUADS(nullptr), _pSACFCT(nullptr), _pSAFCT(nullptr),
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
  delete[] _pSACFCT;
  delete[] _pSAFCT;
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

  _fsaPlans.clear();  _fsa = nullptr;  _fsaMemo = false;
  _fctPlans.clear();  _fctMemo = false;
  _icPlans.clear();  _ic = nullptr;  _icMemo = false;
}

inline
void
ODESLV_BASE::_jac_block
( std::vector<FFVar>& ev, t_JacBlk& B, unsigned const nDep, FFVar const* pDep, unsigned const nVar, FFVar const* pVar )
{
  B = t_JacBlk();
  B.off = ev.size();
  B.p.assign( nVar+1, 0 );
  if( !nDep || !nVar ) return;
  auto J = _dag->SFAD( nDep, pDep, nVar, pVar );
  B.n = std::get<0>(J);
  if( B.n ){
    B.r.assign( std::get<1>(J), std::get<1>(J) + B.n );
    B.c.assign( std::get<2>(J), std::get<2>(J) + B.n );
    ev.insert( ev.end(), std::get<3>(J), std::get<3>(J) + B.n );
    // the entries by column, whatever the order they come in
    for( unsigned e=0; e<B.n; ++e ) ++B.p[ B.c[e]+1 ];
    for( unsigned j=0; j<nVar; ++j ) B.p[j+1] += B.p[j];
    B.byc.resize( B.n );
    std::vector<unsigned> at( B.p.begin(), B.p.end()-1 );
    for( unsigned e=0; e<B.n; ++e ) B.byc[ at[ B.c[e] ]++ ] = e;
  }
  delete[] std::get<1>(J);  delete[] std::get<2>(J);  delete[] std::get<3>(J);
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
  _pIC = _vIC.at(0).data();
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
  _dag->eval( _nx, _pIC, (double*)x, _np+1, _pVAR+_nx, _DVAR+_nx );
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
  _pIC = _vIC.at( iIC ).data();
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
  _dag->eval( _nx, _pIC, (double*)x, _nVAR0, _pVAR, _DVAR );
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
  //std::cout << "evaluating functions @" << t << std::endl;
  static double const one = 1.;
  _dag->eval( _nf, pFCT, _Df.data(), _nVAR, _pVAR, _DVAR, &one );//iFCT? &one: nullptr );
  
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
  delete[] _pSAFCT;  _pSAFCT  = odeslv_new_vars( _ny+_np+1+_nq );
  // (_vSARHS, _vSAQUAD: the adjoint set in use is kept from one solve to the next -- see t_AsaPlan)
  (void)nvec;
  _fsaMemo = _fctMemo = _icMemo = false;          // other parameters: other values of the Jacobians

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
  FFVar const* pIC = _vIC.at( 0 ).data();
#ifdef CRONOS__ODESLVS_BASE_DEBUG
  auto sgIC = _dag->subgraph( _nx, pIC );
  //_dag->output( sgIC, " pIC" );
  std::vector<FFExpr> exIC = FFExpr::subgraph( _dag, sgIC ); 
  for( size_t i=0; i<_nx; ++i )
    std::cout << "IC[" << i << "] = " << exIC[i] << std::endl;
  std::cout << "P[" << _ndxSEN[isen] << "] = " << _pVARS[_ny+_nx+_ndxSEN[isen]] << std::endl;
  {std::cout << "Enter <1> to continue"; int dum; std::cin >> dum;}
#endif

  _isenIC = isen;                               // which direction _IC_D_SEN is about to be asked for
  // the Jacobian of the initial conditions in the selected parameters, derived once (see t_FctPlan): it was a forward
  // derivative per direction, at every solve
  auto itp = _icPlans.find( _uid );
  if( itp == _icPlans.end() ){
    itp = _icPlans.emplace( std::piecewise_construct, std::forward_as_tuple( _uid ), std::forward_as_tuple() ).first;
    std::vector<FFVar> Psen( _nsen );   // the selected parameters, in control order
    for( unsigned is=0; is<_nsen; ++is ) Psen[is] = _pP[_ndxSEN[is]];
    _jac_block( itp->second.ev, itp->second.Ip, _nx, pIC, _nsen, Psen.data() );
  }
  _ic = &itp->second;
  return true;
}
inline
bool
ODESLV_BASE::_IC_SET_ASA
( unsigned const ifct )
{
  FFVar const* pIC = _vIC.at( 0 ).data();
  FFVar pHAM = (!_vFCT.at( 0 ).empty()? _vFCT.at( 0 )[ifct]: 0.);
  // with input placeholders in the start system the IC chain comes from ic_sens (_IC_D_QUAD_ASA): pHAM keeps f0 alone.
  // Only where the forward pass SOLVED that system (_ic_start_solved): with explicit initial conditions it sets the
  // state from the divided form and the system is never bound -- ic_sens then read it at a zero state, and a
  // right-hand side that divides by a state gave a NaN gradient with status NORMAL (x' = u(t)/x, 1 Dec 2026).  The
  // divided form holds no input over t (explicit_initial_conditions), so its own derivative below is exact there.
  _icPhASA = _ic_start_solved() && _icStart.ok && !_icStart.evalQ.empty();
  if( !_icPhASA ) for( unsigned ix=0; ix<_nx; ix++ ) pHAM += _pY[ix] * pIC[ix];
  //_dag->output( _dag->subgraph( 1, &pHAM ) );
  delete[] _pSACFCT; _pSACFCT = _dag->BAD( 1, &pHAM, _nx+_np, _pVARS+_ny );
  bool df0dx_nonzero = false;
  for( unsigned ix=0; ix<_nx && !df0dx_nonzero; ix++ )
    if( !( _pSACFCT[ix].cst() && _pSACFCT[ix].num().val() == 0. ) ) df0dx_nonzero = true;
  // The chain through the initial state, (df0/dx) . d(x0)/dp: d(x0)/dp is the derivative of the INITIAL-CONDITION
  // expression w.r.t. the parameter.  It used to multiply by the initial VALUE x0 instead, so an output at the
  // initial time had a wrong adjoint gradient (1.0 for x0 = 1, whatever the parameter) -- WORKPLAN 1.8, 2026-10-06.
  // Only a function at stage 0 makes df0/dx non-zero: skip the derivative of the initial condition otherwise.
  // ONE Jacobian for the selected parameters, nx rows by nsen columns, in the direction with the fewer sweeps: it was
  // a forward sweep per parameter (10 Dec 2026).
  FFVar const* dIC = nullptr;
  if( df0dx_nonzero && !_icPhASA ){
    std::vector<FFVar> Psen( _nsen );   // the selected parameters, in control order
    for( unsigned is=0; is<_nsen; ++is ) Psen[is] = _pP[_ndxSEN[is]];
    dIC = _nsen > _nx? _dag->BAD( _nx, pIC, _nsen, Psen.data() ): _dag->FAD( _nx, pIC, _nsen, Psen.data() );
  }
  for( unsigned is=0; is<_nsen; is++ ){
    _pSAFCT[is] = _pSACFCT[_nx+_ndxSEN[is]];          // d( f0 + y.IC )/dp at a fixed initial state
    if( dIC ) for( unsigned ix=0; ix<_nx; ix++ ) _pSAFCT[is] += _pSACFCT[ix] * dIC[ix*_nsen+is];
  }
  delete[] dIC;

  return true;
}

inline
bool
ODESLV_BASE::_CC_SET_FSA
( unsigned const pos_ic, unsigned const isen )
{
  FFVar const* pIC = _vIC.at( pos_ic ).data();
  for( unsigned iy=0; iy<_ny; iy++ ) _pSAFCT[iy] = _pVARS[iy];
  for( unsigned ip=0; ip<_np; ip++ ) _pSAFCT[_ny+ip] = (ip==_ndxSEN[isen]? 1.: 0.);
  delete[] _pSACFCT; _pSACFCT = _dag->DFAD( _nx, pIC, _nx+_np, _pVARS+_ny, _pSAFCT );
  for( unsigned iy=0; iy<_ny; iy++ ) _pSAFCT[iy] = _pSACFCT[iy];

  return true;
}

inline
bool
ODESLV_BASE::_CC_SET_ASA
( unsigned const pos_ic, unsigned const pos_fct, unsigned const ifct )
{
  FFVar const* pIC = _vIC.at( pos_ic ).data();
  FFVar pHAM = (!_vFCT.at(pos_fct).empty()? _vFCT.at(pos_fct)[ifct]: 0.);
  //FFVar pHAM = (pos_fct? _vFCT.at(pos_fct-1)[ifct]: 0.);
#ifdef CRONOS__ODESLVS_BASE_DEBUG
  std::cout << "pos_ic: " << pos_ic << std::endl;
  std::cout << "pos_fct: " << pos_fct << std::endl;
#endif
  for( unsigned ix=0; ix<_nx; ix++ ) pHAM += _pY[ix] * (pos_ic? pIC[ix]: _pX[ix] );
  //_dag->output( _dag->subgraph( 1, &pHAM ) );
  // w.r.t. the states, then the SELECTED parameters in control order -- as _IC_SET_ASA does, and as _CC_D_QUAD_ASA
  // reads it (_nsen entries after the _ny state ones).  2026-09-29: this used ALL _np parameters, so with a registered
  // subset of controls the stage-transition increments landed on the wrong gradient entries.
  std::vector<FFVar> W( _pVARS+_ny, _pVARS+_ny+_nx );
  for( unsigned is=0; is<_nsen; ++is ) W.push_back( _pP[_ndxSEN[is]] );
  delete[] _pSACFCT; _pSACFCT = _dag->BAD( 1, &pHAM, W.size(), W.data() );
  for( unsigned iy=0; iy<_nx; iy++ )
    _pSAFCT[iy] = _pSACFCT[iy];

  return true;
}

inline
bool
ODESLV_BASE::_TC_SET_ASA
( unsigned const pos_fct, unsigned const ifct )
{
  FFVar const* pFCT = _vFCT.at(pos_fct).data();
  //FFVar const* _pIC = _vFCT.at(pos_fct);//+ifct;

  delete[] _pSACFCT; _pSACFCT = _dag->BAD( 1, pFCT+ifct, _nx+_np, _pVARS+_nx );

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
  _DFSA.resize( _fsa->ev.size() );
  _fsaMemo = false;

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
      delete[] _pSACFCT; _pSACFCT = _dag->BAD( 1, pFCT+ifct, _nq, _pQ );
      for( unsigned iq=0; iq<_nq; iq++ ){
        if( !_pSACFCT[iq].cst() ){ _asaLoaded = false; return false; } // quadrature appears nonlinearly in function
        if( neg ) vHAM[ifct] -= _pQUADS[iq] * _pSACFCT[iq];
        else      vHAM[ifct] += _pQUADS[iq] * _pSACFCT[iq];
      }
    }
  }
#ifdef CRONOS__ODESLVS_BASE_DEBUG
  _dag->output( _dag->subgraph( _nf, vHAM.data() ) );
#endif

  // The Hamiltonian of a backward problem is ONE function of the states and of the parameters: its gradients are taken
  // BACKWARD (FFGraph::BAD), here and for the functions at the stage ends (_IC_SET_ASA, _CC_SET_ASA, _TC_SET_ASA) --
  // one reverse sweep whatever their number, in which an external operation of the right-hand side that has an adjoint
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
  if( !_pSACFCT ){
    for( unsigned iy=0; iy<_ny; ++iy )
      y[iy] = 0.;
    return true;
  }
  
  *_DtS = t; // current time
  _vec2D( x, _nx, _DxS );
  _dag->eval( _ny, _pSACFCT, (double*)y, _nx+_np+1, _pVARS+_ny, _DVARS+_ny );
  return true;
}

template <typename REALTYPE>
inline
bool
ODESLV_BASE::_TC_D_QUAD_ASA
( REALTYPE* yq )
{
  if( !_pSACFCT ){
    for( unsigned iy=0; iy<_nsen; ++iy )
      yq[iy] = 0.;
    return true;
  }

  _dag->eval( _nsen, _pSACFCT+_ny, (double*)yq, _nx+_np+1, _pVARS+_ny, _DVARS+_ny );
  return true;
}

template <typename REALTYPE>
inline
bool
ODESLV_BASE::_IC_D_SEN
( double const& t, REALTYPE* y )
{
#ifdef CRONOS__ODESLVS_BASE_DEBUG
  auto sgSACFCT = _dag->subgraph( _nx, _pSACFCT );
  //_dag->output( sgSACFCT ), " _pSACFCT" );
  std::vector<FFExpr> exSACFCT = FFExpr::subgraph( _dag, sgSACFCT ); 
  for( size_t i=0; i<_nx; ++i )
    std::cout << "SACFCT[" << i << "] = " << exSACFCT[i] << std::endl;
  for( size_t i=0; i<_np+1; ++i )
    std::cout << "P[" << i << "] = " << _pVARS[_ny+_nx+i] << std::endl;
  {std::cout << "Enter <1> to continue"; int dum; std::cin >> dum;}
#endif

  *_DtS = t; // current time
  // Where the initial condition was SOLVED, its sensitivities came from the same system (ic_sens) and
  // _pSACFCT -- the FAD of the divided form -- is not the derivative of it.  Prefer the solved pair.
  if( !_dICSens.empty() ){
    size_t const j = _ndxSEN[_isenIC];
    if( j < _dICSens.size() && _dICSens[j].size() >= _nx ){
      for( unsigned i = 0; i < _nx; ++i ) ((double*)y)[i] = _dICSens[j][i];
      return true;
    }
  }
  if( !_icMemo ){                               // once per solve: the directions read their column of it
    _DIC.resize( _ic->ev.size() );
    if( !_ic->ev.empty() ) _eval( _ic->op, _DWRKS, _evVARS, _ic->ev.size(), _ic->ev.data(), _DIC.data() );
    _icMemo = true;
  }
  auto const& B = _ic->Ip;
  for( unsigned i=0; i<_nx; ++i ) ((double*)y)[i] = 0.;
  for( unsigned k=B.p[_isenIC]; k<B.p[_isenIC+1]; ++k ) ((double*)y)[ B.r[ B.byc[k] ] ] = _DIC[ B.off + B.byc[k] ];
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
  static double const one = 1.;
  _dag->eval( _nsen, _pSAFCT, (double*)yq, _nVAR0S, _pVARS, _DVARS, &one );
  if( _icPhASA ){
    // the initial-condition chain, as DAESLV takes it: dG/dp += ( lambda + df0/dx )(t0) . dx0/dp, dx0/dp from ic_sens on
    // the START system -- which differentiates through the input placeholders (A1, 10 Nov 2026)
    std::vector< std::vector<double> > dxdp, ddxdp;
    t_ICSys* const keep = _icLast;  _icLast = &_icStart;
    bool const ok = ic_sens( dxdp, ddxdp );
    _icLast = keep;
    if( !ok ) return false;
    std::vector<double> h( _nx, 0. );                        // df0/dx: the first _nx entries of d(f0)/d[x | p]
    _dag->eval( _nx, _pSACFCT, h.data(), _nVAR0S, _pVARS, _DVARS );
    for( unsigned ix=0; ix<_nx; ix++ ) h[ix] += _Dy[ix];       // + lambda(t0)
    for( unsigned is=0; is<_nsen; is++ ){
      size_t const j = _ndxSEN[is];
      if( j >= dxdp.size() ) continue;
      double acc = 0.;
      for( unsigned ix=0; ix<_nx && ix<dxdp[j].size(); ix++ ) acc += h[ix] * dxdp[j][ix];
      yq[is] += acc;
    }
  }
  _vec2D( yq, _nsen, _Dyq );
  return true;
}

template <typename REALTYPE>
inline
bool
ODESLV_BASE::_CC_D_SEN
( double const& t, REALTYPE const* x, REALTYPE* y )
{
  *_DtS = t; // current time
  _vec2D( x, _nx, _DxS );
  _vec2D( y, _ny, _Dy );
  _dag->eval( _ny, _pSAFCT, (double*)y, _nVAR0S, _pVARS, _DVARS );
  return true;
}

template <typename REALTYPE>
inline
bool
ODESLV_BASE::_CC_D_QUAD_ASA
( REALTYPE* yq )
{
  _vec2D( yq, _nsen, _Dyq );
  static double const one = 1.;
  _dag->eval( _nsen, _pSACFCT+_ny, (double*)yq, _nVAR0S, _pVARS, _DVARS, &one );
  return true;
}

template <typename REALTYPE>
inline
void
ODESLV_BASE::_FSA_D_JAC
( double const& t, REALTYPE const* x )
{
  // CVODES asks for the directions one after the other at the same (t, x): the Jacobians are evaluated for the first
  if( _fsaMemo && _fsaT == t && std::equal( _fsaX.begin(), _fsaX.end(), x ) ) return;
  *_DtS = t;
  _vec2D( x, _nx, _DxS );
  if( !_fsa->ev.empty() ) _eval( _fsa->op, _DWRKS, _evVARS, _fsa->ev.size(), _fsa->ev.data(), _DFSA.data() );
  _fsaT = t;  _fsaX.assign( x, x+_nx );  _fsaMemo = true;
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
  for( unsigned e=0; e<P.Fx.n; ++e ) ydot[ P.Fx.r[e] ] += _DFSA[ P.Fx.off+e ] * y[ P.Fx.c[e] ];
  for( unsigned k=P.Fp.p[is]; k<P.Fp.p[is+1]; ++k ) ydot[ P.Fp.r[ P.Fp.byc[k] ] ] += _DFSA[ P.Fp.off + P.Fp.byc[k] ];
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
  for( unsigned e=0; e<P.Qx.n; ++e ) qdot[ P.Qx.r[e] ] += _DFSA[ P.Qx.off+e ] * y[ P.Qx.c[e] ];
  for( unsigned k=P.Qp.p[is]; k<P.Qp.p[is+1]; ++k ) qdot[ P.Qp.r[ P.Qp.byc[k] ] ] += _DFSA[ P.Qp.off + P.Qp.byc[k] ];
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
  if( !_nf || _vFCT.at( iFCT ).empty() ) return true; // nothing to do if no function

  *_DtS = t; // set current time
  FFVar const* pFCT = _vFCT.at( iFCT ).data();
  // The Jacobians of the function set in the states, the selected parameters and the quadratures, derived once (see
  // t_FctPlan) and evaluated once at this stage time; each direction contracts them with its own sensitivities --
  // d F = F_x s + F_p e_isen + F_q s_q.  It was a directional derivative per direction, derived and evaluated here.
  std::pair<unsigned,size_t> const key( iFCT, _uid );
  auto itp = _fctPlans.find( key );
  if( itp == _fctPlans.end() ){
    itp = _fctPlans.emplace( std::piecewise_construct, std::forward_as_tuple( key ), std::forward_as_tuple() ).first;
    t_FctPlan& P = itp->second;
    std::vector<FFVar> Psen( _nsen );   // the selected parameters, in control order
    for( unsigned is=0; is<_nsen; ++is ) Psen[is] = _pP[_ndxSEN[is]];
    _jac_block( P.ev, P.Fx, _nf, pFCT, _nx, _pX );
    _jac_block( P.ev, P.Fp, _nf, pFCT, _nsen, Psen.data() );
    _jac_block( P.ev, P.Fq, _nf, pFCT, _nq, _pQ );
  }
  t_FctPlan& P = itp->second;
  // the caller has loaded the states and the quadratures (_GET_D_SEN): the memo is on them
  bool same = _fctMemo && _fctMemoKey == iFCT && _fctT == t && _fctXQ.size() == _nx+_nq;
  for( unsigned i=0; same && i<_nx; ++i ) same = ( _fctXQ[i] == _DxS[i] );
  for( unsigned i=0; same && i<_nq; ++i ) same = ( _fctXQ[_nx+i] == _DqS[i] );
  if( !same ){
    _DFCT.resize( P.ev.size() );
    if( !P.ev.empty() ) _eval( P.op, _DWRKS, _evVARSQ, P.ev.size(), P.ev.data(), _DFCT.data() );
    _fctXQ.assign( _DxS, _DxS+_nx );  _fctXQ.insert( _fctXQ.end(), _DqS, _DqS+_nq );
    _fctMemo = true;  _fctMemoKey = iFCT;  _fctT = t;
  }
  double* const dF = _Dfp.data() + isen*_nf;
  for( unsigned e=0; e<P.Fx.n; ++e ) dF[ P.Fx.r[e] ] += _DFCT[ P.Fx.off+e ] * _Dy[ P.Fx.c[e] ];
  for( unsigned k=P.Fp.p[isen]; k<P.Fp.p[isen+1]; ++k ) dF[ P.Fp.r[ P.Fp.byc[k] ] ] += _DFCT[ P.Fp.off + P.Fp.byc[k] ];
  for( unsigned e=0; e<P.Fq.n; ++e ) dF[ P.Fq.r[e] ] += _DFCT[ P.Fq.off+e ] * _Dyq[ P.Fq.c[e] ];

  return true;
}

// 2026-09-28: over-alignment guard (GCC wrong-code with over-aligned virtual bases)
static_assert( alignof( ODESLV_BASE ) <= alignof( void* ), "ODESLV_BASE is a VIRTUAL base of the CRONOS solvers and must not be over-aligned (alignof > 8): GCC (6 to at least 16) emits aligned vector stores in base-object constructors assuming the full alignment, but a virtual-base subobject is only placed at its non-virtual alignment -> SIGSEGV at -O2/-O3 (see gccvb/pr_vbase_align.cpp). Keep over-aligned members (Armadillo/Eigen fixed-size types, alignas) behind a pointer, as FFModel::_pClassification does." );

//! @brief ODESLV_BASE was merged into ODESLV_BASE on 2026-10-21; the alias keeps consumers compiling.
using ODESLVS_BASE = ODESLV_BASE;

} // end namescape mc

#endif


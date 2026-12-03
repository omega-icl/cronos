// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

#ifndef CRONOS__FFDE_HPP
#define CRONOS__FFDE_HPP

#include "ffhome.hpp"
#include "ffexpr.hpp"
#include "ffdep.hpp"
#include "slift.hpp"
#include "odeslv_cvodes.hpp"
#include "daeslv_idas.hpp"

namespace mc
{

//! @brief How a DAG copies a solver (policy COPY, and the copies of a DAG): an independent solver, set up from the
//! description and the options of the original -- mc::ffhome_traits for the solvers of the operations below.
template <class SOLVER>
struct ffde_copy
{
  static std::shared_ptr<SOLVER> copy
    ( SOLVER const& IVP )
    {
#ifdef CRONOS__FFODESLV_TRACE
      std::cerr << "FFDE: solver copied for a DAG\n";
#endif
      auto pIVP = std::make_shared<SOLVER>();
      if( !pIVP->setup( IVP ) )
        throw std::runtime_error( "FFODESLV ** the copy of the solver for the DAG failed to set up: " + pIVP->extract_error() + "\n" );
      return pIVP;
    }
};
template <> struct ffhome_traits<ODESLV_CVODES> : ffde_copy<ODESLV_CVODES> {};
template <> struct ffhome_traits<DAESLV_IDAS>   : ffde_copy<DAESLV_IDAS>   {};

//! @brief Options of the operations mc::FFDE<SOLVER> and mc::FFGradDE<SOLVER> on a solver in a DAG.  They belong to
//! the home of the solver in that DAG (mc::FFHOME): the member options of the handle that made the insertion, which
//! may be changed afterwards -- every operation on that solver in that DAG follows, the derivatives included.
template <class SOLVER>
struct FFDE_OPTIONS
{
  //! @brief Variable selection for symbolic differentiation - needs to be participating parameters or constants. Applies numerical differentiation w.r.t. parameters if empty
  std::vector<FFVar>        SYMDIFF;
  //! @brief parameter-to-function-size ratio above which the AUTO gradient uses adjoint instead of forward sensitivity
  double                    NP2NF = 3;
  //! @brief sensitivity mode (FORWARD / ADJOINT / AUTO) for FFDE<SOLVER> / FFGradDE<SOLVER>
  int                       GRADIENT = 2;
};

//! @brief C++ base class of the external DAG operations on an IVP solver in MC++.
////////////////////////////////////////////////////////////////////////
//! mc::FFBaseDE<SOLVER> is the base of mc::FFDE<SOLVER> and mc::FFGradDE<SOLVER>.  It derives from
//! mc::FFHOME<SOLVER,FFDE_OPTIONS<SOLVER>>, which gives the solver ONE home per DAG: the solver -- a copy made for
//! that DAG (COPY), or the one given (SHALLOW, TRANSFER) -- and the options of the operations on it, shared by every
//! operation on that solver in that DAG, the gradient operation included.  Hence pSolver() and options after the
//! insertion, and one solver however many operations use it.
////////////////////////////////////////////////////////////////////////
template <class SOLVER>
class FFBaseDE
: public FFHOME<SOLVER,FFDE_OPTIONS<SOLVER>>
{

public:

  //! @brief The home mechanism this class is built on
  typedef FFHOME<SOLVER,FFDE_OPTIONS<SOLVER>> t_Home;
  using t_Home::options;

  //! @brief Enumeration type for the copy policy of the solver
  enum POLICY_TYPE{
    SHALLOW=0,  //!< The DAG refers to the solver given, which it does not own
    COPY=1,     //!< The DAG holds a copy of the solver: one per DAG
    TRANSFER=-1 //!< The DAG refers to the solver given, and deletes it in the end
  };

  //! @brief Sensitivity mode for FFDE<SOLVER> / FFGradDE<SOLVER> (as FFBaseOCFE::GRADIENT_TYPE): FORWARD uses forward
  //! sensitivities (one direction per parameter); ADJOINT uses adjoint sensitivities (one backward sweep per output
  //! function); AUTO picks adjoint when np > NP2NF * nf -- the rule FFDE<SOLVER> always applied.
  enum GRADIENT_TYPE{ FORWARD=0, ADJOINT=1, AUTO=2 };

protected:

  using t_Home::_ptrObj;

  //! @brief Number of parameters
  size_t              _nPar;
  //! @brief Number of constants
  size_t              _nCst;
  //! @brief Name of ODE model
  std::string         _name;
  //! @brief The solver's sensitivity directions when the op was built: op input i < nDir is parameter
  //! _ndxRec[i].  Checked at every evaluation, since a SHALLOW solver's registry could change under the op.
  std::vector<size_t> _ndxRec;
  //! @brief The other parameters, ascending: op input nDir+j is parameter _ndxRest[j] (map 2 of the call).
  std::vector<size_t> _ndxRest;

  //! @brief Home in @p dag for a COPY of the solver of this operation, which its own home only refers to (SHALLOW):
  //! found by the stamp of the solver, or made on the first visit, with a copy of the options.
  std::shared_ptr<typename t_Home::Home> _home_copy
    ( FFBase const* dag )
    const
    {
      auto const key = t_Home::_key( _ptrObj, true );
      std::lock_guard<std::recursive_mutex> lock( t_Home::_mutex() );
      auto home = t_Home::_home_find( dag, key );
      if( home ) return home;
      std::shared_ptr<SOLVER> copy = ffhome_traits<SOLVER>::copy( *_ptrObj );
      return t_Home::_home_make( dag, key, copy.get(), copy, std::make_shared<FFDE_OPTIONS<SOLVER>>( *this->_home->popt ), nullptr );
    }

  //! @brief Take the home of @p parent and its layout of the operands: for the operation that differentiates it
  void _join_layout
    ( FFBaseDE const& parent )
    {
      this->_join( parent );
      _nPar    = parent._nPar;
      _nCst    = parent._nCst;
      _name    = parent._name;
      _ndxRec  = parent._ndxRec;
      _ndxRest = parent._ndxRest;
    }

  //! @brief Insert the operation @p self, this one, on other operands -- as its evaluation in the arithmetic of DAG
  //! variables does.  Where the operands belong to ANOTHER DAG (FFGraph::insert, the per-thread copies of
  //! FFGraph::veval) the operation takes the home of its solver there: a solver that its home owns (COPY, TRANSFER) is
  //! copied by mc::FFHOME, and one that it only refers to (SHALLOW) is copied here too, once per DAG -- or the DAGs,
  //! that is the threads, would integrate with one solver.
  template <typename ExtOp>
  FFVar** _insert
    ( ExtOp const& self, unsigned const nRes, unsigned const nVar, FFVar const* vVar )
    const
    {
      auto ins = [&]( ExtOp const& op ){
        return _nCst? op.insert_external_operation( op, nRes, _nPar, vVar, _nCst, vVar+_nPar ):
                      op.insert_external_operation( op, nRes, _nPar, vVar ); };
      FFBase const* dag = t_Home::_dag_of( nVar, vVar );
      if( !this->_home || !dag || this->_home->dag == dag ) return ins( self );
      ExtOp other( self );
      other._set_home( this->_home->hold? t_Home::_home_image( this->_home, dag ): _home_copy( dag ) );
      return ins( other );
    }

public:

  //! @brief The solver of the operation: after an insertion, the one of its home in the DAG -- the copy that the DAG
  //! holds (COPY) or the solver given (SHALLOW, TRANSFER) -- shared by every operation on it in that DAG, the
  //! gradient operation included.  Null before any insertion.
  SOLVER* pSolver
    ()
    const
    { return _ptrObj; }

  //! @brief Ordering of the operation in the DAG.  lt_FFOp has already compared the type, info and operands; then:
  //! (1) the home of the solver in the DAG (mc::FFHOME::lt) -- a copy (COPY) is filed by the stamp of the solver, so a
  //! COPY and a SHALLOW embedding of one solver, or two copies with different registered controls, are different
  //! homes; (2) the differentiated set _ndxRec (map 1, in gradient-column order).  The OUTPUT INDEX is NOT compared,
  //! so calls that differ only by idep share one operation; a one-map and a two-map embedding of the same solver over
  //! the same variables are two operations (their derivatives differ).
  bool lt
    ( FFOp const* op )
    const
    {
      auto const* o = static_cast<FFBaseDE const*>( op );   // lt_FFOp compares operations of the same class only
      if( t_Home::lt( op ) ) return true;
      if( o->t_Home::lt( this ) ) return false;
      return _ndxRec < o->_ndxRec;
    }

  //! @brief Default constructor
  FFBaseDE
    ()
    : t_Home(),
      _nPar( 0 ),
      _nCst( 0 ),
      _name( "" )
    {}

  //! @brief Destructor
  virtual ~FFBaseDE
    ()
    {
#ifdef CRONOS__FFODESLV_TRACE
      std::cout << "FFBaseDE::destructor\n";
#endif
    }

  //! @brief Copy constructor: the copy of an operation in a DAG shares the home of its solver (mc::FFHOME)
  FFBaseDE
    ( FFBaseDE const& Op )
    : t_Home( Op ),
      _nPar( Op._nPar ),
      _nCst( Op._nCst ),
      _name( Op._name ),
      _ndxRec( Op._ndxRec ),
      _ndxRest( Op._ndxRest )
    {
#ifdef CRONOS__FFODESLV_TRACE
      std::cout << "FFBaseDE::copy constructor\n";
#endif
    }

  //! @brief d f_k / d p_i from the solver's last sensitivity solve.  Since the control registry (2026-09-24) the
  //! solver's gradient runs over its sensitivity DIRECTIONS, in control order -- row r is parameter
  //! sensitivity_index()[r] -- not over its parameters.  A COPY clears its registry so every parameter is a
  //! direction; a SHALLOW op on a solver with registered controls has no derivative for the others.
  double _dfdp
    ( size_t const i, size_t const k )
    const
    {
      _check_directions();
      return _ptrObj->val_function_gradient()[i][k];     // row i IS op input i: the registry is the op's inputs
    }

  //! @brief Record the op's contract on the solver it is built on: its directions and the rest.
  void _record
    ( SOLVER const* pODESLV )
    {
      _ndxRec = pODESLV->sensitivity_index();
      _ndxRest.clear();
      std::vector<bool> isdir( pODESLV->np(), false );
      for( size_t i : _ndxRec ) isdir[i] = true;
      for( size_t p=0; p<pODESLV->np(); ++p ) if( !isdir[p] ) _ndxRest.push_back( p );
    }

  //! @brief The number of op inputs the numerical gradient is taken w.r.t. (map 1).
  size_t _nDir
    () const
    { return _ndxRec.size(); }

  //! @brief The parameter index of op input @p i (i < _nPar).
  size_t _param_of_input
    ( size_t const i ) const
    { return i < _nDir()? _ndxRec[i]: _ndxRest[i-_nDir()]; }

  //! @brief Refuse if the solver's sensitivity directions are no longer those the op was built with.
  void _check_directions
    ()
    const
    {
      if( _ptrObj->sensitivity_index() != _ndxRec )
        throw std::runtime_error( "FFODESLV ** the ODE solver's registered controls changed after this operation was built"
          " (SHALLOW policy): its inputs no longer match the solver's sensitivity directions."
          " Rebuild the operation, or embed with COPY.\n" );
    }

  //! @brief The FULL parameter vector for the solver, from the op inputs [ directions | the other parameters ].
  void _params
    ( double const* vVar, std::vector<double>& P )
    const
    {
      P.assign( _nPar, 0. );
      for( size_t i=0; i<_nPar; ++i ) P[ _param_of_input( i ) ] = vVar[i];
    }

  //! @brief Resolve the TWO MAPS -- @p vDiff (the numerical gradient's inputs; sets the registry) and @p vRest
  //! (every other declared input, and every constant) -- into the op inputs @p vPar = [ map-1 DOFs in control
  //! order | the other parameters in parameter order ] and @p vCst (constants, declared order).  Refuses an
  //! undeclared entry, a wrong DOF count, an entry listed twice, a constant in map 1, and any declared input
  //! (other than a fixed one) or constant missing from both maps.  @p saved receives the previous registry.
  static void _bind_maps
    ( std::vector<FFModel::InputArg> const& vDiff, std::vector<FFModel::InputArg> const& vRest,
      SOLVER* pODESLV, std::vector<FFVar>& saved, std::vector<FFVar>& vPar, std::vector<FFVar>& vCst )
    {
      if( !pODESLV ) throw std::runtime_error( "FFODESLV ** Null pointer to ODE solver\n" );
      auto const& vC = pODESLV->var_declared_constant();   // the caller names the declared ones (DAESLV's MoL: not the working)
      auto cst_index = [&]( FFVar const& v )->int {
        for( size_t c=0; c<vC.size(); ++c ) if( vC[c].id().second == v.id().second ) return (int)c;
        return -1; };
      auto is_input = [&]( FFVar const& v ){
        for( auto const& [w,dom] : pODESLV->var_declared_input() ) if( w.id().second == v.id().second ) return true;
        return false; };
      std::vector<FFVar> seen;
      auto once = [&]( FFVar const& v ){
        for( auto const& u : seen ) if( u.id().second == v.id().second )
          throw std::runtime_error( "FFODESLV ** " + v.name() + " appears more than once in the two maps\n" );
        seen.push_back( v ); };
      std::string err;
      std::vector<std::vector<FFVar>> dDiff( vDiff.size() ), dRest( vRest.size() );
      std::vector<int> cRest( vRest.size(), -1 );
      for( size_t i=0; i<vDiff.size(); ++i ){
        once( vDiff[i].input );
        if( cst_index( vDiff[i].input ) >= 0 )
          throw std::runtime_error( "FFODESLV ** constant " + vDiff[i].input.name() + " cannot be in map 1: the solver's"
            " sensitivities run over inputs only (name it in SYMDIFF for a symbolic derivative)\n" );
        if( !pODESLV->resolve_input_arg( vDiff[i], dDiff[i], err ) ) throw std::runtime_error( "FFODESLV ** " + err + "\n" );
      }
      for( size_t i=0; i<vRest.size(); ++i ){
        once( vRest[i].input );
        cRest[i] = cst_index( vRest[i].input );
        if( cRest[i] >= 0 ){                                   // a constant: exactly one variable
          if( vRest[i].gen ) dRest[i].assign( 1, vRest[i].gen( FFModel::DofIndex() ) );
          else               dRest[i] = vRest[i].dofs;
          if( dRest[i].size() != 1 )
            throw std::runtime_error( "FFODESLV ** constant " + vRest[i].input.name() + " takes exactly one variable\n" );
        }
        else if( !pODESLV->resolve_input_arg( vRest[i], dRest[i], err ) ) throw std::runtime_error( "FFODESLV ** " + err + "\n" );
      }
      // completeness: every declared input (not fixed) and every constant, in exactly one map
      std::string missing;
      for( auto const& [w,dom] : pODESLV->var_declared_input() ){
        if( pODESLV->fixed_input( w ) ) continue;
        bool in = false; for( auto const& u : seen ) if( u.id().second == w.id().second ){ in = true; break; }
        if( !in ) missing += " " + w.name();
      }
      for( auto const& c : vC ){
        bool in = false; for( auto const& u : seen ) if( u.id().second == c.id().second ){ in = true; break; }
        if( !in ) missing += " " + c.name();
      }
      for( auto const& u : seen )
        if( !is_input( u ) && cst_index( u ) < 0 )
          throw std::runtime_error( "FFODESLV ** " + u.name() + " is neither a declared input nor a constant of the model\n" );
      if( !missing.empty() )
        throw std::runtime_error( "FFODESLV ** every declared input and constant must be mapped (map 1 or map 2) so its"
          " value can propagate through the DAG; missing:" + missing + "\n" );
      // the registry is map 1
      saved.clear();
      for( auto const& [u,spec] : pODESLV->controls() ) saved.push_back( u );
      pODESLV->clear_controls();
      for( auto const& a : vDiff ) pODESLV->register_control( a.input );
      size_t const nsen = pODESLV->sensitivity_index().size();
      if( nsen != pODESLV->n_control_dof() ){
        _restore_controls( pODESLV, saved );
        throw std::runtime_error( "FFODESLV ** map 1 could not be resolved to parameters of the extracted model: "
          + pODESLV->extract_error() + "\n" );
      }
      // op inputs: [ map-1 DOFs, control order | the other parameters, parameter order ]
      vPar.assign( pODESLV->np(), FFVar() );
      for( size_t i=0; i<vDiff.size(); ++i ){
        auto const b = pODESLV->control_block( vDiff[i].input );
        for( size_t k=0; k<b.ndof; ++k ) vPar[ b.offset+k ] = dDiff[i][k];
      }
      std::vector<bool> isdir( pODESLV->np(), false );
      for( size_t p : pODESLV->sensitivity_index() ) isdir[p] = true;
      std::vector<size_t> posRest( pODESLV->np(), 0 );
      for( size_t p=0, j=0; p<pODESLV->np(); ++p ) if( !isdir[p] ) posRest[p] = j++;
      for( size_t i=0; i<vRest.size(); ++i ){
        if( cRest[i] >= 0 ) continue;
        auto const pidx = pODESLV->parameter_index( vRest[i].input );
        for( size_t k=0; k<pidx.size() && k<dRest[i].size(); ++k ) vPar[ nsen + posRest[ pidx[k] ] ] = dRest[i][k];
      }
      vCst.assign( vC.size(), FFVar() );
      for( size_t i=0; i<vRest.size(); ++i ) if( cRest[i] >= 0 ) vCst[ cRest[i] ] = dRest[i][0];
    }

  static void _restore_controls
    ( SOLVER* pODESLV, std::vector<FFVar> const& saved )
    { pODESLV->clear_controls();  for( auto const& u : saved ) pODESLV->register_control( u ); }

  //! @brief Whether a derivative with @p np parameters and @p nf functions uses ADJOINT sensitivities (options.GRADIENT;
  //! AUTO: np > NP2NF * nf).  The single rule of both FFDE<SOLVER> and FFGradDE<SOLVER>, read from the options of the
  //! home at each evaluation.
  bool _use_adjoint
    ( size_t const np, size_t const nf )
    const
    { return options.GRADIENT == ADJOINT || ( options.GRADIENT == AUTO && (double)np > options.NP2NF * (double)nf ); }
};

//! @brief C++ class defining IVP in parametric ODEs as external DAG operations in MC++.
////////////////////////////////////////////////////////////////////////
//! mc::FFDE<SOLVER> is a C++ class for defining an IVP in parametric ODEs as
//! external DAG operations in MC++.  After an insertion, the handle gives the solver of the
//! operation in the DAG (pSolver(): the copy under COPY) and its options (options: SYMDIFF,
//! GRADIENT, NP2NF), which may be changed there -- see mc::FFBaseDE and mc::FFHOME.
////////////////////////////////////////////////////////////////////////
template <class SOLVER>
class FFDE
: public FFBaseDE<SOLVER>
{

 public:
  //! @brief This instantiation's base, so a consumer can name it without the template argument.
  using FFBaseDE_t = FFBaseDE<SOLVER>;

 protected:
  // dependent base: these are not visible unqualified in a derived TEMPLATE
 public:
  using FFOp::data;       // FFOp's, PUBLIC there -- a using in a protected block would narrow it,
  using FFOp::owndata;    // and MC++ reads Op.data from outside
  using FFBaseDE<SOLVER>::options;   // those of the home of the solver in the DAG (mc::FFHOME): Op.options.GRADIENT
  using FFBaseDE<SOLVER>::pSolver;
  using typename FFBaseDE<SOLVER>::t_Home;
 protected:
  using FFBaseDE<SOLVER>::_bind_maps;
  using FFBaseDE<SOLVER>::_check_directions;
  using FFBaseDE<SOLVER>::_dfdp;
  using FFBaseDE<SOLVER>::_insert;
  using FFBaseDE<SOLVER>::_nDir;
  using FFBaseDE<SOLVER>::_param_of_input;
  using FFBaseDE<SOLVER>::_params;
  using FFBaseDE<SOLVER>::_record;
  using FFBaseDE<SOLVER>::_restore_controls;
  using FFBaseDE<SOLVER>::_use_adjoint;
  using FFBaseDE<SOLVER>::_nCst;
  using FFBaseDE<SOLVER>::_nPar;
  using FFBaseDE<SOLVER>::_name;
  using FFBaseDE<SOLVER>::_ndxRec;
  using FFBaseDE<SOLVER>::_ndxRest;
  using FFBaseDE<SOLVER>::_ptrObj;

 public:

public:

  //! @brief The copy policy of the solver (SHALLOW, COPY, TRANSFER): FFBaseDE<SOLVER>::POLICY_TYPE
  using typename FFBaseDE<SOLVER>::POLICY_TYPE;
  using FFBaseDE<SOLVER>::SHALLOW;
  using FFBaseDE<SOLVER>::COPY;
  using FFBaseDE<SOLVER>::TRANSFER;

  // Default constructor
  FFDE
    ()
    : FFBaseDE<SOLVER>()
    {}

  // Destructor
  virtual ~FFDE
    ()
    {}

  //! @brief Bind the two maps, insert the op (via _set), and -- for COPY -- restore the caller's registry.
  FFVar** _embed
    ( std::vector<FFModel::InputArg> const& vDiff, std::vector<FFModel::InputArg> const& vRest,
      SOLVER* pODESLV, int policy, std::string const& name );

  //! @brief TWO-MAP form.  @p vDiff (map 1) lists the inputs the NUMERICAL gradient is taken w.r.t.: it RESETS the
  //! solver's control registry to exactly these.  @p vRest (map 2) lists every other declared input and every
  //! constant: their values pass through the DAG, with ZERO numerical-derivative columns by contract.  Each entry
  //! is a flat vector in input_dofs() order or a generator called per DofIndex; a constant takes one variable.
  //! Every declared input (except a fixed one) and every constant must appear in exactly one map.  SYMDIFF may
  //! name any op input or constant for a SYMBOLIC derivative.  COPY leaves the caller's registry as it was;
  //! SHALLOW and TRANSFER keep the new one.  Returns the nf outputs.  After the call, pSolver() is the solver of the
  //! operation in the DAG -- the copy under COPY -- and options are those of its operations there.
  std::vector<FFVar> operator()
    ( std::vector<FFModel::InputArg> const& vDiff, std::vector<FFModel::InputArg> const& vRest,
      SOLVER* pODESLV, int policy=COPY, std::string const& name="" )
    {
      FFVar** ppRes = _embed( vDiff, vRest, pODESLV, policy, name );
      std::vector<FFVar> vRes( pODESLV->nf() );
      for( size_t i=0; i<vRes.size(); ++i ) vRes[i] = *ppRes[i];
      return vRes;
    }

  //! @brief TWO-MAP form, output @p idep only.
  FFVar& operator()
    ( unsigned const idep, std::vector<FFModel::InputArg> const& vDiff, std::vector<FFModel::InputArg> const& vRest,
      SOLVER* pODESLV, int policy=COPY, std::string const& name="" )
    {
      FFVar** ppRes = _embed( vDiff, vRest, pODESLV, policy, name );
      if( idep >= pODESLV->nf() ) throw std::runtime_error( "FFODESLV ** output index out of range\n" );
      return *ppRes[idep];
    }

  //! @brief ONE-MAP form: every declared input is differentiated and the model has no constant -- the two-map
  //! form with an empty map 2, refused (naming what is missing) otherwise.
  std::vector<FFVar> operator()
    ( std::vector<FFModel::InputArg> const& vDiff, SOLVER* pODESLV, int policy=COPY,
      std::string const& name="" )
    { return (*this)( vDiff, std::vector<FFModel::InputArg>(), pODESLV, policy, name ); }

  //! @brief ONE-MAP form, output @p idep only.
  FFVar& operator()
    ( unsigned const idep, std::vector<FFModel::InputArg> const& vDiff, SOLVER* pODESLV,
      int policy=COPY, std::string const& name="" )
    { return (*this)( idep, vDiff, std::vector<FFModel::InputArg>(), pODESLV, policy, name ); }

  // Evaluation overloads
  virtual void feval
    ( std::type_info const& idU, unsigned const nRes, void* vRes, unsigned const nVar,
      void const* vVar, unsigned const* mVar )
    const
    {
      if( mc::same_type( idU, typeid( FFVar ) ) )
        return eval( nRes, static_cast<FFVar*>(vRes), nVar, static_cast<FFVar const*>(vVar), mVar );
      else if( mc::same_type( idU, typeid( FADType<FFVar> ) ) )
        return eval( nRes, static_cast<FADType<FFVar>*>(vRes), nVar, static_cast<FADType<FFVar> const*>(vVar), mVar );
      else if( mc::same_type( idU, typeid( FFDep ) ) )
        return eval( nRes, static_cast<FFDep*>(vRes), nVar, static_cast<FFDep const*>(vVar), mVar );
      else if( mc::same_type( idU, typeid( double ) ) )
        return eval( nRes, static_cast<double*>(vRes), nVar, static_cast<double const*>(vVar), mVar );
      else if( mc::same_type( idU, typeid( FADType<double> ) ) )
        return eval( nRes, static_cast<FADType<double>*>(vRes), nVar, static_cast<FADType<double> const*>(vVar), mVar );
      else if( mc::same_type( idU, typeid( SLiftVar ) ) )
        return eval( nRes, static_cast<SLiftVar*>(vRes), nVar, static_cast<SLiftVar const*>(vVar), mVar );
      else if( mc::same_type( idU, typeid( FFExpr ) ) )
        return eval( nRes, static_cast<FFExpr*>(vRes), nVar, static_cast<FFExpr const*>(vVar), mVar );

      throw std::runtime_error( "FFODESLV::feval ** No evaluation method for type"+std::string(idU.name())+"\n" );
    }

  void eval
    ( unsigned const nRes, double* vRes, unsigned const nVar, double const* vVar, unsigned const* mVar )
    const;

  void eval
    ( unsigned const nRes, FADType<double>* vRes, unsigned const nVar, FADType<double> const* vVar,
      unsigned const* mVar )
    const;

  void eval
    ( unsigned const nRes, FFVar* vRes, unsigned const nVar, FFVar const* vVar, unsigned const* mVar )
    const;

  void eval
    ( unsigned const nRes, FFDep* vRes, unsigned const nVar, FFDep const* vVar, unsigned const* mVar )
    const;

  void eval
    ( unsigned const nRes, FADType<FFVar>* vRes, unsigned const nVar, FADType<FFVar> const* vVar,
      unsigned const* mVar )
    const;

  void eval
    ( unsigned const nRes, SLiftVar* vRes, unsigned const nVar, SLiftVar const* vVar, unsigned const* mVar )
    const;

  void eval
    ( unsigned const nRes, FFExpr* vRes, unsigned const nVar, FFExpr const* vVar, unsigned const* mVar )
    const;

  // Derivatives
  void deriv
    ( unsigned const nRes, FFVar const* vRes, unsigned const nVar, FFVar const* vVar, FFVar** vDer )
    const;

  // Ordering in the DAG: FFBaseDE::lt (home of the solver, differentiated set -- not the output index)

  // Properties
  std::string name
    ()
    const
    { std::ostringstream oss;
      if( !_name.empty() ) oss << _name;
      else                  oss << _ptrObj;
      return std::string( SOLVER::FFTAG ) + "[" + oss.str() + "]"; }

  //! @brief Return whether or not operation is commutative
  bool commutative
    ()
    const
    { return false; }

protected:

  //! @brief Checks of an insertion on @p pODESLV, shared by the two forms of _set
  static void _check_set
    ( unsigned const nPar, SOLVER const* pODESLV, bool const named )
    {
      // The op's inputs are every parameter, laid out [ directions (the registry) | the other parameters ];
      // the positional form (named=false) means parameter order, so it needs NO control registered.
      if( !pODESLV ) throw std::runtime_error( "FFODESLV ** Null pointer to ODE solver\n" );
      if( nPar != pODESLV->np() )
        throw std::runtime_error( "FFODESLV ** the operation must receive all " + std::to_string( pODESLV->np() )
          + " parameters of the solver, " + std::to_string( nPar ) + " given\n" );
      if( !named && pODESLV->sensitivity_index().size() != pODESLV->np() )
        throw std::runtime_error( "FFODESLV ** the solver has registered controls, so its inputs are not in parameter order:"
          " use the two-map form, which sets the registered controls from map 1\n" );
    }

  //! @brief Insert the operation on the operands, once this handle has the home of its solver
  FFVar** _insert_set
    ( unsigned const nPar, FFVar const* pPar, unsigned const nCst, FFVar const* pCst, std::string const& name )
    {
      _nPar = nPar;
      _nCst = nCst;
      _name = name;
      _record( _ptrObj );
      this->owndata = false;
      size_t const nFun = _ptrObj->nf();
      return ( pCst? this->insert_external_operation( *this, nFun, nPar, pPar, nCst, pCst ):
                     this->insert_external_operation( *this, nFun, nPar, pPar ) );
    }

  //! @brief Set the operation on the solver @p pODESLV: the home of the solver in the DAG of the operands is made on
  //! its first insertion there -- with a copy (@p policy > 0), the solver itself (0), or the solver itself, deleted
  //! with the home (< 0) -- and found again afterwards (mc::FFHOME::_attach): under COPY by the stamp of the solver
  //! (BASE_DE::uid: its model and its registered controls), otherwise by its address.
  FFVar** _set
    ( unsigned const nPar, FFVar const* pPar, unsigned const nCst, FFVar const* pCst,
      SOLVER* pODESLV, int policy, std::string const& name,
      bool const named=false )
    {
#ifdef CRONOS__FFODESLV_CHECK
      assert( pODESLV && ( !pCst || nCst == pODESLV->var_constant().size() ) );
#endif
      _check_set( nPar, pODESLV, named );
      FFBase* dag = t_Home::_dag_of( nPar, pPar );
      if( !dag && pCst ) dag = t_Home::_dag_of( nCst, pCst );
      this->_attach( dag, pODESLV, policy );
      FFVar** ppRes = _insert_set( nPar, pPar, nCst, pCst, name );
#ifdef CRONOS__FFODESLV_TRACE
      std::cerr << "ODE operation address: " << this << std::endl;
      std::cerr << "ODE address in DAG: " << _ptrObj << std::endl;
#endif
      return ppRes;
    }

  //! @brief Set the operation on @p pODESLV, a solver made from the solver of @p parent -- its forward-differentiated
  //! model -- and deleted with its home: in the DAG of the parent, with its options, and keeping its home alive
  //! (mc::FFHOME::_attach_derived).
  FFVar** _set
    ( unsigned const nPar, FFVar const* pPar, unsigned const nCst, FFVar const* pCst,
      FFBaseDE<SOLVER> const& parent, SOLVER* pODESLV, std::string const& name )
    {
      _check_set( nPar, pODESLV, true );
      this->_attach_derived( parent, pODESLV );
      return _insert_set( nPar, pPar, nCst, pCst, name );
    }
};

//! @brief C++ class defining gradient of IVP in parametric ODEs as external DAG operations in MC++.
////////////////////////////////////////////////////////////////////////
//! mc::FFGradDE<SOLVER> is a C++ class for defining the gradient of an IVP
//! in parametric ODEs as external DAG operations in MC++.
////////////////////////////////////////////////////////////////////////
template <class SOLVER>
class FFGradDE
: public FFBaseDE<SOLVER>
{

 public:
  //! @brief This instantiation's base, so a consumer can name it without the template argument.
  using FFBaseDE_t = FFBaseDE<SOLVER>;

 protected:
  // dependent base: these are not visible unqualified in a derived TEMPLATE
 public:
  using FFOp::data;       // FFOp's, PUBLIC there -- a using in a protected block would narrow it,
  using FFOp::owndata;    // and MC++ reads Op.data from outside
  using FFBaseDE<SOLVER>::options;   // those of the home of the solver in the DAG (mc::FFHOME): Op.options.GRADIENT
  using FFBaseDE<SOLVER>::pSolver;
  using typename FFBaseDE<SOLVER>::t_Home;
 protected:
  using FFBaseDE<SOLVER>::_bind_maps;
  using FFBaseDE<SOLVER>::_check_directions;
  using FFBaseDE<SOLVER>::_dfdp;
  using FFBaseDE<SOLVER>::_insert;
  using FFBaseDE<SOLVER>::_nDir;
  using FFBaseDE<SOLVER>::_param_of_input;
  using FFBaseDE<SOLVER>::_params;
  using FFBaseDE<SOLVER>::_record;
  using FFBaseDE<SOLVER>::_restore_controls;
  using FFBaseDE<SOLVER>::_use_adjoint;
  using FFBaseDE<SOLVER>::_nCst;
  using FFBaseDE<SOLVER>::_nPar;
  using FFBaseDE<SOLVER>::_name;
  using FFBaseDE<SOLVER>::_ndxRec;
  using FFBaseDE<SOLVER>::_ndxRest;
  using FFBaseDE<SOLVER>::_ptrObj;

 public:
  friend class FFDE<SOLVER>;

public:

  // Constructors
  FFGradDE
    ()
    : FFBaseDE<SOLVER>()
    {}

  // Destructor
  virtual ~FFGradDE
    ()
    {}

  // No public call operator: FFGradDE<SOLVER> is built by FFDE<SOLVER>::deriv / eval( FADType<FFVar> ) through _set(),
  // with the same op-input layout as the FFDE<SOLVER> it differentiates.

  // Evaluation overloads
  virtual void feval
    ( std::type_info const& idU, unsigned const nRes, void* vRes, unsigned const nVar,
      void const* vVar, unsigned const* mVar )
    const
    {
      if( mc::same_type( idU, typeid( FFVar ) ) )
        return eval( nRes, static_cast<FFVar*>(vRes), nVar, static_cast<FFVar const*>(vVar), mVar );
      else if( mc::same_type( idU, typeid( FFDep ) ) )
        return eval( nRes, static_cast<FFDep*>(vRes), nVar, static_cast<FFDep const*>(vVar), mVar );
      else if( mc::same_type( idU, typeid( double ) ) )
        return eval( nRes, static_cast<double*>(vRes), nVar, static_cast<double const*>(vVar), mVar );
      else if( mc::same_type( idU, typeid( SLiftVar ) ) )
        return eval( nRes, static_cast<SLiftVar*>(vRes), nVar, static_cast<SLiftVar const*>(vVar), mVar );
      else if( mc::same_type( idU, typeid( FFExpr ) ) )
        return eval( nRes, static_cast<FFExpr*>(vRes), nVar, static_cast<FFExpr const*>(vVar), mVar );

      throw std::runtime_error( "FFGradDE<SOLVER>::feval ** No evaluation method for type"+std::string(idU.name())+"\n" );
    }

  void eval
    ( unsigned const nRes, double* vRes, unsigned const nVar, double const* vVar, unsigned const* mVar )
    const;

  void eval
    ( unsigned const nRes, FFVar* vRes, unsigned const nVar, FFVar const* vVar, unsigned const* mVar )
    const;

  void eval
    ( unsigned const nRes, FFDep* vRes, unsigned const nVar, FFDep const* vVar, unsigned const* mVar )
    const;

  void eval
    ( unsigned const nRes, SLiftVar* vRes, unsigned const nVar, SLiftVar const* vVar, unsigned const* mVar )
    const;

  void eval
    ( unsigned const nRes, FFExpr* vRes, unsigned const nVar, FFExpr const* vVar, unsigned const* mVar )
    const;

  // Ordering in the DAG: FFBaseDE::lt (home of the solver, differentiated set -- not the output index)

  // Properties
  std::string name
    ()
    const
    { std::ostringstream oss;
      if( !_name.empty() ) oss << _name;
      else                  oss << _ptrObj;
      return "GRAD_" + std::string( SOLVER::FFTAG ) + "[" + oss.str() + "]"; }

  //! @brief Return whether or not operation is commutative
  bool commutative
    ()
    const
    { return false; }

protected:

  //! @brief Set the gradient of the operation @p parent on the same operands: it shares the home of its solver in
  //! the DAG (mc::FFHOME::_join) -- the same solver, the same options -- and has its layout of the operands.
  FFVar** _set
    ( unsigned const nPar, FFVar const* pPar, unsigned const nCst, FFVar const* pCst,
      FFBaseDE<SOLVER> const& parent )
    {
      this->_join_layout( parent );
      this->owndata = false;
      size_t const nFun = _ptrObj->nf(), nDir = _nDir();   // the gradient w.r.t. map 1 only
      return ( nCst? this->insert_external_operation( *this, nFun*nDir, nPar, pPar, nCst, pCst ):
                     this->insert_external_operation( *this, nFun*nDir, nPar, pPar ) );
    }
};

template <class SOLVER>
inline FFVar**
FFDE<SOLVER>::_embed
( std::vector<FFModel::InputArg> const& vDiff, std::vector<FFModel::InputArg> const& vRest,
  SOLVER* pODESLV, int policy, std::string const& name )
{
  std::vector<FFVar> saved, vPar, vCst;
  _bind_maps( vDiff, vRest, pODESLV, saved, vPar, vCst );
  FFVar** ppRes = vCst.empty()? _set( vPar.size(), vPar.data(), 0, nullptr, pODESLV, policy, name, true )
                              : _set( vPar.size(), vPar.data(), vCst.size(), vCst.data(), pODESLV, policy, name, true );
  if( policy > 0 ) _restore_controls( pODESLV, saved );     // the op's copy keeps the registry
  return ppRes;
}

template <class SOLVER>
inline void
FFDE<SOLVER>::eval
( unsigned const nRes, FFVar* vRes, unsigned const nVar, FFVar const* vVar,
  unsigned const* mVar )
const
{
#ifdef CRONOS__FFODESLV_TRACE
  std::cout << "FFODESLV::eval: FFVar\n";
  std::cerr << "ODE operation address: " << this << std::endl;
  std::cerr << "ODE address in DAG: " << _ptrObj << std::endl;
#endif
#ifdef CRONOS__FFODESLV_CHECK
  assert( _ptrObj && nRes == _ptrObj->nf() && nVar == _nPar+_nCst );
#endif

  FFVar** ppRes = _insert( *this, nRes, nVar, vVar );   // in this DAG, or with the home of the solver in another
  for( unsigned j=0; j<nRes; ++j )
    vRes[j] = *(ppRes[j]);
}

template <class SOLVER>
inline void
FFDE<SOLVER>::eval
( unsigned const nRes, FFDep* vRes, unsigned const nVar, FFDep const* vVar,
  unsigned const* mVar )
const
{
#ifdef CRONOS__FFODESLV_TRACE
  std::cout << "FFODESLV::eval: FFDep\n";
#endif
#ifdef CRONOS__FFODESLV_CHECK
  assert( _ptrObj && nRes == _ptrObj->nf() && nVar == _nPar+_nCst );
#endif

  vRes[0] = 0;
  for( unsigned i=0; i<nVar; ++i ) vRes[0] += vVar[i];
  vRes[0].update( FFDep::TYPE::N );
  for( unsigned j=1; j<nRes; ++j ) vRes[j] = vRes[0];
}

template <class SOLVER>
inline void
FFDE<SOLVER>::eval
( unsigned const nRes, FFExpr* vRes, unsigned const nVar, FFExpr const* vVar,
  unsigned const* mVar )
const
{
#ifdef CRONOS__FFODESLV_TRACE
  std::cout << "FFODESLV::eval: FFExpr\n";
#endif
#ifdef CRONOS__FFODESLV_CHECK
  assert( _ptrObj && nVar == _nPar+_nCst && nRes == _ptrObj->nf() );
#endif

  switch( FFExpr::options.LANG ){
   case FFExpr::Options::DAG:
    for( unsigned j=0; j<nRes; ++j ){
      std::ostringstream os; os << name() << "[" << j << "]";
      vRes[j] = FFExpr::compose( os.str(), nVar, vVar );
    }
    break;
   case FFExpr::Options::GAMS:
   default:
    throw typename FFExpr::Exceptions( FFExpr::Exceptions::UNDEF );
  }
}

template <class SOLVER>
inline void
FFDE<SOLVER>::eval
( unsigned const nRes, double* vRes, unsigned const nVar, double const* vVar,
  unsigned const* mVar )
const
{
#ifdef CRONOS__FFODESLV_TRACE
  std::cerr << "FFODESLV::eval: double w/ ODE address " << _ptrObj << std::endl;
  for( unsigned i=0; i<nVar; ++i ) std::cout << "vVar[" << i << "] = " << vVar[i] << std::endl;
#endif
#ifdef CRONOS__FFODESLV_CHECK
  assert( _ptrObj && nRes == _ptrObj->nf() && nVar == _nPar+_nCst );
#endif

  _check_directions();
  std::vector<double> P;  _params( vVar, P );
  if( _ptrObj->solve( P.data(), _nCst? vVar+_nPar: nullptr ) != SOLVER::NORMAL ){
    //for( unsigned i=0; i<nVar; ++i ) std::cout << "vVar[" << i << "] = " << vVar[i] << std::endl;
    throw std::runtime_error( "FFODESLV::eval double ** State integration failure\n" );
  }

  for( unsigned i=0; i<nRes; ++i )
    vRes[i] = _ptrObj->val_function()[i];
}

template <class SOLVER>
inline void
FFDE<SOLVER>::eval
( unsigned const nRes, FADType<double>* vRes, unsigned const nVar, FADType<double> const* vVar,
  unsigned const* mVar )
const
{
#ifdef CRONOS__FFODESLV_TRACE
  std::cout << "FFODESLV::eval: FADType<double>\n";
#endif
#ifdef CRONOS__FFODESLV_CHECK
  assert( _ptrObj && nRes == _ptrObj->nf() && nVar == _nPar+_nCst );
#endif

  std::vector<double> vVarVal( nVar );
  for( unsigned i=0; i<nVar; ++i ) vVarVal[i] = vVar[i].val();
  _check_directions();
  std::vector<double> P;  _params( vVarVal.data(), P );
  if( !_use_adjoint( _nPar, nRes ) ){
    if( _ptrObj->solve_fsens( P.data(), _nCst? vVarVal.data()+_nPar: nullptr ) != SOLVER::NORMAL )
      throw std::runtime_error( "FFODESLV::eval FADType<double> ** Forward sensitivity integration failure\n" );
  }
  else{
    if( _ptrObj->solve_asens( P.data(), _nCst? vVarVal.data()+_nPar: nullptr ) != SOLVER::NORMAL )
      throw std::runtime_error( "FFODESLV::eval FADType<double> ** Adjoint sensitivity integration failure\n" );
  }

  for( unsigned k=0; k<nRes; ++k ){
    vRes[k] = _ptrObj->val_function()[k];
    for( unsigned i=0; i<_nPar; ++i )
      vRes[k].setDepend( vVar[i] );
    for( unsigned j=0; j<vRes[k].size(); ++j ){
      vRes[k][j] = 0.;
      for( unsigned i=0; i<_nDir(); ++i ){              // map 2 and constants: zero by contract
        if( vVar[i][j] == 0. ) continue;
        vRes[k][j] += _dfdp( i, k ) * vVar[i][j];
      }
    }
  }
}

template <class SOLVER>
inline void
FFDE<SOLVER>::eval
( unsigned const nRes, FADType<FFVar>* vRes, unsigned const nVar, FADType<FFVar> const* vVar,
  unsigned const* mVar )
const
{
#ifdef CRONOS__FFODESLV_TRACE
  std::cout << "FFODESLV::eval: FADType<FFVar>\n";
#endif
#ifdef CRONOS__FFODESLV_CHECK
  assert( _ptrObj && nRes == _ptrObj->nf() && nVar >= _ptrObj->np() );
#endif

  std::vector<FFVar> vVarVal( nVar );
  for( unsigned i=0; i<nVar; ++i )
    vVarVal[i] = vVar[i].val();
  FFVar const*const* vResVal = _insert( *this, nRes, nVar, vVarVal.data() );

  if( options.SYMDIFF.empty() ){
    FFGradDE<SOLVER> ResDer;
    // the gradient operation shares the home of this one: the same solver in the DAG, the same options
    FFVar const*const* vResDer = ResDer._set( _nPar, vVarVal.data(), _nCst, vVarVal.data()+_nPar, *this );
    for( unsigned k=0; k<nRes; ++k ){
      vRes[k] = *vResVal[k];
      for( unsigned i=0; i<_nPar; ++i )
        vRes[k].setDepend( vVar[i] );
      for( unsigned j=0; j<vRes[k].size(); ++j ){
        vRes[k][j] = 0.;
        for( unsigned i=0; i<_nPar; ++i ){
          if( vVar[i][j].cst() && vVar[i][j].num().val() == 0. ) continue;
          vRes[k][j] += *vResDer[k+nRes*i] * vVar[i][j];
        }
      }
    }
  }

  else{
    // Match DAG variables to IVP parameters
    std::vector<FFVar> vPar;
    vPar.reserve( options.SYMDIFF.size() );
    std::vector<unsigned> ndxPar;
    ndxPar.reserve( options.SYMDIFF.size() );
    for( auto const& dVar : options.SYMDIFF ){
      for( unsigned i=0; i<nVar; ++i ){
        if( dVar.id() != vVarVal[i].id() ) continue;
#ifdef CRONOS__FFODESLV_CHECK
        std::cout << "Sensitivity parameter #" << i << ": " << dVar << std::endl;
#endif
        vPar.push_back( i<_nPar? _ptrObj->var_parameter()[ _param_of_input( i ) ]: _ptrObj->var_constant()[i-_nPar] );
        ndxPar.push_back( i );
        break;
      }
    }

    FFDE<SOLVER> ResDer;
    // fdiff refuses a model it cannot differentiate (an expression with no derivative, say): its reason, not a null product
    std::string whyd;
    auto pODESLVSEN = _ptrObj->fdiff( vPar.size(), vPar.data(), whyd );
    if( !pODESLVSEN )
      throw std::runtime_error( "FFODESLV ** SYMDIFF: the model cannot be forward-differentiated: " + whyd + "\n" );
    if( !pODESLVSEN->setup() ){
      std::string const why = pODESLVSEN->extract_error();  delete pODESLVSEN;
      throw std::runtime_error( "FFODESLV ** SYMDIFF: the forward-differentiated model failed to set up: " + why + "\n" );
    }
    // the product has exactly the original parameters; give it the original's registry so its op takes the
    // same inputs, in the same order, with the same baseline
    for( auto const& [u,spec] : _ptrObj->controls() ) pODESLVSEN->register_control( u );
    FFVar const*const* vResDer = ResDer._set( _nPar, vVarVal.data(), _nCst, vVarVal.data()+_nPar, *this, pODESLVSEN, _name ); // the product: a home of its own, derived from this one's, which owns it
    for( unsigned k=0; k<nRes; ++k ){
      vRes[k] = *vResVal[k];
      for( unsigned ii=0; ii<ndxPar.size(); ++ii )
        vRes[k].setDepend( vVar[ndxPar[ii]] );
      for( unsigned j=0; j<vRes[k].size(); ++j ){
        vRes[k][j] = 0.;
        for( unsigned ii=0; ii<ndxPar.size(); ++ii ){
          if( vVar[ndxPar[ii]][j].cst() && vVar[ndxPar[ii]][j].num().val() == 0. ) continue;
          vRes[k][j] += *vResDer[k+nRes*ii] * vVar[ndxPar[ii]][j];
        }
      }
    }
  }
}

template <class SOLVER>
inline void
FFDE<SOLVER>::deriv
( unsigned const nRes, FFVar const* vRes, unsigned const nVar, FFVar const* vVar, FFVar** vDer )
const
{
#ifdef CRONOS__FFODESLV_TRACE
  std::cout << "FFODESLV::deriv\n";
#endif
#ifdef CRONOS__FFODESLV_CHECK
  assert( _ptrObj && nRes == _ptrObj->nf() && nVar == _nPar+_nCst );
#endif

  if( options.SYMDIFF.empty() ){
    FFGradDE<SOLVER> ResDer;
    // the gradient operation shares the home of this one: the same solver in the DAG, the same options
    FFVar const*const* vResDer = ResDer._set( _nPar, vVar, _nCst, vVar+_nPar, *this );
    for( unsigned k=0; k<nRes; ++k )
      for( unsigned i=0; i<nVar; ++i )
        vDer[k][i] = i<_nDir()? *vResDer[k+nRes*i]: 0;    // map 2 and constants: zero by contract
  }

  else{
    // Match DAG variables to IVP parameters
    std::vector<FFVar> vPar; 
    vPar.reserve( options.SYMDIFF.size() );
    std::vector<unsigned> ndxPar; 
    ndxPar.reserve( options.SYMDIFF.size() );
    for( auto const& dVar : options.SYMDIFF ){
      for( unsigned i=0; i<nVar; ++i ){
        if( dVar.id() != vVar[i].id() ) continue;
#ifdef CRONOS__FFODESLV_CHECK
        std::cout << "Sensitivity parameter #" << i << ": " << dVar << std::endl;
#endif
        vPar.push_back( i<_nPar? _ptrObj->var_parameter()[ _param_of_input( i ) ]: _ptrObj->var_constant()[i-_nPar] );
        ndxPar.push_back( i );
        break;
      }
    }

    FFDE<SOLVER> ResDer;
    // fdiff refuses a model it cannot differentiate (an expression with no derivative, say): its reason, not a null product
    std::string whyd;
    auto pODESLVSEN = _ptrObj->fdiff( vPar.size(), vPar.data(), whyd );
    if( !pODESLVSEN )
      throw std::runtime_error( "FFODESLV ** SYMDIFF: the model cannot be forward-differentiated: " + whyd + "\n" );
    if( !pODESLVSEN->setup() ){
      std::string const why = pODESLVSEN->extract_error();  delete pODESLVSEN;
      throw std::runtime_error( "FFODESLV ** SYMDIFF: the forward-differentiated model failed to set up: " + why + "\n" );
    }
    // the product has exactly the original parameters; give it the original's registry so its op takes the
    // same inputs, in the same order, with the same baseline
    for( auto const& [u,spec] : _ptrObj->controls() ) pODESLVSEN->register_control( u );
    FFVar const*const* vResDer = ResDer._set( _nPar, vVar, _nCst, vVar+_nPar, *this, pODESLVSEN, _name ); // the product: a home of its own, derived from this one's, which owns it
    for( unsigned k=0; k<nRes; ++k ){
      for( unsigned i=0; i<nVar; ++i )
        vDer[k][i] = 0;
      for( unsigned ii=0; ii<ndxPar.size(); ++ii )
        vDer[k][ndxPar[ii]] = *vResDer[k+nRes*ii];
    }
  }
}

template <class SOLVER>
inline void
FFDE<SOLVER>::eval
( unsigned const nRes, SLiftVar* vRes, unsigned const nVar, SLiftVar const* vVar,
  unsigned const* mVar )
const
{
#ifdef CRONOS__FFODESLV_TRACE
  std::cout << "FFODESLV::eval: SLiftVar\n";
#endif
#ifdef CRONOS__FFODESLV_CHECK
  assert( _ptrObj && nRes == _ptrObj->nf() && nVar == _nPar+_nCst );
#endif

  vVar->env()->lift( nRes, vRes, nVar, vVar );
}

template <class SOLVER>
inline void
FFGradDE<SOLVER>::eval
( unsigned const nRes, FFVar* vRes, unsigned const nVar, FFVar const* vVar,
  unsigned const* mVar )
const
{
#ifdef CRONOS__FFODESLV_TRACE
  std::cout << "FFGradDE<SOLVER>::eval: FFVar\n";
#endif
#ifdef CRONOS__FFODESLV_CHECK
  assert( _ptrObj && nVar == _nPar+_nCst && nRes == _ptrObj->nf()*_nDir() );
#endif

  FFVar** ppRes = _insert( *this, nRes, nVar, vVar );   // in this DAG, or with the home of the solver in another
  for( unsigned j=0; j<nRes; ++j ) vRes[j] = *(ppRes[j]);
}

template <class SOLVER>
inline void
FFGradDE<SOLVER>::eval
( unsigned const nRes, FFDep* vRes, unsigned const nVar, FFDep const* vVar,
  unsigned const* mVar )
const
{
#ifdef CRONOS__FFODESLV_TRACE
  std::cout << "FFGradDE<SOLVER>::eval: FFDep\n";
#endif
#ifdef CRONOS__FFODESLV_CHECK
  assert( _ptrObj && nVar == _nPar+_nCst && nRes == _ptrObj->nf()*_nDir() );
#endif

  vRes[0] = 0;
  for( unsigned i=0; i<nVar; ++i ) vRes[0] += vVar[i];
  vRes[0].update( FFDep::TYPE::N );
  for( unsigned j=1; j<nRes; ++j ) vRes[j] = vRes[0];
}

template <class SOLVER>
inline void
FFGradDE<SOLVER>::eval
( unsigned const nRes, FFExpr* vRes, unsigned const nVar, FFExpr const* vVar,
  unsigned const* mVar )
const
{
#ifdef CRONOS__FFODESLV_TRACE
  std::cout << "FFGradDE<SOLVER>::eval: FFExpr\n";
#endif
#ifdef CRONOS__FFODESLV_CHECK
  assert( _ptrObj && nVar == _nPar+_nCst && nRes == _ptrObj->nf()*_nDir() );
#endif

  switch( FFExpr::options.LANG ){
   case FFExpr::Options::DAG:
    for( unsigned j=0; j<nRes; ++j ){
      std::ostringstream os; os << name() << "[" << j << "]";
      vRes[j] = FFExpr::compose( os.str(), nVar, vVar );
    }
    break;
   case FFExpr::Options::GAMS:
   default:
    throw typename FFExpr::Exceptions( FFExpr::Exceptions::UNDEF );
  }
}

template <class SOLVER>
inline void
FFGradDE<SOLVER>::eval
( unsigned const nRes, double* vRes, unsigned const nVar, double const* vVar,
  unsigned const* mVar )
const
{
#ifdef CRONOS__FFODESLV_TRACE
  std::cout << "FFGradDE<SOLVER>::eval: double\n";
#endif
#ifdef CRONOS__FFODESLV_CHECK
  assert( _ptrObj && nVar == _nPar+_nCst && nRes == _ptrObj->nf()*_nDir() );
#endif

  _check_directions();
  std::vector<double> P;  _params( vVar, P );
  if( !_use_adjoint( _nPar, _ptrObj->nf() ) ){
    if( _ptrObj->solve_fsens( P.data(), _nCst? vVar+_nPar: nullptr ) != SOLVER::NORMAL )
      throw std::runtime_error( "FFGradDE<SOLVER>::eval double ** Forward sensitivity integration failure\n" );
  }
  else{
    if( _ptrObj->solve_asens( P.data(), _nCst? vVar+_nPar: nullptr ) != SOLVER::NORMAL )
      throw std::runtime_error( "FFGradDE<SOLVER>::eval double ** Adjoint sensitivity integration failure\n" );
  }

  for( unsigned i=0, k=0; i<_nDir(); ++i )
    for( unsigned j=0; j<_ptrObj->nf(); ++j, ++k )
      vRes[k] = _dfdp( i, j );
}

template <class SOLVER>
inline void
FFGradDE<SOLVER>::eval
( unsigned const nRes, SLiftVar* vRes, unsigned const nVar, SLiftVar const* vVar,
  unsigned const* mVar )
const
{
#ifdef CRONOS__FFODESLV_TRACE
  std::cout << "FFGradDE<SOLVER>::eval: SLiftVar\n";
#endif
#ifdef CRONOS__FFODESLV_CHECK
  assert( _ptrObj && nVar == _nPar+_nCst && nRes == _ptrObj->nf()*_nDir() );
#endif

  vVar->env()->lift( nRes, vRes, nVar, vVar );
}

//! @brief The DAG operations, one instantiation per solver.  Everything above is shared; only the
//! solver type and its FFTAG differ, which is why FFDAESLV costs an alias rather than a file.
using FFODESLV     = FFDE<ODESLV_CVODES>;
using FFGradODESLV = FFGradDE<ODESLV_CVODES>;
using FFDAESLV     = FFDE<DAESLV_IDAS>;
using FFGradDAESLV = FFGradDE<DAESLV_IDAS>;

} // end namescape mc

#endif

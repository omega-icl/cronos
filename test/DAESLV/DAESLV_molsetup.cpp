// DAESLV_molsetup -- MoL phase 3 (P3e): OCFEMOL::setup on the heated rod and BZ.  The peel, the working model without
// t, the shared spatial layout and plan, the DOF audit; the semi-discrete shape asserted.  No integration yet.
#include <set>
#include <memory>
#include <iomanip>
#include <iostream>
#include <random>
#include "ffocfemol.hpp"
using namespace mc;
static int n_pass = 0, n_fail = 0;
static void check( std::string const& w, bool ok )
{ ok? ++n_pass: ++n_fail; std::cout << "    " << std::left << std::setw(66) << w << ( ok? "PASS": "FAIL" ) << "\n"; }

// The instrument of section M: an operation that counts how often it is asked its type (FFOp::sameid is virtual), and
// a model whose preflight (FFModel::_validate_model, protected: the check of the declared model that setup() runs
// first) can be run alone -- the rest of setup() would need the operation evaluated.
struct FFAsked
: public FFOp
{
  static size_t asked;
  FFAsked() : FFOp( EXTERN ) {}
  FFVar& operator()( std::vector<FFVar> const& v ) const
    { return *insert_external_operation( *this, 1, v.size(), v.data() )[0]; }
  bool sameid( std::type_info const& id ) const { ++asked; return FFOp::sameid( id ); }
  std::string name() const { return "ASKED"; }
  bool commutative() const { return false; }
};
size_t FFAsked::asked = 0;

struct Preflight
: public FFModel
{
  using FFModel::FFModel;
  bool run() { return _validate_model(); }
};

// n lumped states x_k(t); row k: x_k' + A( x_1 .. x_n ) = 0, A the counting operation -- every row reads all the states
// through ONE operation, as a row of a semi-discrete model reads them through the collocated residual.  Returns the
// preflight's verdict; asked: how often the operation was asked its type.
static bool preflight_rows( size_t const n, size_t& asked )
{
  FFGraph G; Preflight M; M.set( &G ); FFPartial OpP; FFAsked OpA;
  FFVar t = G.add_var( "t" );
  M.add_domain( t, FFDom( 0., 1., 1, FFDom::LGR, 2 ) );
  M.set_evolution_domain( t );
  std::vector<FFVar> x;
  for( size_t k = 0; k < n; ++k ){ x.push_back( G.add_var( "x" + std::to_string( k ) ) ); M.add_state( x.back(), {t} ); }
  FFVar const a = OpA( x );
  int const TI = FFDom::ALL - FFDom::LB;
  for( size_t k = 0; k < n; ++k ){
    M.add_equation( OpP( x[k], t ) + a, {t}, {TI},        FFModel::EqnOptions( FFModel::EqnRole::INTERIOR, 0 ) );
    M.add_equation( x[k] - 1.,          {t}, {FFDom::LB}, FFModel::EqnOptions( FFModel::EqnRole::INITIAL, 0 ) );
  }
  FFAsked::asked = 0;
  bool const ok = M.run();
  asked = FFAsked::asked;
  return ok;
}

// The Jacobian of Rc by compressed FAD against central differences of eval_residual at a random point: the largest
// absolute discrepancy over the pattern, and the largest entry OUTSIDE the pattern (a pattern that misses a
// dependency would show there).
static void check_jacobian( std::string const& tag, OCFEMOL& oc )
{
  auto const& S = oc.semi_discrete();
  std::mt19937 rng( 11 ); std::uniform_real_distribution<double> U( 0.2, 0.8 );
  std::vector<double> xc( S.n_states ), r0( S.n_rows ), rp( S.n_rows ), rm( S.n_rows ), rfad( S.n_rows );
  for( auto& v : xc ) v = U( rng );
  std::vector<size_t> ptr, col; std::vector<double> val;
  bool const ok = oc.deriv_residual( 0.37, xc.data(), rfad.data(), ptr, col, val, nullptr );
  check( tag + ": deriv_residual runs", ok );
  if( !ok ) return;
  oc.eval_residual( 0.37, xc.data(), r0.data() );
  double maxres = 0.; for( size_t r = 0; r < S.n_rows; ++r ) maxres = std::max( maxres, std::fabs( rfad[r] - r0[r] ) );
  check( tag + ": the FAD pass's residual equals eval_residual's", maxres < 1e-13 );
  double const h = 1e-6; double maxin = 0., maxout = 0.; size_t nnz = col.size();
  for( size_t c = 0; c < S.n_states; ++c ){
    std::vector<double> xp = xc, xm = xc; xp[c] += h; xm[c] -= h;
    oc.eval_residual( 0.37, xp.data(), rp.data() ); oc.eval_residual( 0.37, xm.data(), rm.data() );
    for( size_t r = 0; r < S.n_rows; ++r ){
      double const fd = ( rp[r] - rm[r] ) / ( 2.*h );
      double jac = 0.; bool inpat = false;
      for( size_t k = ptr[r]; k < ptr[r+1]; ++k ) if( col[k] == c ){ jac = val[k]; inpat = true; break; }
      if( inpat ) maxin = std::max( maxin, std::fabs( jac - fd ) ); else maxout = std::max( maxout, std::fabs( fd ) );
    }
  }
  std::cout << "      Jacobian: " << nnz << " nonzeros over " << S.n_rows << "x" << S.n_states << "; max |FAD-FD| in pattern "
            << std::scientific << std::setprecision(2) << maxin << ", max |FD| outside pattern " << maxout << std::defaultfloat << "\n";
  check( tag + ": FAD matches central differences on the pattern (< 1e-6)", maxin < 1e-6 );
  check( tag + ": nothing outside the pattern (< 1e-9)",                  maxout < 1e-9 );
}

// The INDEPENDENT check of Rc and Mc together: at a state the discretisation represents exactly, the semi-discrete
// right-hand side must equal the PDE's.  Fields set from @p fu (the primary field) and @p fd (every other field, the
// order-reduction auxiliary); for each differential column, the implied u_t = -sum_r Rc[r] / Mc[r,c] over its single
// mass row must equal @p expect.  Self-consistency checks (FAD vs FD of the same Rc) cannot see a wrong Mc -- this can.
template <typename FU, typename FD>
static void check_rhs( std::string const& tag, OCFEMOL& oc, FFVar const& u, FU fu, FD fd, double expect )
{
  size_t const n = oc.semi_discrete().n_states, m = oc.semi_discrete().n_rows;
  std::vector<double> xc( n, 0. ), rc( m );
  for( auto const& st : oc.peel().states ){
    auto const& cols = oc.field_columns( st ); auto const& nodes = oc.field_nodes( st );
    for( size_t k = 0; k < cols.size(); ++k ){ double const z = nodes[k].empty()? 0.: nodes[k][0].second;
      xc[ cols[k] ] = ( st.id() == u.id() )? fu( z ): fd( z ); }
  }
  oc.eval_residual( 0., xc.data(), rc.data() );
  std::vector<int> nm( n, 0 ); double worst = 0.; size_t ndiff = 0;
  for( auto const& e : oc.mass() ) ++nm[e.col];
  bool single = true;  for( size_t c = 0; c < n; ++c ) if( nm[c] > 1 ) single = false;
  check( tag + ": each differential unknown has exactly one mass row", single );
  for( auto const& e : oc.mass() ){
    double const ut = -rc[e.row] / e.coeff.num().val();
    worst = std::max( worst, std::fabs( ut - expect ) ); ++ndiff;
  }
  std::cout << "      implied u_t at " << ndiff << " differential unknowns: max |u_t - " << expect << "| = "
            << std::scientific << std::setprecision(2) << worst << std::defaultfloat << "\n";
  check( tag + ": the semi-discrete RHS equals the PDE's on an exactly represented state", worst < 1e-10 );
}

int main()
{
  std::cout.setf( std::ios::unitbuf );   // an abort inside setup must not eat the lines before it
  std::cout << "\n--- DAESLV_molsetup: OCFEMOL::setup ------------------------------------------------\n";
  // ---- A. heated rod: u_t = 0.1 u_zz, u(t,0)=0, 0.1 u_z(t,1)=1, u(0,z)=0 ; z: 3 elements x 5 nodes
  {
    std::cout << "\n  A. heated rod\n";
    FFGraph G; OCFEMOL oc( &G ); FFPartial OpP;
    FFVar t = G.add_var("t"), z = G.add_var("z"), u = G.add_var("u");
    oc.add_domain( t, FFDom( 0., 1., 1, FFDom::LGR, 2 ) );       // the span; nodes irrelevant under MoL
    oc.add_domain( z, FFDom( 0., 1., 3, FFDom::LGL, 5 ) );
    oc.set_evolution_domain( t );
    oc.add_state( u, {t,z} ); oc.update_ref( u, 0. );
    int const TI = FFDom::ALL - FFDom::LB, ZI = FFDom::ALL - FFDom::LB - FFDom::UB;
    OCFEMOL::EqnOptions io( OCFEMOL::EqnRole::INTERIOR, 0 ), ib( OCFEMOL::EqnRole::BOUNDARY, 0 ), ii( OCFEMOL::EqnRole::INITIAL, 0 );
    oc.add_equation( OpP(u,t) - OpP( 0.1*OpP(u,z), z ), {t,z}, {TI, ZI},                io );
    oc.add_equation( u,                                 {t,z}, {TI, FFDom::LB},         ib );
    oc.add_equation( 0.1*OpP(u,z) - 1.,                 {t,z}, {TI, FFDom::UB},         ib );
    oc.add_equation( u,                                 {t,z}, {FFDom::LB, FFDom::ALL}, ii );
    oc.options.DISPLAY_LEVEL = 1;
    bool const ok = oc.setup();
    check( "rod: OCFEMOL::setup", ok );
    if( !ok ){ std::cout << "      status " << (int)oc.setup_status() << "\n"; }
    else {
      auto const& P = oc.peel(); auto const& S = oc.semi_discrete();
      check( "rod: 2 fields, 1 differential",            P.states.size() == 2 && P.n_differential() == 1 );
      check( "rod: 1 INITIAL row aside",                  S.n_ini == 1 );
      check( "rod: structural index along t <= 1 (checked on the full (t,z) model)", P.index <= 1 );
      check( "rod: semi-discrete system is square",       S.n_rows == S.n_states );
      // 3 elements x 5 nodes, face nodes duplicated: 15 nodes per field, 2 fields = 30 nodal unknowns (+ tau)
      check( "rod: 30 nodal unknowns (2 fields x 3x5 nodes)", S.n_states - S.n_tau == 30 );
      check( "rod: t span [0,1]",                         S.t_lo == 0. && S.t_hi == 1. );
      check( "rod: the full model classifies PARABOLIC (FFModel's classifier; the plan then sees ELLIPTIC)", S.model_class.size() == 1 && S.model_class.begin()->second == OCFEMOL::PARABOLIC );
      std::cout << "      Mc: " << oc.mass().size() << " entries; differential unknowns " << S.n_diff_cols << ", algebraic rows " << S.n_alg_rows
                << "; Ini stream " << S.n_ini_stream << ", dropped " << S.n_ini_dropped << "\n";
      check( "rod/ALGEBRAIC: 11 differential unknowns (15 u-nodes - Dirichlet - Neumann - 2 pivoted duplicates)", S.n_diff_cols == 11 );
      check( "rod/ALGEBRAIC: one Mc entry per differential unknown",   oc.mass().size() == S.n_diff_cols );
      check( "rod/ALGEBRAIC: Ini stream covers every differential unknown", S.n_ini_stream == S.n_diff_cols );
      check( "rod/ALGEBRAIC: the u-INITIAL row is dropped at the 4 algebraic u-nodes", S.n_ini_dropped == 4 );
      check_jacobian( "rod", oc );
      // u = z^2, flux auxiliary D = 0.1 u_z = 0.2 z  ->  u_t = 0.1 u_zz = 0.2 everywhere
      check_rhs( "rod", oc, u, []( double z ){ return z*z; }, []( double z ){ return 0.2*z; }, 0.2 );
      // the Ini stream as data: 11 stream + 4 dropped entries of the row  u - 0  at u's nodes; evaluated, each equals u there
      {
        auto const& IS = oc.ini_stream(); size_t nd = 0; for( auto const& e : IS ) nd += e.dropped;
        check( "rod: Ini table has 15 entries (11 stream + 4 dropped)", IS.size() == 15 && nd == 4 );
        std::vector<double> xc( S.n_states ), ini( IS.size() ); std::mt19937 rng( 5 ); std::uniform_real_distribution<double> U( 0., 1. );
        for( auto& v : xc ) v = U( rng );
        check( "rod: eval_initial runs", oc.eval_initial( 0., xc.data(), ini.data() ) );
        double dm = 0.; for( size_t k = 0; k < IS.size(); ++k ) dm = std::max( dm, std::fabs( ini[k] - xc[ IS[k].target ] ) );
        check( "rod: each INITIAL evaluation (u - 0) equals u at its node",   dm < 1e-14 );
        std::vector<size_t> ptr, col; std::vector<double> val; bool okd = oc.deriv_initial( 0., xc.data(), nullptr, ptr, col, val ) && col.size() == IS.size();
        for( size_t k = 0; okd && k < IS.size(); ++k ) okd = ( col[k] == IS[k].target && std::fabs( val[k] - 1. ) < 1e-14 );
        check( "rod: deriv_initial is the identity on the targets",           okd );
        // the export's INITIAL rows: initial_expression(k) in a separate DAG must evaluate exactly as eval_initial
        FFGraph H;  std::vector<FFVar> xv( S.n_states );  for( auto& v : xv ) v = H.add_var();  FFVar th = H.add_var();
        std::vector<FFVar> ex;  for( size_t k = 0; k < IS.size(); ++k ) ex.push_back( oc.initial_expression( k, xv, th ) );
        std::vector<FFVar> lv = xv;  lv.push_back( th );  std::vector<double> lx = xc;  lx.push_back( 0. );
        std::vector<double> ev( ex.size() );  H.eval( ex, ev, lv, lx );
        double de = 0.;  for( size_t k = 0; k < IS.size(); ++k ) de = std::max( de, std::fabs( ev[k] - ini[k] ) );
        check( "rod: initial_expression(k) evaluates exactly as eval_initial",  de == 0. );
      }
      std::cout << "      shape: " << S.n_states << " unknowns (" << S.n_tau << " tau), " << S.n_rows << " rows\n";
    }
  }
  // ---- B. BZ, two fields, no-flux ends
  {
    std::cout << "\n  B. BZ\n";
    FFGraph G; OCFEMOL oc( &G ); FFPartial OpP;
    FFVar t = G.add_var("t"), z = G.add_var("z"), u1 = G.add_var("u1"), u2 = G.add_var("u2");
    oc.add_domain( t, FFDom( 0., 1., 1, FFDom::LGR, 2 ) );
    oc.add_domain( z, FFDom( -30., 20., 4, FFDom::LGL, 5 ) );
    oc.set_evolution_domain( t );
    oc.add_state( u1, {t,z} ); oc.update_ref( u1, 0.5 );
    oc.add_state( u2, {t,z} ); oc.update_ref( u2, 0.5 );
    int const TI = FFDom::ALL - FFDom::LB, ZI = FFDom::ALL - FFDom::LB - FFDom::UB;
    OCFEMOL::EqnOptions io( OCFEMOL::EqnRole::INTERIOR, 0 ), ib( OCFEMOL::EqnRole::BOUNDARY, 0 ), ii( OCFEMOL::EqnRole::INITIAL, 0 );
    oc.add_equation( OpP(u1,t) - OpP(OpP(u1,z),z) - u1*(1.-u1-10.*u2), {t,z}, {TI, ZI}, io );
    oc.add_equation( OpP(u2,t) - OpP(OpP(u2,z),z) + 1.25*u1*u2,        {t,z}, {TI, ZI}, io );
    oc.add_equation( OpP(u1,z), {t,z}, {TI, FFDom::LB}, ib );  oc.add_equation( OpP(u1,z), {t,z}, {TI, FFDom::UB}, ib );
    oc.add_equation( OpP(u2,z), {t,z}, {TI, FFDom::LB}, ib );  oc.add_equation( OpP(u2,z), {t,z}, {TI, FFDom::UB}, ib );
    oc.add_equation( u1 - 0.5*( 1. + tanh( z/2. ) ), {t,z}, {FFDom::LB, FFDom::ALL}, ii );
    oc.add_equation( u2 - 0.5*( 1. - tanh( z/2. ) ), {t,z}, {FFDom::LB, FFDom::ALL}, ii );
    oc.options.DISPLAY_LEVEL = 1;
    bool const ok = oc.setup();
    check( "BZ: OCFEMOL::setup", ok );
    if( ok ){
      auto const& P = oc.peel(); auto const& S = oc.semi_discrete();
      check( "BZ: 4 fields, 2 differential",             P.states.size() == 4 && P.n_differential() == 2 );
      check( "BZ: 2 INITIAL rows aside",                  S.n_ini == 2 );
      check( "BZ: structural index along t <= 1",            P.index <= 1 );
      check( "BZ: square",                                S.n_rows == S.n_states );
      check( "BZ: 80 nodal unknowns (4 fields x 4x5)",    S.n_states - S.n_tau == 80 );
      check( "BZ: the full model classifies PARABOLIC",         S.model_class.size() == 1 && S.model_class.begin()->second == OCFEMOL::PARABOLIC );
      check_jacobian( "BZ", oc );
      std::cout << "      shape: " << S.n_states << " unknowns (" << S.n_tau << " tau), " << S.n_rows << " rows\n";
    }
  }
  // ---- C. the rod under IMPOSITION.NEUMANN_NODE = NEUMANN_DIFFERENTIAL: u keeps its d_t row at the flux node
  {
    std::cout << "\n  C. heated rod, NEUMANN_DIFFERENTIAL\n";
    FFGraph G; OCFEMOL oc( &G ); FFPartial OpP;
    FFVar t = G.add_var("t"), z = G.add_var("z"), u = G.add_var("u");
    oc.add_domain( t, FFDom( 0., 1., 1, FFDom::LGR, 2 ) );
    oc.add_domain( z, FFDom( 0., 1., 3, FFDom::LGL, 5 ) );
    oc.set_evolution_domain( t );
    oc.add_state( u, {t,z} ); oc.update_ref( u, 0. );
    int const TI = FFDom::ALL - FFDom::LB, ZI = FFDom::ALL - FFDom::LB - FFDom::UB;
    OCFEMOL::EqnOptions io( OCFEMOL::EqnRole::INTERIOR, 0 ), ib( OCFEMOL::EqnRole::BOUNDARY, 0 ), ii( OCFEMOL::EqnRole::INITIAL, 0 );
    oc.add_equation( OpP(u,t) - OpP( 0.1*OpP(u,z), z ), {t,z}, {TI, ZI},                io );
    oc.add_equation( u,                                 {t,z}, {TI, FFDom::LB},         ib );
    oc.add_equation( 0.1*OpP(u,z) - 1.,                 {t,z}, {TI, FFDom::UB},         ib );
    oc.add_equation( u,                                 {t,z}, {FFDom::LB, FFDom::ALL}, ii );
    oc.options.DISPLAY_LEVEL = 1;
    oc.options.IMPOSITION.NEUMANN_NODE = OCFEMOL::Options::NEUMANN_DIFFERENTIAL;
    bool const ok = oc.setup();
    check( "rod/DIFFERENTIAL: OCFEMOL::setup", ok );
    if( ok ){
      auto const& S = oc.semi_discrete();
      std::cout << "      shape: " << S.n_states << " unknowns, " << S.n_rows << " rows; differential " << S.n_diff_cols
                << "; Ini stream " << S.n_ini_stream << ", dropped " << S.n_ini_dropped << "\n";
      check( "rod/DIFFERENTIAL: still square",                       S.n_rows == S.n_states );
      check( "rod/DIFFERENTIAL: 12 differential unknowns (the flux node joins)", S.n_diff_cols == 12 );
      check( "rod/DIFFERENTIAL: Ini stream covers every differential unknown",  S.n_ini_stream == S.n_diff_cols );
      check( "rod/DIFFERENTIAL: 3 INITIAL evaluations dropped",             S.n_ini_dropped == 3 );
      check_rhs( "rod/DIFFERENTIAL", oc, u, []( double z ){ return z*z; }, []( double z ){ return 0.2*z; }, 0.2 );
    }
  }

  // ---- D. index 1: an algebraic field pinned by its own row.  u_t = u_zz + v,  0 = v - u^2
  {
    std::cout << "\n  D. index-1 PDAE: algebraic field pinned by its own constraint\n";
    FFGraph G; OCFEMOL oc( &G ); FFPartial OpP;
    FFVar t = G.add_var("t"), z = G.add_var("z"), u = G.add_var("u"), v = G.add_var("v");
    oc.add_domain( t, FFDom( 0., 1., 1, FFDom::LGR, 2 ) ); oc.add_domain( z, FFDom( 0., 1., 2, FFDom::LGL, 4 ) );
    oc.set_evolution_domain( t );
    oc.add_state( u, {t,z} ); oc.update_ref( u, 0.5 ); oc.add_state( v, {t,z} ); oc.update_ref( v, 0.25 );
    int const TI = FFDom::ALL - FFDom::LB, ZI = FFDom::ALL - FFDom::LB - FFDom::UB;
    OCFEMOL::EqnOptions io( OCFEMOL::EqnRole::INTERIOR, 0 ), ib( OCFEMOL::EqnRole::BOUNDARY, 0 ), ii( OCFEMOL::EqnRole::INITIAL, 0 );
    oc.add_equation( OpP(u,t) - OpP(OpP(u,z),z) - v, {t,z}, {TI, ZI}, io );
    oc.add_equation( v - u*u,                        {t,z}, {TI, FFDom::ALL}, io );     // algebraic, pins v everywhere
    oc.add_equation( u - 0.5, {t,z}, {TI, FFDom::LB}, ib ); oc.add_equation( u - 0.5, {t,z}, {TI, FFDom::UB}, ib );
    oc.add_equation( u - 0.5, {t,z}, {FFDom::LB, FFDom::ALL}, ii );
    oc.options.DISPLAY_LEVEL = 1;
    bool const ok = oc.setup();
    check( "index-1: OCFEMOL::setup accepts", ok );
    if( !ok ) std::cout << "      blocker: " << oc.peel().blocker << "\n";
    else {
      auto const& P = oc.peel(); auto const& S = oc.semi_discrete();
      check( "index-1: structural index along t == 1",               P.index == 1 );
      check( "index-1: v algebraic, u differential",                 P.n_differential() == 1 && P.states.size() == 3 );
      check( "index-1: square",                                      S.n_rows == S.n_states );
      check( "index-1: no INITIAL evaluation for v (none declared)", S.n_ini_stream == S.n_diff_cols );
    }
  }
  // ---- E. index 2: a multiplier field pinned only through a constraint on the differential field.
  //         u_t = u_zz + lambda,  0 = u - g(z): lambda is unmatched; one differentiation of the constraint exposes it.
  {
    std::cout << "\n  E. index-2 PDAE: multiplier field (must be REFUSED)\n";
    FFGraph G; OCFEMOL oc( &G ); FFPartial OpP;
    FFVar t = G.add_var("t"), z = G.add_var("z"), u = G.add_var("u"), lam = G.add_var("lam");
    oc.add_domain( t, FFDom( 0., 1., 1, FFDom::LGR, 2 ) ); oc.add_domain( z, FFDom( 0., 1., 2, FFDom::LGL, 4 ) );
    oc.set_evolution_domain( t );
    oc.add_state( u, {t,z} ); oc.update_ref( u, 0.5 ); oc.add_state( lam, {t,z} ); oc.update_ref( lam, 0. );
    int const TI = FFDom::ALL - FFDom::LB, ZI = FFDom::ALL - FFDom::LB - FFDom::UB;
    OCFEMOL::EqnOptions io( OCFEMOL::EqnRole::INTERIOR, 0 ), ib( OCFEMOL::EqnRole::BOUNDARY, 0 ), ii( OCFEMOL::EqnRole::INITIAL, 0 );
    oc.add_equation( OpP(u,t) - OpP(OpP(u,z),z) - lam, {t,z}, {TI, ZI}, io );
    oc.add_equation( u - z*(1.-z),                      {t,z}, {TI, FFDom::ALL}, io );   // constraint on u: lam nowhere
    oc.add_equation( u, {t,z}, {TI, FFDom::LB}, ib ); oc.add_equation( u, {t,z}, {TI, FFDom::UB}, ib );
    oc.add_equation( u - z*(1.-z), {t,z}, {FFDom::LB, FFDom::ALL}, ii );
    oc.options.DISPLAY_LEVEL = 0;
    bool const ok = oc.setup();
    check( "index-2: OCFEMOL::setup REFUSES", !ok );
    std::cout << "      blocker: " << oc.peel().blocker << "\n";
    check( "index-2: the blocker names structural index 2 along t",
           oc.peel().blocker.find( "structural index 2" ) != std::string::npos && oc.peel().blocker.find( "phase 8" ) != std::string::npos );
    check( "index-2: setup status INCONSISTENT_MODEL", oc.setup_status() == OCFEMOL::SetupStatus::INCONSISTENT_MODEL );
  }
  // ---- F. the DOF audit's refusal: the rod with NO initial condition
  {
    std::cout << "\n  F. heated rod without an INITIAL row (must be REFUSED by the DOF audit)\n";
    FFGraph G; OCFEMOL oc( &G ); FFPartial OpP;
    FFVar t = G.add_var("t"), z = G.add_var("z"), u = G.add_var("u");
    oc.add_domain( t, FFDom( 0., 1., 1, FFDom::LGR, 2 ) ); oc.add_domain( z, FFDom( 0., 1., 3, FFDom::LGL, 5 ) );
    oc.set_evolution_domain( t ); oc.add_state( u, {t,z} ); oc.update_ref( u, 0. );
    int const TI = FFDom::ALL - FFDom::LB, ZI = FFDom::ALL - FFDom::LB - FFDom::UB;
    OCFEMOL::EqnOptions io( OCFEMOL::EqnRole::INTERIOR, 0 ), ib( OCFEMOL::EqnRole::BOUNDARY, 0 );
    oc.add_equation( OpP(u,t) - OpP( 0.1*OpP(u,z), z ), {t,z}, {TI, ZI}, io );
    oc.add_equation( u, {t,z}, {TI, FFDom::LB}, ib ); oc.add_equation( 0.1*OpP(u,z) - 1., {t,z}, {TI, FFDom::UB}, ib );
    oc.options.DISPLAY_LEVEL = 1;
    bool const ok = oc.setup();
    check( "no-IC: OCFEMOL::setup REFUSES (DOF audit: differential unknowns without an initial condition)", !ok );
    check( "no-IC: setup status INCONSISTENT_MODEL", oc.setup_status() == OCFEMOL::SetupStatus::INCONSISTENT_MODEL );
  }

  // ---- G. the index-2 PDE of E, REDUCED by hand at the PDE level (what phase 8 would produce): the constraint
  //         (On the plan's three passes here and in H: the PDE row enters MoL's plan as its remainder -u_zz - lambda,
  //          the hidden constraint IS u_zz + lambda, so the spatial rows receiving the interface claims are dependent
  //          (k=1); the trace projector promotes two Schur-eliminated taus to explicit and rebuilds, the exact-natural
  //          restore rebuilds once more, and 3 explicit taus survive.  OCFESLV's row carries u_t and is independent, so
  //          its plan takes one pass.  A property of reduced models under MoL, not a defect -- 1 Nov 2026.)
  //         0 = u - g is differentiated once along t and u_t substituted from the PDE row -> the HIDDEN constraint
  //         0 = u_zz + lambda pins lambda; the original constraint survives only as the initial condition u(0,z) = g.
  {
    std::cout << "\n  G. index-2 PDE reduced by hand to index 1 (hidden constraint), then MoL\n";
    FFGraph G; OCFEMOL oc( &G ); FFPartial OpP;
    FFVar t = G.add_var("t"), z = G.add_var("z"), u = G.add_var("u"), lam = G.add_var("lam");
    oc.add_domain( t, FFDom( 0., 1., 1, FFDom::LGR, 2 ) ); oc.add_domain( z, FFDom( 0., 1., 2, FFDom::LGL, 4 ) );
    oc.set_evolution_domain( t );
    oc.add_state( u, {t,z} ); oc.update_ref( u, 0.25 ); oc.add_state( lam, {t,z} ); oc.update_ref( lam, 2. );
    int const TI = FFDom::ALL - FFDom::LB, ZI = FFDom::ALL - FFDom::LB - FFDom::UB;
    OCFEMOL::EqnOptions io( OCFEMOL::EqnRole::INTERIOR, 0 ), ib( OCFEMOL::EqnRole::BOUNDARY, 0 ), ii( OCFEMOL::EqnRole::INITIAL, 0 );
    oc.add_equation( OpP(u,t) - OpP(OpP(u,z),z) - lam, {t,z}, {TI, ZI}, io );
    oc.add_equation( OpP(OpP(u,z),z) + lam,            {t,z}, {TI, FFDom::ALL}, io );   // the hidden constraint: pins lambda
    oc.add_equation( u, {t,z}, {TI, FFDom::LB}, ib ); oc.add_equation( u, {t,z}, {TI, FFDom::UB}, ib );
    oc.add_equation( u - z*(1.-z), {t,z}, {FFDom::LB, FFDom::ALL}, ii );              // the original constraint, at t0 only
    oc.options.DISPLAY_LEVEL = 1;
    bool const ok = oc.setup();
    check( "reduced-by-hand: OCFEMOL::setup accepts", ok );
    if( !ok ) std::cout << "      blocker: " << oc.peel().blocker << "\n";
    else {
      auto const& P = oc.peel(); auto const& S = oc.semi_discrete();
      check( "reduced-by-hand: structural index along t == 1",        P.index == 1 );
      check( "reduced-by-hand: lambda algebraic, u differential",     P.n_differential() == 1 );
      check( "reduced-by-hand: square",                               S.n_rows == S.n_states );
      check( "reduced-by-hand: the Ini stream covers u's differential nodes", S.n_ini_stream == S.n_diff_cols );
    }
  }
  // ---- G2. the STRUCTURAL INDEX of the semi-discrete system (8 Nov 2026): the plan's multipliers can raise it.  The
  //      rod u_t = D u_zz under IC_TRACE: at every interface the value-continuity multiplier enters only the two copies'
  //      differential rows and its constraint reads differential unknowns only -- the Hessenberg index-2 form; the
  //      algebraic block of Rc's pattern has structural rank 19 of 21; the null-space elimination merges the two copies
  //      and sums their rows (the multiplier cancels), 30 unknowns and index 1 result.  Under IC_STRONG one copy's PDE
  //      row is replaced by the constraint, that copy is algebraic and pinned: index 1.  IC_WEAK under MoL takes the
  //      energy-stable SAT form (the legacy one gives the semi-discrete operator a growing mode; see OCFEBASE::_sat_strength).
  {
    std::cout << "\n  G2. structural index of the semi-discrete system: the rod under IC_STRONG and IC_TRACE\n";
    for( int imp = 0; imp < 3; ++imp ){
      FFGraph G; OCFEMOL oc( &G ); FFPartial OpP;
      FFVar t = G.add_var("t"), z = G.add_var("z"), u = G.add_var("u");
      oc.add_domain( t, FFDom( 0., 1., 2, FFDom::LGR, 3 ) ); oc.add_domain( z, FFDom( 0., 1., 3, FFDom::LGL, 5 ) );
      oc.set_evolution_domain( t ); oc.add_state( u, {t,z} ); oc.update_ref( u, 0.5 );
      int const TI = FFDom::ALL - FFDom::LB, ZI = FFDom::ALL - FFDom::LB - FFDom::UB;
      OCFEMOL::EqnOptions io( OCFEMOL::EqnRole::INTERIOR, 0 ), ib( OCFEMOL::EqnRole::BOUNDARY, 0 ), ii( OCFEMOL::EqnRole::INITIAL, 0 );
      oc.add_equation( OpP(u,t) - 0.1*OpP(OpP(u,z),z), {t,z}, {TI, ZI}, io );
      oc.add_equation( u, {t,z}, {TI, FFDom::LB}, ib ); oc.add_equation( OpP(u,z), {t,z}, {TI, FFDom::UB}, ib );
      oc.add_equation( u - sin( 0.5*M_PI*z ), {t,z}, {FFDom::LB, FFDom::ALL}, ii );
      oc.options.INTERFACE.IMPOSITION = imp == 0? OCFEMOL::Options::IC_STRONG: imp == 1? OCFEMOL::Options::IC_TRACE: OCFEMOL::Options::IC_WEAK;
      oc.options.INTERFACE.SAT_SIGMA0 = 10.;  oc.options.DISPLAY_LEVEL = 0;
      bool const ok = oc.setup();
      auto const& SD = oc.semi_discrete();
      if( imp == 0 ) check( "rod, IC_STRONG: index 1 -- the algebraic block of full structural rank, no multipliers", ok && SD.n_alg_rank == SD.n_alg_rows && SD.n_tau == 0 );
      else if( imp == 1 ) check( "rod, IC_TRACE: the 2 value multipliers (index 2) eliminated by null space -- 30 unknowns, 2 flux multipliers kept, index 1",
                                 ok && SD.n_states == 30 && SD.n_tau == 2 && SD.n_alg_rank == SD.n_alg_rows );
      else check( "rod, IC_WEAK: the energy-stable SAT form taken under MoL (the legacy form's growing mode), index 1",
                  ok && oc.options.INTERFACE.SAT_FORM == OCFEMOL::Options::SAT_ENERGY && SD.n_alg_rank == SD.n_alg_rows );
    }
  }
  // ---- H. the same index-2 PDE, AUTOMATIC reduction (IMPOSITION.REDUCE_HIGH_INDEX): an experiment, reported, not asserted
  {
    std::cout << "\n  H. index-2 PDE with IMPOSITION.REDUCE_HIGH_INDEX (experiment)\n";
    FFGraph G; OCFEMOL oc( &G ); FFPartial OpP;
    FFVar t = G.add_var("t"), z = G.add_var("z"), u = G.add_var("u"), lam = G.add_var("lam");
    oc.add_domain( t, FFDom( 0., 1., 1, FFDom::LGR, 2 ) ); oc.add_domain( z, FFDom( 0., 1., 2, FFDom::LGL, 4 ) );
    oc.set_evolution_domain( t );
    oc.add_state( u, {t,z} ); oc.update_ref( u, 0.25 ); oc.add_state( lam, {t,z} ); oc.update_ref( lam, 2. );
    int const TI = FFDom::ALL - FFDom::LB, ZI = FFDom::ALL - FFDom::LB - FFDom::UB;
    OCFEMOL::EqnOptions io( OCFEMOL::EqnRole::INTERIOR, 0 ), ib( OCFEMOL::EqnRole::BOUNDARY, 0 ), ii( OCFEMOL::EqnRole::INITIAL, 0 );
    oc.add_equation( OpP(u,t) - OpP(OpP(u,z),z) - lam, {t,z}, {TI, ZI}, io );
    oc.add_equation( u - z*(1.-z),                      {t,z}, {TI, FFDom::ALL}, io );
    oc.add_equation( u, {t,z}, {TI, FFDom::LB}, ib ); oc.add_equation( u, {t,z}, {TI, FFDom::UB}, ib );
    oc.add_equation( u - z*(1.-z), {t,z}, {FFDom::LB, FFDom::ALL}, ii );
    oc.options.DISPLAY_LEVEL = 1;
    oc.options.IMPOSITION.REDUCE_HIGH_INDEX = true;
    bool ok = false;
    try{ ok = oc.setup(); } catch( std::exception const& e ){ std::cout << "      threw: " << e.what() << "\n"; }
    check( "automatic reduction: OCFEMOL::setup accepts (phase 8's reduction, on the full (t,z) model)", ok );
    if( !ok ) std::cout << "      blocker: " << oc.peel().blocker << "\n";
    else {
      auto const& P = oc.peel(); auto const& S = oc.semi_discrete();
      check( "automatic reduction: index 1 after the reduction",            P.index == 1 );
      check( "automatic reduction: one hidden level materialised at t0 (2 INITIAL rows aside)", S.n_ini == 2 );
      check( "automatic reduction: square",                                 S.n_rows == S.n_states );
      check( "automatic reduction: the same semi-discrete shape as the hand reduction (27 unknowns, 6 differential)",
             S.n_states == 27 && S.n_diff_cols == 6 );
    }
  }

  // ---- I. no spatial direction at all: an ODE.  MoL on an ODE must be the ODE: one unknown, one row, one IC.
  {
    std::cout << "\n  I. an ODE (no spatial direction): x' = -x, x(0) = 1\n";
    FFGraph G; OCFEMOL oc( &G ); FFPartial OpP;
    FFVar t = G.add_var("t"), x = G.add_var("x");
    oc.add_domain( t, FFDom( 0., 1., 1, FFDom::LGR, 2 ) );
    oc.set_evolution_domain( t );
    oc.add_state( x, {t} ); oc.update_ref( x, 1. );
    int const TI = FFDom::ALL - FFDom::LB;
    OCFEMOL::EqnOptions io( OCFEMOL::EqnRole::INTERIOR, 0 ), ii( OCFEMOL::EqnRole::INITIAL, 0 );
    oc.add_equation( OpP(x,t) + x, {t}, {TI},        io );
    oc.add_equation( x - 1.,       {t}, {FFDom::LB}, ii );
    oc.options.DISPLAY_LEVEL = 1;
    bool ok = false;
    try{ ok = oc.setup(); } catch( std::exception const& e ){ std::cout << "      threw: " << e.what() << "\n"; }
    check( "ODE: OCFEMOL::setup accepts", ok );
    if( !ok ) std::cout << "      status " << (int)oc.setup_status() << "  blocker: " << oc.peel().blocker << "\n";
    else {
      auto const& P = oc.peel(); auto const& S = oc.semi_discrete();
      std::cout << "      full-model class: " << OCFEMOL::pde_type_name( S.model_class.begin()->second ) << "\n";
      check( "ODE: the full model classifies DIFFERENTIAL_ORDINARY", S.model_class.size() == 1 && S.model_class.begin()->second == OCFEMOL::DIFFERENTIAL_ORDINARY );
      check( "ODE: 1 unknown, 1 row, 1 INITIAL row aside",    S.n_states == 1 && S.n_rows == 1 && S.n_ini == 1 );
      check( "ODE: the unknown is differential, Ini stream 1", S.n_diff_cols == 1 && S.n_ini_stream == 1 );
      check( "ODE: index 0",                                  P.index == 0 );
    }
  }
  // ---- J. a semi-explicit DAE, no spatial direction: x' = -x + y, 0 = y - x^2, x(0) = 1
  {
    std::cout << "\n  J. a DAE (no spatial direction): x' = -x + y, 0 = y - x^2\n";
    FFGraph G; OCFEMOL oc( &G ); FFPartial OpP;
    FFVar t = G.add_var("t"), x = G.add_var("x"), y = G.add_var("y");
    oc.add_domain( t, FFDom( 0., 1., 1, FFDom::LGR, 2 ) );
    oc.set_evolution_domain( t );
    oc.add_state( x, {t} ); oc.update_ref( x, 1. ); oc.add_state( y, {t} ); oc.update_ref( y, 1. );
    int const TI = FFDom::ALL - FFDom::LB;
    OCFEMOL::EqnOptions io( OCFEMOL::EqnRole::INTERIOR, 0 ), ii( OCFEMOL::EqnRole::INITIAL, 0 );
    oc.add_equation( OpP(x,t) + x - y, {t}, {TI},        io );
    oc.add_equation( y - x*x,          {t}, {TI},        io );
    oc.add_equation( x - 1.,           {t}, {FFDom::LB}, ii );
    oc.options.DISPLAY_LEVEL = 1;
    bool ok = false;
    try{ ok = oc.setup(); } catch( std::exception const& e ){ std::cout << "      threw: " << e.what() << "\n"; }
    check( "DAE: OCFEMOL::setup accepts", ok );
    if( !ok ) std::cout << "      status " << (int)oc.setup_status() << "  blocker: " << oc.peel().blocker << "\n";
    else {
      auto const& P = oc.peel(); auto const& S = oc.semi_discrete();
      std::cout << "      full-model class: " << OCFEMOL::pde_type_name( S.model_class.begin()->second ) << "\n";
      check( "DAE: the full model classifies DIFFERENTIAL_ALGEBRAIC, not an ODE", S.model_class.size() == 1 && S.model_class.begin()->second == OCFEMOL::DIFFERENTIAL_ALGEBRAIC );
      check( "DAE: 2 unknowns, 2 rows, 1 INITIAL row aside",   S.n_states == 2 && S.n_rows == 2 && S.n_ini == 1 );
      check( "DAE: x differential, y algebraic",               S.n_diff_cols == 1 && S.n_alg_rows == 1 );
      check( "DAE: index 1",                                   P.index == 1 );
      check( "DAE: Ini stream 1, nothing dropped",             S.n_ini_stream == 1 && S.n_ini_dropped == 0 );
      check_jacobian( "DAE", oc );
    }
  }

  // ---- K. two spatial directions: PDE5's manufactured 2-D heat equation,  u_t - k (u_xx + u_yy) = f(t,x,y),  Dirichlet
  //         on all four sides, on a 2x2-element CGL mesh with 4 nodes per direction.  Exercises the tensor column
  //         placement, face resolution in two directions, the corner handling of the plan, the Ini coverage iteration.
  {
    std::cout << "\n  K. PDE5: 2-D heat equation (t, x, y)\n";
    FFGraph G; OCFEMOL oc( &G ); FFPartial OpP;
    FFVar t = G.add_var("t"), x = G.add_var("x"), y = G.add_var("y"), U = G.add_var("U");
    double const kappa = 0.1, x0 = 0.3, y0 = 0.6, width0 = 0.05, spread = 0.02, A = 1., bg = 0.2;
    FFVar DX = x - x0, DY = y - y0, S = width0 + spread*t, RR = DX*DX + DY*DY;
    FFVar BE = A*width0*exp( -RR/S )/S, UE = bg + BE;
    FFVar FE = BE*spread*( -1./S + RR/(S*S) ) - kappa*BE*( 4.*RR/(S*S) - 4./S );
    FFVar PDE = OpP(U,t) - kappa*( OpP(U,{x,2}) + OpP(U,{y,2}) ) - FE, BC = U - UE;
    size_t const NE = 2, NN = 4;
    oc.add_domain( t, FFDom( 0., 1., 1, FFDom::LGR, 2 ) );
    oc.add_domain( x, FFDom( 0., 1., NE, FFDom::CGL, NN ) );
    oc.add_domain( y, FFDom( 0., 1., NE, FFDom::CGL, NN ) );
    oc.set_evolution_domain( t );
    oc.add_state( U, {t,x,y} ); oc.update_ref( U, bg );
    int const TI = FFDom::ALL - FFDom::LB, XI = FFDom::ALL - FFDom::LB - FFDom::UB, YI = XI;
    OCFEMOL::EqnOptions io( OCFEMOL::EqnRole::INTERIOR, 0 ), ib( OCFEMOL::EqnRole::BOUNDARY, 0 ), ii( OCFEMOL::EqnRole::INITIAL, 0 );
    oc.add_equation( PDE, {t,x,y}, {TI, XI, YI}, io );
    oc.add_equation( BC,  {t,x,y}, {FFDom::LB, FFDom::ALL, FFDom::ALL}, ii );
    oc.add_equation( BC,  {t,x,y}, {TI, FFDom::LB, YI}, ib );  oc.add_equation( BC, {t,x,y}, {TI, FFDom::UB, YI}, ib );
    oc.add_equation( BC,  {t,x,y}, {TI, FFDom::ALL, FFDom::LB}, ib );  oc.add_equation( BC, {t,x,y}, {TI, FFDom::ALL, FFDom::UB}, ib );
    oc.options.DISPLAY_LEVEL = 1;
    bool ok = false;
    try{ ok = oc.setup(); } catch( std::exception const& e ){ std::cout << "      threw: " << e.what() << "\n"; }
    check( "2-D: OCFEMOL::setup accepts", ok );
    if( !ok ) std::cout << "      status " << (int)oc.setup_status() << "  blocker: " << oc.peel().blocker << "\n";
    else {
      auto const& P = oc.peel(); auto const& S = oc.semi_discrete();
      std::cout << "      shape: " << S.n_states << " unknowns (" << S.n_tau << " tau), " << S.n_rows << " rows; differential "
                << S.n_diff_cols << "; Ini stream " << S.n_ini_stream << ", dropped " << S.n_ini_dropped << "\n";
      // fields: U and its two order-reduction auxiliaries (d_x U, d_y U); nodes per field: (2x4)^2 = 64
      check( "2-D: 3 fields (U, dU/dx, dU/dy), 1 differential",            P.states.size() == 3 && P.n_differential() == 1 );
      check( "2-D: the full model classifies PARABOLIC",                    S.model_class.size() == 1 && S.model_class.begin()->second == OCFEMOL::PARABOLIC );
      check( "2-D: square",                                                 S.n_rows == S.n_states );
      check( "2-D: 192 nodal unknowns (3 fields x 64 nodes)",               S.n_states - S.n_tau == 192 );
      // U's interior nodes that keep their PDE row: 64 nodes - the 28 on the four sides (Dirichlet) - the pivoted
      // duplicates of the interior faces; the exact number depends on the plan's pivots, so assert the invariants
      check( "2-D: the Ini stream covers exactly the differential unknowns", S.n_ini_stream == S.n_diff_cols );
      check( "2-D: differential unknowns strictly fewer than U's 64 nodes",   S.n_diff_cols > 0 && S.n_diff_cols < 64 );
      check( "2-D: structural index along t <= 1",                           P.index <= 1 );
      check_jacobian( "2-D", oc );
    }
  }

  // ---- L. the operation: Rc as a DAG external operation in a SEPARATE graph (the integrator's), evaluated in double
  //         through the DAG and differentiated by MC++'s sparse forward mode -- the path _extract_from_model takes.
  {
    std::cout << "\n  L. FFMOLRES: Rc(t, xc) as an external operation in the integrator's DAG (rod)\n";
    FFGraph G; OCFEMOL oc( &G ); FFPartial OpP;
    FFVar t = G.add_var("t"), z = G.add_var("z"), u = G.add_var("u");
    oc.add_domain( t, FFDom( 0., 1., 1, FFDom::LGR, 2 ) ); oc.add_domain( z, FFDom( 0., 1., 3, FFDom::LGL, 5 ) );
    oc.set_evolution_domain( t ); oc.add_state( u, {t,z} ); oc.update_ref( u, 0. );
    int const TI = FFDom::ALL - FFDom::LB, ZI = FFDom::ALL - FFDom::LB - FFDom::UB;
    OCFEMOL::EqnOptions io( OCFEMOL::EqnRole::INTERIOR, 0 ), ib( OCFEMOL::EqnRole::BOUNDARY, 0 ), ii( OCFEMOL::EqnRole::INITIAL, 0 );
    oc.add_equation( OpP(u,t) - OpP( 0.1*OpP(u,z), z ), {t,z}, {TI, ZI}, io );
    oc.add_equation( u, {t,z}, {TI, FFDom::LB}, ib ); oc.add_equation( 0.1*OpP(u,z) - 1., {t,z}, {TI, FFDom::UB}, ib );
    oc.add_equation( u, {t,z}, {FFDom::LB, FFDom::ALL}, ii );
    oc.options.DISPLAY_LEVEL = 0;
    check( "op: OCFEMOL::setup", oc.setup() );
    size_t const n = oc.semi_discrete().n_states, m = oc.semi_discrete().n_rows;
    FFGraph H; std::vector<FFVar> xc( n ); for( auto& v : xc ) v = H.add_var(); FFVar tt = H.add_var("t");
    FFMOLRES RES; std::vector<FFVar> rc = RES( xc, tt, &oc );
    check( "op: n_rows outputs inserted", rc.size() == m );
    check( "op: the handle after the insertion is attached to the home of the solver in the DAG: pSolver() is the solver given (SHALLOW)", RES.attached() && RES.pSolver() == &oc );
    std::mt19937 rng( 3 ); std::uniform_real_distribution<double> U( 0., 1. );
    std::vector<double> x( n+1 ); for( auto& v : x ) v = U( rng );
    std::vector<FFVar> leaves = xc; leaves.push_back( tt );
    std::vector<double> r1( m ), r2( m ); H.eval( rc, r1, leaves, x ); oc.eval_residual( x[n], x.data(), r2.data() );
    double d = 0.; for( size_t i = 0; i < m; ++i ) d = std::max( d, std::fabs( r1[i] - r2[i] ) );
    check( "op: double evaluation through the DAG equals eval_residual", d == 0. );
    auto J = H.SFAD( rc, leaves ); auto const& Jr = std::get<0>(J); auto const& Jc = std::get<1>(J); auto const& Je = std::get<2>(J);
    std::vector<double> jv( Je.size() ); H.eval( Je, jv, leaves, x );
    std::vector<size_t> ptr, col; std::vector<double> val, drdt( m ); oc.deriv_residual( x[n], x.data(), nullptr, ptr, col, val, drdt.data() );
    size_t matched = 0; double dj = 0.;
    for( size_t k = 0; k < Je.size(); ++k ){
      unsigned const r = Jr[k], c = Jc[k]; double ref = 0.; bool found = false;
      if( c == n ){ ref = drdt[r]; found = true; } else for( size_t j = ptr[r]; j < ptr[r+1]; ++j ) if( col[j] == c ){ ref = val[j]; found = true; break; }
      if( found ){ ++matched; dj = std::max( dj, std::fabs( jv[k] - ref ) ); }
    }
    std::cout << "      SFAD: " << Je.size() << " nonzeros, " << matched << " matched to deriv_residual, max diff " << dj << "\n";
    check( "op: MC++'s sparse forward mode through the DAG reproduces deriv_residual exactly", matched == Je.size() && dj == 0. );
    // a derivative along ONE direction does not go through the Jacobian: the residual propagates its tangents itself
    // (FFOp::has_tangent), one sweep of the collocation along the direction (OCFEMOL::tangent_residual, FFTanMOLRES)
    auto along = [&]( std::vector<FFVar> const& ind, std::vector<size_t> const& at, std::vector<double> const& v,
                      OCFEMOL::t_Sweeps& sw, size_t& zeros ){
      std::vector<FFVar> dir( v.begin(), v.end() );
      FFVar const* pT = H.DFAD( m, rc.data(), ind.size(), ind.data(), dir.data() );
      std::vector<FFVar> tan( pT, pT + m );  delete[] pT;
      zeros = 0;  for( auto const& e : tan ) if( e.cst() ) ++zeros;
      std::vector<double> tv( m ), ref( m, 0. );
      oc.reset_sweeps();  H.eval( tan, tv, leaves, x );  sw = oc.sweeps();
      for( size_t k = 0; k < Je.size(); ++k ) for( size_t i = 0; i < at.size(); ++i ) if( Jc[k] == at[i] ) ref[ Jr[k] ] += jv[k] * v[i];
      double e = 0., sc = 0.;  for( size_t r = 0; r < m; ++r ){ e = std::max( e, std::fabs( tv[r] - ref[r] ) );  sc = std::max( sc, std::fabs( ref[r] ) ); }
      return e / sc; };
    { OCFEMOL::t_Sweeps sw;  size_t zeros = 0;
      std::vector<size_t> at( n+1 );  std::vector<double> v( n+1 );  for( size_t i = 0; i <= n; ++i ){ at[i] = i;  v[i] = U( rng ) - 0.5; }
      double const e = along( leaves, at, v, sw, zeros );
      std::cout << "      DFAD along a direction over [xc, t]: " << sw.tangent << " tangent, " << sw.jacobian << " Jacobian, " << sw.residual
                << " residual sweeps; against the Jacobian's product " << e << " relative\n";
      check( "op: a directional derivative is ONE tangent sweep of the collocation -- no Jacobian sweep, no residual", sw.tangent == 1 && sw.jacobian == 0 && sw.residual == 0 );
      check( "op: ... equal to the Jacobian's product with the direction", e <= 1e-13 );
      double const e1 = along( { xc[0] }, { 0 }, { 1. }, sw, zeros );
      std::cout << "      DFAD in xc[0] alone: " << zeros << " of " << m << " rows the constant 0; against the Jacobian's column " << e1 << " relative\n";
      check( "op: a row that reads nothing the direction moves keeps its structural zero", zeros > 0 && zeros < m && e1 <= 1e-13 && sw.tangent == 1 && sw.jacobian == 0 );
      auto Jt = H.SFAD( rc, std::vector<FFVar>{ tt } );  auto const& Jte = std::get<2>(Jt);  auto const& Jtr = std::get<0>(Jt);
      std::vector<double> jt( Jte.size() );  oc.reset_sweeps();  H.eval( Jte, jt, leaves, x );  sw = oc.sweeps();
      double et = 0.;  for( size_t k = 0; k < Jte.size(); ++k ) et = std::max( et, std::fabs( jt[k] - drdt[ Jtr[k] ] ) );
      std::cout << "      SFAD in t alone: " << sw.tangent << " tangent, " << sw.jacobian << " Jacobian sweeps; against dRc/dt " << et << "\n";
      check( "op: a derivative in ONE independent (t alone) is a tangent sweep too", Jte.size() == m && sw.tangent == 1 && sw.jacobian == 0 && et <= 1e-13 );
      oc.reset_sweeps();  H.eval( Je, jv, leaves, x );  sw = oc.sweeps();
      check( "op: the Jacobian in all of [xc, t] is still ONE Jacobian sweep, no tangent", sw.jacobian == 1 && sw.tangent == 0 ); }
    // ONE home for the solver in a DAG (mc::FFHOME): the operations that differentiation made are on the solver of the
    // residual's; a DAG may hold a COPY of the solver (OCFEMOL::copy_from), found again by its stamp (OCFEMOL::uid)
    auto census = []( FFGraph const& D, size_t& nRes, size_t& nGrad, size_t& nTan ){
      std::set<OCFEMOL const*> sol;  nRes = nGrad = nTan = 0;
      for( FFOp const* op : D.Ops() ){
        auto const* b = dynamic_cast<FFBaseMOL const*>( op );  if( !b ) continue;
        sol.insert( b->pSolver() );
        nRes += bool( dynamic_cast<FFMOLRES const*>( op ) );  nGrad += bool( dynamic_cast<FFGradMOLRES const*>( op ) );  nTan += bool( dynamic_cast<FFTanMOLRES const*>( op ) );
      }
      return sol; };
    { size_t nR, nG, nT;  auto const sol = census( H, nR, nG, nT );
      std::cout << "      the integrator's DAG: " << nR << " residual, " << nG << " gradient, " << nT << " tangent operations on " << sol.size() << " solver\n";
      check( "home: the gradient and the tangent operations are on the solver of the residual's -- one solver in the DAG, the one given",
             nR == 1 && nG >= 1 && nT >= 1 && sol.size() == 1 && *sol.begin() == &oc ); }
    { auto src = std::make_unique<OCFEMOL>();
      check( "home: OCFEMOL::copy_from sets up a copy with the stamp of its source", src->copy_from( oc ) && oc.uid() && src->uid() == oc.uid() && src->semi_discrete().n_states == n );
      FFGraph HC; std::vector<FFVar> xk( n ); for( auto& v : xk ) v = HC.add_var(); FFVar tk = HC.add_var("t");
      std::vector<FFVar> lk = xk; lk.push_back( tk );
      FFMOLRES RC; std::vector<FFVar> rk = RC( xk, tk, src.get(), FFMOLRES::COPY );
      OCFEMOL const* const held = RC.pSolver();
      check( "home, COPY: the DAG holds its own solver, not the one given", held && held != src.get() && held != &oc && held->uid() == oc.uid() );
      std::vector<FFVar> xs( xk.rbegin(), xk.rend() );
      FFMOLRES RC2; std::vector<FFVar> rk2 = RC2( xs, tk, &oc, FFMOLRES::COPY );
      check( "home, COPY: another insertion of the same content -- other operands, the source of the copy -- finds the solver the DAG holds", RC2.pSolver() == held );
      check( "home, COPY: ... and a solver set up again is another content, with a copy of its own", src->setup() && src->uid() != oc.uid() );
      FFMOLRES RC3; std::vector<FFVar> rk3 = RC3( xk, tk, src.get(), FFMOLRES::COPY );
      check( "home, COPY: ... (the DAG then holds two solvers)", RC3.pSolver() != held && RC3.pSolver() != src.get() );
      src.reset();                                                 // the solver given is destroyed: the DAG has its own
      std::vector<double> rc1( m ), rc3( m ); HC.eval( rk, rc1, lk, x ); HC.eval( rk3, rc3, lk, x );
      double dc = 0.; for( size_t i = 0; i < m; ++i ) dc = std::max( { dc, std::fabs( rc1[i] - r2[i] ), std::fabs( rc3[i] - r2[i] ) } );
      check( "home, COPY: the residual through the DAG equals the source's eval_residual to the bit, the solver given destroyed", dc == 0. );
      // each DAG inserted into another one: a solver that is referred to is shared, a solver that the DAG holds is copied
      FFGraph K; std::vector<FFVar> lK( n+1 ), rK( m ); K.insert( &H, n+1, leaves.data(), lK.data() ); K.insert( &H, m, rc.data(), rK.data() );
      FFGraph KC; std::vector<FFVar> lKC( n+1 ), rKC( m ); KC.insert( &HC, n+1, lk.data(), lKC.data() ); KC.insert( &HC, m, rk.data(), rKC.data() );
      size_t nR, nG, nT;  auto const solK = census( K, nR, nG, nT );  size_t nRC;  auto const solKC = census( KC, nRC, nG, nT );
      std::vector<double> v1( m ), v2( m ); K.eval( rK, v1, lK, x ); KC.eval( rKC, v2, lKC, x );
      double dk = 0.; for( size_t i = 0; i < m; ++i ) dk = std::max( { dk, std::fabs( v1[i] - r2[i] ), std::fabs( v2[i] - r2[i] ) } );
      check( "home, another DAG: the solver referred to (SHALLOW) is shared with it", nR == 1 && solK.size() == 1 && *solK.begin() == &oc );
      check( "home, another DAG: the solver the DAG holds (COPY) is copied for it -- its own, with the same stamp",
             nRC == 1 && solKC.size() == 1 && *solKC.begin() != held && *solKC.begin() != &oc && (*solKC.begin())->uid() == oc.uid() );
      check( "home, another DAG: the same residual to the bit in both", dk == 0. ); }
    // the Ini stream as pointwise expressions in the same DAG (initial_expression -- the vectorised FFMOLINI was retired,
    // the integrator peels INITIAL rows one at a time): each evaluates like eval_initial, and its derivative on the rod
    // (u - 0) is the identity on the target
    auto const& IS = oc.ini_stream();
    std::vector<FFVar> ini;  for( size_t k = 0; k < IS.size(); ++k ) ini.push_back( oc.initial_expression( k, xc, tt ) );
    std::vector<double> i1( ini.size() ), i2( ini.size() ); H.eval( ini, i1, leaves, x ); oc.eval_initial( x[n], x.data(), i2.data() );
    double di = 0.; for( size_t k = 0; k < ini.size(); ++k ) di = std::max( di, std::fabs( i1[k] - i2[k] ) );
    check( "expr: one initial_expression per Ini entry, evaluating like eval_initial", ini.size() == IS.size() && di == 0. );
    auto JI = H.SFAD( ini, leaves ); auto const& Ir = std::get<0>(JI); auto const& Ic = std::get<1>(JI); auto const& Ie = std::get<2>(JI);
    std::vector<double> iv( Ie.size() ); H.eval( Ie, iv, leaves, x );
    bool okI = Ie.size() == IS.size(); double dI = 0.;
    for( size_t k = 0; okI && k < Ie.size(); ++k ){ okI = ( Ic[k] == IS[ Ir[k] ].target ); dI = std::max( dI, std::fabs( iv[k] - 1. ) ); }
    check( "expr: SFAD of the initial expressions is the identity on the targets (rod: u - 0)", okI && dI == 0. );
  }

  // ---- M. the preflight of the declared model (FFModel::_check_model) on rows that each read every state through one
  //         operation: the operation is asked its type a number of times per row that does not grow with the states
  //         the row reads.  (It was asked twice more for every state: the directions consumed by the integrals and
  //         evaluations after a variable were searched again for each variable -- cubic in the size of a semi-discrete
  //         model, most of the time of a 2-D or 3-D setup.)
  {
    std::cout << "\n  M. the preflight: rows that each read all n states through one operation\n";
    size_t a20 = 0, a80 = 0;
    bool const ok20 = preflight_rows( 20, a20 ), ok80 = preflight_rows( 80, a80 );
    std::cout << "      the operation asked its type: n = 20, " << a20 << " times (" << a20/20 << " per row);  n = 80, "
              << a80 << " times (" << a80/80 << " per row)\n";
    check( "preflight: the two models are accepted", ok20 && ok80 );
    check( "preflight: asked as often per row for 80 states as for 20", a20 && a80*20 == a20*80 );
    check( "preflight: ... a handful of times (at most 8)", a20 <= 8*20 && a80 <= 8*80 );
  }

  std::cout << "\n==========  DAESLV_molsetup: " << n_pass << " passed, " << n_fail << " failed -- " << ( n_fail? "FAIL": "ALL PASS" ) << "  ==========\n\n";
  return n_fail? 1: 0;
}

/*--------------------------------------------------------------------------*/
/*-------------------------- File SMOSolver.cpp ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the SMOSolver class.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- IMPLEMENTATION -----------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "SMOSolver.h"

#include <algorithm>

#include <cmath>

#include <map>

#include <numeric>

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------------- CONSTANTS ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// the curvature substituted for a nonpositive one, i.e., for a kernel
/// matrix that is not positive definite
static constexpr double dTau = 1e-12;

/// the tolerance within which a multiplier is snapped to one of its bounds
static constexpr double dSnap = 1e-12;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register SMOSolver in the Solver factory

SMSpp_insert_in_factory_cpp_1( SMOSolver );

/*--------------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

void SMOSolver::set_Block( Block * block )
{
 if( block == f_Block )  // actually doing nothing
  return;                // cowardly and silently return

 Solver::set_Block( block );

 f_solved = false;
 f_value = 0;
 f_b = 0;
 f_iter = 0;
 v_alpha.clear();
 v_G.clear();

 if( ! block ) {
  f_SVM = nullptr;
  return;
  }

 f_SVM = dynamic_cast< SVMBlock * >( block );
 if( ! f_SVM )
  throw( std::invalid_argument( "SMOSolver::set_Block: the Block is not a "
                                "SVMBlock" ) );

 }  // end( SMOSolver::set_Block )

/*--------------------------------------------------------------------------*/

int SMOSolver::compute( bool changedvars )
{
 if( ! f_SVM )
  throw( std::logic_error( "SMOSolver::compute: no SVMBlock is set" ) );

 // the mutex is given back however this ends
 std::unique_lock< Solver > self( *this );

 // the SVMBlock is read_lock()-ed for the whole call, unless the identity
 // of this Solver owns it already, and given back however this ends; one
 // that cannot be locked is reported by the return value
 BlockLock lck( f_SVM , f_id , true );
 if( ! lck )
  return( kBlockLocked );

 /* Find out what has changed since the previous call: a warm start is only
  * possible if every queued Modification allows it, and there is nothing to
  * start from unless a solution has been found already. */

 bool warm = f_solved;

 for( ; ; ) {
  auto mod = pop();
  if( ! mod )
   break;
  if( ! guts_of_poM( mod.get() ) )
   warm = false;
  }

 // realign to the SVMBlock, from the previous solution or from the origin - -

 if( ( ! warm ) || ( ! resync() ) )
  reload();

 const bool was_optimal = f_optimal;

 f_solved = false;
 f_optimal = false;
 f_iter = 0;

 /* If the only thing that has changed is that samples have been *added*, and
  * what was there was optimal, the new multipliers are learnt one at a time
  * along the exact solution path: each of them is grown from zero keeping
  * every other index at its own condition, so that when the last one is done
  * the solution is the optimal one of the new data set and there is nothing
  * left to iterate on [see follow_path()]. The conditions are checked all
  * the same, and the iteration finishes the job if the path has not: an
  * exact statement about a walk of floating point numbers is a statement
  * about what it was meant to do, not about what it did. */

 if( f_path && was_optimal && ( ! f_rmvd ) && ( ! v_new.empty() ) ) {
  bool done = true;
  for( auto c : v_new )
   if( follow_path( c , f_u ) != kOK ) {
    done = false;
    break;
    }

  v_new.clear();

  if( done ) {
   double m = - Inf< double >() , M = Inf< double >();

   if( f_rb ) {   // no equality constraint: each coordinate on its own
    m = 0;
    M = 0;
    for( Index k = 0 ; k < f_N ; ++k ) {
     double pg = v_G[ k ];
     if( ( ( v_alpha[ k ] <= 0 ) && ( pg > 0 ) ) ||
         ( ( v_alpha[ k ] >= f_u ) && ( pg < 0 ) ) )
      pg = 0;
     m = std::max( m , std::abs( pg ) );
     }
    }
   else
    for( Index k = 0 ; k < f_N ; ++k ) {
     const double sk = f_ds[ k ] , gk = - sk * v_G[ k ];
     if( ( sk > 0 ) ? ( v_alpha[ k ] < f_u ) : ( v_alpha[ k ] > 0 ) )
      m = std::max( m , gk );
     if( ( sk > 0 ) ? ( v_alpha[ k ] > 0 ) : ( v_alpha[ k ] < f_u ) )
      M = std::min( M , gk );
     }

   if( m - M <= f_tol ) {   // the path has done the whole job
    path_solution();
    f_solved = true;
    f_optimal = true;

    return( kOK );
    }
   }
  }

 v_new.clear();
 f_rmvd = false;

 int status;
 if( f_rb ) {
  status = solve_box();

  /* With the bias regularised there is no equality constraint, and the bias
   * is just one more component of the weight vector, whence the division by
   * the weight of the regularisation term and the linear term of the primal
   * [see SVMBlock::set_linear_term()]. */
  double sa = 0;
  for( Index k = 0 ; k < f_N ; ++k )
   sa += f_ds[ k ] * v_alpha[ k ];

  f_b = ( sa - f_SVM->get_linear_bias() ) / f_rw;
  }
 else {
  /* The multipliers have to satisfy the equality constraint before the SMO
   * iteration starts, since it keeps s^T alpha where it finds it: they do,
   * unless its right-hand side has just changed or they come from the
   * origin. */
  if( ! restore_equality() ) {
   f_solved = false;
   return( kUnbounded );
   }

  status = solve_with_equality();
  }

 // the value of the dual at the solution: 1/2 alpha^T Q alpha + q^T alpha =
 // 1/2 alpha^T ( G + q ), since G = Q alpha + q
 double v = 0;
 for( Index k = 0 ; k < f_N ; ++k )
  v += v_alpha[ k ] * ( v_G[ k ] + f_dq[ k ] );
 /* The expression above is the one the SMO iteration minimises, i.e., the
  * opposite of the Wolfe dual objective; what has to be reported is the value
  * of the Objective of the SVMBlock, which is the optimal value of the
  * training problem whichever formulation it encodes, the Wolfe dual being
  * written as the maximisation whose value strong duality makes equal to the
  * primal's. Hence the sign, once and for all, with no dependence on what the
  * abstract representation happens to be. */
 f_value = - v / 2 + f_dc;

 f_solved = true;
 f_optimal = ( status == kOK );


 return( status );

 }  // end( SMOSolver::compute )

/*--------------------------------------------------------------------------*/

void SMOSolver::get_var_solution( Configuration * solc )
{
 if( ! f_solved )
  throw( std::logic_error( "SMOSolver::get_var_solution: no solution is "
                           "available" ) );

 auto alpha = v_alpha;  // the Solver keeps its own copy for a re-solve
 f_SVM->set_dual_solution( std::move( alpha ) , f_b );

 // the model is now in the SVMBlock; leave it also where any Solver working
 // on the abstract representation would have left it, if there is one
 f_SVM->set_solution_in_abstract();

 }  // end( SMOSolver::get_var_solution )

/*--------------------------------------------------------------------------*/

Solution * SMOSolver::get_Solution( Configuration * solc )
{
 if( ! f_solved )
  return( nullptr );

 /* A physical Solver produces the Solution its Block keeps the model in,
  * whatever the Configuration says: the Block is asked for that one [see
  * SVMBlock::get_Solution()] rather than the :Solution being constructed by
  * name here, so that a derived :Block is given the chance of answering
  * with its own. */

 SimpleConfiguration< int > physical( 3 );
 auto sol = dynamic_cast< SVMBlockSolution * >(
                                  f_SVM->get_Solution( & physical , true ) );
 if( ! sol )
  throw( std::logic_error( "SMOSolver::get_Solution: the SVMBlock did not "
                           "return a SVMBlockSolution" ) );

 // the multipliers are copied, the Solver keeping its own for a re-solve
 sol->set_dual_model( doubleVec( v_alpha ) , f_b );

 return( sol );

 }  // end( SMOSolver::get_Solution )

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED METHODS ----------------------------*/
/*--------------------------------------------------------------------------*/

bool SMOSolver::guts_of_poM( const Modification * mod )
{
 // a GroupModification allows a warm start only if all of its members do
 if( auto gm = dynamic_cast< const GroupModification * >( mod ) ) {
  bool ok = true;
  for( const auto & sm : gm->sub_Modifications() )
   if( ! guts_of_poM( sm.get() ) )
    ok = false;
  return( ok );
  }

 if( dynamic_cast< const NBModification * >( mod ) )
  return( false );  // everything has changed

 if( auto sm = dynamic_cast< const SVMBlockMod * >( mod ) )
  switch( sm->type() ) {
   case( SVMBlockMod::eChgKernel ):
   case( SVMBlockMod::eChgRegBias ):
    return( false );  // the Hessian of the dual changes as a whole
   case( SVMBlockMod::eChgFeatures ):
    /* With the linear kernel switching a feature off is a rank-one change of
     * the Hessian, which the gradient follows in linear time [see
     * resync_features()]; with any other kernel the Gram matrix has to be
     * computed again anyway, whence there is nothing to save. */
    return( f_SVM->get_kernel_type() == SVMBlock::kLinear );
   case( SVMBlockMod::eAddSamples ):
   case( SVMBlockMod::eRmvSamples ):
    /* The dual index space changes size, but the multipliers of the samples
     * that are still there are still worth starting from: which they are is
     * what the sample map says. */
    compose_smap( mod );
    return( true );
   default:
    return( true );   // only the bounds, the linear term or the diagonal do
   }

 /* An abstract Modification issued by the SVMBlock while changing its own
  * physical representation describes something that the physical Modification
  * issued alongside it has already accounted for. Anything else means that
  * someone has changed the abstract representation directly: since this
  * Solver does not read it, and the physical representation may therefore no
  * longer agree with it, there is nothing better to do than to start over. */

 return( ! mod->concerns_Block() );

 }  // end( SMOSolver::guts_of_poM )

/*--------------------------------------------------------------------------*/

void SMOSolver::compose_smap( const Modification * mod )
{
 /* The map goes from the samples of the data set this Solver is aligned to
  * to those of the current one, so the *first* change starts it as the
  * identity and every other one is composed onto it. */

 if( v_smap.empty() ) {
  v_smap.resize( f_n );
  std::iota( v_smap.begin() , v_smap.end() , Index( 0 ) );
  }

 if( auto rm = dynamic_cast< const SVMBlockRngdMod * >( mod ) ) {
  // samples appended at the end: they were not there before
  const auto rng = rm->rng();
  v_smap.resize( v_smap.size() + ( rng.second - rng.first ) ,
                 Inf< Index >() );
  return;
  }

 if( auto sm = dynamic_cast< const SVMBlockSbstMod * >( mod ) ) {
  // samples removed: the survivors keep their order, hence so does the map
  auto & nms = sm->nms();
  Subset nmap;
  nmap.reserve( v_smap.size() - nms.size() );

  auto rmv = nms.begin();
  for( Index i = 0 ; i < v_smap.size() ; ++i )
   if( ( rmv != nms.end() ) && ( *rmv == i ) )
    ++rmv;
   else
    nmap.push_back( v_smap[ i ] );

  v_smap = std::move( nmap );
  f_rmvd = true;   // what is gone is gone: the previous solution is no longer
  }                // optimal, whence the path cannot be walked from it

 }  // end( SMOSolver::compose_smap )

/*--------------------------------------------------------------------------*/

void SMOSolver::reload( void )
{
 f_n = f_SVM->get_NSamples();
 f_N = f_SVM->get_NDual();
 f_u = f_SVM->get_ub();
 f_rb = f_SVM->get_reg_bias() ? 1 : 0;
 f_d = f_SVM->get_squared_loss() ? 1 / ( 2 * f_SVM->get_C() ) : 0;
 f_rw = f_SVM->get_reg_weight();

 v_s = f_SVM->get_dual_signs();
 v_di_c = f_SVM->get_dual_samples();
 v_afeat_c = f_SVM->get_active_features();

 /* The sample of each dual index is read out of the *copy*, and not out of
  * the SVMBlock, because the shrinking reorders the dual indices [see
  * swap_index()]; the copy is put back in the order of the SVMBlock before
  * compute() returns. */
 f_di = v_di_c.data();

 /* The linear term of the primal shifts the linear coefficients of the dual,
  * moves the right-hand side of the equality constraint and adds a constant
  * to the value [see SVMBlock::set_linear_term()]: it is folded into the data
  * of the dual once and for all here, so that the algorithm need not know
  * about it. */
 v_q = f_SVM->get_dual_costs();
 { doubleVec shift;
   f_SVM->get_dual_shifts( shift );
   for( Index k = 0 ; k < f_N ; ++k )
    v_q[ k ] -= shift[ k ];
   }

 f_mu = f_rb ? 0 : f_SVM->get_linear_bias();
 f_dc = f_SVM->get_dual_constant();
 f_ds = v_s.data();
 f_dq = v_q.data();

 v_smap.clear();   // whatever has changed, this is a fresh start
 v_new.clear();
 f_rmvd = false;

 // start from the origin, where the gradient is just the linear term
 v_alpha.assign( f_N , 0 );
 v_G = v_q;

 fill_diagonal();

 }  // end( SMOSolver::reload )

/*--------------------------------------------------------------------------*/

bool SMOSolver::resample( void )
{
 /* The dual index space has changed size, samples having been added or
  * removed: each new dual index is matched with the old one that referred to
  * the same sample with the same sign, since that is all that identifies it
  * [see the comments to SVMBlock]. The multiplier of a dual index that
  * survives is kept, that of a new one starts at zero. */

 const Index N = f_SVM->get_NDual();
 auto & di = f_SVM->get_dual_samples();
 auto & s = f_SVM->get_dual_signs();
 auto & q = f_SVM->get_dual_costs();

 if( ( di.size() != N ) || ( v_smap.size() != f_SVM->get_NSamples() ) )
  return( false );

 std::map< std::pair< Index , bool > , Index > o_k;
 for( Index k = 0 ; k < v_di_c.size() ; ++k )
  o_k[ { v_di_c[ k ] , v_s[ k ] > 0 } ] = k;

 doubleVec n_alpha( N , 0 );
 Subset newidx;

 for( Index k = 0 ; k < N ; ++k ) {
  const Index i = v_smap[ di[ k ] ];
  if( i == Inf< Index >() ) {  // a new sample: its multiplier starts at zero
   newidx.push_back( k );
   continue;
   }

  auto it = o_k.find( { i , s[ k ] > 0 } );
  if( it != o_k.end() )
   n_alpha[ k ] = v_alpha[ it->second ];
  else
   newidx.push_back( k );      // a dual index that was not there before
  }

 // the data of the dual, which is the new one from here on
 f_n = f_SVM->get_NSamples();
 f_N = N;
 f_u = f_SVM->get_ub();
 f_d = f_SVM->get_squared_loss() ? 1 / ( 2 * f_SVM->get_C() ) : 0;
 f_rw = f_SVM->get_reg_weight();
 v_s = s;
 v_q = q;
 v_di_c = di;
 f_ds = v_s.data();
 f_dq = v_q.data();
 f_di = v_di_c.data();
 v_alpha = std::move( n_alpha );
 v_new = std::move( newidx );
 v_smap.clear();

 /* Removing a sample whose multiplier was nonzero leaves the equality
  * constraint violated, and SMO starts from a feasible point: the excess is
  * given back to the multipliers that can absorb it, which keeps the start
  * as close as possible to the previous solution instead of throwing it
  * away. Nothing to do without the equality constraint, i.e., with the bias
  * regularised. */

 if( ! f_rb ) {
  double delta = 0;
  for( Index k = 0 ; k < f_N ; ++k )
   delta += v_s[ k ] * v_alpha[ k ];

  for( Index k = 0 ; ( k < f_N ) && ( std::abs( delta ) > dSnap ) ; ++k ) {
   // how much this multiplier can move in the direction that reduces the
   // violation, i.e., down if its sign agrees with the excess and up if not
   const double room = ( ( v_s[ k ] > 0 ) == ( delta > 0 ) )
                       ? v_alpha[ k ] : f_u - v_alpha[ k ];
   if( room <= 0 )
    continue;

   const double step = std::min( room , std::abs( delta ) );
   v_alpha[ k ] += ( ( v_s[ k ] > 0 ) == ( delta > 0 ) ) ? - step : step;
   delta -= ( ( v_s[ k ] > 0 ) == ( delta > 0 ) ) ? v_s[ k ] * step
                                                  : - v_s[ k ] * step;
   }

  if( std::abs( delta ) > dSnap )   // it could not be absorbed
   return( false );                 // start over
  }

 /* The gradient is recomputed rather than updated: a change of the dual
  * index space touches every entry, and one pass over the Gram matrix, which
  * is cached and has just been extended or compacted rather than recomputed,
  * costs a fraction of the sweeps the re-optimization would take anyway. */

 v_G = v_q;
 for( Index k = 0 ; k < f_N ; ++k ) {
  const double ak = v_alpha[ k ];
  if( ! ak )
   continue;
  for( Index l = 0 ; l < f_N ; ++l )
   v_G[ l ] += Q( l , k ) * ak;
  }

 return( true );

 }  // end( SMOSolver::resample )

/*--------------------------------------------------------------------------*/

bool SMOSolver::resync_features( void )
{
 auto & af = f_SVM->get_active_features();

 if( af == v_afeat_c )   // the kernel reads what it read
  return( true );

 if( f_SVM->get_kernel_type() != SVMBlock::kLinear )
  return( false );

 const Index m = f_SVM->get_NFeatures();

 /* Which features have changed state, and with which sign each of them enters
  * the correction: with the linear kernel the feature j contributes the term
  * V_j V_j^T / rw to the Hessian of the dual, V_{kj} = s_k x_{i(k)j}, whence
  * switching it off subtracts that term and switching it back on adds it. */

 std::vector< char > was( m , 1 );
 if( ! v_afeat_c.empty() ) {
  was.assign( m , 0 );
  for( auto j : v_afeat_c )
   was[ j ] = 1;
  }

 doubleVec Vj( f_N );

 for( Index j = 0 ; j < m ; ++j ) {
  const bool is = f_SVM->is_active_feature( j );
  if( bool( was[ j ] ) == is )
   continue;

  // the column of the feature and what the multipliers make of it
  double t = 0;
  for( Index k = 0 ; k < f_N ; ++k ) {
   t += v_alpha[ k ] * ( Vj[ k ] = v_s[ k ]
                                  * f_SVM->get_x( f_di[ k ] )[ j ] );
   }

  const double c = ( is ? t : - t ) / f_rw;
  for( Index k = 0 ; k < f_N ; ++k )
   v_G[ k ] += c * Vj[ k ];
  }

 v_afeat_c = af;

 return( true );

 }  // end( SMOSolver::resync_features )

/*--------------------------------------------------------------------------*/

bool SMOSolver::resync( void )
{
 if( ( v_alpha.size() != f_N ) || ( v_G.size() != f_N ) ||
     ( v_s.size() != f_N ) || ( v_q.size() != f_N ) ||
     ( f_rb != ( f_SVM->get_reg_bias() ? 1 : 0 ) ) )
  return( false );

 // samples have been added or removed: the multipliers of those that are
 // still there are realigned to the new dual index space, and the gradient
 // is recomputed from them
 if( ! v_smap.empty() ) {
  if( ! resample() )
   return( false );
  }
 else {
  // the size and the structure of the dual have to be the same
  if( ( f_N != f_SVM->get_NDual() ) || ( f_n != f_SVM->get_NSamples() ) )
   return( false );

  // and so have the signs, which are all over the Hessian
  auto & s = f_SVM->get_dual_signs();
  if( ! std::equal( s.begin() , s.end() , v_s.begin() ) )
   return( false );
  }

 v_di_c = f_SVM->get_dual_samples();
 f_di = v_di_c.data();

 /* The features the kernel reads are taken care of first, the correction
  * being written in terms of the Gram matrix as it was; a resample() has
  * rather recomputed the gradient already, and with it the change. */

 if( v_smap.empty() ) {
  if( ! resync_features() )
   return( false );
  }
 else
  v_afeat_c = f_SVM->get_active_features();

 /* The gradient G = Q alpha + q is affine in the multipliers, in the linear
  * term and in the diagonal alike, whence each of the three changes below is
  * followed exactly, and in O( N ) time. They are applied in the order in
  * which they compose: the scaling uses the previous linear term, and the
  * diagonal the scaled multipliers. */

 const double u = f_SVM->get_ub();

 if( u < Inf< double >() ) {
  double mx = 0;
  for( auto ak : v_alpha )
   mx = std::max( mx , ak );

  if( mx > u ) {
   /* The multipliers are scaled, rather than clipped, so that they keep
    * satisfying the equality constraint, which is homogeneous; scaling them
    * by rho gives the gradient rho ( G - q ) + q. */
   const double rho = u / mx;
   for( Index k = 0 ; k < f_N ; ++k ) {
    v_G[ k ] = rho * ( v_G[ k ] - v_q[ k ] ) + v_q[ k ];
    v_alpha[ k ] *= rho;
    }
   }
  }

 f_u = u;

 /* The weight of the regularisation term divides the Hessian, hence changing
  * it scales the part of the gradient that comes from it: G - q - d alpha is
  * the Gram part, which is what gets rescaled. */

 const double rw = f_SVM->get_reg_weight();

 if( rw != f_rw ) {
  const double rho = f_rw / rw;
  for( Index k = 0 ; k < f_N ; ++k ) {
   const double dk = f_d * v_alpha[ k ];
   v_G[ k ] = rho * ( v_G[ k ] - v_q[ k ] - dk ) + dk + v_q[ k ];
   }
  f_rw = rw;
  }

 auto & q = f_SVM->get_dual_costs();

 doubleVec shift;
 f_SVM->get_dual_shifts( shift );

 for( Index k = 0 ; k < f_N ; ++k ) {
  const double qk = q[ k ] - shift[ k ];
  if( qk != v_q[ k ] ) {
   v_G[ k ] += qk - v_q[ k ];
   v_q[ k ] = qk;
   }
  }

 f_mu = f_rb ? 0 : f_SVM->get_linear_bias();
 f_dc = f_SVM->get_dual_constant();

 const double d = f_SVM->get_squared_loss() ? 1 / ( 2 * f_SVM->get_C() ) : 0;

 if( d != f_d ) {
  for( Index k = 0 ; k < f_N ; ++k )
   v_G[ k ] += ( d - f_d ) * v_alpha[ k ];
  f_d = d;
  }

 fill_diagonal();   // it depends on all of the above

 return( true );

 }  // end( SMOSolver::resync )

/*--------------------------------------------------------------------------*/

bool SMOSolver::restore_equality( void )
{
 double sa = 0;
 for( Index k = 0 ; k < f_N ; ++k )
  sa += f_ds[ k ] * v_alpha[ k ];

 double diff = f_mu - sa;   // how much s^T alpha has to change

 const double eps = 1e-10 * ( 1 + std::abs( f_mu ) );

 /* One multiplier at a time is moved as far as its bounds allow in the
  * direction that reduces the residual, which takes the fewest of them that
  * can do it; the gradient is updated along with each of them, exactly as
  * the SMO step does. Closing the residual with the multiplier k costs
  * G_k s_k diff to the first order, whence the one that is moved is the one
  * for which this is smallest: this is what keeps the point the iteration
  * starts from a good one, and it is all the more so when the multipliers
  * are unbounded above, in which case any one of them could do it alone. */

 while( std::abs( diff ) > eps ) {
  Index h = f_N;
  double best = Inf< double >();

  for( Index k = 0 ; k < f_N ; ++k ) {
   const double sk = f_ds[ k ];
   const double room = ( diff * sk > 0 ) ? f_u - v_alpha[ k ] : v_alpha[ k ];
   if( room <= 0 )
    continue;

   const double cost = v_G[ k ] * sk * diff;
   if( cost < best ) { best = cost; h = k; }
   }

  if( h == f_N )   // no multiplier can be moved any further
   return( false );

  const double sh = f_ds[ h ];
  double t = diff * sh;   // the move that would close the residual at once

  t = std::max( - v_alpha[ h ] , std::min( t , f_u - v_alpha[ h ] ) );

  if( ! t )   // the room there is is below the precision of the sum
   return( false );

  v_alpha[ h ] += t;
  diff -= sh * t;

  const double * Kh = f_SVM->get_K_row_full( f_di[ h ] );
  const double dh = sh * t / f_rw;

  for( Index l = 0 ; l < f_N ; ++l )
   v_G[ l ] += f_ds[ l ] * ( Kh[ f_di[ l ] ] + f_rb ) * dh;

  if( f_d )   // the diagonal term is not part of the kernel expansion
   v_G[ h ] += f_d * t;
  }

 return( true );

 }  // end( SMOSolver::restore_equality )

/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*--------------------- THE EXACT SOLUTION PATH ----------------------------*/
/*--------------------------------------------------------------------------*/

/* The optimality conditions of the dual, written in the form the path walks
 * them, read: with h_k = G_k + s_k b, where b is the multiplier of the
 * equality constraint,
 *
 *   alpha_k = 0      ==>  h_k >= 0
 *   0 < alpha_k < u  ==>  h_k =  0        ( a *free* index, on the margin )
 *   alpha_k = u      ==>  h_k <= 0
 *
 * which is the same thing the SMO iteration checks as
 * max { g_i : i in I_up } <= min { g_j : j in I_low } with g_k = - s_k G_k
 * and b the common value at optimality. */

bool SMOSolver::factor_free_system( const Subset & S )
{
 const Index nb = f_rb ? 0 : 1;   // the border row, if there is an equality
 const Index dim = S.size() + nb;

 f_Rdim = dim;
 f_Rupd = 0;
 v_R.assign( dim * dim , 0 );

 if( ! dim )   // nothing moves with c, and nothing has to
  return( true );

 /* The matrix, the border row first and the margin set after it, and the
  * identity beside it: the elimination turns the first into the identity and
  * the second into the inverse. */

 doubleVec A( dim * dim , 0 );

 for( Index i = 0 ; i < S.size() ; ++i ) {
  for( Index j = 0 ; j < S.size() ; ++j )
   A[ ( i + nb ) * dim + j + nb ] = Q( S[ i ] , S[ j ] );

  if( nb ) {
   A[ ( i + nb ) * dim ] = f_ds[ S[ i ] ];
   A[ i + nb ] = f_ds[ S[ i ] ];
   }
  }

 for( Index i = 0 ; i < dim ; ++i )
  v_R[ i * dim + i ] = 1;

 // Gauss-Jordan elimination with partial pivoting - - - - - - - - - - - - -

 for( Index k = 0 ; k < dim ; ++k ) {
  Index p = k;
  for( Index i = k + 1 ; i < dim ; ++i )
   if( std::abs( A[ i * dim + k ] ) > std::abs( A[ p * dim + k ] ) )
    p = i;

  if( std::abs( A[ p * dim + k ] ) < 1e-12 )
   return( false );   // singular: the path cannot be followed from here

  if( p != k )
   for( Index j = 0 ; j < dim ; ++j ) {
    std::swap( A[ p * dim + j ] , A[ k * dim + j ] );
    std::swap( v_R[ p * dim + j ] , v_R[ k * dim + j ] );
    }

  const double pv = A[ k * dim + k ];
  for( Index j = 0 ; j < dim ; ++j ) {
   A[ k * dim + j ] /= pv;
   v_R[ k * dim + j ] /= pv;
   }

  for( Index i = 0 ; i < dim ; ++i ) {
   if( i == k )
    continue;

   const double f = A[ i * dim + k ];
   if( ! f )
    continue;

   for( Index j = 0 ; j < dim ; ++j ) {
    A[ i * dim + j ] -= f * A[ k * dim + j ];
    v_R[ i * dim + j ] -= f * v_R[ k * dim + j ];
    }
   }
  }

 return( true );

 }  // end( SMOSolver::factor_free_system )

/*--------------------------------------------------------------------------*/

bool SMOSolver::add_to_free_system( const Subset & S , Index k )
{
 const Index nb = f_rb ? 0 : 1;
 const Index dim = f_Rdim;        // the order S and the border make up

 // the column of k against the system as it is, and R times it - - - - - - -

 doubleVec u( dim );
 if( nb )
  u[ 0 ] = f_ds[ k ];

 for( Index i = 0 ; i < S.size() ; ++i )
  u[ i + nb ] = Q( S[ i ] , k );

 doubleVec v( dim );
 for( Index i = 0 ; i < dim ; ++i ) {
  double vi = 0;
  for( Index j = 0 ; j < dim ; ++j )
   vi += v_R[ i * dim + j ] * u[ j ];

  v[ i ] = vi;
  }

 double gamma = Q( k , k );
 for( Index i = 0 ; i < dim ; ++i )
  gamma -= u[ i ] * v[ i ];

 if( std::abs( gamma ) < 1e-12 )
  return( false );   // the extended matrix is singular

 // the bordering formula- - - - - - - - - - - - - - - - - - - - - - - - - -

 const Index nd = dim + 1;
 doubleVec R( nd * nd );

 for( Index i = 0 ; i < dim ; ++i ) {
  for( Index j = 0 ; j < dim ; ++j )
   R[ i * nd + j ] = v_R[ i * dim + j ] + v[ i ] * v[ j ] / gamma;

  R[ i * nd + dim ] = R[ dim * nd + i ] = - v[ i ] / gamma;
  }

 R[ dim * nd + dim ] = 1 / gamma;

 v_R = std::move( R );
 f_Rdim = nd;
 ++f_Rupd;

 return( true );

 }  // end( SMOSolver::add_to_free_system )

/*--------------------------------------------------------------------------*/

bool SMOSolver::rmv_from_free_system( Index p )
{
 const Index dim = f_Rdim;
 const double pv = v_R[ p * dim + p ];

 if( std::abs( pv ) < 1e-12 )
  return( false );

 const Index nd = dim - 1;
 doubleVec R( nd * nd );

 for( Index i = 0 , ii = 0 ; i < dim ; ++i ) {
  if( i == p )
   continue;

  for( Index j = 0 , jj = 0 ; j < dim ; ++j ) {
   if( j == p )
    continue;

   R[ ii * nd + jj ] = v_R[ i * dim + j ]
                       - ( v_R[ i * dim + p ] * v_R[ p * dim + j ] ) / pv;
   ++jj;
   }

  ++ii;
  }

 v_R = std::move( R );
 f_Rdim = nd;
 ++f_Rupd;

 return( true );

 }  // end( SMOSolver::rmv_from_free_system )

/*--------------------------------------------------------------------------*/

void SMOSolver::apply_free_inverse( const Subset & S , Index c ,
                                    doubleVec & beta , double & beta_b ) const
{
 const Index nb = f_rb ? 0 : 1;
 const Index dim = f_Rdim;

 beta.assign( S.size() , 0 );
 beta_b = 0;

 if( ! dim )
  return;

 doubleVec r( dim );
 if( nb )
  r[ 0 ] = - f_ds[ c ];

 for( Index i = 0 ; i < S.size() ; ++i )
  r[ i + nb ] = - Q( S[ i ] , c );

 for( Index i = 0 ; i < dim ; ++i ) {
  double x = 0;
  for( Index j = 0 ; j < dim ; ++j )
   x += v_R[ i * dim + j ] * r[ j ];

  if( i < nb )
   beta_b = x;
  else
   beta[ i - nb ] = x;
  }
 }  // end( SMOSolver::apply_free_inverse )

/*--------------------------------------------------------------------------*/

bool SMOSolver::solve_free_system( const Subset & S , Index c ,
                                   doubleVec & beta , double & beta_b ) const
{
 const Index ns = S.size();
 const Index nb = f_rb ? 0 : 1;   // the border row, if there is an equality
 const Index dim = ns + nb;

 beta.assign( ns , 0 );
 beta_b = 0;

 if( ! dim )   // nothing moves with c, and nothing has to
  return( true );

 std::vector< double > A( dim * dim , 0 ) , r( dim );

 for( Index i = 0 ; i < ns ; ++i ) {
  for( Index j = 0 ; j < ns ; ++j )
   A[ i * dim + j ] = Q( S[ i ] , S[ j ] );

  if( nb )
   A[ i * dim + ns ] = f_ds[ S[ i ] ];

  r[ i ] = - Q( S[ i ] , c );
  }

 if( nb ) {
  for( Index j = 0 ; j < ns ; ++j )
   A[ ns * dim + j ] = f_ds[ S[ j ] ];

  r[ ns ] = - f_ds[ c ];
  }

 // Gaussian elimination with partial pivoting- - - - - - - - - - - - - - - -

 for( Index k = 0 ; k < dim ; ++k ) {
  Index p = k;
  for( Index i = k + 1 ; i < dim ; ++i )
   if( std::abs( A[ i * dim + k ] ) > std::abs( A[ p * dim + k ] ) )
    p = i;

  if( std::abs( A[ p * dim + k ] ) < 1e-12 )
   return( false );   // singular: the path cannot be followed from here

  if( p != k ) {
   for( Index j = k ; j < dim ; ++j )
    std::swap( A[ p * dim + j ] , A[ k * dim + j ] );
   std::swap( r[ p ] , r[ k ] );
   }

  for( Index i = k + 1 ; i < dim ; ++i ) {
   const double f = A[ i * dim + k ] / A[ k * dim + k ];
   if( ! f )
    continue;

   for( Index j = k ; j < dim ; ++j )
    A[ i * dim + j ] -= f * A[ k * dim + j ];

   r[ i ] -= f * r[ k ];
   }
  }

 for( Index k = dim ; k-- > 0 ; ) {
  double v = r[ k ];
  for( Index j = k + 1 ; j < dim ; ++j )
   v -= A[ k * dim + j ] * ( ( j < ns ) ? beta[ j ] : beta_b );

  v /= A[ k * dim + k ];

  if( k < ns )
   beta[ k ] = v;
  else
   beta_b = v;
  }

 return( true );

 }  // end( SMOSolver::solve_free_system )

/*--------------------------------------------------------------------------*/

int SMOSolver::follow_path( Index c , double to )
{
 static const double dPEps = 1e-9;    // what counts as being at a bound
 static const double dPZero = 1e-12;  // what counts as no movement at all

 const Index maxev = 10 * f_N + 100;  // a path that long is a path gone wrong

 /* The quantity the conditions are written in: with the equality constraint
  * it is the gradient shifted by the bias, which is its multiplier, and
  * without it, i.e. with the bias regularised, the gradient itself, the
  * conditions of a box being the ones of each coordinate on its own. */

 auto hof = [ this ]( Index k ) {
  return( f_rb ? v_G[ k ] : v_G[ k ] + f_ds[ k ] * f_b );
  };

 /* Whoever is pinned is not part of the problem the walk is in: its
  * multiplier is zero and stays there, so it neither joins the margin nor
  * stops anything [see unlearn( Subset )]. */

 auto pin = [ this ]( Index k ) {
  return( ( ! v_pin.empty() ) && v_pin[ f_di[ k ] ] );
  };

 /* The margin set and the inverse of its system are kept across the events,
  * each of which changes the set by one index at most: they are computed
  * from the state only when the walk starts, when an update fails or when
  * one has been done often enough for its error to be worth wiping out. */

 Subset S;
 std::vector< bool > in_S( f_N , false );
 bool refactor = true;   // the margin set has to be read off the state
 bool haveR = false;     // the inverse is there and matches the margin set
 Index taken = 0;        // the events this walk has taken
 doubleVec beta;
 double beta_b = 0;

 for( Index ev = 0 ; ev < maxev ; ++ev ) {

  // where the multiplier of c has to go, and whether it is there already- -

  const double dist = to - v_alpha[ c ];
  const double dir = ( dist > 0 ) ? 1 : -1;

  if( std::abs( dist ) <= dPZero )
   return( kOK );                  // it has arrived

  const double hc = hof( c );

  if( ( dir > 0 ) && ( hc >= - dPEps ) )
   return( kOK );                  // its own condition holds where it is

  // how the free multipliers and the bias follow it - - - - - - - - - - - -

  /* The margin: the indices whose multiplier is strictly inside its bounds
   * and *also* those that sit at a bound with their own condition holding
   * with equality, which is where a previous event has left them. The latter
   * are on the margin exactly as the former, they simply cannot leave their
   * bound on the wrong side, which is what the pruning below sees to. */

  if( refactor ) {
   S.clear();
   in_S.assign( f_N , false );

   for( Index k = 0 ; k < f_N ; ++k ) {
    if( ( k == c ) || pin( k ) )
     continue;

    if( ( ( v_alpha[ k ] > dPEps ) && ( v_alpha[ k ] < f_u - dPEps ) ) ||
        ( std::abs( hof( k ) ) <= dPEps ) ) {
     in_S[ k ] = true;
     S.push_back( k );
     }
    }

   refactor = false;
   haveR = false;
   }

  if( S.empty() && ( ! f_rb ) ) {
   /* No multiplier can absorb the movement of c and keep s^T alpha where it
    * is: what moves is the bias alone, until some index stops satisfying its
    * own condition and becomes free, and from there the walk resumes. The
    * bias moves as dir * s_c, which raises h_c when alpha_c is to grow and
    * lowers it when alpha_c is to be driven to zero. */

   const double bdir = dir * f_ds[ c ];
   double mag = Inf< double >();
   Index who = f_N;

   for( Index k = 0 ; k < f_N ; ++k ) {
    if( ( k == c ) || pin( k ) )
     continue;

    const double dh = f_ds[ k ] * bdir;   // how h_k moves per unit of bias
    if( std::abs( dh ) <= dPZero )
     continue;

    const double t = - hof( k ) / dh;
    if( ( t > dPZero ) && ( t < mag ) ) { mag = t; who = k; }
    }

   // when learning, the bias only has to move until c is happy, if that
   // comes first; when unlearning the target is alpha_c = 0, not h_c = 0
   if( dir > 0 ) {
    const double tc = - hc / ( f_ds[ c ] * bdir );
    if( ( tc > 0 ) && ( tc <= mag ) ) {
     f_b += bdir * tc;
     return( kOK );
     }
    }

   if( who == f_N )   // nothing stops the bias: the dual is unbounded
    return( kError );

   f_b += bdir * mag;
   refactor = true;   // whoever has stopped it is on the margin now
   continue;
   }

  /* Whoever is at a bound and would be pushed out of it is not on the margin
   * after all: it leaves and the direction is computed again, which can only
   * happen as many times as there are indices on it. */

  const Index nb = f_rb ? 0 : 1;   // the slot the border takes up

  /* From the second event on, the walk carries the inverse of the system and
   * follows the margin set with rank-one updates: building it costs more
   * than one solve, hence a walk that ends at its first event never does. */

  if( taken && ( ! haveR ) )
   haveR = factor_free_system( S );

  for( ; ; ) {
   if( haveR )
    apply_free_inverse( S , c , beta , beta_b );
   else
    if( ! solve_free_system( S , c , beta , beta_b ) )
     return( kError );

   Subset kept , gone;
   kept.reserve( S.size() );

   for( Index i = 0 ; i < S.size() ; ++i ) {
    const Index k = S[ i ];
    const double db = beta[ i ] * dir;

    if( ( ( v_alpha[ k ] <= dPEps ) && ( db < - dPZero ) ) ||
        ( ( v_alpha[ k ] >= f_u - dPEps ) && ( db > dPZero ) ) ) {
     in_S[ k ] = false;
     gone.push_back( i + nb );
     continue;
     }

    kept.push_back( k );
    }

   if( gone.empty() )
    break;

   // dropped from the last on, so that the slots before it do not move
   bool ok = true;
   if( haveR )
    for( Index i = gone.size() ; i-- > 0 ; )
     if( ! rmv_from_free_system( gone[ i ] ) ) {
      ok = false;
      break;
      }

   S = std::move( kept );

   if( ! ok )
    if( ! ( haveR = factor_free_system( S ) ) )
     return( kError );
   }

  /* The direction in which the whole state moves: the multipliers of the
   * free indices by beta, the bias by beta_b and, through them, the gradient
   * of every index by the corresponding column of the Hessian. */

  doubleVec w( f_N );
  for( Index k = 0 ; k < f_N ; ++k ) {
   double wk = Q( k , c );
   for( Index i = 0 ; i < S.size() ; ++i )
    wk += Q( k , S[ i ] ) * beta[ i ];
   w[ k ] = wk;
   }

  auto gof = [ & ]( Index k ) {   // how h_k moves per unit of movement of c
   return( f_rb ? w[ k ] : w[ k ] + f_ds[ k ] * beta_b );
   };

  // the first event along it- - - - - - - - - - - - - - - - - - - - - - - -

  double mag = std::abs( dist );   // the multiplier of c reaching its target
  int what = 0;
  Index who = f_N;

  { const double gc = gof( c ) * dir;   // c satisfying its own condition
    if( ( dir > 0 ) && ( gc > dPZero ) ) {
     const double t = - hc / gc;
     if( ( t >= 0 ) && ( t < mag ) ) { mag = t; what = 1; }
     }
    }

  for( Index i = 0 ; i < S.size() ; ++i ) {   // a free multiplier bound
   const double db = beta[ i ] * dir;
   if( std::abs( db ) <= dPZero )
    continue;

   const Index k = S[ i ];
   const double room = ( db > 0 ) ? ( f_u - v_alpha[ k ] ) : v_alpha[ k ];
   const double t = room / std::abs( db );
   if( t < mag ) { mag = t; what = 2; who = k; }
   }

  for( Index k = 0 ; k < f_N ; ++k ) {   // an index reaching the margin
   if( ( k == c ) || in_S[ k ] || pin( k ) )
    continue;

   const double dh = gof( k ) * dir;
   if( std::abs( dh ) <= dPZero )
    continue;

   const double t = - hof( k ) / dh;
   if( ( t > dPZero ) && ( t < mag ) ) { mag = t; what = 3; who = k; }
   }

  if( ! ( mag < Inf< double >() ) )   // nothing stops the walk
   return( kError );

  // walk that far - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  const double da = dir * mag;

  v_alpha[ c ] += da;
  for( Index i = 0 ; i < S.size() ; ++i )
   v_alpha[ S[ i ] ] += beta[ i ] * da;

  f_b += beta_b * da;

  for( Index k = 0 ; k < f_N ; ++k )
   v_G[ k ] += w[ k ] * da;

  // snap to the bounds, so that the free set is what it looks like- - - - -

  auto snap = [ this ]( Index k ) {
   if( v_alpha[ k ] < dPEps )
    v_alpha[ k ] = 0;
   else
    if( v_alpha[ k ] > f_u - dPEps )
     v_alpha[ k ] = f_u;
   };

  snap( c );
  for( auto k : S )
   snap( k );

  if( what == 2 )
   snap( who );

  ++f_iter;
  ++taken;

  if( what == 1 )   // c is on the margin: nothing more is asked of it
   return( kOK );

  /* The index that has reached the margin joins the margin set, and the
   * inverse follows it with a rank-one update; the one that has reached a
   * bound stays, its own condition holding there with equality, and leaves
   * only when the direction would push it out, which the pruning sees to.
   * The inverse is computed again from scratch every so many updates, so
   * that what each of them loses in accuracy does not pile up. */

  if( what == 3 ) {
   if( haveR && ( ! add_to_free_system( S , who ) ) )
    refactor = true;
   else {
    S.push_back( who );
    in_S[ who ] = true;
    }
   }

  if( haveR && ( f_Rupd > 2 * f_Rdim + 20 ) )
   haveR = factor_free_system( S );
  }

 return( kError );   // the path did not end where it should have

 }  // end( SMOSolver::follow_path )

/*--------------------------------------------------------------------------*/

void SMOSolver::path_solution( void )
{
 /* With the bias regularised there is no equality constraint, hence no
  * multiplier of it: the bias is one more component of the model and is read
  * off the multipliers, exactly as compute() does after the iteration. */

 if( f_rb ) {
  double sa = 0;
  for( Index k = 0 ; k < f_N ; ++k )
   sa += f_ds[ k ] * v_alpha[ k ];

  f_b = ( sa - f_SVM->get_linear_bias() ) / f_rw;
  }

 // the value of the dual at the solution: 1/2 alpha^T ( G + q )
 double v = 0;
 for( Index k = 0 ; k < f_N ; ++k )
  v += v_alpha[ k ] * ( v_G[ k ] + f_dq[ k ] );

 f_value = - v / 2 + f_dc;

 }  // end( SMOSolver::path_solution )

/*--------------------------------------------------------------------------*/

int SMOSolver::unlearn( const Subset & samples )
{
 if( ! f_SVM )
  throw( std::logic_error( "SMOSolver::unlearn: no SVMBlock is set" ) );

 if( ! f_solved )
  throw( std::logic_error( "SMOSolver::unlearn: there is no solution to "
                           "unlearn a sample from" ) );

 for( auto i : samples )
  if( i >= f_n )
   throw( std::invalid_argument( "SMOSolver::unlearn: no such sample" ) );

 if( samples.empty() )
  return( kOK );

 lock();

 f_iter = 0;
 int status = kOK;

 /* The whole set is pinned before the first walk: a walk keeps every index
  * that is not pinned at its own optimality condition, hence one that has
  * been unlearnt already would be let back in as soon as its condition stops
  * holding, and the problem without those samples cannot do that. */

 v_pin.assign( f_n , false );
 for( auto i : samples )
  v_pin[ i ] = true;

 /* A sample has one multiplier in a classification problem and two in a
  * regression one, and at most one of the two is nonzero: each of them is
  * driven to zero in turn, the ones that are there already costing nothing.
  */

 for( Index k = 0 ; ( k < f_N ) && ( status == kOK ) ; ++k )
  if( v_pin[ f_di[ k ] ] )
   status = follow_path( k , 0 );

 v_pin.clear();

 if( status == kOK ) {
  path_solution();
  }
 else
  f_solved = false;

 /* What is left is the optimum of the problem *without* that sample, which
  * is not the one of the SVMBlock: whoever adds samples after this cannot
  * learn them along the path, there being no optimum to walk away from [see
  * compute()]. */

 f_optimal = false;

 unlock();

 return( status );

 }  // end( SMOSolver::unlearn )

/*--------------------------------------------------------------------------*/

int SMOSolver::relearn( const Subset & samples )
{
 if( ! f_SVM )
  throw( std::logic_error( "SMOSolver::relearn: no SVMBlock is set" ) );

 if( ! f_solved )
  throw( std::logic_error( "SMOSolver::relearn: there is no solution to "
                           "learn a sample into" ) );

 for( auto i : samples )
  if( i >= f_n )
   throw( std::invalid_argument( "SMOSolver::relearn: no such sample" ) );

 if( samples.empty() )
  return( kOK );

 lock();

 f_iter = 0;
 int status = kOK;

 /* The set starts out pinned, as it is out of the problem, and each sample
  * is unpinned right before its own multiplier is grown: the walk that puts
  * one back must not see those that are still out. */

 v_pin.assign( f_n , false );
 for( auto i : samples )
  v_pin[ i ] = true;

 for( auto i : samples ) {
  v_pin[ i ] = false;

  for( Index k = 0 ; ( k < f_N ) && ( status == kOK ) ; ++k )
   if( f_di[ k ] == i )
    status = follow_path( k , f_u );

  if( status != kOK )
   break;
  }

 v_pin.clear();

 if( status == kOK )
  path_solution();
 else
  f_solved = false;

 /* The solution is the one of the whole training problem again, but saying
  * so is compute()'s business, which checks the conditions rather than
  * trusting a walk of floating point numbers. */

 f_optimal = false;

 unlock();

 return( status );

 }  // end( SMOSolver::relearn )

/*--------------------------------------------------------------------------*/

void SMOSolver::swap_index( Index a , Index b )
{
 if( a == b )
  return;

 std::swap( v_alpha[ a ] , v_alpha[ b ] );
 std::swap( v_G[ a ] , v_G[ b ] );
 std::swap( v_QD[ a ] , v_QD[ b ] );
 std::swap( v_s[ a ] , v_s[ b ] );
 std::swap( v_q[ a ] , v_q[ b ] );
 std::swap( v_di_c[ a ] , v_di_c[ b ] );
 std::swap( v_perm[ a ] , v_perm[ b ] );

 if( ! v_Gb.empty() ) {
  std::swap( v_Gb[ a ] , v_Gb[ b ] );
  std::swap( v_Gb_at[ a ] , v_Gb_at[ b ] );
  }

 }  // end( SMOSolver::swap_index )

/*--------------------------------------------------------------------------*/

void SMOSolver::shrink( double m , double M )
{
 const Index was = f_act;

 for( Index k = 0 ; k < f_act ; ) {
  const double sk = f_ds[ k ];
  const double gk = - sk * v_G[ k ];
  const bool up = ( sk > 0 ) ? ( v_alpha[ k ] < f_u ) : ( v_alpha[ k ] > 0 );
  const bool low = ( sk > 0 ) ? ( v_alpha[ k ] > 0 ) : ( v_alpha[ k ] < f_u );

  /* A multiplier that cannot be increased is of no use if its own value of
   * the bias is larger than the largest one the others allow, since it can
   * then be neither the index the pair is selected from nor the one that
   * makes a violating pair with it, and symmetrically for one that cannot be
   * decreased. "Of no use" is meant at the current multipliers, which is why
   * everything is put back before the conditions are declared to hold. */

  if( ( ( ! up ) && ( gk > m ) ) || ( ( ! low ) && ( gk < M ) ) ) {
   swap_index( k , --f_act );
   continue;   // whatever has just been moved to k has not been looked at
   }

  ++k;
  }

 /* The rows are filled in for the active set alone, and this one is smaller
  * than the one they were filled in for: they stay. */

 if( f_act != was )
  f_SVM->set_K_active( f_di , f_act , true );

 }  // end( SMOSolver::shrink )

/*--------------------------------------------------------------------------*/

void SMOSolver::shrink_box( double viol )
{
 const Index was = f_act;

 for( Index k = 0 ; k < f_act ; ) {
  const double ak = v_alpha[ k ];
  const double gk = v_G[ k ];

  // at a bound, and satisfying its own condition by more than what is left
  // to gain elsewhere: a step of the size the others allow cannot wake it up
  if( ( ( ( ak <= 0 ) && ( gk > 0 ) ) || ( ( ak >= f_u ) && ( gk < 0 ) ) ) &&
      ( std::abs( gk ) > viol ) ) {
   swap_index( k , --f_act );
   continue;
   }

  ++k;
  }

 if( f_act != was )
  f_SVM->set_K_active( f_di , f_act , true );

 }  // end( SMOSolver::shrink_box )

/*--------------------------------------------------------------------------*/

void SMOSolver::unshrink( void )
{
 if( f_act >= f_N )
  return;

 /* The gradient of what has been left out is stale, the steps taken in the
  * meantime having skipped it: G = Q alpha + q is recomputed here, one row
  * of the Gram matrix per *nonzero* multiplier rather than one per index
  * restored, since a multiplier that is zero contributes nothing. Of the
  * nonzero ones, those at their upper bound are counted apart in v_Gb,
  * which survives from the previous restore: what it costs here is one row
  * per multiplier that has arrived at the bound or left it since, and those
  * are few against the ones that sit there. */

 if( f_u < Inf< double >() ) {
  if( v_Gb.size() != std::size_t( f_N ) ) {
   v_Gb.assign( f_N , 0 );
   v_Gb_at.assign( f_N , 0 );   // it counts nobody, and the loop below
   }                            // then reads the row of everyone at a bound

  for( Index l = 0 ; l < f_N ; ++l ) {
   const char at = ( v_alpha[ l ] >= f_u ) ? 1 : 0;
   if( at == v_Gb_at[ l ] )
    continue;

   const double cl = ( at ? f_ds[ l ] : - f_ds[ l ] ) * f_u / f_rw;
   const double * Kl = f_SVM->get_K_row_full( f_di[ l ] );

   for( Index k = 0 ; k < f_N ; ++k )
    v_Gb[ k ] += f_ds[ k ] * ( Kl[ f_di[ k ] ] + f_rb ) * cl;

   v_Gb_at[ l ] = at;
   }
  }

 if( v_Gb.empty() )
  for( Index k = f_act ; k < f_N ; ++k )
   v_G[ k ] = f_dq[ k ] + f_d * v_alpha[ k ];
 else
  for( Index k = f_act ; k < f_N ; ++k )
   v_G[ k ] = f_dq[ k ] + f_d * v_alpha[ k ] + v_Gb[ k ];

 /* What is left is the contribution of the multipliers that are neither
  * zero nor at a bound, and it can be had in two ways: a row of each of
  * them, read at full width, or a row of each index that is being restored,
  * read at the width of the active set alone. Which of the two is cheaper
  * is a property of the moment, the first costing one kernel evaluation per
  * free multiplier and index of the data set and the second one per index
  * restored and index of the active set, so the count decides. */

 Index nfree = 0;
 for( Index l = 0 ; l < f_N ; ++l )
  if( v_alpha[ l ] && ! ( ! v_Gb.empty() && v_Gb_at[ l ] ) )
   ++nfree;

 if( nfree * f_N > 2 * f_act * ( f_N - f_act ) ) {
  /* The rows of the indices being restored, at the width of the active set:
   * the free multipliers all live there, the ones outside it being at a
   * bound by construction. */

  for( Index k = f_act ; k < f_N ; ++k ) {
   const double * Kk = f_SVM->get_K_row( f_di[ k ] );
   double sum = 0;

   for( Index l = 0 ; l < f_act ; ++l ) {
    const double al = v_alpha[ l ];
    if( ( ! al ) || ( ! v_Gb.empty() && v_Gb_at[ l ] ) )
     continue;
    sum += ( Kk[ f_di[ l ] ] + f_rb ) * f_ds[ l ] * al;
    }

   v_G[ k ] += f_ds[ k ] * sum / f_rw;
   }
  }
 else
  for( Index l = 0 ; l < f_N ; ++l ) {
   const double al = v_alpha[ l ];
   if( ( ! al ) || ( ! v_Gb.empty() && v_Gb_at[ l ] ) )
    continue;   // zero contributes nothing, and the bounded ones are in v_Gb

   const double cl = f_ds[ l ] * al / f_rw;
   const double * Kl = f_SVM->get_K_row_full( f_di[ l ] );

   for( Index k = f_act ; k < f_N ; ++k )
    v_G[ k ] += f_ds[ k ] * ( Kl[ f_di[ k ] ] + f_rb ) * cl;
   }

 f_act = f_N;
 f_SVM->set_K_active( nullptr , 0 );

 }  // end( SMOSolver::unshrink )

/*--------------------------------------------------------------------------*/

void SMOSolver::restore_order( void )
{
 for( Index k = 0 ; k < f_N ; ++k )
  while( v_perm[ k ] != k )
   swap_index( k , v_perm[ k ] );

 }  // end( SMOSolver::restore_order )

/*--------------------------------------------------------------------------*/

void SMOSolver::fill_diagonal( void )
{
 /* The diagonal of the Hessian of the dual, which the selection of the
  * working set reads once per candidate: taking it out of the Gram matrix
  * every time would walk it with stride n + 1, i.e. one cache miss per
  * candidate, which is what makes the second order selection expensive. */

 v_QD.resize( f_N );

 for( Index k = 0 ; k < f_N ; ++k ) {
  const std::size_t ik = std::size_t( f_di[ k ] );
  v_QD[ k ] = ( f_SVM->kernel( Index( ik ) , Index( ik ) ) + f_rb )
              / f_rw + f_d;
  }

 }  // end( SMOSolver::fill_diagonal )

/*--------------------------------------------------------------------------*/

int SMOSolver::solve_with_equality( void )
{
 /* The optimality conditions of the dual are
  *
  *   max { g_i : i in I_up } <= min { g_j : j in I_low }
  *
  * with g_k = - s_k G_k, where I_up (I_low) is the set of the multipliers
  * that can be increased (decreased) along the sign s_k without violating
  * their bounds, i.e., the ones that can be moved in a direction that keeps
  * s^T alpha where it is. The common value of the two sides at optimality is
  * the multiplier of the equality constraint, i.e., the bias of the model.
  *
  * The pair that is moved is selected with *second order* information: the
  * first of the two is the maximal violating index, as the pair of Platt is,
  * but the second one is the index that gives the largest decrease of the
  * objective, i.e.,
  *
  *   max { ( g_i - g_k )^2 / a_ik : k in I_low , g_k < g_i }
  *
  * with a_ik the curvature along the direction, rather than the minimal
  * violating one. The two coincide only if the curvature is the same in
  * every direction, and the difference is worth the O( N ) it costs, which
  * is what the maximal violating pair costs anyway.
  *
  * Every so often the multipliers that are at a bound and cannot be selected
  * are taken out of the active set [see shrink()], so that the iterations,
  * which cost O( | A | ), become cheaper as the solution settles; when the
  * conditions hold on the active set everything is put back [see
  * unshrink()] and they are checked on the whole index space, the algorithm
  * only stopping if they hold there too. Everything is put back every so
  * often anyway, since an active set that has collapsed can grind on a poor
  * pair while the whole index space would offer a far better step. */

 v_perm.resize( f_N );
 std::iota( v_perm.begin() , v_perm.end() , Index( 0 ) );
 f_act = f_N;
 f_SVM->set_K_active( nullptr , 0 );

 /* The multipliers are whatever the previous call, the path or the
  * realignment have left, and so is the Gram matrix: what the bounded ones
  * contribute is therefore built again by the first restore of this call
  * [see unshrink()], rather than carried across a change of either. */

 v_Gb.clear();
 v_Gb_at.clear();

 // the bias interval of the previous iteration, which is what the shrinking
 // is decided on; the first one shrinks nothing, there being no interval yet
 double pm = Inf< double >() , pM = - Inf< double >();

 /* Shrinking at every iteration costs more than it saves: the interval
  * [ M , m ] is computed on the active set, so the more is taken out the
  * narrower it gets and the more the next pass takes out, and the pair that
  * is left to select is a poor one, which is paid in iterations. It is
  * therefore done every so often, as in [Chang and Lin, LIBSVM], which keeps
  * the interval that decides it one of a set that is still large. */

 const Index period = std::min( f_N , Index( 1000 ) );
 Index counter = period;

 /* An active set that has collapsed can also *cost* iterations, and many of
  * them: the pair that is left to select is a poor one, and the algorithm
  * grinds on it while the whole index space would offer a far better step.
  * The state is therefore restored every so often even when nothing asks for
  * it, so that the good steps keep being taken and what the shrinking can
  * cost is bounded by how rarely that happens. */

 Index passes = 0;   // shrinking passes since the last full restore

 while( ( f_max_iter < 0 ) || ( f_iter < Index( f_max_iter ) ) ) {

  if( counter )
   --counter;

  if( f_shrink && ( ! counter ) && ( pM > - Inf< double >() ) ) {
   counter = period;

   if( ( f_act < f_N ) && ( ++passes >= f_patience ) ) {
    /* What the restore is for is that the pair is selected out of the
     * whole index space again, and one pass at full width does that: the
     * period is therefore thrown away together with the interval, so that
     * the shrinking decides again as soon as a new one is there. A pass at
     * full width reads two rows as wide as the data set, against the two as
     * wide as the active set that every other pass reads, which is why
     * there is exactly one of them. */
    unshrink();
    passes = 0;
    counter = 0;
    pm = Inf< double >();
    pM = - Inf< double >();
    }
   else
    shrink( pm , pM );
   }

  // select the first index of the pair: the maximal violating one - - - - -

  Index i = f_act;
  double m = - Inf< double >();

  for( Index k = 0 ; k < f_act ; ++k ) {
   const double sk = f_ds[ k ];
   const double gk = - sk * v_G[ k ];
   const bool up = ( sk > 0 ) ? ( v_alpha[ k ] < f_u ) : ( v_alpha[ k ] > 0 );

   if( up && ( gk > m ) ) { m = gk; i = k; }
   }

  /* Select the second one: the index of I_low that gives the largest
   * decrease among those that make a violating pair with the first. The
   * minimal violating index is computed along the way, since it is what the
   * optimality conditions are stated in terms of. */

  Index j = f_act;
  double M = Inf< double >() , best = 0;

  const double * Ki = ( i < f_act ) ? f_SVM->get_K_row( f_di[ i ] )
                                    : nullptr;
  const double Qii = Ki ? v_QD[ i ] : 0;

  for( Index k = 0 ; k < f_act ; ++k ) {
   const double sk = f_ds[ k ];
   const double gk = - sk * v_G[ k ];
   const bool low = ( sk > 0 ) ? ( v_alpha[ k ] > 0 ) : ( v_alpha[ k ] < f_u );

   if( ! low )
    continue;

   if( gk < M )
    M = gk;

   if( ( ! Ki ) || ( gk >= m ) )   // not a violating pair with i
    continue;

   /* The curvature along the direction that moves the two multipliers is
    * K_ii + K_kk - 2 K_ik over the weight of the regularisation term, plus
    * twice the diagonal of the squared loss: the signs cancel out, the
    * direction being the one that keeps s^T alpha where it is. A nonpositive
    * value means that the kernel does not obey Mercer's condition, in which
    * case a tiny curvature is substituted, which sends the step to the
    * farthest reachable end of the segment. */

   double a = Qii + v_QD[ k ] - 2 * ( Ki[ f_di[ k ] ] + f_rb ) / f_rw;
   if( a <= 0 )
    a = dTau;

   const double b = m - gk;
   const double dec = ( b * b ) / a;

   if( dec > best ) { best = dec; j = k; }
   }

  // at optimality the two sides coincide with the multiplier of the equality
  // constraint, i.e., with the bias; in general it is any value in between
  if( ( i < f_act ) && ( M < Inf< double >() ) )
   f_b = ( m + M ) / 2;

  if( ( i == f_act ) || ( j == f_act ) || ( m - M <= f_tol ) ) {
   if( f_act < f_N ) {
    /* The conditions hold on the active set, which says nothing about the
     * rest: everything comes back, the gradient of what was out is made
     * good again and the conditions are checked where they have to hold. If
     * they do not, what is left is the endgame, and it is played on
     * everything. */
    unshrink();
    passes = 0;
    pm = Inf< double >();
    pM = - Inf< double >();
    continue;
    }

   restore_order();
   return( kOK );  // the optimality conditions hold
   }

  pm = m;
  pM = M;

  // minimize along the only feasible direction changing alpha_i, alpha_j - -

  const double si = f_ds[ i ] , sj = f_ds[ j ];

  double a = Qii + v_QD[ j ] - 2 * ( Ki[ f_di[ j ] ] + f_rb ) / f_rw;
  if( a <= 0 )
   a = dTau;

  double t = ( m + sj * v_G[ j ] ) / a;  // ( g_i - g_j ) / a

  // clip t so that both multipliers stay within their bounds
  const double ti = ( si > 0 ) ? f_u - v_alpha[ i ] : v_alpha[ i ];
  const double tj = ( sj > 0 ) ? v_alpha[ j ] : f_u - v_alpha[ j ];
  t = std::min( t , std::min( ti , tj ) );

  if( t <= 0 ) {   // no progress is possible along this pair
   if( f_act < f_N ) {
    unshrink();
    passes = 0;
    pm = Inf< double >();
    pM = - Inf< double >();
    continue;
    }

   restore_order();
   return( kOK );  // numerically optimal
   }

  const double dai = si * t;
  const double daj = - sj * t;

  v_alpha[ i ] += dai;
  v_alpha[ j ] += daj;

  // snap to the bounds to keep the sets I_up and I_low exact
  if( v_alpha[ i ] < dSnap ) v_alpha[ i ] = 0;
  if( v_alpha[ j ] < dSnap ) v_alpha[ j ] = 0;
  if( f_u < Inf< double >() ) {
   if( v_alpha[ i ] > f_u - dSnap ) v_alpha[ i ] = f_u;
   if( v_alpha[ j ] > f_u - dSnap ) v_alpha[ j ] = f_u;
   }

  // update the gradient - - - - - - - - - - - - - - - - - - - - - - - - - -

  const double * Kj = f_SVM->get_K_row( f_di[ j ] );

  /* The Hessian is the reweighted Gram matrix divided by the weight of the
   * regularisation term [see Q()], which is read here directly rather than
   * through it: this is the innermost loop of the algorithm, and it only
   * runs over the active set, the gradient of what is out being recomputed
   * when it comes back in. */
  const double di = si * dai / f_rw , dj = sj * daj / f_rw;

  for( Index k = 0 ; k < f_act ; ++k )
   v_G[ k ] += f_ds[ k ] * ( ( Ki[ f_di[ k ] ] + f_rb ) * di +
                             ( Kj[ f_di[ k ] ] + f_rb ) * dj );

  if( f_d ) {  // the diagonal term is not part of the kernel expansion
   v_G[ i ] += f_d * dai;
   v_G[ j ] += f_d * daj;
   }

  ++f_iter;
  }

 // the iteration limit is not a reason to leave the state half done
 unshrink();
 restore_order();

 return( kStopIter );

 }  // end( SMOSolver::solve_with_equality )

/*--------------------------------------------------------------------------*/

int SMOSolver::solve_box( void )
{
 /* Without the equality constraint the multipliers are independent, hence
  * one of them at a time is moved to the minimizer of the dual along its own
  * coordinate. Which one is again chosen with second order information, i.e.
  * as the one whose move decreases the objective the most, G_k^2 / Q_kk
  * rather than the largest projected gradient, and the algorithm stops when
  * even the largest violation is small enough. The multipliers that are at a
  * bound and satisfy their own condition are shrunk away exactly as in the
  * other case. */

 v_perm.resize( f_N );
 std::iota( v_perm.begin() , v_perm.end() , Index( 0 ) );
 f_act = f_N;
 f_SVM->set_K_active( nullptr , 0 );

 // as in solve_with_equality(), the bounded ones are counted again
 v_Gb.clear();
 v_Gb_at.clear();

 // the largest violation of the previous iteration, which is what the
 // shrinking is decided on; the first one shrinks nothing
 double pv = - Inf< double >();

 // as in solve_with_equality(), the active set is thinned out every so often
 // rather than at every iteration, and it is restored every so often even
 // when nothing asks for it, so that a collapsed one cannot grind
 const Index period = std::min( f_N , Index( 1000 ) );
 Index counter = period;
 Index passes = 0;

 while( ( f_max_iter < 0 ) || ( f_iter < Index( f_max_iter ) ) ) {

  if( counter )
   --counter;

  if( f_shrink && ( ! counter ) && ( pv > - Inf< double >() ) ) {
   counter = period;

   if( ( f_act < f_N ) && ( ++passes >= f_patience ) ) {
    // one pass at full width is what the restore is for [see
    // solve_with_equality()]
    unshrink();
    passes = 0;
    counter = 0;
    pv = - Inf< double >();
    }
   else
    shrink_box( pv );
   }

  Index i = f_act;
  double viol = 0 , best = 0;

  for( Index k = 0 ; k < f_act ; ++k ) {
   const double ak = v_alpha[ k ];
   double pg = v_G[ k ];
   if( ( ak <= 0 ) && ( pg > 0 ) )
    pg = 0;
   else if( ( ak >= f_u ) && ( pg < 0 ) )
    pg = 0;

   if( ! pg )
    continue;

   viol = std::max( viol , std::abs( pg ) );

   double a = v_QD[ k ];
   if( a <= 0 )
    a = dTau;

   const double dec = ( pg * pg ) / a;
   if( dec > best ) { best = dec; i = k; }
   }

  if( ( i == f_act ) || ( viol <= f_tol ) ) {
   if( f_act < f_N ) {   // they may only hold on the active set
    unshrink();
    passes = 0;
    pv = - Inf< double >();
    continue;
    }

   restore_order();
   return( kOK );  // the optimality conditions hold
   }

  pv = viol;

  double a = v_QD[ i ];
  if( a <= 0 )
   a = dTau;

  double ai = v_alpha[ i ] - v_G[ i ] / a;
  ai = std::max( double( 0 ) , std::min( ai , f_u ) );

  const double dai = ai - v_alpha[ i ];
  if( dai == 0 ) {   // no progress is possible along this coordinate
   if( f_act < f_N ) {
    unshrink();
    passes = 0;
    pv = - Inf< double >();
    continue;
    }

   restore_order();
   return( kOK );  // numerically optimal
   }

  v_alpha[ i ] = ai;

  const double si = f_ds[ i ];
  const double * Ki = f_SVM->get_K_row( f_di[ i ] );

  const double di = si * dai / f_rw;   // as in solve_with_equality()

  for( Index k = 0 ; k < f_act ; ++k )
   v_G[ k ] += f_ds[ k ] * ( Ki[ f_di[ k ] ] + f_rb ) * di;

  if( f_d )
   v_G[ i ] += f_d * dai;

  ++f_iter;
  }

 // the iteration limit is not a reason to leave the state half done
 unshrink();
 restore_order();

 return( kStopIter );

 }  // end( SMOSolver::solve_box )

/*--------------------------------------------------------------------------*/
/*------------------------- End File SMOSolver.cpp -------------------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*--------------------------- File SVMBlock.cpp ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the SVMBlock class.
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

#include "SVMBlock.h"

#include <sstream>

#include "AbstractBlock.h"

#include "ColRowSolution.h"

#include "ColVariableSolution.h"

#include "DQuadFunction.h"

#include "LinearFunction.h"

#include "QuadFunction.h"

#include "RowConstraintSolution.h"

#include <ff/parallel_for.hpp>

// ff/pipeline.hpp declares the static isa2a_get*set() helpers, which are only
// defined in ff/graph_utils.hpp: MSVC rejects the undefined static with C2129
#include <ff/graph_utils.hpp>

#include <algorithm>

#include <cmath>

#include <iomanip>

#include <map>

#include <mutex>

#include <numeric>

#include <thread>

#include <unordered_set>

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

using v_coeff_pair = LinearFunction::v_coeff_pair;
using v_coeff_triple = DQuadFunction::v_coeff_triple;
using v_off_diag_term = QuadFunction::v_off_diag_term;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register SVMBlockSolution in the Solution factory; SVMBlock itself is
// abstract, hence it is the derived classes that are registered

SMSpp_insert_in_factory_cpp_0( SVMBlockSolution );

// the symbol that a program linking the module asks for, which no class of
// the factory is named after
SMSpp_define_force_load( SVMBlock );

/*--------------------------------------------------------------------------*/
/*----------------------------- CONSTANTS ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// the relative tolerance within which a multiplier is at one of its bounds
static constexpr double dBndEps = 1e-8;


/*--------------------------------------------------------------------------*/
// < lambda , x >, with an empty lambda standing for the zero vector

static double lambda_x( const SVMBlock::doubleVec & lambda , const double * x )
{
 double d = 0;
 for( SVMBlock::Index j = 0 ; j < lambda.size() ; ++j )
  d += lambda[ j ] * x[ j ];

 return( d );
 }

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

SVMBlock::SVMBlock( Block * father ) : Block( father ) , AR( 0 ) ,
 f_training_Results( new SVMBlockSolution ) {}

/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

void SVMBlock::load( Index n , Index m , c_doubleVec & X , c_doubleVec & y )
{
 f_n = n;
 f_m = m;
 v_X = X;
 v_y = y;

 guts_of_load();

 }  // end( SVMBlock::load( memory , copying ) )

/*--------------------------------------------------------------------------*/

void SVMBlock::load( Index n , Index m , doubleVec && X , doubleVec && y )
{
 f_n = n;
 f_m = m;
 v_X = std::move( X );
 v_y = std::move( y );

 guts_of_load();

 }  // end( SVMBlock::load( memory , moving ) )

/*--------------------------------------------------------------------------*/

void SVMBlock::load( std::istream & input , char frmt )
{
 static const std::string _prfx = "SVMBlock::load: ";

 if( frmt == 'l' ) {
  load_sparse( input );
  return;
  }

 if( frmt )
  throw( std::invalid_argument( _prfx + "unsupported format" ) );

 Index n , m;
 if( ! ( input >> eatcomments >> n ) )
  throw( std::invalid_argument( _prfx + "error reading the number of samples"
                                ) );
 if( ! ( input >> eatcomments >> m ) )
  throw( std::invalid_argument( _prfx + "error reading the number of features"
                                ) );

 doubleVec X( std::size_t( n ) * m );
 doubleVec y( n );

 for( Index i = 0 ; i < n ; ++i ) {
  for( Index j = 0 ; j < m ; ++j )
   if( ! ( input >> eatcomments >> X[ std::size_t( i ) * m + j ] ) )
    throw( std::invalid_argument( _prfx + "error reading the samples" ) );

  if( ! ( input >> eatcomments >> y[ i ] ) )
   throw( std::invalid_argument( _prfx + "error reading the targets" ) );
  }

 load( n , m , std::move( X ) , std::move( y ) );

 }  // end( SVMBlock::load( istream ) )

/*--------------------------------------------------------------------------*/

void SVMBlock::load_sparse( std::istream & input )
{
 static const std::string _prfx = "SVMBlock::load: ";

 /* One line per sample, the target followed by the "index:value" pairs of the
  * nonzero features: the file is read once into a list of pairs, since the
  * number of features is only known when it ends, and then expanded. */

 std::vector< std::vector< std::pair< Index , double > > > rows;
 doubleVec y;
 Index m = 0;

 for( std::string line ; std::getline( input , line ) ; ) {
  // whatever follows a '#' is a comment, and an empty line is not a sample
  if( auto h = line.find( '#' ) ; h != std::string::npos )
   line.erase( h );

  std::istringstream ln( line );

  double target;
  if( ! ( ln >> target ) )
   continue;

  std::vector< std::pair< Index , double > > row;

  for( std::string tok ; ln >> tok ; ) {
   const auto colon = tok.find( ':' );
   if( colon == std::string::npos )
    throw( std::invalid_argument( _prfx + "malformed entry '" + tok +
                                  "' in the sparse format" ) );

   const auto idx = Index( std::stoul( tok.substr( 0 , colon ) ) );
   if( ! idx )
    throw( std::invalid_argument( _prfx + "the feature indices of the sparse "
                                  "format are 1-based" ) );

   row.emplace_back( idx - 1 , std::stod( tok.substr( colon + 1 ) ) );
   m = std::max( m , idx );
   }

  rows.push_back( std::move( row ) );
  y.push_back( target );
  }

 if( y.empty() )
  throw( std::invalid_argument( _prfx + "no sample in the input" ) );

 labels_to_targets( y );

 const Index n = y.size();

 doubleVec X( std::size_t( n ) * m , 0 );
 for( Index i = 0 ; i < n ; ++i )
  for( auto & [ j , v ] : rows[ i ] )
   X[ std::size_t( i ) * m + j ] = v;

 load( n , m , std::move( X ) , std::move( y ) );

 }  // end( SVMBlock::load_sparse )

/*--------------------------------------------------------------------------*/

void SVMBlock::deserialize( const netCDF::NcGroup & group )
{
 static const std::string _prfx = "SVMBlock::deserialize: ";

 if( ! ::deserialize_dim( group , "NSamples" , f_n ) )
  throw( std::invalid_argument( _prfx + "NSamples dimension is required" ) );

 if( ! ::deserialize_dim( group , "NFeatures" , f_m ) )
  throw( std::invalid_argument( _prfx + "NFeatures dimension is required" ) );

 auto X = group.getVar( "X" );
 if( X.isNull() )
  throw( std::invalid_argument( _prfx + "X is required" ) );

 auto Xs = ::get_sizes_dimensions( X );
 if( ( Xs.size() != 2 ) || ( Xs[ 0 ] != f_n ) || ( Xs[ 1 ] != f_m ) )
  throw( std::invalid_argument( _prfx + "X has wrong size" ) );

 v_X.resize( std::size_t( f_n ) * f_m );
 X.getVar( v_X.data() );

 auto Y = group.getVar( "Y" );
 if( Y.isNull() )
  throw( std::invalid_argument( _prfx + "Y is required" ) );

 auto Ys = ::get_sizes_dimensions( Y );
 if( ( Ys.size() != 1 ) || ( Ys[ 0 ] != f_n ) )
  throw( std::invalid_argument( _prfx + "Y has wrong size" ) );

 v_y.resize( f_n );
 Y.getVar( v_y.data() );

 deserialize_hyperparameters( group );

 guts_of_load();

 Block::deserialize( group );

 }  // end( SVMBlock::deserialize )

/*--------------------------------------------------------------------------*/

void SVMBlock::deserialize_hyperparameters( const netCDF::NcGroup & group )
{
 static const std::string _prfx = "SVMBlock::deserialize: ";

 ::deserialize( group , f_C , "C" , true );
 if( f_C <= 0 )
  throw( std::invalid_argument( _prfx + "C must be positive" ) );

 ::deserialize( group , f_kernel , "Kernel" , true );
 if( ( f_kernel < kLinear ) || ( f_kernel > kSigmoid ) )
  throw( std::invalid_argument( _prfx + "unknown kernel type" ) );

 ::deserialize( group , f_gamma , "Gamma" , true );

 ::deserialize( group , f_degree , "Degree" , true );
 if( f_degree <= 0 )
  throw( std::invalid_argument( _prfx + "degree must be positive" ) );

 ::deserialize( group , f_coef0 , "Coef0" , true );

 int tmp = 0;
 if( ::deserialize( group , tmp , "SquaredLoss" , true ) )
  f_squared_loss = ( tmp != 0 );

 tmp = 0;
 if( ::deserialize( group , tmp , "RegBias" , true ) )
  f_reg_bias = ( tmp != 0 );

 }  // end( SVMBlock::deserialize_hyperparameters )

/*--------------------------------------------------------------------------*/

void SVMBlock::serialize( netCDF::NcGroup & group ) const
{
 Block::serialize( group );

 auto ns = group.addDim( "NSamples" , f_n );
 auto nf = group.addDim( "NFeatures" , f_m );

 ( group.addVar( "X" , netCDF::NcDouble() , { ns , nf } )
   ).putVar( v_X.data() );

 ( group.addVar( "Y" , netCDF::NcDouble() , ns ).putVar( v_y.data() ) );

 serialize_hyperparameters( group );

 }  // end( SVMBlock::serialize )

/*--------------------------------------------------------------------------*/

void SVMBlock::serialize_hyperparameters( netCDF::NcGroup & group ) const
{
 ::serialize( group , "C" , netCDF::NcDouble() , f_C );
 ::serialize( group , "Kernel" , netCDF::NcInt() , f_kernel );
 ::serialize( group , "Gamma" , netCDF::NcDouble() , f_gamma );

 if( f_kernel == kPoly )
  ::serialize( group , "Degree" , netCDF::NcInt() , f_degree );

 if( ( f_kernel == kPoly ) || ( f_kernel == kSigmoid ) )
  ::serialize( group , "Coef0" , netCDF::NcDouble() , f_coef0 );

 if( f_squared_loss )
  ::serialize( group , "SquaredLoss" , netCDF::NcInt() , int( 1 ) );

 if( f_reg_bias )
  ::serialize( group , "RegBias" , netCDF::NcInt() , int( 1 ) );

 }  // end( SVMBlock::serialize_hyperparameters )

/*--------------------------------------------------------------------------*/

void SVMBlock::guts_of_load( void )
{
 check_data();

 drop_sparse();     // the lists of nonzeroes are of the samples that were
 drop_K();          // the data set changed, and so did everything that is
 v_dcoef.clear();   // derived from it
 f_gamma_res = 0;

 if( v_lambda.size() != f_m )   // the linear term is a vector of features
  v_lambda.clear();

 set_dual_data();   // rebuild the parametric map

 f_training_Results->v_alpha.assign( get_NDual() , 0 );
 f_training_Results->v_w.clear();
 f_training_Results->f_b = 0;

 /* Whatever the abstract representation encoded is void, the size of the
  * problem having changed as well: it is generated anew out of the new data
  * set, so that whoever is attached to the SVMBlock always finds it in
  * agreement with the physical representation, and the NBModification says
  * that everything has to be read anew. */
 rebuild_abstract( eNoBlck );

 }  // end( SVMBlock::guts_of_load )

/*--------------------------------------------------------------------------*/

void SVMBlock::check_data( void ) const
{
 static const std::string _prfx = "SVMBlock::check_data: ";

 if( ( f_n == 0 ) || ( f_m == 0 ) )
  throw( std::invalid_argument( _prfx + "empty data set" ) );

 if( v_X.size() != std::size_t( f_n ) * f_m )
  throw( std::invalid_argument( _prfx + "X has wrong size" ) );

 if( v_y.size() != f_n )
  throw( std::invalid_argument( _prfx + "Y has wrong size" ) );

 }  // end( SVMBlock::check_data )

/*--------------------------------------------------------------------------*/

Solution * SVMBlock::get_Solution( Configuration * solc , bool emptys )
{
 auto config = dynamic_cast< SimpleConfiguration< int > * >( solc );

 if( ( ! config ) && f_BlockConfig )
  config = dynamic_cast< SimpleConfiguration< int > * >(
                                 f_BlockConfig->f_solution_Configuration );

 Solution * sol;
 switch( config ? config->f_value : 0 ) {
  case( 1 ): sol = new RowConstraintSolution; break;
  case( 2 ): sol = new ColRowSolution; break;
  case( 3 ): {
   // the model this SVMBlock holds *is* a SVMBlockSolution, so producing
   // one is a clone of it; note that read() below refreshes it first when
   // the model is in the abstract representation
   if( emptys )
    return( new SVMBlockSolution );
   auto ssol = new SVMBlockSolution;
   ssol->read( this );
   return( ssol );
   }
  default:   sol = new ColVariableSolution;
  }

 if( ! emptys )
  sol->read( this );

 return( sol );

 }  // end( SVMBlock::get_Solution )

/*--------------------------------------------------------------------------*/
/*----------------- METHODS FOR MODIFYING THE SVMBlock ---------------------*/
/*--------------------------------------------------------------------------*/

void SVMBlock::set_C( double C , ModParam issueMod , ModParam issueAMod )
{
 static const std::string _prfx = "SVMBlock::set_C: ";

 if( C <= 0 )
  throw( std::invalid_argument( _prfx + "C must be positive" ) );

 if( C == f_C )
  return;

 if( ! not_dry_run( issueMod ) )
  return;

 f_C = C;

 /* C is the upper bound on the multipliers, unless the loss is squared, in
  * which case it is the diagonal of the Hessian of the dual; either way it is
  * in the Objective of the primal. The parametric map is not written in terms
  * of it in either of the concrete classes, but nothing forbids it to be. */
 unsigned char what = remap() | eARObjective;
 if( ! ( AR & PrimalF ) )
  what |= eARBounds;

 update_abstract( what , issueMod , issueAMod );

 if( issue_pmod( issueMod , Modification::eModPhys ) )
  Block::add_Modification( std::make_shared< SVMBlockMod >(
                            this , SVMBlockMod::eChgC ) ,
                           Observer::par2chnl( issueMod ) );

 }  // end( SVMBlock::set_C )

/*--------------------------------------------------------------------------*/

void SVMBlock::set_active_features( Subset && which , bool all ,
                                   ModParam issueMod , ModParam issueAMod )
{
 static const std::string _prfx = "SVMBlock::set_active_features: ";

 if( all )
  which.clear();
 else {
  if( which.empty() )
   throw( std::invalid_argument( _prfx + "no feature left to read" ) );

  for( Index t = 0 ; t < which.size() ; ++t ) {
   if( which[ t ] >= f_m )
    throw( std::invalid_argument( _prfx + "feature "
                                  + std::to_string( which[ t ] )
                                  + " does not exist" ) );
   if( t && ( which[ t ] <= which[ t - 1 ] ) )
    throw( std::invalid_argument( _prfx + "the features must be sorted and "
                                  "without repetitions" ) );
   }

  if( which.size() == f_m )   // all of them, i.e. the data set as it comes
   which.clear();
  }

 if( which == v_afeat )       // nothing changes, not even a Modification
  return;

 if( ! not_dry_run( issueMod ) )
  return;

 v_afeat = std::move( which );

 v_amask.clear();
 if( ! v_afeat.empty() ) {
  v_amask.assign( f_m , false );
  for( auto j : v_afeat )
   v_amask[ j ] = true;
  }

 /* The Gram matrix and the lists of nonzeroes are both computed on the
  * features that were active when they were built, hence both go; the
  * scale of the Gaussian kernel, which the data decides, goes with them. */

 drop_K();
 drop_sparse();
 f_gamma_res = 0;
 v_dcoef.clear();

 /* The Gram matrix is the Hessian of the dual, hence the latter changes as a
  * whole; in the primal the features are the coefficients of the model, which
  * change as well, and in either case the representation is built anew. */

 update_abstract( eARAll , issueMod , issueAMod );

 if( issue_pmod( issueMod , Modification::eModPhys ) )
  Block::add_Modification( std::make_shared< SVMBlockMod >(
                            this , SVMBlockMod::eChgFeatures ) ,
                           Observer::par2chnl( issueMod ) );

 }  // end( SVMBlock::set_active_features )

/*--------------------------------------------------------------------------*/

void SVMBlock::set_kernel( int type , double gamma , int degree ,
                           double coef0 , ModParam issueMod ,
                           ModParam issueAMod )
{
 static const std::string _prfx = "SVMBlock::set_kernel: ";

 if( ( type < kLinear ) || ( type > kSigmoid ) )
  throw( std::invalid_argument( _prfx + "unknown kernel type" ) );

 if( degree <= 0 )
  throw( std::invalid_argument( _prfx + "degree must be positive" ) );

 if( ( type != kLinear ) && ( AR & ( PrimalF | WDualF ) ) )
  throw( std::invalid_argument( _prfx +
				"the primal and the dual with the "
				"weights are only available for the linear "
				"kernel" ) );

 if( ( type == f_kernel ) && ( gamma == f_gamma ) && ( degree == f_degree )
     && ( coef0 == f_coef0 ) )
  return;

 if( ! not_dry_run( issueMod ) )
  return;

 f_kernel = type;
 f_gamma = gamma;
 f_degree = degree;
 f_coef0 = coef0;

 drop_K();          // the Gram matrix, if any, is no longer the right one
 f_gamma_res = 0;   // and neither is the gamma derived from the data
 v_dcoef.clear();

 /* The Gram matrix is the Hessian of the dual, hence the latter changes as a
  * whole; the primal and the dual with the weights, which only exist for the
  * linear kernel, rather do not depend on it at all. */
 update_abstract( ( AR & ( PrimalF | WDualF ) ) ? eARNone : eARAll , issueMod ,
		  issueAMod );

 if( issue_pmod( issueMod , Modification::eModPhys ) )
  Block::add_Modification( std::make_shared< SVMBlockMod >(
                            this , SVMBlockMod::eChgKernel ) ,
                           Observer::par2chnl( issueMod ) );

 }  // end( SVMBlock::set_kernel )

/*--------------------------------------------------------------------------*/

void SVMBlock::set_squared_loss( bool squared , ModParam issueMod ,
                                 ModParam issueAMod )
{
 if( squared == f_squared_loss )
  return;

 if( ! not_dry_run( issueMod ) )
  return;

 f_squared_loss = squared;

 // the upper bound on the multipliers and the diagonal of the Hessian of the
 // dual, the linear and the quadratic coefficients of the slacks in the
 // primal
 unsigned char what = remap() | eARObjective;
 if( ! ( AR & PrimalF ) )
  what |= eARBounds;

 update_abstract( what , issueMod , issueAMod );

 if( issue_pmod( issueMod , Modification::eModPhys ) )
  Block::add_Modification( std::make_shared< SVMBlockMod >(
                            this , SVMBlockMod::eChgSquaredLoss ) ,
                           Observer::par2chnl( issueMod ) );

 }  // end( SVMBlock::set_squared_loss )

/*--------------------------------------------------------------------------*/

void SVMBlock::set_reg_bias( bool reg , ModParam issueMod ,
                             ModParam issueAMod )
{
 if( reg == f_reg_bias )
  return;

 if( ! not_dry_run( issueMod ) )
  return;

 f_reg_bias = reg;

 /* In the primal the bias just acquires, or loses, its quadratic coefficient
  * in the Objective; in the dual the equality constraint disappears, or comes
  * back, and the rank-one term s s^T is added to, or removed from, the
  * Hessian, which is a structural change. */
 update_abstract( remap() | ( ( AR & PrimalF ) ? eARObjective : eARAll ) ,
                  issueMod , issueAMod );

 if( issue_pmod( issueMod , Modification::eModPhys ) )
  Block::add_Modification( std::make_shared< SVMBlockMod >(
                            this , SVMBlockMod::eChgRegBias ) ,
                           Observer::par2chnl( issueMod ) );

 }  // end( SVMBlock::set_reg_bias )

/*--------------------------------------------------------------------------*/

void SVMBlock::set_reg_weight( double weight , ModParam issueMod ,
                               ModParam issueAMod )
{
 static const std::string _prfx = "SVMBlock::set_reg_weight: ";

 if( weight <= 0 )
  throw( std::invalid_argument( _prfx + "the weight must be positive" ) );

 if( weight == f_reg_weight )
  return;

 if( ! not_dry_run( issueMod ) )
  return;

 f_reg_weight = weight;

 /* In the primal and in the dual with the weights the weight is in
  * coefficients of the Objective, hence a local change; in the dual it
  * divides the Hessian as a whole, the off-diagonal terms included, and
  * those are not modified in place [see update_abstract_objective()],
  * whence the abstract representation is rebuilt. */
 update_abstract( ( AR & ( PrimalF | WDualF ) ) ? eARObjective : eARAll ,
		  issueMod , issueAMod );

 if( issue_pmod( issueMod , Modification::eModPhys ) )
  Block::add_Modification( std::make_shared< SVMBlockMod >(
                            this , SVMBlockMod::eChgRegWeight ) ,
                           Observer::par2chnl( issueMod ) );

 }  // end( SVMBlock::set_reg_weight )

/*--------------------------------------------------------------------------*/

void SVMBlock::set_linear_term( c_doubleVec & lambda , double mu ,
                                ModParam issueMod , ModParam issueAMod )
{
 static const std::string _prfx = "SVMBlock::set_linear_term: ";

 if( ! lambda.empty() ) {
  if( lambda.size() != f_m )
   throw( std::invalid_argument( _prfx + "lambda has wrong size" ) );

  if( f_kernel != kLinear )
   throw( std::invalid_argument( _prfx + "the linear term takes the explicit "
                                 "feature map, which only the linear kernel "
                                 "has" ) );
  }

 // an all-zero lambda is the same as no lambda at all
 const bool zero = std::all_of( lambda.begin() , lambda.end() ,
                                []( double lj ) { return( lj == 0 ); } );

 if( ( mu == f_mu ) &&
     ( zero ? v_lambda.empty()
            : ( v_lambda.size() == lambda.size() ) &&
              std::equal( lambda.begin() , lambda.end() , v_lambda.begin() ) )
     )
  return;

 if( ! not_dry_run( issueMod ) )
  return;

 if( zero )
  v_lambda.clear();
 else
  v_lambda = lambda;

 f_mu = mu;

 /* Both formulations only change locally: in the primal the term is the
  * linear coefficients of the weights and of the bias, in the dual it shifts
  * the linear coefficients and, if the bias is not regularised, the
  * right-hand side of the equality constraint. */
 update_abstract( eARObjective | eARSides , issueMod , issueAMod );

 if( issue_pmod( issueMod , Modification::eModPhys ) )
  Block::add_Modification( std::make_shared< SVMBlockMod >(
                            this , SVMBlockMod::eChgLinTerm ) ,
                           Observer::par2chnl( issueMod ) );

 }  // end( SVMBlock::set_linear_term )

/*--------------------------------------------------------------------------*/

void SVMBlock::get_dual_shifts( doubleVec & shift ) const
{
 const Index N = get_NDual();
 shift.assign( N , 0 );

 if( ! has_linear_term() )
  return;

 // the term in mu is only in the dual if the bias is regularised, for
 // otherwise mu is the right-hand side of the equality constraint
 const double mu = f_reg_bias ? f_mu : 0;

 // < lambda , x_i > for each sample, the same for all its dual indices
 doubleVec lx( f_n , 0 );
 if( ! v_lambda.empty() )
  for( Index i = 0 ; i < f_n ; ++i ) {
   const double * xi = get_x( i );
   double d = 0;
   for( Index j = 0 ; j < f_m ; ++j )
    if( is_active_feature( j ) )
     d += v_lambda[ j ] * xi[ j ];
   lx[ i ] = d;
   }

 for( Index k = 0 ; k < N ; ++k )
  shift[ k ] = v_ds[ k ] * ( lx[ v_di[ k ] ] + mu ) / f_reg_weight;

 }  // end( SVMBlock::get_dual_shifts )

/*--------------------------------------------------------------------------*/

double SVMBlock::get_dual_constant( void ) const
{
 if( ! has_linear_term() )
  return( 0 );

 double c = f_reg_bias ? f_mu * f_mu : 0;
 for( auto lj : v_lambda )
  c += lj * lj;

 return( - c / ( 2 * f_reg_weight ) );

 }  // end( SVMBlock::get_dual_constant )

/*--------------------------------------------------------------------------*/

void SVMBlock::add_Modification( sp_Mod mod , ChnlName chnl )
{
 if( mod->concerns_Block() ) {
  mod->concerns_Block( false );
  guts_of_add_Modification( mod.get() );
  }

 Block::add_Modification( mod , chnl );

 }  // end( SVMBlock::add_Modification )

/*--------------------------------------------------------------------------*/

void SVMBlock::guts_of_add_Modification( const Modification * mod )
{
 if( auto gm = dynamic_cast< const GroupModification * >( mod ) ) {
  for( const auto & sm : gm->sub_Modifications() )
   guts_of_add_Modification( sm.get() );
  return;
  }

 /* The only change of the abstract representation that the physical one can
  * express is the linear term of the primal: whatever else has been done to
  * it is left alone, since the two are no longer in agreement anyway. */

 auto fm = dynamic_cast< const FunctionMod * >( mod );

 if( ( ! fm ) || ( ! ( AR & PrimalF ) ) || ( ! ( AR & HasObj ) ) ||
     ( fm->function() != f_obj.get_function() ) )
  return;

 /* Which coefficients have changed is not worth telling apart: they are all
  * read anew, the Objective having m + 1 of them beside those of the slacks
  * and the weights coming first. */

 auto qf = static_cast< DQuadFunction * >( f_obj.get_function() );

 doubleVec lambda( f_m );
 bool zero = true;
 for( Index j = 0 ; j < f_m ; ++j )
  if( ( lambda[ j ] = qf->get_linear_coefficient( j ) ) )
   zero = false;

 const double mu = qf->get_linear_coefficient( f_m );

 if( ( mu == f_mu ) &&
     ( zero ? v_lambda.empty()
            : ( v_lambda.size() == f_m ) &&
              std::equal( lambda.begin() , lambda.end() , v_lambda.begin() ) )
     )
  return;   // nothing has changed after all

 /* The abstract representation already has the new term: only the physical
  * one has to be aligned, and the Solver reading it told about it. */

 if( zero )
  v_lambda.clear();
 else
  v_lambda = std::move( lambda );

 f_mu = mu;

 Block::add_Modification( std::make_shared< SVMBlockMod >(
                           this , SVMBlockMod::eChgLinTerm ) );

 }  // end( SVMBlock::guts_of_add_Modification )

/*--------------------------------------------------------------------------*/

void SVMBlock::chg_target( double ny , Index i , ModParam issueMod ,
                           ModParam issueAMod )
{
 if( i >= f_n )
  throw( std::invalid_argument( "SVMBlock::chg_target: invalid sample" ) );

 if( ny == v_y[ i ] )
  return;

 if( ! not_dry_run( issueMod ) )
  return;

 auto o_y = v_y;
 v_y[ i ] = ny;

 update_abstract( remap_targets( std::move( o_y ) ) , issueMod , issueAMod );

 if( issue_pmod( issueMod , Modification::eModPhys ) )
  Block::add_Modification( std::make_shared< SVMBlockRngdMod >(
                            this , SVMBlockMod::eChgTargets ,
                            Range( i , i + 1 ) ) ,
                           Observer::par2chnl( issueMod ) );

 }  // end( SVMBlock::chg_target )

/*--------------------------------------------------------------------------*/

void SVMBlock::chg_targets( c_doubleVec_it ny , Range rng ,
                            ModParam issueMod , ModParam issueAMod )
{
 rng.second = std::min( rng.second , f_n );
 if( rng.second <= rng.first )  // nothing to change
  return;

 if( std::equal( ny , ny + ( rng.second - rng.first ) ,
                 v_y.begin() + rng.first ) )
  return;                       // nothing changes

 if( ! not_dry_run( issueMod ) )
  return;

 auto o_y = v_y;
 std::copy( ny , ny + ( rng.second - rng.first ) , v_y.begin() + rng.first );

 update_abstract( remap_targets( std::move( o_y ) ) , issueMod , issueAMod );

 if( issue_pmod( issueMod , Modification::eModPhys ) )
  Block::add_Modification( std::make_shared< SVMBlockRngdMod >(
                            this , SVMBlockMod::eChgTargets , rng ) ,
                           Observer::par2chnl( issueMod ) );

 }  // end( SVMBlock::chg_targets( Range ) )

/*--------------------------------------------------------------------------*/

void SVMBlock::chg_targets( c_doubleVec_it ny , Subset && nms , bool ordered ,
                            ModParam issueMod , ModParam issueAMod )
{
 if( nms.empty() )  // nothing to change
  return;

 for( auto i : nms )
  if( i >= f_n )
   throw( std::invalid_argument( "SVMBlock::chg_targets: invalid sample" ) );

 if( ! not_dry_run( issueMod ) )
  return;

 auto o_y = v_y;

 bool changed = false;
 auto nyi = ny;
 for( auto i : nms )
  if( v_y[ i ] != *(nyi++) ) {
   changed = true;
   break;
   }

 if( ! changed )   // nothing changes
  return;

 for( auto i : nms )
  v_y[ i ] = *(ny++);

 update_abstract( remap_targets( std::move( o_y ) ) , issueMod , issueAMod );

 if( issue_pmod( issueMod , Modification::eModPhys ) )
  Block::add_Modification( std::make_shared< SVMBlockSbstMod >(
                            this , SVMBlockMod::eChgTargets ,
                            std::move( nms ) ) ,
                           Observer::par2chnl( issueMod ) );

 }  // end( SVMBlock::chg_targets( Subset ) )

/*--------------------------------------------------------------------------*/

void SVMBlock::copy_hyperparameters( SVMBlock * to ) const
{
 to->set_C( f_C );
 to->set_kernel( f_kernel , f_gamma , f_degree , f_coef0 );
 to->set_squared_loss( f_squared_loss );
 to->set_reg_bias( f_reg_bias );

 }  // end( SVMBlock::copy_hyperparameters )

/*--------------------------------------------------------------------------*/

void SVMBlock::add_samples( Index k , c_doubleVec & X , c_doubleVec & y ,
                            ModParam issueMod , ModParam issueAMod )
{
 static const std::string _prfx = "SVMBlock::add_samples: ";

 if( ! k )   // nothing to add
  return;

 if( X.size() < std::size_t( k ) * f_m )
  throw( std::invalid_argument( _prfx + "X too small" ) );

 if( y.size() < k )
  throw( std::invalid_argument( _prfx + "Y too small" ) );

 if( ! not_dry_run( issueMod ) )
  return;

 const Index o_n = f_n;
 auto o_di = v_di;
 auto o_ds = v_ds;

 v_X.insert( v_X.end() , X.begin() , X.begin() + std::size_t( k ) * f_m );
 v_y.insert( v_y.end() , y.begin() , y.begin() + k );
 f_n += k;

 /* The Gram matrix of the samples that were already there is still the right
  * one: it is only re-laid out, the rows being longer now, and the entries
  * of the new samples are the only ones computed. This is where the cost of
  * an addition is much less than that of a training from scratch. */
 if( ! v_K.empty() ) {
  doubleVec nK( std::size_t( f_n ) * f_n );
  for( Index i = 0 ; i < o_n ; ++i )
   std::copy_n( v_K.begin() + std::size_t( i ) * o_n , o_n ,
                nK.begin() + std::size_t( i ) * f_n );
  v_K = std::move( nK );

  if( f_kernel != kLinear )
   get_gamma();   // resolved once, before the entries are computed

  for( Index i = o_n ; i < f_n ; ++i )
   for( Index j = 0 ; j <= i ; ++j ) {
    const double kij = kernel( i , j );
    v_K[ std::size_t( i ) * f_n + j ] = kij;
    v_K[ std::size_t( j ) * f_n + i ] = kij;
    }
  }

 drop_sparse();   // the lists of nonzeroes are of the samples that were

 /* The cached rows are re-laid out for the very same reason, the entries
  * they hold being still the right ones and only sitting farther apart, and
  * the mask keeps saying which those are, the entries of the new samples
  * being simply not there yet. The rows are longer now, though, so fewer of
  * them fit in the budget: when they no longer do, the cache goes and is
  * built again, at the right size, the next time a row is asked for. */
 if( f_K_slots ) {
  if( double( f_K_slots ) * f_n * sizeof( double ) > f_K_memory )
   drop_K_cache();
  else {
   doubleVec nc( std::size_t( f_K_slots ) * f_n );
   for( Index s = 0 ; s < f_K_slots ; ++s )
    std::copy_n( v_K_cache.begin() + std::size_t( s ) * o_n , o_n ,
                 nc.begin() + std::size_t( s ) * f_n );
   v_K_cache = std::move( nc );

   const std::size_t words = ( std::size_t( f_n ) + 63 ) / 64;
   std::vector< std::uint64_t > nm( words * f_K_slots , 0 );
   for( Index s = 0 ; s < f_K_slots ; ++s )
    std::copy_n( v_K_mask.begin() + f_K_words * s , f_K_words ,
                 nm.begin() + words * s );
   v_K_mask = std::move( nm );
   f_K_words = words;
   }
  }

 /* Whatever the cache does, the active set goes: it points into the arrays of
  * the algorithm, which the addition has just made stale, and reading it
  * would fill the rows at whatever the freed memory says. */
 f_K_act = nullptr;
 f_K_nact = 0;

 try {
  set_dual_data();   // the parametric map of the new data set
  }
 catch( ... ) {      // a target the concrete class refuses: put it all back
  v_X.resize( std::size_t( o_n ) * f_m );
  v_y.resize( o_n );
  f_n = o_n;
  drop_K();
  set_dual_data();
  throw;
  }

 // the samples that were there are still there, and in the same place
 Subset o_smpl( f_n );
 std::iota( o_smpl.begin() , o_smpl.begin() + o_n , Index( 0 ) );
 std::fill( o_smpl.begin() + o_n , o_smpl.end() , Inf< Index >() );

 remap_model( o_di , o_ds , o_smpl );

 /* The abstract representation is *extended*, not rebuilt: the new dual
  * indices come at the end [see the dual index space of the concrete
  * classes], hence they are added exactly where a dynamic Variable goes, and
  * nothing that was already there changes. */
 if( not_dry_run( issueAMod ) )
  add_abstract_samples( get_NDual() - o_di.size() , issueAMod );

 if( issue_pmod( issueMod , Modification::eModPhys ) )
  Block::add_Modification( std::make_shared< SVMBlockRngdMod >(
                            this , SVMBlockMod::eAddSamples ,
                            Range( o_n , f_n ) ) ,
                           Observer::par2chnl( issueMod ) );

 }  // end( SVMBlock::add_samples )

/*--------------------------------------------------------------------------*/

void SVMBlock::remove_samples( Range rng , ModParam issueMod ,
                               ModParam issueAMod )
{
 rng.second = std::min( rng.second , f_n );
 if( rng.second <= rng.first )   // nothing to remove
  return;

 Subset nms( rng.second - rng.first );
 std::iota( nms.begin() , nms.end() , rng.first );

 remove_samples( std::move( nms ) , true , issueMod , issueAMod );

 }  // end( SVMBlock::remove_samples( Range ) )

/*--------------------------------------------------------------------------*/

void SVMBlock::remove_samples( Subset && nms , bool ordered ,
                               ModParam issueMod , ModParam issueAMod )
{
 static const std::string _prfx = "SVMBlock::remove_samples: ";

 if( nms.empty() )   // nothing to remove
  return;

 if( ! ordered ) {
  std::sort( nms.begin() , nms.end() );
  nms.erase( std::unique( nms.begin() , nms.end() ) , nms.end() );
  }

 if( nms.back() >= f_n )
  throw( std::invalid_argument( _prfx + "invalid sample" ) );

 if( nms.size() >= f_n )
  throw( std::invalid_argument( _prfx + "a SVMBlock with no sample is not a "
                                "training problem: use load() to replace the "
                                "data set" ) );

 if( ! not_dry_run( issueMod ) )
  return;

 const Index o_n = f_n;
 auto o_di = v_di;
 auto o_ds = v_ds;

 // which old sample each surviving one was, in the order they survive in
 Subset o_smpl;
 o_smpl.reserve( o_n - nms.size() );
 { auto rmv = nms.begin();
   for( Index i = 0 ; i < o_n ; ++i )
    if( ( rmv != nms.end() ) && ( *rmv == i ) )
     ++rmv;
    else
     o_smpl.push_back( i );
   }

 // the samples, the targets and the Gram matrix are compacted, not recomputed
 for( Index i = 0 ; i < o_smpl.size() ; ++i ) {
  if( o_smpl[ i ] != i ) {
   std::copy_n( v_X.begin() + std::size_t( o_smpl[ i ] ) * f_m , f_m ,
                v_X.begin() + std::size_t( i ) * f_m );
   v_y[ i ] = v_y[ o_smpl[ i ] ];
   }
  }

 f_n = o_smpl.size();
 v_X.resize( std::size_t( f_n ) * f_m );
 v_y.resize( f_n );

 if( ! v_K.empty() ) {
  doubleVec nK( std::size_t( f_n ) * f_n );
  for( Index i = 0 ; i < f_n ; ++i )
   for( Index j = 0 ; j < f_n ; ++j )
    nK[ std::size_t( i ) * f_n + j ] =
     v_K[ std::size_t( o_smpl[ i ] ) * o_n + o_smpl[ j ] ];
  v_K = std::move( nK );
  }

 drop_sparse();   // the lists of nonzeroes are of the samples that were

 /* The cached rows go instead of being re-laid out: a removal renumbers the
  * samples, so a cached row would have to be permuted and its mask with it,
  * and there is no addition to pay for it, the rows being fewer and shorter.
  * They are computed again when they are asked for. */
 drop_K_cache();

 /* Which dual indices go with the samples that go: they are found in the
  * dual index space as it was, i.e., before the map is rebuilt. */
 Subset dk;
 for( Index k = 0 ; k < o_di.size() ; ++k )
  if( std::binary_search( nms.begin() , nms.end() , o_di[ k ] ) )
   dk.push_back( k );

 set_dual_data();

 remap_model( o_di , o_ds , o_smpl );

 if( not_dry_run( issueAMod ) )
  rmv_abstract_samples( dk , issueAMod );

 if( issue_pmod( issueMod , Modification::eModPhys ) )
  Block::add_Modification( std::make_shared< SVMBlockSbstMod >(
                            this , SVMBlockMod::eRmvSamples ,
                            std::move( nms ) ) ,
                           Observer::par2chnl( issueMod ) );

 }  // end( SVMBlock::remove_samples( Subset ) )

/*--------------------------------------------------------------------------*/

void SVMBlock::add_abstract_samples( Index kk , ModParam issueAMod )
{
 if( ( ! ( AR & HasVar ) ) || ( ! kk ) )
  return;

 const Index N = get_NDual();
 const Index o_N = N - kk;   // the dual indices that were already there

 if( ! ( AR & PrimalF ) ) {   // the dual formulation - - - - - - - - - - - -
                              //- - - - - - - - - - - - - - - - - - - - - - -
  std::list< ColVariable > na( kk );
  for( auto & ak : na )
   ak.set_type( ColVariable::kContinuous );

  // the pointers are taken now, the splice below not moving the elements
  std::vector< ColVariable * > pa( kk );
  { auto it = pa.begin();
    for( auto & ak : na )
     *(it++) = &ak;
    }

  add_dynamic_variables( v_alpha_var , na , issueAMod );

  if( AR & HasCns ) {
   const double ub = get_ub();

   std::list< LB0Constraint > nb( kk );
   { Index k = 0;
     for( auto & bk : nb ) {
      bk.set_variable( pa[ k++ ] );
      bk.set_rhs( ub );
      }
     }

   add_dynamic_constraints( v_box , nb , issueAMod );

   if( ! f_reg_bias ) {   // the new multipliers enter s^T alpha = 0
    v_coeff_pair coeffs( kk );
    for( Index k = 0 ; k < kk ; ++k )
     coeffs[ k ] = std::make_pair( pa[ k ] , v_ds[ o_N + k ] );

    static_cast< LinearFunction * >( f_eq.get_function()
                                     )->add_variables( std::move( coeffs ) ,
                                                       un_ModBlock( issueAMod )
                                                       );
    }

   if( AR & WDualF ) {  // the new multipliers enter z = Z^T alpha
    auto rows = weight_row_coeffs( pa , o_N );
    for( Index j = 0 ; j < f_m ; ++j )
     if( ! rows[ j ].empty() )
      static_cast< LinearFunction * >( v_zdef[ j ].get_function() )
	->add_variables( std::move( rows[ j ] ) , un_ModBlock( issueAMod ) );

    if( f_reg_bias ) {  // and t = s^T alpha
     v_coeff_pair coeffs( kk );
     for( Index k = 0 ; k < kk ; ++k )
      coeffs[ k ] = std::make_pair( pa[ k ] , -v_ds[ o_N + k ] );

     static_cast< LinearFunction * >( f_tdef.get_function() )
       ->add_variables( std::move( coeffs ) , un_ModBlock( issueAMod ) );
     }
    }
   }

  if( ( AR & HasObj ) && ( AR & WDualF ) ) {
   // the diagonal terms of the new multipliers, after all the others
   const double d = f_squared_loss ? 1 / ( 2 * f_C ) : 0;

   v_coeff_triple triples( kk );
   for( Index k = 0 ; k < kk ; ++k )
    triples[ k ] = std::make_tuple( pa[ k ] , -v_dq[ o_N + k ] , -d / 2 );

   static_cast< DQuadFunction * >( f_obj.get_function() )
     ->add_variables( std::move( triples ) , un_ModBlock( issueAMod ) );
   }
  else if( AR & HasObj ) {
   /* The new multipliers come with their own diagonal term and with their
    * row of the Hessian, i.e., the cross terms against every dual index,
    * the ones already there and the other new ones alike. The entries of
    * the Gram matrix they need are those the addition has just computed. */

   auto & K = get_K();
   const double rb = f_reg_bias ? 1 : 0;
   const double d = f_squared_loss ? 1 / ( 2 * f_C ) : 0;
   const double rw = f_reg_weight;

   doubleVec shift;
   get_dual_shifts( shift );

   v_coeff_triple triples( kk );
   for( Index k = 0 ; k < kk ; ++k ) {
    const double sk = v_ds[ o_N + k ];
    const Index ik = v_di[ o_N + k ];
    triples[ k ] = std::make_tuple(
     pa[ k ] , - v_dq[ o_N + k ] + shift[ o_N + k ] ,
     - ( sk * sk * ( K[ std::size_t( ik ) * f_n + ik ] + rb ) / rw + d )
     / 2 );
    }

   v_off_diag_term off_diag;
   off_diag.reserve( std::size_t( kk ) * ( o_N + kk ) );
   for( Index k = o_N ; k < N ; ++k ) {
    const double sk = v_ds[ k ];
    const std::size_t ik = std::size_t( v_di[ k ] ) * f_n;
    for( Index l = 0 ; l < k ; ++l ) {
     const double Qkl = sk * v_ds[ l ] * ( K[ ik + v_di[ l ] ] + rb ) / rw;
     if( Qkl )
      off_diag.emplace_back( k , l , - Qkl );
     }
    }

   static_cast< QuadFunction * >( f_obj.get_function()
                                  )->add_variables( std::move( triples ) ,
                                                    std::move( off_diag ) ,
                                                    un_ModBlock( issueAMod ) );
   }

  return;
  }

 // the primal formulation- - - - - - - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 std::list< ColVariable > nx( kk );
 for( auto & xk : nx )
  xk.set_type( ColVariable::kContinuous );

 std::vector< ColVariable * > px( kk );
 { auto it = px.begin();
   for( auto & xk : nx )
    *(it++) = &xk;
   }

 add_dynamic_variables( v_xi , nx , issueAMod );

 if( AR & HasCns ) {
  std::list< LB0Constraint > nb( kk );
  { Index k = 0;
    for( auto & bk : nb )
     bk.set_variable( px[ k++ ] );
    }

  add_dynamic_constraints( v_xi_box , nb , issueAMod );

  std::list< FRowConstraint > nc( kk );
  { Index k = 0;
    for( auto & ck : nc ) {
     const double sk = v_ds[ o_N + k ];
     const double * xi = get_x( v_di[ o_N + k ] );

     v_coeff_pair coeffs( f_m + 2 );
     for( Index j = 0 ; j < f_m ; ++j )
      coeffs[ j ] = std::make_pair( & v_w[ j ] ,
                                    is_active_feature( j ) ? sk * xi[ j ]
                                                           : double( 0 ) );

     coeffs[ f_m ] = std::make_pair( & f_b_var , sk );
     coeffs[ f_m + 1 ] = std::make_pair( px[ k ] , double( 1 ) );

     ck.set_lhs( - v_dq[ o_N + k ] );
     ck.set_rhs( Inf< RowConstraint::RHSValue >() );
     ck.set_function( new LinearFunction( std::move( coeffs ) , 0 ) );
     ++k;
     }
    }

  add_dynamic_constraints( v_cons , nc , issueAMod );
  }

 if( AR & HasObj ) {
  v_coeff_triple triples( kk );
  for( Index k = 0 ; k < kk ; ++k )
   triples[ k ] = std::make_tuple( px[ k ] ,
                                   f_squared_loss ? double( 0 ) : f_C ,
                                   f_squared_loss ? f_C : double( 0 ) );

  static_cast< DQuadFunction * >( f_obj.get_function()
                                  )->add_variables( std::move( triples ) ,
                                                    un_ModBlock( issueAMod ) );
  }

 }  // end( SVMBlock::add_abstract_samples )

/*--------------------------------------------------------------------------*/

void SVMBlock::rmv_abstract_samples( Subset & dk , ModParam issueAMod )
{
 if( ( ! ( AR & HasVar ) ) || dk.empty() )
  return;

 /* The Objective and the Constraint go first, so that nothing is left
  * pointing at a Variable that is about to be destroyed. */

 if( ! ( AR & PrimalF ) ) {   // the dual formulation - - - - - - - - - - - -
                              //- - - - - - - - - - - - - - - - - - - - - - -
  if( ( AR & HasObj ) && ( AR & WDualF ) ) {
   // the multipliers come after z and t, which stay
   const Index h = f_m + ( f_reg_bias ? 1 : 0 );
   Subset ok( dk.size() );
   for( Index t = 0 ; t < dk.size() ; ++t )
    ok[ t ] = h + dk[ t ];

   static_cast< DQuadFunction * >( f_obj.get_function() )
     ->remove_variables( std::move( ok ) , true , un_ModBlock( issueAMod ) );
   }
  else if( AR & HasObj )
   static_cast< QuadFunction * >( f_obj.get_function()
                                  )->remove_variables( Subset( dk ) , true ,
                                                     un_ModBlock( issueAMod )
                                                       );

  if( ( AR & HasCns ) && ( AR & WDualF ) ) {
   /* The multipliers that go are in the rows only where their entry of the
    * data is not zero, hence at a position that changes from row to row: it
    * is found by scanning each row for them. */
   std::unordered_set< const Variable * > gone;
   { auto ak = v_alpha_var.begin();
     Index k = 0;
     for( auto t : dk ) {
      std::advance( ak , t - k );
      k = t;
      gone.insert( &(*ak) );
      }
     }

   auto drop = [ & ]( FRowConstraint & row ) {
    auto lf = static_cast< LinearFunction * >( row.get_function() );
    Subset pos;
    const auto & pairs = lf->get_v_var();
    for( Index h = 0 ; h < pairs.size() ; ++h )
     if( gone.count( pairs[ h ].first ) )
      pos.push_back( h );
    if( ! pos.empty() )
     lf->remove_variables( std::move( pos ) , true ,
			   un_ModBlock( issueAMod ) );
    };

   for( auto & row : v_zdef )
    drop( row );
   if( f_reg_bias )
    drop( f_tdef );
   }

  if( AR & HasCns ) {
   if( ! f_reg_bias )
    static_cast< LinearFunction * >( f_eq.get_function()
                                     )->remove_variables( Subset( dk ) , true ,
                                                     un_ModBlock( issueAMod )
                                                          );

   remove_dynamic_constraints( v_box , Subset( dk ) , true , issueAMod );
   }

  remove_dynamic_variables( v_alpha_var , Subset( dk ) , true , issueAMod ,
                            issueAMod );
  return;
  }

 // the primal formulation- - - - - - - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( AR & HasObj ) {
  /* The slacks come after the weights and the bias in the Objective, which
   * stay: the indices of the ones that go are shifted accordingly. */
  Subset ok( dk.size() );
  for( Index t = 0 ; t < dk.size() ; ++t )
   ok[ t ] = f_m + 1 + dk[ t ];

  static_cast< DQuadFunction * >( f_obj.get_function()
                                  )->remove_variables( std::move( ok ) , true ,
                                                     un_ModBlock( issueAMod )
                                                       );
  }

 if( AR & HasCns ) {
  remove_dynamic_constraints( v_cons , Subset( dk ) , true , issueAMod );
  remove_dynamic_constraints( v_xi_box , Subset( dk ) , true , issueAMod );
  }

 remove_dynamic_variables( v_xi , Subset( dk ) , true , issueAMod ,
                           issueAMod );

 }  // end( SVMBlock::rmv_abstract_samples )

/*--------------------------------------------------------------------------*/

void SVMBlock::remap_model( const IndexVec & o_di , const doubleVec & o_ds ,
                            const Subset & o_smpl )
{
 v_dcoef.clear();   // the coefficients of the model follow the samples

 auto & alpha = f_training_Results->v_alpha;
 if( alpha.empty() ) {   // there is no model to realign
  alpha.assign( get_NDual() , 0 );
  return;
  }

 /* Which old dual index each new one was: the two are matched by the sample
  * they refer to and by their sign, which is all that identifies a dual index
  * [see the comments to SVMBlock for the dual index space]. */

 std::map< std::pair< Index , bool > , Index > o_k;
 for( Index k = 0 ; k < o_di.size() ; ++k )
  o_k[ { o_di[ k ] , o_ds[ k ] > 0 } ] = k;

 doubleVec n_alpha( get_NDual() , 0 );
 for( Index k = 0 ; k < n_alpha.size() ; ++k ) {
  const Index i = o_smpl[ v_di[ k ] ];
  if( i == Inf< Index >() )   // a new sample: its multiplier starts at zero
   continue;
  auto it = o_k.find( { i , v_ds[ k ] > 0 } );
  if( ( it != o_k.end() ) && ( it->second < alpha.size() ) )
   n_alpha[ k ] = alpha[ it->second ];
  }

 alpha = std::move( n_alpha );

 // the model is no longer the one of a primal, the samples having changed
 f_training_Results->v_w.clear();

 }  // end( SVMBlock::remap_model )

/*--------------------------------------------------------------------------*/
/*------------- REALIGNING THE ABSTRACT REPRESENTATION ---------------------*/
/*--------------------------------------------------------------------------*/

unsigned char SVMBlock::remap( void )
{
 if( v_ds.empty() )   // there is no parametric map yet, hence no abstract
  return( eARNone );  // representation either

 auto o_ds = v_ds;
 auto o_dq = v_dq;

 set_dual_data();

 v_dcoef.clear();  // the coefficients of the model depend on the map

 if( ! AR )
  return( eARNone );

 if( ( v_ds.size() != o_ds.size() ) ||
     ( ! std::equal( v_ds.begin() , v_ds.end() , o_ds.begin() ) ) )
  return( eARAll );  // the signs are all over both formulations

 if( std::equal( v_dq.begin() , v_dq.end() , o_dq.begin() ) )
  return( eARNone );

 // the coefficients q are the linear part of the Objective of the dual and
 // the sides of the constraints of the primal
 return( ( AR & PrimalF ) ? eARSides : eARObjective );

 }  // end( SVMBlock::remap )

/*--------------------------------------------------------------------------*/

unsigned char SVMBlock::remap_targets( doubleVec && o_y )
{
 try {
  return( remap() );
  }
 catch( ... ) {
  /* The targets are only checked while the parametric map is built, hence a
   * rejected one is found once it has been written: put the previous ones
   * back, so that the SVMBlock is left exactly as it was. */
  v_y = std::move( o_y );
  set_dual_data();
  throw;
  }

 }  // end( SVMBlock::remap_targets )

/*--------------------------------------------------------------------------*/

void SVMBlock::update_abstract( unsigned char what , ModParam issueMod ,
                                ModParam issueAMod )
{
 if( ( ! AR ) || ( what == eARNone ) || ( ! not_dry_run( issueAMod ) ) )
  return;

 /* With the consensus structure the abstract representation is all in the
  * chunks, which hold a copy of the data and of the hyper-parameters: no
  * change of theirs can be made in place there, whence the whole thing is
  * dealt out anew, exactly as if everything had changed. */
 if( ( what & eARAll ) || ( AR & ( Consensus | Benders ) ) ) {
  rebuild_abstract( issueMod );
  return;
  }

 /* A change of one hyper-parameter can touch the bounds, the sides and the
  * Objective at once, and each of the three issues its own Modification, or
  * its own group of them: they are packed in one channel, so that whoever
  * receives them receives the whole change as a single group, with the
  * groups of each piece nested into it. */

 unsigned int pieces = 0;
 if( AR & HasCns ) {
  if( what & eARBounds )
   ++pieces;
  if( what & eARSides )
   ++pieces;
  }
 if( ( what & eARObjective ) && ( AR & HasObj ) )
  ++pieces;

 const auto iAM = open_if_needed( issueAMod , pieces );

 if( AR & HasCns ) {
  if( what & eARBounds )
   update_abstract_bounds( iAM );
  if( what & eARSides )
   update_abstract_sides( iAM );
  }

 if( ( what & eARObjective ) && ( AR & HasObj ) )
  update_abstract_objective( iAM );

 close_if_needed( iAM , pieces );

 }  // end( SVMBlock::update_abstract )

/*--------------------------------------------------------------------------*/

void SVMBlock::update_abstract_bounds( ModParam issueAMod )
{
 if( AR & PrimalF )  // the slacks are bounded by zero, which never changes
  return;

 const double ub = get_ub();

 // every box changes together when C does: they travel as one group
 const Index num = std::count_if( v_box.begin() , v_box.end() ,
                                 [ ub ]( auto & bx ) {
                                  return( bx.get_rhs() != ub );
                                  } );
 if( ! num )
  return;

 const auto iAM = open_if_needed( un_ModBlock( issueAMod ) , num );
 for( auto & bx : v_box )
  if( bx.get_rhs() != ub )
   bx.set_rhs( ub , iAM );
 close_if_needed( iAM , num );

 }  // end( SVMBlock::update_abstract_bounds )

/*--------------------------------------------------------------------------*/

void SVMBlock::update_abstract_sides( ModParam issueAMod )
{
 if( ! ( AR & PrimalF ) ) {
  /* The only side of the dual is the right-hand side of the equality
   * constraint, which is the coefficient of the bias in the linear term of
   * the primal [see set_linear_term()]; if the bias is regularised there is
   * no equality constraint, and the coefficient rather is in the Objective. */
  if( ( ! f_reg_bias ) && ( f_eq.get_rhs() != f_mu ) )
   f_eq.set_both( f_mu , un_ModBlock( issueAMod ) );

  return;
  }

 Index num = 0;
 Index k = 0;
 for( auto & ck : v_cons )
  if( ck.get_lhs() != - v_dq[ k++ ] )
   ++num;
 if( ! num )
  return;

 const auto iAM = open_if_needed( un_ModBlock( issueAMod ) , num );
 k = 0;
 for( auto & ck : v_cons ) {
  if( ck.get_lhs() != - v_dq[ k ] )
   ck.set_lhs( - v_dq[ k ] , iAM );
  ++k;
  }
 close_if_needed( iAM , num );

 }  // end( SVMBlock::update_abstract_sides )

/*--------------------------------------------------------------------------*/

void SVMBlock::update_abstract_objective( ModParam issueAMod )
{
 const Index N = get_NDual();

 if( AR & WDualF ) {  // the dual with the weights - - - - - - - - - -
		      //- - - - - - - - - - - - - - - - - - - - - - - -
  doubleVec quad , lin;
  get_wdual_terms( quad , lin );
  const Index tot = quad.size();

  // the terms and the constant travel together, being one change
  const auto iAM = open_if_needed( un_ModBlock( issueAMod ) , 2 );

  static_cast< DQuadFunction * >( f_obj.get_function() )
    ->modify_terms( quad.begin() , lin.begin() , Range( 0 , tot ) , iAM );

  static_cast< DQuadFunction * >( f_obj.get_function() )
    ->set_constant_term( get_dual_constant() , iAM );

  close_if_needed( iAM , 2 );
  return;
  }

 if( ! ( AR & PrimalF ) ) {  // the dual formulation- - - - - - - - - - - - -
                             //- - - - - - - - - - - - - - - - - - - - - - - -
  /* Only the linear coefficients and the diagonal of the Hessian are reset,
   * the off-diagonal terms depending on the Gram matrix and on the signs
   * alone: whatever changes those rebuilds the abstract representation. */
  auto & K = get_K();
  const double rb = f_reg_bias ? 1 : 0;
  const double d = f_squared_loss ? 1 / ( 2 * f_C ) : 0;
  const double rw = f_reg_weight;

  doubleVec shift;
  get_dual_shifts( shift );

  doubleVec quad( N ) , lin( N );
  for( Index k = 0 ; k < N ; ++k ) {
   const double sk = v_ds[ k ];
   const double Kkk = K[ std::size_t( v_di[ k ] ) * f_n + v_di[ k ] ];
   lin[ k ] = - v_dq[ k ] + shift[ k ];
   quad[ k ] = - ( sk * sk * ( Kkk + rb ) / rw + d ) / 2;
   }

  /* The diagonal and the linear coefficients of a QuadFunction are those of
   * the DQuadFunction it derives from, whence they are set through the
   * latter; the off-diagonal terms, which it adds, are left alone. The
   * terms and the constant travel together, being one change. */
  const auto iAM = open_if_needed( un_ModBlock( issueAMod ) , 2 );

  static_cast< DQuadFunction * >( f_obj.get_function()
   )->modify_terms( quad.begin() , lin.begin() , Range( 0 , N ) , iAM );

  static_cast< DQuadFunction * >( f_obj.get_function()
   )->set_constant_term( get_dual_constant() , iAM );

  close_if_needed( iAM , 2 );
  return;
  }

 // the primal formulation- - - - - - - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 const double rw = f_reg_weight / 2;
 const Index tot = f_m + 1 + N;

 doubleVec quad( tot ) , lin( tot , 0 );

 for( Index j = 0 ; j < f_m ; ++j ) {
  quad[ j ] = rw;
  if( ! v_lambda.empty() )
   lin[ j ] = v_lambda[ j ];
  }

 quad[ f_m ] = f_reg_bias ? rw : 0;
 lin[ f_m ] = f_mu;

 for( Index k = 0 ; k < N ; ++k ) {
  quad[ f_m + 1 + k ] = f_squared_loss ? f_C : 0;
  lin[ f_m + 1 + k ] = f_squared_loss ? 0 : f_C;
  }

 static_cast< DQuadFunction * >( f_obj.get_function()
  )->modify_terms( quad.begin() , lin.begin() , Range( 0 , tot ) ,
                   un_ModBlock( issueAMod ) );

 }  // end( SVMBlock::update_abstract_objective )

/*--------------------------------------------------------------------------*/

void SVMBlock::get_wdual_terms( doubleVec & quad , doubleVec & lin ) const
{
 const Index N = get_NDual();
 const Index nt = f_reg_bias ? 1 : 0;
 const double d = f_squared_loss ? 1 / ( 2 * f_C ) : 0;
 const double rw = f_reg_weight;

 quad.assign( f_m + nt + N , 0 );
 lin.assign( f_m + nt + N , 0 );

 // - || z - lambda ||^2 / ( 2 rw ), whose constant is get_dual_constant()
 for( Index j = 0 ; j < f_m ; ++j ) {
  quad[ j ] = -1 / ( 2 * rw );
  if( ! v_lambda.empty() )
   lin[ j ] = v_lambda[ j ] / rw;
  }

 // - ( t - mu )^2 / ( 2 rw ), mu being otherwise the side of "eq"
 if( nt ) {
  quad[ f_m ] = -1 / ( 2 * rw );
  lin[ f_m ] = f_mu / rw;
  }

 // - q^T alpha - d / 2 || alpha ||^2
 for( Index k = 0 ; k < N ; ++k ) {
  quad[ f_m + nt + k ] = -d / 2;
  lin[ f_m + nt + k ] = -v_dq[ k ];
  }

 }  // end( SVMBlock::get_wdual_terms )

/*--------------------------------------------------------------------------*/

std::vector< v_coeff_pair >
SVMBlock::weight_row_coeffs( const std::vector< ColVariable * > & pa ,
			     Index k0 ) const
{
 std::vector< v_coeff_pair > rows( f_m );

 for( Index t = 0 ; t < pa.size() ; ++t ) {
  const Index k = k0 + t;
  const double sk = v_ds[ k ];
  const double * xi = get_x( v_di[ k ] );
  for( Index j = 0 ; j < f_m ; ++j )
   if( xi[ j ] && is_active_feature( j ) )
    rows[ j ].emplace_back( pa[ t ] , -sk * xi[ j ] );
  }

 return( rows );

 }  // end( SVMBlock::weight_row_coeffs )

/*--------------------------------------------------------------------------*/

void SVMBlock::generate_weight_rows( void )
{
 std::vector< ColVariable * > pa;
 pa.reserve( v_alpha_var.size() );
 for( auto & ak : v_alpha_var )
  pa.push_back( &ak );

 auto rows = weight_row_coeffs( pa , 0 );

 // z_j - sum_k s_k x_{ i( k ) j } alpha_k = 0
 v_zdef.resize( f_m );
 for( Index j = 0 ; j < f_m ; ++j ) {
  rows[ j ].emplace( rows[ j ].begin() , &v_w[ j ] , double( 1 ) );
  v_zdef[ j ].set_both( 0 );
  v_zdef[ j ].set_function( new LinearFunction( std::move( rows[ j ] ) , 0 ) );
  }

 add_static_constraint( v_zdef , "zdef" );

 if( f_reg_bias ) {  // t - s^T alpha = 0
  v_coeff_pair coeffs;
  coeffs.reserve( pa.size() + 1 );
  coeffs.emplace_back( &f_b_var , double( 1 ) );
  for( Index k = 0 ; k < pa.size() ; ++k )
   coeffs.emplace_back( pa[ k ] , -v_ds[ k ] );

  f_tdef.set_both( 0 );
  f_tdef.set_function( new LinearFunction( std::move( coeffs ) , 0 ) );

  add_static_constraint( f_tdef , "tdef" );
  }

 }  // end( SVMBlock::generate_weight_rows )

/*--------------------------------------------------------------------------*/

void SVMBlock::rebuild_abstract( ModParam issueMod )
{
 if( AR ) {
  const auto oAR = AR;

  delete_abstract();

  /* The chunks of the consensus structure hold a copy of their samples and
   * of the hyper-parameters, hence whatever brings us here makes them stale
   * as well: they are dealt out anew, keeping the structure that was asked
   * for. This is done between the destruction of the abstract representation
   * and its regeneration, the structure coming first. Those of the Benders
   * one hold nothing of their own, but the samples they are dealt is data
   * all the same. */
  if( oAR & ( Consensus | Benders ) ) {
   const Index P = f_P;
   const int type = f_structure;
   f_P = 1;
   guts_of_set_structure( type , P );
   }

  /* The same parts of the same formulation are generated anew: which one it
   * was is what the bits of AR say, so that no Configuration has to be kept
   * around for this. */
  SimpleConfiguration< int > cfg( ( oAR & PrimalF )  ? kPrimal
				  : ( oAR & WDualF ) ? kWDual
						     : kWolfeDual );

  if( oAR & HasVar )
   generate_abstract_variables( & cfg );
  if( oAR & HasCns )
   generate_abstract_constraints();
  if( oAR & HasObj )
   generate_objective();
  }

 // a NBModification is read by anyone, whatever they read
 if( issue_pmod( issueMod , Modification::eModAll ) && anyone_there() )
  Block::add_Modification( std::make_shared< NBModification >( this ) ,
                           Observer::par2chnl( issueMod ) );

 }  // end( SVMBlock::rebuild_abstract )


/*--------------------------------------------------------------------------*/
/*------------------------------ THE KERNEL --------------------------------*/
/*--------------------------------------------------------------------------*/

double SVMBlock::get_ub( void ) const
{
 return( f_squared_loss ? Inf< double >() : f_C );

 }  // end( SVMBlock::get_ub )

/*--------------------------------------------------------------------------*/

double SVMBlock::get_gamma( void ) const
{
 if( f_gamma > 0 )
  return( f_gamma );

 if( ! f_m )
  throw( std::logic_error( "SVMBlock::get_gamma: no data set is loaded" ) );

 /* The conventional values of gamma are derived from the data set, hence
  * they are the same at every call: they are computed once and cached, since
  * this is called for each of the O( n^2 ) entries of the Gram matrix and
  * deriving it costs O( n m ). */
 if( f_gamma_res > 0 )
  return( f_gamma_res );

 const Index ma = get_NActiveFeatures();

 if( f_gamma == double( dGammaScale ) ) {
  /* 1 / ( m * Var( X ) ), with the variance taken over all the entries of
   * the data set, save that the entries of an inactive feature are none of
   * the kernel's business and are therefore left out of both. */

  double sz , mean = 0 , var = 0;

  if( v_afeat.empty() ) {
   sz = double( v_X.size() );
   for( auto xi : v_X )
    mean += xi;
   mean /= sz;

   for( auto xi : v_X )
    var += ( xi - mean ) * ( xi - mean );
   }
  else {
   sz = double( f_n ) * ma;
   for( Index i = 0 ; i < f_n ; ++i ) {
    const double * xi = get_x( i );
    for( auto j : v_afeat )
     mean += xi[ j ];
    }
   mean /= sz;

   for( Index i = 0 ; i < f_n ; ++i ) {
    const double * xi = get_x( i );
    for( auto j : v_afeat )
     var += ( xi[ j ] - mean ) * ( xi[ j ] - mean );
    }
   }

  var /= sz;

  if( var > 0 )
   return( f_gamma_res = 1 / ( ma * var ) );
  }

 return( f_gamma_res = 1 / double( ma ) );  // dGammaAuto, or a
                                            // degenerate data set

 }  // end( SVMBlock::get_gamma )

/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/

void SVMBlock::set_sparse_density( double density )
{
 if( ( density < 0 ) || ( density > 1 ) )
  throw( std::invalid_argument(
      "SVMBlock::set_sparse_density: the density must be between 0 and 1" ) );

 f_sparse_density = density;

 drop_sparse();   // what is built was built under the previous one

 }  // end( SVMBlock::set_sparse_density )

/*--------------------------------------------------------------------------*/

void SVMBlock::build_sparse( void ) const
{
 f_sparse = 2;   // dense until the count says otherwise

 v_Xp.clear();
 v_Xi.clear();
 v_Xv.clear();
 v_Xn2.clear();

 // a density of zero is "read them dense whatever they hold", and the
 // nonzeroes need not even be counted
 if( ! f_sparse_density )
  return;

 if( ( ! f_n ) || ( ! f_m ) || ( v_X.size() < std::size_t( f_n ) * f_m ) )
  return;

 std::size_t nnz = 0;
 for( auto xi : v_X )
  if( xi != 0 )
   ++nnz;

 /* Above the density that set_sparse_density() holds the dense reading wins,
  * and the lists would only cost the memory. */

 if( double( nnz ) > f_sparse_density * double( f_n ) * double( f_m ) )
  return;

 v_Xp.resize( f_n + 1 );
 v_Xi.reserve( nnz );
 v_Xv.reserve( nnz );
 v_Xn2.resize( f_n );

 v_Xp[ 0 ] = 0;
 for( Index i = 0 ; i < f_n ; ++i ) {
  const double * x = get_x( i );
  double n2 = 0;
  for( Index j = 0 ; j < f_m ; ++j )
   if( ( x[ j ] != 0 ) && is_active_feature( j ) ) {
    v_Xi.push_back( j );
    v_Xv.push_back( x[ j ] );
    n2 += x[ j ] * x[ j ];
    }
  v_Xn2[ i ] = n2;
  v_Xp[ i + 1 ] = Index( v_Xi.size() );
  }

 f_sparse = 1;

 }  // end( SVMBlock::build_sparse )

/*--------------------------------------------------------------------------*/

double SVMBlock::kernel_sparse( Index i , Index j ) const
{
 const Index ei = v_Xp[ i + 1 ] , ej = v_Xp[ j + 1 ];
 Index a = v_Xp[ i ] , b = v_Xp[ j ];

 /* The Laplacian one is the only kernel that reads the features where only
  * one of the two samples has a nonzero, the other contributing its own
  * value there, hence it walks the union rather than the intersection. */

 if( f_kernel == kLaplacian ) {
  double d = 0;
  while( ( a < ei ) && ( b < ej ) )
   if( v_Xi[ a ] == v_Xi[ b ] ) {
    d += std::abs( v_Xv[ a ] - v_Xv[ b ] );
    ++a;
    ++b;
    }
   else
    if( v_Xi[ a ] < v_Xi[ b ] )
     d += std::abs( v_Xv[ a++ ] );
    else
     d += std::abs( v_Xv[ b++ ] );

  for( ; a < ei ; ++a )
   d += std::abs( v_Xv[ a ] );
  for( ; b < ej ; ++b )
   d += std::abs( v_Xv[ b ] );

  return( std::exp( - get_gamma() * d ) );
  }

 double d = 0;
 while( ( a < ei ) && ( b < ej ) )
  if( v_Xi[ a ] == v_Xi[ b ] ) {
   d += v_Xv[ a ] * v_Xv[ b ];
   ++a;
   ++b;
   }
  else
   if( v_Xi[ a ] < v_Xi[ b ] )
    ++a;
   else
    ++b;

 switch( f_kernel ) {
  case( kLinear ):
   return( d );

  case( kPoly ):
   return( std::pow( get_gamma() * d + f_coef0 , f_degree ) );

  case( kGaussian ): {
   /* || x - z ||^2 is read off the two squared norms and the inner product,
    * which is what makes the Gaussian kernel a sparse operation as well; the
    * subtraction can go a rounding error below zero on two equal samples. */

   const double n2 = v_Xn2[ i ] + v_Xn2[ j ] - 2 * d;
   return( std::exp( - get_gamma() * std::max( n2 , double( 0 ) ) ) );
   }

  case( kSigmoid ):
   return( std::tanh( get_gamma() * d + f_coef0 ) );
  }

 throw( std::logic_error( "SVMBlock::kernel_sparse: unknown kernel type" ) );

 }  // end( SVMBlock::kernel_sparse )

double SVMBlock::kernel( const double * x , const double * z ) const
{
 switch( f_kernel ) {

  case( kLinear ):
   return( dot( x , z ) );

  case( kPoly ):
   return( std::pow( get_gamma() * dot( x , z ) + f_coef0 , f_degree ) );

  case( kGaussian ):
   return( std::exp( - get_gamma() * dist2( x , z ) ) );

  case( kLaplacian ):
   return( std::exp( - get_gamma() * dist1( x , z ) ) );

  case( kSigmoid ):
   return( std::tanh( get_gamma() * dot( x , z ) + f_coef0 ) );
  }

 throw( std::logic_error( "SVMBlock::kernel: unknown kernel type" ) );

 }  // end( SVMBlock::kernel )

/*--------------------------------------------------------------------------*/

SVMBlock::c_doubleVec & SVMBlock::get_K( void ) const
{
 if( v_K.size() == std::size_t( f_n ) * f_n )
  return( v_K );

 v_K.resize( std::size_t( f_n ) * f_n );

 // the value of gamma derived from the data is resolved here, and not
 // concurrently by the threads below
 if( f_kernel != kLinear )
  get_gamma();

 // and so are the lists of the nonzeroes, for the same reason: kernel()
 // builds them the first time it is asked for one, and the threads below
 // would all be asking at once [see build_sparse()]
 if( ! f_sparse )
  build_sparse();

 /* One row per iteration, each writing the upper part of its own row and the
  * corresponding part of the symmetric column, so that every entry is written
  * exactly once. The rows have very different lengths, whence the dynamic
  * scheduling; a small data set is not worth a thread, and is done here. */
 const std::size_t n = f_n;
 auto row = [ this , n ]( const long i ) {
  v_K[ std::size_t( i ) * n + i ] = kernel( Index( i ) , Index( i ) );
  for( std::size_t j = i + 1 ; j < n ; ++j ) {
   const double kij = kernel( Index( i ) , Index( j ) );
   v_K[ std::size_t( i ) * n + j ] = kij;
   v_K[ j * n + i ] = kij;
   }
  };

 /* How many threads is decided by what they would do and by what they cost,
  * both of which are measured: a row of the matrix is n entries of m
  * features each, and a thread is worth starting when the rows it is given
  * cost more than starting it does. On a machine with hundreds of cores, and
  * on a data set of a few hundred samples, this hands the whole thing to one
  * thread, which is the right answer. */

 const unsigned ncores = std::max< unsigned >( 1 ,
					std::thread::hardware_concurrency() );

 const double per_row = double( f_n ) * f_m * dDotCost;
 const double rows = ( per_row > 0 ) ? dThreadCost / per_row
                                     : double( f_n );

 const unsigned nthreads = std::max< unsigned >(
			     1 , std::min< double >( ncores ,
                                                     f_n / std::max( rows ,
                                                          double( 1 ) ) ) );

 if( nthreads > 1 ) {
  /* The threads are started once and kept: on a machine with hundreds of
   * cores starting them costs more than filling the matrix does, and a
   * training that builds many models, as a cross-validation or a grid search
   * does, would pay it once per model. Between two of these loops they sleep,
   * the blocking policy being the default one. The pool is shared, and a
   * ParallelFor cannot be run by two threads at once, whence the lock: the
   * models of a model selection are trained in parallel. */

  static std::mutex K_mutex;
  static ff::ParallelFor pf( ncores );

  std::lock_guard< std::mutex > lock( K_mutex );
  pf.parallel_for( 0 , f_n , 1 , 1 , row , nthreads );
  }
 else
  for( Index i = 0 ; i < f_n ; ++i )
   row( i );

 return( v_K );

 }  // end( SVMBlock::get_K )

/*--------------------------------------------------------------------------*/

void SVMBlock::drop_K( void ) const
{
 v_K.clear();
 drop_K_cache();

 }  // end( SVMBlock::drop_K )

/*--------------------------------------------------------------------------*/

void SVMBlock::drop_K_cache( void ) const
{
 /* The active set is a pointer into whatever the algorithm holds, and it says
  * which entries of a row are worth computing: it cannot survive the cache
  * that was filled under it, and the algorithm declares it again when it has
  * one. */
 f_K_act = nullptr;
 f_K_nact = 0;

 v_K_cache.clear();
 v_K_slot.clear();
 v_K_mask.clear();
 K_lru.clear();
 K_row2slot.clear();
 f_K_slots = 0;
 f_K_words = 0;

 }  // end( SVMBlock::drop_K_cache )

/*--------------------------------------------------------------------------*/

void SVMBlock::set_K_memory( double bytes )
{
 if( bytes < 0 )
  throw( std::invalid_argument(
       "SVMBlock::set_K_memory: the budget cannot be negative" ) );

 f_K_memory = bytes;

 drop_K();   // whatever is cached was cached under the previous budget

 }  // end( SVMBlock::set_K_memory )

/*--------------------------------------------------------------------------*/

void SVMBlock::set_K_active( const Index * samples , Index n ,
                             bool subset ) const
{
 if( ( samples == f_K_act ) && ( n == f_K_nact ) )
  return;

 /* What is cached was filled in for the previous set, hence it has holes for
  * this one and has to go, the whole matrix, which has no holes, staying.
  * A set contained in the previous one is the exception: the rows then carry
  * more entries than will be read, which does no harm. */

 /* Nothing is thrown away: each row knows which of its entries it has [see
  * v_K_mask], and gets the ones it is missing when it is asked for again. */

 f_K_act = samples;
 f_K_nact = samples ? n : 0;

 }  // end( SVMBlock::set_K_active )

/*--------------------------------------------------------------------------*/

const double * SVMBlock::K_row( Index i , bool full ) const
{
 if( i >= f_n )
  throw( std::invalid_argument( "SVMBlock::get_K_row: no such row" ) );

 // whoever asked for the whole matrix has it: read the row out of it
 if( v_K.size() == std::size_t( f_n ) * f_n )
  return( v_K.data() + std::size_t( i ) * f_n );

 /* A budget that would pay for the whole matrix is not a reason to compute
  * it: what decides is how many of its rows the algorithm reads, which is a
  * fraction of them whenever the support set is one, and the cache pays for
  * the rows that are read alone. A budget above the matrix simply means that
  * the cache never evicts anything, i.e., that the matrix is built as it is
  * read and once. The whole of it is computed only for whoever asks for the
  * whole of it [see get_K()].
  *
  * The cache: as many rows as the budget pays for, and never fewer than the
  * two an algorithm holds while it updates along a pair. */

 if( ! f_K_slots ) {
  const double room = f_K_memory / ( double( f_n ) * sizeof( double ) );
  // more slots than rows is memory that nothing can ever use
  f_K_slots = std::min( f_n , std::max< Index >( 2 , Index( room ) ) );
  v_K_cache.resize( std::size_t( f_K_slots ) * f_n );
  v_K_slot.assign( f_K_slots , f_n );   // f_n = "this slot holds nothing"
  f_K_words = ( std::size_t( f_n ) + 63 ) / 64;
  v_K_mask.assign( f_K_words * f_K_slots , 0 );
  K_lru.clear();
  K_row2slot.clear();
  if( f_kernel != kLinear )
   get_gamma();   // resolved once, as in get_K()
  }

 Index slot;
 auto it = K_row2slot.find( i );
 if( it != K_row2slot.end() ) {        // it is there: the most recent now
  slot = it->second.first;
  K_lru.splice( K_lru.end() , K_lru , it->second.second );

  }
 else {
  if( K_lru.size() < f_K_slots )       // there is an empty slot
   slot = Index( K_lru.size() );
  else {                               // evict the least recently used
   slot = K_lru.front();
   K_row2slot.erase( v_K_slot[ slot ] );
   K_lru.pop_front();
   }

  v_K_slot[ slot ] = i;
  K_row2slot[ i ] = { slot , K_lru.insert( K_lru.end() , slot ) };
  std::fill_n( v_K_mask.begin() + f_K_words * slot , f_K_words , 0 );
  }

 std::uint64_t * mask = v_K_mask.data() + f_K_words * slot;

 auto missing = [ mask ]( Index j ) {
  return( ! ( mask[ j / 64 ] & ( std::uint64_t( 1 ) << ( j % 64 ) ) ) );
  };

 auto mark = [ mask ]( Index j ) {
  mask[ j / 64 ] |= std::uint64_t( 1 ) << ( j % 64 );
  };

 double * row = v_K_cache.data() + std::size_t( slot ) * f_n;

 /* Only the entries that are going to be read [see set_K_active()]: with the
  * active set a fraction of the data set, this is where the row stops costing
  * O( n m ). */

 /* The entries the active set asks for, when they are few enough to be worth
  * the sparse writing: below half the row, going through the active set and
  * skipping what is there already costs less than the row does, above it the
  * row is filled in as it lies, which the memory likes better and which the
  * mask then records in full. */

 if( ( ! full ) && f_K_act &&
     ( 2 * std::size_t( f_K_nact ) < std::size_t( f_n ) ) )
  for( Index t = 0 ; t < f_K_nact ; ++t ) {
   const Index j = f_K_act[ t ];
   if( missing( j ) ) {
    row[ j ] = kernel( i , j );
    mark( j );
    }
   }
 else {
  for( Index j = 0 ; j < f_n ; ++j )
   if( missing( j ) )
    row[ j ] = kernel( i , j );

  /* Every entry of the row is there now, and the mask says so. What it must
   * not say is that the bits past the end of the row are there too: they
   * stand for no entry today, but they do as soon as samples are added and
   * the row grows into them, and a bit set on an entry that was never
   * computed is a garbage value served as a good one. */

  const std::size_t whole = std::size_t( f_n ) / 64;
  std::fill_n( v_K_mask.begin() + f_K_words * slot , whole ,
               ~ std::uint64_t( 0 ) );
  if( whole < f_K_words )
   v_K_mask[ f_K_words * slot + whole ] =
    ( std::uint64_t( 1 ) << ( std::size_t( f_n ) % 64 ) ) - 1;
  }

 return( row );

 }  // end( SVMBlock::K_row )

/*--------------------------------------------------------------------------*/
/*------------------------------ THE STRUCTURE -----------------------------*/
/*--------------------------------------------------------------------------*/

void SVMBlock::set_structure( Configuration * strc )
{
 static const std::string _prfx = "SVMBlock::set_structure: ";

 if( ( ! strc ) && f_BlockConfig )
  strc = f_BlockConfig->f_structure_Configuration;

 if( ! strc )  // nobody is choosing: the structure is left as it is
  return;

 /* The structure says two things, which decomposition and in how many
  * chunks: a plain int is the number of chunks of the consensus one, which
  * is what it meant when that was the only structure there was. */

 int type = kConsensus;
 int P = 0;

 if( auto ci = dynamic_cast< SimpleConfiguration< int > * >( strc ) )
  P = ci->value();
 else
  if( auto cp = dynamic_cast<
       SimpleConfiguration< std::pair< int , int > > * >( strc ) ) {
   type = cp->value().first;
   P = cp->value().second;
   }
  else
   throw( std::invalid_argument( _prfx + "the structure of a SVMBlock is a "
                                 "SimpleConfiguration< std::pair< int , int "
                                 "> >, the decomposition and the number of "
                                 "chunks, or a SimpleConfiguration< int >, "
                                 "the number of chunks of the consensus "
                                 "one" ) );

 if( P < 1 )
  throw( std::invalid_argument( _prfx + "the chunks must be at least one" ) );

 if( ( type != kConsensus ) && ( type != kBenders ) )
  throw( std::invalid_argument( _prfx + "unknown decomposition" ) );

 guts_of_set_structure( type , Index( P ) );

 }  // end( SVMBlock::set_structure )

/*--------------------------------------------------------------------------*/

void SVMBlock::deal_out_samples( Index P )
{
 /* The samples are dealt out to the chunks round-robin after having been
  * sorted by target, so that consecutive samples in the order end up in
  * different chunks: for a classification problem this means that each chunk
  * gets samples of both classes as long as there are at least P of the least
  * numerous one, which is what keeps its subproblem bounded. */

 std::vector< Index > order( f_n );
 std::iota( order.begin() , order.end() , Index( 0 ) );

 auto & y = v_y;
 std::stable_sort( order.begin() , order.end() ,
                   [ &y ]( Index i , Index j ) {
                    return( y[ i ] < y[ j ] );
                    } );

 v_chunk.assign( P , Subset() );
 for( Index t = 0 ; t < f_n ; ++t )
  v_chunk[ t % P ].push_back( order[ t ] );

 }  // end( SVMBlock::deal_out_samples )

/*--------------------------------------------------------------------------*/

SVMBlock::Subset SVMBlock::chunk_dual( Index p ) const
{
 // the chunk of each sample, so that the dual indices follow the sample
 // they refer to
 Subset smap( f_n , 0 );
 for( Index q = 0 ; q < v_chunk.size() ; ++q )
  for( auto i : v_chunk[ q ] )
   smap[ i ] = q;

 Subset dk;
 for( Index k = 0 ; k < get_NDual() ; ++k )
  if( smap[ v_di[ k ] ] == p )
   dk.push_back( k );

 return( dk );

 }  // end( SVMBlock::chunk_dual )

/*--------------------------------------------------------------------------*/

void SVMBlock::guts_of_set_structure( int type , Index P )
{
 static const std::string _prfx = "SVMBlock::set_structure: ";

 if( ( P == f_P ) && ( ( P == 1 ) || ( type == f_structure ) ) )
  return;         // the structure being asked for is the one there is

 if( AR & HasVar )
  throw( std::logic_error( _prfx + "the abstract representation has been "
                           "generated already, hence the structure can no "
                           "longer be changed" ) );

 for( auto sub : v_Block )   // the sub-Block are the wrong ones
  delete sub;
 v_Block.clear();
 v_chunk.clear();

 f_P = P;
 f_structure = type;
 AR &= ~( Consensus | Benders );

 if( f_P == 1 )   // no structure at all, the training problem is one Block
  return;

 check_data();

 if( f_kernel != kLinear )
  throw( std::invalid_argument( _prfx + "only the linear kernel has the "
                                "explicit feature map the primal of a chunk "
                                "needs" ) );

 if( f_P > f_n )
  throw( std::invalid_argument( _prfx + "more chunks than samples" ) );

 deal_out_samples( f_P );

 if( f_structure == kBenders ) {
  /* Each chunk holds the slacks of its own samples, their margin Constraint
   * and its share of the loss: all of it is abstract, the data staying in
   * the SVMBlock, hence the sub-Block are built empty here and filled in
   * when the abstract representation is generated. They are ordinary Block,
   * a loss with no model of its own being no SVM training problem. */

  for( Index p = 0 ; p < f_P ; ++p )
   add_nested_Block( new AbstractBlock( this ) );

  AR |= Benders;
  return;
  }

 // one sub-Block per chunk - - - - - - - - - - - - - - - - - - - - - - - - -

 for( Index p = 0 ; p < f_P ; ++p ) {
  auto sub = dynamic_cast< SVMBlock * >( new_Block( classname() , this ) );
  if( ! sub )
   throw( std::logic_error( _prfx + classname() +
                            " is not in the Block factory" ) );

  copy_hyperparameters( sub );

  /* The regularisation term is *split* among the chunks, rather than being
   * left in one designated chunk, so that every subproblem stays strongly
   * convex, hence bounded, whatever the multipliers. */
  sub->set_reg_weight( 1 / double( f_P ) );

  doubleVec X( v_chunk[ p ].size() * f_m ) , yp( v_chunk[ p ].size() );

  for( Index t = 0 ; t < v_chunk[ p ].size() ; ++t ) {
   std::copy_n( get_x( v_chunk[ p ][ t ] ) , f_m , X.begin() + t * f_m );
   yp[ t ] = v_y[ v_chunk[ p ][ t ] ];
   }

  sub->load( v_chunk[ p ].size() , f_m , std::move( X ) , std::move( yp ) );

  /* A chunk whose dual signs are all equal has an unbounded Lagrangian
   * subproblem in its bias, since the latter then only appears linearly and
   * moving it in the right direction relaxes all the constraints at once.
   * Regularising the bias makes the subproblem strongly convex in it, hence
   * bounded, so only the other case has to be refused. */
  if( ! f_reg_bias ) {
   auto & sg = sub->get_dual_signs();
   if( std::all_of( sg.begin() , sg.end() ,
                    [ &sg ]( double sk ) { return( sk == sg[ 0 ] ); } ) ) {
    delete sub;
    throw( std::invalid_argument(
     _prfx + "chunk " + std::to_string( p ) + " has samples of one class "
     "only, whose Lagrangian subproblem is unbounded in the bias: either "
     "use fewer chunks or regularise the bias" ) );
    }
   }

  add_nested_Block( sub );
  }

 AR |= Consensus;

 }  // end( SVMBlock::guts_of_set_structure )

/*--------------------------------------------------------------------------*/
/*---------------------- THE ABSTRACT REPRESENTATION -----------------------*/
/*--------------------------------------------------------------------------*/

void SVMBlock::generate_abstract_variables( Configuration * stvv )
{
 static const std::string _prfx =
                                "SVMBlock::generate_abstract_variables: ";

 if( AR & HasVar )  // the Variable are there already
  return;           // nothing to do

 check_data();

 if( AR & Consensus ) {
  /* With the consensus structure the SVMBlock has no Variable of its own,
   * all of them living in the chunks: what is generated here is the primal
   * of each of them, the only formulation the rewriting exists for, and
   * whatever the Configuration says is not used. */
  SimpleConfiguration< int > primal( kPrimal );
  for( auto sub : v_Block )
   sub->generate_abstract_variables( & primal );

  AR |= HasVar;
  return;
  }

 if( AR & Benders ) {
  /* With the Benders structure the SVMBlock is the master, hence it has the
   * model and nothing else, while the slacks of each chunk live in the
   * chunk: the formulation is necessarily the primal, whatever the
   * Configuration says. */
  AR |= PrimalF;

  v_w.resize( f_m );
  for( auto & wj : v_w )
   wj.set_type( ColVariable::kContinuous );
  add_static_variable( v_w , "w" );

  f_b_var.set_type( ColVariable::kContinuous );
  add_static_variable( f_b_var , "b" );

  for( Index p = 0 ; p < f_P ; ++p ) {
   auto sub = static_cast< AbstractBlock * >( v_Block[ p ] );
   auto xi = new std::list< ColVariable >( chunk_dual( p ).size() );
   for( auto & xk : *xi )
    xk.set_type( ColVariable::kContinuous );
   sub->add_dynamic_variable( *xi , "xi" );
   sub->get_dynamic_variable_groups().back()->set_storage_deleter(
					       [ xi ]( void ) { delete xi; } );
   }

  AR |= HasVar;
  return;
  }

 /* Which problem the abstract representation encodes is a Configuration
  * matter: it is not part of the training problem, hence it is not part of
  * the data of the SVMBlock. */
 int wf = kWolfeDual;

 if( ( ! stvv ) && f_BlockConfig )
  stvv = f_BlockConfig->f_static_variables_Configuration;

 if( auto sci = dynamic_cast< SimpleConfiguration< int > * >( stvv ) )
  wf = sci->f_value;

 if( ( wf != kWolfeDual ) && ( wf != kPrimal ) && ( wf != kWDual ) )
  throw( std::invalid_argument( _prfx + "unknown problem" ) );

 if( ( wf != kWolfeDual ) && ( f_kernel != kLinear ) )
  throw( std::invalid_argument( _prfx +
				"the primal and the dual with the "
				"weights are only available for the linear "
				"kernel" ) );

 const Index N = get_NDual();

 if( wf != kPrimal ) {  // the Wolfe dual, with the weights or not- - - - -
			//- - - - - - - - - - - - - - - - - - - - - - - - -
  v_alpha_var.resize( N );
  for( auto & ak : v_alpha_var )
   ak.set_type( ColVariable::kContinuous );

  add_dynamic_variable( v_alpha_var , "alpha" );

  if( wf == kWDual ) {  // z = Z^T alpha and, if any, t = s^T alpha
   AR |= WDualF;

   v_w.resize( f_m );
   for( auto & zj : v_w )
    zj.set_type( ColVariable::kContinuous );
   add_static_variable( v_w , "z" );

   if( f_reg_bias ) {
    f_b_var.set_type( ColVariable::kContinuous );
    add_static_variable( f_b_var , "t" );
    }
   }
  }
 else {                    // the training problem itself- - - - - - - - - - -
                           //- - - - - - - - - - - - - - - - - - - - - - - - -
  AR |= PrimalF;

  v_w.resize( f_m );
  for( auto & wj : v_w )
   wj.set_type( ColVariable::kContinuous );
  add_static_variable( v_w , "w" );

  f_b_var.set_type( ColVariable::kContinuous );
  add_static_variable( f_b_var , "b" );

  v_xi.resize( N );
  for( auto & xk : v_xi )
   xk.set_type( ColVariable::kContinuous );
  add_dynamic_variable( v_xi , "xi" );
  }

 AR |= HasVar;

 }  // end( SVMBlock::generate_abstract_variables )


/*--------------------------------------------------------------------------*/

void SVMBlock::generate_abstract_constraints( Configuration * stcc )
{
 static const std::string _prfx =
                              "SVMBlock::generate_abstract_constraints: ";

 if( AR & HasCns )  // the Constraint are there already
  return;           // nothing to do

 if( ! ( AR & HasVar ) )
  throw( std::logic_error( _prfx + "generate_abstract_variables not called"
                           ) );

 if( AR & Consensus ) {
  /* The consensus constraints, which tie the copy of the model of each chunk
   * to that of the next one and are the only Constraint the SVMBlock has of
   * its own: they are what a Lagrangian Solver relaxes to be left with one
   * independent SVM per chunk. The Constraint of the chunks are generated
   * here as well, so that the whole tree is ready in one call. */

  for( auto sub : v_Block )
   sub->generate_abstract_constraints();

  v_link.resize( ( f_P - 1 ) * ( f_m + 1 ) );
  auto lnk = v_link.begin();

  for( Index p = 0 ; p + 1 < f_P ; ++p ) {
   auto sp = v_Block[ p ];
   auto sq = v_Block[ p + 1 ];

   auto wp = sp->get_static_variable_v< ColVariable >( "w" );
   auto wq = sq->get_static_variable_v< ColVariable >( "w" );
   auto bp = sp->get_static_variable< ColVariable >( "b" );
   auto bq = sq->get_static_variable< ColVariable >( "b" );

   for( Index j = 0 ; j < f_m ; ++j , ++lnk ) {
    LinearFunction::v_coeff_pair coeffs( 2 );
    coeffs[ 0 ] = std::make_pair( & (*wp)[ j ] , double( 1 ) );
    coeffs[ 1 ] = std::make_pair( & (*wq)[ j ] , double( -1 ) );
    lnk->set_both( 0 );
    lnk->set_function( new LinearFunction( std::move( coeffs ) , 0 ) );
    }

   LinearFunction::v_coeff_pair coeffs( 2 );
   coeffs[ 0 ] = std::make_pair( bp , double( 1 ) );
   coeffs[ 1 ] = std::make_pair( bq , double( -1 ) );
   lnk->set_both( 0 );
   lnk->set_function( new LinearFunction( std::move( coeffs ) , 0 ) );
   ++lnk;
   }

  add_static_constraint( v_link , "link" );

  AR |= HasCns;
  return;
  }

 if( AR & Benders ) {
  /* The Constraint of the master are none: the model is free, and everything
   * that binds it is the margin Constraint of the chunks, one per dual
   * index, which are what the model enters and therefore what makes each
   * chunk a value function of it. */

  for( Index p = 0 ; p < f_P ; ++p ) {
   auto sub = static_cast< AbstractBlock * >( v_Block[ p ] );
   const auto dk = chunk_dual( p );

   auto xi = sub->get_dynamic_variable< ColVariable >( "xi" );

   auto xbox = new std::list< LB0Constraint >( dk.size() );
   { auto xk = xi->begin();
     for( auto & bk : *xbox )
      bk.set_variable( &(*(xk++)) );
     }
   sub->add_dynamic_constraint( *xbox , "xibox" );
   sub->get_dynamic_constraint_groups().back()->set_storage_deleter(
					   [ xbox ]( void ) { delete xbox; } );

   // s_k ( < w , x_{ i( k ) } > + b ) + xi_k >= r_k
   auto cons = new std::list< FRowConstraint >( dk.size() );
   { auto xk = xi->begin();
     Index t = 0;
     for( auto & ck : *cons ) {
      const Index k = dk[ t++ ];
      const double sk = v_ds[ k ];
      const double * xi_k = get_x( v_di[ k ] );

      v_coeff_pair coeffs( f_m + 2 );
      for( Index j = 0 ; j < f_m ; ++j )
       coeffs[ j ] = std::make_pair( & v_w[ j ] ,
                                     is_active_feature( j ) ? sk * xi_k[ j ]
                                                            : double( 0 ) );

      coeffs[ f_m ] = std::make_pair( & f_b_var , sk );
      coeffs[ f_m + 1 ] = std::make_pair( &(*(xk++)) , double( 1 ) );

      ck.set_lhs( - v_dq[ k ] );
      ck.set_rhs( Inf< RowConstraint::RHSValue >() );
      ck.set_function( new LinearFunction( std::move( coeffs ) , 0 ) );
      }
     }
   sub->add_dynamic_constraint( *cons , "cons" );
   sub->get_dynamic_constraint_groups().back()->set_storage_deleter(
					   [ cons ]( void ) { delete cons; } );
   }

  AR |= HasCns;
  return;
  }

 const Index N = get_NDual();

 if( ! ( AR & PrimalF ) ) {  // the dual formulation- - - - - - - - - - - - -
                             //- - - - - - - - - - - - - - - - - - - - - - - -
  const double ub = get_ub();

  v_box.resize( N );
  { auto ak = v_alpha_var.begin();
    for( auto & bk : v_box ) {
     bk.set_variable( &(*(ak++)) );
     bk.set_rhs( ub );
     }
    }

  add_dynamic_constraint( v_box , "box" );

  if( ! f_reg_bias ) {  // s^T alpha = 0
   v_coeff_pair coeffs( N );
   { auto ak = v_alpha_var.begin();
     for( Index k = 0 ; k < N ; ++k )
      coeffs[ k ] = std::make_pair( &(*(ak++)) , v_ds[ k ] );
     }

   // the right-hand side is the coefficient of the bias in the linear term
   // of the primal, which is zero save for a chunk [see set_linear_term()]
   f_eq.set_both( f_mu );
   f_eq.set_function( new LinearFunction( std::move( coeffs ) , 0 ) );

   add_static_constraint( f_eq , "eq" );
   }

  if( AR & WDualF )
   generate_weight_rows();
  }
 else {                      // the primal formulation - - - - - - - - - - - -
                             //- - - - - - - - - - - - - - - - - - - - - - - -
  v_xi_box.resize( N );
  { auto xk = v_xi.begin();
    for( auto & bk : v_xi_box )
     bk.set_variable( &(*(xk++)) );
    }

  add_dynamic_constraint( v_xi_box , "xibox" );

  // s_k ( < w , x_{ i( k ) } > + b ) + xi_k >= r_k
  v_cons.resize( N );
  { auto xk = v_xi.begin();
    Index k = 0;
    for( auto & ck : v_cons ) {
     const double sk = v_ds[ k ];
     const double * xi = get_x( v_di[ k ] );

     v_coeff_pair coeffs( f_m + 2 );
     for( Index j = 0 ; j < f_m ; ++j )
      coeffs[ j ] = std::make_pair( & v_w[ j ] ,
                                    is_active_feature( j ) ? sk * xi[ j ]
                                                           : double( 0 ) );

     coeffs[ f_m ] = std::make_pair( & f_b_var , sk );
     coeffs[ f_m + 1 ] = std::make_pair( &(*(xk++)) , double( 1 ) );

     ck.set_lhs( - v_dq[ k ] );
     ck.set_rhs( Inf< RowConstraint::RHSValue >() );
     ck.set_function( new LinearFunction( std::move( coeffs ) , 0 ) );
     ++k;
     }
    }

  add_dynamic_constraint( v_cons , "cons" );
  }

 AR |= HasCns;

 }  // end( SVMBlock::generate_abstract_constraints )

/*--------------------------------------------------------------------------*/

void SVMBlock::generate_objective( Configuration * objc )
{
 static const std::string _prfx = "SVMBlock::generate_objective: ";

 if( AR & HasObj )  // the Objective is there already
  return;           // nothing to do

 if( ! ( AR & HasVar ) )
  throw( std::logic_error( _prfx + "generate_abstract_variables not called"
                           ) );

 if( AR & Consensus ) {
  /* The Objective is all in the chunks, the SVMBlock having no Variable at
   * all; yet an *empty* one is set, because a Solver flattening the whole
   * tree needs it to know the sense of the problem, while a Lagrangian one
   * is fine with it as long as it depends on no Variable. */

  for( auto sub : v_Block )
   sub->generate_objective();

  f_obj.set_function( new LinearFunction() );
  f_obj.set_sense( Objective::eMin , eNoMod );
  set_objective( & f_obj , eNoMod );

  AR |= HasObj;
  return;
  }

 if( AR & Benders ) {
  /* The Objective of the master is the regularisation term alone, the loss
   * of each chunk being the Objective of the chunk: the sum over the tree is
   * the training problem, and projecting the slacks out of each chunk turns
   * its Objective into the value function of the model. */

  const double rw = f_reg_weight / 2;

  v_coeff_triple triples( f_m + 1 );

  for( Index j = 0 ; j < f_m ; ++j )
   triples[ j ] = std::make_tuple( & v_w[ j ] ,
                                   v_lambda.empty() ? double( 0 )
                                                    : v_lambda[ j ] , rw );

  triples[ f_m ] = std::make_tuple( & f_b_var , f_mu ,
                                    f_reg_bias ? rw : double( 0 ) );

  f_obj.set_function( new DQuadFunction( std::move( triples ) , 0 ) ,
                      eNoMod );
  f_obj.set_sense( Objective::eMin , eNoMod );
  set_objective( & f_obj , eNoMod );

  for( Index p = 0 ; p < f_P ; ++p ) {
   auto sub = static_cast< AbstractBlock * >( v_Block[ p ] );
   auto xi = sub->get_dynamic_variable< ColVariable >( "xi" );

   v_coeff_triple ct;
   ct.reserve( xi->size() );
   for( auto & xk : *xi )
    ct.push_back( std::make_tuple( &xk , f_squared_loss ? double( 0 ) : f_C ,
                                   f_squared_loss ? f_C : double( 0 ) ) );

   auto obj = new FRealObjective( sub ,
                                  new DQuadFunction( std::move( ct ) , 0 ) );
   obj->set_sense( Objective::eMin , eNoMod );
   sub->set_objective( obj , eNoMod );
   }

  AR |= HasObj;
  return;
  }

 const Index N = get_NDual();

 if( AR & WDualF ) {  // the dual with the weights - - - - - - - - - -
		      //- - - - - - - - - - - - - - - - - - - - - - - -
  /* max - q^T alpha - || z - lambda ||^2 / ( 2 rw ) [ - ( t - mu )^2 /
   * ( 2 rw ) ] - d / 2 || alpha ||^2, the terms of z first, then that of t,
   * then those of alpha, which are the only dynamic ones and therefore the
   * only ones that are added or removed, at the end. */
  doubleVec quad , lin;
  get_wdual_terms( quad , lin );

  v_coeff_triple triples( quad.size() );
  Index h = 0;
  for( auto & zj : v_w ) {
   triples[ h ] = std::make_tuple( &zj , lin[ h ] , quad[ h ] );
   ++h;
   }
  if( f_reg_bias ) {
   triples[ h ] = std::make_tuple( &f_b_var , lin[ h ] , quad[ h ] );
   ++h;
   }
  for( auto & ak : v_alpha_var ) {
   triples[ h ] = std::make_tuple( &ak , lin[ h ] , quad[ h ] );
   ++h;
   }

  f_obj.set_function(
    new DQuadFunction( std::move( triples ) , get_dual_constant() ) , eNoMod );

  f_obj.set_sense( Objective::eMax , eNoMod );
  set_objective( &f_obj , eNoMod );

  AR |= HasObj;
  return;
  }

 if( ! ( AR & PrimalF ) ) {  // the dual formulation- - - - - - - - - - - - -
                             //- - - - - - - - - - - - - - - - - - - - - - - -
  /* max - q^T alpha - 1/2 alpha^T Q alpha, i.e., the Wolfe dual as it is
   * customarily written, with the diagonal of Q halved into the quadratic
   * coefficients of the QuadFunction and the strictly lower triangle of Q
   * into its off-diagonal terms, everything negated since the objective is
   * maximised. Writing it this way, rather than as the minimisation of the
   * opposite, is what makes the *value* of the Objective the same in all the
   * formulations, strong duality holding since the training problem is
   * convex: a Solver on the dual and one on either primal then agree on a
   * number, instead of on two numbers that happen to be opposite. */
  auto & K = get_K();
  const double rb = f_reg_bias ? 1 : 0;
  const double d = f_squared_loss ? 1 / ( 2 * f_C ) : 0;

  /* The Hessian of the dual is the Gram matrix reweighted by the signs and
   * *divided by the weight of the regularisation term*, which is 1 unless
   * this is a chunk of the consensus structure: dualising rw/2 || w ||^2
   * leaves w = ( sum_k alpha_k s_k x_k ) / rw. The diagonal term of the
   * squared loss comes from the slacks instead, and is not divided. */
  const double rw = f_reg_weight;

  // the linear term of the primal shifts the linear coefficients of the dual
  // and adds a constant to it [see set_linear_term()]
  doubleVec shift;
  get_dual_shifts( shift );

  v_coeff_triple triples( N );
  { auto ak = v_alpha_var.begin();
    for( Index k = 0 ; k < N ; ++k , ++ak ) {
     const double sk = v_ds[ k ];
     const double Kkk = K[ std::size_t( v_di[ k ] ) * f_n + v_di[ k ] ];
     triples[ k ] = std::make_tuple( &(*ak) , - v_dq[ k ] + shift[ k ] ,
                                     - ( sk * sk * ( Kkk + rb ) / rw + d )
                                     / 2 );
     }
    }

  v_off_diag_term off_diag;
  off_diag.reserve( ( std::size_t( N ) * ( N - 1 ) ) / 2 );
  for( Index k = 1 ; k < N ; ++k ) {
   const double sk = v_ds[ k ];
   const std::size_t ik = std::size_t( v_di[ k ] ) * f_n;
   for( Index l = 0 ; l < k ; ++l ) {
    const double Qkl = sk * v_ds[ l ] * ( K[ ik + v_di[ l ] ] + rb ) / rw;
    if( Qkl )
     off_diag.emplace_back( k , l , - Qkl );
    }
   }

  f_obj.set_function( new QuadFunction( std::move( triples ) ,
                                        std::move( off_diag ) ,
                                        get_dual_constant() ) , eNoMod );

  f_obj.set_sense( Objective::eMax , eNoMod );
  set_objective( & f_obj , eNoMod );

  AR |= HasObj;
  return;
  }
 else {                      // the primal formulation - - - - - - - - - - - -
                             //- - - - - - - - - - - - - - - - - - - - - - - -
  // min rw/2 || w ||^2 [ + rw/2 b^2 ] + C sum_k xi_k^p, with rw the weight of
  // the regularisation term, which is 1 unless this is the sub-Block of a
  // decomposition, in which case the term is split among the sub-Block
  const double rw = f_reg_weight / 2;

  v_coeff_triple triples( f_m + 1 + N );

  // the linear term, which is zero save for a chunk whose linking
  // constraints have been relaxed [see set_linear_term()]
  for( Index j = 0 ; j < f_m ; ++j )
   triples[ j ] = std::make_tuple( & v_w[ j ] ,
                                   v_lambda.empty() ? double( 0 )
                                                    : v_lambda[ j ] , rw );

  triples[ f_m ] = std::make_tuple( & f_b_var , f_mu ,
                                    f_reg_bias ? rw : double( 0 ) );

  { Index k = 0;
    for( auto & xk : v_xi )
     triples[ f_m + 1 + k++ ] =
      std::make_tuple( &xk , f_squared_loss ? double( 0 ) : f_C ,
                       f_squared_loss ? f_C : double( 0 ) );
    }

  f_obj.set_function( new DQuadFunction( std::move( triples ) , 0 ) ,
                      eNoMod );
  }

 f_obj.set_sense( Objective::eMin , eNoMod );
 set_objective( & f_obj , eNoMod );

 AR |= HasObj;

 }  // end( SVMBlock::generate_objective )

/*--------------------------------------------------------------------------*/
/*------------------------- THE TRAINED MODEL ------------------------------*/
/*--------------------------------------------------------------------------*/

void SVMBlock::set_dual_solution( doubleVec && alpha , double b )
{
 if( alpha.size() != get_NDual() )
  throw( std::invalid_argument( "SVMBlock::set_dual_solution: alpha has "
                                "wrong size" ) );

 f_training_Results->v_alpha = std::move( alpha );
 f_training_Results->v_w.clear();
 f_training_Results->f_b = b;
 v_dcoef.clear();

 }  // end( SVMBlock::set_dual_solution )

/*--------------------------------------------------------------------------*/

void SVMBlock::set_primal_solution( doubleVec && w , double b )
{
 if( w.size() != f_m )
  throw( std::invalid_argument( "SVMBlock::set_primal_solution: w has wrong "
                                "size" ) );

 f_training_Results->v_w = std::move( w );
 f_training_Results->v_alpha.assign( get_NDual() , 0 );
 f_training_Results->f_b = b;
 v_dcoef.clear();

 }  // end( SVMBlock::set_primal_solution )

/*--------------------------------------------------------------------------*/

void SVMBlock::get_solution_from_abstract( void )
{
 static const std::string _prfx = "SVMBlock::get_solution_from_abstract: ";

 if( ! ( AR & HasVar ) )
  throw( std::logic_error( _prfx + "no abstract representation" ) );

 v_dcoef.clear();

 if( AR & Consensus ) {
  /* Every chunk holds a copy of the model, and the consensus constraints
   * make them the same one at any solution satisfying them: the model of the
   * SVMBlock is therefore read out of the first chunk. The multipliers are
   * *not* those of the SVMBlock, its dual index space not being the union of
   * those of the chunks, so the model is the primal one. */

  auto sub = static_cast< SVMBlock * >( v_Block.front() );
  sub->get_solution_from_abstract();

  f_training_Results->v_w = sub->f_training_Results->v_w;
  f_training_Results->f_b = sub->f_training_Results->f_b;
  f_training_Results->v_alpha.assign( get_NDual() , 0 );

  return;
  }

 if( ! ( AR & PrimalF ) ) {  // the dual formulation- - - - - - - - - - - - -
                             //- - - - - - - - - - - - - - - - - - - - - - - -
  f_training_Results->v_alpha.resize( v_alpha_var.size() );
  { Index k = 0;
    for( auto & ak : v_alpha_var )
     f_training_Results->v_alpha[ k++ ] = ak.get_value();
    }

  f_training_Results->v_w.clear();
  compute_bias();
  }
 else {                      // the primal formulation - - - - - - - - - - - -
                             //- - - - - - - - - - - - - - - - - - - - - - - -
  f_training_Results->v_w.resize( f_m );
  for( Index j = 0 ; j < f_m ; ++j )
   f_training_Results->v_w[ j ] = v_w[ j ].get_value();

  f_training_Results->v_alpha.assign( get_NDual() , 0 );
  f_training_Results->f_b = f_b_var.get_value();
  }

 }  // end( SVMBlock::get_solution_from_abstract )

/*--------------------------------------------------------------------------*/

void SVMBlock::set_solution_in_abstract( void )
{
 if( ! ( AR & HasVar ) )  // there is nothing to write into
  return;

 if( AR & Consensus ) {
  /* The model goes into every chunk, which is what the consensus constraints
   * ask of them. It is written as the weights, which is the only form the
   * primal of a chunk has: get_w() computes them out of the multipliers when
   * the model rather comes from a dual, as it does when the SVMBlock has
   * been solved by SMOSolver, which ignores the structure. */
  auto w = get_w();

  for( auto blk : v_Block ) {
   auto sub = static_cast< SVMBlock * >( blk );
   sub->set_primal_solution( doubleVec( w ) , f_training_Results->f_b );
   sub->set_solution_in_abstract();
   }

  return;
  }

 if( ! ( AR & PrimalF ) ) {  // the dual formulation- - - - - - - - - - - - -
                                           //- - - - - - - - - - - - - - - - -
  auto & alpha = f_training_Results->v_alpha;
  Index k = 0;
  for( auto & ak : v_alpha_var )
   ak.set_value( k < alpha.size() ? alpha[ k++ ] : 0 );

  if( AR & WDualF ) {  // z = Z^T alpha and t = s^T alpha, as their rows say
   doubleVec z( f_m , 0 );
   double t = 0;
   for( Index h = 0 ; h < alpha.size() && h < get_NDual() ; ++h ) {
    const double sa = v_ds[ h ] * alpha[ h ];
    if( ! sa )
     continue;
    t += sa;
    const double * xi = get_x( v_di[ h ] );
    for( Index j = 0 ; j < f_m ; ++j )
     if( is_active_feature( j ) )
      z[ j ] += sa * xi[ j ];
    }

   for( Index j = 0 ; j < f_m ; ++j )
    v_w[ j ].set_value( z[ j ] );
   if( f_reg_bias )
    f_b_var.set_value( t );
   }

  return;
  }

 // both primal formulations need the weights, which only exist for the
 // linear kernel, which is also the only one they exist for
 auto w = get_w();

 // the primal formulation - - - - - - - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 for( Index j = 0 ; j < f_m ; ++j )
  v_w[ j ].set_value( w[ j ] );

 f_b_var.set_value( f_training_Results->f_b );

 /* The slacks are the smallest values that make the model feasible, which is
  * what they are worth at any optimal solution of the primal. They are the
  * ones of the SVMBlock, or those of each chunk if the structure is the
  * Benders one, in which case the master has none of its own. */

 auto slack = [ & ]( Index k ) {
  const double * xi = get_x( v_di[ k ] );

  double f = f_training_Results->f_b;
  for( Index j = 0 ; j < f_m ; ++j )
   f += w[ j ] * xi[ j ];

  return( std::max( double( 0 ) , - v_dq[ k ] - v_ds[ k ] * f ) );
  };

 if( AR & Benders ) {
  for( Index p = 0 ; p < f_P ; ++p ) {
   auto sub = static_cast< AbstractBlock * >( v_Block[ p ] );
   auto xi = sub->get_dynamic_variable< ColVariable >( "xi" );
   const auto dk = chunk_dual( p );

   Index t = 0;
   for( auto & xk : *xi )
    xk.set_value( slack( dk[ t++ ] ) );
   }

  return;
  }

 { Index k = 0;
   for( auto & xk : v_xi )
    xk.set_value( slack( k++ ) );
   }

 }  // end( SVMBlock::set_solution_in_abstract )

/*--------------------------------------------------------------------------*/

SVMBlock::c_doubleVec & SVMBlock::get_dual_coefficients( void ) const
{
 if( v_dcoef.size() == f_n )
  return( v_dcoef );

 /* The stationarity of the primal gives w = ( sum_k alpha_k s_k x_k ) / rw
  * with rw the weight of the regularisation term, whence the coefficients of
  * the kernel expansion carry that division as well. */

 v_dcoef.assign( f_n , 0 );
 for( Index k = 0 ; k < f_training_Results->v_alpha.size() ; ++k )
  v_dcoef[ v_di[ k ] ] += v_ds[ k ] * f_training_Results->v_alpha[ k ]
                          / f_reg_weight;

 return( v_dcoef );

 }  // end( SVMBlock::get_dual_coefficients )

/*--------------------------------------------------------------------------*/

SVMBlock::doubleVec SVMBlock::get_w( void ) const
{
 if( f_kernel != kLinear )
  throw( std::logic_error( "SVMBlock::get_w: the weight vector only exists "
                           "for the linear kernel" ) );

 if( ! f_training_Results->v_w.empty() )
  return( f_training_Results->v_w );

 auto & c = get_dual_coefficients();

 doubleVec w( f_m , 0 );
 for( Index i = 0 ; i < f_n ; ++i ) {
  if( ! c[ i ] )
   continue;
  const double * xi = get_x( i );
  if( v_afeat.empty() )
   for( Index j = 0 ; j < f_m ; ++j )
    w[ j ] += c[ i ] * xi[ j ];
  else
   for( auto j : v_afeat )
    w[ j ] += c[ i ] * xi[ j ];
  }

 // the linear term of the primal shifts the weights [see set_linear_term()]
 for( Index j = 0 ; j < v_lambda.size() ; ++j )
  w[ j ] -= v_lambda[ j ] / f_reg_weight;

 return( w );

 }  // end( SVMBlock::get_w )

/*--------------------------------------------------------------------------*/

double SVMBlock::decision_function( const double * x ) const
{
 double d = f_training_Results->f_b;

 if( ! f_training_Results->v_w.empty() ) {  // the model came out of the primal
  for( Index j = 0 ; j < f_m ; ++j )
   d += f_training_Results->v_w[ j ] * x[ j ];
  return( d );
  }

 auto & c = get_dual_coefficients();

 for( Index i = 0 ; i < f_n ; ++i )
  if( c[ i ] )
   d += c[ i ] * kernel( get_x( i ) , x );

 // the linear term of the primal shifts the weights [see set_linear_term()]
 if( ! v_lambda.empty() )
  d -= lambda_x( v_lambda , x ) / f_reg_weight;

 return( d );

 }  // end( SVMBlock::decision_function )

/*--------------------------------------------------------------------------*/

double SVMBlock::dual_objective( c_doubleVec & alpha ) const
{
 if( alpha.size() != get_NDual() )
  throw( std::invalid_argument( "SVMBlock::dual_objective: alpha has wrong "
                                "size" ) );

 auto & K = get_K();
 const double rb = f_reg_bias ? 1 : 0;
 const double d = f_squared_loss ? 1 / ( 2 * f_C ) : 0;
 const Index N = alpha.size();

 // sum_i c_i K( x_i , . ) is the only nondiagonal part of alpha^T Q alpha
 doubleVec c( f_n , 0 );
 for( Index k = 0 ; k < N ; ++k )
  c[ v_di[ k ] ] += v_ds[ k ] * alpha[ k ];

 double quad = 0;
 for( Index i = 0 ; i < f_n ; ++i ) {
  if( ! c[ i ] )
   continue;
  const std::size_t ii = std::size_t( i ) * f_n;
  for( Index j = 0 ; j < f_n ; ++j )
   quad += c[ i ] * c[ j ] * K[ ii + j ];
  }

 if( rb ) {  // the rank-one term ( s^T alpha )^2
  double sa = 0;
  for( Index k = 0 ; k < N ; ++k )
   sa += v_ds[ k ] * alpha[ k ];
  quad += sa * sa;
  }

 // the Gram part of the Hessian is divided by the weight of the
 // regularisation term, the diagonal of the squared loss is not
 quad /= f_reg_weight;

 doubleVec shift;
 get_dual_shifts( shift );

 double lin = 0;
 for( Index k = 0 ; k < N ; ++k ) {
  lin += ( v_dq[ k ] - shift[ k ] ) * alpha[ k ];
  if( d )
   quad += d * alpha[ k ] * alpha[ k ];
  }

 // the Wolfe dual is maximised, hence the opposite of the quadratic form,
 // plus the constant that the linear term of the primal adds to it
 return( - ( quad / 2 + lin ) + get_dual_constant() );

 }  // end( SVMBlock::dual_objective )

/*--------------------------------------------------------------------------*/

void SVMBlock::compute_bias( void )
{
 v_dcoef.clear();

 if( f_reg_bias ) {  // the bias is just one more weight
  double b = 0;
  for( Index k = 0 ; k < f_training_Results->v_alpha.size() ; ++k )
   b += v_ds[ k ] * f_training_Results->v_alpha[ k ];
  f_training_Results->f_b = ( b - f_mu ) / f_reg_weight;
  return;
  }

 auto & c = get_dual_coefficients();
 auto & K = get_K();

 const double ub = get_ub();
 const double lo = dBndEps * ( f_C > 1 ? f_C : 1 );
 const double hi = ( ub < Inf< double >() ) ? ub - lo : Inf< double >();

 // the bias that puts the sample of dual index k on its margin
 auto beta = [ & ]( Index k , double ak ) {
  const Index i = v_di[ k ];
  const std::size_t ii = std::size_t( i ) * f_n;

  double g = 0;
  for( Index j = 0 ; j < f_n ; ++j )
   if( c[ j ] )
    g += c[ j ] * K[ ii + j ];

  // the linear term of the primal shifts the weights [see set_linear_term()]
  if( ! v_lambda.empty() )
   g -= lambda_x( v_lambda , get_x( i ) ) / f_reg_weight;

  const double xik = f_squared_loss ? ak / ( 2 * f_C ) : 0;
  return( v_ds[ k ] * ( - v_dq[ k ] - xik ) - g );
  };

 // every free support vector gives the same bias at an optimal solution;
 // the average is weighted by the distance of the multiplier from its
 // nearest bound, so that a multiplier that the solver leaves just off a
 // bound (e.g., by 1e-7, as the methods of the augmented Lagrangian do), and
 // which gives a wrong bias, counts for almost nothing
 double sum = 0;
 double wsum = 0;
 const auto & alpha = f_training_Results->v_alpha;

 for( Index k = 0 ; k < alpha.size() ; ++k ) {
  const double ak = alpha[ k ];
  if( ( ak <= lo ) || ( ak >= hi ) )  // not a free support vector
   continue;

  const double w = ( ub < Inf< double >() ) ? std::min( ak , ub - ak ) : ak;
  sum += w * beta( k , ak );
  wsum += w;
  }

 if( wsum > 0 ) {
  f_training_Results->f_b = sum / wsum;
  return;
  }

 /* No free support vector: each multiplier at a bound only says on which
  * side of its beta the bias lies (on the side where the sample is beyond
  * its margin if the multiplier is 0, before it if it is at the upper
  * bound), and the bias is the middle of the interval they leave. */
 double blo = - Inf< double >();
 double bhi = Inf< double >();

 for( Index k = 0 ; k < alpha.size() ; ++k ) {
  const double ak = alpha[ k ];
  const bool atlo = ( ak <= lo );
  if( ( ! atlo ) && ( ak < hi ) )
   continue;

  const double bk = beta( k , ak );
  if( atlo == ( v_ds[ k ] > 0 ) )
   blo = std::max( blo , bk );
  else
   bhi = std::min( bhi , bk );
  }

 if( ( blo > - Inf< double >() ) && ( bhi < Inf< double >() ) )
  f_training_Results->f_b = ( blo + bhi ) / 2;
 else
  if( blo > - Inf< double >() )
   f_training_Results->f_b = blo;
  else
   if( bhi < Inf< double >() )
    f_training_Results->f_b = bhi;

 }  // end( SVMBlock::compute_bias )

/*--------------------------------------------------------------------------*/
/*--------------------------- OTHER METHODS --------------------------------*/
/*--------------------------------------------------------------------------*/

void SVMBlock::guts_of_destructor( void )
{
 delete_abstract();

 for( auto sub : v_Block )   // the chunks, if the structure is the
  delete sub;                // consensus one
 v_Block.clear();

 delete f_training_Results;
 f_training_Results = nullptr;

 drop_K();
 v_dcoef.clear();
 f_gamma_res = 0;

 }  // end( SVMBlock::guts_of_destructor )

/*--------------------------------------------------------------------------*/

void SVMBlock::delete_abstract( void )
{
 /* clear() all Constraint so that they do not bother to un-register
  * themselves from Variable that are going to be deleted anyway, then delete
  * the whole abstract representation. The cached quantities, which do not
  * depend on it, are left alone: this is also called to rebuild the abstract
  * representation, in which case recomputing the Gram matrix would be a
  * needless O( n^2 m ). */

 Constraint::clear( v_cons );
 Constraint::clear( v_xi_box );
 Constraint::clear( v_zdef );
 f_tdef.clear();
 f_eq.clear();
 Constraint::clear( v_box );
 Constraint::clear( v_link );

 f_obj.clear();

 /* With the consensus structure the abstract representation is that of the
  * chunks, plus the constraints tying them: the chunks are *not* destroyed,
  * being the structure and not the formulation. With the Benders one the
  * chunks hold nothing but the abstract representation, hence emptying them
  * means building them anew. Each chunk deletes the containers of its
  * slacks and of its Constraint, which it has been told how to dispose of
  * [see BaseGroup::set_storage_deleter()], and clear()-s its Objective,
  * which is deleted here, since an AbstractBlock does not delete the
  * Objective given to it [see Block::set_objective()]. */
 if( AR & Benders ) {
  for( auto sub : v_Block ) {
   const auto obj = sub->get_objective();
   delete sub;
   delete obj;
   }
  v_Block.clear();

  for( Index p = 0 ; p < f_P ; ++p )
   add_nested_Block( new AbstractBlock( this ) );
  }
 else
  for( auto sub : v_Block )
   static_cast< SVMBlock * >( sub )->delete_abstract();

 v_xi.clear();
 v_w.clear();
 v_zdef.clear();
 v_alpha_var.clear();

 /* The bias of the primal is the only Variable of the SVMBlock that does not
  * live in a container, hence the only one that is not destroyed here: since
  * the Constraint and the Objective it was active in have been destroyed
  * without un-registering, it would be left pointing at them, whence it is
  * replaced by a fresh copy of itself, which the copy constructor of
  * ColVariable makes active in nothing. */
 f_b_var = ColVariable( f_b_var );

 reset_static_constraints();
 reset_static_variables();
 reset_dynamic_constraints();
 reset_dynamic_variables();
 reset_objective();

 // the structure survives the abstract representation: it says which Block
 // there are, not how the problem they hold is written
 AR &= Consensus;

 }  // end( SVMBlock::delete_abstract )

/*--------------------------------------------------------------------------*/

void SVMBlock::print( std::ostream & output , char vlvl ) const
{
 output << classname() << " with " << f_n << " samples of " << f_m
        << " features, C = " << f_C << ", kernel = " << f_kernel;

 if( f_squared_loss )
  output << ", squared loss";
 if( f_reg_bias )
  output << ", regularized bias";

 output << std::endl;

 if( ! vlvl )
  return;

 output << std::setprecision( 8 );
 for( Index i = 0 ; i < f_n ; ++i ) {
  const double * xi = get_x( i );
  for( Index j = 0 ; j < f_m ; ++j )
   output << xi[ j ] << "\t";
  output << v_y[ i ] << std::endl;
  }

 }  // end( SVMBlock::print )


/*--------------------------------------------------------------------------*/
/*------------------- METHODS OF THE CLASS SVMBlockSolution ----------------*/
/*--------------------------------------------------------------------------*/

void SVMBlockSolution::deserialize( const netCDF::NcGroup & group )
{
 auto read = []( const netCDF::NcGroup & group , const std::string & dim ,
                 const std::string & var , SVMBlock::doubleVec & data ) {
  auto nc_dim = group.getDim( dim );
  auto nc_var = group.getVar( var );

  if( nc_dim.isNull() || nc_var.isNull() ) {
   data.clear();
   return;
   }

  data.resize( nc_dim.getSize() );
  nc_var.getVar( data.data() );
  };

 read( group , "NMultipliers" , "Multipliers" , v_alpha );
 read( group , "NFeatures" , "Weights" , v_w );

 f_b = 0;
 ::deserialize( group , f_b , "Bias" , true );

 }  // end( SVMBlockSolution::deserialize )

/*--------------------------------------------------------------------------*/

void SVMBlockSolution::serialize( netCDF::NcGroup & group ) const
{
 // always call the method of the base class first
 Solution::serialize( group );

 const std::vector< std::size_t > start = { 0 };

 if( ! v_alpha.empty() ) {
  auto dim = group.addDim( "NMultipliers" , v_alpha.size() );
  const std::vector< std::size_t > count = { v_alpha.size() };
  ( group.addVar( "Multipliers" , netCDF::NcDouble() , dim ) ).putVar(
                                           start , count , v_alpha.data() );
  }

 if( ! v_w.empty() ) {
  auto dim = group.addDim( "NFeatures" , v_w.size() );
  const std::vector< std::size_t > count = { v_w.size() };
  ( group.addVar( "Weights" , netCDF::NcDouble() , dim ) ).putVar(
                                               start , count , v_w.data() );
  }

 ::serialize( group , "Bias" , netCDF::NcDouble() , f_b );

 }  // end( SVMBlockSolution::serialize )

/*--------------------------------------------------------------------------*/

void SVMBlockSolution::read( const Block * block )
{
 auto svm = dynamic_cast< const SVMBlock * >( block );
 if( ! svm )
  throw( std::invalid_argument( "SVMBlockSolution::read: block is not a "
                                "SVMBlock" ) );

 /* The model may well be in the abstract representation rather than in the
  * physical one, which is the case whenever the SVMBlock has just been solved
  * by a Solver working on the former: the latter is therefore refreshed out
  * of it first, so that what is saved here is the model that has just been
  * found, whoever has found it. The const_cast is what refreshing a cached
  * view of the very same information out of a const object costs. */
 if( svm->AR & SVMBlock::HasVar )
  const_cast< SVMBlock * >( svm )->get_solution_from_abstract();

 // the model of the SVMBlock is a SVMBlockSolution itself, so this is a copy
 v_alpha = svm->f_training_Results->v_alpha;
 v_w = svm->f_training_Results->v_w;
 f_b = svm->f_training_Results->f_b;

 }  // end( SVMBlockSolution::read )

/*--------------------------------------------------------------------------*/

void SVMBlockSolution::write( Block * block )
{
 auto svm = dynamic_cast< SVMBlock * >( block );
 if( ! svm )
  throw( std::invalid_argument( "SVMBlockSolution::write: block is not a "
                                "SVMBlock" ) );

 /* The model is written the way it was obtained: out of the weights if it
  * comes from a primal, where the multipliers are unknown, out of the
  * multipliers otherwise. */
 if( ! v_w.empty() )
  svm->set_primal_solution( SVMBlock::doubleVec( v_w ) , f_b );
 else
  if( ! v_alpha.empty() )
   svm->set_dual_solution( SVMBlock::doubleVec( v_alpha ) , f_b );

 svm->set_solution_in_abstract();

 }  // end( SVMBlockSolution::write )

/*--------------------------------------------------------------------------*/

SVMBlockSolution * SVMBlockSolution::scale( double factor ) const
{
 auto sol = SVMBlockSolution::clone( true );

 for( Block::Index i = 0 ; i < v_alpha.size() ; ++i )
  sol->v_alpha[ i ] = v_alpha[ i ] * factor;

 for( Block::Index i = 0 ; i < v_w.size() ; ++i )
  sol->v_w[ i ] = v_w[ i ] * factor;

 sol->f_b = f_b * factor;

 return( sol );

 }  // end( SVMBlockSolution::scale )

/*--------------------------------------------------------------------------*/

void SVMBlockSolution::sum( const Solution * solution , double multiplier )
{
 auto sol = dynamic_cast< const SVMBlockSolution * >( solution );
 if( ! sol )
  throw( std::invalid_argument( "SVMBlockSolution::sum: solution is not a "
                                "SVMBlockSolution" ) );

 if( ! v_alpha.empty() ) {
  if( v_alpha.size() != sol->v_alpha.size() )
   throw( std::invalid_argument( "SVMBlockSolution::sum: incompatible "
                                 "number of multipliers" ) );

  for( Block::Index i = 0 ; i < v_alpha.size() ; ++i )
   v_alpha[ i ] += sol->v_alpha[ i ] * multiplier;
  }

 if( ! v_w.empty() ) {
  if( v_w.size() != sol->v_w.size() )
   throw( std::invalid_argument( "SVMBlockSolution::sum: incompatible "
                                 "number of weights" ) );

  for( Block::Index i = 0 ; i < v_w.size() ; ++i )
   v_w[ i ] += sol->v_w[ i ] * multiplier;
  }

 f_b += sol->f_b * multiplier;

 }  // end( SVMBlockSolution::sum )

/*--------------------------------------------------------------------------*/

SVMBlockSolution * SVMBlockSolution::clone( bool empty ) const
{
 auto sol = new SVMBlockSolution();

 if( empty ) {
  sol->v_alpha.resize( v_alpha.size() );
  sol->v_w.resize( v_w.size() );
  }
 else {
  sol->v_alpha = v_alpha;
  sol->v_w = v_w;
  sol->f_b = f_b;
  }

 return( sol );

 }  // end( SVMBlockSolution::clone )

/*--------------------------------------------------------------------------*/
/*------------------------- End File SVMBlock.cpp --------------------------*/
/*--------------------------------------------------------------------------*/

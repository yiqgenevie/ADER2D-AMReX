
#include <vector>  
#include <string>
#include <AMReX_Array.H>
#include <AMReX_Vector.H>
#include <AMReX_TagBox.H>
#include <AmrLevelAdv.H>
#include <AmrLevelAdv.H>
#include <Adv_F.H>
#include <AMReX_VisMF.H>


using namespace std; 

#ifdef __cplusplus
extern"C" {
#endif

/*
// BOUNDARY
*/

void BC_IMPOS(Vector<BCRec> &, int const, int const, std::vector<int> 
const &, AccessVariable&) ;
void ISOB_FIX( Box const&, Array4<Real> const &, Real const, Real const, 
int const, Real, Real, AccessVariable &) ; 

/*
// ICS
*/

void INITIA(Box const&, Array4<Real> const &, Real const, Real const 
dy, Real, Real, vector<tuple<double,double>> const &, vector<tuple<
double,double>> const &, int, AccessVariable&) ;                  
vector<double> IC_CELL_INTEGRAL( double, double, double, double, vector<
tuple<double,double>> const &, vector<tuple<double,double>> const &, 
int, double ) ;	
vector<double> SIN1D_FUNC( double, double, double ) ; 
vector<double> SMOOTHVORTEX_FUNC( double, double ) ; 
vector<double> SHOCKVORTEX_FUNC( double, double ) ;
vector<double> DOUBLEMACHREFL_FUNC( double, double, double ) ; 
vector<double> RIEMANN2D_FUNC( double, double, double ) ; 

/*
// PRIMITIVE-CONSERVATIVE-CHARACTERISTICS-POSITIVITY
*/

vector<double> C2P( vector<double> const & ) ;
vector<double> P2C( vector<double> const & ) ;
void CONS2CHAR( vector<double> const &, vector<double> const &, vector<
double> & ) ;
void CHAR2CONS( vector<double> const &, vector<double> const &, vector<
double> & ) ;
vector<double> Q2LOG( vector<double> const & ) ;
void EIGEN_LR( vector<double> const &, vector<double> const &, vector<
double> &, vector<double> &, string ) ;
vector<double> LOG2Q( vector<vector<double>> const &, int ) ;
		
/*
// AMReX UTILITY 
*/

void ComputeDT( double &, Box const &, Array4<Real> const &, int, 
AccessVariable& ) ;    
void ADER_FLUX( Box const&, Array4<Real> const&, Array4<Real> const&, 
Real const, Real const, Real const, string, int ) ;  
void UPDATE(Box const &, Array4<Real> const &, Array4<Real> const &, 
Array4<Real> const &, Array4<Real> const &, Real const, Real const, Real
const, int ) ;
void L_ERRS( Box const&, Array4<Real> const &, int, Real const, Real 
const, Real const, Real, Real, vector<tuple<double,double>> const &, 
vector<tuple<double,double>> const &, Real&, Real&, Real& ) ; 
void WRITE_ERRORS( double, double, double ) ; 
void WRITE_RUNTIME( double ) ; 


/*
// FORTRAN UTILITY 
*/
 
void WENOX_3( double*, const double*, const double*, double*, double* );
void WENOX_4( double*, const double*, const double*, double*, double* );
void WENOY_3( double*, const double*, const double*, double*, double* );
void WENOY_4( double*, const double*, const double*, double*, double* );
void CAUCHY_KOWA_FORT( double*, const double*, const int*, const int*, 
const int*, double* ) ;
void DERIVSOLVERX( double*, double* , double* , double* , double*, 
double* ) ; 
void DERIVSOLVERY( double*, double* , double* , double* , double*, 
double* ) ; 

/*
// TITAREV FOR COMPARISON  
*/

void ADER3_MAIN_TITAREV( int ) ; 



#ifdef __cplusplus
}
#endif

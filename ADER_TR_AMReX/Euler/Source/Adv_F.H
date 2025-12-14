#ifndef _Adv_F_H_
#define _Adv_F_H_

#include <AMReX_BLFort.H>
#include <AMReX_SPACE.H>
#include <AMReX_Array.H>
#include <AMReX_Vector.H>
#include <AMReX_TagBox.H>
#include <AmrLevelAdv.H>
#include "ACCESS.H"

using namespace amrex;

#ifdef __cplusplus
extern "C" 
{
#endif

void BC_IMPOS(Vector<BCRec> &, int const, int const, std::vector<int> 
const &, AccessVariable&) ;

void ISOB_FIX( Box const&, Array4<Real> const &, Real const, Real const, 
int const, Real, Real, AccessVariable &) ; 

void get_tagging_params(const int* name, const int* namlen);

void phifillrho(BL_FORT_FAB_ARG_3D(state), const int*, const int*, const 
amrex_real*, const amrex_real*, const amrex_real*, const int*);

void phifillmx(BL_FORT_FAB_ARG_3D(state), const int*, const int*, const 
amrex_real*, const amrex_real*, const amrex_real*, const int*);

void phifillmy(BL_FORT_FAB_ARG_3D(state), const int*, const int*, const 
amrex_real*, const amrex_real*, const amrex_real*, const int*);

void phifillE(BL_FORT_FAB_ARG_3D(state), const int*, const int*, const 
amrex_real*, const amrex_real*, const amrex_real*, const int*);

void state_error(int*, const int*, const int*,BL_FORT_FAB_ARG_3D(state), 
const int*, const int*, const int*, const int*, const amrex_real*, const 
amrex_real*, const amrex_real*, const int*, amrex_real *, int);

void MAXGRAD( BL_FORT_FAB_ARG_3D(state), const int*, const int*, const 
amrex_real*, const int*, amrex_real*, int);
  
void INITIA(Box const&, Array4<Real> const &, Real const, Real const 
dy, Real, Real, vector<tuple<double,double>> const &, vector<tuple<
double,double>> const &, int, AccessVariable&) ;    

void ComputeDT( double &, Box const &, Array4<Real> const &, int, 
AccessVariable& ) ;    

void ADER_FLUX( Box const&, Array4<Real> const&, Array4<Real> const&, 
Real const, Real const, Real const, string, int ) ;  

void UPDATE(Box const &, Array4<Real> const &, Array4<Real> const &, 
Array4<Real> const &, Array4<Real> const &, Real const, Real const, Real
const, int ) ;

void L_ERRS( Box const&, Array4<Real> const &, int,  Real const, Real 
const, Real const, Real, Real, vector<tuple<double,double>> const &, 
vector<tuple<double,double>> const &, Real&, Real&, Real& ) ; 

void WRITE_ERRORS( double, double, double ) ;
 
void WRITE_RUNTIME( double ) ; 

#ifdef __cplusplus
}
#endif

#endif


#include <AmrLevelAdv.H>
#include <Adv_F.H>
#include <AMReX_VisMF.H>
#include <AMReX_TagBox.H>
#include <AMReX_ParmParse.H>
#include <AMReX_BCUtil.H>
#include <AMReX_MultiFabUtil.H>

#include <string>
#include <vector>

#include "GLOBAL.H"
#include "AlphaSolver.H"
#include "GLOBAL_Utility.H"
#include "PARAMETERS.H"
#include "ACCESS.H"
#include "GAUSS_LEGENDRE.H"
#include "NUM_FLUX.H"
#include "SRC2D_HEADER.H"
#include "WENO.H"


using namespace amrex;


/* ------------------------------------------------------------------ */             
/*                                                                    */
/*                     OTHER AMReX SET UP VARS                        */
/*                                                                    */
/* ------------------------------------------------------------------ */ 

int      AmrLevelAdv::verbose         = 1 ; 
Real     AmrLevelAdv::cfl             = 0.45 ;
int      AmrLevelAdv::do_reflux       = 0 ;
Real     final_time = 1.0 ;
int      AmrLevelAdv::NUM_STATE       = 4 ;  
int      AmrLevelAdv::NUM_GROW        = 5 ; //rd609 it's reset in parameters

// Set class instances to zero

PARAMETERS_READ *PARAMETERS_READ::instance = 0 ;
GL_INTEGRATION *GL_INTEGRATION::instance = 0 ; 
NUMERICAL_FLUX *NUMERICAL_FLUX::instance = 0 ;
WENO_RECONSRUCTION *WENO_RECONSRUCTION::instance = 0 ;


/* ------------------------------------------------------------------ */             
/*                                                                    */
/*                          AMReX PROGRAM                             */
/*                                                                    */
/* ------------------------------------------------------------------ */ 


//
//Default constructor.  Builds invalid object.
//
AmrLevelAdv::AmrLevelAdv ()
{
    flux_reg = 0;
     
}

//
//The basic constructor.
//
AmrLevelAdv::AmrLevelAdv (Amr&            papa,
     	                  int             lev,
                          const Geometry& level_geom,
                          const BoxArray& bl,
                          const DistributionMapping& dm,
                          Real            time)
    :
    AmrLevel(papa,lev,level_geom,bl,dm,time) 
{
	
	flux_reg = 0 ; 
		
    if (level > 0 && do_reflux)
        flux_reg = new FluxRegister(grids,dmap,crse_ratio,level,
                                    NUM_STATE);    
    
}

//
//The destructor.
//
AmrLevelAdv::~AmrLevelAdv () 
{
    delete flux_reg;
}

//
//Restart from a checkpoint file.
//
void
AmrLevelAdv::restart (Amr&          papa,
	                  std::istream& is,
                      bool          bReadSpecial)
{
    AmrLevel::restart(papa,is,bReadSpecial);    
    BL_ASSERT(flux_reg == 0);
     
    if (level > 0 && do_reflux)
        flux_reg = new FluxRegister(grids,dmap,crse_ratio,level,
                                    NUM_STATE);
}

void 
AmrLevelAdv::checkPoint (const std::string& dir,
		                 std::ostream&      os,
                         VisMF::How         how,
                         bool               dump_old) 
{
  AmrLevel::checkPoint(dir, os, how, dump_old);
}

//
//Write a plotfile to specified directory.
//
void
AmrLevelAdv::writePlotFile (const std::string& dir,
	 	            std::ostream&      os,
                            VisMF::How         how)
{
    AmrLevel::writePlotFile (dir,os,how);
}

//
//Define data descriptors.
//

void
AmrLevelAdv::variableSetUp ()
{   		
    BL_ASSERT(desc_lst.size() == 0);

    // Get options, set phys_bc
    
    read_params(); 
       
    PARAMETERS_READ *Params = Params->getInstance() ;
    Vector<std::string> VarNames = Params->getVARNAMES() ;  
   
    AccessVariable VV(VarNames) ;

    desc_lst.addDescriptor(Phi_Type,IndexType::TheCellType(),
                           StateDescriptor::Point,0,NUM_STATE,
			               &cell_cons_interp);                                           
        
    // BOUNDARY CONDITIONS 
    
    Vector<BCRec> bc_vect(NUM_STATE) ;
    BC_IMPOS(bc_vect, BL_SPACEDIM, NUM_STATE, Params->getBCPAR(), VV ) ; 
  
	// AMReX STATE VECTOR 
	
    /* DENSITY */ 
    
    desc_lst.setComponent(Phi_Type, 0, VarNames[0], bc_vect[0],
    StateDescriptor::BndryFunc(phifillrho));
    
    /* MOMENTUM-X */ 
    
    desc_lst.setComponent(Phi_Type, 1, VarNames[1], bc_vect[1],
    StateDescriptor::BndryFunc(phifillmx));
    
    /* MOMENTUM-Y */ 
    
    desc_lst.setComponent(Phi_Type, 2, VarNames[2], bc_vect[2],
    StateDescriptor::BndryFunc(phifillmy));
    
    /* TOTAL ENERGY */ 
    
    desc_lst.setComponent(Phi_Type, 3, VarNames[3], bc_vect[3],
    StateDescriptor::BndryFunc(phifillE));
    
    // RESIZE GLOBAL VECTORS FOR TR RECONSTRUCTION 
    
    ResizeGlobalTRVector() ;    
}

//
//Cleanup data descriptors at end of run.
//

void
AmrLevelAdv::variableCleanUp(){
    desc_lst.clear();
}

//
//Initialize grid data at problem start-up.
//

void
AmrLevelAdv::initData ()
{
	// INITIALISE PARAMETERS
	
	PARAMETERS_READ *Params = Params->getInstance() ;
	
	//
    // Loop over grids, call FORTRAN function to init with data.
    //
    
    const Real* dx  = geom.CellSize();
    const Real* prob_lo = geom.ProbLo();
    MultiFab& S_new = get_new_data(Phi_Type);
    Real cur_time   = state[Phi_Type].curTime();
    Real prev_time   = state[Phi_Type].prevTime();
    
	AccessVariable VV(Params->getVARNAMES()) ;
	
	// GAUSS LEGENDRE POINTS
	
	GL_INTEGRATION *GL = GL->getInstance() ; 
	
	GL->setGLSPACE_HIGH_RES( dx[ 0 ], dx[ 1 ] ) ;                      
    vector<tuple<double, double>> GLX = GL->getGLXY_HIGH_RES("X") ;  
    vector<tuple<double, double>> GLY = GL->getGLXY_HIGH_RES("Y") ; 

    if (verbose) {
        amrex::Print() << "Initializing the data at level " << level << 
        std::endl;
    }    
       
    for (MFIter mfi(S_new); mfi.isValid(); ++mfi){
		
		double dxx = dx[ 0 ] ;
	    double dxy = dx[ 1 ] ;
	    double probx = prob_lo [ 0 ] ;
	    double proby = prob_lo [ 1 ] ;
	    
        const Box& box = mfi.validbox();
        const int* lo  = box.loVect();
        const int* hi  = box.hiVect();
        FArrayBox& stateout = S_new[mfi];
        Array4<Real> const& S_n_arr = stateout.array();        
        INITIA(box, S_n_arr, dxx, dxy, probx, proby, GLX, GLY, 
        Params->getNSPACE_HR(), VV);
                   
    }  
    
    // BOUNDARY CONDITIONS 
    
    NUM_STATE = Params->getNUMSTATE() ;    
    Vector<BCRec> bc_vect(NUM_STATE) ;
    BC_IMPOS(bc_vect, BL_SPACEDIM, NUM_STATE, Params->getBCPAR(), VV ) ; 
 
    S_new.FillBoundary(geom.periodicity()) ;
    FillDomainBoundary(S_new, geom, bc_vect) ;
    
    // INITIALISE WENO CONSTANTS 

    WENO_RECONSRUCTION *WC = WC->getInstance() ;
    vector<tuple<double, double>> GL_norm = GL->getGL_space_norm() ; 
    WC->setConstants(GL_norm) ;  	

    if (verbose) {
	amrex::Print() << "Done initializing the level " << level 
                       << " data " << std::endl;
    }
}

//
//Initialize data on this level from another AmrLevelAdv (during regrid).
//

void
AmrLevelAdv::init (AmrLevel &old)
{
    AmrLevelAdv* oldlev = (AmrLevelAdv*) &old;
    //
    // Create new grid data by fillpatching from old.
    //
    Real dt_new    = parent->dtLevel(level);
    Real cur_time  = oldlev->state[Phi_Type].curTime();
    Real prev_time = oldlev->state[Phi_Type].prevTime();
    Real dt_old    = cur_time - prev_time;
    setTimeLevel(cur_time,dt_old,dt_new);

    MultiFab& S_new = get_new_data(Phi_Type);  

    FillPatch(old, S_new, 0, cur_time, Phi_Type, 0, NUM_STATE);
}

//
//Initialize data on this level after regridding if old level did not 
//previously exist
//

void
AmrLevelAdv::init ()
{
    Real dt        = parent->dtLevel(level);
    Real cur_time  = getLevel(level-1).state[Phi_Type].curTime();
    Real prev_time = getLevel(level-1).state[Phi_Type].prevTime();

    Real dt_old = (cur_time - prev_time)/(Real)parent->MaxRefRatio(
                   level-1);

    setTimeLevel(cur_time,dt_old,dt);
    MultiFab& S_new = get_new_data(Phi_Type) ; 
    
    FillCoarsePatch(S_new, 0, cur_time, Phi_Type, 0, NUM_STATE);
}

//
//Advance grids at this level in time.
//
Real
AmrLevelAdv::advance (Real time,
                      Real dt,
                      int  iteration,
                      int  ncycle)
{
	for (int k = 0; k < NUM_STATE_TYPE; k++)
	{
        state[k].allocOldData();
        state[k].swapTimeLevels(dt);
    }
	                       
    amrex::Print() << "time = " << time << std::endl ;
    
    MultiFab & S_new = get_new_data(Phi_Type);
    MultiFab S_old(grids,dmap,NUM_STATE,NUM_GROW) ;
  
    const Real prev_time = state[Phi_Type].prevTime();
    const Real cur_time = state[Phi_Type].curTime();
    const Real ctr_time = 0.5*(prev_time + cur_time);
   
    const Real* dx = geom.CellSize();
    const Real* prob_lo = geom.ProbLo();
    double dxx = dx[ 0 ] ;
    double dyy = dx[ 1 ] ;
    
    FillPatch(*this, S_old, NUM_GROW, time, Phi_Type, 0, NUM_STATE);             
    
    const Box& prob_domain = geom.Domain();  
        
    //
    // Get pointers to Flux registers, or set pointer to 0 if not there.
    //
    
    FluxRegister *fine    = 0;
    FluxRegister *current = 0;
    
    int finest_level = parent->finestLevel();

    if (do_reflux && level < finest_level) {
		fine = &getFluxReg(level+1);
		fine->setVal(0.0);
    }

    if (do_reflux && level > 0) {
		current = &getFluxReg(level);
    }

    MultiFab fluxes[BL_SPACEDIM]; 

    if (do_reflux)
    {
		for (int j = 0; j < BL_SPACEDIM; j++)
		{
			BoxArray ba = S_new.boxArray();
			ba.surroundingNodes(j);
			fluxes[j].define(ba, dmap, NUM_STATE, 0);	    
			
		}
    }
    
    MultiFab flux [BL_SPACEDIM];    
    
    for (int dir = 0; dir < AMREX_SPACEDIM; dir++)
    {
        BoxArray edge_ba = S_new.boxArray();
        edge_ba.surroundingNodes(dir); 
        flux   [dir].define(edge_ba, dmap, NUM_STATE, 0); 
    }  
        		
    // UNSPLIT METHOD 
		    
	#ifdef _OPENMP
	#pragma omp parallel
	#endif
	{	

	for (MFIter mfi(S_new, true); mfi.isValid(); ++mfi)
	{
		const Box& bx = mfi.tilebox();
		
		FArrayBox& statein  =   S_old[mfi];
		FArrayBox& stateout =   S_new[mfi];
		FArrayBox& flux_fab_x =  flux[0][mfi];	
		FArrayBox& flux_fab_y =  flux[1][mfi];	
		
		Array4<Real> const& S_old_arr = statein.array();
		Array4<Real> const& S_new_arr = stateout.array();
		Array4<Real> const& flux_arr_x = flux_fab_x.array();
		Array4<Real> const& flux_arr_y = flux_fab_y.array();
		
		ADER_FLUX( bx, S_old_arr, flux_arr_x, dxx, dyy, dt, "X", 
		           m_Iteration ) ; 
		ADER_FLUX( bx, S_old_arr, flux_arr_y, dxx, dyy, dt, "Y", 
		           m_Iteration ) ; 

		UPDATE( bx, S_old_arr, S_new_arr, flux_arr_x, flux_arr_y, dxx, 
		        dyy, dt, NUM_STATE ) ;            
	   
		if (do_reflux)
		{	
			fluxes[0][mfi].copy(flux_fab_x, mfi.nodaltilebox(0));
			fluxes[1][mfi].copy(flux_fab_y, mfi.nodaltilebox(1));	
		}					
	}

	}		    
	
	// REFLUX	
	    
    if(do_reflux)
    {
		if(current)
		{
			for (int i = 0; i < BL_SPACEDIM ; i++)
			current->FineAdd(fluxes[i],i,0,0,NUM_STATE,1.);
		}
		if(fine) 
		{
			for (int i = 0; i < BL_SPACEDIM ; i++)
			fine->CrseInit(fluxes[i],i,0,0,NUM_STATE,-1.);
		}
    }
    
    PARAMETERS_READ *Params = Params->getInstance() ;
    
    // UPDATE TR VECTOR 
    
    if( level == 0 ) 
    	UpdateGlobalTRVector(ParallelDescriptor::MyProc()) ;	 
    
    // COMPUTE L-ERRORS AT THE OUTPUT TIME
    
    const Real eps = 0.0001*dt;
     
    if( (time + dt) > (Params->getTout() - eps) && level == 0 && 
        (Params->getICTYPE() == 0 || Params->getICTYPE() == 1) )
    {		
		// Gauss Legendre Points
	
		GL_INTEGRATION *GL = GL->getInstance() ; 		
		GL->setGLSPACE_HIGH_RES( dxx, dyy ) ;                      
		vector<tuple<double, double>> GLX = GL->getGLXY_HIGH_RES("X") ;  
		vector<tuple<double, double>> GLY = GL->getGLXY_HIGH_RES("Y") ;
		
		Real L1_ERR   = 0 ;
		Real L2_ERR   = 0 ;
		Real Linf_ERR = 0 ;
		
		#ifdef _OPENMP
		#pragma omp parallel reduction( +  : L1_ERR, L2_ERR ) 
		                     reduction( max: Linf_ERR )
		#endif
		{	

		for (MFIter mfi(S_new, true); mfi.isValid(); ++mfi)
		{
			double probx = prob_lo[ 0 ] ;
			double proby = prob_lo[ 1 ] ;	    
			const Box& box = mfi.validbox() ;
			const int* lo  = box.loVect() ;
			const int* hi  = box.hiVect() ;
			FArrayBox& statein = S_new[mfi] ;
			Array4<Real> const& S_n_arr = statein.array() ;
			
			Real L1_Iter   = 0 ; 
		    Real L2_Iter   = 0 ;
		    Real Linf_Iter = 0 ;        
			
			L_ERRS( box, S_n_arr, 0, dxx, dyy, time + dt, probx, proby, 
			GLX, GLY, L1_Iter, L2_Iter, Linf_Iter ) ;
			
			L1_ERR  += L1_Iter ; 
			L2_ERR  += L2_Iter ;
			Linf_ERR = std::fmax(Linf_ERR, Linf_Iter) ;			 
		}
		
		}
		
		amrex::ParallelDescriptor::ReduceRealSum(L1_ERR) ;
		amrex::ParallelDescriptor::ReduceRealSum(L2_ERR) ;
		amrex::ParallelDescriptor::ReduceRealMax(Linf_ERR) ; 		
		
		L2_ERR = sqrt( L2_ERR ) ;		 
		
	    amrex::Print() << "TIME: " << time+dt << endl ;
	    amrex::Print() <<" THE LINF_ERR IS: " << Linf_ERR << endl ;
		amrex::Print() <<" THE L1_ERR IS:   " << L1_ERR   << endl ;  
		amrex::Print() <<" THE L2_ERR IS:   " << L2_ERR   << endl ; 
		
		// Only the I/O process executes this
		
		if( ParallelDescriptor::IOProcessor() )
		{
			WRITE_ERRORS(L1_ERR,L2_ERR,Linf_ERR) ; 
		}  	      
	}
	
	// Increase Iteration & Update the dtVect 
	
	if( level == 0 )
	{
		m_Iteration += 1 ; 	
		
		if( ParallelDescriptor::IOProcessor() )
		{
			GLOBAL::dt_Vect.pop_back() ;
			GLOBAL::dt_Vect.insert(GLOBAL::dt_Vect.begin(),dt) ; 
		}
		
		ParallelDescriptor::Bcast(GLOBAL::dt_Vect.data(), GLOBAL::
		dt_Vect.size(), ParallelDescriptor::IOProcessorNumber()) ;			 
	}	
	
	ParallelDescriptor::Barrier();		
      
    return dt;   
     
}

//
//Estimate time step.
//
Real
AmrLevelAdv::estTimeStep (Real)
{
	// This is just a dummy value to start with 
    Real dt_est  = 1.0E+20;
   
    PARAMETERS_READ *Params = Params->getInstance() ;   
    AccessVariable VV(Params->getVARNAMES()) ;

    const Real* dx = geom.CellSize();
    const Real* prob_lo = geom.ProbLo();
    const Real cur_time = state[Phi_Type].curTime();
    MultiFab & S_new = get_new_data(Phi_Type);
    
#ifdef _OPENMP
#pragma omp parallel reduction(min:dt_est)
#endif
    {
		
	for (MFIter mfi(S_new, true); mfi.isValid(); ++mfi)
	{
		
		const Box& bx = mfi.tilebox();	    
	    FArrayBox & stateout = S_new[mfi];
	    Array4<Real> const& S_new_arr = stateout.array();
	    
	    //configured for x and y directions only
	    
	    for (int i = 0; i < 2; ++i)
	    { 			
			Real Umax = 0.0 ;			
			ComputeDT( Umax, bx, S_new_arr, i, VV) ; 
										  
			if (Umax > 1.e-100)
			{
				dt_est = std::min(dt_est, dx[i]/Umax);
			}			
	    }	    	    
	}
	
    }    	

    ParallelDescriptor::ReduceRealMin(dt_est);

    int rp_solv = Params->getRPSOLV();   // 0=EX,1=ADAP_NONIT,2=HLLC,3=HLL,4=FORCE_ALPHA

    if (rp_solv == 4)
    {
        // === FORCE–α: 用 AlphaSolver 计算 c_max，再乘上去 ===
        double a1 = Params->getAlpha1();
        double a2 = Params->getAlpha2();

        AlphaSolver alphaSolver(a1, a2);

        AlphaStrategy strategy =
            static_cast<AlphaStrategy>(Params->getAlphaStrategy());

        // cmax 通常写成: cmax = CFLcoe * CFL_limit(alpha1,alpha2,strategy)
        double cmax = alphaSolver.ComputeCmax(cfl, strategy);

        // 此时 dt_est = min(dx/Umax)，我们要 dt = cmax * min(dx/Umax)
        dt_est *= cmax;
    }
    else
    {
        // 其它通量保持原来的 dt = CFL * min(dx/Umax)
        dt_est *= cfl;
    }
    
    // dt_est *= cfl;
    
    //
    // Reduce CFL of a factor of 10 for first 10 iterations for problems
    // with an initial discontinuity in the ICs
    //
        
    if( m_Iteration <= 10 && (Params->getICTYPE() == 2 || 
        Params->getICTYPE() == 3 || Params->getICTYPE() == 4) &&
        Params->getUSE_ConstDT() == false )
    {
        std::cout << "AmrLevel::estimate dt. Reduced dt " << std::endl;
		dt_est *= 0.1 ; 
	}
	
	if( Params->getUSE_ConstDT() == true )
	{
		double dt_max = dt_est/cfl*Params->getMaxCFL() ;
		
		if( m_Iteration == 0 )
		{
			GLOBAL::dtConstant = dt_est ; 
			amrex::Print() << "I will use a constant dt "<< endl ; 
		}
		else
		{
			dt_est = GLOBAL::dtConstant ;
			
			//Check that the const dt is not exceeding max time step 
			
			if( dt_est > dt_max )
			{
				std::cerr << "Const dt exceeds max dt, reduce the cfl"
				          << std::endl ;  					   
				std::_Exit(EXIT_FAILURE);	
			}	 
		}		
	}	
    
    if (verbose)
    {
	amrex::Print() << "AmrLevelAdv::estTimeStep at level " << level 
                   << ":  dt_est = " << dt_est << std::endl;
    } 
 
    
    return dt_est;
    
}

//
//Compute initial time step.
//

Real
AmrLevelAdv::initialTimeStep ()
{
    return estTimeStep(0.0);
}

//
//Compute initial `dt'.
//
void
AmrLevelAdv::computeInitialDt (int finest_level, int sub_cycle,
                               Vector<int>&           n_cycle,
                               const Vector<IntVect>& ref_ratio,
                               Vector<Real>&          dt_level,
                               Real                  stop_time)
{
    //
    // Grids have been constructed, compute dt for all levels.
    //

    
    if (level > 0)
        return;
        
    Real dt_0 = 1.0e+100;
    int n_factor = 1;
    for (int i = 0; i <= finest_level; i++)
    {
        dt_level[i] = getLevel(i).initialTimeStep();
        n_factor   *= n_cycle[i];
        dt_0 = std::min(dt_0,n_factor*dt_level[i]);
    }
    
    //
    // Limit dt's by the value of stop_time.
    //
    const Real eps = 0.001*dt_0;
    Real cur_time  = state[Phi_Type].curTime();
    if (stop_time >= 0.0) {
        if ((cur_time + dt_0) > (stop_time - eps))
            dt_0 = stop_time - cur_time;
    }

    n_factor = 1;
    for (int i = 0; i <= finest_level; i++)
    {
        n_factor *= n_cycle[i];
        dt_level[i] = dt_0/n_factor;
    }
    
    
}

//
//Compute new `dt'.
//
void
AmrLevelAdv::computeNewDt (int                    finest_level,
		                   int                    sub_cycle,
                           Vector<int>&           n_cycle,
                           const Vector<IntVect>& ref_ratio,
                           Vector<Real>&          dt_min,
                           Vector<Real>&          dt_level,
                           Real                   stop_time,
                           int                    post_regrid_flag)
{
    //
    // We are at the end of a coarse grid timecycle.
    // Compute the timesteps for the next iteration.
    //
    
    if (level > 0)
        return;
        
    for (int i = 0; i <= finest_level; i++)
    {
        AmrLevelAdv& adv_level = getLevel(i);
        dt_min[i] = adv_level.estTimeStep(dt_level[i]);
    }

    if (post_regrid_flag == 1) 
    {
	//
	// Limit dt's by pre-regrid dt
	//
	for (int i = 0; i <= finest_level; i++)
	{
	    dt_min[i] = std::min(dt_min[i],dt_level[i]);
	}
    }
    else 
    {
	//
	// Limit dt's by change_max * old dt
	//
	static Real change_max = 1.1;
	for (int i = 0; i <= finest_level; i++)
	{
	    dt_min[i] = std::min(dt_min[i],change_max*dt_level[i]);
	}
    }
    
    //
    // Find the minimum over all levels
    //
    Real dt_0 = 1.0e+100;
    int n_factor = 1;
    for (int i = 0; i <= finest_level; i++)
    {
        n_factor *= n_cycle[i];
        dt_0 = std::min(dt_0,n_factor*dt_min[i]);
    }

    //
    // Limit dt's by the value of stop_time.
    //
    const Real eps = 0.001*dt_0;
    Real cur_time  = state[Phi_Type].curTime();
    if (stop_time >= 0.0) {
        if ((cur_time + dt_0) > (stop_time - eps))
            dt_0 = stop_time - cur_time;
    }

    n_factor = 1;
    for (int i = 0; i <= finest_level; i++)
    {
        n_factor *= n_cycle[i];
        dt_level[i] = dt_0/n_factor;
    }
    
}

//
//Do work after timestep().
//
void
AmrLevelAdv::post_timestep (int iteration)
{
    //
    // Integration cycle on fine level grids is complete
    // do post_timestep stuff here.
    //
        
    int finest_level = parent->finestLevel();

    if (do_reflux && level < finest_level)
        reflux();

    if (level < finest_level)
        avgDown();
}

//
//Do work after regrid().
//
void
AmrLevelAdv::post_regrid (int lbase, int new_finest){
}

//
//Do work after a restart().
//
void
AmrLevelAdv::post_restart(){	
}

//
//Do work after init().
//
void
AmrLevelAdv::post_init (Real stop_time)
{
    if (level > 0)
        return;
    //
    // Average data down from finer levels
    // so that conserved data is consistent between levels.
    //
    int finest_level = parent->finestLevel();
    for (int k = finest_level-1; k>= 0; k--)
        getLevel(k).avgDown();
      
}

//
//Error estimation for regridding.
//
void
AmrLevelAdv::errorEst (TagBoxArray& tags,
	               int          clearval,
                       int          tagval,
                       Real         time,
                       int          n_error_buf,
                       int          ngrow)
{
	    
    const Real* dx        = geom.CellSize();
    const Real* prob_lo   = geom.ProbLo();
   	
    MultiFab& S_new = get_new_data(Phi_Type);
    
    const Real cur_time = state[Phi_Type].curTime();
    
    MultiFab Sborder(grids, dmap, S_new.nComp(), S_new.nGrow()+1);
    FillPatch(*this, Sborder, S_new.nGrow()+1, cur_time, Phi_Type, 0, 
    NUM_STATE); 
        
    Real grad_max = 0;        
    
#ifdef _OPENMP
#pragma omp parallel reduction(max:grad_max)
#endif
    {  
		
	Real MAXG = 0;
	Vector<int>  itags;
	
        
    // HERE WE COMPUTE THE MAX GRADIENT FOR RHO 
	
	for (MFIter mfi(S_new,true); mfi.isValid(); ++mfi)
	{
	    const Box&  tilebx  = mfi.tilebox();

        TagBox&     tagfab  = tags[mfi];
	   
	    tagfab.get_itags(itags, tilebx);
	    
        // data pointer and index space
        
	    int*        tptr    = itags.dataPtr();
	    const int*  tlo     = tilebx.loVect();
	    const int*  thi     = tilebx.hiVect();

	   // FORTRAN FUNCTION TO COMPUTE MAX GRADIENT
	   
	   MAXGRAD(BL_TO_FORTRAN_3D(Sborder[mfi]),
			   AMREX_ARLIM_3D(tilebx.loVect()), 
			   AMREX_ARLIM_3D(tilebx.hiVect()), AMREX_ZFILL(dx), 
			   &level, &MAXG, NUM_STATE );	
			   
	   grad_max = std::max(grad_max, MAXG);
	   
	}
	
	}
	
	ParallelDescriptor::ReduceRealMax(grad_max);	
		
	// HERE WE COMPUTE THE LOCAL GRADIENT AND SET TAGS
	
#ifdef _OPENMP
#pragma omp parallel 
#endif
    {
	
	Vector<int>  itags;
	
	for (MFIter mfi(S_new,true); mfi.isValid(); ++mfi)
	{
	    const Box&  tilebx  = mfi.tilebox();
        TagBox&     tagfab  = tags[mfi];	   
	    tagfab.get_itags(itags, tilebx);
	    
        // data pointer and index space
        
	    int*        tptr    = itags.dataPtr();
	    const int*  tlo     = tilebx.loVect();
	    const int*  thi     = tilebx.hiVect();	    
	    
	    // FORTRAN FUNCTION TO TAG ACCORDING TO LOCAL GRADIENT 	    
	    
	    state_error(tptr,  AMREX_ARLIM_3D(tlo), AMREX_ARLIM_3D(thi),
			        BL_TO_FORTRAN_3D(Sborder[mfi]), &tagval, &clearval, 
			        AMREX_ARLIM_3D(tilebx.loVect()), 
			        AMREX_ARLIM_3D(tilebx.hiVect()), AMREX_ZFILL(dx), 
			        AMREX_ZFILL(prob_lo), &time, &level, &grad_max, 
			        NUM_STATE );			
			
	    //
	    // Now update the tags in the TagBox.
	    //
	    
	    tagfab.tags_and_untags(itags, tilebx);
	    
	}
	
	}
	
	MultiFab::Copy(S_new, Sborder, 0, 0, NUM_STATE, S_new.nGrow());		     
     	
}

void
AmrLevelAdv::read_params ()
{
    static bool done = false;

    //if (done) return;

    done = true;
    
    PARAMETERS_READ *Params = Params->getInstance() ;  
    AmrLevelAdv::NUM_STATE = Params->getNUMSTATE() ;
    AmrLevelAdv::NUM_GROW = Params->getNUMGROW() ;
    AmrLevelAdv::cfl = Params->getCFL() ; 

    ParmParse pp("adv"); 
    pp.query("v",verbose);   

    Geometry const* gg = AMReX::top()->getDefaultGeometry();
        
    //
    // read tagging parameters from probin file
    //

    std::string probin_file("probin");

    ParmParse ppa("amr");
    ppa.query("do_reflux",do_reflux) ;    
    ppa.query("probin_file",probin_file) ;   
    
    int probin_file_length = probin_file.length();
    Vector<int> probin_file_name(probin_file_length);

    for (int i = 0; i < probin_file_length; i++)
	probin_file_name[i] = probin_file[i];

    // use a fortran routine to
    // read in tagging parameters from probin file
    get_tagging_params(probin_file_name.dataPtr(), &probin_file_length);   

}

void
AmrLevelAdv::reflux ()
{
    BL_ASSERT(level<parent->finestLevel());

    const Real strt = amrex::second();

    getFluxReg(level+1).Reflux(get_new_data(Phi_Type),1.0,0,0,
                               NUM_STATE,geom);
    
    if (verbose)
    {
        const int IOProc = ParallelDescriptor::IOProcessorNumber();
        Real      end    = amrex::second() - strt;
	
        ParallelDescriptor::ReduceRealMax(end,IOProc);
	
        amrex::Print() << "AmrLevelAdv::reflux() at level " << level 
                       << " : time = " << end << std::endl;
    }
}

void
AmrLevelAdv::avgDown ()
{
    if (level == parent->finestLevel()) return;
    avgDown(Phi_Type);
}

void
AmrLevelAdv::avgDown (int state_indx)
{
    if (level == parent->finestLevel()) return;

    AmrLevelAdv& fine_lev = getLevel(level+1);
    MultiFab&  S_fine   = fine_lev.get_new_data(state_indx);
    MultiFab&  S_crse   = get_new_data(state_indx);
    
    amrex::average_down(S_fine,S_crse,
                         fine_lev.geom,geom,
                         0,S_fine.nComp(),parent->refRatio(level));
}

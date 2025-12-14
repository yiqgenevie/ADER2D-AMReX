SUBROUTINE WENO_ALPHA_FORTRAN( Q_EXT, BW_MAT, D, M, ALPHA ) &
	bind(C, name="WENO_ALPHA_FORTRAN")
	
		IMPLICIT NONE
		
			INTEGER, INTENT(IN)  :: M
			REAL(8), INTENT(IN)  :: BW_MAT(1:M,1:M,1:M) 
			REAL(8), INTENT(IN)  :: D(1:M)  
			REAL(8), INTENT(IN)  :: Q_EXT(1:2*M-1) 
			REAL(8), INTENT(OUT) :: ALPHA(1:M) 
			
			REAL(8) :: BETA(1:3), BW_M_MAT(1:M,1:M)
			INTEGER :: i, ii, iii	
		
		DO i = 1,M			
			BW_M_MAT(:,:) = RESHAPE(BW_MAT(:,:,i),(/M,M/))
					
			BETA(i) = DOT_PRODUCT(Q_EXT(i:M+i),RESHAPE(MATMUL(BW_M_MAT,&
					& RESHAPE(Q_EXT(i:M+i),(/M,1/))),(/M/)))			
		END DO 
		
		ALPHA(:) = D(:)/((EPS+BETA(:))**2) ;
		
		ALPHA(:) = ALPHA(:)/SUM(ALPHA) ; 	
	
	END SUBROUTINE WENO_ALPHA_FORTRAN 

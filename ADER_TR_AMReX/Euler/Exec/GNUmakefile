AMREX_HOME ?= /Users/apple/Desktop/ADER_2D_AMReX/AMReX_BCsmod

PRECISION  = DOUBLE

PROFILE      = FALSE

TINY_PROFILE = FALSE

DEBUG      = FALSE

DIM        = 2

# COMP	   = gnu
COMP	   = clang

#USE_PARTICLES = TRUE

# USE_MPI    = TRUE
USE_MPI    = FALSE
USE_OMP    = FALSE


Bpack   := ./Make.package 
Blocs   := . 

include Make.ADER_TR

.PHONY: clean-fast
clean-fast:
	@echo "Cleaning (keeping CK_ders artifacts)..."
	@$(RM) -f $(EBASE) $(EBASE).exe
ifneq ($(strip $(BLDdir)),)
	@# Delete typical build artifacts but keep objects originating from CK_ders/*
	@# AMReX usually flattens dir names into object names with '__' separators.
	@# Adjust the patterns if your object names differ.
	find "$(BLDdir)" -type f \( -name '*.o' -o -name '*.d' -o -name '*.mod' \) \
	  ! -name 'CK_ders__*.o' \
	  ! -name 'CK_ders.optimised__*.o' -delete
endif

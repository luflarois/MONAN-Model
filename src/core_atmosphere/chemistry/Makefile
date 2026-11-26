#=================================================================================================================
# Makefile for src/core_atmosphere/chemistry
#
# This directory holds two independent chemistry formulations:
#
#  1) BRAMS/SPACK gas-phase chemistry (MONAN): modChem.f90, mod_rodas3.f90, ... plus the sub-directories
#     tuv/ (photolysis), relacs_tuv/ (SPACK-generated RELACS mechanism) and utils_c/ (sparse solver in C).
#     It is always compiled (target "brams") and switched on/off at run time with the namelist option
#     config_chemistry (&chemistry). The objects are archived in libchem_brams.a.
#
#  2) GOCART-2G bulk aerosols and the Freitas Plume Rise Model (PRM) (gocartMPAS / PACE-DAAQ). They are
#     compiled only when the model is built with GOCART2G=true and/or PRM=true (target "all", invoked by
#     the "chemcore" target of ../Makefile). The objects are archived in libchem.a.
#
# MONAN + GOCART2G merge (2026-10-29).
#=================================================================================================================

.SUFFIXES: .F90 .f90 .o

# Disable GNU Make built-in implicit rules (e.g. the Modula-2 rule "%.o: %.mod" via m2c), which collide with
# the Fortran .mod files and caused a circular dependency mem_spack.mod <-> mem_spack.o (BRAMS chemistry).
MAKEFLAGS += -r

# ... and cancel it explicitly, since MAKEFLAGS set inside a makefile does not affect the current make:
%.o : %.mod

ifeq ($(CORE),atmosphere)
COREDEF = -Dmpas
endif


all: dummy core_gocart2G core_chemistry


dummy:
	echo "****** compiling chemistry ******"

#=================================================================================================================
# GOCART-2G and PRM
#=================================================================================================================

ifeq "$(GOCART2G)" "true"
OBJS = \
	mpas_chemistry_gocart2G_date_time.o \
	mpas_chemistry_gocart2G_diagnostics.o \
	mpas_chemistry_gocart2G_driver.o \
	mpas_chemistry_gocart2G_emissions.o \
	mpas_chemistry_gocart2G_emissions_init.o \
	mpas_chemistry_gocart2G_emissions_update.o \
	mpas_chemistry_gocart2G_finalize.o \
	mpas_chemistry_gocart2G_forMPASphysics.o \
	mpas_chemistry_gocart2G_forMPASrestart.o \
	mpas_chemistry_gocart2G_init.o \
	mpas_chemistry_gocart2G_interface.o \
	mpas_chemistry_gocart2G_manager.o \
	mpas_chemistry_gocart2G_rrtmg.o \
	mpas_chemistry_gocart2G_update.o \
	mpas_chemistry_gocart2G_vars.o
endif

#Include a compilation option for PRM modules (jpereira20260408)
ifeq "$(PRM)" "true"
OBJS += \
	mpas_chemistry_plumerisemodel_manager.o \
	mpas_chemistry_plumerisemodel_lowbc_init.o \
	mpas_chemistry_plumerisemodel_lowbc.o \
	mpas_chemistry_plumerisemodel_vars.o \
	mpas_chemistry_plumerisemodel_interface.o \
	mpas_chemistry_plumerisemodel_lowbc_update.o \
	mpas_chemistry_plumerisemodel_driver.o \
	mpas_chemistry_plumerisemodel_run.o \
	mpas_chemistry_plumerisemodel_finalize.o
endif

#Include a compilation option for modules that depends on both GOCART and PRM (jpereira20260527)
ifeq "$(GOCART2G)" "true"
ifeq "$(PRM)" "true"
GOCART2G_PRM_OBJS = mpas_chemistry_gocart2G_plumerisemodel.o
OBJS += \
	$(GOCART2G_PRM_OBJS)
endif
endif

core_gocart2G:
	( cd gocart2G; $(MAKE) all COREDEF="$(COREDEF)" )

core_chemistry: core_gocart2G
	( cd ../physics; $(MAKE) core_physics_init )
	( $(MAKE) chem_interface COREDEF="$(COREDEF)" )
	ar -ru libchem.a $(OBJS)

chem_interface: $(OBJS)


# DEPENDENCIES:
mpas_chemistry_gocart2G_driver.o: \
	mpas_chemistry_gocart2G_diagnostics.o \
	mpas_chemistry_gocart2G_interface.o \
	mpas_chemistry_gocart2G_manager.o \
	mpas_chemistry_gocart2G_rrtmg.o \
	mpas_chemistry_gocart2G_vars.o \
	$(GOCART2G_PRM_OBJS) #(jpereira20260527)

mpas_chemistry_gocart2G_emissions_init.o: \
	mpas_chemistry_gocart2G_vars.o

mpas_chemistry_gocart2G_finalize.o: \
	mpas_chemistry_gocart2G_vars.o

mpas_chemistry_gocart2G_forMPASrestart.o: \
	mpas_chemistry_gocart2G_vars.o

mpas_chemistry_gocart2G_init.o: \
	mpas_chemistry_gocart2G_vars.o

mpas_chemistry_gocart2G_interface.o: \
	mpas_chemistry_gocart2G_update.o

mpas_chemistry_gocart2G_manager.o: \
	mpas_chemistry_gocart2G_emissions_init.o \
	mpas_chemistry_gocart2G_emissions_update.o \
	mpas_chemistry_gocart2G_update.o

mpas_chemistry_gocart2G_update.o: \
	mpas_chemistry_gocart2G_date_time.o

mpas_chemistry_gocart2G_vars.o: \
	mpas_chemistry_gocart2G_emissions.o \
	mpas_chemistry_gocart2G_interface.o \
	mpas_chemistry_gocart2G_forMPASphysics.o


# PRM DEPENDENCIES (jpereira20260408):
mpas_chemistry_plumerisemodel_lowbc_init.o: \
	mpas_chemistry_plumerisemodel_vars.o

mpas_chemistry_plumerisemodel_vars.o: \
	mpas_chemistry_plumerisemodel_interface.o \
	mpas_chemistry_plumerisemodel_lowbc.o

mpas_chemistry_plumerisemodel_manager.o: \
	mpas_chemistry_plumerisemodel_lowbc_update.o \
	mpas_chemistry_plumerisemodel_lowbc_init.o \
	mpas_chemistry_plumerisemodel_driver.o

mpas_chemistry_plumerisemodel_driver.o: \
	mpas_chemistry_plumerisemodel_interface.o \
	mpas_chemistry_plumerisemodel_vars.o \
	mpas_chemistry_plumerisemodel_run.o

mpas_chemistry_plumerisemodel_finalize.o: \
	mpas_chemistry_plumerisemodel_vars.o


# GOCART2G and PRM DEPENDENCIES (jpereira20260527)
mpas_chemistry_gocart2G_plumerisemodel.o: \
	mpas_chemistry_plumerisemodel_vars.o \
	mpas_chemistry_gocart2G_vars.o

#=================================================================================================================
# BRAMS/SPACK chemistry (MONAN). It uses modules from ../physics (mpas_atmphys_constants, mpas_atmphys_manager),
# so it must be built after the physics (see target "chem_brams" in ../Makefile).
#=================================================================================================================

BRAMS_OBJS = \
	mem_spack.o \
	modChem.o \
	monan_chemistry_vars.o \
	monan_chemistry_interface.o \
	mod_rodas3.o \
	modMemoryChem.o \
	modTest.o \
	mod_chem_output.o

brams: solver_chem mech tuv_rad chemistry_monan
	( echo "****** compiling chemistry_monan (BRAMS/SPACK) ******" )

chemistry_monan: $(BRAMS_OBJS)
	$(RM) libchem_brams.a
	ar -ru libchem_brams.a $(BRAMS_OBJS) tuv/*.o relacs_tuv/*.o utils_c/*.o

tuv_rad: mech
	( cd tuv; $(MAKE) all )
	( echo "****** compiling tuv_rad ******" )

solver_chem:
	( cd utils_c; $(MAKE) all )
	( echo "****** compiling c utils solver ******" )

mech:
	( cd relacs_tuv; $(MAKE) all )
	( echo "****** compiling mech relacs_tuv******" )

# DEPENDENCIES (BRAMS/SPACK):
mod_rodas3.o: mod_rodas3.f90 modMemoryChem.o mech
monan_chemistry_vars.o: monan_chemistry_vars.f90
modChem.o: modChem.f90 monan_chemistry_vars.o monan_chemistry_interface.o mod_rodas3.o modMemoryChem.o \
	tuv_rad modTest.o mod_chem_output.o
monan_chemistry_interface.o: monan_chemistry_interface.f90 monan_chemistry_vars.o
modMemoryChem.o: modMemoryChem.f90 mech
mem_spack.o: mem_spack.f90 mech

#=================================================================================================================

clean:
	@# Only the .f90 files generated from .F90 sources (GEN_F90=true) are removed here: the BRAMS/SPACK
	@# chemistry sources are themselves .f90 files and must not be deleted.
	$(RM) $(patsubst %.F90,%.f90,$(wildcard *.F90))
	$(RM) *.o *.mod libchem.a libchem_brams.a lib_chem.a
	( cd gocart2G; $(MAKE) clean )
	( cd tuv; $(MAKE) clean )
	( cd utils_c; $(MAKE) clean )
	( cd relacs_tuv; $(MAKE) clean )
	@# Certain systems with intel compilers generate *.i files
	@# This removes them during the clean process
	$(RM) *.i


.F90.o:
ifeq "$(GEN_F90)" "true"
	$(CPP) $(CPPFLAGS) $(COREDEF) $(CPPINCLUDES) $< > $*.f90
	$(FC) $(FFLAGS) -c $*.f90 $(FCINCLUDES) -I. -I./gocart2G -I.. -I../dynamics -I../physics -I../../framework -I../../external/esmf_time_f90 -I../../external/SMIOL
else
	$(FC) $(CPPFLAGS) $(COREDEF) $(HYDROSTATIC) $(PHYSICS) $(FFLAGS) -c $*.F90 $(CPPINCLUDES) $(FCINCLUDES) -I. -I./gocart2G -I.. -I../dynamics -I../physics -I../../framework -I../../external/esmf_time_f90  -I../../external/SMIOL
endif

# BRAMS/SPACK chemistry sources (plain .f90, no preprocessing)
.f90.o:
	$(FC) $(FFLAGS) -c $< $(FCINCLUDES) -I. -I.. -I../../framework -I../../external/esmf_time_f90 -I./tuv -I./relacs_tuv -I../physics

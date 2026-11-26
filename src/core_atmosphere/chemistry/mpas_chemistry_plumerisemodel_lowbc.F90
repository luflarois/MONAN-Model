! Copyright (c) 2024 The University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICENSE file
! distributed with this code, or at http://mpas-dev.github.com/license.html
!
!================================================================================================================== 
!
!!Initialization of Plume Rise Model Input Variables (Fire Size and FRP).
!Jaqueline Pereira (jaqueline.pereira@inpe.br) / 2026-04-08.
!
!==================================================================================================================
 module mpas_chemistry_plumerisemodel_lowbc
 use mpas_log
 use mpas_kind_types
 use mpas_derived_types,only: mpas_pool_type
 use mpas_pool_routines,only: mpas_pool_get_array


 implicit none
 private

 type,public:: lowbc_prm
    
    integer:: its,ite,jts,jte,kts,kte

    !--- biomass burning input arrays for PRM:
    real(kind=RKIND),dimension(:,:),pointer:: firesize_avg_biomass      => null()
    real(kind=RKIND),dimension(:,:),pointer:: firesize_std_biomass      => null()
    real(kind=RKIND),dimension(:,:),pointer:: frp_avg_biomass           => null()
    real(kind=RKIND),dimension(:,:),pointer:: frp_std_biomass           => null()

    contains
       procedure:: prm_allocate   => mpas_chemistry_plumerisemodel_lowbc_allocate
       procedure:: prm_initlowbc  => mpas_chemistry_plumerisemodel_initlowbc
       procedure:: prm_deallocate => mpas_chemistry_plumerisemodel_lowbc_deallocate

 end type

contains

!==================================================================================================================
 subroutine mpas_chemistry_plumerisemodel_lowbc_allocate(self,its,ite,jts,jte,kts,kte)
!==================================================================================================================


    !*******************************************************************************
    !implicit none
    !*******************************************************************************

        !input arguments:
            integer,intent(in):: its,ite,jts,jte,kts,kte

        !inout arguments:
            class(lowbc_prm),intent(inout):: self


        call mpas_log_write('--- enter subroutine mpas_chemistry_plumerisemodel_lowbc_allocate:')


    !*******************************************************************************
    !Allocate biomass burning input arrays for PRM:
    !*******************************************************************************

        
        if(.not.associated(self%firesize_avg_biomass) ) allocate(self%firesize_avg_biomass(its:ite,jts:jte)       )
        if(.not.associated(self%firesize_std_biomass) ) allocate(self%firesize_std_biomass(its:ite,jts:jte)       )
        if(.not.associated(self%frp_avg_biomass)     )  allocate(self%frp_avg_biomass(its:ite,jts:jte)            )
        if(.not.associated(self%frp_std_biomass)     )  allocate(self%frp_std_biomass(its:ite,jts:jte)            )



 !call mpas_log_write('--- end subroutine mpas_chemistry_plumerisemodel_lowbc_allocate.')

 end subroutine mpas_chemistry_plumerisemodel_lowbc_allocate
!==================================================================================================================


!==================================================================================================================
 subroutine mpas_chemistry_plumerisemodel_initlowbc(self,biob_prm_lowbc,its,ite,jts,jte,kts,kte)
!==================================================================================================================

    !*******************************************************************************
    !implicit none
    !*******************************************************************************
    

        !--- input arguments:
            type(mpas_pool_type),intent(in):: biob_prm_lowbc
            integer,intent(in):: its,ite,jts,jte,kts,kte

        !--- inout arguments:
            class(lowbc_prm),intent(inout):: self

        !--- local variables and pointers:  
            real(kind=RKIND),dimension(:),pointer:: firesize_avg, firesize_std, frp_avg, frp_std

        !--- local variables and arrays:
            integer:: i,j,k

        call mpas_log_write('--- enter subroutine mpas_chemistry_plumerisemodel_lowbcinit:')



    !*******************************************************************************
    !Fill local array with PRM input data initialization 
    !*******************************************************************************
    
        call mpas_pool_get_array(biob_prm_lowbc,'firesize_avg',firesize_avg)
        call mpas_pool_get_array(biob_prm_lowbc,'firesize_std',firesize_std)
        call mpas_pool_get_array(biob_prm_lowbc,'frp_avg'     ,frp_avg     )
        call mpas_pool_get_array(biob_prm_lowbc,'frp_std'     ,frp_std     )

        do j = jts,jte
            do i = its,ite
                self%firesize_avg_biomass(i,j) = firesize_avg(i)
                self%firesize_std_biomass(i,j) = firesize_std(i)
                self%frp_avg_biomass(i,j)      = frp_avg(i)
                self%frp_std_biomass(i,j)      = frp_std(i)
                                    
            enddo
        enddo


 !call mpas_log_write('--- end subroutine mpas_chemistry_plumerisemodel_initlowbc.')

 end subroutine mpas_chemistry_plumerisemodel_initlowbc
!==================================================================================================================

!==================================================================================================================
 subroutine mpas_chemistry_plumerisemodel_lowbc_deallocate(self)
!==================================================================================================================


    !*******************************************************************************
    !implicit none
    !*******************************************************************************

        !inout arguments:
            class(lowbc_prm),intent(inout):: self


        !call mpas_log_write('--- enter subroutine mpas_chemistry_plumerisemodel_lowbc_deallocate:')


    !*******************************************************************************
    !Allocate biomass burning input arrays for PRM:
    !*******************************************************************************

        
        if(associated(self%firesize_avg_biomass) ) deallocate(self%firesize_avg_biomass       )
        if(associated(self%firesize_std_biomass) ) deallocate(self%firesize_std_biomass       )
        if(associated(self%frp_avg_biomass)     )  deallocate(self%frp_avg_biomass            )
        if(associated(self%frp_std_biomass)     )  deallocate(self%frp_std_biomass            )



 !call mpas_log_write('--- end subroutine mpas_chemistry_plumerisemodel_lowbc_deallocate.')

 end subroutine mpas_chemistry_plumerisemodel_lowbc_deallocate
!==================================================================================================================




!==================================================================================================================
 end module mpas_chemistry_plumerisemodel_lowbc
!==================================================================================================================


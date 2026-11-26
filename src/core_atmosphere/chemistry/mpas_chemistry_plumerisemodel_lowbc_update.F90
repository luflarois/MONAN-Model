! Copyright (c) 2024 The University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICENSE file
! distributed with this code, or at http://mpas-dev.github.com/license.html
!
!================================================================================================================== 
!
!Update of PRM input data. 
!Jaqueline Pereira (jaqueline.pereira@inpe.br) / 2026-04-10.
!
!==================================================================================================================
 module mpas_chemistry_plumerisemodel_lowbc_update
 
 use mpas_log
 use mpas_kind_types
 use mpas_pool_routines
 use mpas_stream_manager
 use mpas_timekeeping,only  : sub_t_t
 use mpas_derived_types,only: mpas_time_type,mpas_timeinterval_type
 use mpas_timekeeping,only  : mpas_get_clock_time,mpas_set_time,mpas_get_timeInterval


 implicit none
 private
 public:: plumerisemodel_lowbc_update
         
 contains


!==================================================================================================================
 subroutine plumerisemodel_lowbc_update(clock,stream_manager,mesh, FINN_biob_prm_lowbc, biob_prm_lowbc)
!==================================================================================================================


    !*******************************************************************************
    !implicit none
    !*******************************************************************************

        !--- input arguments:
            type(mpas_Clock_type),intent(in):: clock
            type(mpas_pool_type),intent(in),pointer:: mesh
            type(mpas_pool_type),intent(in),pointer:: FINN_biob_prm_lowbc

        !--- inout arguments:
            type(MPAS_streamManager_type),intent(inout):: stream_manager
            type(mpas_pool_type),intent(inout),pointer:: biob_prm_lowbc


        !FINN Variables (Fire Size and FRP from pool FINN_biob_prm_lowbc):
            real(kind=RKIND),dimension(:),pointer:: firesize_biob_modis_avg
            real(kind=RKIND),dimension(:),pointer:: firesize_biob_modis_std
            real(kind=RKIND),dimension(:),pointer:: frp_biob_modis_avg
            real(kind=RKIND),dimension(:),pointer:: frp_biob_modis_std


        !PRM Variables (Fire Size and FRP from pool biob_prm_lowbc):
            real(kind=RKIND),dimension(:),pointer:: firesize_avg
            real(kind=RKIND),dimension(:),pointer:: firesize_std
            real(kind=RKIND),dimension(:),pointer:: frp_avg
            real(kind=RKIND),dimension(:),pointer:: frp_std

        !local variables and arrays:
            character(len=StrKIND):: actualTimeStamp
            integer:: iCell
            integer,pointer:: nCells


        !call mpas_log_write(' ')
        call mpas_log_write(' --- enter subroutine plumerisemodel_lowbc_update:')


    !*******************************************************************************
    ! Update of PRM input variables - Fire Size and FRP
    !*******************************************************************************

        call mpas_pool_get_dimension(mesh,'nCells',nCells)
        call mpas_log_write('     nCells = $i',intArgs=(/nCells/))


        !----------------------------------------------------------------------
        !Initialize the PRM variables as zero
        !----------------------------------------------------------------------
            call mpas_pool_get_array(biob_prm_lowbc,'firesize_avg', firesize_avg)
            call mpas_pool_get_array(biob_prm_lowbc,'firesize_std', firesize_std)
            call mpas_pool_get_array(biob_prm_lowbc,'frp_avg', frp_avg)
            call mpas_pool_get_array(biob_prm_lowbc,'frp_std', frp_std)

                
            firesize_avg(:)  = 0._RKIND
            firesize_std(:)  = 0._RKIND
            frp_avg(:)       = 0._RKIND
            frp_std(:)       = 0._RKIND


        !----------------------------------------------------------------------
        !Read the FINN variables from input streams
        !----------------------------------------------------------------------
         
         
            !Read Active Fire Size Average
                call mpas_log_write('     read input stream: prm_lowbc_area_avg')
                call mpas_pool_get_array(FINN_biob_prm_lowbc,'firesize_biob_modis_avg', firesize_biob_modis_avg)
                call mpas_stream_mgr_read(stream_manager,'prm_lowbc_area_avg',rightNow=.true., &
                        whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp)
                call mpas_log_write('    latest time before is  '//trim(actualTimestamp))


            !Read Active Fire Size Standard Deviation
                call mpas_log_write('     read input stream: prm_lowbc_area_std')
                call mpas_pool_get_array(FINN_biob_prm_lowbc,'firesize_biob_modis_std', firesize_biob_modis_std)
                call mpas_stream_mgr_read(stream_manager,'prm_lowbc_area_std',rightNow=.true., &
                        whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp)
            
            !Read Fire Radiative Power Average
                call mpas_log_write('     read input stream: prm_lowbc_frp_avg')
                call mpas_pool_get_array(FINN_biob_prm_lowbc,'frp_biob_modis_avg', frp_biob_modis_avg)
                call mpas_stream_mgr_read(stream_manager,'prm_lowbc_frp_avg',rightNow=.true., &
                        whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp)
                
            !Read Fire Radiative Power Standard Deviation
                call mpas_log_write('     read input stream: prm_lowbc_frp_std')
                call mpas_pool_get_array(FINN_biob_prm_lowbc,'frp_biob_modis_std', frp_biob_modis_std)
                call mpas_stream_mgr_read(stream_manager,'prm_lowbc_frp_std',rightNow=.true., &
                        whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp)


         !--------------------------------------------------------------------
         !Update the PRM variables as FINN values
         !--------------------------------------------------------------------
                   
            firesize_avg(:) = firesize_biob_modis_avg(:) 
            firesize_std(:) = firesize_biob_modis_std(:) 
            frp_avg(:)      = frp_biob_modis_avg(:) 
            frp_std(:)      = frp_biob_modis_std(:) 





 call mpas_log_write(' --- end subroutine plumerisemodel_lowbc_update.')
 end subroutine plumerisemodel_lowbc_update
!==================================================================================================================

!==================================================================================================================
 end module mpas_chemistry_plumerisemodel_lowbc_update
!==================================================================================================================

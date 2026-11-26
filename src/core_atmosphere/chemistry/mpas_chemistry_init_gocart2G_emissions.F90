! Copyright (c) 2024 The University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICENSE file
! distributed with this code, or at http://mpas-dev.github.com/license.html
!
!==================================================================================================================
 module mpas_chemistry_init_gocart2G_emissions
 use mpas_dmpar
 use mpas_log
 use mpas_kind_types
 use mpas_pool_routines
 use mpas_stream_manager
 use mpas_derived_types,only: mpas_time_type,mpas_timeinterval_type
 use mpas_timekeeping,only  : mpas_get_clock_time,mpas_set_time,mpas_get_timeInterval,sub_t_t


 implicit none
 private
 public:: init_anth_emissions_bc,         &
          init_anth_emissions_co,         &
          init_anth_emissions_oc,         &
          init_anth_emissions_nh3,        &
          init_anth_emissions_su,         &
          init_anth_emissions_iso,        &
          init_anth_emissions_mnt,        &
          init_biomass_burning_emissions, &
          init_biog_emissions


!initialization of anthropogenic emissions.
!Laura D. Fowler (laura@ucar.edu) / 2022-02-08.


 contains


!==================================================================================================================
 subroutine init_anth_emissions_bc(clock,stream_manager,mesh,CAMS_anth_emissions,anth_emissions)
!==================================================================================================================

!input arguments:
 type(mpas_pool_type),intent(in),pointer:: mesh
 type(mpas_pool_type),intent(in),pointer:: CAMS_anth_emissions
 type(mpas_Clock_type),intent(in),pointer:: clock

!inout arguments:
 type(MPAS_streamManager_type),intent(inout):: stream_manager
 type(mpas_pool_type),intent(inout),pointer:: anth_emissions

!local variables and arrays:
 type(mpas_time_type):: beforeTime,afterTime,currTime
 type(mpas_timeinterval_type):: beforeDelta,afterDelta,totalDelta

 character(len=StrKIND):: actualTimeStamp
 integer,pointer:: nCells,nVertLevels
 integer:: iCell
 real(kind=RKIND):: total_dt,before_dt,after_dt

 real(kind=RKIND),dimension(:),pointer:: anth_less100m,anth_less500m,anth_biofuel,anth_ship,anth_aviation_lto, &
                                         anth_aviation_cds,anth_aviation_crs
 real(kind=RKIND),dimension(:,:),pointer:: anth_aircraft

!CAMS anthropogenic emissions:
 real(kind=RKIND),dimension(:),pointer:: bc_anth_agl,bc_anth_ags,bc_anth_awb,bc_anth_ene,bc_anth_fef, &
                                         bc_anth_ind,bc_anth_res,bc_anth_shp,bc_anth_slv,bc_anth_sum, &
                                         bc_anth_swd,bc_anth_tnr,bc_anth_tro

!gocart2G anthropogenic emissions:
 real(kind=RKIND),dimension(:),pointer:: bc_anth_less100m,bc_anth_less500m,bc_anth_biofuel,bc_anth_ship, &
                                         bc_anth_aviation_lto,bc_anth_aviation_cds,bc_anth_aviation_crs
 real(kind=RKIND),dimension(:,:),pointer:: bc_anth_aircraft

!------------------------------------------------------------------------------------------------------------------
 call mpas_log_write('--- enter subroutine init_anth_emissions_bc:')


 call mpas_pool_get_dimension(mesh,'nCells',nCells)
 call mpas_pool_get_dimension(mesh,'nVertLevels',nVertLevels)
 call mpas_log_write('    nCells      = $i',intArgs=(/nCells/))
 call mpas_log_write('    nVertLevels = $i',intArgs=(/nVertLevels/))


 allocate(anth_less100m(nCells+1)    )
 allocate(anth_less500m(nCells+1)    )
 allocate(anth_biofuel(nCells+1)     )
 allocate(anth_ship(nCells+1)        )
 allocate(anth_aviation_lto(nCells+1))
 allocate(anth_aviation_cds(nCells+1))
 allocate(anth_aviation_crs(nCells+1))
 allocate(anth_aircraft(nVertLevels,1:nCells+1))


!--- BC anthropogenic emissions:
!    here, we assume that anthropogenic emissions from ships and aircrafts are not included. they do not need to
!    be interpolated to the initial time of the forecast and are set to zero. furthermore, we assume that surface
!    emissions are all non-energy related emissions and simply interpolated to layers below 100 meters.

 call mpas_pool_get_array(anth_emissions,'bc_anth_less100m'    ,bc_anth_less100m    )
 call mpas_pool_get_array(anth_emissions,'bc_anth_less500m'    ,bc_anth_less500m    )
 call mpas_pool_get_array(anth_emissions,'bc_anth_biofuel'     ,bc_anth_biofuel     )
 call mpas_pool_get_array(anth_emissions,'bc_anth_ship'        ,bc_anth_ship        )
 call mpas_pool_get_array(anth_emissions,'bc_anth_aviation_lto',bc_anth_aviation_lto)
 call mpas_pool_get_array(anth_emissions,'bc_anth_aviation_cds',bc_anth_aviation_cds)
 call mpas_pool_get_array(anth_emissions,'bc_anth_aviation_crs',bc_anth_aviation_crs)
 call mpas_pool_get_array(anth_emissions,'bc_anth_aircraft'    ,bc_anth_aircraft    )
 bc_anth_less100m(:)     = 0._RKIND
 bc_anth_less500m(:)     = 0._RKIND
 bc_anth_biofuel(:)      = 0._RKIND
 bc_anth_ship(:)         = 0._RKIND
 bc_anth_aviation_lto(:) = 0._RKIND
 bc_anth_aviation_cds(:) = 0._RKIND
 bc_anth_aviation_crs(:) = 0._RKIND
 bc_anth_aircraft(:,:)   = 0._RKIND


 call mpas_pool_get_array(CAMS_anth_emissions,'bc_anth_agl',bc_anth_agl)
 call mpas_pool_get_array(CAMS_anth_emissions,'bc_anth_ags',bc_anth_ags)
 call mpas_pool_get_array(CAMS_anth_emissions,'bc_anth_awb',bc_anth_awb)
 call mpas_pool_get_array(CAMS_anth_emissions,'bc_anth_ene',bc_anth_ene)
 call mpas_pool_get_array(CAMS_anth_emissions,'bc_anth_fef',bc_anth_fef)
 call mpas_pool_get_array(CAMS_anth_emissions,'bc_anth_ind',bc_anth_ind)
 call mpas_pool_get_array(CAMS_anth_emissions,'bc_anth_res',bc_anth_res)
 call mpas_pool_get_array(CAMS_anth_emissions,'bc_anth_shp',bc_anth_shp)
 call mpas_pool_get_array(CAMS_anth_emissions,'bc_anth_slv',bc_anth_slv)
 call mpas_pool_get_array(CAMS_anth_emissions,'bc_anth_sum',bc_anth_sum)
 call mpas_pool_get_array(CAMS_anth_emissions,'bc_anth_swd',bc_anth_swd)
 call mpas_pool_get_array(CAMS_anth_emissions,'bc_anth_tnr',bc_anth_tnr)
 call mpas_pool_get_array(CAMS_anth_emissions,'bc_anth_tro',bc_anth_tro)

 call mpas_stream_mgr_read(stream_manager,'anth_bc_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp)
 call mpas_log_write('    latest time before is  '//trim(actualTimestamp))
 call mpas_set_time(beforeTime,dateTimeString=trim(actualTimestamp))

 anth_biofuel(1:nCells)  = bc_anth_res(1:nCells)
 anth_less100m(1:nCells) = bc_anth_sum(1:nCells) - bc_anth_res(1:nCells)


 call mpas_stream_mgr_read(stream_manager,'anth_bc_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_EARLIEST_AFTER,actualWhen=actualTimestamp)
 call mpas_log_write('    earliest time after is '//trim(actualTimestamp))
 call mpas_set_time(afterTime,dateTimeString=trim(actualTimestamp))


!get current time and calculate time deltas between the times that were actually read and the current time.
!retrieve time deltas as real values:
 currTime = mpas_get_clock_time(clock,MPAS_NOW)
 totalDelta  = sub_t_t(afterTime,beforeTime)
 beforeDelta = sub_t_t(currTime,beforeTime)
 afterDelta  = sub_t_t(afterTime,currTime)

 call mpas_get_timeInterval(totalDelta ,dt=total_dt)
 call mpas_get_timeInterval(beforeDelta,dt=before_dt)
 call mpas_get_timeInterval(afterDelta , dt=after_dt)
 call mpas_log_write('    totalDelta  = $r',realArgs=(/total_dt/))
 call mpas_log_write('    beforeDelta = $r',realArgs=(/before_dt/))
 call mpas_log_write('    afterDelta  = $r',realArgs=(/after_dt/))


!interpolation of surface emissions to the current time:
 if(total_dt > 0.0_RKIND) then
    bc_anth_biofuel(:)  = (after_dt/total_dt)*anth_biofuel(:) + (before_dt/total_dt)*bc_anth_res(:)
    bc_anth_less100m(:) = (after_dt/total_dt)*anth_less100m(:) &
                        + (before_dt/total_dt)*(bc_anth_sum(:)-bc_anth_res(:))
! 20260615_rkumar_start
 else
    bc_anth_biofuel(:)  = bc_anth_res(:)
    bc_anth_less100m(:) = bc_anth_sum(:) - bc_anth_res(:)
! 20260615_rkumar_end
 endif


 deallocate(anth_less100m    )
 deallocate(anth_less500m    )
 deallocate(anth_ship        )
 deallocate(anth_aviation_lto)
 deallocate(anth_aviation_cds)
 deallocate(anth_aviation_crs)
 deallocate(anth_aircraft    )


 call mpas_log_write('--- end subroutine init_anth_emissions_bc.')

 end subroutine init_anth_emissions_bc

!==================================================================================================================
 subroutine init_anth_emissions_oc(clock,stream_manager,mesh,CAMS_anth_emissions,anth_emissions)
!==================================================================================================================

!input arguments:
 type(mpas_pool_type),intent(in),pointer:: mesh
 type(mpas_pool_type),intent(in),pointer:: CAMS_anth_emissions
 type(mpas_Clock_type),intent(in),pointer:: clock

!inout arguments:
 type(MPAS_streamManager_type),intent(inout):: stream_manager
 type(mpas_pool_type),intent(inout),pointer:: anth_emissions

!local variables and arrays:
 type(mpas_time_type):: beforeTime,afterTime,currTime
 type(mpas_timeinterval_type):: beforeDelta,afterDelta,totalDelta

 character(len=StrKIND):: actualTimeStamp
 integer,pointer:: nCells,nVertLevels
 integer:: iCell
 real(kind=RKIND):: total_dt,before_dt,after_dt

 real(kind=RKIND),dimension(:),pointer:: anth_less100m,anth_less500m,anth_biofuel,anth_ship,anth_aviation_lto, &
                                         anth_aviation_cds,anth_aviation_crs
 real(kind=RKIND),dimension(:,:),pointer:: anth_aircraft

!CAMS anthropogenic emissions:
 real(kind=RKIND),dimension(:),pointer:: oc_anth_agl,oc_anth_ags,oc_anth_awb,oc_anth_ene,oc_anth_fef, &
                                         oc_anth_ind,oc_anth_res,oc_anth_shp,oc_anth_slv,oc_anth_sum, &
                                         oc_anth_swd,oc_anth_tnr,oc_anth_tro

!gocart2G anthropogenic emissions:
 real(kind=RKIND),dimension(:),pointer:: oc_anth_less100m,oc_anth_less500m,oc_anth_biofuel,oc_anth_ship, &
                                         oc_anth_aviation_lto,oc_anth_aviation_cds,oc_anth_aviation_crs
 real(kind=RKIND),dimension(:,:),pointer:: oc_anth_aircraft

!------------------------------------------------------------------------------------------------------------------
 call mpas_log_write(' ')
 call mpas_log_write('--- enter subroutine init_anth_emissions_oc:')


 call mpas_pool_get_dimension(mesh,'nCells',nCells)
 call mpas_pool_get_dimension(mesh,'nVertLevels',nVertLevels)
 call mpas_log_write('    nCells      = $i',intArgs=(/nCells/))
 call mpas_log_write('    nVertLevels = $i',intArgs=(/nVertLevels/))


 allocate(anth_less100m(nCells+1)    )
 allocate(anth_less500m(nCells+1)    )
 allocate(anth_biofuel(nCells+1)     )
 allocate(anth_ship(nCells+1)        )
 allocate(anth_biofuel(nCells+1)     )
 allocate(anth_aviation_lto(nCells+1))
 allocate(anth_aviation_cds(nCells+1))
 allocate(anth_aviation_crs(nCells+1))
 allocate(anth_aircraft(nVertLevels,1:nCells+1))


!--- OC anthropogenic emissions:
!    here, we assume that anthropogenic emissions from ships and aircrafts are not included. they do not need to
!    be interpolated to the initial time of the forecast and are set to zero. furthermore, we assume that surface
!    emissions are all non-energy related emissions and simply interpolated to layers below 100 meters.

 call mpas_pool_get_array(anth_emissions,'oc_anth_less100m'    ,oc_anth_less100m    )
 call mpas_pool_get_array(anth_emissions,'oc_anth_less500m'    ,oc_anth_less500m    )
 call mpas_pool_get_array(anth_emissions,'oc_anth_biofuel'     ,oc_anth_biofuel     )
 call mpas_pool_get_array(anth_emissions,'oc_anth_ship'        ,oc_anth_ship        )
 call mpas_pool_get_array(anth_emissions,'oc_anth_aviation_lto',oc_anth_aviation_lto)
 call mpas_pool_get_array(anth_emissions,'oc_anth_aviation_cds',oc_anth_aviation_cds)
 call mpas_pool_get_array(anth_emissions,'oc_anth_aviation_crs',oc_anth_aviation_crs)
 call mpas_pool_get_array(anth_emissions,'oc_anth_aircraft'    ,oc_anth_aircraft    )
 oc_anth_less100m(:)     = 0._RKIND
 oc_anth_less500m(:)     = 0._RKIND
 oc_anth_biofuel(:)      = 0._RKIND
 oc_anth_ship(:)         = 0._RKIND
 oc_anth_aviation_lto(:) = 0._RKIND
 oc_anth_aviation_cds(:) = 0._RKIND
 oc_anth_aviation_crs(:) = 0._RKIND
 oc_anth_aircraft(:,:)   = 0._RKIND


 call mpas_pool_get_array(CAMS_anth_emissions,'oc_anth_agl',oc_anth_agl)
 call mpas_pool_get_array(CAMS_anth_emissions,'oc_anth_ags',oc_anth_ags)
 call mpas_pool_get_array(CAMS_anth_emissions,'oc_anth_awb',oc_anth_awb)
 call mpas_pool_get_array(CAMS_anth_emissions,'oc_anth_ene',oc_anth_ene)
 call mpas_pool_get_array(CAMS_anth_emissions,'oc_anth_fef',oc_anth_fef)
 call mpas_pool_get_array(CAMS_anth_emissions,'oc_anth_ind',oc_anth_ind)
 call mpas_pool_get_array(CAMS_anth_emissions,'oc_anth_res',oc_anth_res)
 call mpas_pool_get_array(CAMS_anth_emissions,'oc_anth_shp',oc_anth_shp)
 call mpas_pool_get_array(CAMS_anth_emissions,'oc_anth_slv',oc_anth_slv)
 call mpas_pool_get_array(CAMS_anth_emissions,'oc_anth_sum',oc_anth_sum)
 call mpas_pool_get_array(CAMS_anth_emissions,'oc_anth_swd',oc_anth_swd)
 call mpas_pool_get_array(CAMS_anth_emissions,'oc_anth_tnr',oc_anth_tnr)
 call mpas_pool_get_array(CAMS_anth_emissions,'oc_anth_tro',oc_anth_tro)

 call mpas_stream_mgr_read(stream_manager,'anth_oc_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp)
 call mpas_log_write('    latest time before is  '//trim(actualTimestamp))
 call mpas_set_time(beforeTime,dateTimeString=trim(actualTimestamp))


 anth_biofuel(1:nCells)  = oc_anth_res(1:nCells)
 anth_less100m(1:nCells) = oc_anth_sum(1:nCells) - oc_anth_res(1:nCells)


 call mpas_stream_mgr_read(stream_manager,'anth_oc_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_EARLIEST_AFTER,actualWhen=actualTimestamp)
 call mpas_log_write('    earliest time after is '//trim(actualTimestamp))
 call mpas_set_time(afterTime,dateTimeString=trim(actualTimestamp))


!get current time and calculate time deltas between the times that were actually read and the current time.
!retrieve time deltas as real values:
 currTime = mpas_get_clock_time(clock,MPAS_NOW)
 totalDelta  = sub_t_t(afterTime,beforeTime)
 beforeDelta = sub_t_t(currTime,beforeTime)
 afterDelta  = sub_t_t(afterTime,currTime)

 call mpas_get_timeInterval(totalDelta ,dt=total_dt)
 call mpas_get_timeInterval(beforeDelta,dt=before_dt)
 call mpas_get_timeInterval(afterDelta , dt=after_dt)
 call mpas_log_write('    totalDelta  = $r',realArgs=(/total_dt/))
 call mpas_log_write('    beforeDelta = $r',realArgs=(/before_dt/))
 call mpas_log_write('    afterDelta  = $r',realArgs=(/after_dt/))


!interpolation of surface emissions to the current time:
 if(total_dt > 0.0_RKIND) then
    oc_anth_biofuel(:)  = (after_dt/total_dt)*anth_biofuel(:) + (before_dt/total_dt)*oc_anth_res(:)
    oc_anth_less100m(:) = (after_dt/total_dt)*anth_less100m(:) &
                        + (before_dt/total_dt)*(oc_anth_sum(:)-oc_anth_res(:))
! 20260615_rkumar_start
 else
    oc_anth_biofuel(:)  = oc_anth_res(:)
    oc_anth_less100m(:) = oc_anth_sum(:) - oc_anth_res(:)
! 20260615_rkumar_end
 endif


 deallocate(anth_less100m    )
 deallocate(anth_less500m    )
 deallocate(anth_ship        )
 deallocate(anth_aviation_lto)
 deallocate(anth_aviation_cds)
 deallocate(anth_aviation_crs)
 deallocate(anth_aircraft    )


 call mpas_log_write('--- end subroutine init_anth_emissions_oc.')

 end subroutine init_anth_emissions_oc

!==================================================================================================================
 subroutine init_anth_emissions_su(clock,stream_manager,mesh,CAMS_anth_emissions,anth_emissions)
!==================================================================================================================

!input arguments:
 type(mpas_pool_type),intent(in),pointer:: mesh
 type(mpas_pool_type),intent(in),pointer:: CAMS_anth_emissions
 type(mpas_Clock_type),intent(in),pointer:: clock

!inout arguments:
 type(MPAS_streamManager_type),intent(inout):: stream_manager
 type(mpas_pool_type),intent(inout),pointer:: anth_emissions

!local variables and arrays:
 type(mpas_time_type):: beforeTime,afterTime,currTime
 type(mpas_timeinterval_type):: beforeDelta,afterDelta,totalDelta

 character(len=StrKIND):: actualTimeStamp
 integer,pointer:: nCells,nVertLevels
 integer:: iCell
 real(kind=RKIND):: total_dt,before_dt,after_dt

 real(kind=RKIND),dimension(:),pointer:: anth_less100m,anth_less500m,anth_shipso2,anth_shipso4, &
                                         anth_aviation_lto,anth_aviation_cds,anth_aviation_crs
 real(kind=RKIND),dimension(:,:),pointer:: anth_aircraft

!CAMS anthropogenic emissions:
 real(kind=RKIND),dimension(:),pointer:: so2_anth_agl,so2_anth_ags,so2_anth_awb,so2_anth_ene,so2_anth_fef, &
                                         so2_anth_ind,so2_anth_res,so2_anth_shp,so2_anth_slv,so2_anth_sum, &
                                         so2_anth_swd,so2_anth_tnr,so2_anth_tro

!gocart2G anthropogenic emissions:
 real(kind=RKIND),dimension(:),pointer:: su_anth_less100m,su_anth_less500m,su_anth_shipso2,su_anth_shipso4, &
                                         su_anth_aviation_lto,su_anth_aviation_cds,su_anth_aviation_crs
 real(kind=RKIND),dimension(:,:),pointer:: su_anth_aircraft

!------------------------------------------------------------------------------------------------------------------
 call mpas_log_write(' ')
 call mpas_log_write('--- enter subroutine init_anth_emissions_su:')


 call mpas_pool_get_dimension(mesh,'nCells',nCells)
 call mpas_pool_get_dimension(mesh,'nVertLevels',nVertLevels)
 call mpas_log_write('    nCells      = $i',intArgs=(/nCells/))
 call mpas_log_write('    nVertLevels = $i',intArgs=(/nVertLevels/))


 allocate(anth_less100m(nCells+1)    )
 allocate(anth_less500m(nCells+1)    )
 allocate(anth_shipso2(nCells+1)     )
 allocate(anth_shipso4(nCells+1)     )
 allocate(anth_aviation_lto(nCells+1))
 allocate(anth_aviation_cds(nCells+1))
 allocate(anth_aviation_crs(nCells+1))
 allocate(anth_aircraft(nVertLevels,1:nCells+1))


!--- SU anthropogenic emissions:
!    here, we assume that anthropogenic emissions from ships and aircrafts are not included. they do not need to
!    be interpolated to the initial time of the forecast and are set to zero. furthermore, we assume that surface
!    emissions are all non-energy related emissions and simply interpolated to layers below 100 meters.

 call mpas_pool_get_array(anth_emissions,'su_anth_less100m'    ,su_anth_less100m    )
 call mpas_pool_get_array(anth_emissions,'su_anth_less500m'    ,su_anth_less500m    )
 call mpas_pool_get_array(anth_emissions,'su_anth_shipso2'     ,su_anth_shipso2     )
 call mpas_pool_get_array(anth_emissions,'su_anth_shipso4'     ,su_anth_shipso4     )
 call mpas_pool_get_array(anth_emissions,'su_anth_aviation_lto',su_anth_aviation_lto)
 call mpas_pool_get_array(anth_emissions,'su_anth_aviation_cds',su_anth_aviation_cds)
 call mpas_pool_get_array(anth_emissions,'su_anth_aviation_crs',su_anth_aviation_crs)
 call mpas_pool_get_array(anth_emissions,'su_anth_aircraft'    ,su_anth_aircraft    )
 su_anth_less100m(:)     = 0._RKIND
 su_anth_less500m(:)     = 0._RKIND
 su_anth_shipso2(:)      = 0._RKIND
 su_anth_shipso4(:)      = 0._RKIND
 su_anth_aviation_lto(:) = 0._RKIND
 su_anth_aviation_cds(:) = 0._RKIND
 su_anth_aviation_crs(:) = 0._RKIND
 su_anth_aircraft(:,:)   = 0._RKIND


 call mpas_pool_get_array(CAMS_anth_emissions,'so2_anth_agl',so2_anth_agl)
 call mpas_pool_get_array(CAMS_anth_emissions,'so2_anth_ags',so2_anth_ags)
 call mpas_pool_get_array(CAMS_anth_emissions,'so2_anth_awb',so2_anth_awb)
 call mpas_pool_get_array(CAMS_anth_emissions,'so2_anth_ene',so2_anth_ene)
 call mpas_pool_get_array(CAMS_anth_emissions,'so2_anth_fef',so2_anth_fef)
 call mpas_pool_get_array(CAMS_anth_emissions,'so2_anth_ind',so2_anth_ind)
 call mpas_pool_get_array(CAMS_anth_emissions,'so2_anth_res',so2_anth_res)
 call mpas_pool_get_array(CAMS_anth_emissions,'so2_anth_shp',so2_anth_shp)
 call mpas_pool_get_array(CAMS_anth_emissions,'so2_anth_slv',so2_anth_slv)
 call mpas_pool_get_array(CAMS_anth_emissions,'so2_anth_sum',so2_anth_sum)
 call mpas_pool_get_array(CAMS_anth_emissions,'so2_anth_swd',so2_anth_swd)
 call mpas_pool_get_array(CAMS_anth_emissions,'so2_anth_tnr',so2_anth_tnr)
 call mpas_pool_get_array(CAMS_anth_emissions,'so2_anth_tro',so2_anth_tro)

 call mpas_stream_mgr_read(stream_manager,'anth_so2_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp)
 call mpas_log_write('    latest time before is  '//trim(actualTimestamp))
 call mpas_set_time(beforeTime,dateTimeString=trim(actualTimestamp))


 anth_less100m(1:nCells) = so2_anth_sum(1:nCells)


 call mpas_stream_mgr_read(stream_manager,'anth_so2_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_EARLIEST_AFTER,actualWhen=actualTimestamp)
 call mpas_log_write('    earliest time after is '//trim(actualTimestamp))
 call mpas_set_time(afterTime,dateTimeString=trim(actualTimestamp))


!get current time and calculate time deltas between the times that were actually read and the current time.
!retrieve time deltas as real values:
 currTime = mpas_get_clock_time(clock,MPAS_NOW)
 totalDelta  = sub_t_t(afterTime,beforeTime)
 beforeDelta = sub_t_t(currTime,beforeTime)
 afterDelta  = sub_t_t(afterTime,currTime)

 call mpas_get_timeInterval(totalDelta ,dt=total_dt)
 call mpas_get_timeInterval(beforeDelta,dt=before_dt)
 call mpas_get_timeInterval(afterDelta , dt=after_dt)
 call mpas_log_write('    totalDelta  = $r',realArgs=(/total_dt/))
 call mpas_log_write('    beforeDelta = $r',realArgs=(/before_dt/))
 call mpas_log_write('    afterDelta  = $r',realArgs=(/after_dt/))


!interpolation of surface emissions to the current time:
 if(total_dt > 0.0_RKIND) then
    su_anth_less100m(:) = (after_dt/total_dt)*anth_less100m(:) + (before_dt/total_dt)*so2_anth_sum(:)
! 20260615_rkumar_start
 else
    su_anth_less100m(:) = so2_anth_sum(:)
! 20260615_rkumar_end
 endif


 deallocate(anth_less100m    )
 deallocate(anth_less500m    )
 deallocate(anth_shipso2     )
 deallocate(anth_shipso4     )
 deallocate(anth_aviation_lto)
 deallocate(anth_aviation_cds)
 deallocate(anth_aviation_crs)
 deallocate(anth_aircraft    )


 call mpas_log_write('--- end subroutine init_anth_emissions_su.')

 end subroutine init_anth_emissions_su

!==================================================================================================================
 subroutine init_anth_emissions_nh3(clock,stream_manager,mesh,CAMS_anth_emissions,anth_emissions)
!==================================================================================================================

!input arguments:
 type(mpas_pool_type),intent(in),pointer:: mesh
 type(mpas_pool_type),intent(in),pointer:: CAMS_anth_emissions
 type(mpas_Clock_type),intent(in),pointer:: clock

!inout arguments:
 type(MPAS_streamManager_type),intent(inout):: stream_manager
 type(mpas_pool_type),intent(inout),pointer:: anth_emissions

!local variables and arrays:
 type(mpas_time_type):: beforeTime,afterTime,currTime
 type(mpas_timeinterval_type):: beforeDelta,afterDelta,totalDelta

 character(len=StrKIND):: actualTimeStamp
 integer,pointer:: nCells
 integer:: iCell
 real(kind=RKIND):: total_dt,before_dt,after_dt

 real(kind=RKIND),dimension(:),pointer:: anth_ag,anth_en,anth_in,anth_oc,anth_re,anth_tr

!CAMS anthropogenic emissions:
 real(kind=RKIND),dimension(:),pointer:: nh3_anth_agl,nh3_anth_ags,nh3_anth_awb,nh3_anth_ene,nh3_anth_fef, &
                                         nh3_anth_ind,nh3_anth_res,nh3_anth_shp,nh3_anth_slv,nh3_anth_sum, &
                                         nh3_anth_swd,nh3_anth_tnr,nh3_anth_tro

!gocart2G anthropogenic emissions:
 real(kind=RKIND),dimension(:),pointer:: nh3_anth_ag,nh3_anth_en,nh3_anth_in,nh3_anth_oc,nh3_anth_re,nh3_anth_tr

!------------------------------------------------------------------------------------------------------------------
 call mpas_log_write(' ')
 call mpas_log_write('--- enter subroutine init_anth_emissions_nh3:')


 call mpas_pool_get_dimension(mesh,'nCells',nCells)
 call mpas_log_write('    nCells = $i',intArgs=(/nCells/))


 allocate(anth_ag(nCells+1))
 allocate(anth_en(nCells+1))
 allocate(anth_in(nCells+1))
 allocate(anth_oc(nCells+1))
 allocate(anth_re(nCells+1))
 allocate(anth_tr(nCells+1))


!--- NH3 anthropogenic emissions:
 call mpas_pool_get_array(anth_emissions,'nh3_anth_ag'    ,nh3_anth_ag)
 call mpas_pool_get_array(anth_emissions,'nh3_anth_en'    ,nh3_anth_en)
 call mpas_pool_get_array(anth_emissions,'nh3_anth_in'    ,nh3_anth_in)
 call mpas_pool_get_array(anth_emissions,'nh3_anth_oc'    ,nh3_anth_oc)
 call mpas_pool_get_array(anth_emissions,'nh3_anth_re'    ,nh3_anth_re)
 call mpas_pool_get_array(anth_emissions,'nh3_anth_tr'    ,nh3_anth_tr)
 nh3_anth_ag(:) = 0._RKIND
 nh3_anth_en(:) = 0._RKIND
 nh3_anth_in(:) = 0._RKIND
 nh3_anth_oc(:) = 0._RKIND
 nh3_anth_re(:) = 0._RKIND
 nh3_anth_tr(:) = 0._RKIND


 call mpas_pool_get_array(CAMS_anth_emissions,'nh3_anth_agl',nh3_anth_agl)
 call mpas_pool_get_array(CAMS_anth_emissions,'nh3_anth_ags',nh3_anth_ags)
 call mpas_pool_get_array(CAMS_anth_emissions,'nh3_anth_awb',nh3_anth_awb)
 call mpas_pool_get_array(CAMS_anth_emissions,'nh3_anth_ene',nh3_anth_ene)
 call mpas_pool_get_array(CAMS_anth_emissions,'nh3_anth_fef',nh3_anth_fef)
 call mpas_pool_get_array(CAMS_anth_emissions,'nh3_anth_ind',nh3_anth_ind)
 call mpas_pool_get_array(CAMS_anth_emissions,'nh3_anth_res',nh3_anth_res)
 call mpas_pool_get_array(CAMS_anth_emissions,'nh3_anth_shp',nh3_anth_shp)
 call mpas_pool_get_array(CAMS_anth_emissions,'nh3_anth_slv',nh3_anth_slv)
 call mpas_pool_get_array(CAMS_anth_emissions,'nh3_anth_sum',nh3_anth_sum)
 call mpas_pool_get_array(CAMS_anth_emissions,'nh3_anth_swd',nh3_anth_swd)
 call mpas_pool_get_array(CAMS_anth_emissions,'nh3_anth_tnr',nh3_anth_tnr)
 call mpas_pool_get_array(CAMS_anth_emissions,'nh3_anth_tro',nh3_anth_tro)

 call mpas_stream_mgr_read(stream_manager,'anth_nh3_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp)
 call mpas_log_write('    latest time before is  '//trim(actualTimestamp))
 call mpas_set_time(beforeTime,dateTimeString=trim(actualTimestamp))


!agriculture emissions: agriculture livestock (agl) plus agriculture soils (ags) plus
!agriculture waste burning (awv) sectors:
 anth_ag(1:nCells) = nh3_anth_agl(1:nCells) + nh3_anth_ags(1:nCells) + nh3_anth_awb(1:nCells)

!energy emissions:
 anth_en(1:nCells) = nh3_anth_ene(1:nCells)

!industry emissions:
 anth_in(1:nCells) = nh3_anth_ind(1:nCells)

!ocean emissions:
 anth_oc(1:nCells) = 0._RKIND

!residential emissions:
 anth_re(1:nCells) = nh3_anth_res(1:nCells)

!transport emissions:
 anth_tr(1:nCells) = nh3_anth_tnr(1:nCells) + nh3_anth_tro(1:nCells)


 call mpas_stream_mgr_read(stream_manager,'anth_nh3_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_EARLIEST_AFTER,actualWhen=actualTimestamp)
 call mpas_log_write('    earliest time after is '//trim(actualTimestamp))
 call mpas_set_time(afterTime,dateTimeString=trim(actualTimestamp))

 nh3_anth_ag(1:nCells) = nh3_anth_agl(1:nCells) + nh3_anth_ags(1:nCells) + nh3_anth_awb(1:nCells)
 nh3_anth_en(1:nCells) = nh3_anth_ene(1:nCells)
 nh3_anth_in(1:nCells) = nh3_anth_ind(1:nCells)
 nh3_anth_oc(1:nCells) = 0._RKIND
 nh3_anth_re(1:nCells) = nh3_anth_res(1:nCells)
 nh3_anth_tr(1:nCells) = nh3_anth_tnr(1:nCells) + nh3_anth_tro(1:nCells)


!get current time and calculate time deltas between the times that were actually read and the current time.
!retrieve time deltas as real values:
 currTime = mpas_get_clock_time(clock,MPAS_NOW)
 totalDelta  = sub_t_t(afterTime,beforeTime)
 beforeDelta = sub_t_t(currTime,beforeTime)
 afterDelta  = sub_t_t(afterTime,currTime)

 call mpas_get_timeInterval(totalDelta ,dt=total_dt)
 call mpas_get_timeInterval(beforeDelta,dt=before_dt)
 call mpas_get_timeInterval(afterDelta , dt=after_dt)
 call mpas_log_write('    totalDelta  = $r',realArgs=(/total_dt/))
 call mpas_log_write('    beforeDelta = $r',realArgs=(/before_dt/))
 call mpas_log_write('    afterDelta  = $r',realArgs=(/after_dt/))


!interpolation of surface emissions to the current time:
 if(total_dt > 0.0_RKIND) then
    nh3_anth_ag(:) = (after_dt/total_dt)*anth_ag(:) + (before_dt/total_dt)*nh3_anth_ag(:)
    nh3_anth_en(:) = (after_dt/total_dt)*anth_en(:) + (before_dt/total_dt)*nh3_anth_en(:)
    nh3_anth_in(:) = (after_dt/total_dt)*anth_in(:) + (before_dt/total_dt)*nh3_anth_in(:)
    nh3_anth_oc(:) = (after_dt/total_dt)*anth_oc(:) + (before_dt/total_dt)*nh3_anth_oc(:)
    nh3_anth_re(:) = (after_dt/total_dt)*anth_re(:) + (before_dt/total_dt)*nh3_anth_re(:)
    nh3_anth_tr(:) = (after_dt/total_dt)*anth_tr(:) + (before_dt/total_dt)*nh3_anth_tr(:)
! 20260615_rkumar_start
 else
    nh3_anth_ag(:) = anth_ag(:)
    nh3_anth_en(:) = anth_en(:)
    nh3_anth_in(:) = anth_in(:)
    nh3_anth_oc(:) = anth_oc(:)
    nh3_anth_re(:) = anth_re(:)
    nh3_anth_tr(:) = anth_tr(:)
! 20260615_rkumar_end
 endif


 deallocate(anth_ag)
 deallocate(anth_en)
 deallocate(anth_in)
 deallocate(anth_oc)
 deallocate(anth_re)
 deallocate(anth_tr)


 call mpas_log_write('--- end subroutine init_anth_emissions_nh3.')

 end subroutine init_anth_emissions_nh3

!==================================================================================================================
 subroutine init_anth_emissions_co(clock,stream_manager,mesh,CAMS_anth_emissions,anth_emissions)
!==================================================================================================================

!input arguments:
 type(mpas_pool_type),intent(in),pointer:: mesh
 type(mpas_pool_type),intent(in),pointer:: CAMS_anth_emissions
 type(mpas_Clock_type),intent(in),pointer:: clock

!inout arguments:
 type(MPAS_streamManager_type),intent(inout):: stream_manager
 type(mpas_pool_type),intent(inout),pointer:: anth_emissions

!local variables and arrays:
 type(mpas_time_type):: beforeTime,afterTime,currTime
 type(mpas_timeinterval_type):: beforeDelta,afterDelta,totalDelta

 character(len=StrKIND):: actualTimeStamp
 integer,pointer:: nCells,nVertLevels
 integer:: iCell
 real(kind=RKIND):: total_dt,before_dt,after_dt

 real(kind=RKIND),dimension(:),pointer:: anth_em

!CAMS anthropogenic emissions:
 real(kind=RKIND),dimension(:),pointer:: co_anth_agl,co_anth_ags,co_anth_awb,co_anth_ene,co_anth_fef, &
                                         co_anth_ind,co_anth_res,co_anth_shp,co_anth_slv,co_anth_sum, &
                                         co_anth_swd,co_anth_tnr,co_anth_tro

!gocart2G anthropogenic emissions:
 real(kind=RKIND),dimension(:),pointer:: co_anth_em

!------------------------------------------------------------------------------------------------------------------
 call mpas_log_write(' ')
 call mpas_log_write('--- enter subroutine init_anth_emissions_co:')


 call mpas_pool_get_dimension(mesh,'nCells',nCells)
 call mpas_log_write('    nCells      = $i',intArgs=(/nCells/))


 allocate(anth_em(nCells+1))


!--- CO anthropogenic emissions:
!    here, we assume that anthropogenic emissions from ships and aircrafts are not included. they do not need to
!    be interpolated to the initial time of the forecast and are set to zero. furthermore, we assume that surface
!    emissions are all non-energy related emissions and simply interpolated to layers below 100 meters.

 call mpas_pool_get_array(anth_emissions,'co_anth_em',co_anth_em)
 co_anth_em(:) = 0._RKIND


 call mpas_pool_get_array(CAMS_anth_emissions,'co_anth_agl',co_anth_agl)
 call mpas_pool_get_array(CAMS_anth_emissions,'co_anth_ags',co_anth_ags)
 call mpas_pool_get_array(CAMS_anth_emissions,'co_anth_awb',co_anth_awb)
 call mpas_pool_get_array(CAMS_anth_emissions,'co_anth_ene',co_anth_ene)
 call mpas_pool_get_array(CAMS_anth_emissions,'co_anth_fef',co_anth_fef)
 call mpas_pool_get_array(CAMS_anth_emissions,'co_anth_ind',co_anth_ind)
 call mpas_pool_get_array(CAMS_anth_emissions,'co_anth_res',co_anth_res)
 call mpas_pool_get_array(CAMS_anth_emissions,'co_anth_shp',co_anth_shp)
 call mpas_pool_get_array(CAMS_anth_emissions,'co_anth_slv',co_anth_slv)
 call mpas_pool_get_array(CAMS_anth_emissions,'co_anth_sum',co_anth_sum)
 call mpas_pool_get_array(CAMS_anth_emissions,'co_anth_swd',co_anth_swd)
 call mpas_pool_get_array(CAMS_anth_emissions,'co_anth_tnr',co_anth_tnr)
 call mpas_pool_get_array(CAMS_anth_emissions,'co_anth_tro',co_anth_tro)

 call mpas_stream_mgr_read(stream_manager,'anth_co_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp)
 call mpas_log_write('    latest time before is  '//trim(actualTimestamp))
 call mpas_set_time(beforeTime,dateTimeString=trim(actualTimestamp))


 anth_em(1:nCells) = co_anth_sum(1:nCells)


 call mpas_stream_mgr_read(stream_manager,'anth_co_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_EARLIEST_AFTER,actualWhen=actualTimestamp)
 call mpas_log_write('    earliest time after is '//trim(actualTimestamp))
 call mpas_set_time(afterTime,dateTimeString=trim(actualTimestamp))


!get current time and calculate time deltas between the times that were actually read and the current time.
!retrieve time deltas as real values:
 currTime = mpas_get_clock_time(clock,MPAS_NOW)
 totalDelta  = sub_t_t(afterTime,beforeTime)
 beforeDelta = sub_t_t(currTime,beforeTime)
 afterDelta  = sub_t_t(afterTime,currTime)

 call mpas_get_timeInterval(totalDelta ,dt=total_dt)
 call mpas_get_timeInterval(beforeDelta,dt=before_dt)
 call mpas_get_timeInterval(afterDelta , dt=after_dt)
 call mpas_log_write('    totalDelta  = $r',realArgs=(/total_dt/))
 call mpas_log_write('    beforeDelta = $r',realArgs=(/before_dt/))
 call mpas_log_write('    afterDelta  = $r',realArgs=(/after_dt/))


!interpolation of surface emissions to the current time:
 if(total_dt > 0.0_RKIND) then
    co_anth_em(:) = (after_dt/total_dt)*anth_em(:) + (before_dt/total_dt)*co_anth_sum(:)
! 20260615_rkumar_start
 else
    co_anth_em(:) = co_anth_sum(:)
! 20260615_rkumar_end
 endif


 deallocate(anth_em)


 call mpas_log_write('--- end subroutine init_anth_emissions_co.')

 end subroutine init_anth_emissions_co

!==================================================================================================================
 subroutine init_anth_emissions_iso(clock,stream_manager,mesh,CAMS_anth_emissions,anth_emissions)
!==================================================================================================================

!input arguments:
 type(mpas_pool_type),intent(in),pointer:: mesh
 type(mpas_pool_type),intent(in),pointer:: CAMS_anth_emissions
 type(mpas_Clock_type),intent(in),pointer:: clock

!inout arguments:
 type(MPAS_streamManager_type),intent(inout):: stream_manager
 type(mpas_pool_type),intent(inout),pointer:: anth_emissions

!local variables and arrays:
 type(mpas_time_type):: beforeTime,afterTime,currTime
 type(mpas_timeinterval_type):: beforeDelta,afterDelta,totalDelta

 character(len=StrKIND):: actualTimeStamp
 integer,pointer:: nCells,nVertLevels
 integer:: iCell
 real(kind=RKIND):: total_dt,before_dt,after_dt

 real(kind=RKIND),dimension(:),pointer:: anth_em

!CAMS anthropogenic emissions:
 real(kind=RKIND),dimension(:),pointer:: iso_anth_agl,iso_anth_ags,iso_anth_awb,iso_anth_ene,iso_anth_fef, &
                                         iso_anth_ind,iso_anth_res,iso_anth_shp,iso_anth_slv,iso_anth_sum, &
                                         iso_anth_swd,iso_anth_tnr,iso_anth_tro

!gocart2G anthropogenic emissions:
 real(kind=RKIND),dimension(:),pointer:: iso_anth_em

!------------------------------------------------------------------------------------------------------------------
 call mpas_log_write(' ')
 call mpas_log_write('--- enter subroutine init_anth_emissions_iso:')


 call mpas_pool_get_dimension(mesh,'nCells',nCells)
 call mpas_log_write('    nCells      = $i',intArgs=(/nCells/))


 allocate(anth_em(nCells+1))


!--- ISOPRENE anthropogenic emissions:
!    here, we assume that anthropogenic emissions from ships and aircrafts are not included. they do not need to
!    be interpolated to the initial time of the forecast and are set to zero. furthermore, we assume that surface
!    emissions are all non-energy related emissions and simply interpolated to layers below 100 meters.

 call mpas_pool_get_array(anth_emissions,'iso_anth_em',iso_anth_em)
 iso_anth_em(:) = 0._RKIND


 call mpas_pool_get_array(CAMS_anth_emissions,'iso_anth_agl',iso_anth_agl)
 call mpas_pool_get_array(CAMS_anth_emissions,'iso_anth_ags',iso_anth_ags)
 call mpas_pool_get_array(CAMS_anth_emissions,'iso_anth_awb',iso_anth_awb)
 call mpas_pool_get_array(CAMS_anth_emissions,'iso_anth_ene',iso_anth_ene)
 call mpas_pool_get_array(CAMS_anth_emissions,'iso_anth_fef',iso_anth_fef)
 call mpas_pool_get_array(CAMS_anth_emissions,'iso_anth_ind',iso_anth_ind)
 call mpas_pool_get_array(CAMS_anth_emissions,'iso_anth_res',iso_anth_res)
 call mpas_pool_get_array(CAMS_anth_emissions,'iso_anth_shp',iso_anth_shp)
 call mpas_pool_get_array(CAMS_anth_emissions,'iso_anth_slv',iso_anth_slv)
 call mpas_pool_get_array(CAMS_anth_emissions,'iso_anth_sum',iso_anth_sum)
 call mpas_pool_get_array(CAMS_anth_emissions,'iso_anth_swd',iso_anth_swd)
 call mpas_pool_get_array(CAMS_anth_emissions,'iso_anth_tnr',iso_anth_tnr)
 call mpas_pool_get_array(CAMS_anth_emissions,'iso_anth_tro',iso_anth_tro)

 call mpas_stream_mgr_read(stream_manager,'anth_iso_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp)
 call mpas_log_write('    latest time before is  '//trim(actualTimestamp))
 call mpas_set_time(beforeTime,dateTimeString=trim(actualTimestamp))


 anth_em(1:nCells) = iso_anth_sum(1:nCells)


 call mpas_stream_mgr_read(stream_manager,'anth_iso_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_EARLIEST_AFTER,actualWhen=actualTimestamp)
 call mpas_log_write('    earliest time after is '//trim(actualTimestamp))
 call mpas_set_time(afterTime,dateTimeString=trim(actualTimestamp))


!get current time and calculate time deltas between the times that were actually read and the current time.
!retrieve time deltas as real values:
 currTime = mpas_get_clock_time(clock,MPAS_NOW)
 totalDelta  = sub_t_t(afterTime,beforeTime)
 beforeDelta = sub_t_t(currTime,beforeTime)
 afterDelta  = sub_t_t(afterTime,currTime)

 call mpas_get_timeInterval(totalDelta ,dt=total_dt)
 call mpas_get_timeInterval(beforeDelta,dt=before_dt)
 call mpas_get_timeInterval(afterDelta , dt=after_dt)
 call mpas_log_write('    totalDelta  = $r',realArgs=(/total_dt/))
 call mpas_log_write('    beforeDelta = $r',realArgs=(/before_dt/))
 call mpas_log_write('    afterDelta  = $r',realArgs=(/after_dt/))


!interpolation of surface emissions to the current time:
 if(total_dt > 0.0_RKIND) then
    iso_anth_em(:) = (after_dt/total_dt)*anth_em(:) + (before_dt/total_dt)*iso_anth_sum(:)
! 20260615_rkumar_start
 else
    iso_anth_em(:) = iso_anth_sum(:)
! 20260615_rkumar_end
 endif

 deallocate(anth_em)


 call mpas_log_write('--- end subroutine init_anth_emissions_iso.')

 end subroutine init_anth_emissions_iso

!==================================================================================================================
 subroutine init_anth_emissions_mnt(clock,stream_manager,mesh,CAMS_anth_emissions,anth_emissions)
!==================================================================================================================

!input arguments:
 type(mpas_pool_type),intent(in),pointer:: mesh
 type(mpas_pool_type),intent(in),pointer:: CAMS_anth_emissions
 type(mpas_Clock_type),intent(in),pointer:: clock

!inout arguments:
 type(MPAS_streamManager_type),intent(inout):: stream_manager
 type(mpas_pool_type),intent(inout),pointer:: anth_emissions

!local variables and arrays:
 type(mpas_time_type):: beforeTime,afterTime,currTime
 type(mpas_timeinterval_type):: beforeDelta,afterDelta,totalDelta

 character(len=StrKIND):: actualTimeStamp
 integer,pointer:: nCells,nVertLevels
 integer:: iCell
 real(kind=RKIND):: total_dt,before_dt,after_dt

 real(kind=RKIND),dimension(:),pointer:: anth_em

!CAMS anthropogenic emissions:
 real(kind=RKIND),dimension(:),pointer:: mnt_anth_agl,mnt_anth_ags,mnt_anth_awb,mnt_anth_ene,mnt_anth_fef, &
                                         mnt_anth_ind,mnt_anth_res,mnt_anth_shp,mnt_anth_slv,mnt_anth_sum, &
                                         mnt_anth_swd,mnt_anth_tnr,mnt_anth_tro

!gocart2G anthropogenic emissions:
 real(kind=RKIND),dimension(:),pointer:: mnt_anth_em

!------------------------------------------------------------------------------------------------------------------
 call mpas_log_write(' ')
 call mpas_log_write('--- enter subroutine init_anth_emissions_mnt:')


 call mpas_pool_get_dimension(mesh,'nCells',nCells)
 call mpas_log_write('    nCells      = $i',intArgs=(/nCells/))


 allocate(anth_em(nCells+1))


!--- MONOTERPENES anthropogenic emissions:
!    here, we assume that anthropogenic emissions from ships and aircrafts are not included. they do not need to
!    be interpolated to the initial time of the forecast and are set to zero. furthermore, we assume that surface
!    emissions are all non-energy related emissions and simply interpolated to layers below 100 meters.

 call mpas_pool_get_array(anth_emissions,'mnt_anth_em',mnt_anth_em)
 mnt_anth_em(:) = 0._RKIND


 call mpas_pool_get_array(CAMS_anth_emissions,'mnt_anth_agl',mnt_anth_agl)
 call mpas_pool_get_array(CAMS_anth_emissions,'mnt_anth_ags',mnt_anth_ags)
 call mpas_pool_get_array(CAMS_anth_emissions,'mnt_anth_awb',mnt_anth_awb)
 call mpas_pool_get_array(CAMS_anth_emissions,'mnt_anth_ene',mnt_anth_ene)
 call mpas_pool_get_array(CAMS_anth_emissions,'mnt_anth_fef',mnt_anth_fef)
 call mpas_pool_get_array(CAMS_anth_emissions,'mnt_anth_ind',mnt_anth_ind)
 call mpas_pool_get_array(CAMS_anth_emissions,'mnt_anth_res',mnt_anth_res)
 call mpas_pool_get_array(CAMS_anth_emissions,'mnt_anth_shp',mnt_anth_shp)
 call mpas_pool_get_array(CAMS_anth_emissions,'mnt_anth_slv',mnt_anth_slv)
 call mpas_pool_get_array(CAMS_anth_emissions,'mnt_anth_sum',mnt_anth_sum)
 call mpas_pool_get_array(CAMS_anth_emissions,'mnt_anth_swd',mnt_anth_swd)
 call mpas_pool_get_array(CAMS_anth_emissions,'mnt_anth_tnr',mnt_anth_tnr)
 call mpas_pool_get_array(CAMS_anth_emissions,'mnt_anth_tro',mnt_anth_tro)

 call mpas_stream_mgr_read(stream_manager,'anth_mnt_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp)
 call mpas_log_write('    latest time before is  '//trim(actualTimestamp))
 call mpas_set_time(beforeTime,dateTimeString=trim(actualTimestamp))


 anth_em(1:nCells) = mnt_anth_sum(1:nCells)


 call mpas_stream_mgr_read(stream_manager,'anth_mnt_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_EARLIEST_AFTER,actualWhen=actualTimestamp)
 call mpas_log_write('    earliest time after is '//trim(actualTimestamp))
 call mpas_set_time(afterTime,dateTimeString=trim(actualTimestamp))


!get current time and calculate time deltas between the times that were actually read and the current time.
!retrieve time deltas as real values:
 currTime = mpas_get_clock_time(clock,MPAS_NOW)
 totalDelta  = sub_t_t(afterTime,beforeTime)
 beforeDelta = sub_t_t(currTime,beforeTime)
 afterDelta  = sub_t_t(afterTime,currTime)

 call mpas_get_timeInterval(totalDelta ,dt=total_dt)
 call mpas_get_timeInterval(beforeDelta,dt=before_dt)
 call mpas_get_timeInterval(afterDelta , dt=after_dt)
 call mpas_log_write('    totalDelta  = $r',realArgs=(/total_dt/))
 call mpas_log_write('    beforeDelta = $r',realArgs=(/before_dt/))
 call mpas_log_write('    afterDelta  = $r',realArgs=(/after_dt/))


!interpolation of surface emissions to the current time:
 if(total_dt > 0.0_RKIND) then
    mnt_anth_em(:) = (after_dt/total_dt)*anth_em(:) + (before_dt/total_dt)*mnt_anth_sum(:)
! 20260615_rkumar_start
 else
    mnt_anth_em(:) = mnt_anth_sum(:)
! 20260615_rkumar_end
 endif

 deallocate(anth_em)


 call mpas_log_write('--- end subroutine init_anth_emissions_mnt.')

 end subroutine init_anth_emissions_mnt

!==================================================================================================================
 subroutine init_biog_emissions(clock,stream_manager,mesh,CAMS_biog_emissions,biog_emissions)
!==================================================================================================================

!input arguments:
 type(mpas_pool_type),intent(in),pointer:: mesh
 type(mpas_pool_type),intent(inout),pointer:: CAMS_biog_emissions
 type(mpas_Clock_type),intent(in),pointer:: clock

!inout arguments:
 type(MPAS_streamManager_type),intent(inout):: stream_manager
 type(mpas_pool_type),intent(inout),pointer:: biog_emissions

!local variables and arrays:
 type(mpas_time_type):: beforeTime,afterTime,currTime
 type(mpas_timeinterval_type):: beforeDelta,afterDelta,totalDelta

 character(len=StrKIND):: actualTimeStamp
 integer,pointer:: nCells
 integer:: iCell
 real(kind=RKIND):: total_dt,before_dt,after_dt

 real(kind=RKIND),dimension(:),pointer:: biog_megan

!CAMS biogenic emissions:
 real(kind=RKIND),dimension(:),pointer:: co_biog_megan
 real(kind=RKIND),dimension(:),pointer:: iso_biog_megan
 real(kind=RKIND),dimension(:),pointer:: mnt_biog_megan
 real(kind=RKIND),dimension(:),pointer:: mnta_biog_megan
 real(kind=RKIND),dimension(:),pointer:: mntb_biog_megan

!gocart2G biogenic emissions:
 real(kind=RKIND),dimension(:),pointer:: co_biog_em
 real(kind=RKIND),dimension(:),pointer:: iso_biog_em
 real(kind=RKIND),dimension(:),pointer:: mnt_biog_em
 real(kind=RKIND),dimension(:),pointer:: mnta_biog_em
 real(kind=RKIND),dimension(:),pointer:: mntb_biog_em

!------------------------------------------------------------------------------------------------------------------
 call mpas_log_write(' ')
 call mpas_log_write('--- enter subroutine init_biog_emissions:')


 call mpas_pool_get_dimension(mesh,'nCells',nCells)
 call mpas_log_write('    nCells = $i',intArgs=(/nCells/))

 allocate(biog_megan(nCells+1))


!MEGAN biogenic emissions:
 call mpas_pool_get_array(biog_emissions,'co_biog_em'  ,co_biog_em  )
 call mpas_pool_get_array(biog_emissions,'iso_biog_em' ,iso_biog_em )
 call mpas_pool_get_array(biog_emissions,'mnt_biog_em' ,mnt_biog_em )
 call mpas_pool_get_array(biog_emissions,'mnta_biog_em',mnta_biog_em)
 call mpas_pool_get_array(biog_emissions,'mntb_biog_em',mntb_biog_em)
 co_biog_em(:)   = 0._RKIND
 iso_biog_em(:)  = 0._RKIND
 mnt_biog_em(:)  = 0._RKIND
 mnta_biog_em(:) = 0._RKIND
 mntb_biog_em(:) = 0._RKIND


 call mpas_pool_get_array(CAMS_biog_emissions,'co_biog_megan'  ,co_biog_megan  )
 call mpas_pool_get_array(CAMS_biog_emissions,'iso_biog_megan' ,iso_biog_megan )
 call mpas_pool_get_array(CAMS_biog_emissions,'mnt_biog_megan' ,mnt_biog_megan )
 call mpas_pool_get_array(CAMS_biog_emissions,'mnta_biog_megan',mnta_biog_megan)
 call mpas_pool_get_array(CAMS_biog_emissions,'mntb_biog_megan',mntb_biog_megan)


!biogenic emission of carbon monoxide:
 call mpas_stream_mgr_read(stream_manager,'biog_co_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp)
 call mpas_log_write('    latest time before is  '//trim(actualTimestamp))
 call mpas_set_time(beforeTime,dateTimeString=trim(actualTimestamp))

 biog_megan(1:nCells) = co_biog_megan(1:nCells)

 call mpas_stream_mgr_read(stream_manager,'biog_co_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_EARLIEST_AFTER,actualWhen=actualTimestamp)
 call mpas_log_write('    earliest time after is '//trim(actualTimestamp))
 call mpas_set_time(afterTime,dateTimeString=trim(actualTimestamp))


!get current time and calculate time deltas between the times that were actually read and the current time.
!retrieve time deltas as real values:
 currTime = mpas_get_clock_time(clock,MPAS_NOW)
 totalDelta  = sub_t_t(afterTime,beforeTime)
 beforeDelta = sub_t_t(currTime,beforeTime)
 afterDelta  = sub_t_t(afterTime,currTime)

 call mpas_get_timeInterval(totalDelta ,dt=total_dt)
 call mpas_get_timeInterval(beforeDelta,dt=before_dt)
 call mpas_get_timeInterval(afterDelta , dt=after_dt)
 call mpas_log_write('    totalDelta  = $r',realArgs=(/total_dt/))
 call mpas_log_write('    beforeDelta = $r',realArgs=(/before_dt/))
 call mpas_log_write('    afterDelta  = $r',realArgs=(/after_dt/))

!interpolation of black carbon biomass burning emissions to the current time:
 if(total_dt > 0.0_RKIND) then
    co_biog_em(:) = (after_dt/total_dt)*biog_megan(:) + (before_dt/total_dt)*co_biog_megan(:)
! 20260615_rkumar_start
 else
    co_biog_em(:) = co_biog_megan(:)
! 20260615_rkumar_end
 endif


!biogenic emission of isoprene:
 call mpas_stream_mgr_read(stream_manager,'biog_iso_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp)
 call mpas_log_write('    latest time before is  '//trim(actualTimestamp))
 call mpas_set_time(beforeTime,dateTimeString=trim(actualTimestamp))

 biog_megan(1:nCells) = iso_biog_megan(1:nCells)

 call mpas_stream_mgr_read(stream_manager,'biog_iso_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_EARLIEST_AFTER,actualWhen=actualTimestamp)
 call mpas_log_write('    earliest time after is '//trim(actualTimestamp))
 call mpas_set_time(afterTime,dateTimeString=trim(actualTimestamp))

!interpolation of black carbon biomass burning emissions to the current time:
 if(total_dt > 0.0_RKIND) then
    iso_biog_em(:) = (after_dt/total_dt)*biog_megan(:) + (before_dt/total_dt)*iso_biog_megan(:)
! 20260615_rkumar_start
 else
    iso_biog_em(:) = iso_biog_megan(:)
! 20260615_rkumar_end
 endif


!biogenic emission of monoterpenes:
 call mpas_stream_mgr_read(stream_manager,'biog_mnt_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp)
 call mpas_log_write('    latest time before is  '//trim(actualTimestamp))
 call mpas_set_time(beforeTime,dateTimeString=trim(actualTimestamp))

 biog_megan(1:nCells) = mnt_biog_megan(1:nCells)

 call mpas_stream_mgr_read(stream_manager,'biog_mnt_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_EARLIEST_AFTER,actualWhen=actualTimestamp)
 call mpas_log_write('    earliest time after is '//trim(actualTimestamp))
 call mpas_set_time(afterTime,dateTimeString=trim(actualTimestamp))

!interpolation of black carbon biomass burning emissions to the current time:
 if(total_dt > 0.0_RKIND) then
    mnt_biog_em(:) = (after_dt/total_dt)*biog_megan(:) + (before_dt/total_dt)*mnt_biog_megan(:)
! 20260615_rkumar_start
 else
    mnt_biog_em(:) = mnt_biog_megan(:)
! 20260615_rkumar_end
 endif


!biogenic emission of alpha-pinene:
 call mpas_stream_mgr_read(stream_manager,'biog_apinene_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp)
 call mpas_log_write('    latest time before is  '//trim(actualTimestamp))
 call mpas_set_time(beforeTime,dateTimeString=trim(actualTimestamp))

 biog_megan(1:nCells) = mnta_biog_megan(1:nCells)

 call mpas_stream_mgr_read(stream_manager,'biog_apinene_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_EARLIEST_AFTER,actualWhen=actualTimestamp)
 call mpas_log_write('    earliest time after is '//trim(actualTimestamp))
 call mpas_set_time(afterTime,dateTimeString=trim(actualTimestamp))

!interpolation of black carbon biomass burning emissions to the current time:
 if(total_dt > 0.0_RKIND) then
    mnta_biog_em(:) = (after_dt/total_dt)*biog_megan(:) + (before_dt/total_dt)*mnta_biog_megan(:)
! 20260615_rkumar_start
 else
    mnta_biog_em(:) = mnta_biog_megan(:)
! 20260615_rkumar_end
 endif


!biogenic emission of beta-pinene:
 call mpas_stream_mgr_read(stream_manager,'biog_bpinene_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp)
 call mpas_log_write('    latest time before is  '//trim(actualTimestamp))
 call mpas_set_time(beforeTime,dateTimeString=trim(actualTimestamp))

 biog_megan(1:nCells) = mntb_biog_megan(1:nCells)

 call mpas_stream_mgr_read(stream_manager,'biog_bpinene_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_EARLIEST_AFTER,actualWhen=actualTimestamp)
 call mpas_log_write('    earliest time after is '//trim(actualTimestamp))
 call mpas_set_time(afterTime,dateTimeString=trim(actualTimestamp))

!interpolation of black carbon biomass burning emissions to the current time:
 if(total_dt > 0.0_RKIND) then
    mntb_biog_em(:) = (after_dt/total_dt)*biog_megan(:) + (before_dt/total_dt)*mnta_biog_megan(:)
! 20260615_rkumar_start
 else
    mntb_biog_em(:) = mnta_biog_megan(:)
! 20260615_rkumar_end
 endif


 deallocate(biog_megan)


 call mpas_log_write('--- end subroutine init_biog_emissions.')

 end subroutine init_biog_emissions

!==================================================================================================================
 subroutine init_biomass_burning_emissions(clock,stream_manager,mesh,FINN_biob_emissions,biob_emissions)
!==================================================================================================================

!input arguments:
 type(mpas_pool_type),intent(in),pointer:: mesh
 type(mpas_pool_type),intent(in),pointer:: FINN_biob_emissions
 type(mpas_Clock_type),intent(in),pointer:: clock

!inout arguments:
 type(MPAS_streamManager_type),intent(inout):: stream_manager
 type(mpas_pool_type),intent(inout),pointer:: biob_emissions

!local variables and arrays:
 type(mpas_time_type):: beforeTime,afterTime,currTime
 type(mpas_timeinterval_type):: beforeDelta,afterDelta,totalDelta

 character(len=StrKIND):: actualTimeStamp
 integer:: iCell
 integer,pointer:: nCells
 real(kind=RKIND):: total_dt,before_dt,after_dt

 real(kind=RKIND),dimension(:),pointer:: biob_modis

!FINN biomass burning emissions:
 real(kind=RKIND),dimension(:),pointer:: bc_biob_modis
 real(kind=RKIND),dimension(:),pointer:: oc_biob_modis
 real(kind=RKIND),dimension(:),pointer:: nh3_biob_modis
 real(kind=RKIND),dimension(:),pointer:: so2_biob_modis
 real(kind=RKIND),dimension(:),pointer:: co_biob_modis
 real(kind=RKIND),dimension(:),pointer:: iso_biob_modis
 real(kind=RKIND),dimension(:),pointer:: mnt_biob_modis

!gocart2G biomass burning emissions:
 real(kind=RKIND),dimension(:),pointer:: bc_biob_em
 real(kind=RKIND),dimension(:),pointer:: oc_biob_em
 real(kind=RKIND),dimension(:),pointer:: ni_biob_em
 real(kind=RKIND),dimension(:),pointer:: su_biob_em
 real(kind=RKIND),dimension(:),pointer:: co_biob_em
 real(kind=RKIND),dimension(:),pointer:: iso_biob_em
 real(kind=RKIND),dimension(:),pointer:: mnt_biob_em

!------------------------------------------------------------------------------------------------------------------
 call mpas_log_write(' ')
 call mpas_log_write('--- enter subroutine init_biomass_burning_emissions:')


 call mpas_pool_get_dimension(mesh,'nCells',nCells)
 call mpas_log_write('    nCells = $i',intArgs=(/nCells/))


 allocate(biob_modis(nCells+1))


!--- FINN biomass burning emissions:
 call mpas_pool_get_array(biob_emissions,'bc_biob_em' ,bc_biob_em )
 call mpas_pool_get_array(biob_emissions,'oc_biob_em' ,oc_biob_em )
 call mpas_pool_get_array(biob_emissions,'ni_biob_em' ,ni_biob_em )
 call mpas_pool_get_array(biob_emissions,'su_biob_em' ,su_biob_em )
 call mpas_pool_get_array(biob_emissions,'co_biob_em' ,co_biob_em )
 call mpas_pool_get_array(biob_emissions,'iso_biob_em',iso_biob_em)
 call mpas_pool_get_array(biob_emissions,'mnt_biob_em',mnt_biob_em)
 bc_biob_em(:)  = 0._RKIND
 oc_biob_em(:)  = 0._RKIND
 ni_biob_em(:)  = 0._RKIND
 su_biob_em(:)  = 0._RKIND
 co_biob_em(:)  = 0._RKIND
 iso_biob_em(:) = 0._RKIND
 mnt_biob_em(:) = 0._RKIND


 call mpas_pool_get_array(FINN_biob_emissions,'bc_biob_modis' ,bc_biob_modis )
 call mpas_pool_get_array(FINN_biob_emissions,'oc_biob_modis' ,oc_biob_modis )
 call mpas_pool_get_array(FINN_biob_emissions,'nh3_biob_modis',nh3_biob_modis)
 call mpas_pool_get_array(FINN_biob_emissions,'so2_biob_modis',so2_biob_modis)
 call mpas_pool_get_array(FINN_biob_emissions,'co_biob_modis' ,co_biob_modis )
 call mpas_pool_get_array(FINN_biob_emissions,'iso_biob_modis',iso_biob_modis)
 call mpas_pool_get_array(FINN_biob_emissions,'mnt_biob_modis',mnt_biob_modis)


!biomass burning of black carbon:
 call mpas_stream_mgr_read(stream_manager,'biob_bc_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp)
 call mpas_log_write('    latest time before is  '//trim(actualTimestamp))
 call mpas_set_time(beforeTime,dateTimeString=trim(actualTimestamp))

 biob_modis(1:nCells) = bc_biob_modis(1:nCells)

 call mpas_stream_mgr_read(stream_manager,'biob_bc_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_EARLIEST_AFTER,actualWhen=actualTimestamp)
 call mpas_log_write('    earliest time after is '//trim(actualTimestamp))
 call mpas_set_time(afterTime,dateTimeString=trim(actualTimestamp))


!get current time and calculate time deltas between the times that were actually read and the current time.
!retrieve time deltas as real values:
 currTime = mpas_get_clock_time(clock,MPAS_NOW)
 totalDelta  = sub_t_t(afterTime,beforeTime)
 beforeDelta = sub_t_t(currTime,beforeTime)
 afterDelta  = sub_t_t(afterTime,currTime)

 call mpas_get_timeInterval(totalDelta ,dt=total_dt)
 call mpas_get_timeInterval(beforeDelta,dt=before_dt)
 call mpas_get_timeInterval(afterDelta , dt=after_dt)
 call mpas_log_write('    totalDelta  = $r',realArgs=(/total_dt/))
 call mpas_log_write('    beforeDelta = $r',realArgs=(/before_dt/))
 call mpas_log_write('    afterDelta  = $r',realArgs=(/after_dt/))

!interpolation of black carbon biomass burning emissions to the current time:
 if(total_dt > 0.0_RKIND) then
    bc_biob_em(:) = (after_dt/total_dt)*biob_modis(:) + (before_dt/total_dt)*bc_biob_modis(:)
 else 
    call mpas_log_write('--- sets bc_biob_em(:) = biob_modis(:)')
    bc_biob_em(:) = biob_modis(:) ! 20250119_jpereira_bugfix_start
 endif
 ! 20250119_jpereira_bugfix_end


!biomass burning of organic carbon:
 call mpas_stream_mgr_read(stream_manager,'biob_oc_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp)
 call mpas_set_time(beforeTime,dateTimeString=trim(actualTimestamp))

 biob_modis(1:nCells) = oc_biob_modis(1:nCells)

 call mpas_stream_mgr_read(stream_manager,'biob_oc_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_EARLIEST_AFTER,actualWhen=actualTimestamp)
 call mpas_set_time(afterTime,dateTimeString=trim(actualTimestamp))

!interpolation of organic carbon biomass burning emissions to the current time:
 if(total_dt > 0.0_RKIND) then
    oc_biob_em(:) = (after_dt/total_dt)*biob_modis(:) + (before_dt/total_dt)*oc_biob_modis(:)
 else
    call mpas_log_write('--- sets oc_biob_em(:) = biob_modis(:)')
    oc_biob_em(:) = biob_modis(:) ! 20250119_jpereira_bugfix_start
 endif
 ! 20250119_jpereira_bugfix_end


!biomass burning of nitrate:
 call mpas_stream_mgr_read(stream_manager,'biob_ni_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp)
 call mpas_set_time(beforeTime,dateTimeString=trim(actualTimestamp))

 biob_modis(1:nCells) = nh3_biob_modis(1:nCells)

 call mpas_stream_mgr_read(stream_manager,'biob_ni_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_EARLIEST_AFTER,actualWhen=actualTimestamp)
 call mpas_set_time(afterTime,dateTimeString=trim(actualTimestamp))

!interpolation of nitrate biomass burning emissions to the current time:
 if(total_dt > 0.0_RKIND) then
    ni_biob_em(:) = (after_dt/total_dt)*biob_modis(:) + (before_dt/total_dt)*nh3_biob_modis(:)
 else
    call mpas_log_write('--- sets ni_biob_em(:) = biob_modis(:)')
    ni_biob_em(:) = biob_modis(:) ! 20250119_jpereira_bugfix_start
 endif
 ! 20250119_jpereira_bugfix_end


!biomass burning of sulphur dioxide:
 call mpas_stream_mgr_read(stream_manager,'biob_su_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp)
 call mpas_set_time(beforeTime,dateTimeString=trim(actualTimestamp))

 biob_modis(1:nCells) = so2_biob_modis(1:nCells)

 call mpas_stream_mgr_read(stream_manager,'biob_su_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_EARLIEST_AFTER,actualWhen=actualTimestamp)
 call mpas_set_time(afterTime,dateTimeString=trim(actualTimestamp))

!interpolation of sulphur dioxide biomass burning emissions to the current time:
 if(total_dt > 0.0_RKIND) then
    su_biob_em(:) = (after_dt/total_dt)*biob_modis(:) + (before_dt/total_dt)*so2_biob_modis(:)
 else
    call mpas_log_write('--- sets su_biob_em(:) = biob_modis(:)')
    su_biob_em(:) = biob_modis(:) ! 20250119_jpereira_bugfix_start
 endif
 ! 20250119_jpereira_bugfix_end


!biomass burning of carbon monoxide:
 call mpas_stream_mgr_read(stream_manager,'biob_co_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp)
 call mpas_set_time(beforeTime,dateTimeString=trim(actualTimestamp))

 biob_modis(1:nCells) = co_biob_modis(1:nCells)

 call mpas_stream_mgr_read(stream_manager,'biob_co_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_EARLIEST_AFTER,actualWhen=actualTimestamp)
 call mpas_set_time(afterTime,dateTimeString=trim(actualTimestamp))

!interpolation of carbon monoxide biomass burning emissions to the current time:
 if(total_dt > 0.0_RKIND) then
    co_biob_em(:) = (after_dt/total_dt)*biob_modis(:) + (before_dt/total_dt)*co_biob_modis(:)
 else
    call mpas_log_write('--- sets co_biob_em(:) = biob_modis(:)')
    co_biob_em(:) = biob_modis(:) ! 20250119_jpereira_bugfix_start
 endif
 ! 20250119_jpereira_bugfix_end


!biomass burning of isoprene:
 call mpas_stream_mgr_read(stream_manager,'biob_iso_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp)
 call mpas_set_time(beforeTime,dateTimeString=trim(actualTimestamp))

 biob_modis(1:nCells) = iso_biob_modis(1:nCells)

 call mpas_stream_mgr_read(stream_manager,'biob_iso_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_EARLIEST_AFTER,actualWhen=actualTimestamp)
 call mpas_set_time(afterTime,dateTimeString=trim(actualTimestamp))

!interpolation of isoprene biomass burning emissions to the current time:
 if(total_dt > 0.0_RKIND) then
    iso_biob_em(:) = (after_dt/total_dt)*biob_modis(:) + (before_dt/total_dt)*iso_biob_modis(:)
 else
    call mpas_log_write('--- sets iso_biob_em(:) = biob_modis(:)')
    iso_biob_em(:) = biob_modis(:) ! 20250119_jpereira_bugfix_start
 endif
 ! 20250119_jpereira_bugfix_end



!biomass burning of monoterpenes:
 call mpas_stream_mgr_read(stream_manager,'biob_mnt_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp)
 call mpas_set_time(beforeTime,dateTimeString=trim(actualTimestamp))

 biob_modis(1:nCells) = mnt_biob_modis(1:nCells)

 call mpas_stream_mgr_read(stream_manager,'biob_mnt_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_EARLIEST_AFTER,actualWhen=actualTimestamp)
 call mpas_set_time(afterTime,dateTimeString=trim(actualTimestamp))

!interpolation of monoterpenes biomass burning emissions to the current time:
 if(total_dt > 0.0_RKIND) then
    mnt_biob_em(:) = (after_dt/total_dt)*biob_modis(:) + (before_dt/total_dt)*mnt_biob_modis(:)
 else
    call mpas_log_write('--- sets mnt_biob_em(:) = biob_modis(:)')
    mnt_biob_em(:) = biob_modis(:) ! 20250119_jpereira_bugfix_start
 endif
 ! 20250119_jpereira_bugfix_end


 !RELACS/FINN gas-phase species (one stream, all species):
 call interp_biob_relacs(clock,stream_manager,nCells,FINN_biob_emissions,biob_emissions)

 deallocate(biob_modis)


 call mpas_log_write('--- end subroutine init_biomass_burning_emissions.')

 end subroutine init_biomass_burning_emissions

!==================================================================================================================
 subroutine interp_biob_relacs(clock,stream_manager,nCells,FINN_biob_emissions,biob_emissions)
!==================================================================================================================
!reads the RELACS/FINN gas-phase biomass burning emissions from stream 'biob_relacs_emissions' at the latest
!time before and the earliest time after the current time, and interpolates them linearly to the current time.
!all species live in the same file, so the stream is read only twice. units are kept in molecules/cm2/s.
 use mpas_derived_types,only: MPAS_LOG_WARN

!input arguments:
 type(mpas_Clock_type),intent(in):: clock
 integer,intent(in):: nCells
 type(mpas_pool_type),intent(in),pointer:: FINN_biob_emissions

!inout arguments:
 type(MPAS_streamManager_type),intent(inout):: stream_manager
 type(mpas_pool_type),intent(inout),pointer:: biob_emissions

!local variables and arrays:
 integer,parameter:: nspc = 13
 character(len=4),dimension(nspc),parameter:: spc = (/'no2 ','no  ','ch4 ','eth ','alka','alke','bio ', &
                                                      'aro ','hcho','ald ','ket ','ora1','ora2'/)

 type(mpas_time_type):: beforeTime,afterTime,currTime
 type(mpas_timeinterval_type):: beforeDelta,afterDelta,totalDelta
 character(len=StrKIND):: actualTimeStamp
 integer:: n,ierr_before,ierr_after
 real(kind=RKIND):: total_dt,before_dt,after_dt,w_before,w_after
 real(kind=RKIND),dimension(:),pointer:: modis,em
 real(kind=RKIND),dimension(:,:),allocatable:: before

!------------------------------------------------------------------------------------------------------------------
 call mpas_log_write('--- enter subroutine interp_biob_relacs:')

 allocate(before(nCells,nspc))

!record before the current time:
 call mpas_stream_mgr_read(stream_manager,'biob_relacs_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_LATEST_BEFORE,actualWhen=actualTimestamp,ierr=ierr_before)
 call mpas_log_write('    latest time before is  '//trim(actualTimestamp))
 call mpas_set_time(beforeTime,dateTimeString=trim(actualTimestamp))

 do n = 1,nspc
    call mpas_pool_get_array(FINN_biob_emissions,trim(spc(n))//'_biob_modis',modis)
    before(1:nCells,n) = modis(1:nCells)
 enddo

!record after the current time (overwrites the FINN_biob_emissions arrays):
 call mpas_stream_mgr_read(stream_manager,'biob_relacs_emissions',rightNow=.true., &
                  whence=MPAS_STREAM_EARLIEST_AFTER,actualWhen=actualTimestamp,ierr=ierr_after)
 call mpas_log_write('    earliest time after is '//trim(actualTimestamp))
 call mpas_set_time(afterTime,dateTimeString=trim(actualTimestamp))

 if(ierr_before /= 0 .and. ierr_after /= 0) then
    call mpas_log_write('    stream biob_relacs_emissions could not be read: RELACS biomass burning '// &
                        'emissions are set to zero.',messageType=MPAS_LOG_WARN)
 endif

!time weights:
 currTime    = mpas_get_clock_time(clock,MPAS_NOW)
 totalDelta  = sub_t_t(afterTime,beforeTime)
 beforeDelta = sub_t_t(currTime,beforeTime)
 afterDelta  = sub_t_t(afterTime,currTime)
 call mpas_get_timeInterval(totalDelta ,dt=total_dt )
 call mpas_get_timeInterval(beforeDelta,dt=before_dt)
 call mpas_get_timeInterval(afterDelta ,dt=after_dt )

 if(ierr_before == 0 .and. ierr_after == 0 .and. total_dt > 0.0_RKIND) then
    w_before = after_dt/total_dt
    w_after  = before_dt/total_dt
 elseif(ierr_after /= 0) then
    !no record after the current time (end of file): keep the record before.
    w_before = 1.0_RKIND
    w_after  = 0.0_RKIND
 else
    !current time matches a record, or no record before the current time: use the record after.
    w_before = 0.0_RKIND
    w_after  = 1.0_RKIND
 endif
 call mpas_log_write('    w_before = $r  w_after = $r',realArgs=(/w_before,w_after/))

!interpolation to the current time:
 do n = 1,nspc
    call mpas_pool_get_array(FINN_biob_emissions,trim(spc(n))//'_biob_modis',modis)
    call mpas_pool_get_array(biob_emissions,trim(spc(n))//'_biob_em',em)
    em(:) = 0.0_RKIND
    em(1:nCells) = w_before*before(1:nCells,n) + w_after*modis(1:nCells)
 enddo

 deallocate(before)

 call mpas_log_write('--- end subroutine interp_biob_relacs.')

 end subroutine interp_biob_relacs

!==================================================================================================================
 end module mpas_chemistry_init_gocart2G_emissions
!==================================================================================================================

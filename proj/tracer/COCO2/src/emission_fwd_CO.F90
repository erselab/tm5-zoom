!###############################################################################
!
!  Emisisons for forward run.
!
!### macro's ###################################################################
!
#define TRACEBACK write (gol,'("in ",a," (",a,", line",i5,")")') rname, __FILE__, __LINE__; call goErr
#define IF_NOTOK_RETURN(action) if (status/=0) then; TRACEBACK; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; TRACEBACK; action; return; end if
!
#include "tm5.inc"

module Emission_Fwd_CO

  use GO, only : gol, goErr, goPr

  use dims,       only : nregions
  use chem_param, only : d3_data

  implicit none

  ! --- in/out -----------------------------

  private

  ! public routines
  public :: Emission_Fwd_Init
  public :: Emission_Fwd_Apply
  public :: Emission_Fwd_Done
  public :: Emission_Fwd_After_Read
  public :: fill_fvert

  ! public variables
  public :: fvert_nmvoc, fvert_tot, fvert_rest


  ! --- types ------------------------------


  ! --- const ------------------------------

  character(len=*), parameter        :: mname = 'Emission_Fwd_CO'

  ! --- var ------------------------------

!  type(fvert_data), dimension(nregions), target :: fvert
  type(d3_data), dimension(nregions), target :: fvert_nmvoc
  type(d3_data), dimension(nregions), target :: fvert_tot
  type(d3_data), dimension(nregions), target :: fvert_rest

  ! timers:
  integer             ::  itim_emission

contains


  ! ====================================================================


  ! allocate arrays for forward run

  subroutine Emission_Fwd_Init( status )

    ! --- modules ------------------------------

    use GO,                 only : GO_Timer_Def, ReadRc
    use dims,               only : nregions, im, jm, lm
    use grid,               only : fill3D
    use global_data,        only : rcf
    use read_fvert,         only : profile_choice, fvert_store_gph
    use read_nmvoc,         only : NMHC_choice, nmhc_contains_ch4

    ! --- in/out ----------------------------------------------

    integer, intent(out)             :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'/Emission_Fwd_Init'

    !--- local ------------------------------------------------

    integer                           ::  region, i, j
    integer                           ::  imr, jmr, nc_id, group_id
    character(len=100)                ::  fvert_inputdir, fvert_bb_filename
    character(len=300)                ::  fvert_fname
    real(8), allocatable              ::  fvert_dum_3d(:,:,:), fvert_dum_4d(:,:,:,:)
    real                              ::  sumf, summax, summin
    logical                           ::  file_exist
    integer, allocatable              ::  nt(:)


    !--- begin ------------------------------------------------

    ! allocate variables for the vertical emissions and CO production from CH4
    ! allocate memory for fvert/fvert_nmvoc & ch4_daily
    do region = 1, nregions
       if (.not. allocated(fvert_tot  (region)%d3) ) allocate( fvert_tot  (region)%d3( im(region), jm(region), lm(region) ) )
       if (.not. allocated(fvert_rest (region)%d3) ) allocate( fvert_rest (region)%d3( im(region), jm(region), lm(region) ) )
    end do

    call ReadRc( rcF, 'CO.bb.injection.profile.choice', profile_choice, status)
    IF_NOTOK_RETURN(status=1)

    call ReadRc( rcF, 'CO.bb.store.gph.profile', fvert_store_gph, status, default=.false.)
    IF_ERROR_RETURN(status=1)

    call ReadRc( rcF, 'CO.NMVOC.production.choice', NMHC_choice, status)
    IF_NOTOK_RETURN(status=1)

    call ReadRc( rcF, 'CO.NMVOC.contains.CH4', nmhc_contains_ch4, status, default=.false.)
    IF_ERROR_RETURN(status=1)

    ! ok
    status = 0

  end subroutine Emission_Fwd_Init

  subroutine Emission_Fwd_After_Read ( status )

    ! This routine is called from trace_after_read, which is called by both tracer and adj_tracer.
    ! Thus, there is no separate Emission_Adj_After_Read. This routine fills in fvert_nmvoc,
    ! fvert_tot and fvert_rest.
    ! --- modules ------------------------------

    use dims,               only : nregions, im, jm, lm, newmonth, newday, newsrun, itau, revert, idate, ndyn
    use grid,               only : fill3D
    use Go,                 only : ReadRc
    use global_data,        only : rcf
    use meteodata,          only : pclim_dat
    use tm5_geometry,       only : levi, lli, lli_1x1
    use datetime,           only : tau2date, date2tau
    use grid_type_ll,       only : TllGridInfo, Init
    use read_fvert,         only : read_injection_profile, write_injection_profile, fvert_from_file, profile_choice
    use read_fvert,         only : profile_IS4FIRES_daynight, profile_IS4FIRES_mean, profile_Hooghiemstra, profile_Surface
    use read_nmvoc,         only : read_NMHC_profile, write_NMHC_profile, nmhc_from_file
    use file_netcdf


    ! --- in/out ----------------------------------------------

    integer, intent(out)             :: status

    ! --- const -----------------------------------------------

    character(len=*), parameter      :: rname = mname//'/Emission_Fwd_After_Read'

    ! --- vars ------------------------------------------------

    real                              ::  sumf, summax, summin
    integer                           ::  imr, jmr, nc_id, group_id, region, i,j
    integer                           ::  idater(6), read_time(6)
    character(len=256)                ::  fvert_inputdir, fvert_nmvoc_filename , fvert_tot_filename, fvert_rest_filename
    character(len=256)                ::  fvert_fname
    real(8), allocatable              ::  fvert_dum_3d(:,:,:), fvert_dum_4d(:,:,:,:)
    logical                           ::  file_exist, new_fvert
    type(TllGridInfo)                 ::  fvert_lli
    real                              ::  fvert_dlon, fvert_dlat, fvert_sum
    real, allocatable                 ::  dummy_fvert(:,:,:)

    ! Should we read in the vertical injection profiles for biomass burning for this day?
    ! Some vertical profiles need to be read every day, others just once during a run, so we need to distinguish
    select case (profile_choice)
        case (profile_IS4FIRES_mean, profile_IS4FIRES_daynight)
            new_fvert = newday .or. newsrun
        case (profile_Hooghiemstra, profile_Surface)
            new_fvert = newsrun
        case default
            new_fvert = .false.
    end select

    if (new_fvert) then
       ! Should we write out previous day's profiles first?
       if (.not. newsrun) then
          if (.not. fvert_from_file) then
            call tau2date(itau - revert * ndyn/4, read_time)
            call write_injection_profile(read_time(1), read_time(2), read_time(3), status)
            IF_NOTOK_RETURN(status=1)
          end if
       end if

       call tau2date(itau + revert * ndyn/4, read_time)
       call read_injection_profile(read_time(1), read_time(2), read_time(3), status)
       IF_NOTOK_RETURN(status=1)
    end if

    ! Should we read in the vertical injection profiles for NMHC --> CO for this month?
    if (newmonth .or. newsrun) then
        ! Should we write out the previous day's 'month's profiles first?
        if (.not. newsrun) then
            if (.not. nmhc_from_file) then
                call tau2date(itau - revert * ndyn/4, read_time)
                call write_NMHC_profile(read_time(1), read_time(2), status)
                IF_NOTOK_RETURN(status=1)
            end if
        end if

        call tau2date(itau + revert * ndyn/4, read_time)
        call read_NMHC_profile(read_time(1), read_time(2), status)
        IF_NOTOK_RETURN(status=1)
    end if

    if (newmonth) then
       call ReadRc( rcf, 'fvert.inputdir', fvert_inputdir , status)
       IF_NOTOK_RETURN(status=1)
!       call ReadRc( rcf, 'fvert.nmvoc', fvert_nmvoc_filename , status)
!       IF_NOTOK_RETURN(status=1)
       call ReadRc( rcf, 'fvert.total', fvert_tot_filename , status)
       IF_NOTOK_RETURN(status=1)
       call ReadRc( rcf, 'fvert.rest', fvert_rest_filename , status)
       IF_NOTOK_RETURN(status=1)

       ! =================NMVOC==================
!       write(fvert_fname,'(a,a1,a)') trim(fvert_inputdir),'/',trim(fvert_nmvoc_filename)
!       inquire(file=trim(fvert_fname),exist=file_exist)
!       if (.not.file_exist) then
!          write(gol, *) trim(fvert_fname), ' File not found' ; call GoErr
!          status = 1
!          IF_NOTOK_RETURN(status=1)
!       endif
!       nc_id = nc_open(trim(fvert_fname),'r',status)
!       IF_NOTOK_RETURN(status=1)
!       fvert_dum_4d = nc_read_var(nc_id, 'fvert')
!       ! SBi
!       ! allocate(fvert_dum_3d(im(1),jm(1),lm(1)))
!       ! The above allocate only works if the coarsest region is 6x4
!       ! Better to allocate with the shape of the input array
!       fvert_dlon = 360.0/size(fvert_dum_4d, 1)
!       fvert_dlat = 180.0/size(fvert_dum_4d, 2)
!       call Init(fvert_lli, -180.0+0.5*fvert_dlon, fvert_dlon, size(fvert_dum_4d, 1), &
!          -90.0+0.5*fvert_dlat, fvert_dlat, size(fvert_dum_4d, 2), status)
!       IF_NOTOK_RETURN(status=1)
!       allocate(fvert_dum_3d(size(fvert_dum_4d, 1), size(fvert_dum_4d, 2), size(fvert_dum_4d, 3)))
!       ! SBf
!       if ( revert == 1 ) then
!              ! Note: in Python the field was written with dimensions 12,25,45,60,
!              ! it is read in in Fortran with dimensions reversed: 60,45,25,12...
!          fvert_dum_3d(:,:,:) = fvert_dum_4d(:,:,:,idate(2))
!          write(gol,"('Read fvert_nmvoc for month ',i2.2,' successfully...')") idate(2); call goPr
!       else
!          call tau2date(itau-3*3600, idater)
!          write(gol,"('Get fvert_nmvoc for month ',i2.2)") idater(2); call goPr
!          fvert_dum_3d = fvert_dum_4d(:,:,:,idater(2))
!       end if
!       deallocate(fvert_dum_4d)
!       call nc_close(nc_id)

       ! Now redistribute over the regions...
!       do region = 1, nregions
!          imr = im(region) ; jmr = jm(region)
!          ! SBi
!          ! The code below works if all the grids are commensurate with a global 6x4 grid. This is not true, e.g., for
!          ! nam100x100, because the latitude boundaries, 20N and 64N, are not on present as grid cell edges on global 6x4.
!          ! So we try the regular Fill3D, and if that fails, we first fill a global 1x1 grid, then use that to fill the
!          ! target grid. This is Maarten's suggesiton, btw. Furthermore, fvert is supposed to sum up to 1 vertically, and after
!          ! re-gridding we should check and enforce that. Note that all this will work if and only if the input fvert was
!          ! produced on the same vertical grid as the model. Otherwise, we are lost, lost, lost...
!          call Fill3D( lli(region), levi, 'n', p_clim(region)%surf, &
!              fvert_nmvoc(region)%d3, fvert_lli, levi, fvert_dum_3d , 'mass-aver', status )
!          if (status > 0) then
!            ! Regridding fvert failed, possibly because the region boundaries do not fall on 6x4 edges
!            ! First, re-grid to 1x1
!            write(*,'("Direct regridding of fvert_nmvoc to region ", i1, " did not work, going via global 1x1")') region
!            allocate(dummy_fvert(360,180,lm(region)))
!            call Fill3D(lli_1x1, levi, 'n', p_clim1x1, dummy_fvert, fvert_lli, levi, fvert_dum_3d, 'mass-aver', status)
!            IF_NOTOK_RETURN(status=1)
!            ! Now, re-grid to the region
!            call Fill3D(lli(region), levi, 'n', p_clim(region)%surf, fvert_nmvoc(region)%d3, lli_1x1, levi, dummy_fvert, 'mass-aver', status)
!            IF_NOTOK_RETURN(status=1)
!            deallocate(dummy_fvert)
!          end if
!          ! Make sure vertical sum is 1
!          do i = 1, imr
!            do j = 1, jmr
!                fvert_sum = sum(fvert_nmvoc(region)%d3(i,j,:))
!                if (fvert_sum < 0.1) then
!                    fvert_nmvoc(region)%d3(i,j,:) = 0.0
!                    fvert_nmvoc(region)%d3(i,j,1) = 1.0
!                else
!                    fvert_nmvoc(region)%d3(i,j,:) = fvert_nmvoc(region)%d3(i,j,:)/fvert_sum
!                end if
!            end do
!          end do
          ! SBf
!          summax = -999.9
!          summin = +999.9
!          do j=1, jmr
!             do i=1, imr
!                sumf = sum(fvert_nmvoc(region)%d3(i,j,:))
!                if (sumf < 0.1) then     ! no valid data (and emissions): set to 1 for security
!                   fvert_nmvoc(region)%d3(i,j,1) = 1.0
!                   fvert_nmvoc(region)%d3(i,j,2:) = 0.0
!                   sumf = 1.0
!                endif
!                if (sumf > summax) summax = sumf
!                if (sumf < summin) summin = sumf
!                fvert_nmvoc(region)%d3(i,j,:) = fvert_nmvoc(region)%d3(i,j,:)/sumf
!             end do
!          end do
!          write(gol,*) 'Region:', region, 'max and min sum of fvert NMVOC before scaling:', summax, summin; call goPr
!       end do
!       deallocate(fvert_dum_3d)

       ! =================TOT==================
       write(fvert_fname,'(a,a1,a)') trim(fvert_inputdir),'/',trim(fvert_tot_filename)
       inquire(file=trim(fvert_fname),exist=file_exist)
       if (.not.file_exist) then
          write(gol, *) trim(fvert_fname), ' File not found' ; call GoErr
          status = 1
          IF_NOTOK_RETURN(status=1)
       endif
       nc_id = nc_open(trim(fvert_fname),'r',status)
       IF_NOTOK_RETURN(status=1)
       fvert_dum_4d = nc_read_var(nc_id, 'fvert')
       allocate(fvert_dum_3d(360,180,lm(1)))
       if ( revert == 1 ) then
              ! Note: in Python the field was written with dimensions 12,25,45,60,
              ! it is read in in Fortran with dimensions reversed: 60,45,25,12...
          fvert_dum_3d(:,:,:) = fvert_dum_4d(:,:,:,idate(2))
          write(gol,"('Read fvert_tot for month ',i2.2,' successfully...')") idate(2); call goPr
       else
          call tau2date(itau-3*3600, idater)
          write(gol,"('Get fvert_tot for month ',i2.2)") idater(2); call goPr
          fvert_dum_3d = fvert_dum_4d(:,:,:,idater(2))
       end if
       deallocate(fvert_dum_4d)
       call nc_close(nc_id)

       do region = 1, nregions
          imr = im(region) ; jmr = jm(region)
          write(gol,'("Converting fvert_tot from 1x1 to zoom region ", i1)') region; call goPr
          call Fill3D( lli(region), levi, 'n', pclim_dat(region)%data(:,:,1), &
              fvert_tot(region)%d3, lli_1x1, levi,fvert_dum_3d , 'mass-aver', status )
          IF_NOTOK_RETURN(status=1)

          summax = -999.9
          summin = +999.9
          do j=1, jmr
             do i=1, imr
                sumf = sum(fvert_tot(region)%d3(i,j,:))
                if (sumf < 0.1) then     ! no valid data (and emissions): set to 1 for security
                   fvert_tot(region)%d3(i,j,1) = 1.0
                   fvert_tot(region)%d3(i,j,2:) = 0.0
                   sumf = 1.0
                endif
                if (sumf > summax) summax = sumf
                if (sumf < summin) summin = sumf
                fvert_tot(region)%d3(i,j,:) = fvert_tot(region)%d3(i,j,:)/sumf
             end do
          end do
          !write(gol,'("Region ", i1, ": max and min sum of fvert total before scaling: ", es20.12, ", ", es20.12)') &
            !region, summax, summin; call goPr
       end do
       deallocate(fvert_dum_3d)

       ! =================REST==================
       write(fvert_fname,'(a,a1,a)') trim(fvert_inputdir),'/',trim(fvert_rest_filename)
       inquire(file=trim(fvert_fname),exist=file_exist)
       if (.not.file_exist) then
          write(gol, *) trim(fvert_fname), ' File not found' ; call GoErr
          status = 1
          IF_NOTOK_RETURN(status=1)
       endif
       nc_id = nc_open(trim(fvert_fname),'r',status)
       IF_NOTOK_RETURN(status=1)
       fvert_dum_4d = nc_read_var(nc_id, 'fvert')
       allocate(fvert_dum_3d(360,180,lm(1)))
       if ( revert == 1 ) then
              ! Note: in Python the field was written with dimensions 12,25,45,60,
              ! it is read in in Fortran with dimensions reversed: 60,45,25,12...
          fvert_dum_3d(:,:,:) = fvert_dum_4d(:,:,:,idate(2))
          write(gol,"('Read fvert_rest for month ',i2.2,' successfully...')") idate(2); call goPr
       else
          call tau2date(itau-3*3600, idater)
          write(gol,"('Get fvert_rest for month ',i2.2)") idater(2); call goPr
          fvert_dum_3d = fvert_dum_4d(:,:,:,idater(2))
       end if
       deallocate(fvert_dum_4d)
       call nc_close(nc_id)

       do region = 1, nregions
          imr = im(region) ; jmr = jm(region)
          write(gol,*) 'convert fvert total from 1x1 to zoom regions'; call  goPr
          call Fill3D( lli(region), levi, 'n', pclim_dat(region)%data(:,:,1), &
              fvert_rest(region)%d3, lli_1x1, levi,fvert_dum_3d , 'mass-aver', status )
          IF_NOTOK_RETURN(status=1)

          summax = -999.9
          summin = +999.9
          do j=1, jmr
             do i=1, imr
                sumf = sum(fvert_tot(region)%d3(i,j,:))
                if (sumf < 0.1) then     ! no valid data (and emissions): set to 1 for security
                   fvert_rest(region)%d3(i,j,1) = 1.0
                   fvert_rest(region)%d3(i,j,2:) = 0.0
                   sumf = 1.0
                endif
                if (sumf > summax) summax = sumf
                if (sumf < summin) summin = sumf
                fvert_rest(region)%d3(i,j,:) = fvert_rest(region)%d3(i,j,:)/sumf
             end do
          end do
          !write(gol,*) 'Region:', region, 'max and min sum of fvert rest before scaling:', summax, summin; call goPr
       end do
       deallocate(fvert_dum_3d)
    endif ! newmonth

    ! ok
    status = 0

  end subroutine Emission_Fwd_After_Read


  ! ***

  subroutine Emission_Fwd_Done( status )

    ! --- modules ---------------------------------------------
    use dims         , only : nregions, itaue, ndyn, revert
    use read_fvert   , only : fvert_from_file, write_injection_profile
    use datetime     , only : tau2date
    use read_nmvoc   , only : nmhc_from_file, write_NMHC_profile

    ! --- in/out ----------------------------------------------

    integer, intent(out)             :: status

    ! --- const -----------------------------------------------

    character(len=*), parameter      :: rname = mname//'/Emission_Fwd_Done'

    !--- local ------------------------------------------------

    integer                          :: i_cat, region, read_time(6)

    !--- begin ------------------------------------------------

    do region = 1, nregions
!       if (allocated ( fvert      (region)%d3 ) )    deallocate( fvert      (region)%d3 )
       if (allocated ( fvert_nmvoc(region)%d3 ) )    deallocate( fvert_nmvoc(region)%d3 )
       if (allocated ( fvert_tot  (region)%d3 ) )    deallocate( fvert_tot  (region)%d3 )
       if (allocated ( fvert_rest  (region)%d3 ) )   deallocate( fvert_rest (region)%d3 )
    end do

    ! Store the last fvert field, during a forward run
    if ((.not. fvert_from_file) .and. (revert == 1)) then
        call tau2date(itaue - ndyn/4, read_time)
        call write_injection_profile(read_time(1), read_time(2), read_time(3), status)
        IF_NOTOK_RETURN(status=1)
    end if

    if ((.not. nmhc_from_file) .and. (revert == 1)) then
        call tau2date(itaue - ndyn/4, read_time)
        call write_NMHC_profile(read_time(1), read_time(2), status)
        IF_NOTOK_RETURN(status=1)
    end if

    ! ok
    status = 0

  end subroutine Emission_Fwd_Done

  ! ***

  !---------------------------------------------------------
  ! o Apply emissions
  ! o Update budgets
  !
  ! Since the emission is always applied before chemistry is done,
  ! we should read the OH field here, not in chemistry_apply.
  !---------------------------------------------------------

  subroutine Emission_Fwd_Apply( region, tr, status )

    ! --- modules ------------------------------

    use GO,                     only : NewDate
    use GO,                     only : Time_Profile_Index
    use Go,                     only : TDate, rTotal, operator(-), operator(/)
    use dims,                   only : nregions, tref
    use dims,                   only : im, jm, isr, ier, jsr, jer, lm
    use dims,                   only : itau, itaur, ndyn, ndyn_max, itaui
    use dims,                   only : adv_scheme
    use global_data,            only : mass_dat, region_dat !, meteo_dat
    use meteodata,              only : m_dat, temper_dat
    use datetime,               only : tau2date, get_num_days
    use Var4D_Data,             only : calc_NL
    use Emission_Data,          only : tracers_em_info
    use Emission_Data,          only : ref_emissions_apri
    use Emission_Read_PyShell,  only : read_dailycycle, close_dailycycle
#ifdef with_budgets
    use budget_global,          only : budget_time_profile
    use budget_global,          only : budg_dat, nzon_vg, apply_budget_global, budemig, sum_emission
#endif
    use chem_param,             only : xmair, xmco, ico
    use chem_param,             only : kCH4CO, A_CH4CO
    use read_OH_field,          only : OH_3d
    use read_CH4_field,         only : CH4_3d
    use dims,                   only : newday, newsrun, idate
    use read_fvert,             only : fvert, fvert_from_file
    use read_nmvoc,             only : fvert_nmhc, nmhc_contains_ch4
    ! variables for writing the 1x1 flux
    use user_output_flux1x1,    only : flux1x1_3d, write_flux1x1, calculate_flux1x1_indices, grid_translate_1x1

    ! --- in/out ----------------------------------------------

    integer, intent(in)              :: region
    type(TDate), intent(in)          :: tr(2)
    integer, intent(out)             :: status

    ! --- const -----------------------------------------------

    character(len=*), parameter      :: rname = mname//'/Emission_Fwd_Apply'

    !--- local ------------------------------------------------

    integer             ::  i, j, l
    integer, pointer    ::  zoomed(:,:)
    real, pointer       ::  m(:,:,:)
    real, pointer       ::  rm(:,:,:,:)
    real, pointer       ::  rzm(:,:,:,:)
    real, pointer       ::  em(:,:,:,:)
    real, pointer       ::  fvertp(:,:,:)
    real, pointer       ::  t(:,:,:)
    real, allocatable   ::  frac(:,:,:)
    real, allocatable   ::  emfac(:,:,:)
    real                ::  x, kr
    integer             ::  idater(6), i_period, i_cat, itemp, read_date(6)
    real                ::  dtime, temp
    integer             ::  is, ie, js, je, lmr
    integer             ::  year, month, day, i_fvert_bb, nmhc_ntime, nmhc_itime, nmhc_dtime
    integer             ::  i_period_budget
    integer             ::  nzone, nzone_v
    !real, allocatable   ::  tf_diurnal(:)
    real                ::  gmt, local_time, sum_emission_local
    real                ::  alpha(lm(1)), rxn_rate(lm(1))
    logical             ::  apply_dailycycle
    integer             ::  i_day, idate_mid(6), i_period_dcycle
    ! some variables for writing the 1x1 flux
    real                ::  weight, f_1x1
    integer             ::  flux1x1_tidx, i_1x1, j_1x1, il

    !--- begin ------------------------------------------------

    ! check whether to read new daily cycle file
    apply_dailycycle = tracers_em_info(region)%tracer(ico)%dailycycle%apply ! This T/F will come from an rc file, read in by emission_fwd/emission_fwd_setup

    if (apply_dailycycle) then
        ! I will not read in the dailycycle_type, because I will only support an additive cycle
        if (tracers_em_info(region)%tracer(ico)%dailycycle%dtype /= 1) then
            write(0, '("For the moment, and in the near forseeable future, CO will only support an additive daily cycle")')
            write(0, '("However, a daily cycle type of ", i2, " was specified")') tracers_em_info(region)%tracer(ico)%dailycycle%dtype
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if
        ! find out the day number
        i_day = get_num_days(itaui, itaur(region) + ndyn/4/tref(region))
        call tau2date(itaur(region) + ndyn/4/tref(region), idate_mid)
        if ( .not. tracers_em_info(region)%tracer(ico)%dailycycle%day_opened(i_day) ) then
            ! close_dailycycle only needs the date to write the emissions applied, in case verbose_debug_output is defined
            ! in that case, we should pass a date that's a little before itaur(region), otherwise the emission applied on day 1
            ! gets written to a file with a filename corresponding to day 2
            if ( .not. newsrun ) call close_dailycycle(region, ico)
            call read_dailycycle(i_day, idate_mid, region, ico, status)
            IF_NOTOK_RETURN(status=1)
        end if
    end if

    ! check ...
    select case ( trim(adv_scheme) )
      case ( 'slope' )
#ifndef slopes
        write (gol,'("adv_scheme `",a,"` while macro slopes not defined")') trim(adv_scheme); call goErr
        TRACEBACK; stop
#endif
      case default
        write (gol,'("adv_scheme `",a,"` not supported")') trim(adv_scheme); call goErr
        TRACEBACK; stop
    end select

    ! short:
    zoomed => region_dat(region)%zoomed
    m      => m_dat(region)%data
    rm     => mass_dat(region)%rm_t
    rzm    => mass_dat(region)%rzm_t
    t      => temper_dat(region)%data

    !em     => emissions(region)%surf   !  kg/cl/s or factor around 0.0 or 1.0

    ! storage:
    allocate( emfac      (im(region),jm(region),1) )
    allocate( frac       (im(region),jm(region),1) )

    ! timestep emissions
    dtime = abs(rTotal( tr(2) - tr(1), 'sec' ))

    ! convert time to 6 valued array:
    call tau2date( itau, idater )

    ! get period index for budgets:
#ifdef with_budgets
    if ( apply_budget_global ) then
      call Time_Profile_Index( budget_time_profile, NewDate(time6=idater), i_period_budget, status , at_left_side = .true. )
      IF_NOTOK_RETURN(status=1)
    end if
#endif

    ! Fill the vertical injection profile for biomass burning
    call tau2date(itaur(region)+ndyn/4/tref(region), read_date)
    i_fvert_bb = (read_date(4)*3600 + read_date(5)*60 + read_date(6))/ndyn_max + 1
    if (.not. fvert_from_file) then
        call fill_fvert(region, i_fvert_bb, status)
        IF_NOTOK_RETURN(status=1)
    end if

    ! Find the NMHC time step, because it may have a daily cycle
    nmhc_ntime = size(fvert_nmhc(region)%d4, 1)
    if (nmhc_ntime == 1) then
        nmhc_itime = 1
    else
        ! Every dtime_nmhc minutes, there is a new field
        nmhc_dtime = 1440/nmhc_ntime
        nmhc_itime = (read_date(4)*60 + read_date(5))/nmhc_dtime + 1
    end if

    status = 0

    ! Calculate some variables necessary for the 1x1 flux
    if (write_flux1x1) then
        call calculate_flux1x1_indices(tr, flux1x1_tidx, weight)
    end if

    ! ~ loop over categories:
    do i_cat = 1, tracers_em_info(region)%tracer(ico)%n_cat

      ! point to emission array:
      em     => ref_emissions_apri(region)%tracer(ico)%cat(i_cat)%field   !  kg/cl/s or factor around 0.0 or 1.0
      if (index(tracers_em_info(region)%tracer(ico)%cat(i_cat)%name,'natural') /= 0) then
!         fvertp => fvert_nmvoc(region)%d3
         fvertp => fvert_nmhc(region)%d4(nmhc_itime,:,:,:)
      else if (index(tracers_em_info(region)%tracer(ico)%cat(i_cat)%name,'biomass') /= 0) then
         fvertp => fvert(region)%d4(i_fvert_bb,:,:,:)
      else if (index(tracers_em_info(region)%tracer(ico)%cat(i_cat)%name,'total') /= 0) then
         fvertp => fvert_tot(region)%d3
      else if (index(tracers_em_info(region)%tracer(ico)%cat(i_cat)%name,'rest') /= 0) then
         fvertp => fvert_rest(region)%d3
      else
         if (associated(fvertp))  nullify(fvertp)
      end if

      ! get period index for emissions:
      call Time_Profile_Index( tracers_em_info(region)%tracer(ico)%cat(i_cat)%time_profile, NewDate(time6=idater), i_period, status, at_left_side=.true. )
      IF_NOTOK_RETURN(status=1)

      ! calculate the time step index for daily cycle, if it is to be applied
      apply_dailycycle = tracers_em_info(region)%tracer(ico)%dailycycle%cycle_cat(i_cat)%apply ! this is true only if the daily cycle file read in previously has a cycle for this category
      if (apply_dailycycle) i_period_dcycle = (idate_mid(4) * 3600 + idate_mid(5) * 60 + idate_mid(6)) / &
        tracers_em_info(region)%tracer(ico)%dailycycle%cycle_cat(i_cat)%dtime + 1 ! this is the time index within one day

      !
      ! The emission factor contains the release rate:
      !
      !  c(t+dt) = c(t) + emfac(t) dt
      !

      ! apply in-month profiles to a-priori emissions if necessary:
      ! ~ current time values:
      year  = idater(1)
      month = idater(2)
      day   = idater(3)

      ! em contains real emissions in kg/cl/s
      !   c(t+dt) = c(t) + em dt
      emfac = em(:,:,:,i_period)   ! kg/cl/s

      !
      ! Emission operator:
      !
      !  c(t+dt) = c(t) + emfac(t) dt
      !          ~ c(t) + em ew(t) dt     ! linearized
      !
      ! where:
      !   c   : tracer mass [kg cl-1]
      !   em  : emission field [kg cl-1 s-1]
      !   ew  : emission weight for a specific time [1]
      !   dt  : time step (s)
      !
      ! In matrix form:
      !
      !  [ c  ]   [ I  ew*dt ] [ c  ]
      !  [    ] = [          ] [    ]
      !  [ em ]   [ O    I   ] [ em ]
      !
      ! Adjoint:
      !
      !  [ c*  ]   [   I   O ] [ c*  ]
      !  [     ] = [         ] [     ]
      !  [ em* ]   [ ew*dt I ] [ em* ]
      !
      ! where:
      !   c*   : adjoint concentration 1/[kg cl-1]
      !   em*  : adjoint emission field 1/[kg cl-1 s-1]
      !
      ! which gives the adjoint operator:
      !
      !   em* =  c* ew dt  +  em*
      !
#ifdef with_budgets
      sum_emission_local = 0.0
#endif

      if (.not.associated(fvertp)) then

          !$omp parallel do private(i, j, x) &
          !$omp private(il, i_1x1, j_1x1, f_1x1) &
#ifdef with_budgets
          !$omp reduction ( + : sum_emission_local) private (nzone, nzone_v) &
#endif
          !$omp schedule(static)
          do i = isr(region), ier(region)
            do j = jsr(region), jer(region)

                if ( zoomed(i,j) /= region ) cycle

                if (apply_dailycycle) then

                    x = (emfac(i,j,1) + tracers_em_info(region)%tracer(ico)%dailycycle%cycle_cat(i_cat)%anomaly(i,j,i_period_dcycle)) * dtime

                else

                    !x = tf_diurnal(i)*emfac(i,j,1) * dtime   ! kg/cl/timestep
                    x = emfac(i,j,1) * dtime   ! kg/cl/timestep

                end if

                rm(i,j,1,ico)  = rm(i,j,1,ico)  + x

#ifdef slopes
                rzm(i,j,1,ico) = rzm(i,j,1,ico) - x
#endif

                ! 1x1 flux
                if (write_flux1x1) then
                    do il = 1, grid_translate_1x1(region)%cell(i,j)%N
                        i_1x1 = grid_translate_1x1(region)%cell(i,j)%ilist(il)
                        j_1x1 = grid_translate_1x1(region)%cell(i,j)%jlist(il)
                        f_1x1 = grid_translate_1x1(region)%cell(i,j)%frac(il)
                        flux1x1_3d%prod(i_1x1,j_1x1,1,flux1x1_tidx,ico) = flux1x1_3d%prod(i_1x1,j_1x1,1,flux1x1_tidx,ico) + &
                            f_1x1 * x
                    end do
                end if

                !=========
                ! budget
                !=========
#ifdef with_budgets
                if ( apply_budget_global ) then

                   !global budget
                   nzone = budg_dat(region)%nzong(i,j)
                   nzone_v = nzon_vg(1)

                   budemig(nzone,nzone_v,ico,i_period_budget) = budemig(nzone,nzone_v,ico,i_period_budget) + x ! [kg]
                   sum_emission_local = sum_emission_local + x  ! [kg]
                end if
#endif

             end do ! j
          end do ! i
          !$omp end parallel do

#ifdef with_budgets
          if ( apply_budget_global ) sum_emission(region,ico) = sum_emission(region,ico) + sum_emission_local
#endif

       else    ! biomass burning / NMVOC at altitude:
          !$omp parallel do schedule(guided) &
          !$omp shared( zoomed, region, emfac, dtime, fvertp, apply_dailycycle, tracers_em_info ) &
          !!$omp shared( tf_diurnal, zoomed, region, emfac, dtime, fvertp) &
          !$omp shared( rm, jsr, jer, isr, ier, lm, i_cat, i_period_dcycle ) &
#ifdef with_budgets
          !$omp shared( apply_budget_global, budg_dat, nzon_vg, budemig, i_period_budget)  &
          !$omp private (nzone, nzone_v) &
          !$omp reduction ( + : sum_emission_local) &
#endif
          !$omp private(il, i_1x1, j_1x1, f_1x1) &
          !$omp private(x, i,j,l )
          do l = 1, lm(region)
             do j = jsr(region), jer(region)
                do i = isr(region), ier(region)

                   if ( zoomed(i,j) /= region ) cycle

                   if (apply_dailycycle) then

                      x = (emfac(i,j,1) + tracers_em_info(region)%tracer(ico)%dailycycle%cycle_cat(i_cat)%anomaly(i,j,i_period_dcycle)) * dtime * fvertp(i,j,l)

                   else
                      !x = tf_diurnal(i) * emfac(i,j,1) * dtime * fvertp(i,j,l)
                      x = emfac(i,j,1) * dtime * fvertp(i,j,l)

                   end if

                   rm(i,j,l,ico)  = rm(i,j,l,ico) + x

                   ! 1x1 flux
                   if (write_flux1x1) then
                      do il = 1, grid_translate_1x1(region)%cell(i,j)%N
                         i_1x1 = grid_translate_1x1(region)%cell(i,j)%ilist(il)
                         j_1x1 = grid_translate_1x1(region)%cell(i,j)%jlist(il)
                         f_1x1 = grid_translate_1x1(region)%cell(i,j)%frac(il)
                         flux1x1_3d%prod(i_1x1,j_1x1,l,flux1x1_tidx,ico) = flux1x1_3d%prod(i_1x1,j_1x1,l,flux1x1_tidx,ico) + &
                             f_1x1 * x
                      end do
                   end if

#ifdef with_budgets
                   if ( apply_budget_global ) then
                      !=========
                      ! budget
                      !=========

                      !global budget
                      nzone = budg_dat(region)%nzong(i,j)
                      nzone_v = nzon_vg(l)
                      budemig(nzone,nzone_v,ico,i_period_budget) = budemig(nzone,nzone_v,ico,i_period_budget) + x ! [kg]

                      sum_emission_local = sum_emission_local + x  ! [kg]
                   end if
#endif

                end do ! i
             end do ! j
          end do ! l
          !$omp end parallel do

#ifdef with_budgets
          if ( apply_budget_global ) sum_emission(region,ico) = sum_emission(region,ico) + sum_emission_local
#endif
       end if

       if (associated(fvertp)) nullify(fvertp)
       !deallocate(tf_diurnal)

    end do ! i_cat

    ! Oxidize CH4 to CO, using the more accurate formula in JPL 2006
    if (.not. nmhc_contains_ch4) then
        is = isr(region) ; ie = ier(region)
        js = jsr(region) ; je = jer(region)
        lmr = lm(region)
#ifdef with_budgets
        sum_emission_local = 0.0
#endif
        !$omp parallel do schedule(guided) private (alpha, rxn_rate) &
#ifdef with_budgets
        !$omp reduction (+:sum_emission_local) &
#endif
        !$omp private(i,j) private(il, i_1x1, j_1x1, f_1x1)
        do i = is, ie
            do j = js, je
                if (zoomed(i,j) /= region) cycle

                rxn_rate = kCH4CO * t(i,j,:)**(2./3.) * exp(-A_CH4CO/t(i,j,:))
                alpha = rxn_rate * OH_3d(region)%d3(i,j,:) * dtime
                ! Up to this point, alpha is a unitless number, now convert it to mass of CO
                alpha = alpha * 1.0D-9 * CH4_3d(region)%d3(i,j,:) * m(i,j,:) * (xmco/xmair)

                rm(i,j,:,ico) = rm(i,j,:,ico) + alpha

                ! 1x1 flux
                if (write_flux1x1) then
                    do il = 1, grid_translate_1x1(region)%cell(i,j)%N
                        i_1x1 = grid_translate_1x1(region)%cell(i,j)%ilist(il)
                        j_1x1 = grid_translate_1x1(region)%cell(i,j)%jlist(il)
                        f_1x1 = grid_translate_1x1(region)%cell(i,j)%frac(il)
                        flux1x1_3d%prod(i_1x1,j_1x1,:,flux1x1_tidx,ico) = flux1x1_3d%prod(i_1x1,j_1x1,:,flux1x1_tidx,ico) + &
                            f_1x1 * alpha
                    end do
                end if

#ifdef with_budgets
                if (apply_budget_global) then
                    sum_emission_local = sum_emission_local + sum(alpha)
                end if
#endif
            end do

        end do
        !$omp end parallel do
#ifdef with_budgets
        sum_emission(region, ico) = sum_emission(region, ico) + sum_emission_local
#endif
    end if ! .not. nmhc_contains_ch4

    ! unlink:
    nullify( zoomed )
    nullify( m )
    nullify( rm )
    nullify( rzm )
    nullify( em )
    nullify( t  )

    ! clear:
    deallocate( emfac       )
    deallocate( frac        )

  end subroutine Emission_Fwd_Apply

  subroutine fill_fvert(region, i_fvert, status)

    ! read_injection_profile fills two strutures, vert_prof_day and vert_prof_night, with daytime and
    ! nighttime plume injection heights/fractions. From those, this routine fills the fvert structure
    ! with the fraction of emissions to inject at a particular height. Alternatively, have a single
    ! mean daily vertical injection profile.

    ! --- modules ------------------------------
    use read_fvert,     only : vert_prof_day, vert_prof_night, vert_prof_mean
    use read_fvert,     only : inj_height_day, inj_height_night, inj_height_mean
    use read_fvert,     only : fvert, fvert_store_gph, profile_choice
    use read_fvert,     only : profile_IS4FIRES_daynight, profile_IS4FIRES_mean, profile_Hooghiemstra, profile_Surface
    use meteodata,      only : gph_dat
    use dims,           only : nregions, revert, tref, im, jm, lm, itau, ndyn_max
    use tm5_geometry,   only : lli
    use datetime,       only : tau2date

    ! --- in/out ------------------------------
    integer, intent(in)     :: region, i_fvert
    integer, intent(out)    :: status

    ! --- const ------------------------------
    character(len=*), parameter :: rname = mname//'/fill_fvert'

    ! --- local ------------------------------
    integer                 :: i, j, idater(6), nlevs, ilev, idx, l
    logical, allocatable    :: daytime(:)
    real                    :: gmt, local_time, hour, fvert_sum
    real, pointer           :: gph(:,:,:), profile(:,:,:), fvertp(:,:,:)
    real, allocatable       :: inj_height(:)
    real(4), pointer        :: inj_elev(:)
    integer                 :: interp_stat
    ! --- begin ------------------------------

    status = 0

    if (fvert(region)%filled(i_fvert)) return

    ! Debug
    if (profile_choice == profile_Hooghiemstra) then
        write(0,'(a, " :: This routine is not supposed to be called if we are using Hooghiemstra profiles")') rname
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    if (profile_choice == profile_Surface) then
        write(0,'(a, " :: This routine is not supposed to be called if we are injecting everything at the surface")') rname
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if
    ! End debug

    ! The vertical profile depends on the local time. However, we will only let that temporal variation be every ndyn_max
    ! seconds, i.e., for every location, the decision whether it's night or day will be taken every ndyn_max seconds. The
    ! routine fill_fvert will get called at most every ndyn_max seconds, so it's sufficient to add ndyn_max/2 to itau
    ! before calculating the local times.
    call tau2date( itau+revert*ndyn_max/2, idater )
    gmt = idater(4) + idater(5)/60.0 + idater(6)/3600.0

    ! If the fvert profile has sub-daily variation depending on the local time, we need to create an array of local times
    if (profile_choice == profile_IS4FIRES_daynight) then
        allocate(daytime(im(region)))
        daytime = .false.
        do i = 1, im(region)
            local_time = gmt + (360.0 + lli(region)%lon_deg(i))/15.0
            hour = mod(local_time, 24.0)
            if (hour > 8.0 .and. hour < 17.0) daytime(i) = .true.
        end do
    end if

    gph  => gph_dat(region)%data

    select case (profile_choice)
        case (profile_IS4FIRES_daynight)
            nlevs = size(inj_height_day)
        case (profile_IS4FIRES_mean)
            nlevs = size(inj_height_mean)
    end select

    fvertp => fvert(region)%d4(i_fvert,:,:,:)
    fvertp = 0.0

    interp_stat = 0
    !$omp parallel private(inj_elev, inj_height, i, j, profile, fvert_sum, l) reduction(+:interp_stat)
    allocate(inj_height(nlevs))
    !$omp do schedule(static)
    do i = 1, im(region)

        select case (profile_choice)

            case (profile_IS4FIRES_daynight)
                if (daytime(i)) then
                    inj_elev => inj_height_day
                    profile => vert_prof_day(region)%d3
                else
                    inj_elev => inj_height_night
                    profile => vert_prof_night(region)%d3
                end if

            case (profile_IS4FIRES_mean)
                inj_elev => inj_height_mean
                profile => vert_prof_mean(region)%d3

        end select

        do j = 1, jm(region)
            inj_height = gph(i,j,1) + inj_elev
            ! In Feb there is a hotspot over Australia at 126.56 E, 26.54 S, which corresponds to i = 103, j = 32, useful for debugging
            ! These are the injection heights above sea level
            ! inj_height contains the abscissa and profile(i,j,:) contains the ordinate of the injection profile. The TM5 layer
            ! midpoints are at heights (gph(i,j,:lm) + gph(i,j,2:))/2. We should interpolate/extrapolate the profile to those
            ! mid-level altitudes
            call interp1d(inj_height, profile(i,j,:), 0.5*(gph(i,j,1:lm(region)) + gph(i,j,2:lm(region)+1)), fvertp(i,j,:), interp_stat)
            ! Check if any element is negative
            if (any(fvertp(i,j,:) < 0.0)) then
                write(0,'("In region ", i1, " box ", i3.3, ",", i3.3, " there is a negative fvertp")') region, i, j
                write(0,'("********** Original profile **********")')
                do l = 1, nlevs
                    write(0,'(f20.4,10x,f12.8)') inj_height(l), profile(i,j,l)
                end do
                write(0,'("********** Interpolated profile **********")')
                do l = 1, lm(region)
                    write(0,'(f20.4,10x,f12.8)') 0.5*(gph(i,j,l) + gph(i,j,l+1)), fvertp(i,j,l)
                end do
            end if
            ! normalize fvertp
            fvert_sum = sum(fvertp(i,j,:))
            fvertp(i,j,:) = fvertp(i,j,:)/fvert_sum
        end do ! j
    end do ! i
    !$omp end do
    deallocate(inj_height)
    !$omp end parallel

    if (interp_stat > 0) then
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    if (allocated(daytime)) deallocate(daytime)

    ! fill in the gph for debugging
    if (fvert_store_gph) then
        do l = 1, lm(region)+1
            fvert(region)%gph(i_fvert,:,:,l) = gph(1:im(region), 1:jm(region), l) - gph(1:im(region), 1:jm(region), 1)
        end do
    end if

    fvert(region)%filled(i_fvert) = .true.

    nullify(fvertp, gph)

  end subroutine fill_fvert

  pure subroutine interp1d(xin, yin, xout, yout, status)

    implicit none
    ! Very simple linear interpolation routine, because none of the existing routines will do what I want it to do
    real, intent(in)        :: xin(:), yin(:), xout(:)
    real, intent(out)       :: yout(:)
    integer, intent(out)    :: status

    integer                 :: nin, nout, i, j
    real                    :: x, x1, x2, y1, y2

    status = 0

    nin = size(xin)
    if (nin /= size(yin)) status = 1

    nout = size(xout)
    if (nout /= size(yout)) status = 2

    if (status > 0) return

    ! check if the input array is strictly ascending
    do i = 1, nin-1
        if (xin(i) >= xin(i+1)) status = 3
    end do

    if (status > 0) return

    ! now do the interpolation
    do i = 1, nout
        x = xout(i)
        if (x <= xin(1)) then
            yout(i) = yin(1)
        else if (x >= xin(nin)) then
            yout(i) = yin(nin)
        else
            ! x lies between xin(1) and xin(nin), need to find out its bracketing values
            do j = 2, nin
                if (x < xin(j)) exit
            end do
            x1 = xin(j-1)
            x2 = xin(j)
            y1 = yin(j-1)
            y2 = yin(j)
            yout(i) = y1 + (x-x1)*(y2-y1)/(x2-x1)
        end if
    end do

  end subroutine interp1d

end module Emission_Fwd_CO

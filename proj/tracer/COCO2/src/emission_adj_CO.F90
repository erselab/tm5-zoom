!###############################################################################
!
!       purpose
!       -------
!       perform adjoint emissions needed for TM5 4DVAR
!
!       interface
!       ---------
!       call Emission_Adj_Init
!       call Emission_Adj_Apply
!       call Emission_Adj_Done
!
!       method
!       ------
!       subroutine Emission_Adj_Init    is called from adj_trace0
!       subroutine Emission_Adj_Apply   is called from adj_source1
!       subroutine Emission_Adj_Done    is called from adj_trace_end
!
!
!### macro's ###################################################################
!
#define TRACEBACK write (gol,'("in ",a," (",a,", line",i5,")")') rname, __FILE__, __LINE__; call goErr
#define IF_NOTOK_RETURN(action) if (status/=0) then; TRACEBACK; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; TRACEBACK; action; return; end if
!
#include "tm5.inc"

module Emission_Adj_CO

  use GO, only : gol, goErr, goPr

  use Emission_fwd_CO,  only : fvert_tot, fvert_rest
  use Emission_data,    only : adj_emissions

  implicit none

  ! --- in/out -----------------------------

  private

  ! public routines
  public :: Emission_Adj_Init
  public :: Emission_Adj_Apply
  public :: Emission_Adj_Done

  ! --- const ------------------------------

  character(len=*), parameter        :: mname = 'Emission_Adj_CO'


  ! --- var ------------------------------------

contains

  !---------------------------------------------------------
  ! allocate adjoint emission fields
  !---------------------------------------------------------

  subroutine Emission_Adj_Init( status )

    ! --- modules ------------------------------

!    use Emission_Data,           only : n_cat
!    use Emission_Data,           only : em_cat_info
    use TM5_Fields   ,           only : Fields_4D_Init
    use dims,                    only : im,jm,lm,nregions
    use grid,                    only : fill3D
    use Go                     , only : ReadRc
    use global_data            , only : rcf
    !use meteofiles,              only : levi, lli
    use file_netcdf
    use read_fvert,              only : profile_choice, fvert_store_gph
    use read_nmvoc,              only : NMHC_choice, nmhc_contains_ch4

    ! --- in/out ----------------------------------------------

    integer, intent(out)             :: status

    ! --- const -----------------------------------------------

    character(len=*), parameter      :: rname = mname//'/Emission_Adj_Init'

    !--- local ------------------------------------------------

    integer                           ::  region, i, j
    integer                           ::  imr, jmr, nc_id, group_id
    character(len=256)                ::  fvert_inputdir, fvert_bb_filename, fvert_fname
    real(8), allocatable              ::  fvert_dum_3d(:,:,:)
    real                              ::  sumf, summax, summin
    logical                           ::  file_exist
    integer, allocatable              ::  nt(:)

    !--- begin ------------------------------------------------

    ! allocate variables for the vertical emissions and CO production from CH4
    ! allocate memory for fvert/fvert_nmvoc & ch4_daily
    ! These come from the emission_fwd. fvert_bb is read here, the others are
    ! read by the emission_fwd_after_read routine
!    do region = 1, nregions
!       if (.not. allocated(fvert      (region)%d3) ) allocate( fvert      (region)%d3( im(region), jm(region), lm(region) ) )
!       if (.not. allocated(fvert_nmvoc(region)%d3) ) allocate( fvert_nmvoc(region)%d3( im(region), jm(region), lm(region) ) )
!       if (.not. allocated(ch4_daily  (region)%d3) ) allocate( ch4_daily  (region)%d3( im(region), jm(region), lm(region) ) )
!    end do

    call ReadRc( rcf, 'fvert.inputdir', fvert_inputdir, status )
    IF_NOTOK_RETURN(status=1)
    !call ReadRc( rcf, 'fvert.bb', fvert_bb_filename, status )
    !IF_NOTOK_RETURN(status=1)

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

  end subroutine Emission_Adj_Init


  !---------------------------------------------------------
  ! Finish adjoint emission application
  !---------------------------------------------------------

  subroutine Emission_Adj_Done( status )

    ! --- modules ---------------------------------------------

    use dims,          only : nregions, ndyn, itaue, revert
    use datetime,      only : tau2date
    use read_fvert,    only : fvert_from_file, write_injection_profile
    use read_nmvoc,    only : nmhc_from_file, write_NMHC_profile

    ! --- in/out ----------------------------------------------

    integer, intent(out)             :: status

    ! --- const -----------------------------------------------

    character(len=*), parameter      :: rname = mname//'/Emission_Adj_Done'

    !--- local ------------------------------------------------

    integer       ::  region, read_time(6)

    !--- begin ------------------------------------------------

!    do region = 1, nregions
!       if (allocated ( fvert      (region)%d3 ) )    deallocate( fvert      (region)%d3 )
!       if (allocated ( fvert_nmvoc(region)%d3 ) )    deallocate( fvert_nmvoc(region)%d3 )
!       if (allocated ( ch4_daily  (region)%d3 ) )    deallocate( ch4_daily  (region)%d3 )
!    end do

    ! Store the last fvert field
    if ((.not. fvert_from_file) .and. (revert == -1)) then
        call tau2date(itaue + ndyn/4, read_time)
        call write_injection_profile(read_time(1), read_time(2), read_time(3), status)
        IF_NOTOK_RETURN(status=1)
    end if

    ! Store the last NMHC field
    if ((.not. nmhc_from_file) .and. (revert == -1)) then
        call tau2date(itaue + ndyn/4, read_time)
        call write_NMHC_profile(read_time(1), read_time(2), status)
        IF_NOTOK_RETURN(status=1)
    end if

    ! ok
    status = 0

  end subroutine Emission_Adj_Done

  !---------------------------------------------------------
  ! o Apply adjoint emissions
  !---------------------------------------------------------

  subroutine Emission_Adj_Apply( region, tr, status )

    ! --- modules ------------------------------

    use GO                     , only : TDate, NewDate, Get, rTotal, operator(-), operator(/)
    use GO                     , only : Time_Profile_Index
    use dims,                    only : im, jm, isr, ier, jsr, jer, lm, tref
    use dims,                    only : itau, itaur, ndyn, ndyn_max
    use dims,                    only : adv_scheme
    use global_data,             only : mass_dat, region_dat
    use datetime,                only : tau2date
    use Emission_Data          , only : tracers_em_info
    use Emission_Data          , only : optim_emis_type
    use Emission_Data          , only : ref_emissions, ref_emissions_apri
    !use meteofiles,              only : lli
    use chem_param,              only : ico
    use read_fvert,              only : fvert_from_file, fvert
    use read_nmvoc,              only : fvert_nmhc
    use emission_fwd_CO,         only : fill_fvert

    ! --- in/out ----------------------------------------------

    integer, intent(in)             :: region
    type(TDate), intent(in)         :: tr(2)
    integer, intent(out)            :: status

    ! --- const -----------------------------------------------

    character(len=*), parameter      :: rname = mname//'/Emission_Adj_Apply'

    !--- local ------------------------------------------------

    integer             ::  i, j, l
    integer, pointer    ::  zoomed(:,:)
    real, pointer       ::  adj_rm(:,:,:,:)
    real, pointer       ::  adj_rzm(:,:,:,:)
    real, pointer       ::  adj_em(:,:,:,:)
    real, allocatable   ::  ref_em_apri(:,:)
    real, allocatable   ::  ref_em(:,:)
    real, allocatable   ::  frac(:,:)
    real, allocatable   ::  emw(:,:)
    real, pointer       ::  fvertp(:,:,:)
    real                ::  x
    type(TDate)         ::  tread
    integer             ::  idater(6), read_date(6)
    real                ::  dtime
    integer             ::  year, month, day
    integer             ::  i_cat, i_fvert_bb, i_period, nmhc_ntime, nmhc_itime, nmhc_dtime
    real                ::  gmt, local_time

    !--- begin ------------------------------------------------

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
    zoomed  => region_dat(region)%zoomed
    adj_rm  => mass_dat(region)%rm_t
    adj_rzm => mass_dat(region)%rzm_t

    ! storage:
    allocate( emw        (im(region),jm(region)) )

    ! timestep emissions
    dtime = abs(rTotal( tr(2) - tr(1), 'sec' ))

    ! mid time:
    call tau2date( itau - nint( dtime ), idater )
    tread = NewDate( time6=idater )

    ! current time values:
    call Get( tread, year=year, month=month, day=day )

    ! Fill the vertical injection profile for biomass burning
    call tau2date(itaur(region)-ndyn/4/tref(region), read_date)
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

    ! ~ loop over categories:
    do i_cat = 1, tracers_em_info(region)%tracer(ico)%n_cat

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
      endif

      ! short:
      adj_em  => adj_emissions(region)%tracer(ico)%cat(i_cat)%field   !  kg/cl/s or factor around 0.0 or 1.0

      ! get period index:
      call Time_Profile_Index( tracers_em_info(region)%tracer(ico)%cat(i_cat)%time_profile, tread, i_period, status, at_left_side=.true. )
!      print *, 'Emission adjoint:', region, i_cat, i_period
      IF_NOTOK_RETURN(status=1)


      !allocate(tf_diurnal(im(region)))
      !do i = 1, im(region)
         !gmt = idater(4) + idater(5)/60.0 + (1. + idater(6))/3600.0  !add one second
         !local_time = (360.0 + lli(region)%lon_deg(i))* 24.0 / 360.0 + gmt
         !tf_diurnal(i) = tracers_em_info(region)%tracer(ico)%cat(i_cat)%tf_diurnal(mod(int(local_time),24)+ 1)
      !end do
      !
      ! The emission weight contains the factors that should be
      ! multplied with the emission field in the state to give
      ! the release rate:
      !
      !  c(t+dt) = c(t) + em emw(t) dt
      !

      ! copy emisison fields:
!      ref_em_apri = ref_emissions_apri(region)%cat(i_cat)%field(:,:,1,i_period)   !  kg/cl/s
!      ref_em      = ref_emissions     (region)%cat(i_cat)%field(:,:,1,i_period)   !  kg/cl/s

!      ! weighted with in-month profiles ?
!      if ( associated(Em_nday_Info(year,i_cat)%p) ) then
!        ! current weight index:
!        iw = Em_nday_Info(year,i_cat)%p%iw(year,month,day)
!        ! daily average is fraction ~1.0 of monthly average:
!        frac = Em_nday_Info(year,i_cat)%p%w(iw)%distr(region)%field(:,:,1)
!        ! change from monthly average to daily average:
!        ref_em_apri(:,:) = ref_em_apri(:,:) * frac  ! kg/cl/s
!        ref_em     (:,:) = ref_em     (:,:) * frac  ! kg/cl/s
!      end if

      ! em contains real emissions in kg/cl/s
      !   c(t+dt) = c(t) + em dt
      emw = 1.0

      !
      ! Emission operator:
      !
      !  c(t+dt) = c(t) + emfac(t) dt
      !          ~ c(t) + em ew(t) dt     ! linearized
      !
      ! where :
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
      !  [ adj_c  ]   [   I   O ] [ adj_c  ]
      !  [        ] = [         ] [    ]
      !  [ adj_em ]   [ ew^dt I ] [ adj_em ]
      !
      ! where:
      !   adj_c   : adjoint concentration [cl kg-1]
      !   adj_em  : adjoint emission field [cl s kg-1]
      !
      ! which gives the adjoint operator:
      !
      !   adj_em =  adj_c ew dt  +  adj_em
      !

      if (.not.associated(fvertp)) then
         do j = jsr(region), jer(region)
           do i = isr(region), ier(region)

             if ( zoomed(i,j) /= region ) cycle

             !x = tf_diurnal(i) * emw(i,j) * dtime
             x = emw(i,j) * dtime

             adj_em(i,j,1,i_period) = adj_em(i,j,1,i_period) + adj_rm (i,j,1,ico) * x
#ifdef slopes
             adj_em(i,j,1,i_period) = adj_em(i,j,1,i_period) - adj_rzm(i,j,1,ico) * x
#endif

           end do ! i
         end do ! j
      else
         do l = 1, lm(region)
           !$OMP PARALLEL &
           !$OMP default ( none ) &
           !$OMP shared( zoomed, region, emw, dtime, fvertp, l, i_cat ) &
           !$OMP shared( adj_em, adj_rm, jsr, jer, isr, ier, i_period) &
           !!$OMP shared( tf_diurnal, adj_em, adj_rm, jsr, jer, isr, ier, i_period) &
           !$OMP private( x, i, j)
           !$OMP DO
           do i = isr(region), ier(region)
             do j = jsr(region), jer(region)

                if ( zoomed(i,j) /= region ) cycle

                x = emw(i,j) * dtime * fvertp(i,j,l) * adj_rm ( i, j, l, ico)

                adj_em(i,j,1,i_period) = adj_em(i,j,1,i_period) + x

             end do ! j
           end do ! i
           !$OMP END DO
           !$OMP END PARALLEL
         end do ! l

       endif
      ! unlink:
      nullify( adj_em  )

      if (associated(fvertp)) nullify(fvertp)

    end do ! i_cat

    ! unlink:
    nullify( zoomed )
    nullify( adj_rm  )
    nullify( adj_rzm )

    ! clear:
    deallocate( emw         )

    ! ok:
    status = 0

  end subroutine Emission_Adj_Apply


end module Emission_Adj_CO

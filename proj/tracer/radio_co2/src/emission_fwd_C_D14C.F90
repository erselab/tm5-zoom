!###############################################################################
!
!  Emisisons for forward run.
!
!### macro's ###################################################################
#include "tm5.inc"
#include "macros.h"

module Emission_Fwd_C_D14C

  use GO, only : gol, goErr, goPr

  use dims,       only : nregions
  use TM5_Fields, only : T_Field_3D

  implicit none

  ! --- in/out -----------------------------

  private

  ! public routines
  public :: Emission_Fwd_Init
  public :: Emission_Fwd_Apply
  public :: Emission_Fwd_Done
  public :: Emission_Fwd_After_Read

  ! public variables
  public :: cosmo_prod, atmos_del, fossil_del, cosmo_distrib


  ! --- custom types -----------------------

  type yearly_del
    real, allocatable  :: Del(:) ! length equal to # of months in a year
  end type yearly_del

  ! --- const ------------------------------

  character(len=*), parameter        :: mname = 'Emission_Fwd_C_D14C'

  ! select case to distribute production
  integer, parameter    :: PRODUCTION_STRAT_STATIC = 0
  integer, parameter    :: PRODUCTION_STRAT_LAWRENCE = 1
  integer, parameter    :: PRODUCTION_STRAT_TROP = 2

  ! --- var ------------------------------

  type(T_Field_3D), dimension(nregions), target :: cosmo_prod ! cosmogenic production of 14CO2
  logical   :: cosmo_prod_read = .false.
  logical   :: atmos_del_read = .false.
  integer   :: cosmo_vert_profile ! 0 for strat acc. to fixed level definition, 1 for strat acc. to Lawrence et al (2002), 2 for 50% strat, 50% trop

  type(yearly_del), allocatable :: atmos_del(:) ! for atmospheric D14C, length equal to # of years

  real              :: fossil_del
  real, allocatable :: cosmo_distrib(:)

  ! timers:
  integer           ::  itim_emission

contains


  ! ====================================================================


  subroutine Emission_Fwd_Init( status )

    ! --- modules ------------------------------
    use Go,             only : ReadRc
    use global_data,    only : rcf

    implicit none

    ! --- in/out ----------------------------------------------

    integer, intent(out)             :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'/Emission_Fwd_Init'

    !--- local ------------------------------------------------


    !--- begin ------------------------------------------------

    call ReadRc(rcf, 'D14C.cosmogenic.vertical.profile', cosmo_vert_profile, status)
    IF_NOTOK_RETURN(status=1)

    ! ok
    status = 0

  end subroutine Emission_Fwd_Init


  subroutine Emission_Fwd_After_Read ( status )

    ! This routine is called from trace_after_read, which is called by both tracer and adj_tracer.
    ! Thus, there is no separate Emission_Adj_After_Read.
    ! --- modules ------------------------------
    use dims                   , only : nregions, im, jm, lm, region_name
    use dims                   , only : itaui, itaue, ndyn_max
    use datetime               , only : tau2date
    use Go                     , only : ReadRc
    use global_data            , only : rcf
    use file_netcdf

    implicit none

    ! --- in/out ----------------------------------------------

    integer, intent(out)             :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'/Emission_Fwd_After_Read'

    !--- local ------------------------------------------------
    integer                           ::  region, i, j, year1, year2, year
    integer                           ::  nc_id, group_id, month1, month2, month
    character(len=300)                ::  cosmo_filename, atmos_del_filename
    real, allocatable                 ::  dummy_3d(:,:,:), dummy_1d(:)
    integer, allocatable              ::  years(:)
    integer(2), allocatable           ::  ym_tuples(:,:)

    !--- begin ------------------------------------------------

    call ReadRc(rcf, 'fossil.D14C', fossil_del, status)
    IF_NOTOK_RETURN(status=1)

    ! Read in the cosmogenic production of 14CO2

    if (.not. cosmo_prod_read) then
        call ReadRc( rcf, 'cosmogenic.production.output', cosmo_filename, status )
        IF_NOTOK_RETURN(status=1)

        nc_id = nc_open(cosmo_filename, 'r', status)
        IF_NOTOK_RETURN(status=1)

        ! what are the years for which we have cosmogenic production?
        years = nc_read_var(nc_id, 'years')
        year1 = minval(years)
        year2 = maxval(years)
        deallocate(years)

        do region = 1, nregions
            allocate(cosmo_prod(region)%field(im(region), jm(region), year1:year2))
            group_id = nc_get_group(nc_id, region_name(region))
            dummy_3d = nc_read_var(group_id, 'production')
            cosmo_prod(region)%field(:,:,:) = dummy_3d
            deallocate(dummy_3d)
        end do

        call nc_close(nc_id)
        cosmo_prod_read = .true.
    end if

    ! Now read in atmospheric delta values
    if (.not. atmos_del_read) then
        call ReadRc( rcf, 'atmospheric.D14C.timeseries.output', atmos_del_filename, status)
        IF_NOTOK_RETURN(status=1)

        nc_id = nc_open(atmos_del_filename, 'r', status)
        IF_NOTOK_RETURN(status=1)

        ym_tuples = nc_read_var(nc_id, 'dates')
        dummy_1d = nc_read_var(nc_id, 'Del_14C')
        call nc_close(nc_id)

        year1 = minval(ym_tuples(1,:))
        year2 = maxval(ym_tuples(1,:))
        allocate(atmos_del(year1:year2))

        do year = year1, year2
            month1 = minval(ym_tuples(2,:), mask = ym_tuples(1,:) == year)
            month2 = maxval(ym_tuples(2,:), mask = ym_tuples(1,:) == year)
            allocate(atmos_del(year)%Del(month1:month2))
        end do

        do i = 1, size(dummy_1d)
            year = ym_tuples(1,i)
            month = ym_tuples(2,i)
            atmos_del(year)%Del(month) = dummy_1d(i)
        end do

        deallocate(dummy_1d, ym_tuples)
        atmos_del_read = .true.
    end if

    if (.not. allocated(cosmo_distrib)) then
        allocate(cosmo_distrib(lm(1)))

        ! cosmo_distrib should be 1 in the stratosphere, 0 elsewhere, for cosmo_vert_profile = 0 or 1
        cosmo_distrib(:) = 0.0
        select case (cosmo_vert_profile)
            case (PRODUCTION_STRAT_STATIC, PRODUCTION_STRAT_LAWRENCE)
                select case (lm(1))
                    case (25)
                        cosmo_distrib(16:23) = 1.0 ! between ~211 and 3 hPa
                    case (34)
                        cosmo_distrib(21:32) = 1.0 ! between ~211 and 3 hPa
                    case default
                        write(gol,'("I do not know where the stratosphere is for ", i2.2, " layers")') lm(1) ; call goErr
                        write(gol,'("Please code the proper case in ", a)') rname ; call goErr
                        status = 1
                        IF_NOTOK_RETURN(status=1)
                end select

            case (PRODUCTION_STRAT_TROP)
                select case (lm(1))
                    case (25)
                        cosmo_distrib(13:23) = 1.0 ! between ~400 and 3 hPa
                    case (34)
                        cosmo_distrib(15:32) = 1.0 ! between ~400 and 3 hPa
                    case default
                        write(gol,'("I do not know where the stratosphere is for ", i2.2, " layers")') lm(1) ; call goErr
                        write(gol,'("Please code the proper case in ", a)') rname ; call goErr
                        status = 1
                        IF_NOTOK_RETURN(status=1)
                end select

            case default
                write(gol, '(a, " : Do not know how to construct cosmo_distrib for cosmo_vert_profile = ", i1)') rname, cosmo_vert_profile ; call goErr
                write(gol, '(a, " : Please code!")') rname ; call goErr
                status = 1
                IF_NOTOK_RETURN(status=1)

        end select
    end if

    ! ok
    status = 0

  end subroutine Emission_Fwd_After_Read


  ! ***

  subroutine Emission_Fwd_Done( status )

    use dims         , only : nregions

    implicit none

    ! --- in/out ----------------------------------------------

    integer, intent(out)             :: status

    ! --- const -----------------------------------------------

    character(len=*), parameter      :: rname = mname//'/Emission_Fwd_Done'

    !--- local ------------------------------------------------

    integer                          :: region

    !--- begin ------------------------------------------------

    do region = 1, nregions
        deallocate(cosmo_prod(region)%field)
    end do

    deallocate(atmos_del, cosmo_distrib)

    ! ok
    status = 0

  end subroutine Emission_Fwd_Done

  ! ***

  !---------------------------------------------------------
  ! o Apply emissions
  ! o Update budgets
  !---------------------------------------------------------

  subroutine Emission_Fwd_Apply( region, tr, status )

    ! --- modules ------------------------------

    use GO                     , only : NewDate, Time_Profile_Index, TDate, Get
    use GO                     , only : operator(+), operator(-), operator(/), rTotal
    use dims,                    only : tref, nregions
    use dims,                    only : im, jm, isr, ier, jsr, jer, lm
    use dims,                    only : itau, itaur, ndyn
    use dims,                    only : adv_scheme
    use global_data,             only : mass_dat, region_dat
    use MeteoData,               only : m_dat, phlb_dat
    use datetime,                only : date2tau
    use Emission_Data          , only : tracers_em_info
    use Emission_Data          , only : ref_emissions_apri
    use tm5_geometry,            only : lli
#ifdef with_budgets
    use budget_global          , only : budget_time_profile
    use budget_global,           only : budg_dat, nzon_vg, apply_budget_global, budemig, sum_emission
#endif
    use chem_param,              only : icd14c, ico2nat, ico2ff
    ! variables for writing the 1x1 flux
    use user_output_flux1x1,    only : flux1x1_3d, write_flux1x1, calculate_flux1x1_indices, grid_translate_1x1

    implicit none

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
    real, pointer       ::  em(:,:,:)
    real, pointer       ::  phlb(:,:,:) ! pressure grid boundaries
    real                ::  x, tp_pres
    integer             ::  itau_mid, idate_mid(6)
    type(TDate)         ::  tmid ! midpoint of tr(1) and tr(2)
    real                ::  dtime, temp, sum_emission_local
    integer             ::  i_period, i_cat, itemp, year, month
    integer             ::  i_period_budget, i_period_dcycle
    integer             ::  nzone, nzone_v
    real                ::  profile(lm(1)) ! factor by while to multiply the cosmogenic production
    ! CD14C does not have daily cycles, but CO2_nat does, and CO2_ff might :-(
    logical             ::  apply_dailycycle
    ! some variables for writing the 1x1 flux
    real                :: weight, f_1x1
    integer             :: flux1x1_tidx, i_1x1, j_1x1, il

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
    zoomed => region_dat(region)%zoomed
    rm     => mass_dat(region)%rm_t
    rzm    => mass_dat(region)%rzm_t
    m      => m_dat(region)%data
    phlb   => phlb_dat(region)%data

    ! timestep emissions
    dtime = abs(rTotal( tr(2) - tr(1), 'sec' ))

    ! convert time to 6 valued array:
    tmid = tr(1) + (tr(2)-tr(1))/2
    call Get(tmid, time6=idate_mid)
    call date2tau(idate_mid, itau_mid)

    ! get period index for budgets:
#ifdef with_budgets
    if ( apply_budget_global ) then
      call Time_Profile_Index( budget_time_profile, tmid, i_period_budget, status , at_left_side = .true. )
      IF_NOTOK_RETURN(status=1)
    end if
#endif

    ! Calculate some variables necessary for the 1x1 flux
    if (write_flux1x1) then
        call calculate_flux1x1_indices(tr, flux1x1_tidx, weight)
    end if

    ! ~ loop over categories:
    do i_cat = 1, tracers_em_info(region)%tracer(icd14c)%n_cat

      ! get period index for emissions:
      call Time_Profile_Index( tracers_em_info(region)%tracer(icd14c)%cat(i_cat)%time_profile, tmid, &
        i_period, status, at_left_side=.true. )
      IF_NOTOK_RETURN(status=1)

      !
      ! The emission factor contains the release rate:
      !
      !  c(t+dt) = c(t) + emfac(t) dt
      !

      em => ref_emissions_apri(region)%tracer(icd14c)%cat(i_cat)%field(:,:,:,i_period)   ! kg/cl/s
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
    !$omp parallel do private(i, j, x) &
    !$omp private(il, i_1x1, j_1x1, f_1x1) &
#ifdef with_budgets
    !$omp reduction(+:sum_emission_local) private(nzone, nzone_v) &
#endif
    !$omp schedule(static)
      do i = isr(region), ier(region)
         do j = jsr(region), jer(region)

            if ( zoomed(i,j) /= region ) cycle

            x = em(i,j,1) * dtime   ! kg/cl/timestep

            rm(i,j,1,icd14c)  = rm(i,j,1,icd14c)  + x
#ifdef slopes
            rzm(i,j,1,icd14c) = rzm(i,j,1,icd14c) - x
#endif

            ! 1x1 flux
            if (write_flux1x1) then
                do il = 1, grid_translate_1x1(region)%cell(i,j)%N
                    i_1x1 = grid_translate_1x1(region)%cell(i,j)%ilist(il)
                    j_1x1 = grid_translate_1x1(region)%cell(i,j)%jlist(il)
                    f_1x1 = grid_translate_1x1(region)%cell(i,j)%frac(il)
                    flux1x1_3d%prod(i_1x1,j_1x1,1,flux1x1_tidx,icd14c) = flux1x1_3d%prod(i_1x1,j_1x1,1,flux1x1_tidx,icd14c) + &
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

               budemig(nzone,nzone_v,icd14c,i_period_budget) = budemig(nzone,nzone_v,icd14c,i_period_budget) + x ! [kg]
               !budemi_dat(region)%emi(i,j,nzone_v,icd14c) = &
               !     budemi_dat(region)%emi(i,j,nzone_v,icd14c) + x ! [kg]

               sum_emission_local = sum_emission_local + x  ! [kg]
            end if
#endif

         end do ! j
      end do ! i
    !$omp end parallel do

#ifdef with_budgets
      if ( apply_budget_global ) sum_emission(region,icd14c) = sum_emission(region,icd14c) + sum_emission_local
#endif

    end do ! i_cat

    ! Now add the contributions from CO2_nat and CO2_ff, CO2_nat first
    ! CO2_nat might have a daily cycle
    apply_dailycycle=tracers_em_info(region)%tracer(ico2nat)%dailycycle%apply

    year = idate_mid(1)
    month = idate_mid(2)

    do i_cat = 1, tracers_em_info(region)%tracer(ico2nat)%n_cat
        if (apply_dailycycle) i_period_dcycle = (idate_mid(4) * 3600 + idate_mid(5) * 60 + idate_mid(6)) / &
            tracers_em_info(region)%tracer(ico2nat)%dailycycle%cycle_cat(i_cat)%dtime + 1 ! this is the time index within one day

        call Time_Profile_Index( tracers_em_info(region)%tracer(ico2nat)%cat(i_cat)%time_profile, tmid, &
            i_period, status, at_left_side=.true. )
        IF_NOTOK_RETURN(status=1)

        em => ref_emissions_apri(region)%tracer(ico2nat)%cat(i_cat)%field(:,:,:,i_period)

#ifdef with_budgets
        sum_emission_local = 0.0
#endif
        !$omp parallel do private(i,j,x) &
        !$omp private(il, i_1x1, j_1x1, f_1x1) &
#ifdef with_budgets
        !$omp reduction(+:sum_emission_local) private(nzone, nzone_v) &
#endif
        !$omp schedule(static)
        do i = isr(region), ier(region)
            do j = jsr(region), jer(region)

                if ( zoomed(i,j) /= region ) cycle

                if (apply_dailycycle) then
                    x = atmos_del(year)%Del(month) * dtime * (em(i,j,1) + &
                        tracers_em_info(region)%tracer(ico2nat)%dailycycle%cycle_cat(i_cat)%anomaly(i,j,i_period_dcycle))
                else
                    x = atmos_del(year)%Del(month) * em(i,j,1) * dtime   ! kg/cl/timestep
                end if

                rm(i,j,1,icd14c)  = rm(i,j,1,icd14c)  + x
#ifdef slopes
                rzm(i,j,1,icd14c) = rzm(i,j,1,icd14c) - x
#endif

                ! 1x1 flux
                if (write_flux1x1) then
                    do il = 1, grid_translate_1x1(region)%cell(i,j)%N
                        i_1x1 = grid_translate_1x1(region)%cell(i,j)%ilist(il)
                        j_1x1 = grid_translate_1x1(region)%cell(i,j)%jlist(il)
                        f_1x1 = grid_translate_1x1(region)%cell(i,j)%frac(il)
                        flux1x1_3d%prod(i_1x1,j_1x1,1,flux1x1_tidx,icd14c) = flux1x1_3d%prod(i_1x1,j_1x1,1,flux1x1_tidx,icd14c) + &
                            f_1x1 * x
                    end do
                end if

                ! budget
#ifdef with_budgets
                if ( apply_budget_global ) then

                    !global budget
                    nzone = budg_dat(region)%nzong(i,j)
                    nzone_v = nzon_vg(1)

                    budemig(nzone,nzone_v,icd14c,i_period_budget) = budemig(nzone,nzone_v,icd14c,i_period_budget) + x ! [kg]
                    sum_emission_local = sum_emission_local + x  ! [kg]
                end if
#endif
            end do ! j
        end do ! i
        !$omp end parallel do

#ifdef with_budgets
        if ( apply_budget_global ) sum_emission(region,icd14c) = sum_emission(region,icd14c) + sum_emission_local
#endif

    end do ! i_cat

    ! Now the contribution from CO2_ff, which might also have a daily cycle
    apply_dailycycle=tracers_em_info(region)%tracer(ico2ff)%dailycycle%apply

    do i_cat = 1, tracers_em_info(region)%tracer(ico2ff)%n_cat

        if (apply_dailycycle) i_period_dcycle = (idate_mid(4) * 3600 + idate_mid(5) * 60 + idate_mid(6)) / &
            tracers_em_info(region)%tracer(ico2ff)%dailycycle%cycle_cat(i_cat)%dtime + 1 ! this is the time index within one day

        call Time_Profile_Index( tracers_em_info(region)%tracer(ico2ff)%cat(i_cat)%time_profile, tmid, &
            i_period, status, at_left_side=.true. )
        IF_NOTOK_RETURN(status=1)
        em => ref_emissions_apri(region)%tracer(ico2ff)%cat(i_cat)%field(:,:,:,i_period)

#ifdef with_budgets
        sum_emission_local = 0.0
#endif
        !$omp parallel do private(i,j,x) &
        !$omp private(il, i_1x1, j_1x1, f_1x1) &
#ifdef with_budgets
        !$omp reduction(+:sum_emission_local) private(nzone, nzone_v) &
#endif
        !$omp schedule(static)
        do i = isr(region), ier(region)
            do j = jsr(region), jer(region)

                if ( zoomed(i,j) /= region ) cycle

                if (apply_dailycycle) then
                    x = fossil_del * dtime * (em(i,j,1) + &
                        tracers_em_info(region)%tracer(ico2ff)%dailycycle%cycle_cat(i_cat)%anomaly(i,j,i_period_dcycle))
                else
                    x = fossil_del * em(i,j,1) * dtime   ! kg/cl/timestep
                end if

                rm(i,j,1,icd14c)  = rm(i,j,1,icd14c)  + x
#ifdef slopes
                rzm(i,j,1,icd14c) = rzm(i,j,1,icd14c) - x
#endif

                ! 1x1 flux
                if (write_flux1x1) then
                    do il = 1, grid_translate_1x1(region)%cell(i,j)%N
                        i_1x1 = grid_translate_1x1(region)%cell(i,j)%ilist(il)
                        j_1x1 = grid_translate_1x1(region)%cell(i,j)%jlist(il)
                        f_1x1 = grid_translate_1x1(region)%cell(i,j)%frac(il)
                        flux1x1_3d%prod(i_1x1,j_1x1,1,flux1x1_tidx,icd14c) = flux1x1_3d%prod(i_1x1,j_1x1,1,flux1x1_tidx,icd14c) + &
                            f_1x1 * x
                    end do
                end if

                ! budget
#ifdef with_budgets
                if ( apply_budget_global ) then

                    !global budget
                    nzone = budg_dat(region)%nzong(i,j)
                    nzone_v = nzon_vg(1)

                    budemig(nzone,nzone_v,icd14c,i_period_budget) = budemig(nzone,nzone_v,icd14c,i_period_budget) + x ! [kg]
                    sum_emission_local = sum_emission_local + x  ! [kg]
                end if
#endif
            end do ! j
        end do ! i
        !$omp end parallel do

#ifdef with_budgets
        if ( apply_budget_global ) sum_emission(region,icd14c) = sum_emission(region,icd14c) + sum_emission_local
#endif

    end do ! i_cat

    ! Next add cosmogenic production of 14CO2
#ifdef with_budgets
    sum_emission_local = 0.0
#endif
    !$omp parallel do private(i,j,profile) &
    !$omp private(il, i_1x1, j_1x1, f_1x1, tp_pres) &
#ifdef with_budgets
    !$omp reduction(+:sum_emission_local) &
#endif
    !$omp schedule(static)
    do i = isr(region), ier(region)
        do j = jsr(region), jer(region)
            if ( zoomed(i,j) /= region ) cycle
            ! cosmo_prod(region)%field(i,j,year) contains the cosmogenic production over the entire column in
            ! Kg C.D/second, should be distributed across the layers where cosmo_distrib = 1, proportional to the airmass
            select case (cosmo_vert_profile)
                case (PRODUCTION_STRAT_STATIC, PRODUCTION_STRAT_TROP)
                    profile = cosmo_distrib * m(i,j,:)
                    profile = profile/sum(profile)

                case (PRODUCTION_STRAT_LAWRENCE)
                    tp_pres = 30000.0 - 21500.0 * cos(lli(region)%lat(j))**2 ! Tropopause pressure according to Lawrence et al, 2002
                    ! For all layers where the upper boundary is less than tp_pres, set profile to 1, 0 elsewhere
                    profile = merge(1.0, 0.0, phlb(i,j,2:lm(region)+1) .lt. tp_pres)
                    ! Do not put stuff in the mesosphere
                    profile(lm(region)) = 0.0
                    profile = profile * m(i,j,:)
                    profile = profile/sum(profile)

                case default
                    profile = m(i,j,:)
                    profile = profile/sum(profile)
            end select

            rm(i,j,:,icd14c) = rm(i,j,:,icd14c) + profile * dtime * cosmo_prod(region)%field(i,j,year)

            ! 1x1 flux
            if (write_flux1x1) then
                do il = 1, grid_translate_1x1(region)%cell(i,j)%N
                    i_1x1 = grid_translate_1x1(region)%cell(i,j)%ilist(il)
                    j_1x1 = grid_translate_1x1(region)%cell(i,j)%jlist(il)
                    f_1x1 = grid_translate_1x1(region)%cell(i,j)%frac(il)
                    flux1x1_3d%prod(i_1x1,j_1x1,:,flux1x1_tidx,icd14c) = flux1x1_3d%prod(i_1x1,j_1x1,:,flux1x1_tidx,icd14c) + &
                        f_1x1 * profile * dtime * cosmo_prod(region)%field(i,j,year)
                end do
            end if

#ifdef with_budgets
            if (apply_budget_global) then
                sum_emission_local = sum_emission_local + sum(profile * dtime * cosmo_prod(region)%field(i,j,year))
            end if
#endif
        end do
    end do
    !$omp end parallel do

#ifdef with_budgets
    if ( apply_budget_global ) sum_emission(region,icd14c) = sum_emission(region,icd14c) + sum_emission_local
#endif

    ! unlink:
    nullify( zoomed )
    nullify( m )
    nullify( rm )
    nullify( rzm )
    nullify( em )
    nullify( phlb )

    ! ok:
    status = 0

  end subroutine Emission_Fwd_Apply

end module Emission_Fwd_C_D14C

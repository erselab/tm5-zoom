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

module Emission_Fwd_CD13C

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

  ! --- const ------------------------------

  character(len=*), parameter        :: mname = 'Emission_Fwd_CD13C'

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

    !--- begin ------------------------------------------------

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
    use datetime,                only : date2tau
    use Emission_Data          , only : tracers_em_info
    use Emission_Data          , only : ref_emissions_apri
#ifdef with_budgets
    use budget_global          , only : budget_time_profile
    use budget_global,           only : budg_dat, nzon_vg, apply_budget_global, budemig, sum_emission
#endif
    use chem_param,              only : ich4, icd13c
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
    real, pointer       ::  rm(:,:,:,:)
    real, pointer       ::  rzm(:,:,:,:)
    real, pointer       ::  em(:,:,:), Del(:,:,:)
    integer             ::  itau_mid, idate_mid(6)
    type(TDate)         ::  tmid ! midpoint of tr(1) and tr(2)
    real                ::  x, dtime, sum_emission_local
    integer             ::  i_period, i_cat
    integer             ::  i_period_budget, i_period_dcycle
    integer             ::  nzone, nzone_v
    logical             ::  apply_dailycycle_tracer, apply_dailycycle_cat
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

    ! CD13C does not have emissions, only contributions from CH4 emissions
    ! CH4 might have a daily cycle
    apply_dailycycle_tracer = tracers_em_info(region)%tracer(ich4)%dailycycle%apply

    do i_cat = 1, tracers_em_info(region)%tracer(ich4)%n_cat
        ! calculate the time step index for daily cycle
        if (apply_dailycycle_tracer) then
            apply_dailycycle_cat = tracers_em_info(region)%tracer(ich4)%dailycycle%cycle_cat(i_cat)%apply
        else
            apply_dailycycle_cat = .false.
        end if

        if (apply_dailycycle_cat) i_period_dcycle = (idate_mid(4) * 3600 + idate_mid(5) * 60 + idate_mid(6)) / &
            tracers_em_info(region)%tracer(ich4)%dailycycle%cycle_cat(i_cat)%dtime + 1 ! this is the time index within one day

        call Time_Profile_Index( tracers_em_info(region)%tracer(ich4)%cat(i_cat)%time_profile, tmid, &
            i_period, status, at_left_side=.true. )
        IF_NOTOK_RETURN(status=1)

        em => ref_emissions_apri(region)%tracer(ich4)%cat(i_cat)%field(:,:,:,i_period)
        Del => ref_emissions_apri(region)%tracer(icd13c)%cat(i_cat)%field(:,:,:,i_period) ! capital delta for the source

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

                if (apply_dailycycle_cat) then
                    x = Del(i,j,1) * dtime * (em(i,j,1) + &
                        tracers_em_info(region)%tracer(ich4)%dailycycle%cycle_cat(i_cat)%anomaly(i,j,i_period_dcycle))
                else
                    x = Del(i,j,1) * em(i,j,1) * dtime   ! kg/cl/timestep
                end if

                rm(i,j,1,icd13c)  = rm(i,j,1,icd13c)  + x
#ifdef slopes
                rzm(i,j,1,icd13c) = rzm(i,j,1,icd13c) - x
#endif

                ! 1x1 flux
                if (write_flux1x1) then
                    do il = 1, grid_translate_1x1(region)%cell(i,j)%N
                        i_1x1 = grid_translate_1x1(region)%cell(i,j)%ilist(il)
                        j_1x1 = grid_translate_1x1(region)%cell(i,j)%jlist(il)
                        f_1x1 = grid_translate_1x1(region)%cell(i,j)%frac(il)
                        flux1x1_3d%prod(i_1x1,j_1x1,1,flux1x1_tidx,icd13c) = flux1x1_3d%prod(i_1x1,j_1x1,1,flux1x1_tidx,icd13c) + f_1x1 * x
                    end do
                end if

                ! budget
#ifdef with_budgets
                if ( apply_budget_global ) then

                    !global budget
                    nzone = budg_dat(region)%nzong(i,j)
                    nzone_v = nzon_vg(1)

                    budemig(nzone,nzone_v,icd13c,i_period_budget) = budemig(nzone,nzone_v,icd13c,i_period_budget) + x ! [kg]
                    sum_emission_local = sum_emission_local + x  ! [kg]
                end if
#endif
            end do ! j
        end do ! i
        !$omp end parallel do

#ifdef with_budgets
        if ( apply_budget_global ) sum_emission(region,icd13c) = sum_emission(region,icd13c) + sum_emission_local
#endif

    end do ! i_cat

    ! unlink:
    nullify( zoomed )
    nullify( rm, rzm )
    nullify( em, Del )

    ! ok:
    status = 0

  end subroutine Emission_Fwd_Apply

end module Emission_Fwd_CD13C

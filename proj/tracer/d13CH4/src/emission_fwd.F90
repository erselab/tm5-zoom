!###############################################################################
!
!  Emisisons for forward run.
!
!### macro's ###################################################################
!
#define TRACEBACK write (gol,'("in ",a," (",a,", line",i5,")")') rname, __FILE__, __LINE__; call goErr
#define IF_NOTOK_RETURN(action) if (status/=0) then; TRACEBACK; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; TRACEBACK; action; return; end if
#include "tm5.inc"

module Emission_Fwd

    use GO, only : gol, goErr, goPr

    implicit none

    private

    public :: Emission_Fwd_Init
    public :: Emission_Fwd_Setup
    public :: Emission_Fwd_Apply
    public :: Emission_Fwd_Done
    public :: Emission_Fwd_After_Read

    character(len=*), parameter   :: mname = 'Emission_Fwd'

    ! timers:
    integer ::  itim_emission

contains

    subroutine Emission_Fwd_Init( status )

        use GO,                  only : GO_Timer_Def

        integer, intent(out)        :: status
        character(len=*), parameter :: rname = mname//'/Emission_Fwd_Init'

        status = 0

        ! define timers:
        call GO_Timer_Def( itim_emission, 'emission', status )
        IF_NOTOK_RETURN(status=1)

    end subroutine Emission_Fwd_Init

    subroutine Emission_Fwd_After_Read(status)

        character(len=*), parameter :: rname = mname//'/Emission_Fwd_After_Read'
        integer, intent(out)        :: status

        status = 0

    end subroutine Emission_Fwd_After_Read

    subroutine Emission_Fwd_Done(status)

        character(len=*), parameter :: rname = mname//'/Emission_Fwd_Done'
        integer, intent(out)        :: status

        status = 0

    end subroutine Emission_Fwd_Done

    subroutine Emission_Fwd_Setup( status )

        ! --- modules ------------------------------

        use GO                     , only : Readrc
        use dims                   , only : nregions
        use dims                   , only : isr, ier, jsr, jer
        use dims                   , only : sec_normal_year, itaui, itaue
        use global_data            , only : rcF
        use global_data            , only : region_dat
        use datetime               , only : time_window, get_num_days
        use Emission_Data          , only : tracers_em_info
        use Emission_Data          , only : ref_emissions_apri
        use Emission_Read_PyShell  , only : Read_Emissions_From_PyShell
        use chem_param,              only : ntracet

        ! --- in/out ----------------------------------------------

        integer, intent(out)             :: status

        ! --- const ------------------------------

        character(len=*), parameter      :: rname = mname//'/Emission_Fwd_Setup'

        !--- local ------------------------------------------------

        integer                         :: i_period, n_day, i_cat, n_cat, month, year
        integer                         :: region, i, j, itrac
        real                            :: tot
        integer,dimension(:,:), pointer :: zoomed
        character(len=8)                :: tracer_name

        !--- begin ------------------------------------------------

        call Read_Emissions_From_PyShell ( tracers_em_info, time_window, ref_emissions_apri, status )
        IF_NOTOK_RETURN(status=1)

        ! Check whether whole emission array has been filled
        do itrac = 1, ntracet
            do region = 1, nregions
                do i_cat = 1, tracers_em_info(region)%tracer(itrac)%n_cat
                    print *, 'checking region:', region, 'i_cat', i_cat, 'nperiod:',&
                        tracers_em_info(region)%tracer(itrac)%cat(i_cat)%time_profile%n_period
                    tot = 0.0
                    do i_period = 1, tracers_em_info(region)%tracer(itrac)%cat(i_cat)%time_profile%n_period
                        tot = tot + sum( ref_emissions_apri(region)%tracer(itrac)%cat(i_cat)%field(:,:,:,i_period) )
                    end do
                    print *, "total over periods, for tracer ",tracers_em_info(region)%tracer(itrac)%name,":", tot
                    if ( tot == 0.0 ) then
                        write (gol,'("WARNING - found zero emissions in region for category ",i2,", region", i3)') i_cat, region; call goErr
                        TRACEBACK;
                    end if
                end do
            end do
        end do

        ! ok
        status = 0

    end subroutine Emission_Fwd_Setup

    subroutine Emission_Fwd_Apply(region, status)

!        use Emission_Fwd_CH4,   only : Apply_emis_CH4 => Emission_Fwd_Apply
!        use Emission_Fwd_C13CH4, only : Apply_emis_C13CH4 => Emission_Fwd_Apply
        use GO,                 only : GO_Timer_Start, GO_Timer_End

        character(len=*), parameter :: rname = mname//'/Emission_Fwd_Apply'
        integer, intent(out)        :: status
        integer, intent(in)         :: region

        call GO_Timer_Start( itim_emission, status )
        IF_NOTOK_RETURN(status=1)

        call apply_surface_emissions_fwd(region, status)
        IF_NOTOK_RETURN(status=1)

        call GO_Timer_End( itim_emission, status )
        IF_NOTOK_RETURN(status=1)

    end subroutine Emission_Fwd_Apply

    subroutine apply_surface_emissions_fwd(region, status)
        use dims,               only : adv_scheme, im, jm, tref, itau
        use dims,               only : isr, jsr, ier, jer
        use global_data,        only : mass_dat, region_dat, conv_dat
        use datetime,           only : tau2date
        use chem_param,         only : ntracet
        use emission_data,      only : tracers_em_info, ref_emissions_apri
        use go,                 only : time_profile_index, newdate
        use budget_global,      only : budg_dat, nzon_vg, apply_budget_global, budemig, sum_emission, budget_time_profile
        use legacy
        use meteodata,          only : temper_dat, blh_dat

        integer, intent(in)              :: region
        integer, intent(out)             :: status
        character(len=*), parameter      :: rname = mname//'/apply_surface_emissions_fwd'
        integer, pointer    :: zoomed(:,:)
        real, pointer       :: m(:,:,:), t(:,:,:)
        real, pointer       :: rm(:,:,:,:), rzm(:,:,:,:), em(:,:,:,:)
        real, pointer       :: blh(:,:)
        real, allocatable   :: emfac(:,:,:)
        real                :: dtime, x
        integer             :: ncat, ii, jj
        integer             :: idater(6)
        integer             :: itrac, icat, i_period, year, month, day
        integer             :: i_period_budget, nzone, nzone_v

        ! check :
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
        t      => temper_dat(region)%data
        blh    => blh_dat(region)%data(:,:,1)


        ! timestep emissions
        dtime = real( nsrce ) / ( 2*tref(region) )

        ! convert time to 6 valued array:
        call tau2date( itau, idater )

        ! get period index for budgets:
        if (apply_budget_global) then
            call time_profile_index(budget_time_profile, newdate(time6=idater), i_period_budget, status, at_left_side=.true.)
            IF_NOTOK_RETURN(status=1)
        endif

        ! loop over tracers:
        do itrac = 1, ntracet
            allocate(emfac(im(region),jm(region),1))
            ! loop over emission categories
            ncat = tracers_em_info(region)%tracer(itrac)%n_cat
            do icat = 1, ncat
                em => ref_emissions_apri(region)%tracer(itrac)%cat(icat)%field
                call Time_Profile_Index(tracers_em_info(region)%tracer(itrac)%cat(icat)%time_profile,NewDate(time6=idater), i_period, status, at_left_side=.true.)
                year  = idater(1)
                month = idater(2)
                day   = idater(3)
                emfac = em(:,:,:,i_period)   ! kg/cl/s
                do jj = jsr(region), jer(region)
                    do ii = isr(region), ier(region)
                        if ( zoomed(ii,jj) /= region ) cycle
                        x = emfac(ii,jj,1) * dtime   ! kg/cl/timestep
                        rm(ii,jj,1,itrac)  = rm(ii,jj,1,itrac)  + x
#ifdef slopes
                        rzm(ii,jj,1,itrac) = rzm(ii,jj,1,itrac) - x
#endif

                        ! budget:
                        if (apply_budget_global) then
                            nzone = budg_dat(region)%nzong(ii,jj)
                            nzone_v = nzon_vg(1)
                            budemig(nzone,nzone_v,itrac,i_period_budget) = budemig(nzone,nzone_v,itrac,i_period_budget)+x
                            sum_emission(region,itrac) = sum_emission(region,itrac)+x
                        endif
                    enddo 
                enddo
            enddo
            deallocate(emfac)
        enddo

        nullify(zoomed, rm, rzm, em, t, blh)

        status = 0

    end subroutine apply_surface_emissions_fwd

end module Emission_Fwd

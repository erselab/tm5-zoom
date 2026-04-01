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

module Emission_Adj_CD13C

  use GO, only : gol, goErr, goPr

  use emission_data,        only : adj_emissions

  implicit none

  ! --- in/out -----------------------------

  private

  ! public routines
  public :: Emission_Adj_Init
  public :: Emission_Adj_Apply
  public :: Emission_Adj_Done

  ! --- const ------------------------------

  character(len=*), parameter        :: mname = 'Emission_Adj_CD13C'


  ! --- var ------------------------------------

contains

  !---------------------------------------------------------
  ! allocate adjoint emission fields
  !---------------------------------------------------------

  subroutine Emission_Adj_Init( status )

    ! --- modules ------------------------------
    implicit none

    ! --- in/out ----------------------------------------------

    integer, intent(out)             :: status

    ! --- const -----------------------------------------------

    character(len=*), parameter      :: rname = mname//'/Emission_Adj_Init'

    !--- local ------------------------------------------------

    !--- begin ------------------------------------------------

    ! ok
    status = 0

  end subroutine Emission_Adj_Init


  !---------------------------------------------------------
  ! Finish adjoint emission application
  !---------------------------------------------------------

  subroutine Emission_Adj_Done( status )

    ! --- modules ---------------------------------------------

    use dims,                   only : nregions

    implicit none

    ! --- in/out ----------------------------------------------

    integer, intent(out)             :: status

    ! --- const -----------------------------------------------

    character(len=*), parameter      :: rname = mname//'/Emission_Adj_Done'

    !--- local ------------------------------------------------

    integer                         :: region

    !--- begin ------------------------------------------------

    ! ok
    status = 0

  end subroutine Emission_Adj_Done

  !---------------------------------------------------------
  ! o Apply adjoint emissions
  !---------------------------------------------------------

  subroutine Emission_Adj_Apply( region, tr, status )

    ! --- modules ------------------------------

    use GO,                     only : TDate, Get, rTotal, Time_Profile_Index
    use Go,                     only : operator(-), operator(+), operator(/)
    use dims,                   only : im, jm, isr, ier, jsr, jer, lm
    use dims,                   only : adv_scheme
    use global_data,            only : mass_dat, region_dat
    use Emission_Data,          only : tracers_em_info, ref_emissions_apri
    use chem_param,             only : ich4, icd13c

    implicit none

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
    real, pointer       ::  adj_em(:,:,:), Del(:,:,:)
    real                ::  x
    type(TDate)         ::  tread
    integer             ::  idater(6)
    real                ::  dtime
    integer             ::  year, month, day
    integer             ::  i_cat, i_day
    integer             ::  i_period, i_period_dcycle
    logical             ::  apply_dailycycle_tracer, apply_dailycycle_cat
    integer             ::  dailycycle_type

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

    ! timestep emissions
    dtime = abs(rTotal( tr(2) - tr(1), 'sec' ))

    ! mid time:
    tread = tr(1) + (tr(2)-tr(1))/2

    ! current time values:
    call Get( tread, year=year, month=month, day=day )

    ! CD13C does not have emissions, only contributions from CH4 emissions
    ! CH4 might have a daily cycle
    apply_dailycycle_tracer = tracers_em_info(region)%tracer(ich4)%dailycycle%apply
    dailycycle_type = tracers_em_info(region)%tracer(ich4)%dailycycle%dtype

    ! for a simple additive daily cycle, the adjoint is unaffected
    apply_dailycycle_tracer = apply_dailycycle_tracer .and. (dailycycle_type /= 1)

    ! Add forcing to the adjoint tracer of CH4
    do i_cat = 1, tracers_em_info(region)%tracer(ich4)%n_cat
        ! calculate the time step index for daily cycle
        if (apply_dailycycle_tracer) then
            apply_dailycycle_cat = tracers_em_info(region)%tracer(ich4)%dailycycle%cycle_cat(i_cat)%apply
        else
            apply_dailycycle_cat = .false.
        end if

        ! if we do need to worry about the daily cycle, raise an error message because that has not been coded yet
        if (apply_dailycycle_cat) then
            write(gol, '("Category ", i1, " of CH4 seems to have a non-additive daily cycle")') i_cat ; call goErr
            write(gol, '("The adjoint of that in emission_adj_cd13c.F90 has not been coded yet")') ; call goErr
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if

        ! get period index:
        call Time_Profile_Index( tracers_em_info(region)%tracer(ich4)%cat(i_cat)%time_profile, tread, i_period, status, at_left_side=.true. )
        IF_NOTOK_RETURN(status=1)

        adj_em  => adj_emissions(region)%tracer(ich4)%cat(i_cat)%field(:,:,:,i_period)
        Del => ref_emissions_apri(region)%tracer(icd13c)%cat(i_cat)%field(:,:,:,i_period) ! capital delta for the source

        !$omp parallel do private(i,j,x) schedule(static)
        do i = isr(region), ier(region)
            do j = jsr(region), jer(region)

                if ( zoomed(i,j) /= region ) cycle
                ! forward code:
                !
                ! x = Del(i,j,1) * dtime * (em(i,j,1) + daily cycle stuff)
                ! rm(i,j,1,icd13c)  = rm(i,j,1,icd13c)  + x
                x = dtime * Del(i,j,1)
                adj_em(i,j,1) = adj_em(i,j,1) + adj_rm(i,j,1,icd13c) * x
#ifdef slopes
                adj_em(i,j,1) = adj_em(i,j,1) - adj_rzm(i,j,1,icd13c) * x
#endif
            end do ! j
        end do ! i
        !$omp end parallel do

        nullify(adj_em, Del)
    end do ! i_cat

    ! CD13C does not have any emissions of its own that need optimizing, so no need to calculate/write its own adjoint emissions

    ! unlink:
    nullify( zoomed )
    nullify( adj_rm  )
    nullify( adj_rzm )

    ! ok:
    status = 0

  end subroutine Emission_Adj_Apply

end module Emission_Adj_CD13C

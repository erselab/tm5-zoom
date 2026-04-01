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

module Emission_Adj_CH4

  use GO, only : gol, goErr, goPr

  use emission_data, only : adj_emissions

  implicit none

  ! --- in/out -----------------------------

  private

  ! public routines
  public :: Emission_Adj_Init
  public :: Emission_Adj_Apply
  public :: Emission_Adj_Done

  ! --- const ------------------------------

  character(len=*), parameter        :: mname = 'Emission_Adj_CH4'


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
    implicit none

    ! --- in/out ----------------------------------------------

    integer, intent(out)             :: status

    ! --- const -----------------------------------------------

    character(len=*), parameter      :: rname = mname//'/Emission_Adj_Done'

    !--- local ------------------------------------------------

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
    use dims,                   only : itaui
    use dims,                   only : adv_scheme, newsrun
    use global_data,            only : mass_dat, region_dat
    use datetime,               only : date2tau, get_num_days
    use Emission_Data,          only : tracers_em_info
    use Emission_Read_PyShell,  only : read_dailycycle, close_dailycycle
    use chem_param,             only : ich4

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
    real, pointer       ::  adj_em(:,:,:,:)
    real                ::  x
    type(TDate)         ::  tread
    real                ::  dtime
    integer             ::  iw, itau_mid
    integer             ::  i_cat, i_day, idate_mid(6)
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
    call Get(tread, time6=idate_mid)
    call date2tau(idate_mid, itau_mid)

    ! read the daily cycle, if necessary
    apply_dailycycle_tracer = tracers_em_info(region)%tracer(ich4)%dailycycle%apply
    dailycycle_type = tracers_em_info(region)%tracer(ich4)%dailycycle%dtype

    ! for a simple additive daily cycle, the adjoint is unaffected
    apply_dailycycle_tracer = apply_dailycycle_tracer .and. (dailycycle_type /= 1)

    if (apply_dailycycle_tracer) then
        ! find out the day number
        i_day = get_num_days(itaui, itau_mid)
        if ( .not. tracers_em_info(region)%tracer(ich4)%dailycycle%day_opened(i_day) ) then
            ! close_dailycycle only needs the date to write the emissions applied, in case verbose_debug_output is defined
            ! in that case, we should pass a date that's a little before itaur(region), otherwise the emission applied on day 1
            ! gets written to a file with a filename corresponding to day 2
            if ( .not. newsrun ) call close_dailycycle(region, ich4)
            call read_dailycycle(i_day, idate_mid, region, ich4, status)
            IF_NOTOK_RETURN(status=1)
        end if
    end if

    ! ~ loop over categories:
    do i_cat = 1, tracers_em_info(region)%tracer(ich4)%n_cat

      ! short:
      adj_em  => adj_emissions(region)%tracer(ich4)%cat(i_cat)%field   !  kg/cl/s or factor around 0.0 or 1.0

      ! calculate the time step index for daily cycle
      if (apply_dailycycle_tracer) then
        apply_dailycycle_cat = tracers_em_info(region)%tracer(ich4)%dailycycle%cycle_cat(i_cat)%apply
      else
        apply_dailycycle_cat = .false.
      end if

      if (apply_dailycycle_cat) i_period_dcycle = (idate_mid(4) * 3600 + idate_mid(5) * 60 + idate_mid(6)) / &
        tracers_em_info(region)%tracer(ich4)%dailycycle%cycle_cat(i_cat)%dtime + 1 ! This points to the time index within one day

      ! get period index:
      call Time_Profile_Index( tracers_em_info(region)%tracer(ich4)%cat(i_cat)%time_profile, tread, i_period, status, at_left_side=.true. )
      IF_NOTOK_RETURN(status=1)

      ! em contains real emissions in kg/cl/s
      !   c(t+dt) = c(t) + em dt
      !
      ! Emission operator:
      !
      !  c(t+dt) = c(t) + em(t) dt
      !
      ! where :
      !   c   : tracer mass [kg cl-1]
      !   em  : emission field [kg cl-1 s-1] for a specific time
      !   dt  : time step (s)
      !
      ! In matrix form:
      !
      !  [ c  ]   [ I   dt ] [ c  ]
      !  [    ] = [        ] [    ]
      !  [ em ]   [ O    I ] [ em ]
      !
      ! Adjoint:
      !
      !  [ adj_c  ]   [ I   O ] [ adj_c  ]
      !  [        ] = [       ] [        ]
      !  [ adj_em ]   [ dt  I ] [ adj_em ]
      !
      ! where:
      !   adj_c   : adjoint concentration [cl kg-1]
      !   adj_em  : adjoint emission field [cl s kg-1]
      !
      ! which gives the adjoint operator:
      !
      !   adj_em =  adj_c dt  +  adj_em
      !
        !$omp parallel do private(i,j,x) schedule(static)
         do i = isr(region), ier(region)
           do j = jsr(region), jer(region)


             if ( zoomed(i,j) /= region ) cycle

             if (apply_dailycycle_cat) then
                select case (dailycycle_type)
                    case (0)
                        x = dtime * tracers_em_info(region)%tracer(ich4)%dailycycle%cycle_cat(i_cat)%scaling(i,j,i_period_dcycle)
                    case (1)
                        x = dtime
                end select
             else
                x = dtime
             end if

             adj_em(i,j,1,i_period) = adj_em(i,j,1,i_period) + adj_rm (i,j,1,ich4) * x
#ifdef slopes
             adj_em(i,j,1,i_period) = adj_em(i,j,1,i_period) - adj_rzm(i,j,1,ich4) * x
#endif

           end do ! j
         end do ! i
        !$omp end parallel do

      nullify( adj_em  )

    end do ! i_cat

    ! unlink:
    nullify( zoomed )
    nullify( adj_rm  )
    nullify( adj_rzm )

    ! ok:
    status = 0

  end subroutine Emission_Adj_Apply

end module Emission_Adj_CH4

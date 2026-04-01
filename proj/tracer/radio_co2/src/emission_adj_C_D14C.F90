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

module Emission_Adj_C_D14C

  use GO, only : gol, goErr, goPr

  use emission_data,        only : adj_emissions
  use Emission_Fwd_C_D14C,  only : atmos_del, fossil_del

  implicit none

  ! --- in/out -----------------------------

  private

  ! public routines
  public :: Emission_Adj_Init
  public :: Emission_Adj_Apply
  public :: Emission_Adj_Done

  ! --- const ------------------------------

  character(len=*), parameter        :: mname = 'Emission_Adj_C_D14C'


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

    use Emission_fwd_C_D14C,    only : cosmo_prod, cosmo_distrib
    use dims,                   only : nregions

    implicit none

    ! --- in/out ----------------------------------------------

    integer, intent(out)             :: status

    ! --- const -----------------------------------------------

    character(len=*), parameter      :: rname = mname//'/Emission_Adj_Done'

    !--- local ------------------------------------------------

    integer                         :: region

    !--- begin ------------------------------------------------

    do region = 1, nregions
        if (allocated(cosmo_prod(region)%field)) deallocate(cosmo_prod(region)%field)
    end do

    if (allocated(cosmo_distrib)) deallocate(cosmo_distrib)
    if (allocated(atmos_del)) deallocate(atmos_del)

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
    use Emission_Data,          only : tracers_em_info
    use chem_param,             only : icd14c, ico2nat, ico2ff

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
    integer             ::  idater(6)
    real                ::  dtime
    integer             ::  year, month, day
    integer             ::  i_cat, i_day
    integer             ::  i_period, i_period_dcycle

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

    ! First add forcing to the adjoint tracer of CO2_ff
    do i_cat = 1, tracers_em_info(region)%tracer(ico2ff)%n_cat
        adj_em  => adj_emissions(region)%tracer(ico2ff)%cat(i_cat)%field
        ! get period index:
        call Time_Profile_Index( tracers_em_info(region)%tracer(ico2ff)%cat(i_cat)%time_profile, tread, i_period, &
            status, at_left_side=.true. )
        IF_NOTOK_RETURN(status=1)

        !$omp parallel do private(i,j,x) schedule(static)
        do i = isr(region), ier(region)
            do j = jsr(region), jer(region)

                if ( zoomed(i,j) /= region ) cycle
                ! forward code:
                !
                ! x = fossil_del * dtime * (em(i,j,1) + possible daily cycle)
                ! rm(i,j,1,icd14c) = rm(i,j,1,icd14c) + x
                !
                x = dtime * fossil_del
                adj_em(i,j,1,i_period) = adj_em(i,j,1,i_period) + adj_rm(i,j,1,icd14c) * x
#ifdef slopes
                adj_em(i,j,1,i_period) = adj_em(i,j,1,i_period) - adj_rzm(i,j,1,icd14c) * x
#endif
            end do ! j
        end do ! i
        !$omp end parallel do
        nullify(adj_em)
    end do ! i_cat

    ! Now add forcing to the adjoint tracer of CO2_nat
    do i_cat = 1, tracers_em_info(region)%tracer(ico2nat)%n_cat
        adj_em  => adj_emissions(region)%tracer(ico2nat)%cat(i_cat)%field
        ! get period index:
        call Time_Profile_Index( tracers_em_info(region)%tracer(ico2nat)%cat(i_cat)%time_profile, tread, i_period, &
            status, at_left_side=.true. )
        IF_NOTOK_RETURN(status=1)

        !$omp parallel do private(i,j,x) schedule(static)
        do i = isr(region), ier(region)
            do j = jsr(region), jer(region)

                if ( zoomed(i,j) /= region ) cycle
                ! forward code:
                !
                ! x = atmos_del(year)%Del(month) * dtime * (em(i,j,1) + daily cycle stuff)
                ! rm(i,j,1,icd14c)  = rm(i,j,1,icd14c)  + x
                x = dtime * atmos_del(year)%Del(month)
                adj_em(i,j,1,i_period) = adj_em(i,j,1,i_period) + adj_rm(i,j,1,icd14c) * x
#ifdef slopes
                adj_em(i,j,1,i_period) = adj_em(i,j,1,i_period) - adj_rzm(i,j,1,icd14c) * x
#endif
            end do ! j
        end do ! i
        !$omp end parallel do
        nullify(adj_em)
    end do ! i_cat

    ! ~ loop over categories:
    do i_cat = 1, tracers_em_info(region)%tracer(icd14c)%n_cat
      ! short:
      adj_em  => adj_emissions(region)%tracer(icd14c)%cat(i_cat)%field   !  kg/cl/s or factor around 0.0 or 1.0
      ! get period index:
      call Time_Profile_Index( tracers_em_info(region)%tracer(icd14c)%cat(i_cat)%time_profile, tread, i_period, status, at_left_side=.true. )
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

                x = dtime

                adj_em(i,j,1,i_period) = adj_em(i,j,1,i_period) + adj_rm (i,j,1,icd14c) * x
#ifdef slopes
                adj_em(i,j,1,i_period) = adj_em(i,j,1,i_period) - adj_rzm(i,j,1,icd14c) * x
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

end module Emission_Adj_C_D14C

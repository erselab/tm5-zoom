!### macro's ###################################################################
!
#define TRACEBACK write (gol,'("in ",a," (",a,", line",i5,")")') rname, __FILE__, __LINE__; call goErr
#define IF_NOTOK_RETURN(action) if (status/=0) then; TRACEBACK; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; TRACEBACK; action; return; end if
!
!###############################################################################
#include "tm5.inc"

module adj_chemistry

  use dims,                     only : nregions
  use chem_param,               only : d3_data,ntrace
  use go,                       only : gol, goErr
  use chemistry,                only : itim_chemistry
  use read_OH_field,            only : OH_scale

  implicit none

  ! --- in/out -----------------------------

  private

  public :: adj_Chemistry_Init, adj_Chemistry_Step, adj_Chemistry_Done

  ! --- const ------------------------------

  character(len=*), parameter        :: mname = 'module adj_chemistry'

  ! --- var --------------------------------
  ! It seems that during the adjoint run, mass_dat(region=3)%phlb_t is set to zero. This could be a bug,
  ! but right now I want to work around it instead of fixing it. So we will use a 'climatological phlb'.
  !type(d3_data), dimension(nregions), target    :: phlb_clim
  ! Array for holding OH number density in case where it's specified as mole fraction or something else
!  type(d3_data), dimension(nregions), target    :: OH_num_density

contains

subroutine adj_Chemistry_Init( status )

    !---------------------------------------------------------
    ! Initialize CH4 chemistry:
    !  o calculate reaction rate
    !  o read OH field
    !---------------------------------------------------------

    ! --- modules ------------------------------

    use chemistry,              only : Chemistry_Init

    ! --- in/out ----------------------------------------------

    integer, intent(out)             :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'/Init'

    !--- local ------------------------------------------------

    !--- begin ------------------------------------------------

    call Chemistry_Init(status)
    IF_NOTOK_RETURN(status=1)

    status = 0

end subroutine Adj_Chemistry_Init

subroutine adj_Chemistry_Step( region, tr, status )

    !---------------------------------------------------------
    ! Do CH4 chemistry
    !---------------------------------------------------------

    ! --- modules ------------------------------

    use chemistry,              only : calculate_loss_rates_by_reaction
    use GO,                     only : GO_Timer_Start, GO_Timer_End
    use chem_param,             only : nreac, ntracet, ich4, icd13c
    use dims,                   only : im, jm, lm, isr, ier, jsr, jer, tref
    use global_data,            only : mass_dat, region_dat
    use Go,                     only : TDate, operator(-), rTotal

    ! --- in/out ----------------------------------------------

    integer, intent(in)             :: region
    type(TDate), intent(in)         :: tr(2)
    integer, intent(out)            :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'Adj_Chemistry_Step'

    !--- local ------------------------------------------------

    real, allocatable                   :: ch4_loss(:,:,:,:), cd13c_loss(:,:,:,:)
    real, allocatable                   :: A11(:,:), A22(:,:)
    integer, dimension(:,:), pointer    :: zoomed
    real, dimension(:,:,:,:), pointer   :: rm
#ifdef slopes
    real, dimension(:,:,:,:), pointer   :: rxm, rym, rzm
#endif
    integer                             :: is, ie, js, je, lmr, i, j, ireac
    real                                :: dtime

    !--- begin ------------------------------------------------

    call GO_Timer_Start( itim_chemistry, status )
    IF_NOTOK_RETURN(status=1)

    ! local dimensions:
    lmr = lm(region)
    is = isr(region) ; ie = ier(region)
    js = jsr(region) ; je = jer(region)

    ! Initializations/Shortcuts

    dtime = abs(rTotal( tr(2) - tr(1), 'sec' ))

    rm => mass_dat(region)%rm_t
#ifdef slopes
    rxm => mass_dat(region)%rxm_t
    rym => mass_dat(region)%rym_t
    rzm => mass_dat(region)%rzm_t
#endif

    zoomed => region_dat(region)%zoomed

    allocate(ch4_loss(is:ie, js:je, lmr, nreac), cd13c_loss(is:ie, js:je, lmr, nreac))

    call calculate_loss_rates_by_reaction(region, tr, ch4_loss, cd13c_loss, status)
    IF_NOTOK_RETURN(status=1)

    ! Now adjust the adjoint tracer masses
    !$omp parallel private(A11, A22, i, j, ireac)
    allocate(A11(js:je, lmr), A22(js:je, lmr))
    !$omp do schedule(dynamic)
    do i = is, ie
        A11 = exp(-sum(  ch4_loss(i,:,:,:), dim=3) * dtime) ! sum over all reactions
        A22 = exp(-sum(cd13c_loss(i,:,:,:), dim=3) * dtime) ! sum over all reactions
        do j = js, je
            if (zoomed(i,j) /= region) cycle
            ! foward code is:
            ! rm(i,j,:,iCH4)   = rm(i,j,:,iCH4)   * A11(j,:)
            ! rm(i,j,:,iCD13C) = rm(i,j,:,iCD13C) * A22(j,:) + rm(i,j,:,iCH4) * (A22(j,:)-A11(j,:))
            ! rxm(i,j,:,iCH4)   = rxm(i,j,:,iCH4)   * A11(j,:)
            ! rym(i,j,:,iCH4)   = rym(i,j,:,iCH4)   * A11(j,:)
            ! rzm(i,j,:,iCH4)   = rzm(i,j,:,iCH4)   * A11(j,:)
            ! rxm(i,j,:,iCD13C) = rxm(i,j,:,iCD13C) * A22(j,:) + rxm(i,j,:,iCH4) * (A22(j,:)-A11(j,:))
            ! rym(i,j,:,iCD13C) = rym(i,j,:,iCD13C) * A22(j,:) + rym(i,j,:,iCH4) * (A22(j,:)-A11(j,:))
            ! rzm(i,j,:,iCD13C) = rzm(i,j,:,iCD13C) * A22(j,:) + rzm(i,j,:,iCH4) * (A22(j,:)-A11(j,:))
            ! which can be written as:
            ! --           --   --                                                       -- --           --
            ! | rm(ich4)    |   |   A11     0      0      0      0      0      0      0   | | rm(ich4)    |
            ! | rm(icd13c)  |   | A22-A11  A22     0      0      0      0      0      0   | | rm(icd13c)  |
            ! | rxm(ich4)   |   |    0      0     A11     0      0      0      0      0   | | rxm(ich4)   |
            ! | rym(ich4)   | = |    0      0      0     A11     0      0      0      0   | | rym(ich4)   |
            ! | rzm(ich4)   |   |    0      0      0      0     A11     0      0      0   | | rzm(ich4)   |
            ! | rxm(icd13c) |   |    0      0   A22-A11   0      0     A22     0      0   | | rxm(icd13c) |
            ! | rym(icd13c) |   |    0      0      0   A22-A11   0      0     A22     0   | | rym(icd13c) |
            ! | rzm(icd13c) |   |    0      0      0      0   A22-A11   0      0     A22  | | rzm(icd13c) |
            ! --           --   --                                                       -- --           --
            ! so the adjoint will be the transpose of this matrix:
            ! --               --   --                                                      -- --               --
            ! | adj_rm(ich4)    |   | A11  A22-A11   0      0      0      0      0      0    | | adj_rm(ich4)    |
            ! | adj_rm(icd13c)  |   |  0     A22     0      0      0      0      0      0    | | adj_rm(icd13c)  |
            ! | adj_rxm(ich4)   |   |  0      0     A11     0      0   A22-A11   0      0    | | adj_rxm(ich4)   |
            ! | adj_rym(ich4)   | = |  0      0      0     A11     0      0   A22-A11   0    | | adj_rym(ich4)   |
            ! | adj_rzm(ich4)   |   |  0      0      0      0     A11     0      0   A22-A11 | | adj_rzm(ich4)   |
            ! | adj_rxm(icd13c) |   |  0      0      0      0      0     A22     0      0    | | adj_rxm(icd13c) |
            ! | adj_rym(icd13c) |   |  0      0      0      0      0      0     A22     0    | | adj_rym(icd13c) |
            ! | adj_rzm(icd13c) |   |  0      0      0      0      0      0      0     A22   | | adj_rzm(icd13c) |
            ! --               --   --                                                      -- --               --
#ifdef slopes
            rzm(i,j,:,icd13c) = A22(j,:) * rzm(i,j,:,icd13c)
            rym(i,j,:,icd13c) = A22(j,:) * rym(i,j,:,icd13c)
            rxm(i,j,:,icd13c) = A22(j,:) * rxm(i,j,:,icd13c)
            rzm(i,j,:,ich4)   = A11(j,:) * rzm(i,j,:,ich4) + (A22(j,:)-A11(j,:)) * rzm(i,j,:,icd13c)
            rym(i,j,:,ich4)   = A11(j,:) * rym(i,j,:,ich4) + (A22(j,:)-A11(j,:)) * rym(i,j,:,icd13c)
            rxm(i,j,:,ich4)   = A11(j,:) * rxm(i,j,:,ich4) + (A22(j,:)-A11(j,:)) * rxm(i,j,:,icd13c)
#endif
            rm(i,j,:,icd13c)  = A22(j,:) * rm(i,j,:,icd13c)
            rm(i,j,:,ich4)    = A11(j,:) * rm(i,j,:,ich4) + (A22(j,:)-A11(j,:)) * rm(i,j,:,icd13c)
        end do ! j
    end do ! i
    !$omp end do
    deallocate(A11, A22)
    !$omp end parallel

    nullify(zoomed)
    nullify(rm, rxm, rym, rzm)

    call GO_Timer_End( itim_chemistry, status )
    IF_NOTOK_RETURN(status=1)

    ! ok
    status = 0

end subroutine Adj_Chemistry_Step


subroutine adj_Chemistry_Done(status)

    !---------------------------------------------------------
    ! Finish CH4 chemistry
    !---------------------------------------------------------

    ! --- modules ------------------------------
    use chemistry,              only : Chemistry_Done

    ! --- in/out ----------------------------------------------
    integer, intent(out)    :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'/Done'

    !--- local ------------------------------------------------

    !--- begin ------------------------------------------------

    call Chemistry_Done(status)
    IF_NOTOK_RETURN(status=1)

    status = 0

end subroutine Adj_Chemistry_Done

end module adj_chemistry

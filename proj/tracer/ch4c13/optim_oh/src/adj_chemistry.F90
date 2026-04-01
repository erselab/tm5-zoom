#include "tm5.inc"
#include "macros.h"

module adj_chemistry

  use dims,                     only : nregions
  use chem_param,               only : d3_data, ntrace
  use go,                       only : gol, goErr, goPr
  use chemistry,                only : itim_chemistry, vary_oh_sink, T_variable_scalar, calculate_oh_timestep, oh_variation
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
   type(T_variable_scalar) :: oh_adjoint

contains

subroutine adj_Chemistry_Init( status )

    !---------------------------------------------------------
    ! Initialize CH4 chemistry:
    !  o calculate reaction rate
    !  o read OH field
    !---------------------------------------------------------

    ! --- modules ------------------------------

    use chemistry,          only : Chemistry_Init
    use GO,                 only : GO_Timer_Def, ReadRc
    use global_data,        only : rcF

    ! --- in/out ----------------------------------------------

    integer, intent(out)             :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'/Init'

    !--- local ------------------------------------------------
    integer :: num_months

    !--- begin ------------------------------------------------
    write(gol, '(a, ": entering")') rname ; call goPr

    call Chemistry_Init(status)
    IF_NOTOK_RETURN(status=1)

    if (vary_oh_sink) then
       ! allocate oh_adjoint based on the shape of oh_variation
       num_months = oh_variation%n_ym
       allocate(oh_adjoint%scalar(num_months))
       allocate(oh_adjoint%year_month(num_months,2))
       oh_adjoint%year_month = oh_variation%year_month
       oh_adjoint%n_ym = num_months
       oh_adjoint%scalar = 0.0

    end if

    write(gol, '(a, ": done")') rname ; call goPr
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

    real, allocatable                   :: ch4_loss(:,:,:,:), cd13c_loss(:,:,:,:), alpha_oh_L_oh(:,:,:)
    real, allocatable                   :: A11(:,:), A22(:,:)
    integer, dimension(:,:), pointer    :: zoomed
    real, dimension(:,:,:,:), pointer   :: rm
#ifdef slopes
    real, dimension(:,:,:,:), pointer   :: rxm, rym, rzm
#endif
    integer                             :: is, ie, js, je, lmr, i, j, ireac, oh_time
    real                                :: dtime, forcing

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
    if (vary_oh_sink) then
      allocate(alpha_oh_L_oh(is:ie, js:je, lmr))
      call calculate_loss_rates_by_reaction(region, tr, ch4_loss, cd13c_loss, status, unscaled_oh_loss=alpha_oh_L_oh)
      IF_NOTOK_RETURN(status=1)
      oh_time = calculate_oh_timestep(tr, status)
      IF_NOTOK_RETURN(status=1)
    else
      call calculate_loss_rates_by_reaction(region, tr, ch4_loss, cd13c_loss, status)
    end if
    IF_NOTOK_RETURN(status=1)

    ! Now adjust the adjoint tracer masses
    !$omp parallel private(A11, A22, i, j, ireac) reduction(+:forcing)
    allocate(A11(js:je, lmr), A22(js:je, lmr))
    !$omp do schedule(dynamic)
    do i = is, ie
        A11 = exp(-sum(  ch4_loss(i,:,:,:), dim=3) * dtime) ! sum over all reactions
        A22 = exp(-sum(cd13c_loss(i,:,:,:), dim=3) * dtime) ! sum over all reactions
        do j = js, je
            if (zoomed(i,j) /= region) cycle
            ! calculate the adjoint OH forcing first
            if (vary_oh_sink) forcing = forcing - dtime * sum(alpha_oh_L_oh(i,j,:) * A22(j,:) * (rm(i,j,:,ich4)+rm(i,j,:,icd13c))) ! this is correct
            !if (vary_oh_sink) forcing = forcing - dtime * sum(alpha_oh_L_oh(i,j,:) * A22(j,:) * (rm(i,j,:,ich4)+rm(i,j,:,icd13c))) * 10.0 ! intentionally wrong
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
    if (vary_oh_sink) then
      oh_adjoint%scalar(oh_time) = oh_adjoint%scalar(oh_time) + forcing
      deallocate(alpha_oh_L_oh)
    end if

    deallocate(ch4_loss, cd13c_loss)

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
    use chemistry,       only : Chemistry_Done
    use os_specs,        only : MAX_FILENAME_LEN
    use GO,              only : ReadRc
    use global_data,     only : rcF
    use file_netcdf

    ! --- in/out ----------------------------------------------
    integer, intent(out)    :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'/Done'

    !--- local ------------------------------------------------
    character(len=MAX_FILENAME_LEN) :: output_dir, adj_oh_filename, adj_base_filename
    integer                         :: nc_io, gid

    !--- begin ------------------------------------------------

    call Chemistry_Done(status)
    IF_NOTOK_RETURN(status=1)

    if (vary_oh_sink) then
      ! write out the adjoint OH forcing
      call ReadRc(rcF, 'output.dir', output_dir, status)
      IF_NOTOK_RETURN(status=1)

      call ReadRc(rcF, 'adjoint.parameter.filename', adj_base_filename, status)
      IF_NOTOK_RETURN(status=1)

      write(adj_oh_filename, '(a,"/",a)') trim(output_dir), trim(adj_base_filename)

      nc_io = nc_open(trim(adj_oh_filename), 'c', status)
      IF_NOTOK_RETURN(status=1)

      gid = nc_create_group(nc_io, 'global', status)
      IF_NOTOK_RETURN(status=1)

      call nc_create_dim(gid, 'months', oh_adjoint%n_ym)
      call nc_create_dim(gid, 'ym_tuple', 2)

      call nc_dump_var(gid, 'months', (/'ym_tuple', 'months  '/), transpose(oh_adjoint%year_month))
      call nc_dump_var(gid, 'adj_params', (/'months'/), oh_adjoint%scalar)

      call nc_close(nc_io, status)
      IF_NOTOK_RETURN(status=1)

      deallocate(oh_adjoint%scalar, oh_adjoint%year_month)
    end if

    status = 0

end subroutine Adj_Chemistry_Done

end module adj_chemistry

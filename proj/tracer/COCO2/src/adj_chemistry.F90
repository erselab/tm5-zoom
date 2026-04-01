!### macro's ###################################################################
!
#define TRACEBACK write (gol,'("in ",a," (",a,", line",i5,")")') rname, __FILE__, __LINE__; call goErr
#define IF_NOTOK_RETURN(action) if (status/=0) then; TRACEBACK; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; TRACEBACK; action; return; end if
!
!###############################################################################
#include "tm5.inc"

module adj_chemistry

  use dims,                      only : nregions
  use chem_param,                only : d3_data
  use go,                        only : gol, goErr
  use read_OH_field,             only : OH_3d, OH_scale, OH_choice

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
  type(d3_data), dimension(nregions), target    :: OH_num_density

  ! timers:
  integer             ::  itim_chemistry


contains

  subroutine adj_Chemistry_Init( status )

    !---------------------------------------------------------
    ! Initialize CH4 chemistry:
    !  o calculate reaction rate
    !  o read OH field
    !---------------------------------------------------------

    ! --- modules ------------------------------

    use go,                      only : ReadRc, Go_Timer_Def, NewDate
    use global_data,             only : rcF
    use meteodata,               only : pclim_dat
    use chem_param,              only : kch4oh, ntlow, ntemp, rrates
    use toolbox,                 only : zfarr
    use dims,                    only : at, bt, nregions, isr, jsr, ier, jer, lm
    use read_CH4_field,          only : ch4_inputdir, CH4_choice
    use read_OH_field,           only : current_OH_date

    ! --- in/out ----------------------------------------------

    integer, intent(out)             :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//', Init'

    !--- local ------------------------------------------------

    integer                          :: k, itemp, l, is, ie, js, je, region
    real                             :: ztrec

    !--- begin ------------------------------------------------

    ! define timers:
    call GO_Timer_Def( itim_chemistry, 'chemistry', status )
    IF_NOTOK_RETURN(status=1)

    status = 0

    ! Get information from rc file
    call ReadRc( rcF, 'oh.choice', OH_choice, status  )
    IF_NOTOK_RETURN(status=1)
    call ReadRc( rcF, 'oh.scale', OH_scale , status )
    IF_NOTOK_RETURN(status=1)
    call ReadRc( rcf, 'ch4.inputdir', ch4_inputdir , status )
    IF_NOTOK_RETURN(status=1)
    call ReadRc( rcf, 'ch4.choice', CH4_choice, status)
    IF_NOTOK_RETURN(status=1)

    current_OH_date = NewDate(time4=(/1,1,1,0/))

    ! Initialize reaction rate CH4+OH
    do k = 1, ntemp
       itemp = k + ntlow
       ztrec = 1./real(itemp)
       ! different from standard TM5
       !  new - old = 2.4% at -30 C
       !              1.3% at   0 C
       !              0.4% at +30 C
       ! rrates(kch4oh,k) = zfarr( 2.65e-12, -1800., ztrec )
       rrates(kch4oh,k) = zfarr( 2.45e-12, -1775., ztrec )
    end do

    ! Create climatological pressure boundaries from the climatological surface pressure
    !do region = 1, nregions
        !is = isr(region) ; ie = ier(region)
        !js = jsr(region) ; je = jer(region)
        !allocate(phlb_clim(region)%d3(is:ie, js:je, 1:lm(region)+1))
        !do l = 1, lm(region)+1
            !phlb_clim(region)%d3(:,:,l) = at(l) + bt(l) * pclim_dat(region)%data(:,:,1)
        !end do
    !end do

    ! If we use MESSY OH, we will need a temporary array for holding the number density of OH
    do region = 1, nregions
        is = isr(region) ; ie = ier(region)
        js = jsr(region) ; je = jer(region)
        allocate(OH_num_density(region)%d3(is:ie, js:je, 1:lm(region)))
        OH_num_density(region)%d3 = 0.0
    end do

    status = 0

  end subroutine Adj_Chemistry_Init

  subroutine adj_Chemistry_Step( region, tr, status )

    !---------------------------------------------------------
    ! Do CO chemistry
    !---------------------------------------------------------

    ! --- modules ------------------------------

    use GO,                     only : GO_Timer_Start, GO_Timer_End
    use Go,                     only : Pretty, NewDate, TDate, operator(-), rTotal
    use dims,                   only : ndyn, tref, nsec_read
    use dims,                   only : im, jm, lm
    use dims,                   only : isr, ier, jsr, jer
    use dims,                   only : nregions
    use dims,                   only : at, bt
    use meteodata,              only : temper_dat, gph_dat, phlb_dat
    use global_data,            only : mass_dat, region_dat
    use chem_param
    use read_OH_field,          only : OH_Spivakovsky_Bruehl, OH_TM5, OH_MESSY, OH_Bergamaschi
    use binas,                  only : kbolz
    ! For using the CO loss rate previously stored
    use read_OH_field,          only : CO_OH_loss_rate, co_loss_from_file
    use datetime,               only : tau2date
    use dims,                   only : ndyn, itaur

    ! --- in/out ----------------------------------------------

    integer, intent(in)             :: region
    type(TDate), intent(in)         :: tr(2)
    integer, intent(out)            :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'Adj_Chemistry_Step'

    !--- local ------------------------------------------------

    integer                           ::  imr, jmr, lmr
    integer                           ::  is, ie, js, je
    integer, dimension(:,:), pointer  ::  zoomed
    real, dimension(:,:,:,:), pointer ::  rm
#ifdef slopes
    real, dimension(:,:,:,:), pointer ::  rxm, rym, rzm
#endif
    real, dimension(:,:,:), pointer   ::  Lrate
    real                              ::  x, skf, kr, dtime, pres
    integer                           ::  i, j, l, i_co_loss, read_time(6), nstep

    ! Modifications for JPL 2006 chemistry
    real, dimension(:,:,:), pointer   :: temp, phlb, gph ! 3D temperature, pressure boundaries, geopotential height
    real, dimension(:,:), allocatable :: k_0, k_inf, k_z ! low and high pressure rate constants, general rate constant
    real, dimension(:,:), allocatable :: air_dens, alpha ! air density, alpha
    real, dimension(:,:), allocatable :: co_loss ! loss of CO
    real, dimension(:,:), allocatable :: skf_co ! scaling factor for rm(ico)

    !--- begin ------------------------------------------------

    call GO_Timer_Start( itim_chemistry, status )
    IF_NOTOK_RETURN(status=1)

    nstep = nsec_read

    ! local dimensions:
    imr = im(region) ; jmr = jm(region) ; lmr = lm(region)
    is = isr(region) ; ie = ier(region)
    js = jsr(region) ; je = jer(region)

    ! Debug
!    write(*,'("For region ", i1, " max T = ", f14.2, " K, min T = ", f14.2, " K")') &
!        region, maxval(meteo_dat(region)%t(is:ie,js:je,:)), minval(meteo_dat(region)%t(is:ie,js:je,:))

    ! Initializations/Shortcuts

    dtime = abs(rTotal( tr(2) - tr(1), 'sec' ))

    ! Which CO loss rate to use?
    call tau2date(itaur(region) - ndyn/4/tref(region), read_time)
    i_co_loss = (read_time(4)*3600 + read_time(5)*60 + read_time(6))/nstep + 1

    !    rmc => chem_dat(region)%rm_k
    !#ifdef MPI
    !    m => mass_dat(region)%m_k
    !    rm => mass_dat(region)%rm_k
    !    rxm => mass_dat(region)%rxm_k
    !    rym => mass_dat(region)%rym_k
    !    rzm => mass_dat(region)%rzm_k
    !#else
    rm => mass_dat(region)%rm_t
    rxm => mass_dat(region)%rxm_t
    rym => mass_dat(region)%rym_t
    rzm => mass_dat(region)%rzm_t

    temp => temper_dat(region)%data ! temperature is in Kelvin
    ! Temporary hack: see notes above next to phlb_clim
    phlb => phlb_dat(region)%data
    !phlb => phlb_clim(region)%d3
    gph  => gph_dat(region)%data

    zoomed => region_dat(region)%zoomed

    ! The adjoint should not try to compute the loss online. It should only use previously calculated loss rates.

    if (.not. co_loss_from_file) then
        write(gol,'(a,": CO loss by oxidation should not be calculated online in the adjoint")') rname ; call goErr
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    if (.not. co_loss_from_file) then
        select case (OH_choice)

          case (OH_Spivakovsky_Bruehl, OH_TM5)

            Lrate => OH_3d(region)%d3

          case (OH_MESSY)
            ! If we're using MESSY chemistry, we need to convert OH mole fraction to OH number density
    !        ! P = (N/V) k_B T, so (N/V) = P/(k_B T)
    !        OH_num_density(region)%d3 = 0.5*(phlb(:,:,1:lmr) + phlb(:,:,2:lmr+1))/temp(is:ie,js:je,:)/kbolz
    !        ! This is now the number density of air, in molec/m^3
    !        OH_num_density(region)%d3 = 1.0D-6 * OH_3d(region)%d3 * OH_num_density(region)%d3
    !        ! Now this is the number density of OH, in molec/cm^3

            ! density of air, in molec/cm^3, is factor_airdens * diff(phlb)/diff(gph)
            OH_num_density(region)%d3 = factor_airdens * (phlb(is:ie,js:je,1:lmr) - phlb(is:ie,js:je,2:lmr+1)) &
                / (gph(is:ie,js:je,2:lmr+1) - gph(is:ie,js:je,1:lmr))
            ! This is now the number density of air, in molec/cm^3
            OH_num_density(region)%d3 = OH_3d(region)%d3 * OH_num_density(region)%d3
            ! Now this is the number density of OH, in molec/cm^3

            Lrate => OH_num_density(region)%d3

          case default

            write(gol, '(a, " : Invalid choice of OH --> ", i5)') rname, OH_choice ; call goErr
            status = 1
            IF_NOTOK_RETURN(status=1)

        end select
    end if

    !$omp parallel private(k_0, k_inf, k_z, co_loss, air_dens, alpha, i, j, l, skf_co)
    if (.not. co_loss_from_file) then
        allocate(k_0(js:je,lmr), k_inf(js:je,lmr), k_z(js:je,lmr), air_dens(js:je,lmr), alpha(js:je,lmr))
    end if
    allocate(skf_co(js:je,lmr), co_loss(js:je,lmr))
    !$omp do schedule(static)
    do i = is, ie
        if (co_loss_from_file) then
            co_loss = CO_OH_loss_rate(region)%d4(i_co_loss,i,:,:) ! This is the rate per second
        else
            ! construct the rate constants
            air_dens = factor_airdens * (phlb(i,js:je,1:lmr) - phlb(i,js:je,2:lmr+1))/(gph(i,js:je,2:lmr+1) - gph(i,js:je,1:lmr)) ! in molec/cm^3
            ! In the forward code, we first had the direct reaction CO + OH --> CO2 + H, then
            ! the indirect reaction CO + OH --> COOH, COOH + O2 --> CO2 + HO2. So in the adjoint,
            ! we need to perform the adjoint of the indirect reaction first
            k_0 = k_COOHb_lp_300 * ((temp(i,js:je,:))/300.0)**(-n_COOHb)
            k_inf = k_COOHb_hp_300 * ((temp(i,js:je,:))/300.0)**(-m_COOHb)
            alpha = k_0 * air_dens/k_inf
            k_z = (k_0 * air_dens)/(1.0 + alpha) * 0.6**(1.0/(1.0 + (log10(alpha))**2 ))
            co_loss = k_z * Lrate(i,js:je,:)

            ! Now we put the adjoint of the direct reaction
            k_0 = k_COOHa_lp_300 * ((temp(i,js:je,:))/300.0)**(-n_COOHa)
            k_inf = k_COOHa_hp_300 * ((temp(i,js:je,:))/300.0)**(-m_COOHa)
            alpha = k_0 * air_dens/k_inf
            k_z = k_0/(1.0 + alpha) * 0.6**(1.0/(1.0 + (log10(alpha))**2 ))
            co_loss = co_loss + k_z * Lrate(i,js:je,:)

            ! Store this co_loss to a file
            CO_OH_loss_rate(region)%d4(i_co_loss,i,:,:) = co_loss
        end if

        co_loss = dtime * co_loss

        skf_co = 1.0 - co_loss

            ! The forward operation can be denoted by the following matrix, where p = ra(ico2)/ra(ico),
            !
            ! --         --     --                                                                 --  --         --
            ! | rm(ico)   |     | 1-co_loss   0       0       0       0       0       0       0     |  | rm(ico)   |
            ! | rm(ico2)  |     | co_loss*p   1       0       0       0       0       0       0     |  | rm(ico2)  |
            ! | rxm(ico2) |     |     0       0       1       0       0   co_loss*p   0       0     |  | rxm(ico2) |
            ! | rym(ico2) |     |     0       0       0       1       0       0   co_loss*p   0     |  | rym(ico2) |
            ! | rzm(ico2) |  =  |     0       0       0       0       1       0       0   co_loss*p |  | rzm(ico2) |
            ! | rxm(ico)  |     |     0       0       0       0       0   1-co_loss   0       0     |  | rxm(ico)  |
            ! | rym(ico)  |     |     0       0       0       0       0       0   1-co_loss   0     |  | rym(ico)  |
            ! | rzm(ico)  |     |     0       0       0       0       0       0       0   1-co_loss |  | rzm(ico)  |
            ! --         --     --                                                                 --  --         --
            !
            ! So the adjoint will be the transpose of this matrix
            !
            ! --             --     --                                                                     --  --             --
            ! | adj_rm(ico)   |     | 1-co_loss  co_loss*p   0       0       0       0       0       0      |  | adj_rm(ico)   |
            ! | adj_rm(ico2)  |     |     0          1       0       0       0       0       0       0      |  | adj_rm(ico2)  |
            ! | adj_rxm(ico2) |     |     0          0       1       0       0       0       0       0      |  | adj_rxm(ico2) |
            ! | adj_rym(ico2) |     |     0          0       0       1       0       0       0       0      |  | adj_rym(ico2) |
            ! | adj_rzm(ico2) |  =  |     0          0       0       0       1       0       0       0      |  | adj_rzm(ico2) |
            ! | adj_rxm(ico)  |     |     0          0   co_loss*p   0       0   1-co_loss   0       0      |  | adj_rxm(ico)  |
            ! | adj_rym(ico)  |     |     0          0       0   co_loss*p   0       0   1-co_loss   0      |  | adj_rym(ico)  |
            ! | adj_rzm(ico)  |     |     0          0       0       0   co_loss*p   0       0   1-co_loss  |  | adj_rzm(ico)  |
            ! --             --     --                                                                     --  --             --

        do j = js, je
            if (zoomed(i,j) /= region) cycle
#ifdef slopes
            rzm(i,j,:,ico) = co_loss(j,:) * (ra(ico2)/ra(ico)) * rzm(i,j,:,ico2) + skf_co(j,:) * rzm(i,j,:,ico)
            rym(i,j,:,ico) = co_loss(j,:) * (ra(ico2)/ra(ico)) * rym(i,j,:,ico2) + skf_co(j,:) * rym(i,j,:,ico)
            rxm(i,j,:,ico) = co_loss(j,:) * (ra(ico2)/ra(ico)) * rxm(i,j,:,ico2) + skf_co(j,:) * rxm(i,j,:,ico)
!            rzm(i,j,:,ico) = skf_co(j,:) * rzm(i,j,:,ico)
!            rym(i,j,:,ico) = skf_co(j,:) * rym(i,j,:,ico)
!            rxm(i,j,:,ico) = skf_co(j,:) * rxm(i,j,:,ico)
#endif
            rm(i,j,:,ico) = skf_co(j,:) * rm(i,j,:,ico) + co_loss(j,:) * (ra(ico2)/ra(ico)) * rm(i,j,:,ico2)

        end do ! j

    end do ! i
    !$omp end do
    if (.not. co_loss_from_file) then
        deallocate(k_0, k_inf, k_z, air_dens, alpha)
    end if
    deallocate(co_loss, skf_co)
    !$omp end parallel

    nullify(zoomed)
    nullify(rm, rxm, rym, rzm)
    nullify(temp, phlb, gph)
    if (associated(Lrate)) nullify(Lrate)

    call GO_Timer_End( itim_chemistry, status )
    IF_NOTOK_RETURN(status=1)

    ! ok
    status = 0

  end subroutine Adj_Chemistry_Step



  subroutine adj_Chemistry_Done(status)

    !---------------------------------------------------------
    ! Finish CO chemistry
    !---------------------------------------------------------

    ! --- modules ------------------------------
    ! For writing out the last CO loss field
    use dims,                      only : ndyn, itaue
    use datetime,                  only : tau2date
    use read_OH_field,             only : write_CO_loss_rate, co_loss_from_file

    ! --- in/out ----------------------------------------------
    integer, intent(out)    :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//', Done'

    !--- local ------------------------------------------------

    integer                          :: region
    integer, dimension(6)            :: read_time

    !--- begin ------------------------------------------------

    status = 0

    do region = 1, nregions
       if (allocated(OH_3d(region)%d3)) deallocate( OH_3d(region)%d3 )
       !deallocate(phlb_clim(region)%d3)
    end do

    ! Store the last CO loss field
    if (.not. co_loss_from_file) then
        call tau2date(itaue + ndyn/4, read_time)
        call write_CO_loss_rate(read_time(1), read_time(2), read_time(3), status)
        IF_NOTOK_RETURN(status=1)
    end if

  end subroutine Adj_Chemistry_Done

end module adj_chemistry

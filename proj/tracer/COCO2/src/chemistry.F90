!### macro's ###################################################################
!
#define TRACEBACK write (gol,'("in ",a," (",a,", line",i5,")")') rname, __FILE__, __LINE__; call goErr
#define IF_NOTOK_RETURN(action) if (status/=0) then; TRACEBACK; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; TRACEBACK; action; return; end if
!
!###############################################################################
!
! CO chemistry
!
#include "tm5.inc"

module chemistry

  use dims,                      only : nregions
  use chem_param,                only : d3_data
  use go,                        only : gol, goErr, goPr
  use read_OH_field,             only : OH_3d, OH_scale, OH_choice

  implicit none

  ! --- in/out -----------------------------

  private

  public :: Chemistry_Init, Chemistry_Step, Chemistry_Done
  !public :: Chemie
  public :: read_chemistry_fields

  ! --- interfaces--------------------------

  !interface Chemie
     !module procedure Chemistry_Apply
  !end interface

  ! --- const ------------------------------

  character(len=*), parameter        :: mname = 'module chemistry'

  ! --- var --------------------------------
  ! It seems that during the adjoint run, mass_dat(region=3)%phlb_t is set to zero. This could be a bug,
  ! but right now I want to work around it instead of fixing it. So we will use a 'climatological phlb'.
  !type(d3_data), dimension(nregions), target    :: phlb_clim
  ! Array for holding OH number density in case where it's specified as mole fraction or something else
  type(d3_data), dimension(nregions), target    :: OH_num_density

  ! timers:
  integer             ::  itim_chemistry

contains

  subroutine read_chemistry_fields(mode, status)

    !---------------------------------------------------------
    ! This routine is called every newday, and in turn calls routines
    ! that read in relevant fields needed for chemistry. For example,
    ! for CO, this would read in the correct OH field, and the correct
    ! CH4 field for oxidation.
    !---------------------------------------------------------

    ! --- modules ------------------------------
    use dims,           only : itau, newday, newsrun, ndyn
    use read_OH_field,  only : read_OH, read_CO_loss_rate, write_CO_loss_rate, co_loss_from_file
    use read_CH4_field, only : read_CH4
    use datetime,       only : tau2date
    use read_nmvoc,     only : nmhc_contains_ch4

    ! --- in/out ----------------------------------------------
    integer, intent(out)             :: status
    integer, intent(in)              :: mode ! 1 for forward, -1 for adjoint

    ! --- const ------------------------------
    character(len=*), parameter      :: rname = mname//'/read_chemistry_fields'
    integer, dimension(6)            :: read_time

    !--- local ------------------------------------------------

    !--- begin ------------------------------------------------
    write(gol, '(a, ": entering")') rname ; call goPr

    ! Should we read new CO loss rates?
    if (newday .or. newsrun) then
        ! Should we write out the old loss rates first?
        if (.not. newsrun) then
            if (.not. co_loss_from_file) then
                call tau2date(itau - mode * ndyn/4, read_time)
                call write_CO_loss_rate(read_time(1), read_time(2), read_time(3), status)
                IF_NOTOK_RETURN(status=1)
            end if
        end if

        call tau2date(itau + mode * ndyn/4, read_time)
        call read_CO_loss_rate(read_time(1), read_time(2), read_time(3), status)
        IF_NOTOK_RETURN(status=1)

        ! We only calculate oxidation by OH if read_CO_loss_rate has not been successful
        if (.not. co_loss_from_file) then
            call read_OH(read_time(1), read_time(2), read_time(3), status)
            IF_NOTOK_RETURN(status=1)
        end if
    end if

    ! What about a new CH4 field?
    if (.not. nmhc_contains_ch4) then
        if (newday .or. newsrun) then
            call tau2date(itau + mode * ndyn/4, read_time)
            call read_CH4(read_time(1), read_time(2), read_time(3), status)
            IF_NOTOK_RETURN(status=1)
        end if
    end if

    write(gol, '(a, ": done")') rname ; call goPr

  end subroutine read_chemistry_fields

  subroutine Chemistry_Init( status )

    !---------------------------------------------------------
    ! Initialize CO chemistry:
    !  o calculate reaction rate
    !  o read OH field
    !---------------------------------------------------------

    ! --- modules ------------------------------

    use GO,                 only : GO_Timer_Def, ReadRc, NewDate
    use global_data,        only : rcF
    use meteodata,          only : pclim_dat
    use chem_param,         only : kch4oh, ntlow, ntemp, rrates
    use toolbox,            only : zfarr
    use dims,               only : at, bt, nregions, isr, jsr, ier, jer, lm
    use read_CH4_field,     only : ch4_inputdir, CH4_choice
    use read_OH_field,      only : current_OH_date

    ! --- in/out ----------------------------------------------

    integer, intent(out)             :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'/Chemistry_Init'

    !--- local ------------------------------------------------

    integer                          :: k, itemp, l, is, ie, js, je, region, alloc_stat
    real                             :: ztrec

    !--- begin ------------------------------------------------

    ! define timers:
    call GO_Timer_Def( itim_chemistry, 'chemistry', status )
    IF_NOTOK_RETURN(status=1)

    status = 0

    ! Get information from rc file
    call ReadRc( rcF, 'oh.choice', OH_choice, status )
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
        allocate(OH_num_density(region)%d3(is:ie, js:je, 1:lm(region)), stat=alloc_stat)
        if (alloc_stat /= 0) then
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if
        OH_num_density(region)%d3 = 0.0
    end do

    status = 0

  end subroutine Chemistry_Init

  subroutine Chemistry_Step( region, tr, status )

    !---------------------------------------------------------
    ! Do CO --> CO2 chemistry
    !---------------------------------------------------------

    ! --- modules ------------------------------

    use GO                     , only : GO_Timer_Start, GO_Timer_End
    use GO                     , only : NewDate, Pretty, TDate, operator(-), operator(/), rTotal
    use dims,                    only : tref, newday, newsrun
    use dims,                    only : im, jm, lm, isr, ier, jsr, jer
    use dims,                    only : nregions, idate, nsec_read
    use global_data,             only : mass_dat, region_dat
    use meteodata,               only : temper_dat, gph_dat, phlb_dat
#ifdef with_budgets
    use budget_global          , only : nbudg, nbud_vg
    use budget_global          , only : budget_time_profile
    use budget_global,           only : nzon_vg, budrrg, sum_chemistry, budg_dat, apply_budget_global
#endif
    use GO                     , only : Time_Profile_Index
    use chem_param
    use read_OH_field          , only : OH_Spivakovsky_Bruehl, OH_TM5, OH_MESSY, OH_Bergamaschi
    use binas                  , only : kbolz
    ! For storing the CO loss rate
    use read_OH_field          , only : CO_OH_loss_rate, co_loss_from_file
    use dims                   , only : itaur, ndyn
    use datetime               , only : tau2date

    ! --- in/out ----------------------------------------------

    integer, intent(in)             :: region
    type(TDate), intent(in)         :: tr(2)
    integer, intent(out)            :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'/Chemistry_Step'

    !--- local ------------------------------------------------

    integer                          :: imr, jmr, lmr
    integer                           ::  is, ie, js, je
    integer, dimension(:,:), pointer :: zoomed
    real, dimension(:,:,:,:), pointer :: rm, rxm, rym, rzm
    real, dimension(:,:,:), pointer   ::  Lrate
    real                             :: x, skf, kr, dtime, pres
    integer                          :: i, j, l, nstep
    integer                          :: i_period, i_co_loss, read_date(6)

    ! Modifications for JPL 2006 chemistry
    real, dimension(:,:,:), pointer   :: temp, phlb, gph ! 3D temperature, pressure boundaries, geopotential height
    real, dimension(:,:), allocatable :: k_0, k_inf, k_z ! low and high pressure rate constants, general rate constant
    real, dimension(:,:), allocatable :: air_dens, alpha ! air density, alpha
    real, dimension(:,:), allocatable :: co_loss ! loss of CO
    real, dimension(:,:), allocatable :: skf_co ! scaling factor for rm(ico)
    real, dimension(:,:), allocatable :: gain_co2 ! mass of CO2 formed from oxidation of CO

#ifdef with_budgets
    real                             ::  l_sum_chemistry(ntracet)
    real, allocatable                ::  xbud(:,:,:,:)
    integer                          ::  nzone, nzone_v
#endif

    !--- begin ------------------------------------------------

    call GO_Timer_Start( itim_chemistry, status )
    IF_NOTOK_RETURN(status=1)

    nstep = nsec_read

    ! local grid:
    imr = im(region) ; jmr = jm(region) ; lmr = lm(region)
    is = isr(region) ; ie = ier(region)
    js = jsr(region) ; je = jer(region)

    ! Initializations/Shortcuts

    dtime = abs(rTotal( tr(2) - tr(1), 'sec' ))

    call tau2date(itaur(region)+ndyn/4/tref(region), read_date)
    i_co_loss = (read_date(4)*3600 + read_date(5)*60 + read_date(6))/nstep + 1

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
    ! In cycle 3, try again with 'real' phlb
    !phlb => phlb_clim(region)%d3
    gph  => gph_dat(region)%data

    zoomed => region_dat(region)%zoomed

    ! The choice of OH does not matter if we're going to use previously saved loss rates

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

#ifdef with_budgets
    ! collect global budget ?
    if ( apply_budget_global ) then
      ! get period index:
      call Time_Profile_Index( budget_time_profile, NewDate(time6=idate), i_period, status )
      IF_NOTOK_RETURN(status=1)
      ! init local sums:
      l_sum_chemistry = 0.0
      ! budget per-cell
      allocate( xbud(imr,jmr,lmr,nreac) )
      ! set the accumulators to zero
      xbud = 0.0
      l_sum_chemistry = 0.0
    end if
#endif

    ! To save computation time, it is better to compute the loss rate during one forward run, and then store it for the future.
    ! The variable we need to store is co_loss, since this is needed both for CO as well as CO2.

    !$omp parallel private(k_0, k_inf, k_z, co_loss, air_dens, alpha, skf_co, gain_co2) &
#ifdef with_budgets
    !$omp reduction (+:xbud) reduction (+:l_sum_chemistry) &
#endif
    !$omp private(i, j, l)
    ! some arrays are only needed if we're calculating the chemical rate constants
    if (.not. co_loss_from_file) then
        allocate(k_0(js:je,lmr), k_inf(js:je,lmr), k_z(js:je,lmr), air_dens(js:je,lmr), alpha(js:je,lmr))
    end if
    allocate(co_loss(js:je,lmr), skf_co(js:je,lmr), gain_co2(js:je,lmr))
    !$omp do schedule(static)
    do i = is, ie
        if (co_loss_from_file) then
            co_loss = CO_OH_loss_rate(region)%d4(i_co_loss,i,:,:) ! This is the rate per second
        else
            ! construct the rate constants
            air_dens = factor_airdens * (phlb(i,js:je,1:lmr) - phlb(i,js:je,2:lmr+1))/(gph(i,js:je,2:lmr+1) - gph(i,js:je,1:lmr)) ! in molec/cm^3
            ! First the direct reaction CO + OH --> CO2 + H
            ! The effective rate constant follows the form of k_f^ca in JPL 2006
            k_0 = k_COOHa_lp_300 * ((temp(i,js:je,:))/300.0)**(-n_COOHa)
            k_inf = k_COOHa_hp_300 * ((temp(i,js:je,:))/300.0)**(-m_COOHa)
            alpha = k_0 * air_dens/k_inf
            k_z = k_0/(1.0 + alpha) * 0.6**(1.0/(1.0 + (log10(alpha))**2 ))
            ! The reaction rate is k_z[CO][OH] = -d[CO]/dt, or (1/[CO]) d[CO]/dt = -k_z [OH]
            co_loss = k_z * Lrate(i,js:je,:) ! this, multiplied by dtime*rm(ico), is loss in Kg CO

            ! Now the indirect reaction, CO + OH --> COOH, COOH + O2 --> CO2 + HO2
            k_0 = k_COOHb_lp_300 * ((temp(i,js:je,:))/300.0)**(-n_COOHb)
            k_inf = k_COOHb_hp_300 * ((temp(i,js:je,:))/300.0)**(-m_COOHb)
            alpha = k_0 * air_dens/k_inf
            k_z = (k_0 * air_dens)/(1.0 + alpha) * 0.6**(1.0/(1.0 + (log10(alpha))**2 ))
            ! The reaction rate is k_z[CO][OH] = -d[CO]/dt
            co_loss = co_loss + k_z * Lrate(i,js:je,:) ! this, multiplied by dtime*rm(ico), is loss in Kg CO

            ! Store this co_loss to a file
            CO_OH_loss_rate(region)%d4(i_co_loss,i,:,:) = co_loss
        end if

        co_loss = dtime * co_loss ! this, multiplied by rm(ico), is loss in Kg

        ! The gain in CO2 is therefore co_loss * rm(ico) * (xmco2/xmco)
        ! now subtract the loss depending on region
        skf_co = 1.0 - co_loss
        gain_co2 = co_loss * rm(i,js:je,1:lmr,ico) * ra(ico2)/ra(ico)

        do j = js, je
            if (zoomed(i,j) /= region) cycle
            ! The budget term should be calculated here, otherwise we're multiplying rm with skf
            ! after changing rm
#ifdef with_budgets
            if (apply_budget_global) then
                xbud(i,j,:,ico) = -rm(i,j,:,ico) * co_loss(j,:)
                l_sum_chemistry(ico) = l_sum_chemistry(ico) + sum(xbud(i,j,:,ico))
                xbud(i,j,:,ico2) = gain_co2(j,:)
                l_sum_chemistry(ico2) = l_sum_chemistry(ico2) + sum(gain_co2(j,:))
            end if
#endif
            rm(i,j,:,ico) = rm(i,j,:,ico) * skf_co(j,:)
            rm(i,j,:,ico2) = rm(i,j,:,ico2) + gain_co2(j,:)
#ifdef slopes
             ! If d[CO]/dt = -l [CO], i.e., l is the CO loss rate, and a CO loss of A Kg results in
             ! a CO2 gain of aA Kg (i.e., a = 44/28), then the CO2 slopes are modified by
             !
             ! d[CO2]/dx (t+dt) = d[CO2]/dx (t) + a l dt d[CO]/dx
             !
             ! l*dt is in the array co_loss, a is ra(ico2)/ra(ico), and d[CO]/dx is rxm(:,:,:,ico)
             ! We should, however, take the rxm before we modify it, so we need to modify the CO2
             ! slopes before the CO slopes
             rxm(i,j,:,ico2) = rxm(i,j,:,ico2) + (ra(ico2)/ra(ico)) * co_loss(j,:) * rxm(i,j,:,ico)
             rym(i,j,:,ico2) = rym(i,j,:,ico2) + (ra(ico2)/ra(ico)) * co_loss(j,:) * rym(i,j,:,ico)
             rzm(i,j,:,ico2) = rzm(i,j,:,ico2) + (ra(ico2)/ra(ico)) * co_loss(j,:) * rzm(i,j,:,ico)
             ! Now scale the CO slopes
             rxm(i,j,:,ico) = rxm(i,j,:,ico) * skf_co(j,:)
             rym(i,j,:,ico) = rym(i,j,:,ico) * skf_co(j,:)
             rzm(i,j,:,ico) = rzm(i,j,:,ico) * skf_co(j,:)
#endif
        end do ! j

    end do ! i
    !$omp end do
    if (.not. co_loss_from_file) then
        deallocate(k_0, k_inf, k_z, air_dens, alpha)
    end if
    deallocate(co_loss, skf_co, gain_co2)
    !$omp end parallel

#ifdef with_budgets
    ! update budgets
    if ( apply_budget_global ) then
      ! loop over cells:
      do l = 1, lmr
        do j = jsr(region), jer(region)
          do i = isr(region), ier(region)
#ifdef with_zoom
            if ( zoomed(i,j) /= region ) cycle
#endif
            ! global budget:
            nzone = budg_dat(region)%nzong(i,j)    ! global budget
            nzone_v = nzon_vg(l)
            budrrg(nzone,nzone_v,:,i_period) = budrrg(nzone,nzone_v,:,i_period) + xbud(i,j,l,:) ! [kg]
          end do  ! i
        end do  ! j
      end do  ! l
      ! total sum:
      sum_chemistry(region,:) = sum_chemistry(region,:) + l_sum_chemistry
    end if
#endif

    ! clear:
#ifdef with_budgets
    if ( apply_budget_global ) then
      deallocate( xbud )
    end if
#endif
    nullify(zoomed)
    nullify(rm, rxm, rym, rzm)
    nullify(temp, phlb, gph)
    if (associated(Lrate)) nullify(Lrate) ! Lrate is not associated if we're using precomputed loss rates

    call GO_Timer_End( itim_chemistry, status )
    IF_NOTOK_RETURN(status=1)

    ! ok:
    status = 0

  end subroutine Chemistry_Step

  subroutine Chemistry_Done(status)

    !---------------------------------------------------------
    ! Finish CH4 chemistry
    !---------------------------------------------------------

    ! --- modules ------------------------------

    use file_hdf,                  only : THdfFile, TSds
    use file_hdf,                  only : Init, Done
    use file_hdf,                  only : WriteAttribute, WriteData
    ! For writing out the last CO loss field
    use dims,                      only : ndyn, itaue
    use datetime,                  only : tau2date
    use read_OH_field,             only : write_CO_loss_rate, co_loss_from_file

    ! --- in/out ----------------------------------------------
    integer, intent(out)            :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//', Done'

    !--- local ------------------------------------------------

    integer                          :: region
    integer, dimension(6)            :: read_time
    type(THdfFile)                   :: hdf
    type(TSds)                       :: sds

    !--- begin ------------------------------------------------

    do region = 1, nregions
        ! If we've used precomputed loss rates, the followings fields are not going to be allocated
       if (allocated(OH_3d(region)%d3)) deallocate(OH_3d(region)%d3)
       !deallocate(phlb_clim(region)%d3)
       if (allocated(OH_num_density(region)%d3)) deallocate(OH_num_density(region)%d3)
    end do

    ! Store the last CO loss field
    if (.not. co_loss_from_file) then
        call tau2date(itaue - ndyn/4, read_time)
        call write_CO_loss_rate(read_time(1), read_time(2), read_time(3), status)
        IF_NOTOK_RETURN(status=1)
    end if

    status = 0

  end subroutine Chemistry_Done


end module chemistry

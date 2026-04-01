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

module Emission_Fwd_C14ocedis

  use GO, only : gol, goErr, goPr

  use TM5_Fields,    only : T_Fields_4D

  implicit none

  ! --- in/out -----------------------------

  private

  ! public routines
  public :: Emission_Fwd_Init
  public :: Emission_Fwd_Apply
  public :: Emission_Fwd_Done
  public :: Emission_Fwd_After_Read

  ! --- const ------------------------------

  character(len=*), parameter        :: mname = 'Emission_Fwd_C14ocedis'

  ! --- var ------------------------------

  ! some total number:
  real                          ::  emissions_total

  character(len=1024)           :: OceanPCO2File
  character(len=1024)           :: OceanSolFile
  character(len=1024)           :: OceanGridMapFile

  ! C14-specific scalars
  real                          :: rstd, alpha

  ! Should we apply a trend to oceanic pCO2?
  logical                       :: apply_sw_trend = .true.

  real(4), allocatable, target  :: takahashi_pco2_sw(:,:,:), woa_solubility(:,:,:), woa_schmidt(:,:,:)
  real(8), allocatable, target  :: ocean_diseq_gridmap(:,:,:,:)
  integer(2), allocatable       :: ocean_diseq_years(:)

  ! Some temporary arrays will be used repeatedly, better to allocate them once instead of repeatedly
  real, allocatable             :: pco2sw_in(:,:), pco2sw(:,:), solubility(:,:), schmidtno(:,:), c14isodis(:,:), k92(:,:), icefrac(:,:), flux_fine(:,:)

  ! other variables that should ideally be read in from the rc file
  real                          :: takahashi_ref_year, max_seaice_cover, wanninkhof_prefactor

  ! debug
  real                          :: daily_total
  ! end debug

contains


  ! ====================================================================


  ! allocate arrays for forward run

  subroutine Emission_Fwd_Init( status )

    ! --- modules ------------------------------
    use MeteoData,              only : u10m_dat, v10m_dat, ci_dat
    use Meteo,                  only : Set
    use GO,                     only : ReadRc
    use global_data,            only : rcF
    use dims,                   only : iglbsfc, nlat180, nlon360
    use file_netcdf,            only : nc_open, nc_close, nc_read_var, assignment(=)
    use user_output_flux1x1,    only : calculate_grid_translate
    use chem_param,             only : rstd_default, alpha_default

    implicit none

    ! --- in/out ----------------------------------------------

    integer, intent(out)             :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'/Emission_Fwd_Init'

    !--- local ------------------------------------------------
    integer                         :: nc_id
    real, allocatable               :: temp_arr(:,:,:,:)

    !--- begin ------------------------------------------------

    ! debug
    daily_total = 0.0
    ! end debug

    call ReadRc( rcF, 'ocean.pco2.takahashi.ref_year', takahashi_ref_year, status, default=2000.5)
    IF_ERROR_RETURN(status=1)
    call ReadRc( rcF, 'ocean.max.seaice.fraction', max_seaice_cover, status, default=0.95)
    IF_ERROR_RETURN(status=1)
    call ReadRc( rcF, 'ocean.wanninkhof.prefactor', wanninkhof_prefactor, status, default=0.28)
    IF_ERROR_RETURN(status=1)
    call ReadRc( rcF, 'co2c14.standard.ratio', rstd, status, default=rstd_default )
    IF_ERROR_RETURN(status=1)
    call ReadRc( rcF, 'co2c14.fractionation.correction', alpha, status, default=alpha_default)
    IF_ERROR_RETURN(status=1)

    call ReadRc( rcF, 'ocean.diseq.gridmap.file', OceanGridMapFile, status) ! /scratch3/BMC/co2/Sourish.Basu/tm5_inputs/fluxes/14CO2/ocean_diseq_colin_2000-2015.nc
    IF_NOTOK_RETURN(status=1)
    call ReadRc( rcF, 'ocean.pco2.file', OceanPCO2File, status) ! /scratch3/BMC/co2/input/ct12/Takahashi_2009_verC.1x1.nc
    IF_NOTOK_RETURN(status=1)
    call ReadRc( rcF, 'ocean.solubility.file', OceanSolFile, status) ! /scratch3/BMC/co2/input/ct12/WOA09.monthly.co2.sol_and_Sc.180.nc
    IF_NOTOK_RETURN(status=1)

    write (gol, '(a, " :: isotopic disequilibrium to be read from ", a, ",")') rname, trim(OceanGridMapFile)
    call goPr
    write (gol, '(a, " :: seawater pCO2 data to be read from ", a)') rname, trim(OceanPCO2File)
    call goPr
    write (gol, '(a, " :: solubility and Schmidt number to be read from ", a)') rname, trim(OceanSolFile)
    call goPr

    call Set( u10m_dat(iglbsfc), status, used=.true. )
    IF_NOTOK_RETURN(status=1)
    call Set( v10m_dat(iglbsfc), status, used=.true. )
    IF_NOTOK_RETURN(status=1)
    call Set(   ci_dat(iglbsfc), status, used=.true. )
    IF_NOTOK_RETURN(status=1)

    ! Read Takahashi's sea water pCO2 from file
    nc_id = nc_open(trim(OceanPCO2File), 'r', status)
    IF_NOTOK_RETURN(status=1)

    takahashi_pco2_sw = nc_read_var(nc_id, 'PCO2_SW', status)
    IF_NOTOK_RETURN(status=1)

    call nc_close(nc_id)

    ! Read WOA09 solubility
    nc_id = nc_open(trim(OceanSolFile), 'r', status)
    IF_NOTOK_RETURN(status=1)

    woa_solubility = nc_read_var(nc_id, 'sol', status)
    IF_NOTOK_RETURN(status=1)

    woa_schmidt = nc_read_var(nc_id, 'Sc', status)
    IF_NOTOK_RETURN(status=1)

    call nc_close(nc_id)

    ! Read the gridded Delta difference between ocean and atmosphere
    nc_id = nc_open(trim(OceanGridMapFile), 'r', status)
    IF_NOTOK_RETURN(status=1)

    temp_arr = nc_read_var(nc_id, 'ocean_minus_atmos_Del', status)
    IF_NOTOK_RETURN(status=1)

    ocean_diseq_years = nc_read_var(nc_id, 'years', status)
    IF_NOTOK_RETURN(status=1)

    call nc_close(nc_id)

    ! Check all the shapes
    if (size(takahashi_pco2_sw, 1) /= nlon360 .or. size(takahashi_pco2_sw, 2) /= nlat180 .or. size(takahashi_pco2_sw, 3) /= 12) then
        write(gol, '(a, " : pCO2 (sea water) from Takahashi is not the right size")'), rname ; call goErr
        status=1
        IF_NOTOK_RETURN(status=1)
    end if

    if (size(woa_solubility, 1) /= nlon360 .or. size(woa_solubility, 2) /= nlat180 .or. size(woa_solubility, 3) /= 12) then
        write(gol, '(a, " : Solubility from WOA is not the right size")'), rname ; call goErr
        status=1
        IF_NOTOK_RETURN(status=1)
    end if

    if (size(woa_schmidt, 1) /= nlon360 .or. size(woa_schmidt, 2) /= nlat180 .or. size(woa_schmidt, 3) /= 12) then
        write(gol, '(a, " : Schmidt number from WOA is not the right size")'), rname ; call goErr
        status=1
        IF_NOTOK_RETURN(status=1)
    end if

    if (size(temp_arr, 1) /= nlon360 .or. size(temp_arr, 2) /= nlat180 .or. size(temp_arr, 3) /= 12 .or. size(temp_arr, 4) /= size(ocean_diseq_years)) then
        write(gol, '(a, " : Isotopic disequilibrium from Colin is not the right size")'), rname ; call goErr
        status=1
        IF_NOTOK_RETURN(status=1)
    end if

    ! copy over the isotopic disequilibrium to the appropriate array
    allocate(ocean_diseq_gridmap(nlon360, nlat180, 12, minval(ocean_diseq_years):maxval(ocean_diseq_years)))
    ocean_diseq_gridmap = temp_arr
    deallocate(temp_arr)

    ! Now allocate the temporary arrays
    allocate(pco2sw_in(nlon360, nlat180), pco2sw(nlon360, nlat180))
    allocate(solubility(nlon360, nlat180), schmidtno(nlon360, nlat180))
    allocate(c14isodis(nlon360, nlat180), flux_fine(nlon360, nlat180))
    allocate(k92(nlon360, nlat180), icefrac(nlon360, nlat180))

    ! calculate the mapping from a 1x1 to the TM5 regions grid
    call calculate_grid_translate

    ! ok
    status = 0

  end subroutine Emission_Fwd_Init

  subroutine Emission_Fwd_After_Read ( status )

    ! --- modules ------------------------------
    implicit none

    ! --- in/out ----------------------------------------------

    integer, intent(out)             :: status

    ! --- const -----------------------------------------------

    character(len=*), parameter      :: rname = mname//'/Emission_Fwd_After_Read'

    ! --- vars ------------------------------------------------


    ! ok
    status = 0

  end subroutine Emission_Fwd_After_Read

  subroutine Emission_Fwd_Done( status )

    ! --- modules ---------------------------------------------
    use user_output_flux1x1,    only : grid_translate_1x1

    implicit none

    ! --- in/out ----------------------------------------------

    integer, intent(out)             :: status

    ! --- const -----------------------------------------------

    character(len=*), parameter      :: rname = mname//'/Emission_Fwd_Done'

    !--- local ------------------------------------------------

    !--- begin ------------------------------------------------

    deallocate(takahashi_pco2_sw)
    deallocate(woa_solubility, woa_schmidt)
    deallocate(ocean_diseq_gridmap, ocean_diseq_years)
    deallocate(pco2sw, pco2sw_in, solubility, schmidtno, c14isodis)
    deallocate(k92, icefrac, flux_fine)

    if (allocated(grid_translate_1x1)) deallocate(grid_translate_1x1)

    ! ok
    status = 0

  end subroutine Emission_Fwd_Done

  ! ***


  !---------------------------------------------------------
  ! o Apply emissions
  ! o Update budgets
  !---------------------------------------------------------

  subroutine Emission_Fwd_Apply( region, tr, status )
    ! ! This routine calculates the ocean disequilibrium fluxes online, so does not use ref_emissions_apri

    ! --- modules ------------------------------
    use GO,                 only : Time_Profile_Index, TDate, Get, Pretty
    use GO,                 only : operator(+), operator(-), operator(/), rTotal
    use dims,               only : iglbsfc, newmonth, newsrun, nlat180
    use dims,               only : isr, ier, jsr, jer
    use global_data,        only : mass_dat, region_dat
    use datetime,           only : date2tau, idate2ddate
    use Emission_Data,      only : tracers_em_info
    use chem_param,         only : ic14ocedis, xm14co2
    use meteodata,          only : u10m_dat, v10m_dat, ci_dat
    use tm5_geometry,       only : lli_1x1
#ifdef with_budgets
    use budget_global,      only : budget_time_profile
    use budget_global,      only : budg_dat, nzon_vg, apply_budget_global, budemig, sum_emission
#endif
    ! variables for writing the 1x1 flux
    use user_output_flux1x1    , only : flux1x1_3d, write_flux1x1, calculate_flux1x1_indices, grid_translate_1x1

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
    integer             ::  idate_mid(6), itau_mid
    type(TDate)         ::  tmid ! midpoint of tr(1) and tr(2)
    real                ::  x, dtime, sum_emission_local, dec_year
    integer             ::  i_period, i_cat, year, month
    integer             ::  i_period_budget
    integer             ::  nzone, nzone_v
    logical             ::  year_found
    real, pointer       ::  u10m(:,:), v10m(:,:)
    ! some variables for writing the 1x1 flux
    real                ::  weight, f_1x1
    integer             ::  flux1x1_tidx, i_1x1, j_1x1, il
    ! debug
    integer             ::  idate_end(6)
    ! end debug

    !--- begin ------------------------------------------------

    tmid = tr(1) + (tr(2)-tr(1))/2
    call Get(tmid, time6=idate_mid)
    call date2tau(idate_mid, itau_mid)

    ! short:
    zoomed => region_dat(region)%zoomed
    rm     => mass_dat(region)%rm_t
    rzm    => mass_dat(region)%rzm_t

    ! timestep emissions
    dtime = abs(rTotal( tr(2) - tr(1), 'sec' ))

    ! get period index for budgets:
#ifdef with_budgets
    if ( apply_budget_global ) then
      call Time_Profile_Index( budget_time_profile, tmid, i_period_budget, status , at_left_side = .true. )
      IF_NOTOK_RETURN(status=1)
    end if
#endif

    ! Calculate some variables necessary for the 1x1 flux
    if (write_flux1x1) call calculate_flux1x1_indices(tr, flux1x1_tidx, weight)

    ! Calculate the global 1x1 flux first
    ! Since the underlying variables change once a month, save time by slicing at the beginning of each month
    if (newsrun .or. newmonth) then
        ! First, check if the requested year is there in Colin's database
        year_found = (idate_mid(1) .ge. minval(ocean_diseq_years)) .and. (idate_mid(1) .le. maxval(ocean_diseq_years))
        if (.not. year_found) then
            write(*, '(a, " : isotopic disequilibrium does not exist for ", i4)') rname, idate_mid(1)
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if
        year  = idate_mid(1)
        month = idate_mid(2)

        ! Now copy over the correct year/month slices into the temporary arrays
        pco2sw_in = takahashi_pco2_sw(:,:,month)
        solubility = woa_solubility(:,:,month)
        schmidtno = woa_schmidt(:,:,month)
        c14isodis = ocean_diseq_gridmap(:,:,month,year)
        ! pco2_sw should have a trend of 1.5 ppm/yr as well, in response to atmospheric growth
        dec_year = idate2ddate(idate_mid)
        pco2sw = 1.0e-6 * (pco2sw_in + 1.5*(dec_year - takahashi_ref_year)) ! mole/mole now
    end if

    ! set up pointers
    u10m => u10m_dat(iglbsfc)%data(:,:,1)
    v10m => v10m_dat(iglbsfc)%data(:,:,1)

    ! following Takahashi et al. (2009), maximum impermeability of ice cover is 0.95
    icefrac = ci_dat(iglbsfc)%data(:,:,1)
    where(ci_dat(iglbsfc)%data(:,:,1) > 0.95) icefrac = max_seaice_cover

    ! Wanninkhof (1992) calculates the gas transfer velocity as
    ! k = 0.31 * u^2 * (Sc/660)^(-1/2)
    ! where u is the wind speed in m/s, Sc is the Schmidt number, and k is the gas transfer velocity in cm/hour

    k92 = 0.0
    where ((solubility .ge. 0.0) .and. (schmidtno .ge. 0.0)) &     ! masked to WOA09 ocean points
        k92 = wanninkhof_prefactor * (u10m**2+v10m**2)/sqrt(schmidtno/660.0) * 1.0e-2/3600.0
    ! Wanninkhof's formula gives k in cm/hr. The factor of 1.0E-2/3600.0 is to convert to meters/sec.

    ! Given the gas transfer velocity, the ocean to atmosphere flux is (Wanninkhof, 1992)
    ! F = k * L * pCO2_sw
    ! where L is the solubility in moles/m^3/atmosphere (concentration/pressure),
    ! pCO2_sw is the partial pressure of CO2 in water, in atmospheres,
    ! so that [F] = m/s * mol/m^3/atmos * atmos = mol/m^2/s
    ! The disequilibrium flux is F * (Del_ocean - Del_atmos), in units of mol/m^2/s per mil
    ! Remove the factor of 1000 from Delta
    flux_fine = 0.0
    where(pco2sw .gt. 0.0) flux_fine = k92 * solubility * pco2sw * c14isodis/1000.0

    ! Now reduce the flux where there is a lot of sea ice
    flux_fine = flux_fine * (1.0-icefrac)

    ! To convert from mol/m^2/s per mil to Kg 14CO2/m^2/s, multiply by
    ! rstd/alpha (mol 12C --> mol 14C)
    ! xm14co2 (mol 14C --> grams 14CO2)
    ! 1/1000 (grams 14CO2 --> Kg 14CO2)

    flux_fine = flux_fine * (rstd/alpha) * xm14co2 / 1000.  ! from [mol m-2 s-1 per mil] to [kg 14CO2 m-2 s-1]
    do j = 1, nlat180
        flux_fine(:,j) = flux_fine(:,j) * lli_1x1%area_m2(j) ! Kg 14CO2/grid cell/sec
    end do

    ! debug
    if (region == 1) then
        daily_total = daily_total + sum(flux_fine) * dtime ! Kg 14CO2 from this time step
        call Get(tr(2), time6=idate_end)
        if (idate_end(4) == 0 .and. idate_end(5) == 0 .and. idate_end(6) == 0) then
            write(gol, '(a, " : Flux total from ", i4.4, "-", i2.2, "-", i2.2, " = ", g20.10, " Kg 14CO2")') rname, idate_mid(1), idate_mid(2), idate_mid(3), daily_total
            call goPr
            daily_total = 0.0
        end if
    end if
    ! end debug

    ! flux_fine is 1x1, so if I'm to add to user_output_flux1x1, might as well do it here,
    ! but only for region 1, to avoid double counting when this routine is called for multiple regions
    if (region == 1 .and. write_flux1x1) then
        ! flux_fine is Kg 14CO2/grid cell/sec, while flux1x1_3d%prod(:,:,1,flux1x1_tidx,ic14ocedis) requires the total mass of tracer added during this time step
        flux1x1_3d%prod(:,:,1,flux1x1_tidx,ic14ocedis) = flux1x1_3d%prod(:,:,1,flux1x1_tidx,ic14ocedis) + dtime * flux_fine
    end if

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

            x = 0.0 ! mass to be added
            do il = 1, grid_translate_1x1(region)%cell(i,j)%N
                i_1x1 = grid_translate_1x1(region)%cell(i,j)%ilist(il)
                j_1x1 = grid_translate_1x1(region)%cell(i,j)%jlist(il)
                f_1x1 = grid_translate_1x1(region)%cell(i,j)%inv_frac(il)
                x = x + flux_fine(i_1x1, j_1x1) * dtime * f_1x1
            end do

            rm(i,j,1,ic14ocedis)  = rm(i,j,1,ic14ocedis)  + x
#ifdef slopes
            rzm(i,j,1,ic14ocedis) = rzm(i,j,1,ic14ocedis) - x
#endif

            !=========
            ! budget
            !=========
#ifdef with_budgets
            if ( apply_budget_global ) then

               !global budget
               nzone = budg_dat(region)%nzong(i,j)
               nzone_v = nzon_vg(1)

               budemig(nzone,nzone_v,ic14ocedis,i_period_budget) = budemig(nzone,nzone_v,ic14ocedis,i_period_budget) + x ! [kg]
               !budemi_dat(region)%emi(i,j,nzone_v,ico2ff) = &
               !     budemi_dat(region)%emi(i,j,nzone_v,ico2ff) + x ! [kg]

               sum_emission_local = sum_emission_local + x  ! [kg]
            end if
#endif
        end do ! j
    end do ! i
    !$omp end parallel do

#ifdef with_budgets
    if ( apply_budget_global ) sum_emission(region,ic14ocedis) = sum_emission(region,ic14ocedis) + sum_emission_local
#endif

    ! unlink:
    nullify( zoomed )
    nullify( rm )
    nullify( rzm )
    nullify( u10m, v10m )

    ! ok:
    status = 0

  end subroutine Emission_Fwd_Apply

end module Emission_Fwd_C14ocedis

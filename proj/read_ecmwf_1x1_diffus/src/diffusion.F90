!### macro's ###################################################################
!
#define TRACEBACK write (gol,'("in ",a," (",a,", line",i5,")")') rname, __FILE__, __LINE__; call goErr
#define IF_NOTOK_RETURN(action) if (status/=0) then; TRACEBACK; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; TRACEBACK; action; return; end if
!
#include "tm5.inc"
!
!###############################################################################

module diffusion

  use GO, only : gol, goPr, goErr

  !use dims, only                  : nregions, revert
  !use binas, only                 : xmair
  !use chem_param, only            : emis_data
  use Go, only                    : TDate

  implicit none

  ! --- in/out ------------------------------------

  private
  public   ::  Diffusion_Init, Diffusion_Done
  public   ::  Diffusion_Setup

  ! --- custom types -----------------------------
  type T_diffcoeff
    real, allocatable           :: kvh(:,:,:,:)
    real(4), allocatable        :: blh(:,:,:)
    real, allocatable           :: dkg(:,:,:,:), total_weight(:)
    integer, allocatable        :: nsamples(:)
    integer                     :: nsteps
    type(TDate), allocatable    :: t1(:), t2(:)
    integer                     :: cur_date(3)
  end type T_diffcoeff


  ! --- const ------------------------------------

  character(len=*), parameter  ::  mname = 'diffusion'


  ! --- local ------------------------------------
  type(T_diffcoeff), target, allocatable :: dkg_ncfile(:)

  ! diffusion files:
  character(len=256)            :: ecmwf_diffus_dir, ecmwf_blh_dir, dkg_output_dir
  character(len=20)             :: mlevs
  logical                       :: write_mass_flux

  !type(emis_data), target       :: ss(nregions)
  !type(emis_data), target       :: ustar_loc(nregions)
  !type(emis_data), target       :: sr_mix(nregions)

  !--------------------------------------------------------------------------------
  ! global input fields:
  ! phlb(:,:,lm+1)          ! half level pressure [Pa]
  ! gph(:,:,lm+1)           ! height of half-levels [m]    !CMK note gph starts NOW at 1!
  ! t                       ! temperature [K]
  ! q                       ! specific humidity [kg/kg]
  ! uwind                   ! mean wind W-E [m/s]
  ! vwind                   ! mean wind S-N [m/s]
  ! sshf                    ! surface sensible heat flux [W / m^2]
  ! slhf                    ! surface latent heat flux [W / m^2]
  ! ustar (ustar_loc)       ! velocity scale
  !
  ! global output fields:
  ! kvh                     ! eddy diffusivity for heat at top [m^2/s]
  ! pblh                    ! boundary layer height[m]
  ! dkg                                     ! vertical diffusion coefficient [ks s-1]
  ! Adjusted for TM5 by Bram Bregman
  ! April 2005/ adjoint version
  !--------------------------------------------------------------------------------


contains


  ! =====================================================


  subroutine Diffusion_Init( status )

    use GO                 , only : ReadRc
    use global_data        , only : rcF
    use dims               , only : nregions, nlon360, nlat180, im, jm

    implicit none

    ! --- in/out --------------------------------

    integer, intent(out)    ::  status

    ! --- const -------------------------------

    character(len=*), parameter  ::  rname = mname//'/Diffusion_Init'

    ! --- local ---------------------------------

    integer           ::  n

    ! --- begin ---------------------------------

    write (gol,'(a," : entering")') trim(rname) ; call goPr

    ! directory for the ECMWF diffusion files
    call ReadRc(rcF, 'ecmwf.diffusion.dir', ecmwf_diffus_dir, status) ! /scratch3/BMC/co2/METEO/tm5-nc/ec/ei/fc012up2tr3/ml60 on theia
    IF_NOTOK_RETURN(status=1)
    call ReadRc(rcF, 'ecmwf.blh.dir', ecmwf_blh_dir, status) ! /scratch3/BMC/co2/METEO/tm5-nc/ec/ei/fc012up2tr3/sfc on theia
    IF_NOTOK_RETURN(status=1)
    call ReadRc(rcF, 'dkg.1x1.output.dir', dkg_output_dir, status) ! Where should the 1x1 dkg files be written? Needs to have 'tropo25' or equivalent in the path name.
    IF_NOTOK_RETURN(status=1)
    call ReadRc(rcF, 'diffusion.write', write_mass_flux, status, default=.false.) ! Should the 1x1 mass fluxes be written out?
    IF_ERROR_RETURN(status=1)

    ! if this routine is being called with multiple zoom regions, raise an exception
    if (nregions /= 1) then
        write(gol, '(a, " : this version of the diffusion code only works for a single zoom region, not ", i2, " regions")') rname, nregions ; call goErr
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    if (im(1) /= nlon360 .or. jm(1) /= nlat180) then
        write(gol, '(a, " : this version of the diffusion code only works for global 1x1 runs")') rname ; call goErr
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    allocate(dkg_ncfile(nregions))
    do n = 1, nregions
        dkg_ncfile(n)%cur_date(:) = -9999
    end do

    !
    ! done
    !
    write (gol,'(a," : done")') trim(rname) ; call goPr
    ! ok
    status = 0

  end subroutine Diffusion_Init


  ! ***


  subroutine Diffusion_Done( status )

    use dims,   only : nregions

    implicit none
    ! --- in/out --------------------------------

    integer, intent(out)    ::  status

    ! --- const -------------------------------

    character(len=*), parameter  ::  rname = mname//'/Diffusion_Done'

    integer     :: region

    ! --- begin ---------------------------------

    if (write_mass_flux) then
        do region = 1, nregions
            call write_dkg_file(region, status)
            IF_NOTOK_RETURN(status=1)
        end do
    end if

    deallocate(dkg_ncfile)
    !deallocate(file_complete)

    ! ok
    status = 0

  end subroutine Diffusion_Done


  ! ***


  ! called every timestep, setup OH fields etc

  subroutine Diffusion_Setup( t1, t2, status )

    use GO,     only : TDate
    use dims,   only : nregions

    implicit none

    ! --- in/out --------------------------------

    type(TDate), intent(in)   ::  t1, t2
    integer, intent(out)      ::  status

    ! --- const -------------------------------

    character(len=*), parameter  ::  rname = mname//'/Diffusion_Setup'

    integer     :: region

    ! --- begin ---------------------------------
    !write (gol,'(a," : entering")') trim(rname) ; call goPr

    ! ...
    ! copied from 'sources_sinks/trace_after_read
    ! ...
    do region = 1, nregions

        call read_diffusion(region, t1, t2, status)

        if ( status > 0 ) then
            ! error reading
            TRACEBACK; status=1; return
        else if ( status < 0 ) then
            ! dkg file could not be found --> raise error
            write(gol, '(a, " : this version of the diffusion code only reads ECMWF diffus files, and does not calculate diffusion")') ; call goErr
            IF_NOTOK_RETURN(status=1)
        end if

    end do ! region

    !write (gol,'(a," : done")') trim(rname) ; call goPr

    ! ok
    status = 0

  end subroutine Diffusion_Setup


  !
  ! Read vertical diffusion coefficients from file and store in dkg_ncfile%kvh
  !
  ! Output:
  !  o status      0 = ok
  !               -1 = file not available for at least one region
  !                1 = read error
  !

  subroutine read_diffusion(region, t1, t2, status)

    ! --- modules ------------------------------

    use file_netcdf
    use Go,             only : TDate, operator(+), operator(-), operator(/), operator(.gt.), operator(.lt.), Pretty
    use Go,             only : Get, NewDate, rTotal
    use dims,           only : revert, region_name, newday, newsrun, lmax_conv, im, jm, lmax_conv, lm, echlevs, lme
    use global_data,    only : conv_dat
    use MeteoData,      only : gph_dat, m_dat

    implicit none

    ! --- in/out ----------------------------------------------

    integer, intent(in)             :: region
    type(TDate), intent(in)         ::  t1, t2
    integer, intent(out)            ::  status

    ! --- const -----------------------------------------------

    character(len=*), parameter      :: rname = mname//'/read_diffusion'

    ! --- local -----------------------------------------------

    character(len=256)              :: diffusion_fname, blh_fname
    integer, dimension(6)           :: file_date
    logical                         :: new_file, file_exist, index_found
    integer                         :: tidx, nc_id_diffus, nc_id_blh, i, l, nsteps
    type(TDate)                     :: tmid
    integer, allocatable            :: t_temp(:,:,:), map_ec_to_tm(:)
    real, pointer                   :: gph(:,:,:), m(:,:,:), kvh(:,:)
    real(4), allocatable            :: kvh_temp(:,:,:,:)
    real                            :: weight

    ! --- begin -----------------------------------------------

    !write(gol, '(a, " : entering")') rname ; call goPr

    ! Does a new file need to be read?
    if ( revert == 1 ) then
        ! forward order:
        call Get( t1, time6=file_date )
        weight = rTotal(t2 - t1, 'sec')
    else
        ! reverse order:
        call Get( t2, time6=file_date )
        weight = rTotal(t1 - t2, 'sec')
    end if

    ! Do we need to read a new file? Yes if file_date is not the same as cur_date.
    new_file = any(file_date(1:3) /= dkg_ncfile(region)%cur_date)

    !write(gol, '(a, " called for region ", i1, " with t1 = ", a, " and t2 = ", a, ", need to read new file = ", l1)') &
        !rname, region, trim(Pretty(t1)), trim(Pretty(t2)), new_file
    !call goPr

    if (new_file) then

        ! Should we write out the older mass fluxes?
        if (write_mass_flux) then
            if (.not. newsrun) then
                call write_dkg_file(region, status)
                IF_NOTOK_RETURN(status=1)
            end if
        end if

        ! get file name:
        call diffusion_filename( region_name(region), t1, t2, diffusion_fname, blh_fname, status )
        IF_NOTOK_RETURN(status=1)

        ! If the file is not there, return with status = -1, so that calc_kzz can be called.
        ! However, once a file for a particular day has not been found, always return status = -1
        ! for that day. This is to prevent reading of incomplete files.
        inquire( file=trim(diffusion_fname), exist=file_exist )
        if ( .not. file_exist ) then
            ! the file doesn't exist for a day, so doesn't exist for all time steps in that day
            !file_complete(region) = .false. ! this will be reset when a day boundary is crossed
            write (gol,'(a,": diffus file not found for region ", a, " for date ", i4.4, "-", i2.2, "-", i2.2)') &
                rname, region_name(region), file_date(1:3); call goPr
            status = -1; return
        end if

        ! deallocate the old arrays
        if (allocated(dkg_ncfile(region)%kvh)) deallocate(dkg_ncfile(region)%kvh)
        if (allocated(dkg_ncfile(region)%blh)) deallocate(dkg_ncfile(region)%blh)
        if (allocated(dkg_ncfile(region)%t1))  deallocate(dkg_ncfile(region)%t1)
        if (allocated(dkg_ncfile(region)%t2))  deallocate(dkg_ncfile(region)%t2)
        if (write_mass_flux) then
            if (allocated(dkg_ncfile(region)%dkg)) deallocate(dkg_ncfile(region)%dkg)
            if (allocated(dkg_ncfile(region)%nsamples)) deallocate(dkg_ncfile(region)%nsamples)
            if (allocated(dkg_ncfile(region)%total_weight)) deallocate(dkg_ncfile(region)%total_weight)
        end if

        write(gol, '(a, " : Reading diffusion coefficients from ", a)') rname, trim(diffusion_fname) ; call goPr

        nc_id_diffus = nc_open(diffusion_fname, 'r')
        nc_id_blh = nc_open(blh_fname, 'r')

        nsteps = nc_get_dim(nc_id_diffus, 'time')

        dkg_ncfile(region)%nsteps = nsteps
        dkg_ncfile(region)%blh = nc_read_var(nc_id_blh, 'blh')

        kvh_temp = nc_read_var(nc_id_diffus, 'K') ! m^2/sec, defined on the original set of levels
        allocate(map_ec_to_tm(lm(region)+1))
        map_ec_to_tm = lme - echlevs ! e.g., for 60->25 layers, [0, 2, 4, 6, ... 56, 60]
        map_ec_to_tm = map_ec_to_tm + 1 !                ibid., [1, 3, 5, 7, ... 57, 61]
        allocate(dkg_ncfile(region)%kvh(im(region), jm(region), 0:lm(region), nsteps)) ! defined at the boundaries
        dkg_ncfile(region)%kvh = kvh_temp(:, :, map_ec_to_tm, :)
        deallocate(kvh_temp, map_ec_to_tm)

        ! the t1 and t2 arrays require a bit more work
        t_temp = nc_read_var(nc_id_diffus, 'timevalues_bounds') ! 2x6x8
        allocate(dkg_ncfile(region)%t1(nsteps))
        do i = 1, nsteps
            dkg_ncfile(region)%t1(i) = NewDate(time6=t_temp(1,:,i))
        end do
        allocate(dkg_ncfile(region)%t2(nsteps))
        do i = 1, nsteps
            dkg_ncfile(region)%t2(i) = NewDate(time6=t_temp(2,:,i))
        end do
        deallocate(t_temp)

        dkg_ncfile(region)%cur_date = file_date(1:3)

        ! allocate the dkg and nsample arrays
        if (write_mass_flux) then
            allocate(dkg_ncfile(region)%dkg(im(region), jm(region), lmax_conv, nsteps))
            dkg_ncfile(region)%dkg = 0.0
            allocate(dkg_ncfile(region)%nsamples(nsteps))
            dkg_ncfile(region)%nsamples = 0
            allocate(dkg_ncfile(region)%total_weight(nsteps))
            dkg_ncfile(region)%total_weight = 0.0
        end if

        call nc_close(nc_id_diffus)
        call nc_close(nc_id_blh)

    else

        nsteps = dkg_ncfile(region)%nsteps

    end if

    ! we now need to search for the average of t1 and t2 and see which bin that falls in
    tmid = t1 + (t2-t1)/2.0
    index_found = .false.
    do i = 1, nsteps
        if ((dkg_ncfile(region)%t1(i) .lt. tmid) .and. (dkg_ncfile(region)%t2(i) .gt. tmid)) then
            index_found = .true.
            tidx = i
            exit
        end if
    end do

    if (.not. index_found) then
        write(gol,'(a, ": diffusion coeff between ", a, " and ", a, " for region ", a, " does not exist in file")') &
            rname, trim(Pretty(t1)), trim(Pretty(t2)), region_name(region)
        call goPr
        status = -1
        return
    end if

    ! kvh is the diffusion coefficient, while dkg is the mass flux
    gph => gph_dat(region)%data
    m   => m_dat(region)%data

    do l = 1, lmax_conv-1
        ! dh between layer centers:
        ! dh(l+1/2) = [h(l+1)+h(l+2)]/2 - [h(l)+h(l+1)]/2 = [h(l+2)-h(l)]/2
        ! average mass:
        !   mh(l+1/2) = [m(l)+m(l+1)]/2
        ! conversion:
        !   dkg = kvh mh / dh**2
        ! if original 'kvh' has unit [m2/s], then new unit is [kg/s]
        ! kvh is lon x lat x lev x time, defined on the upper edges
        kvh => dkg_ncfile(region)%kvh(1:im(region), 1:jm(region), l, tidx)
        conv_dat(region)%dkg(1:im(region), 1:jm(region), l) = merge(kvh, 0., kvh > 0.0) * 2.0 &
            * (m(1:im(region), 1:jm(region), l+1) + m(1:im(region), 1:jm(region), l)) / (gph(1:im(region), 1:jm(region), l+2) - gph(1:im(region), 1:jm(region), l))**2
        nullify(kvh)
    end do
    conv_dat(region)%dkg(:,:,lmax_conv) = 0.0

    ! store these dkg values
    if (write_mass_flux) then
        dkg_ncfile(region)%dkg(:,:,:,tidx) = dkg_ncfile(region)%dkg(:,:,:,tidx) + weight * conv_dat(region)%dkg(:,:,:)
        dkg_ncfile(region)%nsamples(tidx) = dkg_ncfile(region)%nsamples(tidx) + 1
        dkg_ncfile(region)%total_weight(tidx) = dkg_ncfile(region)%total_weight(tidx) + weight
    end if

    conv_dat(region)%blh = dkg_ncfile(region)%blh(:,:,tidx)

    nullify(gph, m)

    !write(gol, '(a, " : done")') rname ; call goPr

    status = 0

  end subroutine read_diffusion

  subroutine diffusion_filename( region_name, t1, t2, diffus_filename, blh_filename, status )

    use GO  , only : TDate
    use GO  , only : pathsep
    use GO  , only : Get
    use Dims, only : revert

    implicit none

    ! --- in/out ----------------------------------------------

    character(len=*), intent(in)     ::  region_name
    type(TDate), intent(in)          ::  t1, t2
    character(len=*), intent(out)    ::  diffus_filename, blh_filename
    integer, intent(out)             ::  status

    ! --- const -----------------------------------------------

    character(len=*), parameter      :: rname = mname//'diffusion_filename'

    ! --- local -----------------------------------------------

    integer     :: idater(6)

    ! --- begin -----------------------------------------------

    ! time range in 'forward' order, used in filename:
    if ( revert == 1 ) then
      ! forward order:
      call Get( t1, time6=idater )
    else
      ! reverse order:
      call Get( t2, time6=idater )
    end if

    ! sample filename: /scratch3/BMC/co2/METEO/tm5-nc/ec/ei/fc012up2tr3/ml60/glb100x100/2015/01/diffus_20150123_00p03.nc
    write(diffus_filename, '(4a, i4.4, a1, i2.2, a1, "diffus_", i4.4, 2i2.2, "_00p03.nc")') &
        trim(ecmwf_diffus_dir), pathsep, trim(region_name), pathsep, &
        idater(1), pathsep, idater(2), pathsep, idater(1:3)

    ! sample filename: /scratch3/BMC/co2/METEO/tm5-nc/ec/ei/fc012up2tr3/sfc/glb100x100/2015/06/blh_20150603_00p03.nc
    write(blh_filename, '(4a, i4.4, a1, i2.2, a1, "blh_", i4.4, 2i2.2, "_00p03.nc")') &
        trim(ecmwf_blh_dir), pathsep, trim(region_name), pathsep, &
        idater(1), pathsep, idater(2), pathsep, idater(1:3)

    ! ok
    status = 0

  end subroutine diffusion_filename

  function dkg_filename(region_name, idater, status)

    use GO,     only : pathsep, Get
    !use dims,   only : revert

    implicit none

    ! --- in/out ----------------------------------------------

    character(len=*), intent(in)     ::  region_name
    integer, intent(in)              ::  idater(3)
    !type(TDate), intent(in)          ::  t1, t2
    integer, intent(out)             ::  status

    ! --- const -----------------------------------------------

    character(len=*), parameter      :: rname = mname//'dkg_filename'

    ! --- local -----------------------------------------------

    !integer             :: idater(6)
    character(len=265)  :: dkg_filename

    ! --- begin -----------------------------------------------

    ! time range in 'forward' order, used in filename:
    !if ( revert == 1 ) then
      !! forward order:
      !call Get( t1, time6=idater )
    !else
      !! reverse order:
      !call Get( t2, time6=idater )
    !end if

    ! sample filename: $(dkg_output_dir)/glb100x100/2015/01/dkg_20150123.nc
    write(dkg_filename, '(4a, i4.4, a1, i2.2, a1, "dkg_", i4.4, 2i2.2, ".nc")') trim(dkg_output_dir), pathsep, trim(region_name), pathsep, idater(1), pathsep, idater(2), pathsep, idater(1:3)

    status = 0

  end function dkg_filename

  subroutine write_dkg_file(region, status)

    use file_netcdf
    use dims,       only : region_name, im, jm, lmax_conv, revert
    use misctools,  only : check_dir
    use Go,         only : Get

    implicit none

    ! --- in/out ----------------------------------------------

    integer, intent(in)             :: region
    !type(TDate), intent(in)         :: t1, t2
    integer, intent(out)            :: status

    ! --- const -----------------------------------------------

    character(len=*), parameter      :: rname = mname//'/write_dkg_file'

    ! --- local -----------------------------------------------

    character(len=256)              :: fname
    integer                         :: output_fid, i
    integer                         :: store_deflate_lvl
    logical                         :: store_deflate
    integer, allocatable            :: idate_temp(:,:)
    !logical                         :: old_file
    !integer                         :: output_fid, tidx, io_stat
    !integer                         :: dim_im, dim_jm, dim_lm, dim_lmax, dim_t, dim_d
    !integer                         :: var_dkg, var_kvh, var_t1, var_t2, var_blh, deflate, shuffle
    !integer                         :: temp_date(6)

    ! --- begin -----------------------------------------------

    ! This should never be called from the adjoint, because diffusion files should be written during a forward run
    if (revert /= 1) then
        write(gol, '(a, " should only be called from a forward run")') rname; call goErr
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    if (.not. write_mass_flux) then
        write(gol, '(a, " should not be called if diffusion.write is False")') rname; call goErr
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    do i = 1, dkg_ncfile(region)%nsteps
        dkg_ncfile(region)%dkg(:,:,:,i) = dkg_ncfile(region)%dkg(:,:,:,i)/dkg_ncfile(region)%total_weight(i)
    end do

    ! get file name:
    fname = dkg_filename(region_name(region), dkg_ncfile(region)%cur_date, status)
    IF_NOTOK_RETURN(status=1)

    ! create the folder if it doesn't already exist
    call check_dir(fname)

    output_fid = nc_open(fname, 'c')

    call nc_create_dim(output_fid, 'im', im(region), status)
    IF_NOTOK_RETURN(status=1)
    call nc_create_dim(output_fid, 'jm', jm(region), status)
    IF_NOTOK_RETURN(status=1)
    call nc_create_dim(output_fid, 'lmax_conv', lmax_conv, status)
    IF_NOTOK_RETURN(status=1)
    call nc_create_dim(output_fid, 'steps', dkg_ncfile(region)%nsteps, status)
    IF_NOTOK_RETURN(status=1)
    call nc_create_dim(output_fid, 'time_comps', 6, status)
    IF_NOTOK_RETURN(status=1)

    store_deflate = nc_variables_deflate
    store_deflate_lvl = nc_deflate_level
    nc_variables_deflate = .true.
    nc_deflate_level = 1

    call nc_dump_var(output_fid, 'dkg', (/ 'im       ', 'jm       ', 'lmax_conv', 'steps  ' /), dkg_ncfile(region)%dkg(:,:,:,:), (/ 'unit' /), (/ 'kg/s' /))
    call nc_dump_var(output_fid, 'nsamples', (/'steps'/), dkg_ncfile(region)%nsamples, (/'long_name'/), (/'number of dynamic time steps averaged'/))
    call nc_dump_var(output_fid, 'total_weight', (/'steps'/), dkg_ncfile(region)%total_weight, (/'long_name'/), (/'total weight (should equal the number of seconds in step)'/))

    allocate(idate_temp(6, dkg_ncfile(region)%nsteps))
    do i = 1, dkg_ncfile(region)%nsteps
        call Get(dkg_ncfile(region)%t1(i), time6=idate_temp(:,i))
    end do
    call nc_dump_var(output_fid, 't_start', (/'time_comps', 'steps     '/), idate_temp, (/'long_name'/), (/'start of time window'/))

    do i = 1, dkg_ncfile(region)%nsteps
        call Get(dkg_ncfile(region)%t2(i), time6=idate_temp(:,i))
    end do
    call nc_dump_var(output_fid, 't_end', (/'time_comps', 'steps     '/), idate_temp, (/'long_name'/), (/'end of time window'/))
    deallocate(idate_temp)

    call nc_close(output_fid)

    nc_variables_deflate = store_deflate
    nc_deflate_level = store_deflate_lvl

    write(gol, '(a, " : wrote diffusive mass fluxes to ", a)') rname, trim(fname) ; call goPr
    status = 0

  end subroutine write_dkg_file

end module diffusion

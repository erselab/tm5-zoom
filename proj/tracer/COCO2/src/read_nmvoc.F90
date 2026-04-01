!### macro's ###################################################################
!
#define TRACEBACK write (gol,'("in ",a," (",a,", line",i5,")")') rname, __FILE__, __LINE__; call goErr
#define IF_NOTOK_RETURN(action) if (status/=0) then; TRACEBACK; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; TRACEBACK; action; return; end if
!
!###############################################################################
!
#include "tm5.inc"

module read_nmvoc

use go,                 only : gol, goErr
use read_fvert,         only : fvert_data
use dims,               only : nregions

implicit none

private

public  :: fvert_nmhc, nmhc_from_file, read_NMHC_profile, write_NMHC_profile, NMHC_choice, nmhc_contains_ch4

type(fvert_data), dimension(nregions), target   :: fvert_nmhc ! NMVOC production CO profile

! Choice for NMHC injection profile
integer, parameter      :: NMHC_TM4_ECPL = 1
integer, parameter      :: NMHC_TM5_MP = 2

! The default should be a nonsensical value
integer                 :: NMHC_choice = -99

character(len=*), parameter :: mname = 'read_nmvoc'
logical                     :: nmhc_from_file
logical                     :: nmhc_contains_ch4 = .false. ! whether the CO production already contains methane or not

! Which year/month/day has been read in last? Start with invalid values to trigger an error in case of coding problem
integer                 :: cur_month = -1

contains

subroutine read_NMHC_profile(year, month, status)

    ! This routine is called once every newmonth (and at the beginning of a run) to potentially read the NMHC vertical
    ! profiles for that month. Depending on the choice of profile, it will do nothing unless a new profile is available.

    ! --- modules ---------------
    use dims,           only : newsrun, newmonth, region_name
    use file_netcdf
    use dims,           only : im, jm, lm
    use netcdf,         only : nf90_get_att, NF90_NOERR, NF90_GLOBAL
    use Go,             only : ReadRc
    use global_data,    only : rcF
    ! The following two only needed for producing nicely formatted output
    use datetime,       only : tstamp
    use dims,           only : itau, kmain

    ! --- in/out ----------------
    integer, intent(in)     :: year, month
    integer, intent(out)    :: status

    ! --- constant --------------
    character(len=*), parameter :: rname = mname//'/read_NMHC_profile'

    ! --- local -----------------
    character(len=256)      :: write_string, input_dir, fvert_store_file_name, ch4_include
    integer                 :: region, NMHC_choice_file, nc_id, grp_id, ntime
    integer                 :: io_status
    real, allocatable       :: dummy_4d(:,:,:,:)

    ! --- begin -----------------
    do region = 1, nregions
        if (allocated(fvert_nmhc(region)%d4)) deallocate(fvert_nmhc(region)%d4)
        if (allocated(fvert_nmhc(region)%filled)) deallocate(fvert_nmhc(region)%filled)
    end do

    call ReadRc( rcF, 'my.run.dir', input_dir, status)
    IF_NOTOK_RETURN(status=1)

    if (nmhc_contains_ch4) then
        ch4_include = 'w_methane/'
    else
        ch4_include = 'wo_methane/'
    end if

    select case (NMHC_choice)
        case (NMHC_TM4_ECPL)
            write(fvert_store_file_name, '(a,"/NMHC/TM4_ECPL/",a,i4.4,"/nmhc_",i4.4,i2.2,".nc4")') trim(input_dir), trim(ch4_include), year, year, month
        case (NMHC_TM5_MP)
            write(fvert_store_file_name, '(a,"/NMHC/TM5_MP/",a,i4.4,"/nmhc_",i4.4,i2.2,".nc4")') trim(input_dir), trim(ch4_include), year, year, month
        case default
            write (*,'("ERROR - Invalid choice for NMHC: ",i3)') NMHC_choice
            status = 1
            IF_NOTOK_RETURN(status=1)
    end select

    inquire(file=trim(fvert_store_file_name), exist=nmhc_from_file)

    if (nmhc_from_file) then
        nc_id = nc_open(fvert_store_file_name, 'r')
        io_status = nf90_get_att(nc_id, NF90_GLOBAL, 'NMHC_choice', NMHC_choice_file)
        if (io_status /= NF90_NOERR) then
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if
        if (NMHC_choice_file /= NMHC_choice) then
            write(0,'(a, " : NMHC choice in the fvert file does not match current NMHC choice")') rname
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if

        do region = 1, nregions
            grp_id = nc_get_group(nc_id, region_name(region))
            dummy_4d = nc_read_var(grp_id, 'fvert_nmhc')
            ntime = size(dummy_4d, 1)
            allocate(fvert_nmhc(region)%d4(ntime, im(region), jm(region), lm(region)))
            fvert_nmhc(region)%d4 = dummy_4d
            deallocate(dummy_4d)
            allocate(fvert_nmhc(region)%filled(ntime))
            fvert_nmhc(region)%filled = .true.
        end do
        call nc_close(nc_id)
        write(write_string, '(a, " : read in fvert_nmhc for ", i4.4, "-", i2.2)') rname, year, month
        call tstamp(kmain, itau, trim(write_string))

    else
        ! A coarsened fvert_nmhc file does not exist
        write(write_string, '(a, " : fvert_nmhc to be calculated online for ", i4.4, "-", i2.2)') rname, year, month
        call tstamp(kmain, itau, trim(write_string))

        ! Read the TM5 or TM4 produced NMHC profiles
        select case (NMHC_choice)
            case (NMHC_TM5_MP)
                call read_NMVOC_prod_TM5(month, status)
                IF_NOTOK_RETURN(status=1)

            case (NMHC_TM4_ECPL)
                call read_NMVOC_prod_ECPL(month, status)
                IF_NOTOK_RETURN(status=1)

            case default
                write (*,'("ERROR - Invalid choice for NMHC injection profile: ", i3)') NMHC_choice
                status = 1
                IF_NOTOK_RETURN(status=1)

        end select

    end if

    status = 0

end subroutine read_NMHC_profile

subroutine write_NMHC_profile(year, month, status)

    ! Write out the fvert_nmhc profiles as calculated online

    ! --- modules ---------------------
    use dims,           only : region_name, nregions, im, jm, lm
    use Go,             only : ReadRc
    use global_data,    only : rcF
    use misctools,      only : check_dir
    use file_netcdf
    use netcdf,         only : NF90_GLOBAL, nf90_put_att, NF90_NOERR
    ! The following two only needed for producing nicely formatted output
    use datetime,       only : tstamp
    use dims,           only : itau, kmain

    ! --- in/out ----------------------
    integer, intent(in)     :: year, month
    integer, intent(out)    :: status

    ! --- const -----------------------
    character(len=*), parameter      :: rname = mname//'/write_NMHC_profile'

    ! --- local -----------------------
    character(len=256)      :: write_string, input_dir, fvert_store_file_name, ch4_include
    integer                 :: n_time, io_status, region, nc_id, grp_id

    call ReadRc( rcF, 'my.run.dir', input_dir, status)
    IF_NOTOK_RETURN(status=1)

    if (nmhc_contains_ch4) then
        ch4_include = 'w_methane/'
    else
        ch4_include = 'wo_methane/'
    end if

    select case (NMHC_choice)
        case (NMHC_TM5_MP)
            write(fvert_store_file_name, '(a,"/NMHC/TM5_MP/",a,i4.4,"/nmhc_",i4.4,i2.2,".nc4")') trim(input_dir), trim(ch4_include), year, year, month
        case (NMHC_TM4_ECPL)
            write(fvert_store_file_name, '(a,"/NMHC/TM4_ECPL/",a,i4.4,"/nmhc_",i4.4,i2.2,".nc4")') trim(input_dir), trim(ch4_include), year, year, month
        case default
            write (*,'("ERROR - Invalid choice for NMHC: ", i3)') NMHC_choice
            status = 1
            IF_NOTOK_RETURN(status=1)
    end select

    ! How many fields per day?
    n_time = size(fvert_nmhc(1)%d4, 1)

    call check_dir(fvert_store_file_name)
    nc_id = nc_open(fvert_store_file_name, 'c')
    io_status = nf90_put_att(nc_id, NF90_GLOBAL, 'NMHC_choice', NMHC_choice)
    if (io_status /= NF90_NOERR) then
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    do region = 1, nregions
        grp_id = nc_create_group(nc_id, region_name(region))
        call nc_create_dim(grp_id, 'nlon', im(region))
        call nc_create_dim(grp_id, 'nlat', jm(region))
        call nc_create_dim(grp_id, 'nlay', lm(region))
        call nc_create_dim(grp_id, 'ntim', n_time)
        call nc_dump_var(grp_id, 'fvert_nmhc', (/'ntim','nlon','nlat','nlay'/), fvert_nmhc(region)%d4, (/'unit'/), (/'fraction of surface emission'/))
        deallocate(fvert_nmhc(region)%d4)
        deallocate(fvert_nmhc(region)%filled)
    end do
    call nc_close(nc_id)

    write(write_string, '(a, " : wrote out fvert_nmhc for ", i4.4, "-", i2.2)') rname, year, month
    call tstamp(kmain, itau, trim(write_string))

    status = 0

end subroutine write_NMHC_profile

subroutine read_NMVOC_prod_ECPL(month, status)

    ! This is a routine that reads the old NMVOC vertical profile from TM4 ECPL.

    ! --- modules ------------
    use file_netcdf
    use global_data,    only : RcF
    use meteodata,      only : pclim_dat
    use Go,             only : ReadRc, goPr
    use grid_type_ll,   only : TllGridInfo, Init
    use grid,           only : fill3D
    use tm5_geometry,   only : lli, levi, lli_1x1
    use dims,           only : im, jm, lm, iglbsfc

    ! --- in/out -------------
    integer, intent(in)     :: month
    integer, intent(out)    :: status

    ! --- constant -----------
    character(len=*), parameter :: rname = mname//'/read_NMVOC_prod_ECPL'

    ! --- local --------------
    character(len=512)      :: fvert_nmvoc_filename, fvert_inputdir, fvert_fname
    logical                 :: file_exist
    integer                 :: nc_id, region, imr, jmr, i, j, ntime
    real, allocatable       :: fvert_dum_4d(:,:,:,:), fvert_dum_3d(:,:,:), dummy_fvert(:,:,:)
    real                    :: fvert_dlon, fvert_dlat, fvert_sum
    type(TllGridInfo)       :: fvert_lli

    ! --- begin --------------

    ! Have we already read this month's profiles?
    if (cur_month == month) return
    cur_month = month

    call ReadRc( rcf, 'fvert.nmvoc', fvert_nmvoc_filename , status)
    IF_NOTOK_RETURN(status=1)
    call ReadRc( rcf, 'fvert.inputdir', fvert_inputdir , status)
    IF_NOTOK_RETURN(status=1)

    write(fvert_fname,'(a,a1,a)') trim(fvert_inputdir),'/',trim(fvert_nmvoc_filename)
    inquire(file=trim(fvert_fname),exist=file_exist)

    if (.not. file_exist) then
        write(gol, *) trim(fvert_fname), ' File not found' ; call GoErr
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    nc_id = nc_open(trim(fvert_fname), 'r', status)
    IF_NOTOK_RETURN(status=1)
    fvert_dum_4d = nc_read_var(nc_id, 'fvert')
    fvert_dlon = 360.0/size(fvert_dum_4d, 1)
    fvert_dlat = 180.0/size(fvert_dum_4d, 2)
    call Init(fvert_lli, -180.0+0.5*fvert_dlon, fvert_dlon, size(fvert_dum_4d, 1), &
        -90.0+0.5*fvert_dlat, fvert_dlat, size(fvert_dum_4d, 2), status)
    IF_NOTOK_RETURN(status=1)
    allocate(fvert_dum_3d(size(fvert_dum_4d, 1), size(fvert_dum_4d, 2), size(fvert_dum_4d, 3)))

    ! Note: in Python the field was written with dimensions 12,25,45,60,
    ! it is read in in Fortran with dimensions reversed: 60,45,25,12...
    fvert_dum_3d(:,:,:) = fvert_dum_4d(:,:,:,month)
    deallocate(fvert_dum_4d)
    call nc_close(nc_id)

    ! This NMVOC does not have a diurnal cycle
    ntime = 1
    do region = 1, nregions
        imr = im(region)
        jmr = jm(region)
        ! We try the regular Fill3D, and if that fails, we first fill a global 1x1 grid, then use that to fill the target
        ! grid. This is Maarten's suggesiton, btw. Furthermore, fvert is supposed to sum up to 1 vertically, and after
        ! re-gridding we should check and enforce that. Note that all this will work if and only if the input fvert was
        ! produced on the same vertical grid as the model. Otherwise, we are lost, lost, lost...
        if (allocated(fvert_nmhc(region)%d4)) deallocate(fvert_nmhc(region)%d4)
        if (allocated(fvert_nmhc(region)%filled)) deallocate(fvert_nmhc(region)%filled)

        allocate(fvert_nmhc(region)%d4(ntime, im(region), jm(region), lm(region)))
        allocate(fvert_nmhc(region)%filled(ntime))
        fvert_nmhc(region)%filled = .false.

        call Fill3D( lli(region), levi, 'n', pclim_dat(region)%data(:,:,1), &
            fvert_nmhc(region)%d4(1,:,:,:), fvert_lli, levi, fvert_dum_3d, 'mass-aver', status )

        if (status > 0) then
            ! Regridding fvert failed, possibly because the region boundaries do not fall on 6x4 edges
            ! First, re-grid to 1x1
            write(*,'("Direct regridding of fvert_nmvoc to region ", i1, " did not work, going via global 1x1")') region
            allocate(dummy_fvert(360,180,lm(region)))
            call Fill3D(lli_1x1, levi, 'n', pclim_dat(iglbsfc)%data(:,:,1), dummy_fvert, fvert_lli, levi, fvert_dum_3d, 'mass-aver', status)
            IF_NOTOK_RETURN(status=1)
            ! Now, re-grid to the region
            call Fill3D(lli(region), levi, 'n', pclim_dat(region)%data(:,:,1), fvert_nmhc(region)%d4(1,:,:,:), lli_1x1, levi, dummy_fvert, 'mass-aver', status)
            IF_NOTOK_RETURN(status=1)
            deallocate(dummy_fvert)
        end if

        ! Make sure vertical sum is 1
        do i = 1, imr
            do j = 1, jmr
                fvert_sum = sum(fvert_nmhc(region)%d4(1,i,j,:))
                if (fvert_sum < 0.1) then
                    fvert_nmhc(region)%d4(1,i,j,:) = 0.0
                    fvert_nmhc(region)%d4(1,i,j,1) = 1.0
                else
                    fvert_nmhc(region)%d4(1,i,j,:) = fvert_nmhc(region)%d4(1,i,j,:)/fvert_sum
                end if
            end do
        end do

        fvert_nmhc(region)%filled = .true.

    end do ! region

    deallocate(fvert_dum_3d)

    status = 0

end subroutine read_NMVOC_prod_ECPL

subroutine read_NMVOC_prod_TM5(month, status)

    ! Maarten Krol produced some CO production fields by running TM5 MP. They include total CO production, and the CO production
    ! from CH4, as calculated by k[CH4][OH]. This routine reads in those fields, which are separated by month, and coarsens them.
    ! This routine only calculates the profile. It does not calculate the actual mass of CO produced, since that is read in as a
    ! surface emission field.

    ! --- modules ------------
    use file_netcdf
    use global_data,    only : RcF
    use Go,             only : ReadRc
    ! One of the assumptions we can make is that the model will be run off EI meteo, which means that whatever layer definition
    ! we have, it will be a subset of the original 60 layers. Which is great, since the NMVOC fields are defined on the original
    ! 60 layers.
    use const_ec_v,     only : lme ! only for checking if the supplied NMVOC fields are on the native EC grid
    use dims,           only : im, jm, lm, echlevs
    use dims,           only : xbeg, xend, ybeg, yend, dx, dy, xref, yref
    ! We only need a tool to redistribute the masses on a 2D grid
    use grid_3d,        only : regrid_2d
    use tm5_geometry,   only : lli

    ! --- in/out -------------
    integer, intent(in)     :: month
    integer, intent(out)    :: status

    ! --- constant -----------
    character(len=*), parameter :: rname = mname//'/read_NMVOC_prod_TM5'

    ! --- local --------------
    character(len=512)      :: fvert_inputdir, fvert_file
    real, allocatable       :: co_prod(:,:,:,:), co_ch4(:,:,:,:), co_prod_model(:,:,:,:)
    integer                 :: nc_id, region, im_ip, jm_ip, ntime, lev1, lev2
    real, allocatable       :: ip_lats(:), ip_lons(:), profile_total(:,:,:), time_total(:,:)
    real                    :: dx_ip, dy_ip, co_threshold
    integer                 :: local_echlevs(0:lm(1)), i, j

    ! --- begin --------------

    ! Have we already read this month's profiles?
    if (cur_month == month) return
    cur_month = month

    ! First, make the file name
    call ReadRc(rcF, 'NMVOC.TM5.profile.inputdir', fvert_inputdir, status)
    IF_NOTOK_RETURN(status=1)

    ! Now read the CO production field at its native resolution
    write(fvert_file, '(a, "/co_production_2006", i2.2, ".nc")') trim(fvert_inputdir), month
    nc_id = nc_open(fvert_file, 'r')
    co_prod = nc_read_var(nc_id, 'co_prod') ! 120x90x60x8
    co_ch4  = nc_read_var(nc_id, 'co_ch4')  ! 120x90x60x8
    call nc_close(nc_id)

    ! Get the CO production from pure NMVOC (mole CO/gridbox/month)
    if (.not. nmhc_contains_ch4) then
        ! clip out values where CO production is less than k * [CH4] * [OH]
        co_prod = merge(co_prod - co_ch4, 0.0, co_prod - co_ch4 > 0.0)
    end if

    ! Define the input grid
    im_ip = size(co_prod, 1)
    jm_ip = size(co_prod, 2)
    dx_ip = 360.0/im_ip
    dy_ip = 180.0/jm_ip
    allocate(ip_lats(jm_ip+1))
    allocate(ip_lons(im_ip+1))

    do i = 0, im_ip
        ip_lons(i+1) = -180.0 + i*dx_ip
    end do
    do i = 0, jm_ip
        ip_lats(i+1) = -90.0 + i*dy_ip
    end do

    ! Raise an error if the original field is not on 60 layers
    if (size(co_prod,3) /= lme) then
        write(0,'(a, " :: Input CO production field for month ", i2, " has ", i3, " vertical layers, unlike the native meteo resolution of ", i3)') &
            rname, month, size(co_prod, 3), lme
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    ! Aggregate the original 60-layer CO production field into one with lm layers
    ntime = size(co_prod, 4)
    allocate(co_prod_model(im_ip, jm_ip, lm(1), ntime))
    co_prod_model = 0.0

    local_echlevs = lme - echlevs ! (0, 2, 4, ... 56, 60)
    do i = 1, lm(1)
        lev1 = local_echlevs(i-1) + 1
        lev2 = local_echlevs(i)
        co_prod_model(:,:,i,:) = sum(co_prod(:,:,lev1:lev2,:), dim=3)
    end do
    deallocate(co_prod, co_ch4)
    ! co_prod_model now contains the CO production field, in moles CO/gridcell/month, where the lateral resolution is
    ! the original source resolution, while the vertical resolution is of the presently running model. Note that strictly
    ! speaking, the unit is not moles CO/gridcell/month. For each month, Maarten divided the production into three hour
    ! bins, i.e., CO produced between 0-3 UTC went into one bin, that between 3-6 UTC went into the next bin, and so on.
    ! So the actual unit is 'moles CO/gridcell produced this month during this 3-hour UTC bin.'

    ! Now fill in the fvert_nmhc structure
    do region = 1, nregions
        if (allocated(fvert_nmhc(region)%d4)) deallocate(fvert_nmhc(region)%d4)
        if (allocated(fvert_nmhc(region)%filled)) deallocate(fvert_nmhc(region)%filled)

        allocate(fvert_nmhc(region)%d4(ntime, im(region), jm(region), lm(region)))
        allocate(fvert_nmhc(region)%filled(ntime))
        fvert_nmhc(region)%filled = .false.

        do j = 1, ntime

            do i = 1, lm(region)
                ! subroutine regrid_2d(ip_lats, ip_lons, ip_data, ip_per_area, op_lats, op_lons, op_data, op_per_area, status)
                call regrid_2d(ip_lats, ip_lons, co_prod_model(:,:,i,j), .false., &
                    lli(region)%blat_deg(0:jm(region)), lli(region)%blon_deg(0:im(region)), fvert_nmhc(region)%d4(j,:,:,i), &
                    .false., status)
                IF_NOTOK_RETURN(status=1)
            end do ! i

            fvert_nmhc(region)%filled(j) = .true.
        end do ! j

        ! fvert_nmhc(region)%d4 now contains CO production in moles CO/grid cell for this month, divided over eight time steps.
        ! However, I only want the vertical *profile*, not the actual masses. Actually, just the vertical profile won't do. I
        ! will be reading in the NMHC emission in chunks of one day or larger, in Kg CO/gridcell/sec. Then (a) I need to multiply
        ! by a factor to get the emission for the particular three hour window, and (b) I need to multiply that number by a
        ! vertical profile.
        allocate(profile_total(ntime, im(region), jm(region)))
        profile_total = sum(fvert_nmhc(region)%d4, dim=4) ! sum over the layers
        allocate(time_total(im(region), jm(region)))
        time_total = sum(profile_total, dim=1)
        ! Over a single grid cell, profile_total should sum to ntime
        do i = 1, ntime
            profile_total(i,:,:) = ntime * profile_total(i,:,:)/time_total(:,:)
        end do
        ! Now sum(profile_total, dim=1) is ntime over each grid cell
        do i = 1, ntime
            ! sum(fvert_nmhc(region)%d4(i,:,:,:), dim=3) is the total mass of CO produced in time step i across all vertical layers.
            ! Over some pixels, that number will be numerically close to zero, especially if we're subtracting CH4 production.
            ! So during certain times of the day, sum(fvert_nmhc(region)%d4(i,:,:,:), dim=3) will be zero over certain pixels.
            time_total = sum(fvert_nmhc(region)%d4(i,:,:,:), dim=3)
            co_threshold = 1.0D-15 * sum(time_total)/size(time_total)
            time_total = merge(time_total, 1.0, time_total .gt. co_threshold)

            do j = 1, lm(region)
                fvert_nmhc(region)%d4(i,:,:,j) = profile_total(i,:,:) * &
                    fvert_nmhc(region)%d4(i,:,:,j)/time_total
            end do
        end do

        deallocate(profile_total, time_total)
    end do ! region

    deallocate(ip_lats, ip_lons, co_prod_model)

    status = 0

end subroutine read_NMVOC_prod_TM5

end module read_nmvoc

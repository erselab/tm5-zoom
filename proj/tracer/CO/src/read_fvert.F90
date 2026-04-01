!### macro's ###################################################################
!
#define TRACEBACK write (gol,'("in ",a," (",a,", line",i5,")")') rname, __FILE__, __LINE__; call goErr
#define IF_NOTOK_RETURN(action) if (status/=0) then; TRACEBACK; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; TRACEBACK; action; return; end if
#define CHECK_NCSTAT(nc_ret_code) if (nc_ret_code /= NF90_NOERR) then; status=1; IF_NOTOK_RETURN(status=1); end if
!
!###############################################################################
!
#include "tm5.inc"

module read_fvert

! Biomass burning emissions of CO should not be fed in just at the surface, since they can have significant
! plume heights. These plume heights can come from an offline pyroconvection model such as that in IS4FIRES,
! or a stereographic satellite imaging system such as Maarten used for his Russian fires. This module reads
! in those profiles, at most once per day.

use go,                 only : gol, goErr, goPr
use chem_param,         only : d3_data
use dims,               only : nregions

implicit none

private

public  :: read_injection_profile, profile_choice, fvert_from_file, write_injection_profile
public  :: inj_height_day, inj_height_night, inj_height_mean, vert_prof_day, vert_prof_night, vert_prof_mean
public  :: fvert, fvert_store_gph, fvert_store_sza
public  :: profile_IS4FIRES_daynight, profile_IS4FIRES_mean, fvert_data, profile_Hooghiemstra, profile_Surface

! We need a data structure for storing biomass burning CO profiles
type fvert_data
    real, allocatable           :: d4(:,:,:,:)      ! for storing injection profiles (im x jm x lm x ntime)
    logical, allocatable        :: filled(:)        ! flag to denote whether d4 has been filled
    real, allocatable           :: gph(:,:,:,:)     ! boundary geopotential heights, to be stored for debugging
    real, allocatable           :: sza(:,:,:)       ! solar zenith angle, to be stored for debugging (im x jm x ntime)
    integer(1), allocatable     :: is_day(:,:,:)    ! day/night decision, to be stored for debugging (im x jm x ntime)
    integer(2), allocatable     :: itime(:,:)       ! integer date/time (6 x ntime)
end type fvert_data

! Vertical injection profile
type(d3_data), dimension(nregions), target      :: vert_prof_day, vert_prof_night, vert_prof_mean ! contains the fraction of emission to insert per vertical layer
real(4), allocatable, dimension(:), target      :: inj_height_day, inj_height_night, inj_height_mean ! the height coordinate for the vertical profiles
type(fvert_data), dimension(nregions), target   :: fvert ! biomass burning vertical profile

! Choice for vertical injection profile
integer, parameter      :: profile_Surface = 0 ! All biomass burning emission injected into the surface layer
integer, parameter      :: profile_IS4FIRES_daynight = 1
integer, parameter      :: profile_IS4FIRES_mean = 2
integer, parameter      :: profile_Hooghiemstra = 3 ! Pim's old profile, 20% in 0-100 m, 100-500 m and 500-1000 m each; 40% in 1000-2000 m according to Labonne et al (2007)
integer, parameter      :: profile_Freitas = 10

! The default should be a nonsensical value
integer                 :: profile_choice = -99

! Whether to store the geopotential heights as well in the fvert files, useful for debugging
logical                 :: fvert_store_gph
logical                 :: fvert_store_sza

character(len=*), parameter :: mname = 'read_fvert'
logical                 :: fvert_from_file

! Which year/month/day has been read in last? Start with invalid values to trigger an error in case of coding problem
integer                 :: cur_year = -1, cur_month = -1, cur_day = -1

contains

subroutine read_injection_profile(year, month, day, status)

    ! This routine is called once every newday (and at the beginning of a run) to potentially read the injection profiles
    ! for CO fire plumes. However, depending on the choice of profile, it will do nothing unless a new profile is available.

    ! --- modules ---------------------
    use dims,           only : newsrun, newday, newmonth, itau, revert, nregions, region_name
    use dims,           only : im, jm, lm, ndyn_max
    use file_netcdf
    use netcdf,         only : NF90_GLOBAL, NF90_NOERR, nf90_get_att
    use Go,             only : ReadRc
    use global_data,    only : rcF

    ! --- in/out ----------------------
    integer, intent(in)     :: year, month, day
    integer, intent(out)    :: status

    ! --- const -----------------------
    character(len=*), parameter      :: rname = mname//'/read_injection_profile'

    ! --- local -----------------------
    character(len=256)      :: input_dir, fvert_store_file_name
    integer                 :: read_time(6), region, nc_id, grp_id, io_status, profile_choice_file, ndyn_max_file
    real, allocatable       :: dummy_4d(:,:,:,:)

    do region = 1, nregions
        if (allocated(fvert(region)%d4)) deallocate(fvert(region)%d4)
        if (allocated(fvert(region)%filled)) deallocate(fvert(region)%filled)
        if (allocated(fvert(region)%gph)) deallocate(fvert(region)%gph)
        if (allocated(fvert(region)%sza)) deallocate(fvert(region)%sza)
        if (allocated(fvert(region)%is_day)) deallocate(fvert(region)%is_day)
        if (allocated(fvert(region)%itime)) deallocate(fvert(region)%itime)
    end do

    call ReadRc( rcF, 'my.run.dir', input_dir, status)
    IF_NOTOK_RETURN(status=1)

    select case (profile_choice)
        case (profile_IS4FIRES_daynight)
            write(fvert_store_file_name, '(a,"/fvert/IS4FIRES_daynight/",i4.4,"/fvert_",i4.4,2i2.2,".nc4")') trim(input_dir), year, year, month, day
        case (profile_IS4FIRES_mean)
            write(fvert_store_file_name, '(a,"/fvert/IS4FIRES_mean/",i4.4,"/fvert_",i4.4,2i2.2,".nc4")') trim(input_dir), year, year, month, day
        case (profile_Hooghiemstra)
            ! Pim's profiles are climatological, do not depend on year/month/day
            write(fvert_store_file_name, '(a,"/fvert/Hooghiemstra/fvert.nc4")') trim(input_dir)
        case (profile_Surface)
            ! Inject everything at the surface, no need to store in a file, but do it anyway to simplify coding
            write(fvert_store_file_name, '(a,"/fvert/Surface/fvert.nc4")') trim(input_dir)
        case default
            write (*,'("ERROR - Invalid choice for injection profile: ",i3)') profile_choice
            status = 1
            IF_NOTOK_RETURN(status=1)
    end select

    inquire(file=trim(fvert_store_file_name), exist=fvert_from_file)

    if (fvert_from_file) then
        nc_id = nc_open(fvert_store_file_name, 'r', status)
        IF_NOTOK_RETURN(status=1)

        io_status = nf90_get_att(nc_id, NF90_GLOBAL, 'profile_choice', profile_choice_file)
        CHECK_NCSTAT(io_status)

        if (profile_choice_file /= profile_choice) then
            write(0,'(a, " : profile choice in the fvert file does not match current profile choice")') rname
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if

        io_status = nf90_get_att(nc_id, NF90_GLOBAL, 'ndyn_max', ndyn_max_file)
        CHECK_NCSTAT(io_status)

        if (ndyn_max_file /= ndyn_max) then
            write(0,'(a, " : ", a, " was written with ndyn_max = ", i5)') rname, trim(fvert_store_file_name), ndyn_max_file
            write(0,'(a, " : current ndyn_max is ", i5)') rname, ndyn_max
        end if

        do region = 1, nregions
            grp_id = nc_get_group(nc_id, region_name(region))
            dummy_4d = nc_read_var(grp_id, 'fvert')
            allocate(fvert(region)%d4(86400/ndyn_max, im(region), jm(region), lm(region)))
            fvert(region)%d4 = dummy_4d
            deallocate(dummy_4d)
            allocate(fvert(region)%filled(86400/ndyn_max))
            fvert(region)%filled = .true.
        end do
        call nc_close(nc_id)
        write(gol, '(a, " : read in fvert for ", i4.4, "-", i2.2, "-", i2.2)') rname, year, month, day
        call goPr

    else
        ! A coarsened fvert file does not exist
        do region = 1, nregions
            allocate(fvert(region)%d4(im(region), jm(region), lm(region), 86400/ndyn_max))
            fvert(region)%d4 = 0.0
            allocate(fvert(region)%filled(86400/ndyn_max))
            fvert(region)%filled = .false.
            ! allocate gph for debugging
            if (fvert_store_gph) then
                allocate(fvert(region)%gph(im(region), jm(region), lm(region)+1, 86400/ndyn_max))
                fvert(region)%gph = 0.0
            end if
            if (fvert_store_sza) then
                allocate(fvert(region)%sza(im(region), jm(region), 86400/ndyn_max))
                fvert(region)%sza = -999.0
                allocate(fvert(region)%is_day(im(region), jm(region), 86400/ndyn_max))
                fvert(region)%is_day = 99
                allocate(fvert(region)%itime(6, 86400/ndyn_max))
                fvert(region)%itime = -999
            end if
        end do
        write(gol, '(a, " : fvert to be calculated online for ", i4.4, "-", i2.2, "-", i2.2)') rname, year, month, day
        call goPr

        ! Read the IS4FIRES or other profile. We do not need to check the necessity of reading a profile (newday, newmonth ...)
        ! here, since the individual read_ routines (e.g., read_IS4FIRES) know about the time resolution at which they should
        ! read. So for example you could call read_IS4FIRES every hour, but it would only read every month.

        select case (profile_choice)

            case (profile_IS4FIRES_daynight)
                call read_IS4FIRES_daynight(month, status)
                IF_NOTOK_RETURN(status=1)

            case (profile_IS4FIRES_mean)
                call read_IS4FIRES_mean(month, status)
                IF_NOTOK_RETURN(status=1)

            case (profile_Hooghiemstra)
                call read_Hooghiemstra(status)
                IF_NOTOK_RETURN(status=1)

            case (profile_Surface)
                call create_Surface_profile(status)
                IF_NOTOK_RETURN(status=1)

            case default
                write (*,'("ERROR - Invalid choice for injection profile: ",i3)') profile_choice
                status = 1
                IF_NOTOK_RETURN(status=1)

        end select

    end if

    status = 0

end subroutine read_injection_profile

subroutine write_injection_profile(year, month, day, status)

    ! Write out the fvert profiles as calculated online

    ! --- modules ---------------------
    use dims,           only : region_name, nregions, ndyn_max, im, jm, lm
    use Go,             only : ReadRc
    use global_data,    only : rcF
    use misctools,      only : check_dir
    use file_netcdf
    use netcdf,         only : NF90_GLOBAL, nf90_put_att, NF90_NOERR
    use tm5_geometry,   only : lli

    ! --- in/out ----------------------
    integer, intent(in)     :: year, month, day
    integer, intent(out)    :: status

    ! --- const -----------------------
    character(len=*), parameter      :: rname = mname//'/write_injection_profile'

    ! --- local -----------------------
    character(len=256)      :: input_dir, fvert_store_file_name
    integer                 :: n_time, io_status, region, nc_id, grp_id

    call ReadRc( rcF, 'my.run.dir', input_dir, status)
    IF_NOTOK_RETURN(status=1)

    select case (profile_choice)
        case (profile_IS4FIRES_daynight)
            write(fvert_store_file_name, '(a,"/fvert/IS4FIRES_daynight/",i4.4,"/fvert_",i4.4,2i2.2,".nc4")') trim(input_dir), year, year, month, day
        case (profile_IS4FIRES_mean)
            write(fvert_store_file_name, '(a,"/fvert/IS4FIRES_mean/",i4.4,"/fvert_",i4.4,2i2.2,".nc4")') trim(input_dir), year, year, month, day
        case (profile_Hooghiemstra)
            ! Pim's profiles are climatological, do not depend on year/month/day
            write(fvert_store_file_name, '(a,"/fvert/Hooghiemstra/fvert.nc4")') trim(input_dir)
        case (profile_Surface)
            ! Inject everything at the surface, no need to store in a file, but do it anyway to simplify coding
            write(fvert_store_file_name, '(a,"/fvert/Surface/fvert.nc4")') trim(input_dir)
        case default
            write (*,'("ERROR - Invalid choice for injection profile: ",i3)') profile_choice
            status = 1
            IF_NOTOK_RETURN(status=1)
    end select

    ! How many fields per day?
    n_time = 86400/ndyn_max

    call check_dir(fvert_store_file_name)

    nc_variables_deflate = .true.
    nc_deflate_level = 6

    nc_id = nc_open(fvert_store_file_name, 'c', status)
    IF_NOTOK_RETURN(status=1)

    io_status = nf90_put_att(nc_id, NF90_GLOBAL, 'profile_choice', profile_choice)
    CHECK_NCSTAT(io_status)

    io_status = nf90_put_att(nc_id, NF90_GLOBAL, 'ndyn_max', ndyn_max)
    CHECK_NCSTAT(io_status)

    call nc_create_dim(nc_id, 'ntim', n_time)
    call nc_create_dim(nc_id, 'ncmp', 6)

    do region = 1, nregions
        grp_id = nc_create_group(nc_id, region_name(region))
        call nc_create_dim(grp_id, 'nlon', im(region))
        call nc_create_dim(grp_id, 'nlat', jm(region))
        call nc_create_dim(grp_id, 'nlay', lm(region))
        if (fvert_store_gph) call nc_create_dim(grp_id, 'nlev', lm(region)+1)

        call nc_dump_var(grp_id, 'latitude', (/'nlat'/), lli(region)%lat_deg, (/'unit'/), (/'degrees north'/))
        call nc_dump_var(grp_id, 'longitude', (/'nlon'/), lli(region)%lon_deg, (/'unit'/), (/'degrees east'/))

        call nc_dump_var(grp_id, 'fvert', (/'nlon','nlat','nlay','ntim'/), fvert(region)%d4, (/'unit'/), (/'fraction of surface emission'/))
        deallocate(fvert(region)%d4)
        deallocate(fvert(region)%filled)
        if (fvert_store_gph) then
            call nc_dump_var(grp_id, 'gph', (/'nlon','nlat','nlev','ntim'/), fvert(region)%gph, (/'unit'/), (/'meters above ground level'/))
            deallocate(fvert(region)%gph)
        end if
        if (fvert_store_sza) then
            call nc_dump_var(grp_id, 'sza', (/'nlon','nlat','ntim'/), fvert(region)%sza, (/'unit'/), (/'degrees'/))
            deallocate(fvert(region)%sza)
            call nc_dump_var(grp_id, 'is_day', (/'nlon','nlat','ntim'/), fvert(region)%is_day, (/'comment'/), (/'1 => day, 0 => night, anything else => undefined or error'/))
            deallocate(fvert(region)%is_day)
            call nc_dump_var(grp_id, 'UTC', (/'ncmp','ntim'/), fvert(region)%itime, (/'comment'/), (/'Six components of UTC time'/))
            deallocate(fvert(region)%itime)
        end if
    end do
    call nc_close(nc_id)

    nc_variables_deflate = .false.

    write(gol, '(a, " : wrote out fvert for ", i4.4, "-", i2.2, "-", i2.2)') rname, year, month, day
    call goPr

    status = 0

end subroutine write_injection_profile

subroutine read_IS4FIRES_daynight(month, status)

    ! --- modules ---------------------
    use file_netcdf
    use global_data,    only : rcF
    use Go,             only : ReadRc
    use dims,           only : im, jm, lm, xbeg, xend, ybeg, yend

    ! --- in/out ----------------------
    integer, intent(in)     :: month
    integer, intent(out)    :: status

    ! --- const -----------------------
    character(len=*), parameter :: rname = mname//'/read_IS4FIRES_daynight'

    ! --- local -----------------------
    character(len=512)      :: fvert_inputdir, fvert_file
    real(4), allocatable    :: dummy_4d(:,:,:,:)
    integer                 :: nc_id, region, nvert, nlon, nlat, ivert, i, j, npixel
    real                    :: dxr, dyr, x1, x2, y1, y2, fvert_sum
    integer                 :: i1, i2, j1, j2

    ! --- begin -----------------------

    ! Have we already read this month's profiles?
    if (cur_month == month) return
    cur_month = month

    call ReadRc(rcF, 'IS4FIRES.profile.inputdir', fvert_inputdir, status)
    IF_NOTOK_RETURN(status=1)

    if (allocated(inj_height_day)) deallocate(inj_height_day)
    if (allocated(inj_height_night)) deallocate(inj_height_night)

    write(fvert_file, '(a,"/emis_mean_normalised_day_gapfilled.nc")') trim(fvert_inputdir)
    nc_id = nc_open(fvert_file, 'r', status)
    IF_NOTOK_RETURN(status=1)

    dummy_4d = nc_read_var(nc_id, 'ems_norm_day_gapfill')
    inj_height_day = nc_read_var(nc_id, 'z')
    call nc_close(nc_id)

    ! The IS4FIRES longitudes start from the Greenwich meridian, so we need to roll/shift zonally
    dummy_4d = cshift(dummy_4d, -180, dim=1)

    ! In Feb there is a hotspot over Australia at 126.56 E, 26.54 S, which corresponds to i = 307, j = 64, useful for debugging
    nvert = size(inj_height_day)
    nlon = size(dummy_4d, 1)
    nlat = size(dummy_4d, 2)
    ! dummy_4d is 360 x 180 x nvert x 12 (months)
    ! need to regrid to im(region) x jm(region) x 20 for the correct month
    do region = 1, nregions
        dxr = float(xend(region)-xbeg(region))/im(region)
        dyr = float(yend(region)-ybeg(region))/jm(region)
        if (.not. allocated(vert_prof_day(region)%d3)) allocate(vert_prof_day(region)%d3(im(region), jm(region), nvert))
        vert_prof_day(region)%d3 = 0.0
        do ivert = 1, nvert
            do i = 1, im(region)
                x1 = xbeg(region) + (i-1)*dxr
                x2 = xbeg(region) + i*dxr
                ! Which pixels from the 1x1 profile distribution go into box (i,j)?
                i1 = floor(x1+0.5+180.0) + 1
                i2 = floor(x2+0.5+180.0)
                do j = 1, jm(region)
                    y1 = ybeg(region) + (j-1)*dyr
                    y2 = ybeg(region) + j*dyr
                    ! Which pixels from the 1x1 profile distribution go into box (i,j)?
                    j1 = floor(y1+0.5+90.0) + 1
                    j2 = floor(y2+0.5+90.0)
                    npixel = (i2-i1+1) * (j2-j1+1)
                    vert_prof_day(region)%d3(i,j,ivert) = sum(dummy_4d(i1:i2, j1:j2, ivert, month))/npixel
                end do ! j
            end do ! i
        end do ! ivert
        ! make sure that the sum of fvert is either 1 or 0 at all pixels
        ! if it is 0, then put a 1 in the surface layer, since you don't want to suppress emissions
        ! over a pixel because IS4FIRES does not have emissions there
        do i = 1, im(region)
            do j = 1, jm(region)
                fvert_sum = sum(vert_prof_day(region)%d3(i,j,:))
                if (fvert_sum > 0.1) then
                    vert_prof_day(region)%d3(i,j,:) = vert_prof_day(region)%d3(i,j,:)/fvert_sum
                else
                    vert_prof_day(region)%d3(i,j,:) = 0.0
                    vert_prof_day(region)%d3(i,j,1) = 1.0
                end if
            end do ! j
        end do ! i
    end do ! region

    deallocate(dummy_4d)
    write(fvert_file, '(a,"/emis_mean_normalised_night_gapfilled.nc")') trim(fvert_inputdir)
    nc_id = nc_open(fvert_file, 'r', status)
    IF_NOTOK_RETURN(status=1)

    dummy_4d = nc_read_var(nc_id, 'ems_norm_night_gapfill')
    inj_height_night = nc_read_var(nc_id, 'z')
    call nc_close(nc_id)

    ! THe IS4FIRES longitudes start from the Greenwich meridian, so we need to roll/shift zonally
    dummy_4d = cshift(dummy_4d, -180, dim=1)

    ! Distribute/coarsen the profile into vert_prof_night
    nvert = size(inj_height_night)
    nlon = size(dummy_4d, 1)
    nlat = size(dummy_4d, 2)
    do region = 1, nregions
        dxr = float(xend(region)-xbeg(region))/im(region)
        dyr = float(ybeg(region)-yend(region))/jm(region)
        if (.not. allocated(vert_prof_night(region)%d3)) allocate(vert_prof_night(region)%d3(im(region), jm(region), nvert))
        vert_prof_night(region)%d3 = 0.0
        do ivert = 1, nvert
            do i = 1, im(region)
                x1 = xbeg(region) + (i-1)*dxr
                x2 = xbeg(region) + i*dxr
                ! Which pixels from the 1x1 profile distribution go into box (i,j)?
                i1 = floor(x1+0.5+180.0) + 1
                i2 = floor(x2+0.5+180.0)
                do j = 1, jm(region)
                    y1 = ybeg(region) + (j-1)*dyr
                    y2 = ybeg(region) + j*dyr
                    ! Which pixels from the 1x1 profile distribution go into box (i,j)?
                    j1 = floor(y1+0.5+90.0) + 1
                    j2 = floor(y2+0.5+90.0)
                    npixel = (i2-i1+1) * (j2-j1+1)
                    vert_prof_night(region)%d3(i,j,ivert) = sum(dummy_4d(i1:i2, j1:j2, ivert, month))/npixel
                end do ! j
            end do ! i
        end do ! ivert
        ! make sure that the sum of fvert is either 1 or 0 at all pixels
        ! if it is 0, then put a 1 in the surface layer, since you don't want to suppress emissions
        ! over a pixel because IS4FIRES does not have emissions there
        do i = 1, im(region)
            do j = 1, jm(region)
                fvert_sum = sum(vert_prof_night(region)%d3(i,j,:))
                if (fvert_sum > 0.1) then
                    vert_prof_night(region)%d3(i,j,:) = vert_prof_night(region)%d3(i,j,:)/fvert_sum
                else
                    vert_prof_night(region)%d3(i,j,:) = 0.0
                    vert_prof_night(region)%d3(i,j,1) = 1.0
                end if
            end do ! j
        end do ! i
    end do ! region

    deallocate(dummy_4d)

    status = 0

end subroutine read_IS4FIRES_daynight

subroutine read_IS4FIRES_mean(month, status)

    ! --- modules ---------------------
    use file_netcdf
    use global_data,    only : rcF
    use Go,             only : ReadRc
    use dims,           only : im, jm, lm, xbeg, xend, ybeg, yend

    ! --- in/out ----------------------
    integer, intent(in)     :: month
    integer, intent(out)    :: status

    ! --- const -----------------------
    character(len=*), parameter :: rname = mname//'/read_IS4FIRES_mean'

    ! --- local -----------------------
    character(len=512)      :: fvert_inputdir, fvert_file
    real(4), allocatable    :: dummy_4d(:,:,:,:)
    integer                 :: nc_id, region, nvert, nlon, nlat, ivert, i, j, npixel
    real                    :: dxr, dyr, x1, x2, y1, y2, fvert_sum
    integer                 :: i1, i2, j1, j2

    ! --- begin -----------------------

    ! Have we already read this month's profiles?
    if (cur_month == month) return
    cur_month = month

    call ReadRc(rcF, 'IS4FIRES.profile.inputdir', fvert_inputdir, status)
    IF_NOTOK_RETURN(status=1)

    if (allocated(inj_height_day)) deallocate(inj_height_day)
    if (allocated(inj_height_night)) deallocate(inj_height_night)

    write(fvert_file, '(a,"/emis_mean_normalised_wholeday_gapfilled.nc")') trim(fvert_inputdir)
    nc_id = nc_open(fvert_file, 'r', status)
    IF_NOTOK_RETURN(status=1)

    dummy_4d = nc_read_var(nc_id, 'ems_norm_wholeday_gapfill')
    inj_height_mean = nc_read_var(nc_id, 'z')
    call nc_close(nc_id)

    ! The IS4FIRES longitudes start from the Greenwich meridian, so we need to roll/shift zonally
    dummy_4d = cshift(dummy_4d, -180, dim=1)

    ! In Feb there is a hotspot over Australia at 126.56 E, 26.54 S, which corresponds to i = 307, j = 64, useful for debugging
    nvert = size(inj_height_mean)
    nlon = size(dummy_4d, 1)
    nlat = size(dummy_4d, 2)
    ! dummy_4d is 360 x 180 x nvert x 12 (months)
    ! need to regrid to im(region) x jm(region) x 20 for the correct month
    do region = 1, nregions
        dxr = float(xend(region)-xbeg(region))/im(region)
        dyr = float(yend(region)-ybeg(region))/jm(region)
        if (.not. allocated(vert_prof_mean(region)%d3)) allocate(vert_prof_mean(region)%d3(im(region), jm(region), nvert))
        vert_prof_mean(region)%d3 = 0.0
        do ivert = 1, nvert
            do i = 1, im(region)
                x1 = xbeg(region) + (i-1)*dxr
                x2 = xbeg(region) + i*dxr
                ! Which pixels from the 1x1 profile distribution go into box (i,j)?
                i1 = floor(x1+0.5+180.0) + 1
                i2 = floor(x2+0.5+180.0)
                do j = 1, jm(region)
                    y1 = ybeg(region) + (j-1)*dyr
                    y2 = ybeg(region) + j*dyr
                    ! Which pixels from the 1x1 profile distribution go into box (i,j)?
                    j1 = floor(y1+0.5+90.0) + 1
                    j2 = floor(y2+0.5+90.0)
                    npixel = (i2-i1+1) * (j2-j1+1)
                    vert_prof_mean(region)%d3(i,j,ivert) = sum(dummy_4d(i1:i2, j1:j2, ivert, month))/npixel
                end do ! j
            end do ! i
        end do ! ivert
        ! make sure that the sum of fvert is either 1 or 0 at all pixels
        ! if it is 0, then put a 1 in the surface layer, since you don't want to suppress emissions
        ! over a pixel because IS4FIRES does not have emissions there
        do i = 1, im(region)
            do j = 1, jm(region)
                fvert_sum = sum(vert_prof_mean(region)%d3(i,j,:))
                if (fvert_sum > 0.1) then
                    vert_prof_mean(region)%d3(i,j,:) = vert_prof_mean(region)%d3(i,j,:)/fvert_sum
                else
                    vert_prof_mean(region)%d3(i,j,:) = 0.0
                    vert_prof_mean(region)%d3(i,j,1) = 1.0
                end if
            end do ! j
        end do ! i
    end do ! region

    deallocate(dummy_4d)

    status = 0

end subroutine read_IS4FIRES_mean

subroutine read_Hooghiemstra(status)

    ! --- modules ---------------------
    use file_netcdf
    use meteodata,      only : pclim_dat
    use global_data,    only : rcF
    use grid_type_ll,   only : TllGridInfo, Init
    use grid,           only : fill3D
    use tm5_geometry,   only : lli, levi, lli_1x1
    use Go,             only : ReadRc
    use dims,           only : im, jm, lm, xbeg, xend, ybeg, yend, newsrun, iglbsfc

    ! --- in/out ----------------------
    integer, intent(out)    :: status

    ! --- const -----------------------
    character(len=*), parameter :: rname = mname//'/read_Hooghiemstra'

    ! --- local -----------------------
    character(len=512)      :: fvert_file
    integer                 :: nc_id, nlat, nlon, nlay, region, ntime, itime, ilay, i, j
    real, allocatable       :: dummy_3d(:,:,:), dummy_fvert(:,:,:)
    real                    :: fvert_dlon, fvert_dlat, fvert_sum
    type(TllGridInfo)       :: fvert_lli

    ! --- begin -----------------------

    status = 0
    ! Pim's profile is read in once per run
    if (.not. newsrun) return

    call ReadRc(rcF, 'Hooghiemstra.profile.inputfile', fvert_file, status) ! should be emission_info_glb6x4.nc4
    IF_NOTOK_RETURN(status=1)

    nc_id = nc_open(fvert_file, 'r', status)
    IF_NOTOK_RETURN(status=1)

    dummy_3d = nc_read_var(nc_id, 'fvert') ! Is now 60x45x25
    call nc_close(nc_id)

    nlon = size(dummy_3d, 1)
    nlat = size(dummy_3d, 2)
    nlay = size(dummy_3d, 3)

    fvert_dlon = 360.0/nlon
    fvert_dlat = 180.0/nlat
    call Init(fvert_lli, -180.0+0.5*fvert_dlon, fvert_dlon, nlon, -90.0+0.5*fvert_dlat, fvert_dlat, nlat, status)
    IF_NOTOK_RETURN(status=1)

    do region = 1, nregions
        if (nlay /= lm(region)) then
            write(0,'("File ", a, " has ", i3, " vertical layers, but model has ", i3)') trim(fvert_file), nlay, lm(region)
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if
        ! Now dummy_3d has the same vertical resolution as the model, but perhaps not the same lateral resolution

        ! fvert(region)%d4 and fvert(region)%filled are already allocated
        ntime = size(fvert(region)%d4, 1)
        call Fill3D( lli(region), levi, 'n', pclim_dat(region)%data(:,:,1), &
            fvert(region)%d4(1,:,:,:), fvert_lli, levi, dummy_3d, 'mass-aver', status )

        if (status > 0) then
            ! Regridding fvert failed, possibly because the region boundaries do not fall on 6x4 edges
            ! First, re-grid to 1x1
            write(*,'("Direct regridding of fvert to region ", i1, " did not work, going via global 1x1")') region
            allocate(dummy_fvert(360,180,lm(region)))
            call Fill3D(lli_1x1, levi, 'n', pclim_dat(iglbsfc)%data(:,:,1), dummy_fvert, fvert_lli, levi, dummy_3d, 'mass-aver', status)
            IF_NOTOK_RETURN(status=1)
            ! Now, re-grid to the region
            call Fill3D(lli(region), levi, 'n', pclim_dat(region)%data(:,:,1), fvert(region)%d4(1,:,:,:), lli_1x1, &
                levi, dummy_fvert, 'mass-aver', status)
            IF_NOTOK_RETURN(status=1)
            deallocate(dummy_fvert)
        end if

        ! Make sure vertical sum is 1
        do i = 1, im(region)
            do j = 1, jm(region)
                fvert_sum = sum(fvert(region)%d4(1,i,j,:))
                if (fvert_sum < 0.1) then
                    fvert(region)%d4(1,i,j,:) = 0.0
                    fvert(region)%d4(1,i,j,1) = 1.0
                else
                    fvert(region)%d4(1,i,j,:) = fvert(region)%d4(1,i,j,:)/fvert_sum
                end if
            end do
        end do

        do itime = 2, ntime
            fvert(region)%d4(itime,:,:,:) = fvert(region)%d4(1,:,:,:)
        end do

        fvert(region)%filled = .true.

    end do ! region

    deallocate(dummy_3d)

    status = 0

end subroutine read_Hooghiemstra

subroutine create_Surface_profile(status)

    ! --- modules ---------------------
    use dims,           only : newsrun, nregions

    ! --- in/out ----------------------
    integer, intent(out)    :: status

    ! --- const -----------------------
    character(len=*), parameter :: rname = mname//'/create_Surface_profile'

    ! --- local -----------------------
    integer         :: region

    ! --- begin -----------------------

    status = 0
    ! Surface injection profile is created once per run
    if (.not. newsrun) return

    do region = 1, nregions
        ! fvert(region)%d4 and fvert(region)%filled are already allocated
        fvert(region)%d4 = 0.0
        fvert(region)%d4(:,:,:,1) = 1.0
        fvert(region)%filled = .true.
    end do

    status = 0

end subroutine create_Surface_profile

end module read_fvert

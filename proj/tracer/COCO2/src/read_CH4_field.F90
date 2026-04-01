!### macro's ###################################################################
!
#define TRACEBACK write (gol,'("in ",a," (",a,", line",i5,")")') rname, __FILE__, __LINE__; call goErr
#define IF_NOTOK_RETURN(action) if (status/=0) then; TRACEBACK; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; TRACEBACK; action; return; end if
!
!###############################################################################
!
#include "tm5.inc"

module read_CH4_field

use go,                 only : gol, goErr, TDate
use chem_param,         only : d3_data, d4_data
use dims,               only : nregions

implicit none

private

public :: read_CH4, ch4_inputdir, CH4_choice, CH4_3d

! CH4 field
type(d3_data), dimension(nregions), target  :: CH4_3d ! contains actual CH4 field, in molecules/cm^3

character(len=512)  :: ch4_inputdir

! Choice for CH4 data
integer     :: CH4_choice = -99 ! nonsense by default, so it will trigger an error if not read in

! Choices for CH4 data
integer, parameter                 :: CH4_Houweling     = 1
integer, parameter                 :: CH4_Bruhwiler     = 2
integer, parameter                 :: CH4_Bergamaschi   = 3

! We need to keep track of which dates we have read so far, so that repeated
! calls to read_CH4 can be ignored
integer                            :: cur_year = -1, cur_month = -1, cur_day = -1
type(TDate)                        :: current_CH4_date

character(len=*), parameter :: mname = 'read_CH4_field'

character(len=9), dimension(12), parameter :: month_names = (/ 'January', 'February', 'March', 'April', 'May', 'June', 'July', &
                                                'August', 'September', 'October', 'November', 'December'/)

contains

subroutine read_CH4(year, month, day, status)

    ! --- modules ------------------------------

    use dims,           only : newsrun, newday, newmonth
    use GO,             only : NewDate
    ! The following two only needed for producing nicely formatted output
    use datetime,       only : tstamp
    use dims,           only : itau, kmain

    ! --- in/out ----------------------------------------------

    integer, intent(in)     :: year, month, day
    integer, intent(out)    :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'/read_CH4'

    !--- local ------------------------------------------------

    logical     :: read_new ! True if a new CH4 field needs to be read
    integer     :: region
    character(len=256)  :: write_string

    !--- begin ------------------------------------------------

    ! Have we already read the OH field for this day?
    if ((cur_year == year) .and. (cur_month == month) .and. (cur_day == day)) return

    cur_year = year
    cur_month = month
    cur_day = day

    select case (CH4_choice)

        case (CH4_Houweling)

            ! For Sander's OH, which is read every day, read_new is always true once we've reached this point
            read_new = .true.

        case default

            write (*,'("ERROR - Invalid choice for CH4: ",i3)') CH4_choice
            status = 1
            IF_NOTOK_RETURN(status=1)

    end select

    if (.not. read_new) return

    ! Read the appropriate OH field

    do region = 1, nregions
        if (allocated(CH4_3d(region)%d3)) deallocate(CH4_3d(region)%d3)
    end do

    select case (CH4_choice)

        case (CH4_Houweling)

            call read_Houweling_CH4(year, month, day, status)
            IF_NOTOK_RETURN(status=1)

        case default

            write (*,'("ERROR - Invalid choice for CH4: ",i3)') CH4_choice
            status = 1
            IF_NOTOK_RETURN(status=1)

    end select

    write(write_string, '(a, " : read in new CH4 field corresponding to ", i4.4, "-", i2.2, "-", i2.2)') rname, year, month, day
    call tstamp(kmain, itau, trim(write_string))

    current_CH4_date = NewDate(time6 = (/year, month, day, 0, 0, 0/))

    status = 0

end subroutine read_CH4

subroutine read_Houweling_CH4(year, month, day, status)

    ! --- modules ------------------------------

    use file_netcdf
    use netcdf,         only : nf90_inq_varid, nf90_get_var, NF90_NOERR
    use grid,           only : TllGridInfo, TLevelInfo, Init, regrid_3d_mix
    use tm5_geometry,   only : lli, levi
    use dims,           only : im, jm, lm, region_name
    use Go,             only : ReadRc
    use global_data,    only : rcf
    use misctools,      only : check_dir

    ! --- in/out ----------------------------------------------

    integer, intent(in)     :: year, month, day
    integer, intent(out)    :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'/read_CH4_Houweling'
    integer, parameter                :: ich4 = 1
    ! Sander's fields are defined on EI 25 levels
    real, parameter :: bti(26) = (/ 1., 0.99401945, 0.97966272, 0.95182151, 0.90788388, 0.84737492, 0.77159661, &
                                    0.68326861, 0.58616841, 0.48477158, 0.38389215, 0.28832296, 0.2024759, 0.13002251, &
                                    0.07353383, 0.03412116, 0.01114291, 0.00181516, 7.582e-05, 0., 0., 0., 0., 0., 0., 0. /)
    real, parameter :: ati(26) = (/ 0., 7.367743, 210.39389, 855.361755, 2063.779785, 3850.91333, 6144.314941, 8802.356445, &
                                    11632.758789, 14411.124023, 16899.46875, 18864.75, 20097.402344, 20429.863281, 19755.109375, &
                                    18045.183594, 15379.805664, 12077.446289, 8765.053711, 6018.019531, 3960.291504, 1680.640259, &
                                    713.218079, 298.495789, 95.636963, 0. /)

    !--- local ------------------------------------------------

    character(len=512)      :: ch4_filename, store_filename, ch4_store_dir
    integer                  :: io_status, nc_id, grp_id
    real, allocatable       :: mix_ratio(:,:,:), p_surf(:,:)
    integer                 :: nlat, nlon, nlay, var_id, region
    type(TllGridInfo)       :: ch4_llgrid
    type(TLevelInfo)        :: ch4_hyb_grid
    logical                 :: read_regrid

    call ReadRc(rcf, 'CH4.Houweling.storedir', ch4_store_dir, status)
    IF_NOTOK_RETURN(status=1)

    write(store_filename, '(a,"/",i4.4,"/ch4_houweling_",i4.4,2i2.2,".nc4")') trim(ch4_store_dir), year, year, month, day
    inquire(file=trim(store_filename), exist=read_regrid)

    if (.not. read_regrid) then

        write(ch4_filename, '(a, "/mix_", i4.4, 2i2.2, ".nc4")') trim(ch4_inputdir), year, month, day

        nc_id = nc_open(ch4_filename, 'r')

        grp_id = nc_get_group(nc_id, 'glb600x400')

        nlat = nc_get_dim(grp_id, 'latitude')
        nlon = nc_get_dim(grp_id, 'longitude')
        nlay = nc_get_dim(nc_id, 'levels')

        allocate(mix_ratio(nlon, nlat, nlay))
        allocate(p_surf(nlon, nlat))

        io_status = nf90_inq_varid(grp_id, 'mix', var_id)
        if (io_status /= NF90_NOERR) then
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if

        io_status = nf90_get_var(grp_id, var_id, mix_ratio, start=(/ 1, 1, 1, 1, ich4 /), count=(/ nlon, nlat, nlay, 1, 1 /))
        if (io_status /= NF90_NOERR) then
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if

        io_status = nf90_inq_varid(grp_id, 'pressure', var_id)
        if (io_status /= NF90_NOERR) then
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if

        io_status = nf90_get_var(grp_id, var_id, p_surf, count=(/ nlon, nlat, 1, 1 /))
        if (io_status /= NF90_NOERR) then
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if

        call nc_close(nc_id)

        ! Now that the mixing ratios are in mix_ratio, create the input lateral and vertical grids

        call Init(ch4_llgrid, -177.0, 6.0, nlon, -88.0, 4.0, nlat, status)
        IF_NOTOK_RETURN(status=1)

        call Init(ch4_hyb_grid, nlay, ati, bti, status)
        IF_NOTOK_RETURN(status=1)

        do region = 1, nregions
            allocate(CH4_3d(region)%d3(im(region), jm(region), lm(region)))
            call regrid_3d_mix(ch4_llgrid, lli(region), ch4_hyb_grid, levi, p_surf, mix_ratio, CH4_3d(region)%d3, status, region == 1)
        end do

        deallocate(mix_ratio, p_surf)

        ! Now write out the regridded file
        call check_dir(store_filename)
        nc_id = nc_open(store_filename, 'c')
        do region = 1, nregions
            grp_id = nc_create_group(nc_id, region_name(region))
            call nc_create_dim(grp_id, 'nlon', im(region))
            call nc_create_dim(grp_id, 'nlat', jm(region))
            call nc_create_dim(grp_id, 'nlay', lm(region))
            call nc_dump_var(grp_id, 'CH4', (/'nlon','nlat','nlay'/), CH4_3d(region)%d3, (/'unit'/), (/'Mole fraction (ppb)'/))
        end do
        call nc_close(nc_id)

    else

        ! Read the gridded CH4 file
        nc_id = nc_open(store_filename, 'r')
        do region = 1, nregions
            grp_id = nc_get_group(nc_id, region_name(region))
            CH4_3d(region)%d3 = nc_read_var(grp_id, 'CH4')
        end do
        call nc_close(nc_id)

    end if

end subroutine read_Houweling_CH4

end module read_CH4_field

!### macro's ###################################################################
!
#define TRACEBACK write (gol,'("in ",a," (",a,", line",i5,")")') rname, __FILE__, __LINE__; call goErr
#define IF_NOTOK_RETURN(action) if (status/=0) then; TRACEBACK; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; TRACEBACK; action; return; end if
!
!###############################################################################
!
#include "tm5.inc"

module read_OH_field

use go,                 only : gol, goErr, TDate
use chem_param,         only : d3_data, d4_data
use dims,               only : nregions

implicit none

private

public :: read_OH, OH_3d, OH_choice, OH_scale, current_OH_date
public :: OH_TM5, OH_Spivakovsky_Bruehl, OH_Bergamaschi, OH_MESSY
public :: read_CO_loss_rate, write_CO_loss_rate, CO_OH_loss_rate, co_loss_from_file

! CO loss
type(d3_data), dimension(nregions), target  :: OH_3d       ! contains actual OH field, in molecules/cm^3
type(d3_data), dimension(nregions)          :: OH_3d_strat ! stratospheric OH
type(d4_data), dimension(nregions)          :: MESSY_4d_OH ! MESSY OH is daily, read in one month at a time
type(d4_data), dimension(nregions), target  :: CO_OH_loss_rate ! multiplied by CO mass, this gives the loss of CO due to OH oxidation

! Choice for OH data
integer                            :: OH_choice = -99 ! nonsense by default, so it will trigger an error if not read in
! OH scaling factor
real                               :: OH_scale = -1.0 ! negative value by default, so it will trigger an error if it's not read in

! Choices for OH data
integer, parameter                 :: OH_TM5 = 1                ! From full-chem TM5 run
integer, parameter                 :: OH_Bergamaschi = 2        ! Peter k_ch4, not used any more
integer, parameter                 :: OH_Spivakovsky_Bruehl = 3 ! Spivakovsky + Bruehl
integer, parameter                 :: OH_MESSY = 4              ! MESSY OH from Tonatiuh

! We need to keep track of which dates we have read so far, so that repeated
! calls to read_OH can be ignored
type(TDate)                        :: current_OH_date

! Additional variables to keep track of which MESSY month is in memory
integer                            :: MESSY_month = -1, MESSY_year = -1

character(len=*), parameter :: mname = 'read_OH_field'

character(len=9), dimension(12), parameter :: month_names = (/ 'January', 'February', 'March', 'April', 'May', 'June', 'July', &
                                                'August', 'September', 'October', 'November', 'December'/)

! Varible to keep track of whether the CO loss rate has been successfully read from a file
logical                            :: co_loss_from_file = .false.

contains

subroutine read_CO_loss_rate(year, month, day, status)

    !---------------------------------------------------------
    ! Read in precalculated CO loss rate due to oxidation by OH.
    ! Even if the OH field is monthly, the loss rate can change
    ! every six hours or sooner (every nsec_read seconds, actually),
    ! because the temperature, pressure etc. fields change at
    ! those time scales. So no need to check whether a new loss
    ! rate field should be read, it should.
    !---------------------------------------------------------

    ! --- modules ------------------------------

    use dims,           only : newsrun, newday, newmonth
    use global_data,    only : rcF
    use Go,             only : ReadRc
    ! The following two only needed for producing nicely formatted output
    use datetime,       only : tstamp
    use dims,           only : itau, kmain
    ! The following is needed for now to allocate the CO_OH_loss_rate structure
    use dims,           only : nsec_read, isr, ier, jsr, jer, lm, region_name
    use file_netcdf
    use netcdf,         only : nf90_get_att, NF90_NOERR, NF90_GLOBAL

    ! --- in/out ----------------------------------------------

    integer, intent(in)     :: year, month, day
    integer, intent(out)    :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'/read_CO_loss_rate'

    !--- local ------------------------------------------------

    integer     :: region, nc_id, grp_id, oh_choice_file, io_status, nstep
    character(len=256)  :: write_string, input_dir, oh_loss_file_name
    real, allocatable   :: dummy_4d(:,:,:,:)

    !--- begin ------------------------------------------------

    nstep = nsec_read ! How often will the pressure and gph fields vary?

    do region = 1, nregions
        if (allocated(CO_OH_loss_rate(region)%d4)) deallocate(CO_OH_loss_rate(region)%d4)
    end do

    call ReadRc( rcF, 'my.run.dir', input_dir, status)
    IF_NOTOK_RETURN(status=1)

    write(oh_loss_file_name, '(a,"/CO_loss/OH_choice_",i2.2,"/",i4.4,"/CO_loss_rate_",i4.4,2i2.2,".nc4")') &
        trim(input_dir), OH_choice, year, year, month, day
    inquire(file=trim(oh_loss_file_name), exist=co_loss_from_file)

    if (co_loss_from_file) then
        nc_id = nc_open(oh_loss_file_name, 'r')
        io_status = nf90_get_att(nc_id, NF90_GLOBAL, 'OH_choice', oh_choice_file)
        if (io_status /= NF90_NOERR) then
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if
        if (oh_choice_file /= OH_choice) then
            write(0,'(a, " : OH choice in the loss rate file does not match current OH choice")') rname
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if

        do region = 1, nregions
            grp_id = nc_get_group(nc_id, region_name(region))
            dummy_4d = nc_read_var(grp_id, 'CO_loss')
            allocate(CO_OH_loss_rate(region)%d4(86400/nstep, isr(region):ier(region), jsr(region):jer(region), lm(region)))
            CO_OH_loss_rate(region)%d4 = dummy_4d
            deallocate(dummy_4d)
        end do
        call nc_close(nc_id)
        write(write_string, '(a, " : read in OH loss rate for ", i4.4, "-", i2.2, "-", i2.2)') rname, year, month, day
        call tstamp(kmain, itau, trim(write_string))
    else
        do region = 1, nregions
            allocate(CO_OH_loss_rate(region)%d4(86400/nstep, isr(region):ier(region), jsr(region):jer(region), lm(region)))
            CO_OH_loss_rate(region)%d4 = 0.0
        end do
        write(write_string, '(a, " : OH loss rate to be calculated online for ", i4.4, "-", i2.2, "-", i2.2)') rname, year, month, day
        call tstamp(kmain, itau, trim(write_string))
    end if

    status = 0

end subroutine read_CO_loss_rate

subroutine write_CO_loss_rate(year, month, day, status)

    ! Write out the CO loss rate as computed by the chemistry module

    ! --- modules ------------------------------

    use global_data,    only : rcF
    use Go,             only : ReadRc
    use misctools,      only : check_dir
    use file_netcdf
    use netcdf,         only : nf90_put_att, NF90_NOERR, NF90_GLOBAL
    use dims,           only : nregions, region_name, isr, ier, jsr, jer, lm, nsec_read
    ! The following two only needed for producing nicely formatted output
    use datetime,       only : tstamp
    use dims,           only : itau, kmain

    ! --- in/out ----------------------------------------------

    integer, intent(in)     :: year, month, day
    integer, intent(out)    :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'/write_CO_loss_rate'

    !--- local ------------------------------------------------

    integer     :: region, nc_id, grp_id, n_time, io_status, nstep
    character(len=256)  :: write_string, input_dir, oh_loss_file_name

    nstep = nsec_read

    call ReadRc( rcF, 'my.run.dir', input_dir, status)
    IF_NOTOK_RETURN(status=1)

    write(oh_loss_file_name, '(a,"/CO_loss/OH_choice_",i2.2,"/",i4.4,"/CO_loss_rate_",i4.4,2i2.2,".nc4")') &
        trim(input_dir), OH_choice, year, year, month, day

    ! How many fields per day?
    n_time = 86400/nstep

    call check_dir(oh_loss_file_name)
    nc_id = nc_open(oh_loss_file_name, 'c')
    io_status = nf90_put_att(nc_id, NF90_GLOBAL, 'OH_choice', OH_choice)
    if (io_status /= NF90_NOERR) then
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if
    do region = 1, nregions
        grp_id = nc_create_group(nc_id, region_name(region))
        call nc_create_dim(grp_id, 'nlon', ier(region)-isr(region)+1)
        call nc_create_dim(grp_id, 'nlat', jer(region)-jsr(region)+1)
        call nc_create_dim(grp_id, 'nlay', lm(region))
        call nc_create_dim(grp_id, 'ntim', n_time)
        call nc_dump_var(grp_id, 'CO_loss', (/'ntim','nlon','nlat','nlay'/), CO_OH_loss_rate(region)%d4, (/'unit'/), (/'per second'/))
        deallocate(CO_OH_loss_rate(region)%d4)
    end do
    call nc_close(nc_id)

    write(write_string, '(a, " : wrote out OH loss rate for ", i4.4, "-", i2.2, "-", i2.2)') rname, year, month, day
    call tstamp(kmain, itau, trim(write_string))

    status = 0

end subroutine write_CO_loss_rate

subroutine read_OH(year, month, day, status)

    !---------------------------------------------------------
    ! Sometimes OH fields are specified per month, sometimes per year,
    ! and sometimes per day. This routine always fills the OH_3d array
    ! with the correct values. It is called every 'newday', but in case
    ! the OH field is more static, it is smart enough to not read the
    ! same field again.
    !---------------------------------------------------------

    ! --- modules ------------------------------

    use dims,           only : newsrun, newday, newmonth
    use GO,             only : goPr, operator(==), isSameDay, isSameMonth, NewDate
    ! The following two only needed for producing nicely formatted output
    use datetime,       only : tstamp
    use dims,           only : itau, kmain

    ! --- in/out ----------------------------------------------

    integer, intent(in)     :: year, month, day
    integer, intent(out)    :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'/read_OH'

    !--- local ------------------------------------------------

    logical     :: read_new ! True if a new OH field needs to be read
    !logical     :: read_new_trop, read_new_strat
    integer     :: region
    type(TDate) :: requested_date
    character(len=256)  :: write_string

    !--- begin ------------------------------------------------

    ! TM5 and Spivakovsky OH are read in every month, while MESSY OH is read in every day
    ! Brühl stratospheric OH is also monthly

    ! Have we already read the OH field for this day?
    requested_date = NewDate( time4 = (/year, month, day, 0/))
    if (requested_date == current_OH_date) return

    !read_new_trop = .false.
    !read_new_strat = .false.

    ! This routine is called only if CO loss rates could not be read from a file on disk. Given that, the
    ! following are the scenarios under which a new OH field should be read.
    !
    ! (1) We are at the boundary of a new OH field. E.g., MESSy OH fields change daily, so if we're on a new
    !     day, we need to read in a new OH field. Spivakovsky OH fields change monthly. So if we're on a new
    !     month, we need to read in a new field.
    ! (2) We are not at a relevant boundary for the OH field to change, but we're being asked to read it in
    !     for the first time. E.g., we're reading Spivakovsky OH, which changes monthly. We're on a new day
    !     at the middle of a month. However, on all previous days, we read in the CO loss rate from file, and
    !     this is the first day of the month on which we're being asked to read in an OH field.

    select case (OH_choice)

    case (OH_TM5, OH_Spivakovsky_Bruehl)

        !read_new_trop = newsrun .or. newmonth
        !read_new_strat = newsrun .or. newmonth
        read_new = .not. isSameMonth(requested_date, current_OH_date)

    case (OH_MESSY)

        !read_new_strat = newsrun .or. newmonth
        !read_new_trop = newsrun .or. newday
        read_new = .not. isSameDay(requested_date, current_OH_date)

    case default

        write (*,'("ERROR - Illegal choice for OH: ",i3)') OH_choice
        write (*,'("ERROR in ",a)') rname; status=1; return

    end select

    !read_new = read_new_trop .or. read_new_strat

    if (.not. read_new) return

    write(gol, '(a, ": reading new OH field for ", i4.4, "-", i2.2, "-", i2.2)') rname, year, month, day ; call goPr

    ! Read the appropriate OH field

    do region = 1, nregions
        if (allocated(OH_3d(region)%d3)) deallocate(OH_3d(region)%d3)
        if (allocated(OH_3d_strat(region)%d3)) deallocate(OH_3d_strat(region)%d3)
    end do

    select case (OH_choice)

    case (OH_TM5)

        ! Read TM5 OH for the troposphere
        call read_TM5_OH(OH_3d, month, status)
        IF_NOTOK_RETURN(status=1)

        ! Read Bruehl stratospheric OH (cm-3)
        call read_Bruehl_OH(OH_3d_strat, month, status)
        IF_NOTOK_RETURN(status=1)

        ! Merge Bruehl and TM5
        call merge_strat_trop(OH_3d, OH_3d_strat, status)
        IF_NOTOK_RETURN(status=1)

    case (OH_Spivakovsky_Bruehl)

        ! Read Spivakovsky tropospheric OH (cm-3)
        call read_Spivakovsky_OH(OH_3d, month, status)
        IF_NOTOK_RETURN(status=1)

        ! Read Bruehl stratospheric OH (cm-3)
        call read_Bruehl_OH(OH_3d_strat, month, status)
        IF_NOTOK_RETURN(status=1)

        ! Merge Bruehl and Spivakovsky
        call merge_strat_trop(OH_3d, OH_3d_strat, status)
        IF_NOTOK_RETURN(status=1)

    case (OH_MESSY)

        ! Read MESSY OH for the entire atmosphere
        call read_MESSY_OH(OH_3d, year, month, day, status)
        IF_NOTOK_RETURN(status=1)
        ! Not merging with Brühl right now, may do so later

    case default

        write (*,'("ERROR - Illegal choice for OH: ",i3)') OH_choice
        write (*,'("ERROR in ",a)') rname; status=1; return

    end select

    write(*, '("Apply scaling of the OH field by factor : ", f20.12)') OH_scale

    do region = 1, nregions
        OH_3d(region)%d3 = OH_scale*OH_3d(region)%d3
    end do

    write(write_string, '(a, " : read in new OH field corresponding to ", i4.4, "-", i2.2, "-", i2.2)') rname, year, month, day
    call tstamp(kmain, itau, trim(write_string))

    current_OH_date = NewDate(time4 = (/year, month, day, 0/))

    status = 0

end subroutine read_OH

subroutine read_Bruehl_OH(OH_strat, month, status)

    ! Read Brühl's stratospheric OH

    use global_data,        only : rcF
    use meteodata,          only : pclim_dat
    use file_hdf,           only : THdfFile
    use tipp_base,          only : TBouCon
    use Go,                 only : ReadRc
    use dims,               only : im, jm, lm
    use grid,               only : fill3D, TllGridInfo, Init, Done
    use tm5_geometry,       only : levi, lli
    use bc_read_processed,  only : Init, Done, ReadField

    implicit none

    type(d3_data), dimension(nregions), intent(inout)   :: OH_strat ! %d3 should not be allocated
    integer, intent(out)                                :: status
    integer, intent(in)                                 :: month

    character(len=*), parameter                         :: rname = mname//'/read_Bruehl_OH'

    character(len=200)  :: oh_inputdir
    character(len=100)  :: oh_region_name, oh_hybrid_levels
    type(THdfFile)      :: hdf
    type(TBouCon)       :: bc
    integer             :: region, imr, jmr, lmr, j
    type(TllGridInfo)   :: lli_zon
    real, dimension(:,:), allocatable   :: pza

    ! Get information from rc file
    call ReadRc( rcf, 'OH.inputdir', oh_inputdir, status )
    IF_NOTOK_RETURN(status=1)
    call ReadRc( rcf, 'OH.region.name', oh_region_name, status )
    IF_NOTOK_RETURN(status=1)
    call ReadRc( rcf, 'OH.hybrid.levels', oh_hybrid_levels, status )
    IF_NOTOK_RETURN(status=1)

    call Init( hdf, oh_inputdir, 'OH_stratosphere', 'Bruehl', 2000, oh_hybrid_levels, oh_region_name, bc, status )
    IF_NOTOK_RETURN(status=1)

    call ReadField( hdf, bc, status )
    IF_NOTOK_RETURN(status=1)

    do region = 1, nregions
        imr = im(region) ; jmr = jm(region) ; lmr = lm(region)

        allocate( OH_strat(region)%d3(1,jmr,lmr) )

        ! zonal average grid and surface pressure
        call Init( lli_zon, 0. , 360., 1, lli(region)%lat_deg(1), lli(region)%dlat_deg, lli(region)%jm, status )
        IF_NOTOK_RETURN(status=1)
        allocate( pza(1,jmr) )
        do j = 1, jmr
            pza(1,j) = sum( pclim_dat(region)%data(1:imr,j,1) ) / imr
        end do

        call Fill3D( lli_zon, levi, 'n', pza, OH_strat(region)%d3, bc%lli, bc%levi, &
            bc%field(:,:,:,month), 'mass-aver', status )

        deallocate(pza)
        call Done( lli_zon, status )
        IF_NOTOK_RETURN(status=1)
    end do

    call Done( hdf, bc, status )
    IF_NOTOK_RETURN(status=1)

    write(*,'("Read in Bruehl stratospheric OH for ", a)') trim(month_names(month))

    status = 0

end subroutine read_Bruehl_OH

subroutine read_Spivakovsky_OH(OH_trop, month, status)

    ! Read Spivakovsky's tropospheric OH

    use global_data,        only : rcF
    use meteodata,          only : pclim_dat
    use file_hdf,           only : THdfFile
    use Go,                 only : ReadRc
    use tipp_base,          only : TBouCon
    use dims,               only : im, jm, lm
    use grid,               only : fill3D, TllGridInfo, Init, Done
    use tm5_geometry,       only : levi, lli
    use bc_read_processed,  only : Init, Done, ReadField

    implicit none

    type(d3_data), dimension(nregions), intent(inout)   :: OH_trop ! %d3 should not be allocated
    integer, intent(out)                                :: status
    integer, intent(in)                                 :: month

    character(len=*), parameter                         :: rname = mname//'/read_Spivakovsky_OH'

    character(len=200)  :: oh_inputdir
    character(len=100)  :: oh_region_name, oh_hybrid_levels
    type(THdfFile)      :: hdf
    type(TBouCon)       :: bc
    integer             :: region, imr, jmr, lmr

    ! Get information from rc file
    call ReadRc( rcf, 'OH.inputdir', oh_inputdir, status )
    IF_NOTOK_RETURN(status=1)
    call ReadRc( rcf, 'OH.region.name', oh_region_name, status )
    IF_NOTOK_RETURN(status=1)
    call ReadRc( rcf, 'OH.hybrid.levels', oh_hybrid_levels, status )
    IF_NOTOK_RETURN(status=1)

    call Init( hdf, oh_inputdir, 'OH_troposphere', 'Spivakovsky', 2000, &
        oh_hybrid_levels, oh_region_name, bc, status )
    IF_NOTOK_RETURN(status=1)

    call ReadField( hdf, bc, status )
    IF_NOTOK_RETURN(status=1)

    do region = 1, nregions
        imr = im(region) ; jmr = jm(region) ; lmr = lm(region)
        allocate( OH_trop(region)%d3(imr,jmr,lmr) )
        OH_trop(region)%d3 = 0.0
        call Fill3D( lli(region), levi, 'n', pclim_dat(region)%data(:,:,1), &
            OH_trop(region)%d3, bc%lli, bc%levi, bc%field(:,:,:,month), 'mass-aver', status )
        IF_NOTOK_RETURN(status=1)
    end do

    call Done( hdf, bc, status )
    IF_NOTOK_RETURN(status=1)

    write(*,'("Read in Spivakovsky tropospheric OH for ", a)') trim(month_names(month))

    status = 0

end subroutine read_Spivakovsky_OH

subroutine read_TM5_OH(OH_trop, month, status)

    ! Read Vincent Huijnen's OH field

    use global_data,        only : rcF
    use meteodata,          only : pclim_dat
    use Go,                 only : ReadRc
    use bc_read_processed,  only : Init, Done, ReadField
    use tipp_base,          only : TBouCon
    use dims,               only : im, jm, lm
    use tm5_geometry,       only : levi, lli
    use file_hdf,           only : THdfFile
    use grid,               only : fill3D, TllGridInfo, Init, Done

    implicit none

    type(d3_data), dimension(nregions), intent(inout)   :: OH_trop ! %d3 should not be allocated
    integer, intent(out)                                :: status
    integer, intent(in)                                 :: month

    character(len=*), parameter                         :: rname = mname//'/read_TM5_OH'

    character(len=200)  :: oh_inputdir
    character(len=100)  :: oh_region_name, oh_hybrid_levels
    type(THdfFile)      :: hdf
    type(TBouCon)       :: bc
    integer             :: region, imr, jmr, lmr

    ! Get information from rc file
    call ReadRc( rcf, 'OH.inputdir', oh_inputdir, status )
    IF_NOTOK_RETURN(status=1)
    call ReadRc( rcf, 'OH.region.name', oh_region_name, status )
    IF_NOTOK_RETURN(status=1)
    call ReadRc( rcf, 'OH.hybrid.levels', oh_hybrid_levels, status )
    IF_NOTOK_RETURN(status=1)

    call Init( hdf, oh_inputdir, 'OH_troposphere', 'TM5', 2006, oh_hybrid_levels, oh_region_name, bc, status )
    IF_NOTOK_RETURN(status=1)

    call ReadField( hdf, bc, status )
    IF_NOTOK_RETURN(status=1)

    do region = 1, nregions
        imr = im(region) ; jmr = jm(region) ; lmr = lm(region)
        allocate( OH_trop(region)%d3(imr,jmr,lmr) )
        OH_trop(region)%d3 = 0.0
        call Fill3D( lli(region), levi, 'n',pclim_dat(region)%data(:,:,1), &
            OH_trop(region)%d3, bc%lli, bc%levi, bc%field(:,:,:,month), 'mass-aver', status )
        IF_NOTOK_RETURN(status=1)
    end do

    call Done( hdf, bc, status )
    IF_NOTOK_RETURN(status=1)

    write(*,'("Read in TM5 tropospheric OH for ", a)') trim(month_names(month))

    status = 0

end subroutine read_TM5_OH

subroutine merge_strat_trop(OH_trop, OH_strat, status)

    ! Merge stratospheric and tropospheric OH

    use dims,               only : lm, im, jm, at, bt
    use tm5_geometry,       only : lli
    use meteodata,          only : pclim_dat

    implicit none

    type(d3_data), dimension(nregions), intent(inout)   :: OH_trop, OH_strat
    integer, intent(out)                                :: status

    character(len=*), parameter                         :: rname = mname//'/merge_strat_trop'

    integer             :: region, i, j, l
    real                :: lat, pres

    do region = 1, nregions
        do l = 1, lm(region)
            do j = 1, jm(region)
                lat = lli(region)%lat(j)  ! in radians
                do i = 1, im(region)
                    pres = 0.5 * ( at(l) + at(l+1) + pclim_dat(region)%data(i,j,1)* &
                        (bt(l) + bt(l+1)) )
                    if ( pres < (30000. - 21500*cos(lat)) ) then
                        OH_trop(region)%d3(i,j,l) = OH_strat(region)%d3(1,j,l)
                    end if
                end do
            end do
        end do
    end do

    status = 0

end subroutine merge_strat_trop

! For the MESSY OH, which is provided on a strange grid daily, we need to do a bit more work. The files are monthly,
! and for the sake of I/O bandwidth we will read an entire file at once. Then when required, we will copy the right
! time slice of the monthly value into OH_3d.

subroutine read_MESSY_file(in_year, in_month, status)

    ! Read and re-grid a file such as scn2d_tracer_gp_oh_o1d_cl_aps_200608.nc
    ! Store the regridded file, and if that file exists, read that in subsequent runs

    use datetime_for,   only : isleap
    use global_data,    only : rcF
    use meteodata,      only : pclim_dat
    use Go,             only : ReadRc
    use dims,           only : nlon360, nlat180, nregions, im, jm, lm, region_name, iglbsfc
    use grid,           only : TllGridInfo, TLevelInfo, Init, FillGrid, regrid_3d_mix
    use tm5_geometry,   only : lli_1x1, lli, levi
    use misctools,      only : check_dir
    use file_netcdf

    implicit none

    character(len=*), parameter :: rname = mname//'/read_MESSY_file'

    integer, intent(in)     :: in_year, in_month
    integer, intent(out)    :: status

    integer                 :: month, year, day, region, itime, imr, jmr, lmr
    integer                 :: ncf, ntime, nlat, nlon, nlev, nlay, gid
    character(len=512)      :: file_name, store_file_name
    real, allocatable       :: OH_raw(:,:,:,:)
    real(4), allocatable    :: dummy_4d_r4(:,:,:,:)
    real, allocatable       :: dummy_4d_r8(:,:,:,:)
    real, allocatable       :: ati(:), bti(:), lon(:), lat(:)
    type(TllGridInfo)       :: OH_llgrid
    type(TLevelInfo)        :: OH_hyb_grid
    real                    :: west_deg, dlon_deg, south_deg, dlat_deg
    real, allocatable       :: p_surf_OH(:,:)
    character(len=200)      :: oh_inputdir, messy_storedir
    logical                 :: read_regrid

    ! If the year is before 2000, read the corresponding file for 2000.
    ! If the year is after 2010, read 2010, unless the year requested is
    ! a leap year, in which case read 2008.

    month = in_month
    select case (in_year)
    case (2000:2010)
        year = in_year
    case (1900:1999)
        year = 2000
    case (2011:2100)
        if (isleap(in_year)) then
            year = 2008
        else
            year = 2010
        end if
    case default
        write(gol, '("Year ", i4.4, " is invalid (must be between 1900 and 2100")') in_year
        call goErr
    end select

    ! Get information from rc file
    call ReadRc( rcf, 'OH.MESSY.inputdir', oh_inputdir, status )
    IF_NOTOK_RETURN(status=1)
    call ReadRc( rcF, 'OH.MESSY.outputdir', messy_storedir, status)
    IF_NOTOK_RETURN(status=1)

    ! Check if the regridded file exists
    write(store_file_name, '(a,"/oh_messy_",i4.4,i2.2,".nc4")') trim(messy_storedir), year, month
    inquire(file=trim(store_file_name), exist=read_regrid)

    if (.not. read_regrid) then

        ! Read Tonatiuh's fields and regrid

        write(file_name, '(a,"/scn2d_tracer_gp_oh_o1d_cl_aps_",i4.4,i2.2,".nc")') trim(oh_inputdir), year, month
        ncf = nc_open(file_name, 'r')
        dummy_4d_r4 = nc_read_var(ncf, 'OH') ! now is dimension lon x lat x mlev x time
        ati = nc_read_var(ncf, 'hyai')  ! dimension ilev = mlev + 1
        bti = nc_read_var(ncf, 'hybi')  ! dimension ilev = mlev + 1
        lon = nc_read_var(ncf, 'lon')   ! dimension lon
        lat = nc_read_var(ncf, 'lat')   ! dimension lat
        ntime = nc_get_dim(ncf, 'time') ! time, between 28 and 31
        call nc_close(ncf)

        allocate(OH_raw(size(dummy_4d_r4,1), size(dummy_4d_r4,2), size(dummy_4d_r4,3), size(dummy_4d_r4,4)))
        OH_raw = dummy_4d_r4
        deallocate(dummy_4d_r4)

        ! The OH_raw read in has a strange ordering of latitudes and longitudes. Longitudes go 0, 2.8125, 5.625, ... 357.1875,
        ! while latitudes go 87.8637988392326, 85.0965269883173, ... -87.8637988392326.
        ! First, flip north-south
        nlat = size(lat)
        OH_raw = OH_raw(:, nlat:1:-1, :, :)
        ! Now, shift along longitude such that it starts from 180 W, not 0
        nlon = size(lon)
        OH_raw = cshift(OH_raw, -nlon/2, 1)
        ! Also, the levels go from TOA to surface, flip it
        nlev = size(ati)
        nlay = nlev - 1
        OH_raw = OH_raw(:,:,nlay:1:-1,:)
        ati = ati(nlev:1:-1)
        bti = bti(nlev:1:-1)

        ! What is the lat-lon grid on which this OH is defined?
        dlon_deg = 360.0/nlon
        west_deg = -180.0 + 0.5*dlon_deg
        dlat_deg = 180.0/nlat
        south_deg = -90.0 + 0.5*dlat_deg
        call Init(OH_llgrid, west_deg, dlon_deg, nlon, south_deg, dlat_deg, nlat, status)
        IF_NOTOK_RETURN(status=1)

        ! What is the vertical grid on which this OH is defined?
        call Init(OH_hyb_grid, nlay, ati, bti, status)
        IF_NOTOK_RETURN(status=1)

        ! We have the climatological surface pressure defined on lli_1x1, need to regrid to OH_llgrid
        allocate(p_surf_OH(nlon,nlat))
        call FillGrid(OH_llgrid, 'n', p_surf_OH, lli_1x1, 'n', pclim_dat(iglbsfc)%data(:,:,1), 'area-aver', status)
        IF_NOTOK_RETURN(status=1)

        ! At this point, p_surf_OH contains the surface pressure on an nlon x nlat grid, OH_llgrid is
        ! the lateral grid for the OH field, and OH_hyb_grid is the vertical grid for the OH field.
        ! Allocate OH_MESSY appropriately, and fill it from OH_raw
        do region = 1, nregions
            if (allocated(MESSY_4d_OH(region)%field_t)) deallocate(MESSY_4d_OH(region)%field_t)
            imr = im(region) ; jmr = jm(region) ; lmr = lm(region)
            allocate(MESSY_4d_OH(region)%field_t(ntime))
            do itime = 1, ntime
                allocate(MESSY_4d_OH(region)%field_t(itime)%d3(imr,jmr,lmr))
                call regrid_3d_mix(OH_llgrid, lli(region), OH_hyb_grid, levi, p_surf_OH, &
                    OH_raw(:,:,:,itime), MESSY_4d_OH(region)%field_t(itime)%d3, status, region == 1)
                IF_NOTOK_RETURN(status=1)
            end do
        end do

        ! MESSY_4d_OH now contains OH molefractions. We need to convert them to molec/cm^3.
        ! However, that conversion will depend on actual pressures and temperatures, so needs to be done online.

        deallocate(OH_raw, ati, bti, lon, lat)

        ! write out the regridded field

        call check_dir(store_file_name)
        ncf = nc_open(store_file_name, 'c')
        call nc_create_dim(ncf, 'ndays', ntime)
        call nc_set_attrs(ncf, 'source_file', trim(file_name))
        do region = 1, nregions
            imr = im(region) ; jmr = jm(region) ; lmr = lm(region)
            allocate(dummy_4d_r8(ntime, imr, jmr, lmr))
            do itime = 1, ntime
                dummy_4d_r8(itime,:,:,:) = MESSY_4d_OH(region)%field_t(itime)%d3
            end do
            gid = nc_create_group(ncf, region_name(region))
            call nc_create_dim(gid, 'nlons', imr)
            call nc_create_dim(gid, 'nlats', jmr)
            call nc_create_dim(gid, 'nlays', lmr)
            call nc_dump_var(gid, 'OH', (/'ndays', 'nlons', 'nlats', 'nlays'/), dummy_4d_r8, &
                (/'unit'/), (/'moles OH/moles air'/))
            deallocate(dummy_4d_r8)
        end do
        call nc_close(ncf)

    else

        ! just read from the regridded file
        ncf = nc_open(store_file_name, 'r')
        ntime = nc_get_dim(ncf, 'ndays')
        do region = 1, nregions
            if (allocated(MESSY_4d_OH(region)%field_t)) deallocate(MESSY_4d_OH(region)%field_t)
            imr = im(region) ; jmr = jm(region) ; lmr = lm(region)
            gid = nc_get_group(ncf, region_name(region))
            dummy_4d_r8 = nc_read_var(gid, 'OH')
            allocate(MESSY_4d_OH(region)%field_t(ntime))
            do itime = 1, ntime
                allocate(MESSY_4d_OH(region)%field_t(itime)%d3(imr,jmr,lmr))
                MESSY_4d_OH(region)%field_t(itime)%d3 = dummy_4d_r8(itime,:,:,:)
            end do
            deallocate(dummy_4d_r8)
        end do
        call nc_close(ncf)

    end if

    MESSY_month = in_month
    MESSY_year = in_year

    status = 0

end subroutine read_MESSY_file

subroutine read_MESSY_OH(OH_full, year, month, day, status)

    ! Read Tonatiuh's MESSY OH

    use dims,           only : nregions, im, jm, lm

    implicit none

    character(len=*), parameter :: rname = mname//'/read_MESSY_OH'

    integer, intent(in)                                 :: year, month, day
    type(d3_data), dimension(nregions), intent(inout)   :: OH_full ! %d3 should not be allocated
    integer, intent(out)                                :: status

    logical                                             :: read_new_file
    integer                                             :: region, imr, jmr, lmr

    ! Should we read a new OH file?
    read_new_file = .true.
    if (year == MESSY_year .and. month == MESSY_month) read_new_file = .false.

    do region = 1, nregions
        imr = im(region) ; jmr = jm(region) ; lmr = lm(region)
        allocate(OH_full(region)%d3(imr,jmr,lmr))
    end do

    if (read_new_file) then
        call read_MESSY_file(year, month, status)
        IF_NOTOK_RETURN(status=1)
    end if

    ! Now copy the correct day's OH onto OH_full
    do region = 1, nregions
        OH_full(region)%d3 = MESSY_4d_OH(region)%field_t(day)%d3
    end do
    status = 0

end subroutine read_MESSY_OH

end module read_OH_field

!### macro's ###################################################################
#include "macros.h"
! macros specific to this file
#define CHECK_NCSTAT(nc_ret_code) if (nc_ret_code /= NF90_NOERR) then; status=1; IF_NOTOK_RETURN(status=1); end if
#define DIMS3D(my_array) lbound(my_array,1):ubound(my_array,1),lbound(my_array,2):ubound(my_array,2),lbound(my_array,3):ubound(my_array,3)
#define DIMS4D(my_array) lbound(my_array,1):ubound(my_array,1),lbound(my_array,2):ubound(my_array,2),lbound(my_array,3):ubound(my_array,3),lbound(my_array,4):ubound(my_array,4)
!
!###############################################################################
!
#include "tm5.inc"

module read_OH_field

use go,                 only : gol, goErr, TDate, goPr
use chem_param,         only : d3_data, d4_data,xmcl
use dims,               only : nregions,im,jm,lm
use TM5_Geometry,       only : lli, levi

implicit none

private

public :: CH4_Loss, OH_scale, apply_trop_cl_sink
!public :: read_OH,CH4_Loss
!read, OH_3d, OH_choice, OH_scale, current_OH_date
!public :: OH_TM5, OH_Spivakovsky_Bruehl, OH_Bergamaschi, OH_MESSY, CH4_Loss
public :: read_CH4_loss_rate, CH4_OH_loss_rate, CH4_Cl_loss_rate, CH4_OD_loss_rate, CH4_press,OH_3d, Cl_TROP, pl_TROP
public :: oh_loss_from_file, cl_loss_from_file, od_loss_from_file, cltrop_from_file
public :: Import_OH_Spivakovsky

! CH4 loss
type(d4_data), dimension(nregions), target  :: OH_3d       ! contains actual OH field, in molecules/cm^3
!type(d3_data), dimension(nregions)          :: OH_3d_strat ! stratospheric OH
!type(d4_data), dimension(nregions)          :: MESSY_4d_OH ! MESSY OH is daily, read in one month at a time
type(d3_data), dimension(nregions), target  :: CH4_OH_loss_rate ! multiplied by CH4 mass, this gives the loss of CH4 due to OH
type(d3_data), dimension(nregions), target  :: CH4_OD_loss_rate ! multiplied by CH4 mass, this gives the loss of CH4 due to O1D
type(d3_data), dimension(nregions), target  :: CH4_Cl_loss_rate ! multiplied by CH4 mass, this gives the loss of CH4 due to Cl
type(d4_data), dimension(nregions), target  :: Cl_TROP ! Hossaini et al tropospheric Cl
type(d4_data), dimension(nregions), target  :: pl_TROP ! Hossaini et al tropospheric pressure for interpolation
type(d3_data), dimension(nregions), target  :: CH4_press ! needed for interpolation to pressure at time steps

! Choice for OH data
integer                            :: OH_choice = -99 ! nonsense by default, so it will trigger an error if not read in
! OH scaling factor
real                               :: OH_scale = -1.0 ! negative value by default, so it will trigger an error if it's not read in

! Choices for OH data
integer, parameter                 :: OH_TM5 = 1                ! From full-chem TM5 run
integer, parameter                 :: OH_Bergamaschi = 2        ! Peter k_ch4, not used any more
integer, parameter                 :: OH_Spivakovsky_Bruehl = 3 ! Spivakovsky + Bruehl
integer, parameter                 :: OH_MESSY = 4              ! MESSY OH from Tonatiuh
integer, parameter                 :: CH4_Loss = 5              ! MESSY OH from Tonatiuh

! We need to keep track of which dates we have read so far, so that repeated
! calls to read_OH can be ignored
type(TDate)                        :: current_OH_date

! Additional variables to keep track of which MESSY month is in memory
integer                            :: MESSY_month = -1, MESSY_year = -1

character(len=*), parameter :: mname = 'read_OH_field'

character(len=9), dimension(12), parameter :: month_names = (/ 'January', 'February', 'March', 'April', 'May', 'June', 'July', &
                                                'August', 'September', 'October', 'November', 'December'/)

! Varible to keep track of whether the CH4 loss rate has been successfully read from a file
logical                            :: oh_loss_from_file = .false.
logical                            :: cl_loss_from_file = .false.
logical                            :: cltrop_from_file = .false.
logical                            :: od_loss_from_file = .false.
logical                            :: apply_trop_cl_sink

contains

subroutine read_CH4_loss_rate(year, month, day, status)

    !---------------------------------------------------------
    ! Read in precalculated CH4 loss rate due to oxidation by OH,Cl,OD.
    ! Even if the OH field is monthly, the loss rate can change
    ! every six hours or sooner (every nsec_read seconds, actually),
    ! because the temperature, pressure etc. fields change at
    ! those time scales. So no need to check whether a new loss
    ! rate field should be read, it should.
    !---------------------------------------------------------

    ! --- modules ------------------------------

    use dims,           only : newsrun, newday, newmonth
    use global_data,    only : rcF
    use Go,             only : ReadRc, goLoCase
    ! The following two only needed for producing nicely formatted output
    use datetime,       only : tstamp
    use dims,           only : itau, kmain
    ! The following is needed for now to allocate the CH4_OH_loss_rate (etc.)  structure
    use dims,           only : nsec_read, isr, ier, jsr, jer, lm, region_name
    use netcdf,         only : nf90_get_att, NF90_NOERR, NF90_GLOBAL
    use file_netcdf

    ! --- in/out ----------------------------------------------

    integer, intent(in)     :: year, month, day
    integer, intent(out)    :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'/read_CH4_loss_rate'

    !--- local ------------------------------------------------

    integer                 :: region, nc_id, num_lat, num_lev, num_mon, num_lon, ilev,it,k
    character(len=256)      :: write_string, ch4loss_input_dir, oh_loss_file_name,cl_loss_file_name,od_loss_file_name,cltrop_file_name
    real(4), allocatable    :: dummy_3d_in(:,:,:), lat_in_in(:)
    real, allocatable       :: dummy_3d_loss(:,:,:), dummy_3d_pres(:,:,:), lat_in(:)
    real, allocatable       :: oh_loss(:,:,:),cl_loss(:,:,:),od_loss(:,:,:),press_loss(:,:,:)!,cltrop(:,:,:,:),temp(:,:,:,:),pltrop(:,:,:,:)
    real, allocatable       :: dummy_1d(:),dummy2_1d(:)
    character(len=64)       :: trop_cl_type

    !--- begin ------------------------------------------------

    do region = 1, nregions
        if (allocated(CH4_OH_loss_rate(region)%d3)) deallocate(CH4_OH_loss_rate(region)%d3)
        if (allocated(CH4_OD_loss_rate(region)%d3)) deallocate(CH4_OD_loss_rate(region)%d3)
        if (allocated(CH4_Cl_loss_rate(region)%d3)) deallocate(CH4_Cl_loss_rate(region)%d3)
        if (allocated(Cl_TROP(region)%d4)) deallocate(Cl_TROP(region)%d4)
        if (allocated(pl_TROP(region)%d4)) deallocate(pl_TROP(region)%d4)
        if (allocated(CH4_press(region)%d3)) deallocate(CH4_press(region)%d3)
    end do


    call ReadRc( rcF, 'ch4loss.inputdir', ch4loss_input_dir, status)
    IF_NOTOK_RETURN(status=1)

    write(oh_loss_file_name, '(a,"/Bruehl_ECHAM_Lrate_CH4+OH.nc")') &
        trim(ch4loss_input_dir)
    write(cl_loss_file_name, '(a,"/Bruehl_ECHAM_Lrate_CH4+Cl.nc")') &
        trim(ch4loss_input_dir)
    write(od_loss_file_name, '(a,"/Bruehl_ECHAM_Lrate_CH4+OD.nc")') &
        trim(ch4loss_input_dir)

    inquire(file=trim(oh_loss_file_name), exist=oh_loss_from_file)
    inquire(file=trim(cl_loss_file_name), exist=cl_loss_from_file)
    inquire(file=trim(od_loss_file_name), exist=od_loss_from_file)

    if (.not. oh_loss_from_file) then
        write(gol, *) "Stratospheric OH loss must be read from file, there is no way to calculate that online currently" ; call goErr
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if
    if (.not. cl_loss_from_file) then
        write(gol, *) "Stratospheric Cl loss must be read from file, there is no way to calculate that online currently" ; call goErr
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if
    if (.not. od_loss_from_file) then
        write(gol, *) "Stratospheric O1D loss must be read from file, there is no way to calculate that online currently" ; call goErr
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    write(gol, '("Stratospheric OH loss from ", a)') trim(oh_loss_file_name) ; call goPr
    write(gol, '("Stratospheric Cl loss from ", a)') trim(cl_loss_file_name) ; call goPr
    write(gol, '("Stratospheric O1D loss from ", a)') trim(od_loss_file_name) ; call goPr

    ! Read OH loss
    nc_id = nc_open(oh_loss_file_name, 'r', status)
    IF_NOTOK_RETURN(status=1)

    num_lat =  nc_get_dim(nc_id, 'lat', status)
    IF_NOTOK_RETURN(status=1)
    num_lev =  nc_get_dim(nc_id, 'level', status)
    IF_NOTOK_RETURN(status=1)
    num_mon =  nc_get_dim(nc_id, 'month', status)
    IF_NOTOK_RETURN(status=1)

    dummy_3d_in = nc_read_var(nc_id, 'Lrate')
    allocate(dummy_3d_loss(DIMS3D(dummy_3d_in)))
    dummy_3d_loss = dummy_3d_in
    deallocate(dummy_3d_in)
    dummy_3d_in = nc_read_var(nc_id, 'pressure')
    allocate(dummy_3d_pres(DIMS3D(dummy_3d_in)))
    dummy_3d_pres = dummy_3d_in
    deallocate(dummy_3d_in)
    lat_in_in = nc_read_var(nc_id, 'lat')
    allocate(lat_in(size(lat_in_in)))
    lat_in = lat_in_in
    deallocate(lat_in_in)

    call nc_close(nc_id)

    do region=1,nregions
        allocate(oh_loss(jm(region),num_lev,num_mon))
        allocate(press_loss(jm(region),num_lev,num_mon))
        allocate(dummy_1d(jm(region)))

        do it = 1, num_mon
            do ilev = 1, num_lev
                call interpolate_lat(lat_in, dummy_3d_loss(:,ilev,it), lli(region)%lat_deg, dummy_1d, status)
                IF_NOTOK_RETURN(status=1)
                oh_loss(:,ilev,it)=dummy_1d(:)
            end do
        end do

        do it = 1, num_mon
            do ilev = 1, num_lev
                call interpolate_lat(lat_in, dummy_3d_pres(:,ilev,it), lli(region)%lat_deg, dummy_1d, status)
                IF_NOTOK_RETURN(status=1)
                press_loss(:,ilev,it)=dummy_1d(:)
            end do
        end do    ! time loop over it

        allocate(CH4_OH_loss_rate(region)%d3(jsr(region):jer(region), num_lev, num_mon))
        allocate(CH4_press(region)%d3(jsr(region):jer(region), num_lev, num_mon))
        CH4_OH_loss_rate(region)%d3 = oh_loss
        CH4_press(region)%d3 = press_loss

        deallocate(oh_loss, press_loss, dummy_1d)
    end do

    deallocate(dummy_3d_loss, dummy_3d_pres, lat_in)

    write(write_string, '(a, " : read in OH loss rate ")') rname
    call tstamp(kmain, itau, trim(write_string))

    ! Read Cl loss
    nc_id = nc_open(cl_loss_file_name, 'r', status)
    IF_NOTOK_RETURN(status=1)
    num_lat =  nc_get_dim(nc_id, 'lat', status)
    IF_NOTOK_RETURN(status=1)
    num_lev =  nc_get_dim(nc_id, 'level', status)
    IF_NOTOK_RETURN(status=1)
    num_mon =  nc_get_dim(nc_id, 'month', status)
    IF_NOTOK_RETURN(status=1)

    dummy_3d_in = nc_read_var(nc_id, 'Lrate')
    allocate(dummy_3d_loss(DIMS3D(dummy_3d_in)))
    dummy_3d_loss = dummy_3d_in
    deallocate(dummy_3d_in)
    lat_in_in = nc_read_var(nc_id, 'lat')
    allocate(lat_in(size(lat_in_in)))
    lat_in = lat_in_in
    deallocate(lat_in_in)

    do region=1,nregions
        allocate(cl_loss(jm(region),num_lev,num_mon), dummy_1d(jm(region)))

        do it = 1, num_mon
            do ilev = 1, num_lev
                call interpolate_lat(lat_in, dummy_3d_loss(:,ilev,it), lli(region)%lat_deg, dummy_1d, status)
                IF_NOTOK_RETURN(status=1)
                cl_loss(:,ilev,it)=dummy_1d(:)
            end do
        end do    ! time loop over it

        allocate(CH4_Cl_loss_rate(region)%d3(jsr(region):jer(region), num_lev, num_mon))
        CH4_Cl_loss_rate(region)%d3 = cl_loss
        deallocate(cl_loss, dummy_1d)
    end do

    call nc_close(nc_id)

    deallocate(dummy_3d_loss, lat_in)

    write(write_string, '(a, " : read in Cl loss rate ")') rname
    call tstamp(kmain, itau, trim(write_string))

    if (apply_trop_cl_sink) then
        ! read in tropospheric chlorine
        call ReadRc( rcF, 'tropospheric.chlorine.sink', trop_cl_type, status)
        IF_NOTOK_RETURN(status=1)
        if (goLoCase(trim(trop_cl_type)) == 'hossaini') then
            call Read_trop_Cl_Hossaini(status)
            IF_NOTOK_RETURN(status=1)
        else if (goLoCase(trim(trop_cl_type)) == 'wang') then
            call Read_trop_Cl_Wang(status)
            IF_NOTOK_RETURN(status=1)
        else
            write(gol,'("Unknown chlorine sink type ", a)') trim(trop_cl_type) ; call goErr
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if
    end if

    ! Read O1D loss
    nc_id = nc_open(od_loss_file_name, 'r', status)
    IF_NOTOK_RETURN(status=1)
    num_lat =  nc_get_dim(nc_id, 'lat', status)
    IF_NOTOK_RETURN(status=1)
    num_lev =  nc_get_dim(nc_id, 'level', status)
    IF_NOTOK_RETURN(status=1)
    num_mon =  nc_get_dim(nc_id, 'month', status)
    IF_NOTOK_RETURN(status=1)

    dummy_3d_in = nc_read_var(nc_id, 'Lrate')
    allocate(dummy_3d_loss(DIMS3D(dummy_3d_in)))
    dummy_3d_loss = dummy_3d_in
    deallocate(dummy_3d_in)
    lat_in_in = nc_read_var(nc_id, 'lat')
    allocate(lat_in(size(lat_in_in)))
    lat_in = lat_in_in
    deallocate(lat_in_in)

    do region=1,nregions
        allocate(od_loss(jm(region),num_lev,num_mon), dummy_1d(jm(region)))

        do it = 1, num_mon
            do ilev = 1, num_lev
                call interpolate_lat(lat_in, dummy_3d_loss(:,ilev,it), lli(region)%lat_deg, dummy_1d, status)
                IF_NOTOK_RETURN(status=1)
                od_loss(:,ilev,it)=dummy_1d(:)
            end do
        end do    ! time loop over it

        allocate(CH4_OD_loss_rate(region)%d3(jsr(region):jer(region), num_lev, num_mon))
        CH4_OD_loss_rate(region)%d3 = od_loss
        deallocate(od_loss, dummy_1d)
    end do

    call nc_close(nc_id)

    deallocate(dummy_3d_loss, lat_in)

    write(write_string, '(a, " : read in OD loss rate ")') rname
    call tstamp(kmain, itau, trim(write_string))

    write(gol, '(a, " : done")') rname ; call goPr

    status = 0

end subroutine read_CH4_loss_rate

subroutine Import_OH_Spivakovsky(status)

    use global_data,    only : rcF
    use Go,             only : ReadRc
    use meteodata,      only : pclim_dat
    ! use binas,          only : p0, Rgas, T0, xm_air
    use grid,           only : Init, FillGrid, TllGridInfo, TLevelInfo
    use file_netcdf
    use netcdf,         only : nf90_get_att, NF90_NOERR, NF90_GLOBAL
    use dims,           only : isr, ier, jsr, jer, lm
    use os_specs,       only : MAX_FILENAME_LEN
    use dims,           only : lme, echlevs

    implicit none

    ! --- in/out ------------------------------
    integer, intent(out)                                 :: status

    ! --- const -------------------------------
    character(len=*), parameter         :: rname = mname//', Import_OH_Spivakovsky'

    ! --- local -------------------------------
    integer                                  :: nc_id, nc_gid
    real(4), dimension(:,:,:,:), allocatable :: dummy
    real, dimension(:,:,:,:), allocatable    :: field_in, field_in_lm ! field_in_lm is vertically regridded to our lm definition
    real, allocatable                        :: field_out(:,:), gph_sum(:,:)
    type(TllGridInfo)                        :: lli_in
    type(TLevelInfo)                         :: levi_in
    integer                                  :: region, imon, ilev, levs_clumped
    real, allocatable, target                :: monthly_gph(:,:,:,:)
    real, pointer                            :: gph(:,:,:)
    ! real, parameter                          :: c = xm_air/(Rgas*T0) ! inv. scale height
    character(len=MAX_FILENAME_LEN)          :: fname, gph_dir
    integer, allocatable                     :: layer_clump(:)

    do region = 1, nregions
        if (allocated(OH_3d(region)%d4)) deallocate(OH_3d(region)%d4)
    end do

    status = 0

    call ReadRc(rcF, 'oh.gph.inputdir', gph_dir, status)
    IF_NOTOK_RETURN(status=1)

    ! read in the monthly average gph, needed to regrid 60-layer OH onto other level definitions
    do imon = 1, 12
        write(fname, '(a, "/gph_2000", i2.2, ".nc")') trim(gph_dir), imon
        nc_id = nc_open(fname, 'r', status)
        IF_NOTOK_RETURN(status=1)
        nc_gid = nc_get_group(nc_id, 'glb100x100', status)
        IF_NOTOK_RETURN(status=1)
        field_in = nc_read_var(nc_gid, 'gph', status) ! lon x lat x lev x time (1)
        IF_NOTOK_RETURN(status=1)
        call nc_close(nc_id)
        if (lme /= size(field_in,3)-1) then
            write(gol, '(a, " : This routine expects geopotential height definitions on ", i3, " boundaries, but ", a, " has ", i3)') &
               rname, lme+1, trim(fname), size(field_in,3) ; call goErr
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if
        if (.not. allocated(monthly_gph)) allocate(monthly_gph(size(field_in,1), size(field_in,2), size(field_in, 3)-1, 12)) ! monthly_gph is actually the gph thickness in meters
        monthly_gph(:,:,:,imon) = field_in(:,:,2:lme+1,1) - field_in(:,:,1:lme,1)
        deallocate(field_in)
    end do

    call ReadRc( rcF, 'spivakovsky.oh.file', fname, status )
    IF_ERROR_RETURN(status=1) ! HORRIBLE HACK

    ! write(fname, '(a,"/OH_troposphere-Spivakovsky-2000-ml60-glb100x100.nc")') trim(oh_input_dir)
    write(gol, '("OH filename = ", a)') trim(fname) ; call goPr

    ! read OH field file
    nc_id = nc_open(fname, 'r', status)
    IF_NOTOK_RETURN(status=1)
    dummy = nc_read_var(nc_id, 'field', status)
    IF_NOTOK_RETURN(status=1)
    call nc_close(nc_id)
    allocate(field_in(DIMS4D(dummy)))
    field_in = dummy
    deallocate(dummy)

    ! Spivakovsky's OH field is in molec/cm^3 over 60 layers. To calculate the average concentration over whatever the
    ! current number of layers is, we need to bin OH first into those layers.
    if (lme /= size(field_in, 3)) then
        write(gol, '(a, " : This routine can only bin vertically if the input OH field has ", i3, " layers")') rname, lme ; call goErr
        write(gol, '(a, " : Instead, the input OH field has ", i3, " layers")') rname, size(field_in, 3) ; call goErr
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if
    if (size(field_in,4) /= 12) then
        write(gol, '(a, " : Is only coded to read in monthly OH fields")') rname ; call goErr
        write(gol, '(a, " : Instead, the input field has ", i3, " time steps")') rname, size(field_in,4) ; call goErr
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    ! echlevs contains the indices of the 60 layer definition that correspond to the lower resolution grid. E.g., for ml60/tropo25,
    ! echlevs(0) = 60, echlevs(1) = 58, echlevs(2) = 56, ... echlevs(25) = 0. The only hitch is that the numbers on the right hand
    ! side, which refer to ECMWF coordinates, are reversed, such that 60 refers to the ground and 0 refers to the top.
    allocate(layer_clump(lm(1)))
    do ilev = 1, lm(1)
        layer_clump(ilev) = echlevs(ilev-1) - echlevs(ilev)
    end do

    allocate(field_in_lm(size(field_in,1), size(field_in,2), lm(1), 12)) ! lon x lat x alt x time
    allocate(gph_sum(size(field_in,1), size(field_in,2))) ! lon x lat
    do imon = 1, 12
        gph => monthly_gph(:,:,:,imon)
        levs_clumped = 0
        do ilev = 1, lm(1)
            gph_sum = sum(gph(:,:,levs_clumped+1:levs_clumped+layer_clump(ilev)), dim=3) ! total gph thickness
            field_in_lm(:,:,ilev,imon) = sum(field_in(:,:,levs_clumped+1:levs_clumped+layer_clump(ilev),imon) * gph(:,:,levs_clumped+1:levs_clumped+layer_clump(ilev)), dim=3) / gph_sum
            levs_clumped = levs_clumped + layer_clump(ilev)
        end do
        nullify(gph)
    end do
    deallocate(gph_sum, layer_clump, field_in)

    ! Now regrid to each region's lat/lon grid, using area-averaged gridding
    ! create lateral coordinates for OH field
    call Init(lli_in, -179.5 , 1., 360, -89.5, 1., 180, status)
    IF_NOTOK_RETURN(status=1)
    ! call FillGrid( lli , 'n', field_ll(:,:), lliX, 'n', fieldX(:,:), 'area-aver', status )
    ! lli is the output grid, field_ll is the output field, lliX is the input grid, fieldX is the input field
    do region = 1, nregions
        allocate(OH_3d(region)%d4(1:im(region), 1:jm(region), lm(region), 12))
        allocate(field_out(im(region), jm(region)))
        do imon = 1, 12
            do ilev = 1, lm(region)
                call FillGrid(lli(region), 'n', field_out, lli_in, 'n', field_in_lm(:,:,ilev,imon), 'area-aver', status)
                IF_NOTOK_RETURN(status=1)
                OH_3d(region)%d4(:,:,ilev,imon) = field_out
            end do
        end do
        deallocate(field_out)
    end do
    deallocate(field_in_lm)
    ! call Init(levi_in, 'tm60', status)
    ! IF_NOTOK_RETURN(status=1)
    ! do region=1, nregions
    !     allocate(field_out(im(region), jm(region), lm(region)))
    !     allocate(OH_3d(region)%d4(isr(region):ier(region),jsr(region):jer(region), lm(region), size(field_in, 4)))
    !     do imon=1, 12
    !         call Fill3D(lli(region), levi, 'n', pclim_dat(region)%data(:,:,1), field_out, lli_in, levi_in, field_in(:,:,:,imon), 'mass-aver', status)
    !         IF_NOTOK_RETURN(status=1)
    !         OH_3d(region)%d4(:,:,:,imon) = field_out(:,:,:)
    !     end do
    ! end do
    ! deallocate(field_in,field_out)

    write(gol, '(a, " : done")') rname ; call goPr

    status = 0

end subroutine Import_OH_Spivakovsky

subroutine Read_trop_Cl_Wang(status)

    ! --- modules ------------------------------
    use dims,           only : isr, ier, jsr, jer
    use Go,             only : ReadRc
    use global_data,    only : rcF
    use binas,          only : xm_air, Avog
    use meteodata,      only : pclim_dat
    use file_netcdf

    ! --- in/out ----------------------------------------------
    integer, intent(out)    :: status

    ! --- const ------------------------------
    character(len=*), parameter      :: rname = mname//'/Read_trop_Cl_Wang'

    !--- local ------------------------------------------------
    character(len=256)      :: cl_file_name
    integer                 :: nc_id, num_lat, num_lon, num_lay, num_mon, region
    integer                 :: ilon, imon, ilay, ilat
    real(4), allocatable    :: cl_mf_file(:,:,:,:), airden_file(:,:,:,:)
    real, allocatable       :: cl_dens(:,:,:,:), lat_in(:), lon_in(:), at(:), bt(:)
    real, allocatable       :: cl_trop_interim(:,:,:,:), temp(:,:,:,:), dummy_1d(:)
    ! real                    :: dlon_in

    write(gol, '(a, " : Entering")') rname ; call goPr

    call ReadRc( rcF, 'trop.cl.filename', cl_file_name, status)
    IF_NOTOK_RETURN(status=1)

    nc_id = nc_open(cl_file_name, 'r', status)
    IF_NOTOK_RETURN(status=1)

    num_lat =  nc_get_dim(nc_id, 'lat', status) ! 46, latitude centers
    IF_NOTOK_RETURN(status=1)
    num_lon =  nc_get_dim(nc_id, 'lon', status) ! 72, longitude centers
    IF_NOTOK_RETURN(status=1)
    num_lay = nc_get_dim(nc_id, 'lev', status) ! 72 layers
    IF_NOTOK_RETURN(status=1)
    num_mon = nc_get_dim(nc_id, 'time', status) ! 12 months
    IF_NOTOK_RETURN(status=1)

    cl_mf_file = nc_read_var(nc_id, 'SpeciesConc_Cl') ! mol/mol
    airden_file = nc_read_var(nc_id, 'Met_AIRDEN') ! kg/m^3
    lat_in = nc_read_var(nc_id, 'lat')
    lon_in = nc_read_var(nc_id, 'lon')
    at = nc_read_var(nc_id, 'hyai') ! hPa
    bt = nc_read_var(nc_id, 'hybi')
    at = 100.0 * at ! Pa, from surface to TOA

    ! calculate Cl density in molec/cm^3
    airden_file = airden_file / xm_air ! mol/m^3
    allocate(cl_dens(DIMS4D(cl_mf_file)))
    cl_dens = cl_mf_file * airden_file ! mol Cl/m^3
    cl_dens = Avog * cl_dens * 1.0E-6 ! molec Cl/cm^3, lon x lat x lay x time

    deallocate(airden_file, cl_mf_file)

    call nc_close(nc_id)

    ! Now fill cl_trop and pl_trop for each region
    do region = 1, nregions
        allocate(cl_trop_interim(im(region),jm(region),num_lay,num_mon), temp(num_lon,jm(region),num_lay,num_mon))

        ! interpolate to model latitude
        allocate(dummy_1d(jm(region)))
        do imon = 1, num_mon
            do ilon = 1, num_lon
                do ilay = 1, num_lay
                    call interpolate_lat(lat_in, cl_dens(ilon,:,ilay,imon), lli(region)%lat_deg, dummy_1d, status)
                    IF_NOTOK_RETURN(status=1)
                    temp(ilon,:,ilay,imon) = dummy_1d(:)
                end do
            end do
        end do  ! time loop over months
        deallocate(dummy_1d)

        ! interpolate to model longitude
        allocate(dummy_1d(im(region)))
        ! dlon_in=360./size(lon_in)
        do imon = 1, num_mon
            do ilat = 1, jm(region)
                do ilay = 1, num_lay
                    call interpolate_lon(lon_in, temp(:,ilat,ilay,imon), lli(region)%lon_deg, dummy_1d, .true., status)
                    IF_NOTOK_RETURN(status=1)
                    cl_trop_interim(:,ilat,ilay,imon) = dummy_1d(:)
                end do
            end do
        end do ! time loop over months
        deallocate(dummy_1d)

        allocate(cl_trop(region)%d4(isr(region):ier(region), jsr(region):jer(region), num_lay, num_mon))
        cl_trop(region)%d4 = cl_trop_interim

        allocate(pl_trop(region)%d4(isr(region):ier(region), jsr(region):jer(region), num_lay, num_mon)) ! bottom edge pressures in Pa
        do imon = 1, num_mon
            do ilay = 1, num_lay
                pl_trop(region)%d4(:,:,ilay,imon) = at(ilay) + bt(ilay) * pclim_dat(region)%data(:,:,1)
            end do
        end do

        deallocate(cl_trop_interim, temp)

        ! ! debug
        ! do ilay = 1, num_lay
        !     write(*,'("In region ", i1, ", level ", i3, ", average pressure is ", f10.2, " Pa and average Cl concentration is ", es10.4, " molec/cm^3")') &
        !     region, ilay, sum(pl_trop(region)%d4(:,:,ilay,:))/(im(region)*jm(region)*num_mon), sum(cl_trop(region)%d4(:,:,ilay,:))/(im(region)*jm(region)*num_mon)
        ! end do
        ! ! end debug
    end do

    deallocate(lat_in, lon_in, at, bt)

    write(gol, '(a, " : Done")') rname ; call goPr

    status = 0

end subroutine Read_trop_Cl_Wang

subroutine Read_trop_Cl_Hossaini(status)

   ! --- modules ------------------------------

    ! The following is needed for now to allocate the CH4_OH_loss_rate (etc.)  structure
    use dims,           only : isr, ier, jsr, jer
    use file_netcdf
    use Go,             only : ReadRc
    use global_data,    only : rcF
    use binas,          only : Avog, Rgas

    ! --- in/out ----------------------------------------------

    integer, intent(out)    :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'/Read_trop_Cl_Hossaini'

    !--- local ------------------------------------------------

    integer                 :: region, nc_id, num_lat, num_lev, num_mon, num_lon, ilev,it,k,ilat,ilon
    character(len=256)      :: cl_file_name
    real, allocatable       :: Cl_mm(:,:,:,:),p_mm(:,:,:,:),t_mm(:,:,:,:),pl_mm(:,:,:,:)
    real(4), allocatable    :: Cl_file(:,:,:,:), p_file(:,:,:,:), t_file(:,:,:,:), pl_file(:,:,:,:)
    real, allocatable       :: cltrop(:,:,:,:),temp(:,:,:,:),pltrop(:,:,:,:)
    real(4), allocatable    :: lat_in_r4(:), lon_in_r4(:)
    real, allocatable       :: dummy_1d(:), lat_in(:), lon_in(:)
    ! real, parameter     :: n_avo=6.022E26     !kmol-1
    ! real, parameter     :: Ra=8314.           !J/(kmol*K)
    ! real                    :: dlon_in
    logical                 :: apply_trop_cl_sink

    write(gol, '(a, " : Entering")') rname ; call goPr

    call ReadRc( rcF, 'trop.cl.filename', cl_file_name, status)
    IF_NOTOK_RETURN(status=1)

    nc_id = nc_open(cl_file_name, 'r', status)
    IF_NOTOK_RETURN(status=1)
    num_lat =  nc_get_dim(nc_id, 'lat', status) ! 64
    IF_NOTOK_RETURN(status=1)
    num_lon =  nc_get_dim(nc_id, 'lon', status) ! 128
    IF_NOTOK_RETURN(status=1)
    num_lev =  nc_get_dim(nc_id, 'niv', status) ! 31
    IF_NOTOK_RETURN(status=1)
    num_mon =  nc_get_dim(nc_id, 'time', status) ! 12, monthly
    IF_NOTOK_RETURN(status=1)

    Cl_file = nc_read_var(nc_id, 'CL_mm')
    p_file = nc_read_var(nc_id,'p_mm')
    t_file = nc_read_var(nc_id,'te_mm')
    pl_file = nc_read_var(nc_id,'pl_mm')

    allocate(Cl_mm(DIMS4D(Cl_file)), p_mm(DIMS4D(p_file)), t_mm(DIMS4D(t_file)), pl_mm(DIMS4D(pl_file)))
    Cl_mm = Cl_file
    p_mm = p_file
    t_mm = t_file
    pl_mm = pl_file
    deallocate(Cl_file, p_file, t_file, pl_file)

    !   convert to number density (cl atoms/cm-3)
    ! Cl_mm = (1.E-9*1.E-6*p_mm*n_avo/(Ra*t_mm))*Cl_mm
    ! n_avo = 1000 * Avog
    ! Ra = 1000 * Rgas
    ! => n_avo/Ra = Avog/Rgas
    Cl_mm         = (1.0E-9 * Cl_mm) * (p_mm/t_mm) * (Avog/Rgas) * 1.0E-6
    ! molec/cm^3 = (ppb to molefrac) * (Pa/K) * (NA/R) * (molec/m^3 to molec/cm^3)

    lat_in_r4 = nc_read_var(nc_id, 'lat')
    allocate(lat_in(num_lat))
    lat_in = lat_in_r4
    deallocate(lat_in_r4)

    lon_in_r4 = nc_read_var(nc_id, 'lon')
    allocate(lon_in(num_lon))
    lon_in = lon_in_r4
    deallocate(lon_in_r4)

    where(lon_in > 180.0) lon_in=lon_in-360.0

    call nc_close(nc_id)

    do region=1,nregions
        allocate( cltrop(im(region),jm(region),num_lev,num_mon), temp(num_lon,jm(region),num_lev,num_mon) )

        ! interpolate to model latitude
        allocate(dummy_1d(jm(region)))
        do it = 1, num_mon
            do ilon = 1,num_lon
                do ilev = 1, num_lev
                    call interpolate_lat(lat_in, Cl_mm(ilon,:,ilev,it), lli(region)%lat_deg, dummy_1d, status)
                    IF_NOTOK_RETURN(status=1)
                    temp(ilon,:,ilev,it) = dummy_1d(:)
                end do
            end do
        end do  ! time loop over it
        deallocate(dummy_1d)

        ! interpolate to model longitude
        allocate(dummy_1d(im(region)))
        ! dlon_in=360./size(lon_in)
        do it = 1, num_mon
            do ilat = 1,jm(region)
                do ilev = 1, num_lev
                    call interpolate_lon(lon_in, temp(:,ilat,ilev,it), lli(region)%lon_deg, dummy_1d, .true., status)
                    IF_NOTOK_RETURN(status=1)
                    cltrop(:,ilat,ilev,it) = dummy_1d(:)
                end do
            end do
        end do ! time loop over it
        deallocate(dummy_1d)

        ! need to read in 3d pressure array (half level) as well
        allocate(pltrop(im(region),jm(region),num_lev,num_mon))

        ! interpolate to model latitude
        allocate(dummy_1d(jm(region)))
        do it = 1, num_mon
            do ilon = 1,num_lon
                do ilev = 1, num_lev
                    call interpolate_lat(lat_in, pl_mm(ilon,:,ilev,it), lli(region)%lat_deg, dummy_1d, status)
                    IF_NOTOK_RETURN(status=1)
                    temp(ilon,:,ilev,it) = dummy_1d(:)
                end do
            end do
        end do ! time loop over it
        deallocate(dummy_1d)

        ! interpolate to model longitude
        allocate(dummy_1d(im(region)))
        do it = 1, num_mon
            do ilat = 1,jm(region)
                do ilev = 1, num_lev
                    call interpolate_lon(lon_in, temp(:,ilat,ilev,it), lli(region)%lon_deg, dummy_1d, .true., status)
                    IF_NOTOK_RETURN(status=1)
                    pltrop(:,ilat,ilev,it) = dummy_1d(:)
                end do
            end do
        end do ! time loop over it
        deallocate(dummy_1d)

        allocate(Cl_TROP(region)%d4(isr(region):ier(region), jsr(region):jer(region), num_lev, num_mon))
        Cl_TROP(region)%d4 = cltrop(:, :, num_lev:1:-1, :) ! switch to ground -> TOA
        allocate(pl_TROP(region)%d4(isr(region):ier(region), jsr(region):jer(region), num_lev, num_mon))
        pl_TROP(region)%d4 = pltrop(:, :, num_lev:1:-1, :) ! switch to ground -> TOA

        deallocate(cltrop, temp, pltrop)

        ! ! debug
        ! do ilev = 1, num_lev
        !     write(*,'("In region ", i1, ", level ", i3, ", average pressure is ", f10.2, " Pa and average Cl concentration is ", es10.4, " molec/cm^3")') &
        !     region, ilev, sum(pl_trop(region)%d4(:,:,ilev,:))/(im(region)*jm(region)*num_mon), sum(cl_trop(region)%d4(:,:,ilev,:))/(im(region)*jm(region)*num_mon)
        ! end do
        ! ! end debug
    end do

    deallocate(Cl_mm, p_mm, t_mm, pl_mm, lat_in, lon_in)

    write(gol, '(a, " : Done")') rname ; call goPr

    status = 0

end subroutine Read_trop_Cl_Hossaini

! subroutine write_CH4_loss_rate(year, month, day, status)

!     ! Write out the CH4 loss rate as computed by the chemistry module

!     ! --- modules ------------------------------

!     use global_data,    only : rcF
!     use Go,             only : ReadRc
!     use misctools,      only : check_dir
!     use file_netcdf
!     use netcdf,         only : nf90_put_att, NF90_NOERR, NF90_GLOBAL
!     use dims,           only : nregions, region_name, isr, ier, jsr, jer, lm, nsec_read
!     ! The following two only needed for producing nicely formatted output
!     use datetime,       only : tstamp
!     use dims,           only : itau, kmain

!     ! --- in/out ----------------------------------------------

!     integer, intent(in)     :: year, month, day
!     integer, intent(out)    :: status

!     ! --- const ------------------------------

!     character(len=*), parameter      :: rname = mname//'/write_CH4_loss_rate'

!     !--- local ------------------------------------------------

!     integer     :: region, nc_id, grp_id, n_time, io_status, nstep
!     character(len=256)  :: write_string, input_dir, oh_loss_file_name

!     nstep = nsec_read

!     call ReadRc( rcF, 'my.run.dir', input_dir, status)
!     IF_NOTOK_RETURN(status=1)

!     write(oh_loss_file_name, '(a,"/CH4_loss/OH_choice_",i2.2,"/",i4.4,"/CH4_loss_rate_",i4.4,2i2.2,".nc4")') &
!         trim(input_dir), OH_choice, year, year, month, day

!     ! How many fields per day?
!     n_time = 86400/nstep

!     call check_dir(oh_loss_file_name)
!     nc_id = nc_open(oh_loss_file_name, 'c', status)
!     IF_NOTOK_RETURN(status=1)
!     io_status = nf90_put_att(nc_id, NF90_GLOBAL, 'OH_choice', OH_choice) ; CHECK_NCSTAT(io_status)

!     do region = 1, nregions
!         grp_id = nc_create_group(nc_id, region_name(region))
!         call nc_create_dim(grp_id, 'nlon', ier(region)-isr(region)+1)
!         call nc_create_dim(grp_id, 'nlat', jer(region)-jsr(region)+1)
!         call nc_create_dim(grp_id, 'nlay', lm(region))
!         call nc_create_dim(grp_id, 'ntim', n_time)
!         call nc_dump_var(grp_id, 'CH4_loss', (/'ntim','nlon','nlat','nlay'/), CH4_OH_loss_rate(region)%d3, (/'unit'/), (/'per second'/))
!         deallocate(CH4_OH_loss_rate(region)%d3)
!     end do
!     call nc_close(nc_id)

!     write(write_string, '(a, " : wrote out OH loss rate for ", i4.4, "-", i2.2, "-", i2.2)') rname, year, month, day
!     call tstamp(kmain, itau, trim(write_string))

!     status = 0

! end subroutine write_CH4_loss_rate

subroutine interpolate_lat(lats_in, vals_in, lats_out, vals_out, status)
    ! This routine interpolates values vals_out at coordinates lats_out from dataset vals_in with coordinates lats_in
    use sorting,    only : argsort

    real, dimension(:), intent(in)              :: lats_in, vals_in, lats_out
    real, dimension(:), intent(out)             :: vals_out
    integer, intent(out)                        :: status
    real, dimension(:), allocatable             :: lats_in_copy,vals_in_copy
    integer                                     :: i, j
    real                                        :: s1, s2
    integer, allocatable                        :: input_sort_order(:)
    logical, allocatable                        :: filled(:)
    character(len=*), parameter                 :: rname = mname//'/interpolate_lat'

    ! sort input in ascending order of latitude
    allocate(input_sort_order(size(lats_in)))
    input_sort_order = argsort(lats_in)
    allocate(lats_in_copy(size(lats_in)), vals_in_copy(size(vals_in)))
    do i = 1, size(lats_in)
        lats_in_copy(i) = lats_in(input_sort_order(i))
        vals_in_copy(i) = vals_in(input_sort_order(i))
    end do
    deallocate(input_sort_order)

    ! lats_temp=lats_in
    ! vals_temp=vals_in
    ! if (lats_in(size(lats_in)) .lt. lats_in(1)) then
    !     i=1
    !     do ilat = size(lats_in),1,-1
    !     lats_temp(ilat)=lats_in(i)
    !     vals_temp(ilat)=vals_in(i)
    !     i=i+1
    !     enddo
    ! endif
    ! lats_in_copy=lats_temp ! lats_in_copy and vals_in_copy now have lats_in and vals_in, properly sorted (if needed) from south to north
    ! vals_in_copy=vals_temp

    ! keep track of output indices that have been filled
    allocate(filled(size(lats_out)))
    filled = .false.

    ! set values for lats outside range of lats_in
    where(lats_out < lats_in_copy(1))
        vals_out = vals_in_copy(1)
        filled = .true.
    end where
    where(lats_out > lats_in_copy(size(lats_in)))
        vals_out = vals_in_copy(size(vals_in))
        filled = .true.
    end where

    do i = 1, size(lats_out)
        ! find the two values of lats_in that bracket lats_out(i)
        do j = 1, size(lats_in_copy)-1
            if (lats_in_copy(j+1) .ge. lats_out(i) .and. lats_in_copy(j) .le. lats_out(i)) then
                ! lats_in_copy(j) and lats_in_copy(j+1) bracket lats_out(i)
                s1 = lats_in_copy(j+1) - lats_out(i)
                s2 = lats_out(i) - lats_in_copy(j)
                vals_out(i) = (vals_in_copy(j)*s1 + vals_in_copy(j+1)*s2)/(s1+s2)
                ! vals_out(i) = (vals_in_copy(ilatin)*(lats_in_copy(ilatin+1)-lats_out(i))+vals_in_copy(ilatin+1)*(lats_out(i)-lats_in_copy(ilatin)))/(lats_in_copy(ilatin+1)-lats_in_copy(ilatin))
                filled(i) = .true.
            end if
        end do
    end do

    if (.not. all(filled)) then
        write(gol,'("Not all output latitudes filled in")') ; call goErr
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    deallocate(lats_in_copy,vals_in_copy, filled)

    status = 0

end subroutine interpolate_lat

subroutine interpolate_lon(lons_in, vals_in, lons_out, vals_out, input_cyclic, status)
    ! This routine interpolates values vals_out at coordinates lons_out from dataset vals_in with coordinates lons_in
    use sorting,    only : argsort

    real, dimension(:), intent(in)                :: lons_in, vals_in, lons_out
    ! real, intent(in)                              :: dlon_in
    logical, intent(in)                         :: input_cyclic
    real, dimension(:), intent(out)               :: vals_out
    integer, intent(out)                        :: status
    integer                                     :: i, j, j1, j2
    real                                        :: s1, s2
    integer, allocatable                          :: input_sort_order(:)
    logical, allocatable                        :: filled(:)
    ! real, dimension(:), allocatable               :: lons_temp,lons_in_copy,vals_temp,vals_in_copy
    real, allocatable                           :: lons_in_temp(:), lons_out_temp(:), lons_in_copy(:), vals_in_copy(:)
    character(len=*), parameter                   :: rname = mname//'/interpolate_lon'

    ! first, convert the input longitudes to all positive
    allocate(lons_in_temp(size(lons_in)))
    lons_in_temp = lons_in
    where(lons_in < 0.0) lons_in_temp = lons_in + 360.0

    ! now sort in ascending order
    allocate(input_sort_order(size(lons_in)))
    input_sort_order = argsort(lons_in_temp)
    allocate(lons_in_copy(size(lons_in)), vals_in_copy(size(vals_in)))
    do i = 1, size(lons_in)
        lons_in_copy(i) = lons_in_temp(input_sort_order(i))
        vals_in_copy(i) = vals_in(input_sort_order(i))
    end do
    deallocate(input_sort_order, lons_in_temp)

    ! convert the output longitudes to all positive as well
    allocate(lons_out_temp(size(lons_out)))
    lons_out_temp = lons_out
    where(lons_out < 0.0) lons_out_temp = lons_out + 360.0

    ! lons_temp=lons_in
    ! vals_temp=vals_in
    ! if (lons_in(1).gt.0.) then
    ! do ilon = 1, size(lons_in)/2
    !     lons_temp(ilon)=lons_in(ilon+size(lons_in)/2)
    !     vals_temp(ilon)=vals_in(ilon+size(lons_in)/2)
    ! enddo
    ! do ilon = 1, size(lons_in)/2
    !     lons_temp(ilon+size(lons_in)/2)=lons_in(ilon)
    !     vals_temp(ilon+size(lons_in)/2)=vals_in(ilon)
    ! enddo
    ! endif

    ! lons_in_copy=lons_temp
    ! vals_in_copy=vals_temp

    ! keep track of output indices that have been filled
    allocate(filled(size(lons_out)))
    filled = .false.

    ! if input is not cyclic, i.e., it's over part of the globe, then fill in lons_out outside the bound
    if (.not. input_cyclic) then
        where(lons_out_temp < lons_in_copy(1))
            vals_out = vals_in_copy(1)
            filled = .true.
        end where
        where(lons_out_temp > lons_in_copy(size(lons_in)))
            vals_out = vals_in_copy(size(vals_in))
            filled = .true.
        end where
    end if

    do i = 1, size(lons_out)
        ! find indices of lons_in_copy that bracket lons_out_temp(i)
        if (lons_out_temp(i) < lons_in_copy(1) .and. input_cyclic) then
            j1 = size(lons_in)
            j2 = 1
            s1 = lons_in_copy(j2) - lons_out_temp(i)
            s2 = lons_out_temp(i) - lons_in_copy(j1) + 360.0
            vals_out(i) = (vals_in_copy(j1)*s1 + vals_in_copy(j2)*s2)/(s1+s2)
            filled(i) = .true.
        else if (lons_out_temp(i) > lons_in_copy(size(lons_in)) .and. input_cyclic) then
            j1 = size(lons_in)
            j2 = 1
            s1 = lons_in_copy(j2) - lons_out_temp(i) + 360.0
            s2 = lons_out_temp(i) - lons_in_copy(j1)
            vals_out(i) = (vals_in_copy(j1)*s1 + vals_in_copy(j2)*s2)/(s1+s2)
            filled(i) = .true.
        else
            do j = 1, size(lons_in)-1
                if (lons_in_copy(j) .le. lons_out_temp(i) .and. lons_in_copy(j+1) .ge. lons_out_temp(i)) then
                    s1 = lons_in_copy(j+1) - lons_out_temp(i)
                    s2 = lons_out_temp(i) - lons_in_copy(j)
                    vals_out(i) = (vals_in_copy(j)*s1 + vals_in_copy(j+1)*s2)/(s1+s2)
                    filled(i) = .true.
                end if
            end do
        end if
    end do

    if (.not. all(filled)) then
        write(gol,'("Not all output longitudes filled in")') ; call goErr
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    deallocate(lons_out_temp, lons_in_copy, vals_in_copy, filled)

    status = 0

    ! do ilon = 1, size(lons_out)
    !     do ilonin = 1, size(lons_in)-1

    ! ! dateline issue
    !         if (lons_out(ilon).le.lons_in_copy(1)) then
    !             vals_out(ilon) = (vals_in_copy(size(lons_in))*(lons_in_copy(1)-lons_out(ilon))+vals_in_copy(1)*(lons_out(ilon)-(lons_in_copy(1)-dlon_in)))/dlon_in
    !         endif
    !         if (lons_out(ilon).ge.lons_in_copy(size(lons_in_copy))) then
    !             vals_out(ilon) = (vals_in_copy(size(lons_in))*(lons_in_copy(size(lons_in))+dlon_in-lons_out(ilon))+vals_in_copy(1)*(lons_out(ilon)-lons_in_copy(size(lons_in))))/dlon_in
    !         endif

    !         if (lons_in_copy(ilonin+1) .ge. lons_out(ilon) .and. lons_in_copy(ilonin) .le. lons_out(ilon)) then
    !             vals_out(ilon) = (vals_in_copy(ilonin)*(lons_in_copy(ilonin+1)-lons_out(ilon))+vals_in_copy(ilonin+1)*(lons_out(ilon)-lons_in_copy(ilonin)))/dlon_in
    !         endif
    !     enddo
    ! enddo

end subroutine interpolate_lon


end module read_OH_field

!### macro's ###################################################################
!
#define TRACEBACK write (gol,'("in ",a," (",a,", line",i5,")")') rname, __FILE__, __LINE__; call goErr
#define IF_NOTOK_RETURN(action) if (status/=0) then; TRACEBACK; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; TRACEBACK; action; return; end if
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
public :: read_CH4_loss_rate, write_CH4_loss_rate, CH4_OH_loss_rate, CH4_Cl_loss_rate, CH4_OD_loss_rate, CH4_press,OH_3d, Cl_TROP, pl_TROP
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
    use Go,             only : ReadRc
    ! The following two only needed for producing nicely formatted output
    use datetime,       only : tstamp
    use dims,           only : itau, kmain
    ! The following is needed for now to allocate the CH4_OH_loss_rate (etc.)  structure
    use dims,           only : nsec_read, isr, ier, jsr, jer, lm, region_name
    use file_netcdf
    use netcdf,         only : nf90_get_att, NF90_NOERR, NF90_GLOBAL

    ! --- in/out ----------------------------------------------

    integer, intent(in)     :: year, month, day
    integer, intent(out)    :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'/read_CH4_loss_rate'

    !--- local ------------------------------------------------

    integer     :: region, nc_id, dim_lat, dim_lev, dim_mon, dim_lon, ilev,it,k
    character(len=256)  :: write_string, ch4loss_input_dir, oh_loss_file_name,cl_loss_file_name,od_loss_file_name,cltrop_file_name
    real(4), allocatable   :: dummy_3d_in(:,:,:),lat_in_in(:)
    real, allocatable   :: dummy_3d(:,:,:),dummy_3d2(:,:,:),lat_in(:)
    real, allocatable   :: oh_loss(:,:,:),cl_loss(:,:,:),od_loss(:,:,:),press_loss(:,:,:)!,cltrop(:,:,:,:),temp(:,:,:,:),pltrop(:,:,:,:)
    real, allocatable   :: dummy_1d(:),dummy2_1d(:)
    real                :: glats(32),glons(128)

!data lats /
!     +   87.8638,  85.0965,  82.3129,  79.5256,  76.7369,  73.9475,
!     +   71.1577,  68.3678,  65.5776,  62.7873,  59.9970,  57.2066,
!     +   54.4162,  51.6257,  48.8352,  46.0447,  43.2542,  40.4636,
!     +   37.6731,  34.8825,  32.0919,  29.3014,  26.5108,  23.7202,
!     +   20.9296,  18.1390,  15.3484,  12.5578,   9.7671,   6.9765,
!     +    4.1859,   1.3953 /


    !--- begin ------------------------------------------------

!    nstep = nsec_read ! How often will the pressure and gph fields vary?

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
    write(gol, '("Stratospheric OH loss from ", a)') trim(oh_loss_file_name) ; call goPr
    write(gol, '("Stratospheric Cl loss from ", a)') trim(cl_loss_file_name) ; call goPr
    write(gol, '("Stratospheric O1D loss from ", a)') trim(od_loss_file_name) ; call goPr

    if (oh_loss_from_file) then
    do region=1,nregions
        nc_id = nc_open(oh_loss_file_name, 'r', status)
        IF_NOTOK_RETURN(status=1)

        dim_lat =  nc_get_dim(nc_id, 'lat', status)
        IF_NOTOK_RETURN(status=1)
        dim_lev =  nc_get_dim(nc_id, 'level', status)
        IF_NOTOK_RETURN(status=1)
        dim_mon =  nc_get_dim(nc_id, 'month', status)
        IF_NOTOK_RETURN(status=1)
!        print *,'dims=',dim_mon,dim_lev,dim_lat
        dummy_3d_in = nc_read_var(nc_id, 'Lrate')
        lat_in_in = nc_read_var(nc_id, 'lat')
        dummy_3d = dummy_3d_in
        lat_in = lat_in_in
        allocate(oh_loss(jm(region),dim_lev,dim_mon))
        allocate(press_loss(jm(region),dim_lev,dim_mon))
        allocate(dummy_1d(jm(region)))
!        call interp_loss(dummy_3d,oh_loss,lat_in,dim_mon,dim_lev,dim_lat)
! interpolate to model latitude
        do it = 1, dim_mon
        do ilev = 1, dim_lev
         call interpolate_lat(lat_in, dummy_3d(:,ilev,it), &
                                       lli(region)%lat_deg, dummy_1d)
         oh_loss(:,ilev,it)=dummy_1d(:)
        enddo
        enddo

        dummy_3d_in = nc_read_var(nc_id, 'pressure')
        dummy_3d = dummy_3d_in
!        call interp_loss(dummy_3d,press_loss,lat_in,dim_mon,dim_lev,dim_lat)
! interpolate to model latitude
        do it = 1, dim_mon
        do ilev = 1, dim_lev
         call interpolate_lat(lat_in, dummy_3d(:,ilev,it), &
                                       lli(region)%lat_deg, dummy_1d)
         press_loss(:,ilev,it)=dummy_1d(:)
        enddo
        enddo    ! time loop over it

        allocate(CH4_OH_loss_rate(region)%d3(jsr(region):jer(region), dim_lev, dim_mon))
        allocate(CH4_press(region)%d3(jsr(region):jer(region), dim_lev, dim_mon))
        CH4_OH_loss_rate(region)%d3 = oh_loss
        CH4_press(region)%d3 = press_loss
        call nc_close(nc_id)
        write(write_string, '(a, " : read in OH loss rate ")') rname
        call tstamp(kmain, itau, trim(write_string))
!    else
!        could read in actual OH, Cl or O1D here....
!        do region = 1, nregions
!            allocate(CH4_OH_loss_rate(region)%d4(86400/nstep, isr(region):ier(region), jsr(region):jer(region), lm(region)))
!            CH4_OH_loss_rate(region)%d4 = 0.0
!        end do
!        write(write_string, '(a, " : OH loss rate to be calculated online for ", i4.4, "-", i2.2, "-", i2.2)') rname, year, month, day
!        call tstamp(kmain, itau, trim(write_string))
    enddo
    end if
    status = 0

    if (cl_loss_from_file) then
    do region=1,nregions
        nc_id = nc_open(cl_loss_file_name, 'r', status)
        IF_NOTOK_RETURN(status=1)
        dim_lat =  nc_get_dim(nc_id, 'lat', status)
        IF_NOTOK_RETURN(status=1)
        dim_lev =  nc_get_dim(nc_id, 'level', status)
        IF_NOTOK_RETURN(status=1)
        dim_mon =  nc_get_dim(nc_id, 'month', status)
        IF_NOTOK_RETURN(status=1)
!        print *,'dims=',dim_mon,dim_lev,dim_lat
        dummy_3d_in = nc_read_var(nc_id, 'Lrate')
        lat_in_in = nc_read_var(nc_id, 'lat')
        dummy_3d = dummy_3d_in
        lat_in = lat_in_in
        allocate(cl_loss(jm(region),dim_lev,dim_mon))
!        call interp_loss(dummy_3d,cl_loss,lat_in,dim_mon,dim_lev,dim_lat)
! interpolate to model latitude
        do it = 1, dim_mon
        do ilev = 1, dim_lev
         call interpolate_lat(lat_in, dummy_3d(:,ilev,it), &
                                       lli(region)%lat_deg, dummy_1d)
         cl_loss(:,ilev,it)=dummy_1d(:)
        enddo
        enddo    ! time loop over it

        allocate(CH4_Cl_loss_rate(region)%d3(jsr(region):jer(region), dim_lev, dim_mon))
        CH4_Cl_loss_rate(region)%d3 = cl_loss
        call nc_close(nc_id)
        write(write_string, '(a, " : read in Cl loss rate ")') rname
        call tstamp(kmain, itau, trim(write_string))
    enddo
    end if
    status = 0

    if (apply_trop_cl_sink) then
        ! read in tropospheric chlorine
        call Read_trop_Cl(status)
        IF_NOTOK_RETURN(status=1)
    end if

    if (od_loss_from_file) then
    do region=1,nregions
        nc_id = nc_open(od_loss_file_name, 'r', status)
        IF_NOTOK_RETURN(status=1)
        dim_lat =  nc_get_dim(nc_id, 'lat', status)
        IF_NOTOK_RETURN(status=1)
        dim_lev =  nc_get_dim(nc_id, 'level', status)
        IF_NOTOK_RETURN(status=1)
        dim_mon =  nc_get_dim(nc_id, 'month', status)
        IF_NOTOK_RETURN(status=1)
!        print *,'dims=',dim_mon,dim_lev,dim_lat
        dummy_3d_in = nc_read_var(nc_id, 'Lrate')
        lat_in_in = nc_read_var(nc_id, 'lat')
        dummy_3d = dummy_3d_in
        lat_in = lat_in_in
        allocate(od_loss(jm(region),dim_lev,dim_mon))
!        call interp_loss(dummy_3d,od_loss,lat_in,dim_mon,dim_lev,dim_lat)
! interpolate to model latitude
        do it = 1, dim_mon
        do ilev = 1, dim_lev
         call interpolate_lat(lat_in, dummy_3d(:,ilev,it), &
                                       lli(region)%lat_deg, dummy_1d)
         od_loss(:,ilev,it)=dummy_1d(:)
        enddo
        enddo    ! time loop over it

        allocate(CH4_OD_loss_rate(region)%d3(jsr(region):jer(region), dim_lev, dim_mon))
        CH4_OD_loss_rate(region)%d3 = od_loss
        call nc_close(nc_id)
        write(write_string, '(a, " : read in OD loss rate ")') rname
        call tstamp(kmain, itau, trim(write_string))
    enddo
    end if
    deallocate(dummy_3d_in)
    deallocate(dummy_3d)
    deallocate(dummy_1d)
    deallocate(lat_in_in)
    deallocate(lat_in)
    deallocate(oh_loss)
    deallocate(cl_loss)
    deallocate(od_loss)
    deallocate(press_loss)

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

    ! read in the monthly average gph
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
            write(gol, '(a, " : This routine expects geopotential height definitions on ", i3, " boundaries, not ", i3)') rname, lme+1, size(field_in,3) ; call goErr
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if
        if (.not. allocated(monthly_gph)) allocate(monthly_gph(size(field_in,1), size(field_in,2), size(field_in, 3)-1, 12)) ! monthly_gph is actually the gph thickness in meters
        monthly_gph(:,:,:,imon) = field_in(:,:,2:lme+1,1) - field_in(:,:,1:lme,1)
        deallocate(field_in)
    end do

    call ReadRc( rcF, 'spivakovsky.oh.file', fname, status )
    IF_ERROR_RETURN(status=1) ! HORRIBLE HACK

    !write(fname, '(a,"/OH_troposphere-Spivakovsky-2000-ml60-glb100x100.nc")') trim(oh_input_dir)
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

subroutine Read_trop_Cl(status)

   ! --- modules ------------------------------

    ! The following is needed for now to allocate the CH4_OH_loss_rate (etc.)  structure
    use dims,           only : nsec_read, isr, ier, jsr, jer, lm, region_name
    use file_netcdf
    use netcdf,         only : nf90_get_att, NF90_NOERR, NF90_GLOBAL
    use Go,             only : ReadRc
    use global_data,    only : rcF

    ! --- in/out ----------------------------------------------

    integer, intent(out)    :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'/Read_trop_Cl'

    !--- local ------------------------------------------------

    integer     :: region, nc_id, dim_lat, dim_lev, dim_mon, dim_lon, ilev,it,k,ilat,ilon
    character(len=256)  :: cl_input_dir, cl_file_name
    real, allocatable   :: Cl_mm(:,:,:,:),p_mm(:,:,:,:),t_mm(:,:,:,:),pl_mm(:,:,:,:)
    real, allocatable   :: cltrop(:,:,:,:),temp(:,:,:,:),pltrop(:,:,:,:)
    real, allocatable   :: dummy_1d(:)
    real                :: lat_in(64),lon_in(128)
    real, parameter     :: n_avo=6.022E26     !kmol-1
    real, parameter     :: Ra=8314.           !J/(kmol*K)
    real                :: dlon_in
    logical             :: apply_trop_cl_sink

    !write(gol, '(a, " : Entering")') rname ; call goPr

    !need to define cltrop_file_name
    call ReadRc( rcF, 'cl.inputdir', cl_input_dir, status)
    IF_NOTOK_RETURN(status=1)

    write(cl_file_name, '(a,"/fin2_glo304_t042_2008_cl_dbl.nc")') trim(cl_input_dir)

    nc_id = nc_open(cl_file_name, 'r', status)
    IF_NOTOK_RETURN(status=1)
    dim_lat =  nc_get_dim(nc_id, 'lat', status)
    IF_NOTOK_RETURN(status=1)
    dim_lon =  nc_get_dim(nc_id, 'lon', status)
    IF_NOTOK_RETURN(status=1)
    dim_lev =  nc_get_dim(nc_id, 'niv', status)
    IF_NOTOK_RETURN(status=1)
    dim_mon =  nc_get_dim(nc_id, 'time', status)
    IF_NOTOK_RETURN(status=1)

    Cl_mm = nc_read_var(nc_id, 'CL_mm')
    p_mm = nc_read_var(nc_id,'p_mm')
    t_mm = nc_read_var(nc_id,'te_mm')
    pl_mm = nc_read_var(nc_id,'pl_mm')

    !   convert to number density (cl atoms/cm-3)
    Cl_mm = (1.E-9*1.E-6*p_mm*n_avo/(Ra*t_mm))*Cl_mm

    call nc_close(nc_id)

    do ilat = 1, dim_lat
       lat_in(ilat) = 90. - (ilat-1)*(180./dim_lat) - 180./(2.*dim_lat)
    end do

    do ilon = 1, dim_lon
       lon_in(ilon) = (ilon-1)*(360./dim_lon) + 360./(2.*dim_lon)
       if (lon_in(ilon) .gt. 180) then
            lon_in(ilon)=lon_in(ilon)-360.
       end if
    end do

    do region=1,nregions
        allocate( cltrop(im(region),jm(region),dim_lev,dim_mon), temp(dim_lon,jm(region),dim_lev,dim_mon) )

        ! interpolate to model latitude
        allocate(dummy_1d(jm(region)))
        do it = 1, dim_mon
            do ilon = 1,dim_lon
                do ilev = 1, dim_lev
                    call interpolate_lat(lat_in, Cl_mm(ilon,:,ilev,it), lli(region)%lat_deg, dummy_1d)
                    temp(ilon,:,ilev,it) = dummy_1d(:)
                end do
            end do
        end do  ! time loop over it
        deallocate(dummy_1d)

        ! interpolate to model longitude
        allocate(dummy_1d(im(region)))
        dlon_in=360./size(lon_in)
        do it = 1, dim_mon
            do ilat = 1,jm(region)
                do ilev = 1, dim_lev
                    call interpolate_lon(lon_in, dlon_in, temp(:,ilat,ilev,it), lli(region)%lon_deg, dummy_1d)
                    cltrop(:,ilat,ilev,it) = dummy_1d(:)
                end do
            end do
        end do ! time loop over it
        deallocate(dummy_1d)

        ! need to read in 3d pressure array (half level) as well
        allocate(pltrop(im(region),jm(region),dim_lev,dim_mon))

        ! interpolate to model latitude
        allocate(dummy_1d(jm(region)))
        do it = 1, dim_mon
            do ilon = 1,dim_lon
                do ilev = 1, dim_lev
                    call interpolate_lat(lat_in, pl_mm(ilon,:,ilev,it), lli(region)%lat_deg, dummy_1d)
                    temp(ilon,:,ilev,it) = dummy_1d(:)
                end do
            end do
        end do ! time loop over it
        deallocate(dummy_1d)

        ! interpolate to model longitude
        allocate(dummy_1d(im(region)))
        do it = 1, dim_mon
            do ilat = 1,jm(region)
                do ilev = 1, dim_lev
                    call interpolate_lon(lon_in, dlon_in, temp(:,ilat,ilev,it), lli(region)%lon_deg, dummy_1d)
                    pltrop(:,ilat,ilev,it) = dummy_1d(:)
                end do
            end do
        end do ! time loop over it
        deallocate(dummy_1d)

        allocate(Cl_TROP(region)%d4(isr(region):ier(region), jsr(region):jer(region), dim_lev, dim_mon))
        Cl_TROP(region)%d4 = cltrop(:, :, dim_lev:1:-1, :) ! switch to ground -> TOA
        allocate(pl_TROP(region)%d4(isr(region):ier(region), jsr(region):jer(region), dim_lev, dim_mon))
        pl_TROP(region)%d4 = pltrop(:, :, dim_lev:1:-1, :) ! switch to ground -> TOA

        deallocate(cltrop, temp, pltrop)
    end do

    !write(gol, '(a, " : read in Cl TROP ")') rname ; call goPr

    deallocate(Cl_mm, p_mm, t_mm, pl_mm)

    status = 0

end subroutine Read_trop_Cl

subroutine write_CH4_loss_rate(year, month, day, status)

    ! Write out the CH4 loss rate as computed by the chemistry module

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

    character(len=*), parameter      :: rname = mname//'/write_CH4_loss_rate'

    !--- local ------------------------------------------------

    integer     :: region, nc_id, grp_id, n_time, io_status, nstep
    character(len=256)  :: write_string, input_dir, oh_loss_file_name

    nstep = nsec_read

    call ReadRc( rcF, 'my.run.dir', input_dir, status)
    IF_NOTOK_RETURN(status=1)

    write(oh_loss_file_name, '(a,"/CH4_loss/OH_choice_",i2.2,"/",i4.4,"/CH4_loss_rate_",i4.4,2i2.2,".nc4")') &
        trim(input_dir), OH_choice, year, year, month, day

    ! How many fields per day?
    n_time = 86400/nstep

    call check_dir(oh_loss_file_name)
    nc_id = nc_open(oh_loss_file_name, 'c', status)
    IF_NOTOK_RETURN(status=1)
    io_status = nf90_put_att(nc_id, NF90_GLOBAL, 'OH_choice', OH_choice) ; CHECK_NCSTAT(io_status)

    do region = 1, nregions
        grp_id = nc_create_group(nc_id, region_name(region))
        call nc_create_dim(grp_id, 'nlon', ier(region)-isr(region)+1)
        call nc_create_dim(grp_id, 'nlat', jer(region)-jsr(region)+1)
        call nc_create_dim(grp_id, 'nlay', lm(region))
        call nc_create_dim(grp_id, 'ntim', n_time)
        call nc_dump_var(grp_id, 'CH4_loss', (/'ntim','nlon','nlat','nlay'/), CH4_OH_loss_rate(region)%d3, (/'unit'/), (/'per second'/))
        deallocate(CH4_OH_loss_rate(region)%d3)
    end do
    call nc_close(nc_id)

    write(write_string, '(a, " : wrote out OH loss rate for ", i4.4, "-", i2.2, "-", i2.2)') rname, year, month, day
    call tstamp(kmain, itau, trim(write_string))

    status = 0

end subroutine write_CH4_loss_rate


subroutine interpolate_lat(lat0, val0, lat1, val1)
        ! This routine interpolates values val1 at coordinates lat1
        ! from dataset val0 with coordinates lat0
        ! assumes

        real, dimension(:), intent(in)                :: lat0, val0, lat1
        real, dimension(:), allocatable, intent(out)  :: val1
        real, dimension(:), allocatable               :: temparr,lat0_2,temparr2,val0_2
        integer                                       :: ilat, ilatin, i
        character(len=*), parameter                   :: rname = mname//', interpolate_latitude'

        allocate(val1(size(lat1)))
! set values for lats outside range of latin - assumes lat range -90 to 90 or something like that
! if latitudes do not start in SH, then need to re-order the input vector

        temparr=lat0
        temparr2=val0
        if (lat0(size(lat0)) .lt. lat0(1)) then
         i=1
         do ilat = size(lat0),1,-1
          temparr(ilat)=lat0(i)
          temparr2(ilat)=val0(i)
          i=i+1
         enddo
        endif
        lat0_2=temparr
        val0_2=temparr2
        do ilat = 1, size(lat1)
                if (lat1(ilat) .le. lat0_2(1)) then
                   val1(ilat) = val0_2(1)
                endif
                if (lat1(ilat) .ge. lat0_2(size(val0))) then
                   val1(ilat) = val0_2(size(val0))
                endif
        enddo
        do ilat = 1, size(lat1)
            do ilatin = 1, size(lat0_2)-1
                if (lat0_2(ilatin+1) .ge. lat1(ilat) .and. lat0_2(ilatin) .le. lat1(ilat)) then
                    val1(ilat) = (val0_2(ilatin)*(lat0_2(ilatin+1)-lat1(ilat))+val0_2(ilatin+1)*(lat1(ilat)-lat0_2(ilatin)))/(lat0_2(ilatin+1)-lat0_2(ilatin))
                endif
            enddo
        enddo
        deallocate(temparr,lat0_2,temparr2,val0_2)

end subroutine interpolate_lat


subroutine interpolate_lon(lon0, dlon_in, val0, lon1, val1)
        ! This routine interpolates values val1 at coordinates lon1
        ! from dataset val0 with coordinates lon0
        ! assumes

        real, dimension(:), intent(in)                :: lon0, val0, lon1
        real, intent(in)                              :: dlon_in
        real, dimension(:), allocatable, intent(out)  :: val1
        integer                                       :: ilon, ilonin
        real, dimension(:), allocatable               :: temparr,lon0_2,temparr2,val0_2
        character(len=*), parameter                   :: rname = mname//', interpolate_longitude'

        allocate(val1(size(lon1)))

! if necessary, re-order grid to start from dateline

        temparr=lon0
        temparr2=val0
        if (lon0(1).gt.0.) then
        do ilon = 1, size(lon0)/2
          temparr(ilon)=lon0(ilon+size(lon0)/2)
          temparr2(ilon)=val0(ilon+size(lon0)/2)
        enddo
        do ilon = 1, size(lon0)/2
          temparr(ilon+size(lon0)/2)=lon0(ilon)
          temparr2(ilon+size(lon0)/2)=val0(ilon)
        enddo
        endif

        lon0_2=temparr
        val0_2=temparr2

        do ilon = 1, size(lon1)
            do ilonin = 1, size(lon0)-1

! dateline issue
                if (lon1(ilon).le.lon0_2(1)) then
                    val1(ilon) = (val0_2(size(lon0))*(lon0_2(1)-lon1(ilon))+val0_2(1)*(lon1(ilon)-(lon0_2(1)-dlon_in)))/dlon_in
                endif
                if (lon1(ilon).ge.lon0_2(size(lon0_2))) then
                    val1(ilon) = (val0_2(size(lon0))*(lon0_2(size(lon0))+dlon_in-lon1(ilon))+val0_2(1)*(lon1(ilon)-lon0_2(size(lon0))))/dlon_in
                endif

                if (lon0_2(ilonin+1) .ge. lon1(ilon) .and. lon0_2(ilonin) .le. lon1(ilon)) then
                    val1(ilon) = (val0_2(ilonin)*(lon0_2(ilonin+1)-lon1(ilon))+val0_2(ilonin+1)*(lon1(ilon)-lon0_2(ilonin)))/dlon_in
                endif
            enddo
        enddo

end subroutine interpolate_lon


end module read_OH_field

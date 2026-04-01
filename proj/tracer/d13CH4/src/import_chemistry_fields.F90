!###############################################################################
!
! Module Import_chemistry_fields
! 
! This module contains various subroutines which import external chemistry
! fields into TM5 variables
! 
! The intention is NOT to have generic subroutines:
! 1 file format ==> 1 subroutine
!
!###############################################################################
!
#define TRACEBACK write (gol,'("in ",a," (",a,", line",i5,")")') rname, __FILE__, __LINE__; call goErr
#define IF_NOTOK_RETURN(action) if (status/=0) then; TRACEBACK; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; TRACEBACK; action; return; end if
#include "tm5.inc"
!
!###############################################################################

module Import_Chemistry_Fields

    use dims,                  only : nregions, im, jm, lm
    use chem_param,            only : d3_struct
    use file_netcdf
    use go,                    only : gol, GoErr, readrc
    use TM5_Geometry,          only : lli, levi
    use global_data,           only : outdir, rcf
    use dims,                  only : idate, idatei, idatee
    use toolbox,               only : coarsen_emission
    use meteodata,             only : m_dat

    implicit none

    ! --- in/out ----------------------------

    private

    public :: read_ch4_chemistry_oh 
    public :: read_ch4_chemistry_oh_strat 
    public :: read_ch4_chemistry_o1d 
    public :: read_ch4_chemistry_cl
    public :: read_ch4_soil_sink

    ! --- const ------------------------------
    character(len=*), parameter        :: mname = 'module Import_Chemistry_Fields'

    contains

    subroutine read_ch4_soil_sink(path, array, status)
        use global_data, only : mass_dat
        use chem_param,  only : fscale, ich4, emis_data

        type(d3_struct), dimension(nregions), intent(inout) :: array
        type(emis_data), dimension(nregions) :: temp
        character(len=*), intent(inout)      :: path
        integer, intent(inout)               :: status
        character(len=120)                   :: fname
        character(len=10)                    :: choice
        real, dimension(:,:,:),allocatable   :: data1x1
        integer                              :: nc_id
        character(len=*), parameter          :: rname = mname//', read_ch4_soil_sink'
        integer                              :: region

        call readrc(rcf, 'chemistry.soil.choice', choice, status, 'rate_LPJ  ')
        if (trim(choice) == 'rate_LPJ') then
            if (idate(1) .le. 2008) then
                write(fname, '(a,i4.4,a)') trim(path)//'/soil/lpj/lpj_soil_rate_', idate(1), '.nc'
            else
                fname = trim(path)//'/soil/lpj/lpj_soil_rate_2008.nc'
            endif
            ! read netcdf file
            print*, 'Read soil sink file '//fname
            nc_id = nc_open(fname, 'r')
            data1x1 = nc_read_var(nc_id, 'ch4_soil_rate')
            call nc_close(nc_id)

            ! interpolate on model resolution:
            ! soil sink is 1st treated as a surface field (emis_data)
            do region = 1, nregions
                allocate(temp(region)%surf(im(region), jm(region)))
                temp(region)%surf = 0
            enddo
            call coarsen_emission('LPJ soil sink',360,180,data1x1(:,:,idate(2)),temp,0)

            ! then the 2d field is copied in a 3D array (d3_struct)
            ! input data are in kgCH4/ppmCH4, it needs to be converted in kgCH4/kgCH4
            do region = 1, nregions
                array(region)%d3(:,:,1) = temp(region)%surf(:,:)*fscale(ich4)/m_dat(region)%data(1:im(region),1:jm(region),1)
                deallocate(temp(region)%surf)
            enddo
            status = 0
        else
            print*, 'ERROR: Soil oxidation choice "'//trim(choice)//'" not implemented'
            print*, rname
            status = 1
        endif
    end subroutine read_ch4_soil_sink

    subroutine read_ch4_chemistry_oh(choice, path, array, status)
        integer, intent(in)                                 :: choice
        type(d3_struct), dimension(nregions), intent(inout) :: array
        character(len=*), intent(inout)                     :: path
        integer, intent(inout)                              :: status
        character(len=120)                                  :: fname
        character(len=*), parameter      :: rname = mname//', read_ch4_chemistry_oh'

        select case (choice)
        case(1) ! spivakovsky
            call import_oh_spivakovsky(trim(path)//'/OH_troposphere-Spivakovsky-2000-ml60-glb100x100.nc', array, idate(2), status)
        case(2) ! echam
            if (idate(1) .le. 2010) then
!                print*, 'try reading '//trim(path)//'ch4_chem_messy_1x1_', idate(1), '_', idate(2), '.nc4'
                write(fname, '(a,i4.4,a,i2.2,a)') trim(path)//'/ch4_chem_messy_1x1_', idate(1), '_', idate(2), '.nc4'
            else
!                print*, 'try reading '//trim(path)//'ch4_chem_messy_1x1_2010_', idate(2), '.nc4'
                write(fname, '(a,i2.2,a)') trim(path)//'/ch4_chem_messy_1x1_2010_', idate(2), '.nc4'
            endif
            call import_chemistry_messy_6x4(trim(fname), 'OH', array, idate(2))
        end select
    end subroutine read_ch4_chemistry_oh

    subroutine read_ch4_chemistry_oh_strat(choice, path, rrates, array, status)
        integer, intent(in)                                 :: choice
        type(d3_struct), dimension(nregions), intent(inout) :: array
        character(len=*), intent(inout)                     :: path
        integer, intent(inout)                              :: status
        character(len=120)                                  :: fname
        real, dimension(:), intent(in)                      :: rrates
        character(len=*), parameter      :: rname = mname//', read_ch4_chemistry_oh_strat'

        select case (choice)
        case (1) ! cambridge
            ! In this chemistry field, the lifetime of methane in the stratosphere is stored, and not the amount of OH, Cl and O1D. In the following subroutine, it is converted into OH, and the whole stratospheric sink is attributed to OH. This is therefore not usable for isotopes, but is kept for single CH4 simulations and validation.
            call Import_Chemistry_Cambridge_txt(trim(path)//'/stratsink_cambridge_glb6x4_25lev.d', array, idate(2), rrates, status)
        case (2) ! Bruehl
            call Import_Chemistry_Bruehl_GG(trim(path)//'/Bruehl_ECHAM_Lrate_CH4+OH.nc', array, idate(2), rrates, status)
        case (3) ! Echam
            if (idate(1) .le. 2010) then
                write(fname, '(a,i4.4,a,i2.2,a)') trim(path)//'/ch4_chem_messy_1x1_', idate(1), '_', idate(2), '.nc4'
            else
                write(fname, '(a,i2.2,a)') trim(path)//'/ch4_chem_messy_1x1_2010_', idate(2), '.nc4'
            endif
            call import_chemistry_messy_6x4(trim(fname), 'OH', array, idate(2))
        end select
    end subroutine read_ch4_chemistry_oh_strat

    subroutine read_ch4_chemistry_cl(choice, path, rrates, array, status)
        integer, intent(in)                                 :: choice
        type(d3_struct), dimension(nregions), intent(inout) :: array
        character(len=*), intent(inout)                     :: path
        integer, intent(inout)                              :: status
        character(len=120)                                  :: fname
        real, dimension(:), intent(in)                      :: rrates
        character(len=*), parameter      :: rname = mname//', read_ch4_chemistry_cl'

        if (choice .eq. 2) then ! Bruehl
            call Import_Chemistry_Bruehl_GG(trim(path)//'/Bruehl_ECHAM_Lrate_CH4+Cl.nc', array, idate(2), rrates, status)
        else if (choice .eq. 3) then ! Echam
            if (idate(1) .le. 2010) then
                write(fname, '(a,i4.4,a,i2.2,a)') trim(path)//'/ch4_chem_messy_1x1_', idate(1), '_', idate(2), '.nc4'
            else
                write(fname, '(a,i2.2,a)') trim(path)//'/ch4_chem_messy_1x1_2010_', idate(2), '.nc4'
            endif
            call import_chemistry_messy_6x4(trim(fname), 'Cl', array, idate(2))
        endif
        ! nothing to do if choice == 1.
    end subroutine read_ch4_chemistry_cl

    subroutine read_ch4_chemistry_o1d(choice, path, rrates, array, status)
        integer, intent(in)                                 :: choice
        type(d3_struct), dimension(nregions), intent(inout) :: array
        character(len=*), intent(inout)                     :: path
        integer, intent(inout)                              :: status
        character(len=120)                                  :: fname
        real, dimension(:), intent(in)                      :: rrates
        character(len=*), parameter      :: rname = mname//', read_ch4_chemistry_o1d'

        if (choice .eq. 2) then ! Bruehl
            call Import_Chemistry_Bruehl_GG(trim(path)//'/Bruehl_ECHAM_Lrate_CH4+OD.nc', array, idate(2), rrates, status)
        else if (choice .eq. 3) then ! Echam
            if (idate(1) .le. 2010) then
                write(fname, '(a,i4.4,a,i2.2,a)') trim(path)//'/ch4_chem_messy_1x1_', idate(1), '_', idate(2), '.nc4'
            else
                write(fname, '(a,i2.2,a)') trim(path)//'/ch4_chem_messy_1x1_2010_', idate(2), '.nc4'
            endif
            call import_chemistry_messy_6x4(trim(fname), 'O1D', array, idate(2))
        endif
        ! nothing to do if choice == 1.
    end subroutine read_ch4_chemistry_o1d


    subroutine Import_OH_Spivakovsky(fname, field3d, imonth, status)

        use meteodata,                only : pclim_dat
        use binas,                    only : p0, Rgas, T0, xm_air
        use grid,                     only : Init, Fill3D, TllGridInfo, TLevelInfo

        implicit none

        ! --- in/out ------------------------------
        integer, intent(out)                                 :: status
        type(d3_struct), dimension(nregions), intent(inout)  :: field3d
        character(len=*), intent(in)                         :: fname
        integer, intent(in)                                  :: imonth

        ! --- const -------------------------------
        character(len=*), parameter         :: rname = mname//', Import_OH_Spivakovsky'

        ! --- local -------------------------------
        integer                                  :: nc_id
        real(4), dimension(:,:,:,:), allocatable :: dummy 
        real, dimension(:,:,:,:), allocatable    :: field_in
        type(TllGridInfo)                        :: lli_in
        type(TLevelInfo)                         :: levi_in
        integer                                  :: region
        integer, dimension(4)                    :: dims

        real, parameter                          :: c = xm_air/(Rgas*T0) ! inv. scale height

        status = 0

        ! read OH field file
        nc_id = nc_open(fname, 'r', status)
        print*, 'Read OH file '//fname
        IF_NOTOK_RETURN(status=1)
        dummy = nc_read_var(nc_id, 'field', status)
        IF_NOTOK_RETURN(status=1)
        call nc_close(nc_id)
        dims = shape(dummy)
        allocate(field_in(dims(1), dims(2), dims(3), dims(4)))
        field_in = dummy
        deallocate(dummy)

        ! create coordinates for OH field
        call Init(lli_in, -179.5 , 1., 360, -89.5, 1., 180, status)
        IF_NOTOK_RETURN(status=1)
        call Init(levi_in, 'tm60', status)
        IF_NOTOK_RETURN(status=1)
        do region=1, nregions
            call Fill3D(lli(region), levi, 'n' ,pclim_dat(region)%data(:,:,1), &
                        field3d(region)%d3, lli_in, levi_in, field_in(:,:,:,imonth), 'mass-aver', status)
            IF_NOTOK_RETURN(status=1)
        enddo
        deallocate(field_in)

    end subroutine Import_OH_Spivakovsky

    subroutine Import_Chemistry_Cambridge_txt(fname, field3d, imonth, rrates, status)
        use global_data,  only : rcfile
        use chem_param,   only : ntlow
        use go,           only : Init, ReadRc, Done, Trcfile
        use meteodata,    only : temper_dat

        implicit none

        ! --- in/out ------------------------------
        integer, intent(out)                                 :: status
        type(d3_struct), dimension(nregions), intent(inout)  :: field3d
        character(len=*), intent(in)                         :: fname
        integer, intent(in)                                  :: imonth
        real, dimension(:), intent(in)                       :: rrates

        ! --- const -------------------------------
        character(len=*), parameter         :: rname = mname//', Import_Chemistry_Cambridge'
        character(len=200)                  :: chemistry_inputdir

        ! --- local -------------------------------
        integer                             :: ilev, ilat, ilon, region, imon
        real                                :: k, STRAT_ACEFTS_scaling
        type(Trcfile)                       :: rcF
        real, pointer                       :: T

        ! --- debug -------------------------------
        integer             :: ncf
        character(len=120)  :: ctime, flname

        ! --- begin -------------------------------

        call Init(rcF, rcfile, status)
        call ReadRc(rcF, 'strat.acefts_scaling', STRAT_ACEFTS_scaling, status)
        IF_NOTOK_RETURN(status=1)
        call Done(rcF, status)

        do region=1, nregions
            open(unit=99,file=fname,status='old')
            do imon = 1, imonth
                read(99,*) field3d(region)%d3(1,:,:)
            enddo
            close(unit=99)
            do ilon = 1, im(region)
                field3d(region)%d3(ilon,:,:) = field3d(region)%d3(1,:,:)
            enddo
            do ilon = 1, im(region)
                do ilat = 1, jm(region)
                    do ilev = 1, lm(region)
                        T => temper_dat(region)%data(ilon, ilat, ilev)
                        k = rrates(nint(T-real(ntlow)))
                        field3d(region)%d3(ilon,ilat,ilev) = field3d(region)%d3(ilon,ilat,ilev)*STRAT_ACEFTS_scaling/k
                        nullify(T)
                    enddo
                enddo
            enddo
        enddo

        status = 0
    end subroutine Import_Chemistry_Cambridge_txt
    
    subroutine Import_Chemistry_Bruehl_GG(fname, field3d, imonth, rrates, status)
        use Num,          only : Interp_Lin
        use chem_param,   only : ntlow
        use meteodata,    only : temper_dat

        implicit none
        !------------------------------------------
        !
        ! Import Loss rates from C. Bruehl (preprocessed by P. Bergamaschi)
        ! Input files contains:
        ! dimensions: nlat=64 (gaussian), nlev = 90, nmonth=12
        ! variables: Lrate (loss rate of OH/Cl/O1D), pressure
        ! converts to 4D arrays (nlon, nlat, nlev, nmonth) by interpolating
        ! on TM5 latitude and extrapolating on longitudes
        !
        !------------------------------------------

        ! --- in/out ------------------------------
        integer, intent(out)                                 :: status
        type(d3_struct), dimension(nregions), intent(inout)  :: field3d
        character(len=*), intent(in)                         :: fname
        integer, intent(in)                                  :: imonth
        real, dimension(:), intent(in)                       :: rrates

        ! --- const -------------------------------
        character(len=*), parameter         :: rname = mname//', Import_Chemistry_Bruehl_GG'
        character(len=200)                  :: chemistry_inputdir

        ! --- local -------------------------------
        integer                             :: nc_id
        integer                             :: nlev_input, nlat_input
        integer                             :: ilev, ilat, ilon, region
        integer                             :: ilast
        real, dimension(:), allocatable     :: lat_input
        real, dimension(:,:), allocatable   :: rate_input, pres_input
        real(4), dimension(:), allocatable  :: dummy1d
        real(4), dimension(:,:,:), allocatable :: dummy3d
        real, dimension(:), allocatable     :: dummy
        real, dimension(:,:), allocatable   :: pres_temp, rate_temp
        real, pointer                       :: T
        real                                :: k

        ! --- begin -------------------------------
        
        ! make sure the chemistry fields are empty before reading new data in!
        do region=1, nregions
            field3d(region)%d3 = 0.
        enddo

        nc_id = nc_open(fname,'r')
        nlev_input = nc_get_dim(nc_id,'level',status)
        nlat_input = nc_get_dim(nc_id,'lat',status)

        ! Read data from input file, and convert to real
        allocate(lat_input(nlat_input))
        allocate(rate_input(nlat_input, nlev_input))
        allocate(pres_input(nlat_input, nlev_input))

        dummy1d = nc_read_var(nc_id,'lat',status)
        IF_NOTOK_RETURN(status=1)
        lat_input(:) = dummy1d(:)
        
        dummy3d = nc_read_var(nc_id, 'Lrate', status)
        IF_NOTOK_RETURN(status=1)
        rate_input(:,:) = dummy3d(:,:,imonth)
        deallocate(dummy3d)
        
        dummy3d = nc_read_var(nc_id, 'pressure', status)
        IF_NOTOK_RETURN(status=1)
        pres_input(:,:) = dummy3d(:,:,imonth)
        deallocate(dummy1d, dummy3d)
        call nc_close(nc_id)

        do region=1, nregions
            ! interpolate on TM5 latitudes
            allocate(pres_temp(jm(region), nlev_input))
            allocate(rate_temp(jm(region), nlev_input))

            do ilev = 1, nlev_input
                call interpolate_latitude(lat_input, pres_input(:,ilev), &
                                       lli(region)%lat_deg, dummy)
                pres_temp(:,ilev) = dummy
                deallocate(dummy)
                call interpolate_latitude(lat_input, rate_input(:,ilev), & 
                                       lli(region)%lat_deg, dummy)
                rate_temp(:,ilev) = dummy
                deallocate(dummy)
            enddo

            ! interpolate on TM5 pressure levels
            do ilon = 1, im(region)
                do ilat = 1, jm(region)
                    call interpolate_pres(pres_temp(ilat,:)*100, rate_temp(ilat,:), &
                                      region, ilat, ilon, imonth, & 
                                      field3d(region)%d3(ilon, ilat, :), status)
                    IF_NOTOK_RETURN(status=1)
                enddo
            enddo
            deallocate(pres_temp, rate_temp)
        enddo

        ! Bruehl fields are provided as lifetimes ==> must be converted:
        do region=1, nregions
            do ilon = 1, im(region)
                do ilat = 1, jm(region)
                    do ilev = 1, lm(region)
                        T => temper_dat(region)%data(ilon, ilat, ilev)
                        k = rrates(nint(T-real(ntlow)))
                        field3d(region)%d3(ilon, ilat, ilev) = field3d(region)%d3(ilon, ilat, ilev)/k
                        nullify(T)
                    enddo
                enddo
            enddo
        enddo

        deallocate(pres_input, rate_input, lat_input)

        status = 0
    end subroutine Import_Chemistry_Bruehl_GG 

    subroutine import_chemistry_messy_6x4(fname, field_name, field3d, imonth)
        use binas,       only : avog
        use chem_param,  only : xmair
        use global_data, only : mass_dat
        use meteodata,   only : phlb_dat, gph_dat

        implicit none

        ! import loss rates from messy (mainz) (provided by Tonatiuh)
        ! files must have been preprocessed at a 1x1 resolution, and monthly fields

        integer, intent(in)                                :: imonth
        type(d3_struct), dimension(nregions), intent(inout) :: field3d
        character(len=*), intent(in)                        :: fname, field_name

        integer                             :: nc_id, nlev_input, region
        integer                             :: ilat, ilon, ilev
        real, dimension(:), allocatable     :: at_in, bt_in
        real, dimension(:,:), allocatable   :: pres_in
        real, dimension(:,:,:), allocatable :: rate_in
        real, dimension(25)                 :: temp
        real, dimension(60,45)              :: area
        real, dimension(60,45,25)           :: volume
        real, dimension(60,45,25)           :: field
        real, dimension(40)                 :: plevs_in
        integer                             :: status

        print*, 'Import chemistry fields for month', imonth

        ! make sure the chemistry fields are empty before reading new data in:
        do region = 1, nregions
            field3d(region)%d3 = 0.
        enddo
        field = 0

        ! read the original chemistry files:
        nc_id = nc_open(fname, 'r')

        pres_in = nc_read_var(nc_id, 'pressure', status)
        rate_in = nc_read_var(nc_id, field_name, status)
        at_in = nc_read_var(nc_id, 'hyai', status)
        bt_in = nc_read_var(nc_id, 'hybi', status)

        ! interpolate on TM5 pressure coordinates
        print*, 'Interpolate on TM5 pressure levels'
        print*, rate_in(:,1,1)
        print*, rate_in(1,:,1)
        do ilat = 1, 45
            do ilon = 1, 60
                temp(:) = 0
                ! reconstruct full pressure coordinates:
                plevs_in = at_in+bt_in*pres_in(ilon, ilat)
                call rebin1d(rate_in(ilon, ilat, :),&
                             plevs_in, &
                             field(ilon, ilat, :), &
                             phlb_dat(1)%data(ilon, ilat, :),&
                             method='int', &
                             bmax=phlb_dat(1)%data(ilon, ilat,1))
            enddo
        enddo
        deallocate(rate_in, pres_in, at_in, bt_in)

        ! calculate the volume of the boxes, in m3:
        do ilon = 1, 60
            area(ilon, :) = lli(1)%area_m2(:)
        enddo
        do ilev = 1, 25
            volume(:,:,ilev) = area(:,:)*(gph_dat(1)%data(:,:,ilev+1)-gph_dat(1)%data(:,:,ilev))
        enddo

        ! chemistry fields are provided as mol/mol ==> must be converted to molec/cm3'
        print*, 'convert to molec/cm3'
        ! 1st: convert to molec OH/grid box
        ! mass_air*avog/xmair ==> molec air/grid box
        ! mol/mol * molec_air ==> molec OH/grid box
        ! molec OH / volume ==> molec OH/m3
        ! m3/100**3 ==> cm3
        field = field*m_dat(1)%data(1:60, 1:45, 1:25)*1000.
        field3d(1)%d3 = field*avog/xmair/volume/100.**3
        
    end subroutine Import_chemistry_messy_6x4

    subroutine interpolate_pres(pres_orig, data_orig, region, ilat, ilon, imonth, data_new, status)
        ! interpolate an array in a given pressure coordinate system to TM5 coordinates

        use global_data,      only : mass_dat
        use Num,              only : IntervalQuad_Lin
        use dims,             only : at, bt, lm
        use Global_Data,      only : mass_dat
        use meteodata,        only : phlb_dat, gph_dat

        real, dimension(:), intent(in)            :: pres_orig, data_orig
        integer, intent(in)                       :: ilon, ilat, imonth, region
        real, dimension(lm(region)), intent(out)  :: data_new
        integer, intent(out)                      :: status
        real, dimension(:), allocatable           :: coeff

        integer                                   :: ilev
        real                                      :: p1, p2, psurf
        real, dimension(:), allocatable           :: hpres
        character(len=*), parameter               :: rname = mname//', interpolate_pres'
        integer                                   :: nlevin, ilevin
        real, dimension(:), allocatable           :: pin, din
        real                                      :: pup, plow

        !--- debug
        real, dimension(25)  :: pres_new
        real, dimension(26)  :: hprestm5

        status = 0

        ! determine if pres_orig is in ascending or descending order:
        nlevin = size(pres_orig)
        allocate(pin(nlevin), din(nlevin))
        if (pres_orig(2) .gt. pres_orig(1)) then
            do ilev = 1, nlevin
                pin(ilev) = pres_orig(nlevin+1-ilev)
                din(ilev) = data_orig(nlevin+1-ilev)
            enddo
        else
            pin = pres_orig
            din = data_orig
        endif

        ! calculate half level pressures:
        allocate(hpres(nlevin+1))
        hpres(1) = pin(1)+0.5*(pin(1)-pin(2))
        hpres(nlevin+1) = 0
        do ilev=1, nlevin-1
            hpres(ilev+1) = (pin(ilev)+pin(ilev+1))/2.
        enddo

        ! do the interpolation
        allocate(coeff(nlevin))
        data_new=0
        do ilev = 1, lm(region)
            coeff(:) = 0.
            p1 = phlb_dat(region)%data(ilon, ilat, ilev)
            p2 = phlb_dat(region)%data(ilon, ilat, ilev+1)
            pres_new(ilev) = (p1+p2)/2.
            hprestm5(ilev) = p1
            hprestm5(ilev+1) = p2
            do ilevin = 1, nlevin
                pup = hpres(ilevin+1)
                plow = hpres(ilevin)
                ! determine the percentage of overlap:
                coeff(ilevin) = (min(p1, plow)-max(p2, pup))/(p1-p2)
                if (coeff(ilevin) .lt. 0) coeff(ilevin) = 0
            enddo

            ! normalization, required when interpolating lifetimes, or other "intensive" variables
            ! should be disabled if interpolating masses.
            if (sum(coeff) .ne. 0.) coeff = coeff/sum(coeff)

            do ilevin = 1, nlevin
                data_new(ilev) = data_new(ilev) + din(ilevin)*coeff(ilevin)
            enddo
        enddo
        deallocate(hpres, pin, din, coeff)
    end subroutine interpolate_pres

    subroutine interpolate_latitude(lat0, val0, lat1, val1)
        ! This routine interpolates values val1 at coordinates lat1
        ! from dataset val0 with coordinates lat0
        ! assumes 

        real, dimension(:), intent(in)                :: lat0, val0, lat1
        real, dimension(:), allocatable, intent(out)  :: val1
        integer                                       :: ilat, ilatin
        character(len=*), parameter                   :: rname = mname//', interpolate_latitude'

        allocate(val1(size(lat1)))
        do ilat = 1, size(lat1)
            do ilatin = 1, size(lat0)-1
                if (lat0(ilatin+1) .ge. lat1(ilat) .and. lat0(ilatin) .le. lat1(ilat)) then
                    val1(ilat) = (val0(ilatin)*(lat1(ilat)-lat0(ilatin))+val0(ilatin+1)*(lat0(ilatin+1)-lat1(ilat)))/(lat0(ilatin+1)-lat0(ilatin))
                endif
            enddo
        enddo
        val1(1) = val0(1)
        val1(size(val1)) = val0(size(val0))
    end subroutine interpolate_latitude

        subroutine rebin1d(v1, lim1, v2, lim2, method, bmin, bmax)
        ! rebin data in a 1D array v1, with boundaries c1
        ! in an array v2 with boundaries c2.
        ! method:
        !     - int (default): for intensive variables (such as temperature, concentration ...), which need to be averaged
        !     - ext : for extensive variables (such as mass), which need to be accumulated

        implicit none

        real, dimension(:), intent(in)               :: v1, lim1, lim2
        real, dimension(size(lim2)-1), intent(out)     :: v2
        character(*), intent(in), optional           :: method
        real, intent(in), optional                   :: bmin, bmax

        integer                         :: ival1, ival2
        real                            :: bmin1, bmax1, bmin2, bmax2, wf
        character(3)                    :: meth
        real, dimension(size(v2))       :: wf_tot
        real, dimension(size(lim1))     :: c1
        real, dimension(size(lim2))     :: c2

        c1(:) = lim1(:)
        c2(:) = lim2(:)
        if (present(method)) meth=method
        if (present(bmin)) then
            do while (minval(c1) < bmin)
                c1(minloc(c1)) = bmin
            enddo
            do while (minval(c2) < bmin)
                c2(minloc(c2)) = bmin
            enddo
        endif
        if (present(bmax)) then
            if (maxval(c1) < bmax) then
                c1(maxloc(c1)) = bmax
            else
                do while (maxval(c1) > bmax)
                    c1(maxloc(c1)) = bmax
                enddo
            endif
            if (maxval(c2) < bmax) then
                c2(maxloc(c2)) = bmax
            else
                do while (maxval(c2) > bmax)
                    c2(maxloc(c2)) = bmax
                enddo
            endif
        endif

        v2 = 0.
        wf_tot = 0.

        do ival1=1, size(v1)
            bmin1 = min(c1(ival1), c1(ival1+1))
            bmax1 = max(c1(ival1), c1(ival1+1))
            do ival2=1, size(v2)
                bmin2 = min(c2(ival2), c2(ival2+1))
                bmax2 = max(c2(ival2), c2(ival2+1))
                if (meth == 'int') then
                    wf = (min(bmax1, bmax2)-max(bmin1, bmin2))/(bmax2-bmin2)
                else
                    wf = (min(bmax1, bmax2)-max(bmin1, bmin2))/(bmax1-bmin1)
                endif
                if (wf < 0) wf = 0.
                v2(ival2) = v2(ival2)+v1(ival1)*wf
                wf_tot(ival2) = wf_tot(ival2)+wf
            enddo
        enddo

        v2 = v2/wf_tot
    end subroutine rebin1d


end module

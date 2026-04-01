!#################################################################
!
! Purpose:
! --------
!
! This module  contains all subroutines needed for dry deposition calculations.
! The mean purpose is to perform on a high resolution of  1x1 degree:
!
! 0. allocate the vd on the model resolution
!
! 1. read fields needed for further calculations in subroutines:
!
! 2. calculate the tracer independent friction velocity, aerodynamic
!    and sub-laminar resistance
!
! 3. calculate fields needed for resistance calculations
!
! 4. the tracer dependent vd
!
! 5. coarsen the vd
!
! 6. apply the coarsened deposition velocities to concentration field rm
!
! 7. deallocate vd
!
! Reference:
! ---------
! general documentationon ECMWF fields can be found on:
! http://www.ecmwf.int/research/ifsdocs/PHYSICS/
! ---------
! Authors:
! -------
! original code by Laurens Ganzeveld and Ad Jeuken (1997)
! revised and adapted for use in TM5 and use of ECMWF data
! by F. Dentener and M. Krol (2003)
!
!### macro's #####################################################
!
#define TRACEBACK write (gol,'("in ",a," (",a,", line",i5,")")') rname, __FILE__, __LINE__; call goErr
#define IF_NOTOK_RETURN(action) if (status/=0) then; TRACEBACK; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; TRACEBACK; action; return; end if
#define CHECK_NCSTAT(nc_ret_code) if (nc_ret_code /= NF90_NOERR) then; status=1; IF_NOTOK_RETURN(status=1); end if
!
#include "tm5.inc"
!
!#################################################################

module dry_deposition

  use GO,           only : gol, goPr, goErr
  !use dims,         only : nregions
  use chem_param,   only : emis_data
  use TM5_Fields,   only : T_Field_4D
  use Go,           only : TDate

  implicit none


  ! --- in/out ----------------------

  private

  public :: Dry_Deposition_Init, Dry_Deposition_Apply, Dry_Deposition_Done
  public :: Dry_Deposition_Calc

  !public :: vd

  ! --- const -----------------------

  character(len=*), parameter  ::  mname = 'dry_deposition'


  ! --- var -------------------------

  ! vd      : final deposition velocities for all species on model resolution.
  ! vd_temp : to store the vd temporarily for one specie
  type(emis_data), allocatable              :: vd(:,:), vd_temp(:)

  character(len=256)                         :: dd_store_dir

  type T_vd_file
    type(T_Field_4D), allocatable   :: vd(:) ! dimension nregions
    integer                         :: nsteps
    type(TDate), allocatable        :: t1(:), t2(:)
    integer                         :: cur_date(3)
  end type T_vd_file

  type(T_vd_file)   :: vd_ncfile
  logical           :: file_complete

contains


  !
  ! Allocate emission data structure "vd",
  ! final deposition velocities for all species on model resolution
  !

  subroutine Dry_Deposition_Init( status )

    use dims      , only : im, jm, nregions, iglbsfc, revert
    use chem_param, only : ndep, ndep
    use global_data,only : rcF
    use Go,         only : ReadRc
    use meteodata , only : lsmask_dat
    use meteodata , only : sr_ecm_dat, sr_ols_dat, ci_dat, sd_dat, swvl1_dat
    use meteodata , only : nsss_dat, ewss_dat, u10m_dat, v10m_dat, slhf_dat, sshf_dat
    use meteodata , only : src_dat, d2m_dat, t2m_dat, ssr_dat
    use meteodata , only : nveg
    use meteodata , only : tv_dat, cvl_dat, cvh_dat
    use meteodata , only : Set

    implicit none

    ! --- in/out ------------------------------------

    integer, intent(out)    ::  status

    ! --- const -------------------------------------

    character(len=*), parameter  ::  rname = mname//'/Dry_Deposition_Init'

    ! --- local -------------------------------------

    integer  :: imr,jmr,region,n
    integer  :: iveg

    ! --- begin -------------------------------------

    ! deposition velocities ;
    allocate(vd(nregions,ndep))
    ! always allocated, filled with zeros if no tracers are to be deposited:
    do region = 1, nregions
       imr = im(region) ; jmr = jm(region)
       do n=1,ndep
          allocate(vd(region,n)%surf(imr,jmr))
          vd(region,n)%surf = 0.0
       end do
    end do

    allocate(vd_ncfile%vd(nregions))
    vd_ncfile%cur_date(:) = -9999
    file_complete = .true.

    ! temporary storage:
    allocate(vd_temp(nregions))
    do region = 1, nregions
        imr = im(region) ; jmr = jm(region)
        allocate(vd_temp(region)%surf(imr,jmr))
    end do

    if (revert == 1) then

        ! select meteo to be used
        call Set( lsmask_dat(iglbsfc), status, used=.true. )
        call Set( sr_ecm_dat(iglbsfc), status, used=.true. )
        call Set( sr_ols_dat(iglbsfc), status, used=.true. )
        call Set(     ci_dat(iglbsfc), status, used=.true. )
        call Set(     sd_dat(iglbsfc), status, used=.true. )
        call Set(  swvl1_dat(iglbsfc), status, used=.true. )
        call Set(   ewss_dat(iglbsfc), status, used=.true. )
        call Set(   nsss_dat(iglbsfc), status, used=.true. )
        call Set(   u10m_dat(iglbsfc), status, used=.true. )
        call Set(   v10m_dat(iglbsfc), status, used=.true. )
        call Set(   slhf_dat(iglbsfc), status, used=.true. )
        call Set(   sshf_dat(iglbsfc), status, used=.true. )
        call Set(    src_dat(iglbsfc), status, used=.true. )
        call Set(    d2m_dat(iglbsfc), status, used=.true. )
        call Set(    t2m_dat(iglbsfc), status, used=.true. )
        call Set(    ssr_dat(iglbsfc), status, used=.true. )
        call Set(    cvl_dat(iglbsfc), status, used=.true. )
        call Set(    cvh_dat(iglbsfc), status, used=.true. )
        do iveg = 1, nveg
            call Set( tv_dat(iglbsfc,iveg), status, used=.true. )
        end do

    end if   ! forward run

    call ReadRc( rcf, 'dry_deposition.store_vd.dir', dd_store_dir, status )
    IF_NOTOK_RETURN(status=1)

    ! ok
    status = 0

  end subroutine Dry_Deposition_Init


  ! ***


  !
  ! De-allocate emission data structure "vd",
  ! final deposition velocities for all species on model resolution
  !

  subroutine Dry_Deposition_Done( status )

    use dims      , only : nregions
    use chem_param, only : ndep

    implicit none

    ! --- in/out ------------------------------------

    integer, intent(out)    ::  status

    ! --- const -------------------------------------

    character(len=*), parameter  ::  rname = mname//'/Dry_Deposition_Done'

    ! --- local -------------------------------------

    integer  :: region, n

    ! --- begin -------------------------------------

    ! clear deposition velocities:
    do region = 1, nregions
      do n=1, ndep
        deallocate(vd(region,n)%surf)
      end do
    end do

    deallocate(vd)
    ! Structures in vd_ncfile are not going to be allocated unless they were used to read in a file. So if a run just
    ! writes out vd coefficients for the first time, the deallocate statements below are going to fail unless we check.
    if (allocated(vd_ncfile%vd)) deallocate(vd_ncfile%vd)
    if (allocated(vd_ncfile%t1)) deallocate(vd_ncfile%t1)
    if (allocated(vd_ncfile%t2)) deallocate(vd_ncfile%t2)

    ! clear temporary storage:
    do region = 1, nregions
        deallocate(vd_temp(region)%surf)
    end do
    deallocate(vd_temp)

    ! ok
    status = 0

  end subroutine Dry_Deposition_Done

  subroutine Dry_Deposition_Apply(region, tr, status)

    use global_data,    only : region_dat, mass_dat
    use meteodata,      only : gph_dat
    use Go,             only : TDate, rTotal, operator(-)
    use dims,           only : im, jm, isr, jsr, ier, jer, lm, revert
    use chem_param,     only : ndep, idep, ra
#ifdef with_budgets
    use budget_global,  only : sum_deposition, buddep_dat
#endif

    implicit none

    integer, intent(in)     :: region
    type(TDate), intent(in) :: tr(2)
    integer, intent(out)    :: status

    real,dimension(:,:,:),pointer       :: gph
    real,dimension(:,:,:,:),pointer     :: rm
    integer,dimension(:,:),pointer      :: zoomed

    real                                :: dtime, dz, x
    integer                             :: i, j, itr_dep, itr
#ifdef with_budgets
    real                                :: sum_deposition_local(ndep) ! deposition: only for CO, in the COCO2 combination
#endif

    gph    => gph_dat(region)%data(1:im(region),1:jm(region),1:lm(region)+1)
    zoomed => region_dat(region)%zoomed
    rm     => mass_dat(region)%rm_t

    dtime = abs(rTotal( tr(2) - tr(1), 'sec' ))

#ifdef with_budgets
    sum_deposition_local = 0.0
#endif

    !$OMP PARALLEL &
#ifdef with_budgets
    !$OMP reduction( +: sum_deposition_local) &
#endif
    !$OMP private (i,j,dz,x,itr_dep,itr)
    !$OMP DO
    do j=jsr(region), jer(region)
        do i=isr(region), ier(region)
            if(zoomed(i,j) /= region) cycle
            dz = gph(i,j,2)-gph(i,j,1)   ! m
            ! loop over all tracers with dry deposition
            do itr_dep = 1, ndep
                itr = idep(itr_dep)
                x  = rm(i,j,1,itr) * vd(region,itr_dep)%surf(i,j)*dtime/dz
                rm(i,j,1,itr) = rm(i,j,1,itr) - x
#ifdef with_budgets
                if (revert == 1) then ! buddep_dat only exists during a fwd run
                    buddep_dat(region)%dry(i,j,itr) = buddep_dat(region)%dry(i,j,itr) - x/ra(itr)*1e3 ! add/subtract # of moles
                end if
                sum_deposition_local(itr_dep) = sum_deposition_local(itr_dep) - x
#endif
            end do ! itr_dep
        end do ! i
    end do ! j
    !$OMP END DO
    !$OMP END PARALLEL

#ifdef with_budgets
    do itr_dep = 1, ndep
        itr = idep(itr_dep)
        sum_deposition(region,itr) = sum_deposition(region,itr) + sum_deposition_local(itr_dep)
    end do
#endif

    nullify(gph)
    nullify(zoomed)
    nullify(rm)

    !ok
    status = 0

  end subroutine Dry_Deposition_Apply

  subroutine Dry_Dep_fileName(t1, t2, fname)

    use dims,   only : revert
    use Go,     only : pathsep, Get

    implicit none

    character(len=*), parameter     :: rname = mname//'/Dry_Dep_fileName'

    type(TDate), intent(in)         :: t1, t2
    character(len=*), intent(out)   :: fname
    integer, dimension(6)           :: idater

    ! time range in 'forward' order, used in filename:
    if ( revert == 1 ) then
      ! forward order:
      call Get( t1, time6=idater )
    else
      ! reverse order:
      call Get( t2, time6=idater )
    end if

    write(fname, '(2a, i4.4, a, i2.2, a, "vd_", i4.4, 2i2.2, ".nc")') &
        trim(dd_store_dir), pathsep, idater(1), pathsep, idater(2), pathsep, idater(1:3)

  end subroutine Dry_Dep_fileName

  !------------------------------------
  !
  ! Purpose:
  ! -------
  ! this subroutine reads and prepares all surface fields
  !
  ! External
  ! --------
  ! dd_get_3_hourly_surface_fields
  ! dd_calc_ustar_raero_rb
  ! dd_calc_rstom_rahcan
  ! dd_calc_inisurf
  ! dd_calc_rs
  ! dd_coarsen_vd
  !
  ! Reference
  ! ---------
  ! Ganzeveld and Lelieveld (1996) and references therein.
  !
  !------------------------------------

  subroutine read_vd(t1, t2, status)

    use file_netcdf
    use dims,       only : newday, newsrun, revert, nregions, region_name
    use Go,         only : Get, NewDate, Pretty, operator(==)
    use chem_param, only : ndep

    implicit none

    type(TDate), intent(in) :: t1, t2
    integer, intent(out)    :: status

    character(len=*), parameter      :: rname = mname//'/read_vd'

    character(len=200)      :: fname
    integer, dimension(6)   :: file_date
    logical                 :: new_file, file_exist, index_found
    integer                 :: region, nc_id, nsteps, grp_id, i, tidx, itr
    integer, allocatable    :: t_temp(:,:)
    type(TDate)             :: tplus, tminus

    if (newday .or. newsrun) then
        ! It's a new day! Rejoice, be optimistic! Assume the vd file is complete!
        file_complete = .true.
    end if

    ! Does a new file need to be read?
    if ( revert == 1 ) then
        ! forward order:
        call Get( t1, time6=file_date )
    else
        ! reverse order:
        call Get( t2, time6=file_date )
    end if

    ! Do we need to read a new file? Yes if file_date is not the same as cur_date.
    new_file = any(file_date(1:3) /= vd_ncfile%cur_date)

    if (new_file) then
        ! Is the file potentially complete? If it's not, no need to look further. Calculate vd instead.
        ! On a new day, file_complete will be true. It only gets set to false if a previous attempt to read it
        ! has resulted in a 'file not found'.
        if (.not. file_complete) then
            status = -1
            return
        end if

        ! get file name
        call Dry_Dep_fileName(t1, t2, fname)

        ! If the file is not there, return with status = -1, so that calc_kzz can be called.
        ! However, once a file for a particular day has not been found, always return status = -1
        ! for that day. This is to prevent reading of incomplete files.
        inquire( file=trim(fname), exist=file_exist )
        if ( .not. file_exist ) then
            ! the file doesn't exist for a day, so doesn't exist for all time steps in that day
            file_complete = .false. ! this will be reset when a day boundary is crossed
            write (gol,'(a,": vd file not found for date ", i4.4, "-", i2.2, "-", i2.2)') &
                rname, file_date(1:3); call goPr
            status = -1; return
        end if

        do region = 1, nregions
            if (allocated(vd_ncfile%vd(region)%field)) deallocate(vd_ncfile%vd(region)%field)
            if (allocated(vd_ncfile%t1)) deallocate(vd_ncfile%t1)
            if (allocated(vd_ncfile%t2)) deallocate(vd_ncfile%t2)
        end do

        nc_id = nc_open(fname, 'r', status)
        IF_NOTOK_RETURN(status=1)

        nsteps = nc_get_dim(nc_id, 'steps')
        vd_ncfile%nsteps = nsteps

        do region = 1, nregions
            grp_id = nc_get_group(nc_id, region_name(region))
            vd_ncfile%vd(region)%field = nc_read_var(grp_id, 'vd')
        end do

        ! the t1 and t2 arrays require a bit more work
        t_temp = nc_read_var(nc_id, 't1')
        allocate(vd_ncfile%t1(nsteps))
        do i = 1, nsteps
            vd_ncfile%t1(i) = NewDate(time6=t_temp(:,i))
        end do
        deallocate(t_temp)

        t_temp = nc_read_var(nc_id, 't2')
        allocate(vd_ncfile%t2(nsteps))
        do i = 1, nsteps
            vd_ncfile%t2(i) = NewDate(time6=t_temp(:,i))
        end do
        deallocate(t_temp)

        vd_ncfile%cur_date = file_date(1:3)

        call nc_close(nc_id)

    else ! not new_file
        nsteps = vd_ncfile%nsteps

    end if

    ! Now find the correct time index
    if ( revert == 1 ) then
        ! forward order:
        tminus = t1
        tplus = t2
    else
        tminus = t2
        tplus = t1
    end if

    ! we now need to search for tminus in t1 and tplus in t2, and see if the indices match
    index_found = .false.
    do i = 1, nsteps
        if ((vd_ncfile%t1(i) == tminus) .and. (vd_ncfile%t2(i) == tplus)) then
            index_found = .true.
            tidx = i
            exit
        end if
    end do

    if (.not. index_found) then
        ! A file for this day and zoom region exists, but does not have the deposition velocities for the correct
        ! time step. This can happen, for example, if the model is run with a different (base) dynamic timestep
        ! (ndyn in the code) with the same zoom config. In that case, call calc_kzz and store the new values in the
        ! file. We do not, however, want to set file_complete(region) to .false., because on this same day the dkg
        ! and blh values may already exist in the file for a different time step. If we just return status = -1, then
        ! during the next time step the file will be read again. Will be a bit long during a first run with different
        ! ndyn, but eventually the file will contain dkg and blh for all time steps.
        write(gol,'(a, ": dry deposition velocity between ", a, " and ", a, " does not exist in file, calculating")') &
            rname, trim(Pretty(t1)), trim(Pretty(t2))
        call goPr
        status = -1
        return
    end if

    do region = 1, nregions
        do itr = 1, ndep
            vd(region, itr)%surf(:,:) = vd_ncfile%vd(region)%field(:, :, itr, tidx) ! data stored as nlon x nlat x ndep x ntime
        end do
    end do

    status = 0

  end subroutine read_vd

  subroutine write_vd(t1, t2, status)

    use netcdf
    use file_netcdf,    only : nc_open, nc_close, nc_get_dim, nc_create_group, nc_get_group
    use dims,           only : region_name, im, jm, revert, nregions
    use misctools,      only : check_dir
    use Go,             only : Get, Pretty
    use chem_param,     only : ndep, names, idep

    implicit none

    type(TDate), intent(in)         ::  t1, t2
    integer, intent(out)            ::  status

    character(len=*), parameter     :: rname = mname//'/write_vd'

    character(len=200)              :: fname
    logical                         :: old_file
    integer                         :: dim_t, dim_d, dim_nt, io_stat, output_fid, region, var_t1, var_t2, tidx, itr, itr_dep
    integer, dimension(nregions)    :: grp_id, dim_im, dim_jm, var_vd
    integer, dimension(6)           :: temp_date(6)
    character(len=17)               :: tracer_attr_name

    ! This should never be called from the adjoint, because velocities should be written during a forward run
    if (revert /= 1) then
        write(gol, '(a, " should only be called from a forward run")') rname; call goErr
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    ! get file name
    call Dry_Dep_fileName(t1, t2, fname)
    ! create the folder if it doesn't already exist
    call check_dir(fname)

    ! is the file already there?
    inquire(file=trim(fname), exist=old_file)

    ! if the file is not there, create it and write the dimensions, etc.
    if (.not. old_file) then
        output_fid = nc_open(fname, 'c', status)
        IF_NOTOK_RETURN(status=1)

        io_stat = nf90_def_dim(output_fid, 'steps', NF90_UNLIMITED, dim_t)
        CHECK_NCSTAT(io_stat)
        io_stat = nf90_def_dim(output_fid, 'ntrace_dep', ndep, dim_nt)
        CHECK_NCSTAT(io_stat)
        io_stat = nf90_def_dim(output_fid, 'idate', 6, dim_d)
        CHECK_NCSTAT(io_stat)

        io_stat = nf90_def_var(output_fid, 't1',  NF90_INT, (/dim_d, dim_t/), var_t1)
        CHECK_NCSTAT(io_stat)
        io_stat = nf90_def_var(output_fid, 't2',  NF90_INT, (/dim_d, dim_t/), var_t2)
        CHECK_NCSTAT(io_stat)

        io_stat = nf90_put_att(output_fid, var_t1, 'description',  'starting point of time step over which vd are valid')
        CHECK_NCSTAT(io_stat)
        io_stat = nf90_put_att(output_fid, var_t1, 'comment',      't1 may not be sorted')
        CHECK_NCSTAT(io_stat)
        io_stat = nf90_put_att(output_fid, var_t2, 'description',  'ending point of time step over which vd are valid')
        CHECK_NCSTAT(io_stat)
        io_stat = nf90_put_att(output_fid, var_t2, 'comment',      't2 may not be sorted')
        CHECK_NCSTAT(io_stat)

        ! write out the tracer names which have dry deposition
        do itr_dep = 1, ndep
            itr = idep(itr_dep)
            write(tracer_attr_name, '("dry_dep_tracer_", i2.2)') itr_dep
            io_stat = nf90_put_att(output_fid, NF90_GLOBAL, tracer_attr_name, trim(names(itr)))
            CHECK_NCSTAT(io_stat)
        end do

        do region = 1, nregions
            grp_id(region) = nc_create_group(output_fid, region_name(region))
            io_stat = nf90_def_dim(grp_id(region), 'im', im(region), dim_im(region))
            CHECK_NCSTAT(io_stat)
            io_stat = nf90_def_dim(grp_id(region), 'jm', jm(region), dim_jm(region))
            CHECK_NCSTAT(io_stat)

            ! data stored as nlon x nlat x ndep x ntime
            io_stat = nf90_def_var(grp_id(region), 'vd', NF90_DOUBLE, (/ dim_im(region), dim_jm(region), dim_nt, dim_t /), var_vd(region))
            CHECK_NCSTAT(io_stat)
            io_stat = nf90_put_att(grp_id(region), var_vd(region), 'description', 'dry deposition velocities')
            CHECK_NCSTAT(io_stat)
            io_stat = nf90_put_att(grp_id(region), var_vd(region), 'unit',        'meters/sec')
            CHECK_NCSTAT(io_stat)
        end do

        io_stat = nf90_enddef(output_fid)
        CHECK_NCSTAT(io_stat)

        tidx = 1

        write(gol, '(a, ": file ", a, " created for deposition velocity between ", a, " and ", a)') &
            rname, trim(fname), trim(Pretty(t1)), trim(Pretty(t2)) ; call goPr

    else
        output_fid = nc_open(fname, 'a', status)
        IF_NOTOK_RETURN(status=1)

        ! read the variable and dimension IDs
        io_stat = nf90_inq_dimid(output_fid, 'steps', dim_t)
        CHECK_NCSTAT(io_stat)
        io_stat = nf90_inq_dimid(output_fid, 'idate', dim_d)
        CHECK_NCSTAT(io_stat)
        io_stat = nf90_inq_dimid(output_fid, 'ntrace_dep', dim_nt)
        CHECK_NCSTAT(io_stat)
        do region = 1, nregions
            grp_id(region) = nc_get_group(output_fid, region_name(region))
            io_stat = nf90_inq_dimid(grp_id(region), 'im', dim_im(region))
            CHECK_NCSTAT(io_stat)
            io_stat = nf90_inq_dimid(grp_id(region), 'jm', dim_jm(region))
            CHECK_NCSTAT(io_stat)
        end do

        io_stat = nf90_inq_varid(output_fid, 't1', var_t1)
        CHECK_NCSTAT(io_stat)
        io_stat = nf90_inq_varid(output_fid, 't2', var_t2)
        CHECK_NCSTAT(io_stat)
        do region = 1, nregions
            io_stat = nf90_inq_varid(grp_id(region), 'vd', var_vd(region))
            CHECK_NCSTAT(io_stat)
        end do

        tidx = nc_get_dim(output_fid, 'steps') + 1

        write(gol, '(a, ": deposition velocity between ", a, " and ", a, " written to file")') &
            rname, trim(Pretty(t1)), trim(Pretty(t2)) ; call goPr

    end if

    do region = 1, nregions
        do itr = 1, ndep
            io_stat = nf90_put_var(grp_id(region), var_vd(region), vd(region, itr)%surf(1:im(region), 1:jm(region)), (/ 1, 1, itr, tidx /))
            CHECK_NCSTAT(io_stat)
        end do
    end do

    ! convert t1 and t2 to integers before writing them out
    call Get( t1, time6=temp_date )
    io_stat = nf90_put_var(output_fid, var_t1, temp_date, (/1, tidx/))
    CHECK_NCSTAT(io_stat)

    call Get( t2, time6=temp_date )
    io_stat = nf90_put_var(output_fid, var_t2, temp_date, (/1, tidx/))
    CHECK_NCSTAT(io_stat)

    call nc_close(output_fid)

    status = 0

  end subroutine write_vd

  subroutine Dry_Deposition_Calc(t1, t2, status)

    implicit none

    character(len=*), parameter :: rname = mname//'/Dry_Deposition_Calc'

    type(TDate), intent(in) :: t1, t2
    integer, intent(out)    :: status

    ! try to read from file first
    call read_vd(t1, t2, status)

    if (status > 0) then
        ! error reading
        TRACEBACK; status=1; return

    else if (status < 0) then
        ! vd file could not be found --> calculate
        call dd_surface_fields(status)
        IF_NOTOK_RETURN(status=1)
        ! write to file
        call write_vd(t1, t2, status)
        IF_NOTOK_RETURN(status=1)
    end if

    status = 0

  end subroutine Dry_Deposition_Calc

  subroutine dd_surface_fields( status )

    use binas,          only : vkarman
    use dims,           only : im, jm, idate, nlon360, nlat180, okdebug, iglbsfc, revert
    use chem_param,     only : names, ndep, ico
    use io_save,        only : readtm3hdf
    use Go,             only : operator(-), operator(+), operator(/)
#ifndef without_photolysis
    use photolysis_data, only : phot_dat
#endif
#ifdef MPI
    use mpi_const,      only : myid, root_k, ierr, com_lev, my_real
#endif
    use meteodata,      only : lsmask_dat
    use meteodata,      only : sr_ecm_dat, sr_ols_dat, ci_dat, sd_dat, swvl1_dat
    use meteodata,      only : ewss_dat, nsss_dat, u10m_dat, v10m_dat, slhf_dat, sshf_dat
    use meteodata,      only : src_dat, d2m_dat, t2m_dat, ssr_dat

    implicit none

    ! --- in/out -----------------------------

    !type(TDate), intent(in) :: t1, t2
    integer, intent(out)    ::  status

    ! --- const -------------------------------

    character(len=*), parameter  ::  rname = mname//'/dd_surface_fields'

    ! --- local ------------------------------

    character(len=10)                   :: c_time
    real,dimension(:,:,:),allocatable   :: soilph
    real,dimension(:,:),allocatable     :: lai, lai1
    real,dimension(:,:),allocatable     :: vgrat_low, vgrat_high
    real,dimension(:,:),allocatable     :: sstr, wind10m
    real,dimension(:,:),allocatable     :: ustar_loc,rb,raero
    real,dimension(:,:,:),allocatable   :: vd11
    real,dimension(:,:),allocatable     :: vd11a
    real,dimension(:,:),allocatable     :: rahcan
    real,dimension(:,:),allocatable     :: rstom
    real,dimension(:,:),allocatable     :: snow_cover
    real,dimension(:,:),allocatable     :: wet_skin
    real,dimension(:,:),allocatable     :: fws
    real,dimension(:,:),allocatable     :: rh2m
    real,dimension(:,:),allocatable     :: ddepvel_h2
#ifndef without_photolysis
    real,dimension(:,:),allocatable     :: ags
#endif
    real,dimension(:,:),allocatable     :: alpha,bubble,alphae
    real,dimension(:,:),allocatable     :: ustar_land,ustar_sea,sr_sea !fd23012004

    integer                             :: i, nsend, region, itrace, idater(6), nc_io, group_io
    !logical                             :: recalculate, vd_file_exist
    !character(len=8)                    :: idated
    !character(len=14)                   :: idates
    !character(len=256)                  :: fname
    !real, allocatable                   :: dummy_var(:,:)

    ! no deposited tracers or aerosols ? then leave immediately:
    if ( ndep == 0 ) then
      status=0; return
    end if

    ! should only be called from a forward run
    if (revert /= 1) then
        write(gol,'(a, " should only be called from a forward run")') rname ; call goErr
        status = 1 ; IF_NOTOK_RETURN(status=1)
    end if

#ifdef MPI
    if(myid == root_k) then    ! reading /calculations by root!
#endif
    allocate(soilph(nlon360,nlat180,5))
    allocate(lai(nlon360,nlat180))
    allocate(lai1(nlon360,nlat180))
    allocate(vgrat_low(nlon360,nlat180))
    allocate(vgrat_high(nlon360,nlat180))

    allocate(sstr(nlon360,nlat180))
    allocate(wind10m(nlon360,nlat180))

    allocate(ustar_loc(nlon360,nlat180))
    allocate(raero(nlon360,nlat180))
    allocate(rb(nlon360,nlat180))
    allocate(rahcan(nlon360,nlat180))
    allocate(rstom(nlon360,nlat180))
    allocate(snow_cover(nlon360,nlat180))
    allocate(wet_skin(nlon360,nlat180))
    allocate(fws(nlon360,nlat180))
    allocate(rh2m(nlon360,nlat180))
    allocate(ddepvel_h2(nlon360,nlat180))
#ifndef without_photolysis
    allocate(ags(nlon360,nlat180))
#endif
    allocate(vd11(nlon360,nlat180,ndep))

    allocate(ustar_land(nlon360,nlat180))
    allocate(ustar_sea(nlon360,nlat180))
    allocate(sr_sea(nlon360,nlat180))
    allocate(alpha(nlon360,nlat180))
    allocate(bubble(nlon360,nlat180))
    allocate(alphae(nlon360,nlat180))

    ! -- for output of time header on debug fields

    write(c_time,'(i4,3(i2))') idate(1:4)   !CMK corrected
    do i=1,10
      if (c_time(i:i)==' ') c_time(i:i)='0'
    end do

    !
    ! surface data sets may have the following characteristics
    ! 1. instanteneous.
    !      The time written in the file is valid from t-1.5 to t+1.5
    ! 2. Accumulated.
    !      The time written in the file is valid from t to t+3
    ! 3. Daily averaged.
    !      The time on the file is always 00 hours, and valid until t+24
    !
    ! ***   It is essential to understand this timing when
    !       reading and applying these sets.
    !
    ! fd2mk it has to be decided to 'save' fields like
    ! vgrat_low and daily average surface fields
    ! for later use, or to read it every 3 hours time step
    !

    call dd_get_soilph_lai         ! non-ECMWF provided data: soilph and lai

    call dd_get_surface_vegetation      ! vgrat_low, vgrat_high and lsm

    wind10m = sqrt( u10m_dat(iglbsfc)%data(:,:,1)**2 + v10m_dat(iglbsfc)%data(:,:,1)**2 )
    sstr = sqrt( ewss_dat(iglbsfc)%data(:,:,1)**2 + nsss_dat(iglbsfc)%data(:,:,1)**2 )

    ! AS: ensure being non-zero
    where( sstr .lt. 1.E-10 ) sstr = 1.E-10

    call dd_calc_ustar_raero_rb         ! raero, ustar_loc, rb

    call dd_calc_rstom_rahcan           ! rstom, rahcan

    call dd_calc_inisurf                ! snow_cover, wet_skin, fws, rh2m, ags

    call dd_calc_rs                     ! vd

    ! coarsen vd to model resolution
#ifndef without_photolysis
    call dd_coarsen_vd( vd11, ags, status )
#else
    call dd_coarsen_vd( vd11, status )
#endif
    IF_NOTOK_RETURN(status=1)

    deallocate(soilph)
    deallocate(lai)
    deallocate(lai1)
    deallocate(vgrat_low)
    deallocate(vgrat_high)

    deallocate(sstr)
    deallocate(wind10m)

    deallocate(ustar_loc)
    deallocate(raero)
    deallocate(rb)
    deallocate(rahcan)
    deallocate(rstom)
    deallocate(snow_cover)
    deallocate(wet_skin)
    deallocate(fws)
    deallocate(rh2m)
    deallocate(ddepvel_h2)
#ifndef without_photolysis
    deallocate(ags)
#endif
    deallocate(vd11)

    deallocate(alpha)
    deallocate(bubble)
    deallocate(alphae)
    deallocate(ustar_land)
    deallocate(ustar_sea)
    deallocate(sr_sea)

#ifdef MPI
    end if   !myid == root_k
#endif

    !ALL PEs from here:

#ifdef MPI
    do region = 1, nregions
        nsend = im(region)*jm(region)
        do itrace = 1, ndep
            call mpi_bcast(vd(region,itrace)%surf, nsend, my_real, root_k, com_lev, ierr)
        end do
#ifndef without_photolysis
        ! send albedo computed in dd_calc_inisurf to all other processors:
        call mpi_bcast(phot_dat(region)%albedo ,nsend, my_real, root_k, com_lev, ierr)
#endif
    end do
    if ( myid == root_k .and. okdebug ) then
        write (gol,'("dd_surface_fields: Deposition velocities broadcasted")') ; call goPr
    end if
#endif

    ! ok
    status = 0

  contains


    !---------------------------
    !
    ! Purpose
    ! -------
    ! Reads two independent datasets on soils and vegetation not provide by ECMWF
    !
    ! Reference:
    ! ---------
    ! Data provided by Laurens Ganzeveld
    !
    !--------------------------

    subroutine dd_get_soilph_lai

      use global_data,  only : rcF
      use Go,           only : ReadRc

      implicit none

      integer,parameter             :: rank2=2,level1=1,annual_field=0
      character(len=5),dimension(5) :: name_soil = (/'spec1','spec2','spec3','spec4','spec5'/)
      integer                       :: i, mo, n
      character(len=200)            :: datadir

      call ReadRc( rcf, 'dry_deposition.inputdir', datadir , status )
      IF_NOTOK_RETURN(status=1)
      !
      !  -- Reading of input file with LAI data which is derived
      ! from the Olson ecosystem database (0.5 X 0.5 degrees), which
      ! discerns 46 ecosystems and their characteristics, e.g. LAI.
      ! Fields are monthly averaged.
      !
      mo=idate(2)

      call readtm3hdf(trim(datadir)//'/lsmlai.hdf',rank2, &
           nlon360,nlat180,level1,mo-1,lai,'spec1')  !lai index

      if ( okdebug ) call dd_field_statistics('lai',lai,nlon360,nlat180)
      !cmk if (okdebug) call dumpfield(0,'lai.hdf',lai,'lai')

      !
      ! -- Reading of input file with soil pH data,which are derived from
      !    a 0.5 x 0.5 degree soil pH database, Batjes, 1995
      !    over land soilph 1 to 5 should add up to 1.
      !    SOILPH(I,J,1) - soil pH <5.5
      !    SOILPH(I,J,2) - soil 5.5 <pH <7.3
      !    SOILPH(I,J,3) - soil 7.3< pH <8.5
      !    SOILPH(I,J,4) - soil 8.5 <pH
      !    SOILPH(I,J,5) - soil 4 < pH <8.5
      !

      do n=1,5
         call readtm3hdf(trim(datadir)//'/soilph.hdf',rank2, &
              nlon360,nlat180,level1,annual_field,soilph(:,:,n),name_soil(n))
      end do
      if ( okdebug ) write(*,*) 'dd_get_soilph_lai: end'

    end subroutine dd_get_soilph_lai
    !
    !
    subroutine dd_get_surface_vegetation
      !-----------------------------------
      ! Purpose
      ! -------
      ! read ECMWF dataset for vegetation and landmask
      !
      ! External
      ! --------
      ! read_meteo
      ! dd_field_statistics and dd_field_statistics_i8
      !
      ! Reference
      ! ----------
      ! None
      !------------------------

      !
      ! routine to read fields that need to be initialised only once
      !

      use meteodata, only : nveg
      use meteodata, only : tv_dat, cvl_dat, cvh_dat
      use datetime,   only : date2tau, tau2date

      implicit none

      !
      ! following parameters are directly from Table 7.1
      ! www.ecmwf.int/research/ifsdocs/Physics
      !
      ! cveg is fractional coverage given a certain type of vegetation present
      real,dimension(nveg),parameter       :: cveg=&
           (/0.9, 0.85,  0.9,  0.9,  0.9, &
             0.99, 0.7,  0. ,  0.5,  0.9, &
             0.1,   9.,  0.6,  9.0,  9.0, &
             0.5,  0.5,  0.9,  0.9,  0.6 /)
      !high_low: e.g. high are trees, low schrub
      character(len=1),dimension(nveg),parameter :: high_low=&
           (/'L','L','H','H','H', &
             'H','L','O','L','L', &
             'L','O','L','O','O', &
             'L','L','H','H','O' /)
      !lai_veg assigned lai per type of vegetation. No seasonal cycle
      real,dimension(nveg),parameter       :: lai_veg=&
           (/3.0, 2.0, 5.0, 5.0, 5.0, &
             6.0, 2.0, 0.5, 1.0, 3.0, &
             0.5,-9.0, 4.0,-9.0,-9.0, &
             3.0, 1.5, 5.0, 2.5, 4.0 /)
      !evergreen is the vegetation seasonal or evergren
      integer,dimension(nveg),parameter :: evergreen =&
           (/0,0,1,0,1, &
             0,0,0,0,0, &
             0,0,0,0,0, &
             1,0,0,0,0 /)
      character(len=30),dimension(nveg),parameter :: vegtype=(/&
           'Crops and mixed farming       ','Short grass                   ',&
           'Evergreen needle leaf trees   ','Deciduous needle leaf trees   ',&
           'Evergreen broadleaf trees     ','Deciduous broad leaf trees    ',&
           'Tall grass                    ','Desert                        ',&
           'Tundra                        ','Irrigated crops               ',&
           'Semidesert                    ','Ice caps and glaciers         ',&
           'Bogs and marshes              ','Inland water                  ',&
           'Ocean                         ','Evergreen shrubs              ',&
           'Deciduous shrubs              ','Mixed forest/woodland         ',&
           'Interrupted forest            ','Water and land mixtures       '/)
      !
      ! --
      !
      integer,dimension(6)                         :: idater_acc,idater

      character(len=2),dimension(nveg),parameter:: tvname=&
           (/'01','02','03','04','05', &
             '06','07','08','09','10', &
             '11','12','13','14','15', &
             '16','17','18','19','20' /)

      integer    :: i,j,nv,itaux

      integer    ::  status

      ! start

      !
      ! -- vgrat_low :  fractional coverage of low vegetation
      ! -- vgrat_high : fractional coverage of high vegetation
      ! -- lai1      : lai derived following ECMWF,
      !                unfortunately there is no yearly cycle on this product
      ! -- fd Note:
      !    ewsmx : maximum field capacity could possibly be approximated
      !            with the root depth
      !
      !   ewsmx(:,:)=ewsmx(:,:)+cvl_sfc%data(:,:,1)*tv_sfc(nv)%data(:,:,1)/100.*
      !              root_depth(nv)/depth_tessel
      !   ewsmx(:,:)=ewsmx(:,:)+cvh_sfc%data(:,:,1)*tv_sfc(nv)%data(:,:,1)/100.*
      !              root_depth(nv)/depth_tessel
      !   Note that in the ECMWF model a constant value of 0.353 m3/m3 is used
      !   depth_tessel = 2.89  ! tessel soil model has four layers,
      !   the lowest of four ends at 2.89 m
      !   root depth is derived from ECMWF root distribution,
      !   and is used to calculate wilting point
      !   real,dimension(nveg),parameter :: root_depth=(/&
      !   0.4017,0.3455,0.4223,0.4391,0.4521,0.5479,0.4401,0.0700,0.1850,0.4017,&
      !   0.6737,0.0000,0.4912,0.0000,0.0000,0.5156,0.5156,0.5350,0.5350,0.0000/)
      ! -- fd not implemented

      vgrat_high = 0.0
      vgrat_low = 0.0
      lai1 = 0.0
      do nv = 1, 20
         if ( high_low(nv) == 'L' ) then
            vgrat_low = vgrat_low + cvl_dat(iglbsfc)%data(:,:,1) * tv_dat(iglbsfc,nv)%data(:,:,1) * cveg(nv)
!            call dd_field_statistics('tv', tv_dat(iglbsfc,nv)%data(:,:,1), nlon360, nlat180)
!            call dd_field_statistics('cvl', cvl_dat(iglbsfc)%data(:,:,1), nlon360, nlat180)
            lai1 = lai1 + cvl_dat(iglbsfc)%data(:,:,1) * tv_dat(iglbsfc,nv)%data(:,:,1) * cveg(nv) * lai_veg(nv)
         end if
         if ( high_low(nv) == 'H' ) then
            vgrat_high = vgrat_high + cvh_dat(iglbsfc)%data(:,:,1) * tv_dat(iglbsfc,nv)%data(:,:,1) * cveg(nv)
!            call dd_field_statistics('tv', tv_dat(iglbsfc,nv)%data(:,:,1), nlon360, nlat180)
!            call dd_field_statistics('cvh', cvh_dat(iglbsfc)%data(:,:,1), nlon360, nlat180)
            lai1 = lai1 + cvh_dat(iglbsfc)%data(:,:,1) * tv_dat(iglbsfc,nv)%data(:,:,1) * cveg(nv) * lai_veg(nv)
         end if
      end do !nv

      if ( okdebug ) call dd_field_statistics('vgrat_low',vgrat_low,nlon360,nlat180) ! SB
      if ( okdebug ) call dd_field_statistics('vgrat_high',vgrat_high,nlon360,nlat180) ! SB
      if ( okdebug ) call dd_field_statistics('lai1',lai1,nlon360,nlat180)

      if ( okdebug ) write(*,*) 'dd_get_surface_vegetation: end'

    end subroutine dd_get_surface_vegetation


    !--------------------------------
    !
    ! Purpose
    ! -------
    ! Calculate friction velocity (ustar), aerodynamic resistance (raero)
    ! and quasi laminar surface resistance (rb),
    !
    ! Method
    ! ------
    ! uses the log normal wind profile information stored by ECMWF
    ! in 10 meter wind
    ! to estimate a local ustar over land
    ! uses Charnock equation over sea to estimate ustar
    ! aerodynamic resistance is calculated from heat fluxes and ustar
    ! using a constant reference height
    ! sub laminar resistance from ustar
    !
    ! External
    ! --------
    ! dd_field_statistics
    ! dumpfield
    !
    ! Reference
    ! ----------
    ! Ge Verver (personal communication, 2003)
    !------------------------

    subroutine dd_calc_ustar_raero_rb

      use binas, only : grav, vKarman

      implicit none

      ! Href: constant reference height for calculations of raero
      real, parameter :: Href=30.
      ! some constants specific to calculation of ustar and raero
      real,parameter  :: alfa_charnock1 = 0.11
      real,parameter  :: rhoCp          = 1231.0
      real,parameter  :: rhoLv          = 3013000.0
      real,parameter  :: alfa_charnock2 = 0.018
      real,parameter  :: v_charnock     = 1.5e-5 !(m2/s)
      real,parameter  :: rz0            = 2.0
      real,dimension(:,:),allocatable :: sr_mix
      integer :: i, j

      real :: buoy, tstv, obuk, ra, y0, yra
      real :: xland, sr_land, sr_help

      allocate(sr_mix(nlon360,nlat180))
      do j=1,nlat180
         do i=1,nlon360
            xland = lsmask_dat(iglbsfc)%data(i,j,1)/100.

            ! SEA:
            ! surface roughness  from Charnock equation
            ! friction velocity from surface stress
            !
            if(xland < 0.99) then
               ustar_sea(i,j)=sqrt(sstr(i,j))
               sr_sea(i,j)=alfa_charnock1*v_charnock/ustar_sea(i,j) +  &
                           alfa_charnock2*sstr(i,j)/grav
            else
               ustar_sea(i,j)=0.0
               sr_sea(i,j)=0.0
            endif

            !
            ! LAND
            ! calculate the 'local' surface roughness for momentum that
            ! is consistent with 10 m wind and the Olsson data base,
            ! we assume that the windspeed at 75 m is independent of
            ! surface roughness
            !
            if ( xland > 0. ) then
               sr_land=max(1e-2,sr_ols_dat(iglbsfc)%data(i,j,1))  ! occurs at Islands, etc.
               sr_help=min(sr_ecm_dat(iglbsfc)%data(i,j,1),0.03)
               !fd ustar_land=vKarman*wind10m(i,j)/alog(10./sr_help)
               ! !ustar consistent with 'clipped' large scale roughness
               ustar_land(i,j)=vKarman*wind10m(i,j)/alog(10./sr_help)*&
                               alog(75./sr_help)/alog(10./sr_land)
            else
               ustar_land(i,j)=0.0
            endif
            ustar_loc(i,j)=xland*ustar_land(i,j)+(1-xland)*ustar_sea(i,j)
            sr_mix(i,j) =xland*sr_land  +(1-xland)*sr_sea(i,j)

         end do !i
      end do !j

      !
      ! Calculation of quasi laminar resistance of the layer above the surface.
      ! E.g. Walcek, Atmos. Environ, 20, pp. 949-964, 1986, and earlier refs.
      !
      do j=1,nlat180
         do i=1,nlon360
            rb(i,j)=(rz0/(ustar_loc(i,j)*vkarman))
         end do
      end do

      !
      ! calculate the aerodynamic resistance
      !
      do j=1,nlat180
         do i=1,nlon360
            buoy = -sshf_dat(iglbsfc)%data(i,j,1) / rhoCp &
                   -0.61 * t2m_dat(iglbsfc)%data(i,j,1) * slhf_dat(iglbsfc)%data(i,j,1)/rhoLv
            tstv=-buoy/ustar_loc(i,j)
            obuk=1e-6
            if( abs(tstv) .gt. tiny(tstv) ) then
               obuk = ustar_loc(i,j)*ustar_loc(i,j)*t2m_dat(iglbsfc)%data(i,j,1)/(tstv*grav*vKarman)
            end if

            if( obuk > 0. ) then !   stable conditions
               ra = 0.74*( alog(Href/sr_mix(i,j)) + 6.4*(Href-sr_mix(i,j))/obuk )&
                    / (vKarman*ustar_loc(i,j))
            else              !   unstable
               y0 = sqrt(1.-9.*sr_mix(i,j)/obuk)+1.
               yra = sqrt(1.-9.*Href/obuk)+1.
               ra = 0.74*(alog(Href/sr_mix(i,j))+2.*(alog(y0)-alog(yra)))/ &
                    (vKarman*ustar_loc(i,j))
            end if
            raero(i,j)=max(10.,min(ra,1e10))  !
         end do !i
      end do !j

      if ( okdebug ) &
           call dd_field_statistics('ustar_loc',ustar_loc,nlon360,nlat180)
      !cmk if ( okdebug ) &
      !cmk  call dumpfield(0,'ustar_loc'//c_time//'.hdf',ustar_loc,'ustar_loc')
      if ( okdebug ) call dd_field_statistics('raero',raero,nlon360,nlat180)
      !cmk  if ( okdebug ) call dumpfield(0,'raero'//c_time//'.hdf',raero,'raero')
      if ( okdebug ) call dd_field_statistics('rb',rb,nlon360,nlat180)
      !cmk  if ( okdebug ) call dumpfield(0,'rb'//c_time//'.hdf',rb,'rb')
      if ( okdebug ) write(*,*) 'end calc_aero_ustar'

      deallocate(sr_mix)

    end subroutine dd_calc_ustar_raero_rb
    !
    !
    subroutine dd_calc_rstom_rahcan
      ! -----------------------------
      ! Purpose
      ! ---------
      ! Calculate water vapour stomatal resistance from the PAR
      ! (Photosythetically Active Radiation) which is 0.55 times
      ! the net short wave radiation (ssr) at the surface.
      ! Calculate rahcan from ustar and lai
      !
      ! External
      ! --------
      ! none
      !
      ! Reference
      ! ----------
      ! none
      !--------------------------------------------------
      !
      !  -- constants used for the calculation of the stomatal resistance
      !     (see ECHAM3 manual)
      implicit none

      real,parameter  :: a=5000.
      real,parameter  :: b=10.
      real,parameter  :: c=100.
      real,parameter  :: vk=0.9
      real,parameter  :: vlt=1.
      !
      real, parameter :: foresth=20.
      integer         :: j, i
      real            :: vpar, d
      real            :: canht,laihelp

      !
      !  -- recalculated rstom for a LAI of 1 (see ECHAM3 manual)
      !
      do j=1,nlat180
         do i=1,nlon360
            !
            !    --  calculation of PAR from net short wave radiation
            !    --  radiation is corrected for daily cycle
            !
            rstom(i,j)=1e10    !high resistance during the night
            if (ssr_dat(iglbsfc)%data(i,j,1) > 0.) then
               vpar=max(1.,0.55*ssr_dat(iglbsfc)%data(i,j,1))
               d=(a+b*c)/(c*vpar)
               rstom(i,j)=(vk*c)/((b/(d*vpar))*alog((d*exp(vk*vlt)+1.)/(d+1.))-&
                    alog((d+exp(-vk*vlt))/(d+1.)))
            end if !ssr > 0.
         end do !i
      end do !j
      !
      ! -- computation of in-canopy aerodynamic resistance from canopy height
      !    and the friction velocity and the Leaf Area Index
      !    (see Erisman & Van Pul)
      !
      do j=1,nlat180
         do i=1,nlon360
            !
            !
            ! -- calculation of canopy height CANHT from effective fraction
            !    of high vegetation assuming that forest has a canopy height
            !    of 20 m (other vegetation 0 m)
            !
            canht= vgrat_high(i,j)*foresth
            ! laihelp: the maximum values derived from ECMWF are more realistic
            laihelp=min(lai1(i,j),lai(i,j))
            rahcan(i,j)=max(1.e-5,14.*laihelp*canht/ustar_loc(i,j))
         end do !j
      end do !i

      !cmk   if ( okdebug ) &
      !cmk    call dumpfield(0,'rahcan'//c_time//'.hdf',rahcan,'rahcan')
      !cmk   if ( okdebug ) call dumpfield(0,'rstom'//c_time//'.hdf',rstom,'rstom')
      if ( okdebug ) write(*,*) 'dd_calc_rstom_rahcan: end'
      !
    end subroutine dd_calc_rstom_rahcan
    !
    !
    subroutine dd_calc_inisurf
      ! ------------------------
      ! Purpose
      !---------
      ! Calculate some surface fields later needed in the calculation
      !
      ! External
      ! --------
      ! none
      !
      ! Reference
      ! ----------
      ! none
      !--------------------------------------------------
      use Binas, only: pi

      implicit none

      real,parameter    :: sncr     = 0.015       ! critical snow cover depth
      real,parameter    :: tstar    = 273.
      real,parameter    :: wlmax    = 2.e-4
      real,parameter    :: ewsmx    = 0.323
      real,parameter    :: ewsmx_sat= 0.472
      real,parameter    :: wpwp     = 0.171
 !FD23012004
      real,parameter    ::  eff=0.5            ! parameters needed for sea/bubble formation
      real,parameter    ::  rdrop=0.005        ! cm
      real,parameter    ::  zdrop=10.0         ! cm
      real,parameter    ::  eps=0.6            ! parameter related to bubble formation
      real              ::  qdrop,s,phi,alpha1,vk1,vk2,alpharat   ! auxiliary parameters for bubble formation
      real              ::  sr_help            ! surface roughnes consistent with 10 m wind.
  !FD23012004

      !
      ! for albedo calculations
      real              :: snow, freesea, bare, desert
      real              :: e,es,wcr,wlmx,xland,ahelp,vgr,laihelp
      integer           :: i,j    ! auxiliary variables

      ! --- begin ---------------------------------------

      do j=1,nlat180
         do i=1,nlon360
            xland = lsmask_dat(iglbsfc)%data(i,j,1)/100.0       ! land-sea fraction directly from ECMWF
            ! the maximum values derived from ECMWF are more realistic
            laihelp=min(lai1(i,j),lai(i,j))

            !
            ! -- calculation of monthly snow cover fraction sd using
            !    constant critical snow depth
            !    alternatively this critical snow depth may be chosen as
            !    a linear function of ln(sr_ecm)
            !    B. v.d. Hurk (2002) suggests 0.015 m (=sncr) for z0<0.25
            !    and 1 m for z0>5m and log-linear in between in between.
            !    factor 0.9 is introduced to account for the fact that
            !    it is unlikely
            !    that 'high' vegetation is completely snow covered
            !
            ! FD25.03.2003
            snow_cover(i,j)=min(xland,sd_dat(iglbsfc)%data(i,j,1)/sncr)

            !
            ! -- calculation of wet skin fraction from the skin reservoir
            !    content src (prognostic variable in ECMWF)
            !    the vegetation fractions and their attributed LAI,
            !    Wlmax which is the maximum amount of water that can be held
            !    on one layer of leaves or bare ground, Wlmx is the
            !    maximum skin reservoir content
            !
            if ( xland > 0.0 ) then
               ! bare soil fraction small discrepancy when lakes are present
               bare=max(0.,1.-vgrat_high(i,j)-vgrat_low(i,j))
               wlmx=wlmax*(bare+laihelp)
               wet_skin(i,j)=min(1.,src_dat(iglbsfc)%data(i,j,1)/wlmx)
            else
               wet_skin(i,j)=1.0   !for sea  CMK bug 01-07-2003
            end if
            !
            ! -- calculation of water stress factor FWS with Wsmx is the
            !    field capacity.
            !
            !    Field capacity is defined as the maximum amount of water
            !    that an column of soil can hold
            !    against gravity 24-48 hours after wetting of the soil
            !    Wcr is a critical value, Wpwp is the permanent wilting point
            !    and Ws is the total amount of water available in the
            !    root zone (ECHAM3 manual)
            !
            fws(i,j)=1e-5
            if (xland > 0) then
               wcr=0.5*ewsmx_sat
               ! used ewsmx_sat instead of ewsmx, is more consistent
               ! with values of swvl1
               if ( swvl1_dat(iglbsfc)%data(i,j,1) > wpwp &
                        .and. swvl1_dat(iglbsfc)%data(i,j,1) < wcr ) &
                    fws(i,j)=(swvl1_dat(iglbsfc)%data(i,j,1)-wpwp)/(wcr-wpwp)
               if ( swvl1_dat(iglbsfc)%data(i,j,1) > wcr ) fws(i,j)=1.
            end if
            !
            ! -- Computation of relative humidity (2 m) out of the air and dew
            !    temperature at 2 m  which is used
            !
            es=exp(19.59*(t2m_dat(iglbsfc)%data(i,j,1)-tstar)/t2m_dat(iglbsfc)%data(i,j,1))
            e=exp(19.59*(1.-tstar/d2m_dat(iglbsfc)%data(i,j,1)))
            rh2m(i,j)=e/es
        !
        !-- Calculation of H2 deposition over arable field
        !   Sanderson et al., J. Atmos. Chem. 2000
        !   Yonemura et al., JGR 2000
        !   units: m/sec
        !
        ddepvel_h2(i,j) = min(10.e-4, max(1.e-7,(-41.39 * swvl1_dat(iglbsfc)%data(i,j,1) + 16.85) *1e-4))

            !
            ! calculate albedo (needed for photolysis rates) from
            ! different fractions
            !
            ! vgr: coverage by low and high vegetation
            vgr= vgrat_low(i,j)+vgrat_high(i,j)
            !
            ! --  if high vegetation is present and snow this may alter
            !     the effective snow albedo: let high vegetation prevail
            snow = snow_cover(i,j)- max(0.0,snow_cover(i,j)+vgrat_high(i,j)-1.0)

            bare = max(0.,1.0 - vgr - snow)
            ! soils with pH values larger than 7.3
            desert = soilph(i,j,3) + soilph(i,j,4)
            ! when more desert is present than bare land...
            desert = desert - max(0.0,desert-bare)
            bare = bare -desert
            freesea = max(0.,1.-xland-ci_dat(iglbsfc)%data(i,j,1))
            !
#ifndef without_photolysis
            !AJS: uv-vis albedo computed from land use;
            !AJS: in future, ecmwf field should be used:
            !AJS:   name   :  UV visible albedo for direct radiation
            !AJS:   abbrev :  ALUVP  ;     unit   :  0-1
            !AJS:   code   :  15     ;     table  :  128
            ags(i,j) = freesea*0.05 + ci_dat(iglbsfc)%data(i,j,1)*0.70 + &
                 xland*(desert*0.10+bare*0.05+vgr*0.01+snow*0.70)

            ! AS: make sure that it does not exceed 0.7 in cases where
            !     sea ice and lsmask are not fully consistent
            ags(i,j) = min(0.7,ags(i,j))
#endif

            if (freesea>0.01) then   !

               ! bubble bursting effect,see Hummelshoj, equation 10
               ! relationship by Wu (1988), note that Hummelshoj has not
               ! considered the cunningham factor which yields a different
               ! vb curve, with smaller values for small particles
               ! according to LG indeed 10 m windspeed (instead of 1 m windspeed in use in ECHAM5

               alpha(i,j)=MIN(1.0,MAX(1.e-10,1.7e-6*wind10m(i,j)**3.75))   ! set maximum!
               qdrop=5.*(100.*alpha(i,j))   !  100 is the flux of bubbles per cm^2/s (see Monohan(1988))

               bubble(i,j)=((100.*ustar_sea(i,j))**2.)/(100.*wind10m(i,j)) +  &
                             eff*(2.*pi*rdrop**2.)*(2.*zdrop)*(qdrop/alpha(i,j))

               !--- Correction of particle radius for particle growth close to the
               !    surface according to Fitzgerald, 1975, the relative humidity over
               !    the ocean is restricted to 98% (0.98) due to the salinity

               s=MIN(0.98,rh2m(i,j))

              !fd23012004 beta(i,j)=EXP((0.00077*s)/(1.009-s)) THIS term was present in ECHAM code !
              !; max. value reached for this parameter is 1.04 and is ignored here.

              phi=1.058-((0.0155*(s-0.97))/(1.02-s**1.4))
              alpha1=1.2*EXP((0.066*s)/(phi-s))
              vk1=10.2-23.7*s+14.5*s**2.
              vk2=-6.7+15.5*s-9.2*s**2.
              alpharat=1.-vk1*(1.-eps)-vk2*(1.-eps**2)
              alphae(i,j)=alpharat*alpha1

              !--- Over land no correction for large humidity close to the surface:

            else ! land surface
              alpha(i,j)=0.
              bubble(i,j)=0.
              alphae(i,j)=1.
            endif

         end do
      end do

      if ( okdebug ) write(*,*) 'after dd_cal_inisurf'

    end subroutine dd_calc_inisurf

    !--------------------
    !
    ! This subroutine calculates the surface resistance as
    ! a function of a series of resistances
    !
    !  purpose
    !  -------
    !  determine surface resistance "rsurf" for dry deposition
    !  calculations
    !
    !  external
    !  --------
    !
    !  reference
    !  ---------
    !  Ganzeveld and Lelieveld (1996) and references therein
    !
    !------------------------------------------------------------------
    !
    !  -- resistances and auxiliary variables
    !
    !------------------------------------------------------------------

    subroutine dd_calc_rs

      use binas     , only : vKarman, pi
      use chem_param, only : ndep, idep, ico
      use chem_param, only : ddep_diffrb, ddep_rsoil, ddep_rwat, ddep_rws
      use chem_param, only : ddep_rsnow , ddep_rmes , ddep_rcut, ddep_diffcf
      use chem_param, only : ico
      use toolbox   , only : coarsen_emission

      implicit none

      integer,parameter  :: avg_field = 1

      real, parameter :: dynvisc=1.789e-4*2. ! g cm-1 s-1 CHECKED FD OK, there is temp. dependence Perry p. 3-248.
                                             ! unit is g cm-1 s+1 FD
                                             ! checked with Seinfeld---> factor 2. came out (diameter ? radius)
      real, parameter :: cl=0.066*1e-4       ! mean free path [cm] (particle size also in cm)
      real, parameter :: bc= 1.38e-16        ! boltzman constant [g cm-2 s-1 K-1] (1.38e-23 J deg-1) =>binas
      real, parameter :: kappa=1.            ! shapefactor
      real, parameter :: visc=0.15           ! KINEMATIC molecular viscocity [cm2 s-1]
                                             ! this is also function of temperature FD

      real                             :: xland1,xland2,xland3,xland4
      real                             :: xwat1,xwat2,xsum
      real                             :: rstomx,rsveg,ra1
      real                             :: vdland1,vdland2,vdland3,vdland4
      real                             :: rssoil,rsws,vdwat1,vdwat2
      real                             :: rssnow,rveg,rleaf,rcanopy
      real                             :: w10,zrsnhno3,ustarh
      real                             :: cvsh,cvwh,evgrath,tsoilph
      real                             :: xland,ts1,laihelp
      real,dimension(:,:), allocatable :: rwatso4
      real,dimension(:,:), allocatable :: rsoilnh3,rsoilso2,rsoilso4
      real,dimension(:,:), allocatable :: rsnowhno3,rsnowso2
      !
      integer :: jt,j,i,jdep, irdep
      character(len=8) :: adum

      real                     :: zr, vd_land, vd_sea, um, dc, cunning, relax, ust_land, st_land
      real                     :: sc,  vb_land, vi_land,  ust_sea, st_sea, re
      real                     :: vbsea, visea, vkdaccsea, vkd_sea, vkd_land
      real                     :: densaer

      real, allocatable   ::  curr_diffrb(:), curr_rsoil(:), curr_rwat(:), curr_rws(:)
      real, allocatable   ::  curr_rsnow (:), curr_rmes(:) , curr_rcut(:), curr_diffcf(:)
      ! Openmp parameters
      integer             :: js, je


      ! --- begin ---------------------------

      !
      ! *** deposition
      !

      if ( ndep > 0 ) then

        allocate(rwatso4(nlon360,nlat180))
        allocate(rsoilnh3(nlon360,nlat180))
        allocate(rsoilso2(nlon360,nlat180))
        allocate(rsoilso4(nlon360,nlat180))
        allocate(rsnowhno3(nlon360,nlat180))
        allocate(rsnowso2(nlon360,nlat180))

        allocate( curr_diffrb(ndep) )
        allocate( curr_rsoil (ndep) )
        allocate( curr_rwat  (ndep) )
        allocate( curr_rws   (ndep) )
        allocate( curr_rsnow (ndep) )
        allocate( curr_rmes  (ndep) )
        allocate( curr_rcut  (ndep) )
        allocate( curr_diffcf(ndep) )


        !
        ! -- extension with the Wesely scheme, 1989
        !    (Atmospheric Environ.,1989)
        !    in which the resistances of trace gases are estimated from
        !    the reactivity relative to
        !    ozone and the dissolvation relativeto SO2. The deposition process of
        !    these two trace is used as a reference for the estimation.
        !
        ! calculate some tracer specific resistances
        !
        curr_diffrb = ddep_diffrb
        curr_rsoil  = ddep_rsoil
        curr_rwat   = ddep_rwat
        curr_rws    = ddep_rws
        curr_rsnow  = ddep_rsnow
        curr_rmes   = ddep_rmes
        curr_rcut   = ddep_rcut
        curr_diffcf = ddep_diffcf
        !
        do j=1,nlat180
           do i=1,nlon360
              ustarh=ustar_loc(i,j)

              ! -- calculation of the integrated resistance from the mass size
              !    distribution for rural continental aerosol with an unimodal distr.
              !    with the mean mass radius at about 0.4 um.
              !    (observations by Mehlmann (1986)
              !    as referenced in Warneck, 1988) and the friction velocity.
              !    Polynominal fit!
              !    Over land the surface resistance of bare soil and snow
              !    covered surfaces is calculated
              !
              ! -- following distributions are used:
              ! 1. deposition over land using  a rural continental size distribution
              !    i.e. mostly accumulation range aerosol
              ! 2. deposition over water using a marine size distribution
              !    i.e. bimodal distribution with a 30% coarse fraction
              !    fjd this is most relevant when explicit chemistry in seasalt
              !    is considered
              ! 3. deposition over water using rural continental size distribution
              !    the deposition of 'seasalt' sulfate may be calculated using
              !    the relation vd2=0.7*vd1+0.3*vdsssulfate
              !
              ! 1st distribution:
              rsoilso4(i,j) = max( 1., &
                   100./(0.08-0.57*ustarh+1.66*ustarh**2-0.36*ustarh**3) )
              ! 2nd distribution:
              ! rwatso4(i,j) =
              ! max(1.,100./(0.12-0.24*ustarh+5.25*ustarh**2 -1.84*ustarh**3))
              ! 3rd distribution:
              rwatso4(i,j)  = max( 1., &
                   100./(0.07-0.1*ustarh+2.1*ustarh**2 -0.20*ustarh**3) )
              !
              ! -- parameterization of snow/ice SO2 resistance as a function of the
              !    snow/ice temperature, based on observations by Dasch and Cadle
              !
              ts1=max(200.,t2m_dat(iglbsfc)%data(i,j,1))
              !
              ! FD25032003 the measurements are not completely consistent;
              ! put a lower
              ! limit of vd=0.10 cm/s for SO2 to avoid excessive accumulation
              ! if snow is melting high uptake
              !
              rsnowso2(i,j)=amin1(max(10.,10.**(-0.09*(ts1-273.)+2.4)),1.e+3)
              ! snow is melting changed (advise Wouter Greull) FD072003
              if ( ts1 > (273.+3.) .and. sshf_dat(iglbsfc)%data(i,j,1) > 10. ) rsnowso2(i,j)=50.

              !
              ! arbitrary attribution of soil resistance to NH3 deposition
              ! acid soils have lowest deposition
              !
              tsoilph=sum(soilph(i,j,1:5))
              rsoilnh3(i,j)=1e10
              if (tsoilph > 0.) &
                   rsoilnh3(i,j)=  max(25.,soilph(i,j,1)*25. +soilph(i,j,2)*25.&
                   +soilph(i,j,3)*200.+soilph(i,j,4)*200.+soilph(i,j,5)*100.)
              !
              ! -- Computation of rsoil for SO2 from soil pH three different
              !    rh classes
              !    The rsoil values for each class are determined out of
              !    regression and the average value of pH of the class.
              !    Concerning rh, a wet, dry and very dry class
              !    is discerned with the threshold value of 60% and 40%
              !
              rsoilso2(i,j)=1e10
              !
              ! -- for rh > 60 %
              !
              if ( tsoilph > 0. ) rsoilso2(i,j)=max(25.,(soilph(i,j,1)*115.+&
                   soilph(i,j,2)*65+soilph(i,j,3)*25.+ &
                   soilph(i,j,4)*25.+soilph(i,j,5)*70.)/tsoilph+&
                   amin1(max(0.,1000.*exp(269.-ts1)),1.e+5))

              ! -- for rh less than 60% and larger than 40 %

              if ( rh2m(i,j) < 0.6 .and. rh2m(i,j) > 0.4) &
                   !cmk    rsoilso2(i,j)=max(50.,(rsoilso2(i,j)*3.41-85.)+
                   !cmk amin1(max(0.,1000.*exp(269.-ts1)),1.e+5))
                   rsoilso2(i,j)=max(50.,rsoilso2(i,j)*3.41-85.)+ &
                   amin1(max(0.,1000.*exp(269.-ts1)),1.e+5)

              ! -- for rh less than 40 %

              if (rh2m(i,j).le.0.4) &
                   !cmk    rsoilso2(i,j)=max(50.,amin1(1000.,(rsoilso2(i,j)*3.41-&
                   !cmk    85.+((0.4-rh2m(i,j))/0.4)*1.e+5)+&
                   rsoilso2(i,j)=max(50.,amin1(1000.,(rsoilso2(i,j)*3.41-85.+ &
                   ((0.4-rh2m(i,j))/0.4)*1.e+3)+&
                   ! 1e3, see paper Laurens, JGR
                   amin1(max(0.,1000.*exp(269.-ts1)),1.e+5)))

              ! -- Temperature correction term for HNO3 above snow surface and ice
              !    (Wesely, 1989), recomputation from K to 0C

              rsnowhno3(i,j)=amin1(max(10.,1000.*exp(269.-ts1)),1.e+5)
              ! snow is melting changed (advise Wouter Greull) FD072003
              if ( ts1 > (273.+3.) .and. sshf_dat(iglbsfc)%data(i,j,1) > 10. ) rsnowhno3(i,j)=50.
              !
              !
           end do !nlon
        end do !nlat


        !
        ! ***
        !

        vd11(:,:,:) = 1e-10
        !CMK rsurf(:,:,:)=1e+5
        !
        !  -- Loop for tracers, all timesteps
        !
        do jdep=1,ndep
            jt = idep(jdep)
            !
            !  -- Only if a value for DIFFCF (diffusivity) is defined, the program
            !   calculates a surface resistance
            !
            if ( curr_diffcf(jdep) > 1e-5 ) then
                do j=1,nlat180
                    do i=1,nlon360

                        xland = lsmask_dat(iglbsfc)%data(i,j,1)/100.0
                        ! laihelp: the max values derived from ECMWF are more realistic
                        laihelp=min(lai(i,j),lai1(i,j))
                        !   -- Computation of stomatal resistance for component X,
                        !      correction based on differences in molecular
                        !      diffusion of H2O and X and the water
                        !      stress is also considered, FWS

                        rstomx=curr_diffcf(jdep)*rstom(i,j)/fws(i,j)

                        !   -- Calculation of mesophyll resistance of NO
                        !      and NO2 as function of
                        !      the stomatal resistance of ozone

                        rleaf=(1./((1./curr_rcut(jdep))+(1./(rstomx+curr_rmes(jdep)))))
                        ! linear upscaling from leaf scale to canopy scale
                        ! applying the LAI derived from Olson

                        rcanopy=rleaf/max(1e-5,laihelp)
                        rveg=(1./((1./(rahcan(i,j)+rb(i,j)*curr_diffrb(jdep)+curr_rsoil(jdep)))+ &
                             (1./rcanopy)))

                        !  -- Exception for CO: Use Sanderson et al. parameterization
                        !     CO dry dep. scaled from H2 dry dep., using soil wetness.
                        !     Note: This soil resistance is critical one, so one may
                        !     neglect other terms (cuticle, boundary layer, ...)
                        if (jt == ico) rveg = 1./(ddepvel_h2(i,j) * 0.6 )

                        !-- Computation of surface resistance Rs (s m-1) above land
                        !   Vd for surface with vegetation and already incorporated
                        !   is the vegetation boudanry layer resistance

                        rsveg=rveg+rb(i,j)*curr_diffrb(jdep)

                        !
                        !-- Rs for surface with bare soil
                        !
                        rssoil=curr_rsoil(jdep)+rb(i,j)*curr_diffrb(jdep)
                        !
                        !-- Wet skin fraction,
                        !   It is assumed that the wet skin fraction
                        !   mainly consists of vegetation thus laminar
                        !   resistance for vegetation may be applied
                        !
                        rsws=curr_rws(jdep)+rb(i,j)*curr_diffrb(jdep)
                        !
                        !-- Snow coverage
                        !
                        rssnow=curr_rsnow(jdep)+rb(i,j)*curr_diffrb(jdep)

                        !
                        !-- land surface deposition velocity
                        !

                        cvsh=snow_cover(i,j) - &
                             max(0.0,snow_cover(i,j)+vgrat_high(i,j)-1.0)

                        !cmk: need to correct the rsoil resistance here.
                        !     fraction will become bare soil, which in the
                        !     vegetation deposition calculation
                        !     will result in a too low resistance,
                        !     since the 'soil' part will be snow covered!

                        cvwh=min(xland,wet_skin(i,j) )
                        evgrath=min(xland,vgrat_low(i,j)+vgrat_high(i,j))

                        ra1=raero(i,j)
                        ! snow covered land fraction
                        xland1=cvsh
                        vdland1=1./(rssnow+ra1)
                        ! wet skin covered land fraction (not covered by snow)
                        xland2=max(0.,cvwh-xland1)
                        vdland2=1./(rsws+ra1)
                        ! vegetation covered land fraction
                        ! (not covered by snow and wet skin)
                        xland3=max(0.,evgrath-xland1-xland2)
                        vdland3=1./(rsveg+ra1)
                        ! bare soil covered land fraction
                        ! (landfraction not covered by snow, wet skin, or vegetation)
                        xland4=max(0.,xland-xland1-xland2-xland3)
                        vdland4=1./(rssoil+ra1)

                        xwat1=min(1-xland,ci_dat(iglbsfc)%data(i,j,1))
                        vdwat1=1./(curr_rsnow(jdep)+rb(i,j)*curr_diffrb(jdep)+ra1)
                        xwat2 = max(0.,1.-xland-ci_dat(iglbsfc)%data(i,j,1))
                        vdwat2=1./(curr_rwat(jdep)+rb(i,j)*curr_diffrb(jdep)+ra1)

                        xsum=xland1+xland2+xland3+xland4+xwat1+xwat2
                        !
                        !-- Computation of deposition velocity
                        !
                        vd11(i,j,jdep)=xland1*vdland1+xland2*vdland2+xland3*vdland3+&
                             xland4*vdland4+xwat1*vdwat1+xwat2*vdwat2

                    end do !End of loop longitude
                end do  !End of loop latitude

                adum = names(jt)
                i = len_trim(adum)

                if ( okdebug ) call dd_field_statistics('vd'//adum(1:i),vd11(:,:,jdep), nlon360,nlat180)

            end if !  (curr_diffcf(jdep) > 1e-5)

        end do   !End of loop tracer

        deallocate(rwatso4)
        deallocate(rsoilnh3)
        deallocate(rsoilso2)
        deallocate(rsoilso4)
        deallocate(rsnowhno3)
        deallocate(rsnowso2)

        deallocate( curr_diffrb )
        deallocate( curr_rsoil  )
        deallocate( curr_rwat   )
        deallocate( curr_rws    )
        deallocate( curr_rsnow  )
        deallocate( curr_rmes   )
        deallocate( curr_rcut   )
        deallocate( curr_diffcf )

      end if  ! ndep > 0

      if ( okdebug ) write(*,*) 'dd_calc_rs: end'

    end subroutine dd_calc_rs

  end subroutine dd_surface_fields


  ! ***


#ifndef without_photolysis
  subroutine dd_coarsen_vd( vd11, ags, status )
#else
  subroutine dd_coarsen_vd( vd11, status )
#endif

    use dims      , only : nlon360, nlat180
    use dims      , only : okdebug, nregions
    use chem_param, only : ndep, idep, vd_ncopy, vd_copy_itarget, vd_copy_isource
    use chem_param, only : names
    use toolbox   , only : coarsen_emission
    use toolbox   , only : escape_tm
#ifndef without_photolysis
    use photolysis_data, only : phot_dat
#endif

    implicit none

    ! --- in/out -------------------------------

    real, intent(inout)   ::  vd11(:,:,:)
#ifndef without_photolysis
    real, intent(inout)   ::  ags(:,:)
#endif
    integer, intent(out)  ::  status

    ! --- const -------------------------------

    character(len=*), parameter  ::  rname = 'dd_coarsen_vd'

    integer,parameter  :: avg_field = 1

    ! --- local -------------------------------

    integer             ::  i,j, region
    integer             ::  jt,jdep
    !character(len=8)    ::  adum
    !character(len=2)    ::  bdum
    real, allocatable   ::  vdhelp(:,:)

    ! --- begin ------------------------------

    allocate(vdhelp(nlon360,nlat180))
    !
    ! --
    ! Scale the surface resistance of a number of trace gases and aerosols
    ! NOx deposition for all NOx components separately and scaling
    ! of NOx afterwards
    !

    ! *** vd(HNO4) = ( vd(NO2) + vd(H2O2) ) / 2.0

    do jdep=1,ndep
       jt = idep(jdep)
       do j=1,nlat180
          do i=1,nlon360
             vdhelp(i,j)=vd11(i,j,jdep)
          end do
       end do
       call coarsen_emission('vd',nlon360,nlat180,vdhelp,vd_temp,avg_field)
       do region = 1,nregions
          vd(region,jt)%surf(:,:) = vd_temp(region)%surf(:,:)

          !if ( okdebug ) then
          !   adum=names(jt)
          !   write(bdum,'(i2.2)') region
          !   i=len_trim(adum)
          !   !cmk  call dumpfield(0,'vd.hdf',&
          !   !cmk     vd(region,jt)%surf(:,:),'vd_'//adum(1:i)//bdum)
          !end if

       end do


    end do !jdep
    deallocate(vdhelp)

    ! copy fields:
    do jdep = 1, vd_ncopy
      do region = 1, nregions
        vd(region,vd_copy_itarget(jdep))%surf = vd(region,vd_copy_isource(jdep))%surf
      end do
    end do

#ifndef without_photolysis
    ! coarsen ags for photolysis...(temp in vd_temp)
    call coarsen_emission('ags',nlon360,nlat180,ags,vd_temp,avg_field)
    do region = 1,nregions
       ! store coarsend albedo in photolysis data:
       phot_dat(region)%albedo = vd_temp(region)%surf
       ! update albedo statistics:
       !JEW: phot_dat(region)%ags_av = phot_dat(region)%ags_av + phot_dat(region)%albedo
       !JEW: phot_dat(region)%nalb_av = phot_dat(region)%nalb_av + 1
    end do
#endif

    ! ok
    status = 0

  end subroutine dd_coarsen_vd


  ! ***


  subroutine dd_field_statistics(name,field,ix,jx)
    !-----------------------------------------------
    !
    ! Purpose:
    ! -------
    ! this subroutine calculate the min,mean,max of a real field
    !
    ! External
    ! --------
    ! none
    !
    ! Reference
    ! ---------
    ! none
    !------------------------------------
    !
    implicit none

    character(len=*),intent(in) :: name
    integer,intent(in) :: ix,jx
    real,dimension(ix,jx),intent(in) :: field
    integer :: i,j,ntel_non_zero
    real :: maxf,minf,meanf,mean_non_zero
    maxf=-1e20
    minf=1e12
    meanf=0.
    mean_non_zero=0.
    ntel_non_zero=0
    do i=1,ix
       do j=1,jx
          meanf=meanf+field(i,j)
          maxf=max(maxf,field(i,j))
          minf=min(minf,field(i,j))
          if (field(i,j).ne.0) then
             ntel_non_zero=ntel_non_zero+1
             mean_non_zero=mean_non_zero+field(i,j)
          end if
       end do
    end do
    meanf=meanf/ix/jx
    if (ntel_non_zero > 0) mean_non_zero= mean_non_zero/ntel_non_zero
    write(6,'(a,": ",4(a3,1x,f12.5,1x))') &
         trim(name),'max',maxf,'min',minf,'mean',meanf,'mn0',mean_non_zero

  end subroutine dd_field_statistics



  subroutine dd_field_statistics_i8(name,field,ix,jx)
    !------------------------------------
    !
    ! Purpose:
    ! -------
    ! this subroutine calculate the min,mean,max of a field of int8
    !
    ! External
    ! --------
    ! none
    !
    ! Reference
    ! ---------
    ! none
    !------------------------------------

    implicit none

    character(len=*),intent(in) :: name
    integer,intent(in) :: ix,jx
    integer(kind=1),dimension(ix,jx),intent(in) :: field
    integer :: i,j,ntel_non_zero
    real :: maxf,minf,meanf,mean_non_zero
    maxf=-1e20
    minf=1e12
    meanf=0.
    mean_non_zero=0.
    ntel_non_zero=0
    do i=1,ix
       do j=1,jx
          meanf=meanf+field(i,j)
          maxf=max(maxf,real(field(i,j)))
          minf=min(minf,real(field(i,j)))
          if (field(i,j).ne.0) then
             ntel_non_zero=ntel_non_zero+1
             mean_non_zero=mean_non_zero+field(i,j)
          end if
       end do
    end do
    meanf=meanf/ix/jx
    if (ntel_non_zero > 0) mean_non_zero= mean_non_zero/ntel_non_zero
    write(6,'(a10,4(a3,1x,1pe10.3))') &
         name,'max',maxf,'min',minf,'mean',meanf,'mn0',mean_non_zero

  end subroutine dd_field_statistics_i8


end module dry_deposition

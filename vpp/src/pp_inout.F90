!### macro's #####################################################
!
#define PRINTLINE write (*,'("DEBUG :: file ", a,", module ", a, ", line ", i5)') __FILE__, rname, __LINE__
#define IF_NOTOK_RETURN(action) if (status/=0) then; write (gol,'("in ",a)') rname; call goErr; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; write (gol,'("in ",a)') rname; call goErr; action; return; end if
!
!#################################################################

module pp_inout

  ! --- used modules -------------------------

  use go_print, only : gol, goErr, goPr
  use string_functions
  use pp_mpi,   only : myid, print_mpi

  ! --- in/out -----------------------------

  implicit none

  private

  public :: read_optim_file !, read_output_file
  public :: read_eigenvectors
  public :: write_output_file
  public :: write_output_grid_file
  public :: save_step, read_step, clean_temp_dir !, step_file_exists

  ! --- const ------------------------------

  character(len=*), parameter       :: mname = 'pp_inout'
  double precision, parameter       :: netcdf_fill = -1.0D100

  ! ---- var -------------------------------

contains

!===========================================================================================================
!===========================================================================================================

  subroutine check_netcdf_error(io_status)

    use netcdf

    implicit none

    integer, intent(in) :: io_status

    if (io_status /= NF90_NOERR) then
        write(0,'("Error from netcdf library :: ", a)') nf90_strerror(io_status)
        stop
    end if

  end subroutine check_netcdf_error

  subroutine clean_temp_dir

    use pp_data,    only : vpp_paths

    implicit none

    character(len=512)  :: file_pattern

    if (myid == 0) then
        write(file_pattern, '(a, "/temp_store")') trim(vpp_paths%outputdir)
        call system('rm -rf '//trim(file_pattern))
    end if

  end subroutine clean_temp_dir

  subroutine check_dir(file_name)
    !---------------------------------------------------------------
    ! Check if the directory for a file exists or not, and if not, create it
    !---------------------------------------------------------------
    ! I/O
    character(len=*), intent(in)    :: file_name
    ! Local
    character(len=512)              :: dir_name
    logical                         :: dir_exists
    integer                         :: sep_pos
    ! Begin

    sep_pos = index(file_name, '/', .true.)
    ! If the file refers to the current folder or the root folder, no need to do anything more
    if (sep_pos .gt. 1) then
        dir_name = file_name(1:sep_pos-1)
        inquire(file=trim(dir_name)//'/.', exist=dir_exists)
        if (.not. dir_exists) call system('mkdir -p '//trim(dir_name))
    end if

  end subroutine check_dir

  subroutine step_filename(mode, tracer, cpu, fname)

    use pp_data,    only : vpp_paths

    implicit none

    integer, intent(in)             :: tracer, cpu
    character(len=4), intent(in)    :: mode
    character(len=*), intent(out)   :: fname

    ! file name should be something like 'tracer_01_apri_cpu_004.nc
    write(fname, '(a, "/temp_store/tracer_", i2.2, "_", a4, "_cpu_", i3.3, ".nc")') trim(vpp_paths%outputdir), tracer, mode, cpu

  end subroutine step_filename

  function step_file_exists(mode, tracer, cpu)

    implicit none

    character(len=4), intent(in)    :: mode ! can be 'apri' or 'apos'
    integer, intent(in)             :: tracer, cpu
    logical                         :: step_file_exists
    character(len=512)              :: fname

    call step_filename(mode, tracer, cpu, fname)
    inquire(file=trim(fname), exist=step_file_exists)

  end function step_file_exists

  subroutine save_step(mode, tracer, cpu, iter, total_iter, var_component)
    ! Save intermediate step in calculation of var_apri and var_apos, to a temporary folder

    ! --- modules ---------------------------------------------
    use netcdf
    !use go_date,    only : timestamp_print
    !use pp_data,    only : vpp_verbose

    implicit none

    ! --- in/out ----------------------------------------------
    character(len=4), intent(in)    :: mode ! can be 'apri' or 'apos'
    integer, intent(in)             :: tracer, cpu, iter, total_iter
    double precision, intent(in)    :: var_component(:)

    ! --- const -----------------------------------------------
    character(len=*), parameter     :: rname = mname//'/save_step'

    ! --- local -----------------------------------------------
    character(len=512)              :: fname
    integer                         :: n_cat, nc_id, io_stat, var_id, tracker_var_id, cat_dimid, iter_dimid, io_status
    !character(len=128)              :: date_str
    logical                         :: file_exist

    ! --- start -----------------------------------------------

    call step_filename(mode, tracer, cpu, fname)
    call check_dir(fname)

    write(*,'(a, " called with ",a)') rname, trim(fname)

    n_cat = size(var_component)

    inquire(file=trim(fname), exist=file_exist)
    write(*,'("file ",a," exists: ",l1)') trim(fname), file_exist

    if (file_exist) then
        io_stat = nf90_open(fname, NF90_WRITE, nc_id)
        call check_netcdf_error(io_status)
        io_stat = nf90_inq_varid(nc_id, 'var_component', var_id)
        call check_netcdf_error(io_status)
        io_stat = nf90_inq_varid(nc_id, 'iter_filled', tracker_var_id)
        call check_netcdf_error(io_status)
    else
        io_stat = nf90_create(fname, or(NF90_CLOBBER, NF90_NETCDF4), nc_id)
        call check_netcdf_error(io_status)
        write(*,'("File ",a," created")') trim(fname)
        io_stat = nf90_def_dim(nc_id, 'n_cat', n_cat, cat_dimid)
        call check_netcdf_error(io_status)
        write(*,'("dimension n_cat created in ",a)') trim(fname)
        io_stat = nf90_def_dim(nc_id, 'iters', total_iter, iter_dimid)
        call check_netcdf_error(io_status)
        write(*,'("dimension iters created in ",a)') trim(fname)
        io_stat = nf90_def_var(nc_id, 'var_component', NF90_DOUBLE, (/ iter_dimid, cat_dimid /), var_id)
        call check_netcdf_error(io_status)
        write(*,'("variable var_component created in ",a)') trim(fname)
        io_stat = nf90_def_var_fill(nc_id, var_id, 0, netcdf_fill)
        call check_netcdf_error(io_status)
        write(*,'("variable var_component filled in ",a)') trim(fname)
        io_stat = nf90_def_var(nc_id, 'iter_filled', NF90_BYTE, iter_dimid, tracker_var_id)
        call check_netcdf_error(io_status)
        write(*,'("variable iter_filled created in ",a)') trim(fname)
        io_stat = nf90_def_var_fill(nc_id, tracker_var_id, 0, 0)
        call check_netcdf_error(io_status)
        write(*,'("variable iter_filled filled in ",a)') trim(fname)
        io_stat = nf90_enddef(nc_id)
        call check_netcdf_error(io_status)
        write(*,'("File ",a," created with all dimensions and variables")') trim(fname)
    end if

    io_stat = nf90_put_var(nc_id, var_id, var_component, (/ iter, 1 /), (/ 1, n_cat /))
    call check_netcdf_error(io_status)
    write(*,'("var_component written to file ",a)') trim(fname)
    io_stat = nf90_put_var(nc_id, tracker_var_id, (/ 1 /), (/ iter /), (/ 1 /))
    call check_netcdf_error(io_status)
    write(*,'("index ", i6, " of iter_filled set to 1 in file ",a)') iter, trim(fname)

    io_stat = nf90_close(nc_id)
    call check_netcdf_error(io_status)

    !if (vpp_verbose) then
        !write(date_str, '(a, " : saved ", a4, " itr = ", i3, ", i_reg = ", i3, ", i_mo = ", i3, ", i_eigen = ", i3)') &
            !rname, mode, itr, i_reg, i_mo, i_eigen
        !call timestamp_print(date_str)
    !end if

  end subroutine save_step

  function read_step(mode, tracer, cpu, iter, var_component)
    ! --- modules ---------------------------------------------
    use netcdf
    !use go_date,    only : timestamp_print
    !use pp_data,    only : vpp_verbose

    implicit none

    ! --- in/out ----------------------------------------------
    character(len=4), intent(in)    :: mode ! can be 'apri' or 'apos'
    integer, intent(in)             :: tracer, cpu, iter
    double precision, intent(out)   :: var_component(:)
    logical                         :: read_step
    !character(len=128)              :: date_str

    ! --- const -----------------------------------------------
    character(len=*), parameter     :: rname = mname//'/read_step'

    ! --- local -----------------------------------------------
    character(len=512)              :: fname
    integer                         :: n_cat, nc_id, var_id, tracker_var_id, dim_id, max_iters, io_status
    integer(1)                      :: iter_filled(1)

    ! --- start -----------------------------------------------

    call step_filename(mode, tracer, cpu, fname)
    inquire(file=trim(fname), exist=read_step)

    if (.not. read_step) return

    io_status = nf90_open(fname, NF90_NOWRITE, nc_id)
    call check_netcdf_error(io_status)

    ! check if the iter requested is less than the maximum iter
    io_status = nf90_inq_dimid(nc_id, 'iters', dim_id)
    call check_netcdf_error(io_status)
    io_status = nf90_inquire_dimension(nc_id, dim_id, len=max_iters)
    call check_netcdf_error(io_status)
    if (iter > max_iters) then
        io_status = nf90_close(nc_id)
        write(0,'(a, "  :: requested iteration ", i10, " from ", a, ", maximum iteration possible is ", i10)') rname, iter, trim(fname), max_iters
        read_step = .false.
        stop
    end if

    if (.not. read_step) return

    io_status = nf90_inq_varid(nc_id, 'var_component', var_id)
    call check_netcdf_error(io_status)
    io_status = nf90_inq_varid(nc_id, 'iter_filled', tracker_var_id)
    call check_netcdf_error(io_status)

    io_status = nf90_get_var(nc_id, var_id, var_component, (/ iter, 1 /), (/ 1, size(var_component) /))
    call check_netcdf_error(io_status)
    io_status = nf90_get_var(nc_id, tracker_var_id, iter_filled, (/ iter /), (/ 1 /))
    call check_netcdf_error(io_status)

    ! check if this iteration was previously filled
    read_step = (iter_filled(1) .eq. 1)

    io_status = nf90_close(nc_id)


            !if (vpp_verbose) then
                !write(date_str, '(a, " : read in ", a4, " itr = ", i3, ", i_reg = ", i3, ", i_mo = ", i3, ", i_eigen = ", i3)') &
                    !rname, mode, itr, i_reg, i_mo, i_eigen
                !call timestamp_print(date_str)
            !end if


  end function read_step

  subroutine read_optim_file( fname, ident, emis_data, field_type, status )
    !-----------------------------------------------------------------------
    ! Read tracer emission file (for all regions)
    ! Return 'jch4', dimensions (n_hor,n_month,n_cat)
    !
    ! Convert emissions from kg s-1 to Tg per time step
    !-----------------------------------------------------------------------

    ! --- modules ---------------------------------------------

    use pp_data,                   only : var4d_info, em_cat_info
    use pp_data,                   only : vec2ll, tracer_names
    use pp_data,                   only : Temis_data
    use file_netcdf
    use netcdf,                    only : NF90_NOERR
    use go_date,                   only : operator(<=), operator(==), operator(-), rTotal, TDate, Set

    implicit none
    ! --- in/out ----------------------------------------------

    character(len=*), intent(in)    :: fname, ident
    type(Temis_data), intent(inout) :: emis_data(:)
    character(len=2)                :: field_type ! 'em' for emission, 'er' for error
    integer, intent(out)            :: status

    ! --- const -----------------------------------------------

    character(len=*), parameter        :: rname = mname//'/read_optim_file'

    ! --- local -----------------------------------------------

    integer                     :: nc_id, region, i_hor, i_mo, io_status, reg_group, tr_group
    integer                     :: cat_group, category, t1(6), t2(6), n_time, num_secs, itr
    real, allocatable           :: jch4_temp(:,:,:)
    integer(2), allocatable     :: time_start(:,:), time_end(:,:)
    type(TDate)                 :: d1, d2
    logical                     :: file_exist
    character(len=512)          :: print_string

    ! --- begin -----------------------------------------------

    write(print_string,'(a, " :: reading ", a, " from ", a)') rname, trim(ident), trim(fname)
    call print_mpi(print_string)

    ! The structure of the file to read is:
    !
    ! dimensions:
    !    itime = 6 ;
    !    eigenvalues = 42 ;
    ! variables:
    !    double eigenvalues(eigenvalues) ;
    ! group: region_1 {
    !    dimensions:
    !       latitude = 45 ;
    !       longitude = 60 ;
    !    group: category_11 {
    !       dimensions:
    !           nt = 2 ;
    !       variables:
    !           short time_start(nt, itime) ;
    !           short time_end(nt, itime) ;
    !           double poste_emission(nt, latitude, longitude) ;
    !           double prior_emission(nt, latitude, longitude) ;
    !       }
    !   group: category_12 {
    !       dimensions:
    !           nt = 20 ;
    !       variables:
    !           short time_start(nt, itime) ;
    !           short time_end(nt, itime) ;
    !           double poste_emission(nt, latitude, longitude) ;
    !           double prior_emission(nt, latitude, longitude) ;
    !       }
    !    }
    ! group: region_2 {
    !    dimensions:
    !       latitude = 90 ;
    !       longitude = 120 ;
    !    group: category_21 {
    !       dimensions:
    !           nt = 4 ;
    !       variables:
    !           short time_start(nt, itime) ;
    !           short time_end(nt, itime) ;
    !           double poste_emission(nt, latitude, longitude) ;
    !           double prior_emission(nt, latitude, longitude) ;
    !       }
    !    }
    !
    ! The structure of emis_data is:
    !
    ! type(Temis_data) :: emis_data(var4d_info%n_hor)
    ! type Temis_data
    !   integer                                           :: n_cat, region
    !   type(Ttime_series_cat), allocatable, dimension(:) :: cat_data
    ! end type Temis_data
    ! type Ttime_series_cat
    !   double precision, allocatable, dimension(:) :: emis_data
    !   type(T_Time_Profile), pointer                  :: time_prof
    !   type(T_Em_Cat_Info), pointer                   :: cat_info
    ! end type Ttime_series_cat
    !
    ! time_prof points to the appropriate em_cat_info(region)%cat(category)%time_profile,
    ! and cat_info points to the appropriate em_cat_info(region)%cat(category)

    inquire(file=trim(fname), exist=file_exist)
    if (.not. file_exist) then
        call print_mpi(rname//" :: "//trim(fname)//" does not exist")
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    nc_id = nc_open(trim(fname), 'r', io_status)

    do region = 1, var4d_info%nregions
        ! read group per region
        reg_group = nc_get_group(nc_id, var4d_info%region_name(region), io_status)
        do itr = 1, var4d_info%ntracers
            tr_group = nc_get_group(reg_group, trim(tracer_names(itr)), io_status)
            do category = 1, var4d_info%tracer(itr)%ncat(region)
                ! read categories for each group
                cat_group = nc_get_group(tr_group, em_cat_info(region)%tracer(itr)%cat(category)%name, io_status)
                jch4_temp  = nc_read_var(cat_group, ident) ! n_lon x n_lat x n_time
                time_start = nc_read_var(cat_group, 'time_start') ! 6 x n_time
                time_end   = nc_read_var(cat_group, 'time_end') ! 6 x n_time
                n_time = nc_get_dim(cat_group, 'nt')
                ! calculate the number of seconds per time step
                do i_mo = 1, n_time
                    t1 = time_start(:,i_mo)
                    t2 = time_end(:,i_mo)
                    call Set(d1, time6=t1)
                    call Set(d2, time6=t2)
                    num_secs = rTotal( d2-d1, 'sec' )
                    jch4_temp(:,:,i_mo) = num_secs * jch4_temp(:,:,i_mo) * 1.0D-9 ! convert to Teragrams per timestep
                    if (field_type == 'er') then
                        ! If this is an operation to read an error field, and a category is not optimized, then set the errors to zero
                        if (.not. em_cat_info(region)%tracer(itr)%cat(category)%optimize) jch4_temp(:,:,i_mo) = 0.0
                    end if
                end do
                ! transfer from lat-lon space to state space
                do i_hor = 1, var4d_info%n_hor
                    if ( vec2ll(i_hor)%region /= region ) cycle
                    emis_data(i_hor)%tracer(itr)%cat_data(category)%emis_data = jch4_temp(vec2ll(i_hor)%i,vec2ll(i_hor)%j,:)
                end do
                deallocate( jch4_temp )
                deallocate(time_start, time_end)
            end do ! categories
        end do ! tracers
    end do ! regions

    call nc_close(nc_id)

    status = 0

  end subroutine read_optim_file

  subroutine write_output_grid_file(file_name, status)
      ! Write grid-scale emissions and errors to a file

    ! --- modules ---------------------------------------------
    use pp_data,        only : var4d_info, n_unique_cats, grid_emis, num_grids, tracer_names
    use pp_data,        only : unique_cat_names, cat_optimize, vpp_tasks
    use go_date,        only : Get, SystemDate, TDate
    use file_netcdf
    use netcdf

    implicit none

    ! --- in/out ----------------------------------------------
    character(len=*), intent(in)     :: file_name
    integer, intent(out)             :: status

    ! --- const -----------------------------------------------
    character(len=*), parameter      :: rname = mname//'/write_output_grid_file'

    ! --- local -----------------------------------------------
    integer                          :: nc_id, grid_grp, tracer_grp, i_grid, itr, nlat, nlon, i, j, io_stat
    integer                          :: n_cat, logic_var, grp_id
    character(len=512)               :: group_name, attr_name, attr_value
    real(4), allocatable             :: lon_array(:), lat_array(:)
    real, allocatable                :: intensive_var(:,:,:)
    integer                          :: int_time(6)
    type(TDate)                      :: wt

    ! --- begin -----------------------------------------------

    status = 0

    nc_id = nc_open(file_name, 'c', status)
    IF_NOTOK_RETURN(status=1)

    ! Write attributes
    call nc_set_attrs(nc_id, 'contents', 'Emissions aggregated over rectangular grids', status)
    IF_NOTOK_RETURN(status=1)

    do i_grid = 1, num_grids
        write(group_name, '("grid_", i3.3)') i_grid
        grid_grp = nc_create_group(nc_id, trim(group_name))

        ! Create lats, lons and times
        nlat = grid_emis(i_grid)%num_lat
        nlon = grid_emis(i_grid)%num_lon
        allocate(lon_array(nlon+1))
        allocate(lat_array(nlat+1))
        do i = 1, nlon+1
            lon_array(i) = grid_emis(i_grid)%lonmin + (i-1)*grid_emis(i_grid)%dlon
        end do
        do j = 1, nlat+1
            lat_array(j) = grid_emis(i_grid)%latmin + (j-1)*grid_emis(i_grid)%dlat
        end do

        call nc_create_dim(grid_grp, 'lats', nlat, status)
        IF_NOTOK_RETURN(status=1)
        call nc_create_dim(grid_grp, 'lons', nlon, status)
        IF_NOTOK_RETURN(status=1)
        call nc_create_dim(grid_grp, 'lat_edges', nlat+1, status)
        IF_NOTOK_RETURN(status=1)
        call nc_create_dim(grid_grp, 'lon_edges', nlon+1, status)
        IF_NOTOK_RETURN(status=1)

        call nc_dump_var(grid_grp, 'lat_edges', (/'lat_edges'/), lat_array(:))
        call nc_dump_var(grid_grp, 'lon_edges', (/'lon_edges'/), lon_array(:))

        call Get(grid_emis(i_grid)%t_start, time6=int_time)
        io_stat = nf90_put_att(grid_grp, NF90_GLOBAL, 'time_start', int_time)
        if (io_stat /= NF90_NOERR) then
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if

        call Get(grid_emis(i_grid)%t_end, time6=int_time)
        io_stat = nf90_put_att(grid_grp, NF90_GLOBAL, 'time_end', int_time)
        if (io_stat /= NF90_NOERR) then
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if

        deallocate(lat_array, lon_array)

        ! Now write the flux data, each tracer in its own group
        do itr = 1, var4d_info%ntracers
            tracer_grp = nc_create_group(grid_grp, trim(tracer_names(itr)))

            n_cat = n_unique_cats(itr)
            call nc_create_dim(tracer_grp, 'categories', n_cat+1)

            ! Write the category names
            do i = 1, n_cat
                write(attr_name, '("category_", i2.2)') i
                write(attr_value, '(a)') unique_cat_names(itr)%cat_name(i)
                io_stat = nf90_put_att(tracer_grp, NF90_GLOBAL, trim(attr_name), trim(attr_value))
                logic_var = 0
                if (cat_optimize(itr)%optim(i)) logic_var = 1
                write(attr_name, '("category_", i2.2, "_optimize")') i
                io_stat = nf90_put_att(tracer_grp, NF90_GLOBAL, trim(attr_name), logic_var)
            end do
            write(attr_name, '("category_", i2.2)') n_unique_cats(itr)+1
            io_stat = nf90_put_att(tracer_grp, NF90_GLOBAL, trim(attr_name), 'sum of all categories')

            ! We will write the results in both intensive and extensive units. First, extensive.
            grp_id = nc_create_group(tracer_grp, 'extensive')
            io_stat = nf90_put_att(grp_id, NF90_GLOBAL, 'units', 'Tg '//trim(tracer_names(itr))//' per grid cell over time interval')

            if (vpp_tasks%apri) &
                call nc_dump_var(grp_id, 'prior_emis', (/'lons      ', 'lats      ', 'categories'/), &
                grid_emis(i_grid)%flux(itr)%prior_emis(1:nlon,1:nlat,1:n_cat+1))
            if (vpp_tasks%apos) &
                call nc_dump_var(grp_id, 'poste_emis', (/'lons      ', 'lats      ', 'categories'/), &
                grid_emis(i_grid)%flux(itr)%poste_emis(1:nlon,1:nlat,1:n_cat+1))
            if (vpp_tasks%apricov) &
                call nc_dump_var(grp_id, 'prior_error', (/'lons      ', 'lats      ', 'categories'/), &
                sqrt(grid_emis(i_grid)%flux(itr)%prior_err(1:nlon,1:nlat,1:n_cat+1)))
            if (vpp_tasks%aposcov) &
                call nc_dump_var(grp_id, 'poste_error', (/'lons      ', 'lats      ', 'categories'/), &
                sqrt(grid_emis(i_grid)%flux(itr)%poste_err(1:nlon,1:nlat,1:n_cat+1)))

            ! Now, intensive.
            grp_id = nc_create_group(tracer_grp, 'intensive')
            io_stat = nf90_put_att(grp_id, NF90_GLOBAL, 'units', 'grams '//trim(tracer_names(itr))//' per square meter per day')

            allocate(intensive_var(nlon, nlat, n_cat+1))
            ! We need to do the variables one by one. Convert from Tg tracer/grid cell/time period to
            ! grams tracer/m^2/day.
            if (vpp_tasks%apri) then
                do i = 1, n_cat+1
                    intensive_var(:,:,i) = 1.0D12 * grid_emis(i_grid)%flux(itr)%prior_emis(:,:,i)/grid_emis(i_grid)%area/grid_emis(i_grid)%dt_day
                end do
                call nc_dump_var(grp_id, 'prior_emis', (/'lons      ', 'lats      ', 'categories'/), &
                    intensive_var(1:nlon,1:nlat,1:n_cat+1))
            end if

            if (vpp_tasks%apos) then
                do i = 1, n_cat+1
                    intensive_var(:,:,i) = 1.0D12 * grid_emis(i_grid)%flux(itr)%poste_emis(:,:,i)/grid_emis(i_grid)%area/grid_emis(i_grid)%dt_day
                end do
                call nc_dump_var(grp_id, 'poste_emis', (/'lons      ', 'lats      ', 'categories'/), &
                    intensive_var(1:nlon,1:nlat,1:n_cat+1))
            end if

            if (vpp_tasks%apricov) then
                do i = 1, n_cat+1
                    intensive_var(:,:,i) = 1.0D12 * sqrt(grid_emis(i_grid)%flux(itr)%prior_err(:,:,i)) / &
                        grid_emis(i_grid)%area/grid_emis(i_grid)%dt_day
                end do
                call nc_dump_var(grp_id, 'prior_error', (/'lons      ', 'lats      ', 'categories'/), &
                    intensive_var(1:nlon,1:nlat,1:n_cat+1))
            end if

            if (vpp_tasks%aposcov) then
                do i = 1, n_cat+1
                    intensive_var(:,:,i) = 1.0D12 * sqrt(grid_emis(i_grid)%flux(itr)%poste_err(:,:,i)) / &
                        grid_emis(i_grid)%area/grid_emis(i_grid)%dt_day
                end do
                call nc_dump_var(grp_id, 'poste_error', (/'lons      ', 'lats      ', 'categories'/), &
                    intensive_var(1:nlon,1:nlat,1:n_cat+1))
            end if

            deallocate(intensive_var)

        end do ! itr

    end do ! i_grid

    wt = SystemDate()
    write(attr_value, '(i4.4, "-", i2.2, "-", i2.2, " ", i2.2, ":", i2.2, ":", i2.2)') &
        wt%year, wt%month, wt%day, wt%hour, wt%minute, wt%sec
    io_stat = nf90_put_att(nc_id, NF90_GLOBAL, 'creation_time', trim(attr_value))

    call nc_close(nc_id, status)
    IF_NOTOK_RETURN(status=1)

    status = 0

  end subroutine write_output_grid_file

!  subroutine read_output_file(fname, field, status)
!    ! We might want to split the calculation of APRI error from the calculation of APOS error, again due to NOAA's
!    ! draconian eight hour wall clock limit. If so, we need a routine to read in previously calculate APRI errors.

!    ! --- modules ---------------------------------------------
!    use pp_data, only   : n_reg, n_agg_time, n_unique_cats
!    use file_netcdf

!    implicit none
!    ! --- in/out ----------------------------------------------
!    character(len=*), intent(in)    :: fname
!    real, intent(inout)             :: field(:,:,:)
!    integer, intent(out)            :: status
!    ! --- const -----------------------------------------------
!    character(len=*), parameter     :: rname = mname//'/read_output_file'
!    ! --- local -----------------------------------------------
!    integer                         :: nc_id, tgrp_id
!    real, allocatable               :: dummy_3d(:,:,:)
!    logical                         :: file_exist
!    ! --- begin -----------------------------------------------

!    inquire(file=trim(fname), exist=file_exist)

!    if (.not. file_exist) then
!        status = 1
!        return
!    end if

!    nc_id = nc_open(fname, 'r', status)
!    IF_NOTOK_RETURN(status=1)
!    tgrp_id = nc_get_group(nc_id, trim(tracer), status)
!    IF_NOTOK_RETURN(status=1)

!    dummy_3d = nc_read_var(tgrp_id, 'field', status)
!    IF_NOTOK_RETURN(status=1)

!    call nc_close(nc_id)

!    ! Check if the shape is correct, should be n_reg x n_agg_time x (n_unique_cats+1)
!    if (size(dummy_3d, 1) /= n_reg) then
!        write(0,'(a,"/",a,"/field is not of the right shape")') trim(fname), trim(tracer)
!        write(0,'("Expected ", i3, " along axis 1, read ", i3)') n_reg, size(dummy_3d, 1)
!        status = 1
!        deallocate(dummy_3d)
!        return
!    end if

!    if (size(dummy_3d, 2) /= n_agg_time) then
!        write(0,'(a,"/",a,"/field is not of the right shape")') trim(fname), trim(tracer)
!        write(0,'("Expected ", i3, " along axis 2, read ", i3)') n_agg_time, size(dummy_3d, 2)
!        status = 1
!        deallocate(dummy_3d)
!        return
!    end if

!    if (size(dummy_3d, 3) /= n_unique_cats+1) then
!        write(0,'(a,"/",a,"/field is not of the right shape")') trim(fname), trim(tracer)
!        write(0,'("Expected ", i3, " along axis 3, read ", i3)') n_unique_cats+1, size(dummy_3d, 3)
!        status = 1
!        deallocate(dummy_3d)
!        return
!    end if

!    field = dummy_3d
!    deallocate(dummy_3d)
!    status = 0

!  end subroutine read_output_file

  subroutine write_output_file(fname, field, status, full_cov, take_sqrt_in, xtrace_corr)
    !-----------------------------------------------------------------------
    ! Write post processing field (aggregated prior/posterior emissions/errors)
    ! to file `fname`
    !----------------------------------------------------------

    ! --- modules ---------------------------------------------
    !use pp_data, only : reg_rect_info, n_reg_rectangular
    use pp_data, only : n_unique_cats, unique_cat_names, n_agg_time, agg_time_info, cat_optimize, inreg_names
    use pp_data, only : reg_t3_info, n_reg_transcom, n_reg, n_corr_reg
    use pp_data, only : corr_apri, corr_apos, reg_areas, var4d_info, tracer_names, n_agg_time_corr
    use pp_data, only : corr_dual_apos, n_agg_time_xtrac, xtrac_agg_times, corr_agg_times, corr_reg_indices
    use pp_types,only : Tcov_output
    use go_date, only : Pretty_print, Get, SystemDate, TDate
    use netcdf
    use file_netcdf

    implicit none

    ! --- in/out ----------------------------------------------
    character(len=*), intent(in)     :: fname
    type(Tcov_output), intent(in)    :: field(:)
    integer, intent(out)             :: status
    logical, intent(in), optional    :: full_cov, take_sqrt_in, xtrace_corr

    ! --- const -----------------------------------------------
    character(len=*), parameter      :: rname = mname//'/write_output_file_3d'
    integer, parameter               :: ndims = 3
    character(len=8), parameter, dimension(ndims) :: dimname = (/ 'region  ','times   ','category'/)
    ! --- local -----------------------------------------------
    integer                          :: i, j, nc_id, io_status, logic_var, tgrp_id, itr, ntrace, tr1, tr2, tr_comb
    character(len=2)                 :: s
    character(len=256)               :: attr_name, dummyString
    integer, allocatable             :: date_array(:,:)
    real, allocatable                :: field_per_unit(:,:,:) ! the field per unit time per unit area
    real, allocatable                :: write_2d(:,:)
    logical                          :: take_sqrt
    character(len=80)                :: tr_pair_group
    type(TDate)                      :: wt
    character(len=:), allocatable    :: all_region_names
    integer                          :: max_regname_len, regname_len
    character(len=1), allocatable    :: reg_name_array(:,:)

    ! --- begin -----------------------------------------------

    if (present(take_sqrt_in)) then
        take_sqrt = take_sqrt_in
    else
        take_sqrt = .false.
    end if

    nc_id = nc_open(fname, 'c', status)
    IF_NOTOK_RETURN(status=1)

    ! Write attributes
    call nc_set_attrs(nc_id, 'contents', 'Aggregated 4D-Var field', status)
    IF_NOTOK_RETURN(status=1)
    io_status = nf90_put_att(nc_id, NF90_GLOBAL, 'n_reg', n_reg)
    if (io_status /= NF90_NOERR) status=1
    IF_NOTOK_RETURN(status=1)
    !io_status = nf90_put_att(nc_id, NF90_GLOBAL, 'n_reg_rectangular', n_reg_rectangular)
    !if (io_status /= NF90_NOERR) status=1
    !IF_NOTOK_RETURN(status=1)
    io_status = nf90_put_att(nc_id, NF90_GLOBAL, 'n_reg_transcom', n_reg_transcom)
    if (io_status /= NF90_NOERR) status=1
    IF_NOTOK_RETURN(status=1)

    if(n_reg_transcom > 0) then
        max_regname_len = 0
        do i = 1, n_reg_transcom
            max_regname_len = max(max_regname_len, len(trim(reg_t3_info(i)%reg_transcom_name)))
        end do
        call nc_create_dim(nc_id, 'region', n_reg_transcom, status)
        IF_NOTOK_RETURN(status=1)
        call nc_create_dim(nc_id, 'max_regname_length', max_regname_len, status)
        IF_NOTOK_RETURN(status=1)
        allocate(reg_name_array(max_regname_len, n_reg_transcom))
        do i = 1, n_reg_transcom
            regname_len = len(trim(reg_t3_info(i)%reg_transcom_name))
            do j = 1, regname_len
               reg_name_array(j,i) = reg_t3_info(i)%reg_transcom_name(j:j)
            end do
            do j = regname_len+1, max_regname_len
               reg_name_array(j,i) = ''
            end do
            !write(*,'("region ", i0, " = ")',advance='no') i
            !do j = 1, max_regname_len
               !write(*,'(a1)',advance='no') reg_name_array(j,i)
            !end do
            !write(*,'(", should be ", a)') trim(reg_t3_info(i)%reg_transcom_name)
        end do
        call nc_dump_var(nc_id, 'region_names', (/'max_regname_length', 'region            '/), reg_name_array(:,:))
        deallocate(reg_name_array)
        !call string_concat(reg_t3_info(:)%reg_transcom_name, all_region_names, ',')
        !io_status = nf90_put_att(nc_id, NF90_GLOBAL, 'reg_transcom_names', all_region_names)
        !if (io_status /= NF90_NOERR) status=1
        !IF_NOTOK_RETURN(status=1)
    end if

    ! Create an extra dimension for the time components
    call nc_create_dim(nc_id, 'date_comps', 6, status)
    IF_NOTOK_RETURN(status=1)

    ntrace = var4d_info%ntracers

    do itr = 1, ntrace

        tgrp_id = nc_create_group(nc_id, trim(tracer_names(itr)))

        ! Write the category names
        do i = 1, n_unique_cats(itr)
            write(attr_name, '("category_", i2.2)') i
            write(dummyString, '(a)') unique_cat_names(itr)%cat_name(i)
            io_status = nf90_put_att(tgrp_id, NF90_GLOBAL, trim(attr_name), trim(dummyString))
            logic_var = 0
            if (cat_optimize(itr)%optim(i)) logic_var = 1
            write(attr_name, '("category_", i2.2, "_optimize")') i
            io_status = nf90_put_att(tgrp_id, NF90_GLOBAL, trim(attr_name), logic_var)
        end do
        write(attr_name, '("category_", i2.2)') n_unique_cats(itr)+1
        io_status = nf90_put_att(tgrp_id, NF90_GLOBAL, trim(attr_name), 'sum_of_all_categories')

        ! Dimensions
        do i = 1, ndims
            call nc_create_dim(tgrp_id, dimname(i), size(field(itr)%d3, i), status)
            IF_NOTOK_RETURN(status=1)
        end do

        if (present(full_cov) .and. var4d_info%optimize(itr)) then
            ! An extra time dimension for correlations
            call nc_create_dim(tgrp_id, 'corr_times', n_agg_time_corr(itr), status)
            IF_NOTOK_RETURN(status=1)
            ! And an extra space dimension
            call nc_create_dim(tgrp_id, 'corr_regs', n_corr_reg, status)
            IF_NOTOK_RETURN(status=1)
            ! Write the correlation time periods
            allocate(date_array(6,n_agg_time_corr(itr)))
            do i = 1, n_agg_time_corr(itr)
                call Get(corr_agg_times(itr)%agg_times(i)%t_start, time6=date_array(:,i))
            end do
            call nc_dump_var(tgrp_id, 'corr_time_start', (/'date_comps', 'corr_times'/), date_array(:,:))
            do i = 1, n_agg_time_corr(itr)
                call Get(corr_agg_times(itr)%agg_times(i)%t_end, time6=date_array(:,i))
            end do
            call nc_dump_var(tgrp_id, 'corr_time_end', (/'date_comps', 'corr_times'/), date_array(:,:))
            deallocate(date_array)
            ! Also write the correlation regions

            max_regname_len = 0
            do i = 1, n_corr_reg
               max_regname_len = max(max_regname_len, len(trim(inreg_names(corr_reg_indices(i)))))
            end do
            call nc_create_dim(tgrp_id, 'max_regname_length', max_regname_len, status)
            IF_NOTOK_RETURN(status=1)
            allocate(reg_name_array(max_regname_len, n_corr_reg))
            do i = 1, n_corr_reg
               regname_len = len(trim(inreg_names(corr_reg_indices(i))))
               reg_name_array(1:regname_len,i) = trim(inreg_names(corr_reg_indices(i)))
            end do
            call nc_dump_var(tgrp_id, 'correlation_regions', (/'max_regname_length', 'corr_regs         '/), reg_name_array(:,:))
            deallocate(reg_name_array)
            !call string_concat(inreg_names(corr_reg_indices(:)), all_region_names, ',')
            !io_status = nf90_put_att(tgrp_id, NF90_GLOBAL, 'correlation_regions', all_region_names)
            !if (io_status /= NF90_NOERR) status=1
            !IF_NOTOK_RETURN(status=1)
        end if

        ! Write the aggregation time periods
        allocate(date_array(6,n_agg_time(itr)))
        do i = 1, n_agg_time(itr)
            call Get(agg_time_info(itr)%agg_times(i)%t_start, time6=date_array(:,i))
        end do
        call nc_dump_var(tgrp_id, 'time_start', (/'date_comps', 'times     '/), date_array(:,:))
        do i = 1, n_agg_time(itr)
            call Get(agg_time_info(itr)%agg_times(i)%t_end, time6=date_array(:,i))
        end do
        call nc_dump_var(tgrp_id, 'time_end', (/'date_comps', 'times     '/), date_array(:,:))
        deallocate(date_array)

        ! depending on whether take_srqt is true or not, store the square root of the field, or the field itself
        if (take_sqrt) then
            call nc_dump_var(tgrp_id, 'field', dimname, sqrt(field(itr)%d3(1:n_reg,1:n_agg_time(itr),1:n_unique_cats(itr)+1)), (/'unit'/), &
                (/'Tg '//trim(tracer_names(itr))//' per region per time window'/))
        else
            call nc_dump_var(tgrp_id, 'field', dimname, field(itr)%d3(1:n_reg,1:n_agg_time(itr),1:n_unique_cats(itr)+1), (/'unit'/), &
                (/'Tg '//trim(tracer_names(itr))//' per region per time window'/))
        end if

        ! now calculate the field per unit area per unit time
        ! for practical reasons, this will be grams tracer / m^2 / day
        ! field is in Tg tracer / region / time period
        allocate(field_per_unit(n_reg,n_agg_time(itr),n_unique_cats(itr)+1))
        do i = 1, n_reg
            do j = 1, n_agg_time(itr)
                if (take_sqrt) then
                    field_per_unit(i,j,:) = sqrt(field(itr)%d3(i,j,:)) * 1.0D12 / reg_areas(i) / agg_time_info(itr)%agg_times(j)%dt_day
                else
                    field_per_unit(i,j,:) = field(itr)%d3(i,j,:) * 1.0D12 / reg_areas(i) / agg_time_info(itr)%agg_times(j)%dt_day
                end if
            end do
        end do
        call nc_dump_var(tgrp_id, 'field_intensive', dimname, field_per_unit(1:n_reg,1:n_agg_time(itr),1:n_unique_cats(itr)+1), (/'unit'/), &
            (/'grams '//trim(tracer_names(itr))//' per square meter per day'/))
        deallocate(field_per_unit)

        ! The logical variable 'full_cov' controls whether correlations get written. If 'full_cov' is not present, then no
        ! correlation gets written. If 'full_cov' is present and False, then the prior correlation gets written. If 'full_cov'
        ! is present and True, then the posterior correlation gets written.
        if (present(full_cov) .and. var4d_info%optimize(itr)) then
            if (full_cov) then
                call nc_dump_var(tgrp_id, 'corr_apos', (/'corr_regs ','corr_times','corr_regs ','corr_times'/), corr_apos(itr)%d4(:,:,:,:))
            else
                call nc_dump_var(tgrp_id, 'corr_apri', (/'corr_regs ','corr_times','corr_regs ','corr_times'/), corr_apri(itr)%d4(:,:,:,:))
            end if
        end if

    end do ! itr

    if (present(xtrace_corr)) then
        if (xtrace_corr) then
            tr_comb = 0
            do tr1 = 1, ntrace
                do tr2 = tr1+1, ntrace
                    tr_comb = tr_comb + 1

                    if (.not. var4d_info%optimize(tr1)) cycle
                    if (.not. var4d_info%optimize(tr2)) cycle

                    write(tr_pair_group, '(a,":",a)') trim(tracer_names(tr1)), trim(tracer_names(tr2))
                    tgrp_id = nc_create_group(nc_id, trim(tr_pair_group))

                    ! create the dimensions
                    call nc_create_dim(tgrp_id, 'times', n_agg_time_xtrac, status)
                    call nc_create_dim(tgrp_id, 'region', n_corr_reg, status)

                    ! write the aggregation times
                    allocate(date_array(6,n_agg_time_xtrac))
                    do i = 1, n_agg_time_xtrac
                        call Get(xtrac_agg_times(i)%t_start, time6=date_array(:,i))
                    end do
                    call nc_dump_var(tgrp_id, 'time_start', (/'date_comps', 'times     '/), date_array(:,:))
                    do i = 1, n_agg_time_xtrac
                        call Get(xtrac_agg_times(i)%t_end, time6=date_array(:,i))
                    end do
                    call nc_dump_var(tgrp_id, 'time_end', (/'date_comps', 'times     '/), date_array(:,:))
                    deallocate(date_array)

                    ! Also write the regions
                    call string_concat(inreg_names(corr_reg_indices(:)), all_region_names, ',')
                    io_status = nf90_put_att(tgrp_id, NF90_GLOBAL, 'correlation_regions', all_region_names)
                    if (io_status /= NF90_NOERR) status=1
                    IF_NOTOK_RETURN(status=1)

                    allocate(write_2d(n_corr_reg,n_agg_time_xtrac))
                    write_2d = corr_dual_apos(tr_comb,:,:)
                    call nc_dump_var(tgrp_id, 'corr_apos', (/'region', 'times '/), write_2d(:,:))
                    deallocate(write_2d)

                    write(*,'("Wrote correlation between ", a, " and ", a, " to ", a)') &
                        trim(tracer_names(tr1)), trim(tracer_names(tr2)), trim(fname)

                end do ! tr2
            end do ! tr1
        end if
    end if

    wt = SystemDate()
    write(dummyString, '(i4.4, "-", i2.2, "-", i2.2, " ", i2.2, ":", i2.2, ":", i2.2)') &
        wt%year, wt%month, wt%day, wt%hour, wt%minute, wt%sec
    io_status = nf90_put_att(nc_id, NF90_GLOBAL, 'creation_time', trim(dummyString))

    call nc_close(nc_id, status)
    IF_NOTOK_RETURN(status=1)

    status = 0
  end subroutine write_output_file

!  subroutine write_output_file_4d(fname, field, status)
!    !-----------------------------------------------------------------------
!    ! Write post processing field (aggregated prior/posterior emissions/errors)
!    ! to file `fname`
!    !----------------------------------------------------------

!    ! --- modules ---------------------------------------------
!    use pp_data, only : n_unique_cats, unique_cat_names, n_agg_time, agg_time_info, tracer
!    use pp_data, only : reg_rect_info, n_reg_rectangular, reg_t3_info, n_reg_transcom, n_reg, eig_sys
!    use go_date, only : Pretty_print
!    use netcdf
!    use file_netcdf
!    ! --- in/out ----------------------------------------------
!    character(len=*), intent(in)     :: fname
!    real, intent(in)                   :: field(eig_sys%eigen_start:eig_sys%eigen_end,n_reg,n_agg_time,n_unique_cats+1)
!    integer, intent(out)              :: status
!    ! --- const -----------------------------------------------
!    character(len=*), parameter      :: rname = mname//'/write_output_file_4d'
!    integer, parameter                :: ndims = 4
!    character(len=8), parameter, dimension(ndims) :: dimname = (/ 'eigmodes', 'region  ','times   ','category'/)
!    ! --- local -----------------------------------------------
!    integer                           :: i, nc_id, io_status, j, tgrp_id
!    character(len=2)                  :: s
!    character(len=256)                :: attr_name, dummyString
!    logical                           :: file_exist
!    ! --- begin -----------------------------------------------

!    inquire(file=trim(fname), exist=file_exist)

!    if (.not. file_exist) then
!        ! new file, needs some attributes to be written
!        nc_id = nc_open(fname, 'c', status)
!        IF_NOTOK_RETURN(status=1)

!        ! Write attributes
!        call nc_set_attrs(nc_id, 'contents', 'Partial contribution to apos covariance per eigenmode', status)
!        IF_NOTOK_RETURN(status=1)
!        call nc_set_attrs(nc_id, 'units', 'Tg^2 tracer per time window per region', status)
!        IF_NOTOK_RETURN(status=1)
!        io_status = nf90_put_att(nc_id, NF90_GLOBAL, 'n_reg', n_reg)
!        if (io_status /= NF90_NOERR) status=1
!        IF_NOTOK_RETURN(status=1)
!        io_status = nf90_put_att(nc_id, NF90_GLOBAL, 'n_reg_rectangular', n_reg_rectangular)
!        if (io_status /= NF90_NOERR) status=1
!        IF_NOTOK_RETURN(status=1)
!        io_status = nf90_put_att(nc_id, NF90_GLOBAL, 'n_reg_transcom', n_reg_transcom)
!        if (io_status /= NF90_NOERR) status=1
!        IF_NOTOK_RETURN(status=1)

!        if(n_reg_rectangular > 0) then
!            io_status = nf90_put_att(nc_id, NF90_GLOBAL, 'reg_rect_names', trim(string_concat(reg_rect_info(:)%name, ',')))
!            if (io_status /= NF90_NOERR) status=1
!            IF_NOTOK_RETURN(status=1)
!        end if

!        if(n_reg_transcom > 0) then
!            io_status = nf90_put_att(nc_id, NF90_GLOBAL, 'reg_transcom_names', trim(string_concat(reg_t3_info(:)%reg_transcom_name, ',')))
!            if (io_status /= NF90_NOERR) status=1
!            IF_NOTOK_RETURN(status=1)
!        end if

!    else
!        ! file already exists, open in append mode
!        nc_id = nc_open(fname, 'a', status)
!        IF_NOTOK_RETURN(status=1)

!    end if

!    tgrp_id = nc_create_group(nc_id, trim(tracer))

!    ! Write the aggregation time periods
!    do i = 1, n_agg_time
!        write(attr_name, '("aggregate_time_", i2.2)') i
!        write(dummyString, '(a, " to ", a)') trim(Pretty_print(agg_time_info(i)%t_start)), trim(Pretty_print(agg_time_info(i)%t_end))
!        io_status = nf90_put_att(tgrp_id, NF90_GLOBAL, trim(attr_name), trim(dummyString))
!    end do

!    ! Write the category names
!    do i = 1, n_unique_cats
!        write(attr_name, '("category_", i2.2)') i
!        write(dummyString, '(a)') unique_cat_names(i)
!        io_status = nf90_put_att(tgrp_id, NF90_GLOBAL, trim(attr_name), trim(dummyString))
!    end do
!    write(attr_name, '("category_", i2.2)') n_unique_cats+1
!    io_status = nf90_put_att(tgrp_id, NF90_GLOBAL, trim(attr_name), 'sum_of_all_categories')

!    ! Dimensions
!    do i = 1, ndims
!        call nc_create_dim(tgrp_id, dimname(i), size(field, i), status)
!        IF_NOTOK_RETURN(status=1)
!    end do

!    ! eigenvalues
!    call nc_dump_var(tgrp_id, 'eigenvals', (/'eigmodes'/), eig_sys%eigvals(eig_sys%eigen_start:eig_sys%eigen_end))
!    ! contribution to apos covariance
!    call nc_dump_var(tgrp_id, 'field', dimname, field(eig_sys%eigen_start:eig_sys%eigen_end,1:n_reg,1:n_agg_time,1:n_unique_cats+1))

!    call nc_close(nc_id, status)
!    IF_NOTOK_RETURN(status=1)

!    status = 0

!  end subroutine write_output_file_4d

!===========================================================================================================
!===========================================================================================================

  subroutine read_eigenvectors( fname, status )
    !-----------------------------------------------------------------------
    ! Read eigenvalues and eigenvectors from CONGRAD file
    !
    ! Input:
    !  o fname
    !
    ! Output:
    !  o status         status =  0: ok
    !                   status = -1: eig_sys%eigen_start < 1 or eig_sys%eigen_end > n_eigen
    !                   status >  0: error
    !
    ! Convert eigenvector from kg s-1 to Tg period-1
    !-----------------------------------------------------------------------

    ! --- modules ---------------------------------------------

    use file_netcdf
    use pp_data,                   only : var4d_info, vec2ll, em_cat_info, eig_sys, tracer_names
    use go_date,                   only : operator(<=), operator(==), operator(-), rTotal, TDate, Set

    implicit none
    ! --- in/out ----------------------------------------------

    character(len=*), intent(in)         :: fname
    integer, intent(out)                 :: status

    ! --- const -----------------------------------------------

    character(len=*), parameter        :: rname = mname//'/read_eigenvectors'

    ! --- local -----------------------------------------------
    integer                 :: i_eigen, io_status, nc_id, reg_grp, cat_grp, i_time, itr
    integer                 :: i_hor, category, region, n_eigen, n_time, t2(6), t1(6)
    integer                 :: num_secs, tgrp_id
    real, allocatable       :: eigvals(:), eigvecs(:,:,:,:)
    logical                 :: file_exist
    integer(2), allocatable :: time_start(:,:), time_end(:,:)
    type(TDate)             :: d1, d2

    ! --- begin -----------------------------------------------
    status = 0

    inquire(file=trim(fname), exist=file_exist)
    if (.not. file_exist) then
        call print_mpi(rname//" :: "//trim(fname)//" does not exist")
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    nc_id   = nc_open(fname,'r',io_status)
    n_eigen = nc_get_dim(nc_id,'eigenvalues',io_status)
    if ( eig_sys%n_eigen /= n_eigen ) then
       status = 1
       IF_NOTOK_RETURN(status=1)
    end if

    eigvals = nc_read_var(nc_id,'eigenvalues')
    eig_sys%eigvals(:) = eigvals(1:eig_sys%n_eigen)

    do region = 1, var4d_info%nregions
        ! read group per region
        reg_grp = nc_get_group(nc_id, var4d_info%region_name(region), io_status)
        do itr = 1, var4d_info%ntracers
            tgrp_id = nc_get_group(reg_grp, trim(tracer_names(itr)), io_status)
            do category = 1, var4d_info%tracer(itr)%ncat(region)
                ! read categories for each group
                cat_grp = nc_get_group(tgrp_id, em_cat_info(region)%tracer(itr)%cat(category)%name, io_status)
                eigvecs = nc_read_var(cat_grp, 'eigenvectors')
                time_start = nc_read_var(cat_grp, 'time_start') ! 6 x n_time
                time_end   = nc_read_var(cat_grp, 'time_end') ! 6 x n_time
                n_time = nc_get_dim(cat_grp, 'nt')
                ! calculate the number of seconds per time step
                do i_time = 1, n_time
                    t1 = time_start(:,i_time)
                    t2 = time_end(:,i_time)
                    call Set(d1, time6=t1)
                    call Set(d2, time6=t2)
                    num_secs = rTotal( d2-d1, 'sec' )
                    eigvecs(:,:,i_time,:) = num_secs * eigvecs(:,:,i_time,:) * 1.0D-9 ! convert to Teragrams of tracer per timestep
                end do
                ! transfer from lat-lon space to state space
                do i_hor = 1, var4d_info%n_hor
                    if ( vec2ll(i_hor)%region /= region ) cycle
                    do i_eigen = 1, eig_sys%n_eigen
                        eig_sys%eigvecs(i_eigen,i_hor)%tracer(itr)%cat_data(category)%emis_data = eigvecs(vec2ll(i_hor)%i,vec2ll(i_hor)%j,:,i_eigen)
                    end do
                end do
                deallocate(eigvecs, time_start, time_end)
            end do ! category
        end do ! tracer
    end do ! region

    call nc_close(nc_id)

    deallocate( eigvals )

    status = 0

  end subroutine read_eigenvectors

!===========================================================================================================
!===========================================================================================================

end module pp_inout

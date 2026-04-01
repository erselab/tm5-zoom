!### macro's #####################################################
!
#define IF_NOTOK_RETURN(action) if (status/=0) then; write (gol,'("in ",a)') rname; call goErr; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; write (gol,'("in ",a)') rname; call goErr; action; return; end if
!
!#################################################################

module pp_data

  ! --- used modules -------------------------

  use go_print,      only : gol, goErr
  use go_time,       only : T_Time_Profile, T_Time_Window
  use go_date,       only : TDate, TIncrDate
  use pp_types
  use pp_mpi,        only : myid

  ! --- in/out -----------------------------

  implicit none

  private

  ! public routines
  public :: pp_Init, pp_Done, partition_iters

  ! public types
  public :: Tvec2ll
  public :: Temis_data !, Treg_rect_info

  ! public parameters
  public :: rcfile

  ! public variables
  public :: vpp_verbose, coastal_thresh, vpp_save_steps
  !public :: reg_rect_info, n_reg_rectangular
  public :: vpp_tasks, reg_t3_info, vpp_paths, var4d_info, em_cat_info, vec2ll, hor_cor, time_cor
  public :: n_reg, n_reg_transcom, x_apri, dx_apri, x_apos, dx_apos, eig_sys, MAX_FILENAME_LEN
  public :: inreg, in_period, inreg_names, reg_areas, reg_land_oce
  public :: n_agg_time, agg_time_info, n_unique_cats, unique_cat_names, cat_optimize
  public :: emis_apos, emis_apri, cov_apos, corr_apos, cov_apri, corr_apri, var_apri, var_apos, corr_dual_apos, cov_dual_apos
  ! for cross-tracer correlations, we use variables in_period_dual, xtrac_agg_times and n_agg_time_xtrac
  public :: tracer_names, xtrac_agg_times, n_agg_time_xtrac, in_period_dual, corr_reg_indices
  ! for correlations within one single tracer, we use variables called corr_agg_times, n_agg_time_corr, and in_period_corr
  public :: corr_agg_times, n_agg_time_corr, in_period_corr, indices_per_region, n_corr_reg
  ! for aggregations over rectangular grids
  public :: num_grids, grid_emis, in_period_grid

  ! --- const ------------------------------

  character(len=*), parameter   :: mname = 'pp_data'
  character(len=512)            :: rcfile

  ! ---- var --------------------------------

  ! Paths
  type(Tpaths)                      :: vpp_paths

  ! mapping from 4DVar state vector to latlon grid
  type(Tvec2ll), allocatable        :: vec2ll(:) ! should be number of pixels, over all regions

  ! 4DVar variables
  type(Tvar4d_info)                 :: var4d_info
  type(T_Tracers_Info), allocatable, target :: em_cat_info(:)    ! (ntrace)

  ! Aggregation regions
  integer                                :: n_reg             ! regions
  !integer                                :: n_reg_rectangular ! rectangular regions
  integer                                :: n_reg_transcom    ! TRANSCOM regions
  !type(Treg_rect_info), allocatable      :: reg_rect_info(:)  ! rectangular regions
  type(Treg_transcom_info), allocatable, target  :: reg_t3_info(:)    ! TRANSCOM-3 regions
  logical                                :: process_t3_regions
  character(len=256)                     :: t3_region_file_name
  type(Tagg_period), allocatable, target :: in_period(:)      ! dimension(ntracers)
  type(Tagg_period), allocatable, target :: in_period_dual(:) ! dimension (ntracers)
  integer, allocatable                   :: n_unique_cats(:)  ! dimension ntracers
  type(Tcat_names), allocatable          :: unique_cat_names(:) ! dimension ntracers
  type(Tcat_optimize), allocatable       :: cat_optimize(:)   ! dimension ntracers

  real, allocatable                :: inreg(:,:)        ! region definitions
  real, allocatable                :: reg_areas(:)      ! area of each region
  integer(1), allocatable          :: reg_land_oce(:)   ! whether a region is purely land (1), purely ocean (0), or mixed/unknown
  character(len=128), allocatable  :: inreg_names(:)    ! region names

  ! Error correlations
  integer                                   :: n_spc        ! # different spatial correlation lengths
  type(Tcorr_space), allocatable, target    :: hor_cor(:)   ! one for each category optimized
  type(Tcorr_time), allocatable, target     :: time_cor(:)  ! one for each cateogry optimized

  ! Prior/posterior emissions/errors on model grid
  type(Temis_data), allocatable    :: x_apri(:), dx_apri(:), x_apos(:), dx_apos(:)

  ! Eigenvectors from the conjugate gradient method
  type(Teigensystem)               :: eig_sys

  ! Tasks to perform
  type(Tvpp_tasks) :: vpp_tasks

  ! Aggregated prior/posterior emissions/errors
  type(Tcov_output), allocatable    :: emis_apri(:), var_apri(:), emis_apos(:), var_apos(:)
  type(Tcorr_output), allocatable   :: corr_apos(:), corr_apri(:), cov_apos(:), cov_apri(:)
  ! Structures to hold cross-tracer correlations, to be allocated one per tracer pair
  real, allocatable                 :: corr_dual_apos(:,:,:), cov_dual_apos(:,:,:)

  integer, allocatable              :: n_agg_time(:)
  type(Tagg_time_info), allocatable :: agg_time_info(:) ! dimension num_tracers

  type(Tregion_data), allocatable, target :: region_data(:)

  ! variables for evaluating cross-tracer correlations
  type(Tagg_time_info_per_tracer), allocatable :: xtrac_agg_times(:) ! the cross-tracer aggregation times are common for all tracer pairs
  integer :: n_agg_time_xtrac

  ! variables for evaluating correlations within one tracer
  type(Tagg_time_info), allocatable      :: corr_agg_times(:) ! dimension num_tracers
  integer, allocatable                   :: n_agg_time_corr(:) ! dimension num_tracers
  type(Tagg_period), allocatable, target :: in_period_corr(:) ! dimension num_tracers

  ! For multi-tracers, store the tracer names and numbers somewhere
  character(len=8), allocatable :: tracer_names(:)

  ! For each spatial region to aggregate over, calculate and store the indices from 1...n_hor which contribute to it
  type(Titer_map), allocatable  :: indices_per_region(:)

  ! Posterior correlations are only evaluated for a fixed set of spatial regions
  integer, allocatable          :: corr_reg_indices(:)
  integer                       :: n_corr_reg

  ! Aggregations over rectangular grids
  type(Tgrid_emis), allocatable, target     :: grid_emis(:) ! num_grids
  integer                                   :: num_grids
  type(Tagg_period), allocatable, target    :: in_period_grid(:) ! num_tracers
  ! In the rc file, we will define a set of grids over which to aggregate. Each grid will have a lat/lon extent and division
  ! specification, as well as a time interval specified. For example, if we want emissions on a 1x1 grid over Jan 2010 and the
  ! entire 2010, we will need to define two grids, not one.

  ! Whether to print additional info or not
  logical                       :: vpp_verbose
  ! What is the threshold for detecting coastal pixels
  double precision              :: coastal_thresh
  ! Whether to save steps during posterior error calculation
  logical                       :: vpp_save_steps

contains

subroutine partition_iters(comp_weight, iter_map)
    ! Often we need to partition a set of tasks with specified computation weights into CPUs so that each CPU gets
    ! roughly the same computational burden. This is an NP-hard problem to solve exactly, but there is an approximate solution
    ! which is easy. The steps are: (1) Sort the weights in descending order. (2) Put the first task on CPU 1. (3) For the next
    ! task, see which CPU has the least burden so far, then put the task on that CPU. (4) Repeat step 3 until all the tasks
    ! have been allocated.
    ! --- modules ---------------------------------------------
    use sorting,        only : argsort
    use pp_types,       only : Titer_map
    use pp_mpi,         only : numcpu

    implicit none
    ! --- in/out ----------------------------------------------
    double precision, intent(in)    :: comp_weight(:)
    type(Titer_map), intent(inout)  :: iter_map(0:numcpu-1) ! need to specify lower bound 0 here, otherwise this subroutine will start from 1

    ! --- const -----------------------------------------------
    character(len=*), parameter     :: rname = mname//'/partition_iters'

    ! --- local -----------------------------------------------
    integer                         :: num_tasks, i, i_cpu
    integer, allocatable            :: sort_order(:)
    character(len=512)              :: print_string
    double precision, allocatable   :: burden(:)

    ! --- begin -----------------------------------------------
    num_tasks = size(comp_weight)
    allocate(sort_order(num_tasks))
    sort_order = argsort(comp_weight, reverse=.true.) ! sort in descending order

    do i = 0, numcpu-1
        allocate(iter_map(i)%idx(num_tasks))
        iter_map(i)%idx = 0
        iter_map(i)%num = 0
        iter_map(i)%burden = 0.0
    end do

    allocate(burden(numcpu))
    burden(:) = iter_map(:)%burden

    do i = 1, num_tasks
        ! Which CPU has the lowest burden so far?
        i_cpu = minloc(burden, dim=1) - 1 ! burden has LB=1, iter_map has LB=0
        ! Add this task to i_cpu
        iter_map(i_cpu)%num = iter_map(i_cpu)%num + 1
        iter_map(i_cpu)%idx(iter_map(i_cpu)%num) = sort_order(i)
        iter_map(i_cpu)%burden = iter_map(i_cpu)%burden + comp_weight(sort_order(i))
        burden(:) = iter_map(:)%burden
    end do

    deallocate(sort_order, burden)

end subroutine partition_iters

subroutine pp_Init(status)
    ! Initialize the tracer-independent part of VPP
    ! --- modules ---------------------------------------------
    use go_rc,                        only : Init, ReadRc, Done, TRcFile, MAX_RC_VALUE_LEN
    use file_netcdf
    use go_date,                      only : Set, Pretty_print, rTotal, operator(-), assignment(=)
    use go_string,                    only : goCountSubstring, goReadFromLine

    implicit none
    ! --- in/out ----------------------------------------------
    integer, intent(out)               :: status

    ! --- const -----------------------------------------------
    character(len=*), parameter        :: rname = mname//'/pp_Init'

    ! --- local -----------------------------------------------
    type(TRcFile)           :: rcF
    integer                 :: i, nc_id, time_array(6), ncat, i_cat, extra_time_1(3), extra_time_2(3)
    integer                 :: num_tracers, region, itr, i_hor, i_grid
    character(len=256)      :: fname, zoomed_fname, optim_fname, line
    character(len=160)      :: key_name, time_string, sub_string, num_string
    logical                 :: file_exist
    character(len=MAX_RC_VALUE_LEN) :: unified_region_names

    ! --- begin -----------------------------------------------

    ! Get the name of the rc file
    if (command_argument_count() /= 1) then
        if (myid == 0) write(0,*) 'You must provide the name of the rc file as the first and only argument'
        status = 1
        IF_NOTOK_RETURN(status=1)
    else
        call get_command_argument(1, rcfile)
        rcfile = trim(rcfile)
    end if

    call Init( rcF, rcfile, status )
    IF_NOTOK_RETURN(status=1)

    call ReadRc( rcF, 'vpp.verbose.output', vpp_verbose, status, default=.false.)
    IF_ERROR_RETURN(status=1)

    call ReadRc( rcF, 'vpp.coastal.threshold', coastal_thresh, status, default=0.01)
    IF_ERROR_RETURN(status=1)

    call ReadRc( rcF, 'vpp.save.steps', vpp_save_steps, status, default=.false.)
    IF_ERROR_RETURN(status=1)

    call ReadRc( rcF, 'num.tracers', num_tracers, status )
    IF_NOTOK_RETURN(status=1)

    allocate(tracer_names(num_tracers))
    do i = 1, num_tracers
        write(key_name, '("tracer.name.", i1)') i
        call ReadRc(rcF, key_name, tracer_names(i), status)
        IF_NOTOK_RETURN(status=1)
    end do

    ! Input directory 4D-Var data (this contains files that change from inversion to inversion, such as
    ! the temporal correlation, the optimized state, and the zoom file)
    call ReadRc( rcF, 'var4d.data.dir', vpp_paths%var4d_datadir, status )
    IF_NOTOK_RETURN(status=1)
    ! Input directory spatial correlation data (this contains files that are identical from run to run,
    ! such as the spatial correlation matrices and the region mask files)
    call ReadRc( rcF, 'corr.data.dir', vpp_paths%corr_datadir, status )
    IF_NOTOK_RETURN(status=1)
    ! Output directory
    call ReadRc( rcF, 'output.dir', vpp_paths%outputdir, status )
    IF_NOTOK_RETURN(status=1)
    ! Optim filename
    call ReadRc( rcF, 'optim.state.filename', vpp_paths%optim_filename, status )
    IF_NOTOK_RETURN(status=1)
    ! a priori emissions
    call ReadRc( rcF, 'vpp.APRI', vpp_tasks%apri, status )
    IF_NOTOK_RETURN(status=1)
    ! a priori errors
    call ReadRc( rcF, 'vpp.APRICOV', vpp_tasks%apricov, status, default=vpp_tasks%apri )
    IF_ERROR_RETURN(status=1)
    ! a posteriori emissions
    call ReadRc( rcF, 'vpp.APOS', vpp_tasks%apos, status, default=vpp_tasks%apri )
    IF_ERROR_RETURN(status=1)
    ! a posteriori errors
    call ReadRc( rcF, 'vpp.APOSCOV', vpp_tasks%aposcov, status, default=vpp_tasks%apricov )
    IF_ERROR_RETURN(status=1)
    ! full covariance matrix
    call ReadRc( rcF, 'vpp.COV', vpp_tasks%full_cov, status, default=.false. )
    IF_ERROR_RETURN(status=1)
    ! aggregated errors per region
    call ReadRc( rcF, 'vpp.region', vpp_tasks%region, status )
    IF_NOTOK_RETURN(status=1)
    ! cross-tracer correlations
    call ReadRc( rcF, 'vpp.crosstracer', vpp_tasks%crosstracer, status, default=.false. )
    IF_ERROR_RETURN(status=1)
    ! emissions and errors over rectangular grids
    call ReadRc(rcF, 'vpp.grid', vpp_tasks%grid, status, default=.false. )
    IF_ERROR_RETURN(status=1)

    vpp_tasks%read_cov_mat = vpp_tasks%apricov .or. vpp_tasks%aposcov .or. vpp_tasks%full_cov

    !! number of rectangular regions for aggregation
    !call ReadRc( rcF, 'n_reg_rectangular', n_reg_rectangular, status, default=0 )
    !IF_ERROR_RETURN(status=1)
    !! info for rectangular regions
    !allocate( reg_rect_info(n_reg_rectangular) )

    ! whether to aggregate over TRANSCOM-3 regions
    call ReadRc( rcF, 'process_transcom_regions', process_t3_regions, status )
    IF_NOTOK_RETURN(status=1)
    if (process_t3_regions) then
        call ReadRc( rcF, 't3_region_file', t3_region_file_name, status )
        IF_NOTOK_RETURN(status=1)
        inquire(file=trim(t3_region_file_name), exist=file_exist)
        if (.not. file_exist) then
            if (myid == 0) write(0,'(a, " :: ", a, " does not exist")') rname, trim(t3_region_file_name)
            return
        end if
        nc_id = nc_open(trim(t3_region_file_name), 'r')
        n_reg_transcom = nc_get_dim(nc_id, 'REGIONS')
        call nc_close(nc_id)
    else
        n_reg_transcom = 0
    end if
    allocate(reg_t3_info(n_reg_transcom))

    ! Number of correlation regions?
    call ReadRc(rcF, 'correlation_regions', unified_region_names, status, default='')
    IF_ERROR_RETURN(status=1)

    if (len(trim(unified_region_names)) == 0) then
        n_corr_reg = n_reg_transcom ! + n_reg_rectangular
    else
        n_corr_reg = goCountSubstring(unified_region_names, ',') + 1
    end if

    ! total number of regions
    n_reg = n_reg_transcom !+ n_reg_rectangular
    if (myid == 0) then
        !write(*,'(a,": n_reg_rectangular = ",i4)') rname, n_reg_rectangular
        write(*,'(a,": n_reg_transcom    = ",i4)') rname, n_reg_transcom
        write(*,'(a,": n_reg             = ",i4)') rname, n_reg
        write(*,'(a,": n_corr_reg        = ",i4)') rname, n_corr_reg
    end if

    ! Get region info from Zoomed.nc4
    write(zoomed_fname,'(a,"/Zoomed.nc4")') trim(vpp_paths%var4d_datadir)
    call get_region_specs(zoomed_fname)

    ! still to fill for var4d_info: region_name, n_hor, n_cat, var4d_times
    allocate(var4d_info%region_name(var4d_info%nregions))
    do region = 1, var4d_info%nregions
        write(key_name, '("region.name.", i1)') region
        call ReadRc( rcF, key_name, var4d_info%region_name(region), status )
        IF_NOTOK_RETURN(status=1)
    end do

    var4d_info%ntracers = num_tracers
    allocate(var4d_info%tracer(num_tracers))
    do itr = 1, num_tracers
        allocate(var4d_info%tracer(itr)%ncat(var4d_info%nregions))
        do region = 1, var4d_info%nregions
            call ReadRc(rcF, 'emission.'//trim(tracer_names(itr))//'.'//trim(var4d_info%region_name(region))//'.categories', \
                var4d_info%tracer(itr)%ncat(region), status)
            IF_NOTOK_RETURN(status=1)
        end do
    end do

    allocate(var4d_info%optimize(num_tracers))
    var4d_info%optimize = .false.

    ! Get zoom info from Zoomed.nc4, and construct vec2ll
    call get_latlon_grid(zoomed_fname)

    ! only var4d_times left to read
    ! read var4d times from the optimized state file
    write(optim_fname,'(a,"/",a)') trim(vpp_paths%var4d_datadir), trim(vpp_paths%optim_filename)
    nc_id = nc_open(trim(optim_fname), 'r')
    time_string = nc_get_attr(nc_id, 'start_time')
    read(time_string, '(i4.4,"-",i2.2,"-",i2.2," ",i2.2,":",i2.2,":",i2.2)') time_array
    call Set(var4d_info%var4d_times%t1, time6=time_array)
    time_string = nc_get_attr(nc_id, 'end_time')
    read(time_string, '(i4.4,"-",i2.2,"-",i2.2," ",i2.2,":",i2.2,":",i2.2)') time_array
    call Set(var4d_info%var4d_times%t2, time6=time_array)

    ! Also set the eigenvalue number, in case we're going to do vpp_tasks%aposcov
    if (vpp_tasks%aposcov) eig_sys%n_eigen = nc_get_dim(nc_id, 'eigenvalues')

    call nc_close(nc_id)

    if (myid == 0) then
        write(*,'("Start time for 4DVAR run set to ", a)') Pretty_print(var4d_info%var4d_times%t1)
        write(*,'("  End time for 4DVAR run set to ", a)') Pretty_print(var4d_info%var4d_times%t2)
    end if

    allocate(em_cat_info(var4d_info%nregions))
    do region = 1, var4d_info%nregions
        allocate(em_cat_info(region)%tracer(num_tracers))
        do itr = 1, num_tracers
            em_cat_info(region)%tracer(itr)%name = tracer_names(itr)
            call ReadRc( rcF, 'emission.'//trim(tracer_names(itr))//'.'//trim(var4d_info%region_name(region))//'.categories', ncat, status)
            IF_NOTOK_RETURN(status=1)
            em_cat_info(region)%tracer(itr)%n_cat = ncat
            allocate(em_cat_info(region)%tracer(itr)%cat(ncat))
            do i_cat = 1, ncat
                write (key_name,'("emission.", a, ".", a10, ".category", i1.1)') &
                    trim(tracer_names(itr)), var4d_info%region_name(region), i_cat
                call ReadRc( rcF, trim(key_name), line, status )
                IF_NOTOK_RETURN(status=1)
                ! init category info from rcfile:
                call Cat_Info_Init( em_cat_info(region)%tracer(itr)%cat(i_cat), line, status )
                IF_NOTOK_RETURN(status=1)
                ! If even one category/region is optimized, then var4d_info%optimize should be true
                var4d_info%optimize(itr) = var4d_info%optimize(itr) .or. em_cat_info(region)%tracer(itr)%cat(i_cat)%optimize
            end do ! i_cat
        end do ! itr
    end do ! region

    ! Time aggregations
    allocate(agg_time_info(num_tracers))
    allocate(n_agg_time(num_tracers))
    do itr = 1, num_tracers
        call ReadRc( rcF, trim(tracer_names(itr))//'.n_agg_times', n_agg_time(itr), status )
        IF_NOTOK_RETURN(status=1)

        allocate(agg_time_info(itr)%agg_times(n_agg_time(itr)))
        do i = 1, n_agg_time(itr)
            ! CO2_ff.agg_time_001 : 2009-12-01 2010-05-15
            write(key_name, '(a,".agg_time_", i3.3)') trim(tracer_names(itr)), i
            call ReadRc( rcF, key_name, time_string, status)
            IF_NOTOK_RETURN(status=1)
            read(time_string, '(i4.4,"-",i2.2,"-",i2.2," ",i4.4,"-",i2.2,"-",i2.2)') extra_time_1, extra_time_2
            call Set(agg_time_info(itr)%agg_times(i)%t_start, time3=extra_time_1)
            call Set(agg_time_info(itr)%agg_times(i)%t_end,   time3=extra_time_2)
            agg_time_info(itr)%agg_times(i)%dt_sec = rTotal(agg_time_info(itr)%agg_times(i)%t_end - agg_time_info(itr)%agg_times(i)%t_start, 'sec')
            agg_time_info(itr)%agg_times(i)%dt_day = rTotal(agg_time_info(itr)%agg_times(i)%t_end - agg_time_info(itr)%agg_times(i)%t_start, 'day')
        end do ! i
    end do ! itr

    ! Cross-tracer time aggregations
    if (vpp_tasks%crosstracer) then
        call ReadRc( rcF, 'crosstracer.n_agg_times', n_agg_time_xtrac, status )
        IF_NOTOK_RETURN(status=1)
    else
        n_agg_time_xtrac = 0
    end if

    if (n_agg_time_xtrac > 0) then
        allocate(xtrac_agg_times(n_agg_time_xtrac))
        do i = 1, n_agg_time_xtrac
            write(key_name, '("crosstracer.agg_time_", i2.2)') i
            call ReadRc( rcF, key_name, time_string, status)
            IF_NOTOK_RETURN(status=1)
            read(time_string, '(i4.4,"-",i2.2,"-",i2.2," ",i4.4,"-",i2.2,"-",i2.2)') extra_time_1, extra_time_2
            call Set(xtrac_agg_times(i)%t_start, time3=extra_time_1)
            call Set(xtrac_agg_times(i)%t_end,   time3=extra_time_2)
            xtrac_agg_times(i)%dt_sec = rTotal(xtrac_agg_times(i)%t_end - xtrac_agg_times(i)%t_start, 'sec')
            xtrac_agg_times(i)%dt_day = rTotal(xtrac_agg_times(i)%t_end - xtrac_agg_times(i)%t_start, 'day')
        end do
    end if

    ! Within tracer correlations
    allocate(n_agg_time_corr(num_tracers))
    if (vpp_tasks%full_cov) then
        allocate(corr_agg_times(num_tracers))
        do itr = 1, num_tracers
            ! For each tracer, tracer.n_corr_times contains the number of time intervals for which the within-tracer
            ! correlation should be evaluated. If this is set to -1, then the within-tracer correlations are evaluated
            ! for all time steps for which the emissions for that tracer are aggregated.
            call ReadRc(rcF, trim(tracer_names(itr))//'.n_corr_times', n_agg_time_corr(itr), status, default=0)
            IF_ERROR_RETURN(status=1)

            if (n_agg_time_corr(itr) == -1) then
                n_agg_time_corr(itr) = n_agg_time(itr)
                allocate(corr_agg_times(itr)%agg_times(n_agg_time_corr(itr)))
                do i = 1, n_agg_time_corr(itr)
                    corr_agg_times(itr)%agg_times(i)%t_start = agg_time_info(itr)%agg_times(i)%t_start
                    corr_agg_times(itr)%agg_times(i)%t_end   = agg_time_info(itr)%agg_times(i)%t_end
                    corr_agg_times(itr)%agg_times(i)%dt_sec  = agg_time_info(itr)%agg_times(i)%dt_sec
                    corr_agg_times(itr)%agg_times(i)%dt_day  = agg_time_info(itr)%agg_times(i)%dt_day
                end do

            else
                allocate(corr_agg_times(itr)%agg_times(n_agg_time_corr(itr)))
                do i = 1, n_agg_time_corr(itr)
                    ! CO2_ff.corr_time_001 : 2010-01-01 2011-01-01
                    write(key_name, '(a, ".corr_time_", i2.2)') trim(tracer_names(itr)), i
                    call ReadRc(rcF, key_name, time_string, status)
                    IF_NOTOK_RETURN(status=1)
                    read(time_string, '(i4.4,"-",i2.2,"-",i2.2," ",i4.4,"-",i2.2,"-",i2.2)') extra_time_1, extra_time_2
                    call Set(corr_agg_times(itr)%agg_times(i)%t_start, time3=extra_time_1)
                    call Set(corr_agg_times(itr)%agg_times(i)%t_end,   time3=extra_time_2)
                    corr_agg_times(itr)%agg_times(i)%dt_sec = rTotal(corr_agg_times(itr)%agg_times(i)%t_end - corr_agg_times(itr)%agg_times(i)%t_start, 'sec')
                    corr_agg_times(itr)%agg_times(i)%dt_day = rTotal(corr_agg_times(itr)%agg_times(i)%t_end - corr_agg_times(itr)%agg_times(i)%t_start, 'day')
                end do

            end if
        end do
    else
        n_agg_time_corr = 0
    end if

    ! Read grid aggregation specifications
    if (vpp_tasks%grid) then
        call ReadRc(rcF, 'num.rectangular.grids', num_grids, status, default=0)
        IF_ERROR_RETURN(status=1)

        allocate(grid_emis(num_grids))
        do i_grid = 1, num_grids
            ! Read the specification for each grid
            write(key_name, '("grid_spec.", i3.3)') i_grid
            call ReadRc(rcF, key_name, time_string, status)
            IF_NOTOK_RETURN(status=1)
            ! time_string looks like "-90,90,180 ; -180,180,360 ; 2010-01-01 ; 2011-01-01"
            ! format is "lat1,lat2,nlat ; lon1,lon2,nlon ; year1-month1-day1 ; year2-month2-day2"

            ! First, get the lat specification
            call goReadFromLine(time_string, sub_string, status, sep=';')
            IF_NOTOK_RETURN(status=1)
            ! Now break down sub_string into individual numbers
            call goReadFromLine(sub_string, num_string, status, sep=',')
            read(num_string, '(f)') grid_emis(i_grid)%latmin
            call goReadFromLine(sub_string, num_string, status, sep=',')
            read(num_string, '(f)') grid_emis(i_grid)%latmax
            read(sub_string, '(i)') grid_emis(i_grid)%num_lat
            grid_emis(i_grid)%dlat = (grid_emis(i_grid)%latmax - grid_emis(i_grid)%latmin)/grid_emis(i_grid)%num_lat

            ! Now the lon specification
            call goReadFromLine(time_string, sub_string, status, sep=';')
            IF_NOTOK_RETURN(status=1)
            ! Now break down sub_string into individual numbers
            call goReadFromLine(sub_string, num_string, status, sep=',')
            read(num_string, '(f)') grid_emis(i_grid)%lonmin
            call goReadFromLine(sub_string, num_string, status, sep=',')
            read(num_string, '(f)') grid_emis(i_grid)%lonmax
            read(sub_string, '(i)') grid_emis(i_grid)%num_lon
            grid_emis(i_grid)%dlon = (grid_emis(i_grid)%lonmax - grid_emis(i_grid)%lonmin)/grid_emis(i_grid)%num_lon

            ! time_string now looks like "year1-month1-day1 ; year2-month2-day2"
            call goReadFromLine(time_string, sub_string, status, sep=';')
            IF_NOTOK_RETURN(status=1)
            read(sub_string, '(i4.4,"-",i2.2,"-",i2.2)') extra_time_1
            call Set(grid_emis(i_grid)%t_start, time3=extra_time_1)
            read(time_string, '(i4.4,"-",i2.2,"-",i2.2)') extra_time_2
            call Set(grid_emis(i_grid)%t_end, time3=extra_time_2)

            grid_emis(i_grid)%dt_sec = rTotal(grid_emis(i_grid)%t_end - grid_emis(i_grid)%t_start, 'sec')
            grid_emis(i_grid)%dt_day = rTotal(grid_emis(i_grid)%t_end - grid_emis(i_grid)%t_start, 'day')
        end do ! i_grid = 1, num_grids
    else
        num_grids = 0
    end if

    call Done( rcF, status )
    IF_NOTOK_RETURN(status=1)

    ! allocate emission arrays
    allocate(x_apri(var4d_info%n_hor))
    allocate(x_apos(var4d_info%n_hor))
    allocate(dx_apri(var4d_info%n_hor))
    allocate(dx_apos(var4d_info%n_hor))

    do i = 1, var4d_info%n_hor
        region = vec2ll(i)%region

        x_apri(i)%region = region
        x_apri(i)%ntrace = num_tracers
        allocate(x_apri(i)%tracer(num_tracers))
        do itr = 1, num_tracers
            x_apri(i)%tracer(itr)%n_cat = var4d_info%tracer(itr)%ncat(region)
            allocate(x_apri(i)%tracer(itr)%cat_data(x_apri(i)%tracer(itr)%n_cat))
            do i_cat = 1, x_apri(i)%tracer(itr)%n_cat
                x_apri(i)%tracer(itr)%cat_data(i_cat)%cat_info  => em_cat_info(region)%tracer(itr)%cat(i_cat)
                x_apri(i)%tracer(itr)%cat_data(i_cat)%time_prof => em_cat_info(region)%tracer(itr)%cat(i_cat)%time_profile
                allocate(x_apri(i)%tracer(itr)%cat_data(i_cat)%emis_data(x_apri(i)%tracer(itr)%cat_data(i_cat)%time_prof%n_period))
                x_apri(i)%tracer(itr)%cat_data(i_cat)%emis_data = 0.0
            end do ! i_cat
        end do ! itr

        x_apos(i)%region = region
        x_apos(i)%ntrace = num_tracers
        allocate(x_apos(i)%tracer(num_tracers))
        do itr = 1, num_tracers
            x_apos(i)%tracer(itr)%n_cat = var4d_info%tracer(itr)%ncat(region)
            allocate(x_apos(i)%tracer(itr)%cat_data(x_apos(i)%tracer(itr)%n_cat))
            do i_cat = 1, x_apos(i)%tracer(itr)%n_cat
                x_apos(i)%tracer(itr)%cat_data(i_cat)%cat_info  => em_cat_info(region)%tracer(itr)%cat(i_cat)
                x_apos(i)%tracer(itr)%cat_data(i_cat)%time_prof => em_cat_info(region)%tracer(itr)%cat(i_cat)%time_profile
                allocate(x_apos(i)%tracer(itr)%cat_data(i_cat)%emis_data(x_apos(i)%tracer(itr)%cat_data(i_cat)%time_prof%n_period))
                x_apos(i)%tracer(itr)%cat_data(i_cat)%emis_data = 0.0
            end do ! i_cat
        end do ! itr

        dx_apri(i)%region = region
        dx_apri(i)%ntrace = num_tracers
        allocate(dx_apri(i)%tracer(num_tracers))
        do itr = 1, num_tracers
            dx_apri(i)%tracer(itr)%n_cat = var4d_info%tracer(itr)%ncat(region)
            allocate(dx_apri(i)%tracer(itr)%cat_data(dx_apri(i)%tracer(itr)%n_cat))
            do i_cat = 1, dx_apri(i)%tracer(itr)%n_cat
                dx_apri(i)%tracer(itr)%cat_data(i_cat)%cat_info  => em_cat_info(region)%tracer(itr)%cat(i_cat)
                dx_apri(i)%tracer(itr)%cat_data(i_cat)%time_prof => em_cat_info(region)%tracer(itr)%cat(i_cat)%time_profile
                allocate(dx_apri(i)%tracer(itr)%cat_data(i_cat)%emis_data(dx_apri(i)%tracer(itr)%cat_data(i_cat)%time_prof%n_period))
                dx_apri(i)%tracer(itr)%cat_data(i_cat)%emis_data = 0.0
            end do ! i_cat
        end do

        dx_apos(i)%region = region
        dx_apos(i)%ntrace = num_tracers
        allocate(dx_apos(i)%tracer(num_tracers))
        do itr = 1, num_tracers
            dx_apos(i)%tracer(itr)%n_cat = var4d_info%tracer(itr)%ncat(region)
            allocate(dx_apos(i)%tracer(itr)%cat_data(dx_apos(i)%tracer(itr)%n_cat))
            do i_cat = 1, dx_apos(i)%tracer(itr)%n_cat
                dx_apos(i)%tracer(itr)%cat_data(i_cat)%cat_info  => em_cat_info(region)%tracer(itr)%cat(i_cat)
                dx_apos(i)%tracer(itr)%cat_data(i_cat)%time_prof => em_cat_info(region)%tracer(itr)%cat(i_cat)%time_profile
                allocate(dx_apos(i)%tracer(itr)%cat_data(i_cat)%emis_data(dx_apos(i)%tracer(itr)%cat_data(i_cat)%time_prof%n_period))
                dx_apos(i)%tracer(itr)%cat_data(i_cat)%emis_data = 0.0
            end do ! i_cat
        end do

    end do ! i

    ! now fill the bh and bt matrices, bh first
    call get_unique_categories('s', n_spc)
    ! now bt
    call get_unique_categories('t', n_spc)
    ! finally, the number of unique category names
    call get_unique_categories('n', n_spc) ! n_spc is not used, n_unique_cats is set inside the routine
    ! allocate the output structures
    call pp_output_init

    ! allocate stuff in eig_sys
    if (vpp_tasks%aposcov) then
        allocate(eig_sys%eigvals(eig_sys%n_eigen))
        allocate(eig_sys%eigvecs(eig_sys%n_eigen,var4d_info%n_hor))
        do i = 1, eig_sys%n_eigen
            do i_hor = 1, var4d_info%n_hor
                region = vec2ll(i_hor)%region
                eig_sys%eigvecs(i,i_hor)%region = region
                eig_sys%eigvecs(i,i_hor)%ntrace = num_tracers
                allocate(eig_sys%eigvecs(i,i_hor)%tracer(num_tracers))
                do itr = 1, num_tracers
                    eig_sys%eigvecs(i,i_hor)%tracer(itr)%n_cat = var4d_info%tracer(itr)%ncat(region)
                    allocate(eig_sys%eigvecs(i,i_hor)%tracer(itr)%cat_data( eig_sys%eigvecs(i,i_hor)%tracer(itr)%n_cat ))
                    do i_cat = 1, eig_sys%eigvecs(i,i_hor)%tracer(itr)%n_cat
                        eig_sys%eigvecs(i,i_hor)%tracer(itr)%cat_data(i_cat)%cat_info => &
                            em_cat_info(region)%tracer(itr)%cat(i_cat)
                        eig_sys%eigvecs(i,i_hor)%tracer(itr)%cat_data(i_cat)%time_prof => &
                            em_cat_info(region)%tracer(itr)%cat(i_cat)%time_profile
                        allocate(eig_sys%eigvecs(i,i_hor)%tracer(itr)%cat_data(i_cat)%emis_data( &
                            eig_sys%eigvecs(i,i_hor)%tracer(itr)%cat_data(i_cat)%time_prof%n_period) )
                        eig_sys%eigvecs(i,i_hor)%tracer(itr)%cat_data(i_cat)%emis_data = 0.0
                    end do
                end do ! itr
            end do ! i_hor
        end do ! i
    end if

    ! Delete the old VPP files, VPP_APOS.nc, VPP_APRI.nc, VPP_COV_APOS.nc, VPP_COV_APRI.nc, VPP_GRID.nc
    ! If vpp_tasks%apri is set to False, do not delete the APRI files, since they will be read in
    if (myid == 0) then
        if (vpp_tasks%apri) then
            write( fname, '(a,"/VPP_APRI.nc")' ) trim(vpp_paths%outputdir)
            inquire(file=trim(fname), exist=file_exist)
            if (file_exist) call system("rm -f "//trim(fname))
            write( fname, '(a,"/VPP_COV_APRI.nc")' ) trim(vpp_paths%outputdir)
            inquire(file=trim(fname), exist=file_exist)
            if (file_exist) call system("rm -f "//trim(fname))
        end if

        write( fname, '(a,"/VPP_APOS.nc")' ) trim(vpp_paths%outputdir)
        inquire(file=trim(fname), exist=file_exist)
        if (file_exist) call system("rm -f "//trim(fname))
        write( fname, '(a,"/VPP_COV_APOS.nc")' ) trim(vpp_paths%outputdir)
        inquire(file=trim(fname), exist=file_exist)
        if (file_exist) call system("rm -f "//trim(fname))
        write( fname, '(a,"/VPP_GRID.nc")' ) trim(vpp_paths%outputdir)
        inquire(file=trim(fname), exist=file_exist)
        if (file_exist) call system("rm -f "//trim(fname))
    end if

    status = 0

end subroutine pp_Init

subroutine pp_Done

    implicit none
    ! --- const -----------------------------------------------
    character(len=*), parameter        :: rname = mname//'/Done'
    ! --- begin -----------------------------------------------

    !deallocate(reg_rect_info, reg_t3_info)
    deallocate(reg_t3_info)
    deallocate(var4d_info%xref, var4d_info%yref, var4d_info%tref, var4d_info%region_name, var4d_info%tracer)
    deallocate(em_cat_info, agg_time_info)
    deallocate(vec2ll, region_data)

    if (vpp_tasks%aposcov) deallocate(eig_sys%eigvals, eig_sys%eigvecs)

    if (vpp_tasks%grid) deallocate(grid_emis)

    if (n_agg_time_xtrac > 0) deallocate(xtrac_agg_times)
    if (allocated(corr_agg_times)) deallocate(corr_agg_times)
    if (allocated(corr_reg_indices)) deallocate(corr_reg_indices)

    deallocate(hor_cor, time_cor, unique_cat_names, cat_optimize)
    deallocate(x_apri, x_apos, dx_apri, dx_apos)
    deallocate(in_period, inreg, inreg_names, reg_areas)
    deallocate(emis_apri, emis_apos, var_apri, var_apos, corr_apos, corr_apri, cov_apri, cov_apos)

end subroutine pp_Done

subroutine pp_output_init
    ! Allocate emis_apri, emis_apos, var_apri, var_apos, corr_apos, etc.
    ! --- modules ---------------------------------------------
    implicit none
    ! --- const -----------------------------------------------
    character(len=*), parameter         ::  rname = mname//'/pp_output_init'
    ! --- local -----------------------------------------------
    integer :: status, itr, num_tracers, ntrac_pairs, nlat, nlon, i_grid
    ! --- begin -----------------------------------------------

    num_tracers = var4d_info%ntracers

    allocate(emis_apri(num_tracers), emis_apos(num_tracers), var_apri(num_tracers), var_apos(num_tracers))
    allocate(corr_apri(num_tracers), corr_apos(num_tracers), cov_apri(num_tracers), cov_apos(num_tracers))

    do itr = 1, num_tracers
        allocate(emis_apri(itr)%d3(n_reg, n_agg_time(itr), n_unique_cats(itr)+1))
        allocate(emis_apos(itr)%d3(n_reg, n_agg_time(itr), n_unique_cats(itr)+1))
        allocate(var_apri(itr)%d3(n_reg, n_agg_time(itr), n_unique_cats(itr)+1))
        allocate(var_apos(itr)%d3(n_reg, n_agg_time(itr), n_unique_cats(itr)+1))
        ! We only evaluate within-tracer correlations on a subset of times, and a subset of regions
        allocate(corr_apos(itr)%d4(n_corr_reg, n_agg_time_corr(itr), n_corr_reg, n_agg_time_corr(itr)))
        allocate(corr_apri(itr)%d4(n_corr_reg, n_agg_time_corr(itr), n_corr_reg, n_agg_time_corr(itr)))
        allocate(cov_apos(itr)%d4(n_corr_reg, n_agg_time_corr(itr), n_corr_reg, n_agg_time_corr(itr)))
        allocate(cov_apri(itr)%d4(n_corr_reg, n_agg_time_corr(itr), n_corr_reg, n_agg_time_corr(itr)))
    end do ! itr

    if (n_agg_time_xtrac > 0) then
        ntrac_pairs = num_tracers*(num_tracers-1)/2
        allocate(corr_dual_apos(ntrac_pairs, n_corr_reg, n_agg_time_xtrac))
        allocate(cov_dual_apos(ntrac_pairs, n_corr_reg, n_agg_time_xtrac))
    end if

    if (vpp_tasks%grid) then
        do i_grid = 1, num_grids
            nlat = grid_emis(i_grid)%num_lat
            nlon = grid_emis(i_grid)%num_lon
            allocate(grid_emis(i_grid)%flux(num_tracers))
            do itr = 1, num_tracers
                allocate(grid_emis(i_grid)%flux(itr)%prior_emis(nlon, nlat, n_unique_cats(itr)+1))
                allocate(grid_emis(i_grid)%flux(itr)%poste_emis(nlon, nlat, n_unique_cats(itr)+1))
                allocate(grid_emis(i_grid)%flux(itr)%prior_err(nlon, nlat, n_unique_cats(itr)+1))
                allocate(grid_emis(i_grid)%flux(itr)%poste_err(nlon, nlat, n_unique_cats(itr)+1))
            end do
        end do
    end if

end subroutine pp_output_init

subroutine get_unique_categories(uniq_type, n_uniq)
    ! Not all categories are to be optimized, and sometimes different categories have
    ! the same correlation structure. So here we create a list of unique spatial or
    ! temporal correlations, according to what's asked.
    ! --- modules ---------------------------------------------
    use file_netcdf
    implicit none

    ! --- in/out ----------------------------------------------
    character(len=1), intent(in)    :: uniq_type ! 't' for temporal, 's' for spatial, 'n' for name
    integer, intent(out)            :: n_uniq ! number of unique categories
    ! --- const -----------------------------------------------
    character(len=*), parameter     ::  rname = mname//'/get_unique_categories'
    ! --- local -----------------------------------------------
    integer                         :: i_reg, i_cat, i, nc_id, grp_id, status, tgrp_id, itr, num_tracers
    type(Tcor_len), allocatable     :: corlen_all(:)
    type(Tcor_choice), allocatable  :: corchoice_all(:)
    type(Tcat_names), allocatable   :: catnames_all(:)
    real                            :: corlen
    character(len=1)                :: cortyp
    logical                         :: unique_cat, file_exist
    character(len=MAX_FILENAME_LEN) :: tcorr_fname
    character(len=80)               :: catname
    integer, allocatable            :: cat_optim(:), cat_all(:) ! dimension ntracers

    ! --- begin -----------------------------------------------
    ! First, count the categories to be optimized

    num_tracers = var4d_info%ntracers
    allocate(corlen_all(num_tracers))
    allocate(corchoice_all(num_tracers))
    allocate(catnames_all(num_tracers))
    allocate(cat_optim(num_tracers))
    allocate(cat_all(num_tracers))

    do itr = 1, var4d_info%ntracers
        cat_optim(itr) = 0
        cat_all(itr) = 0
        do i_reg = 1, var4d_info%nregions
            do i_cat = 1, var4d_info%tracer(itr)%ncat(i_reg)
                if (em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%optimize) cat_optim(itr) = cat_optim(itr) + 1
                cat_all(itr) = cat_all(itr) + 1
            end do
        end do
        allocate(corlen_all(itr)%length(cat_optim(itr)))
        allocate(corchoice_all(itr)%choice(cat_optim(itr)))
        allocate(catnames_all(itr)%cat_name(cat_all(itr)))

        do i_cat = 1, cat_optim(itr)
            corlen_all(itr)%length(i_cat) = -1.0
            corchoice_all(itr)%choice(i_cat) = ' '
        end do
        do i_cat = 1, cat_all(itr)
            catnames_all(itr)%cat_name(i_cat) = ''
        end do
    end do

    cat_optim = 0 ! number of unique categories to be optimized
    cat_all = 0 ! number of unique categories by name

    select case (uniq_type)
    case ('s')
        ! number of unique spatial correlation lengths/structures
        do i_reg = 1, var4d_info%nregions
            do itr = 1, var4d_info%ntracers
                do i_cat = 1, var4d_info%tracer(itr)%ncat(i_reg)
                    corlen = em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%corlen
                    cortyp = em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%corchoice
                    catname = em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%name
                    if (em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%optimize) then
                        unique_cat = .true.
                        do i = 1, cat_optim(itr)
                            ! Is this category different from the ones previously encountered? Check using the correlation length and type
                            unique_cat = unique_cat .and. .not. (abs(corlen - corlen_all(itr)%length(i)) <= 1.D-3 &
                                .and. cortyp == corchoice_all(itr)%choice(i) .and. catname == catnames_all(itr)%cat_name(i))
                        end do
                        if (unique_cat) then
                            cat_optim(itr) = cat_optim(itr) + 1
                            corlen_all(itr)%length(cat_optim(itr)) = corlen
                            corchoice_all(itr)%choice(cat_optim(itr)) = cortyp
                            catnames_all(itr)%cat_name(cat_optim(itr)) = catname
                        end if ! unique_cat
                    end if ! optimize
                end do ! i_cat
            end do ! itr
        end do ! i_reg

        ! cat_optim is the number of unique spatial categories per tracer
        ! now fill the hor_cor structure
        allocate(hor_cor(num_tracers))
        do itr = 1, num_tracers
            allocate(hor_cor(itr)%cat(cat_optim(itr)))
            ! need to fill in the elements bh(:,:), bh_fname, file_exists, hcorlen, hcortyp
            ! first, construct the bh_fname, by looping through the regions and appending each region name to a category that is in that region
            do i = 1, cat_optim(itr)
                ! write the first part, i.e., 'Bh:nam1x1:'
                write(hor_cor(itr)%cat(i)%bh_fname, '(a,"/Bh:",a,":")') trim(vpp_paths%corr_datadir), trim(var4d_info%zoom_def_name)
                write(hor_cor(itr)%cat(i)%vec2ll_fname, '(a,"/vec2ll")'), trim(vpp_paths%corr_datadir)
                ! set the list of regions for this category to none
                allocate(hor_cor(itr)%cat(i)%regions_included(var4d_info%nregions))
                hor_cor(itr)%cat(i)%regions_included = .false.
            end do ! i
        end do ! itr

        do i_reg = 1, var4d_info%nregions
            do itr = 1, var4d_info%ntracers
                do i_cat = 1, var4d_info%tracer(itr)%ncat(i_reg)
                    corlen = em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%corlen
                    cortyp = em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%corchoice
                    catname = em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%name
                    if (em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%optimize) then
                        ! which category from 1...cat_optim does this category correspond to?
                        do i = 1, cat_optim(itr)
                            if ((abs(corlen - corlen_all(itr)%length(i)) <= 1.D-3) .and. &
                                (cortyp == corchoice_all(itr)%choice(i)) .and. &
                                catname == catnames_all(itr)%cat_name(i)) exit
                        end do ! i = 1...cat_optim
                        hor_cor(itr)%cat(i)%bh_fname = trim(hor_cor(itr)%cat(i)%bh_fname)//trim(var4d_info%region_name(i_reg))//'_'
                        hor_cor(itr)%cat(i)%vec2ll_fname = trim(hor_cor(itr)%cat(i)%vec2ll_fname)//'_'//trim(var4d_info%region_name(i_reg))
                        hor_cor(itr)%cat(i)%regions_included(i_reg) = .true.
                    end if ! optimize
                end do ! i_cat
            end do ! itr
        end do ! i_reg

        ! At this point, a bh_fname looks like, for example, 'Bh:nam1x1:nam300x200_nam100x100_'
        do itr = 1, num_tracers
            do i = 1, cat_optim(itr)
                ! finish the bh_fname
                write(hor_cor(itr)%cat(i)%bh_fname, '(a,i5.5,"_",a1,".nc")') trim(hor_cor(itr)%cat(i)%bh_fname), &
                    nint(corlen_all(itr)%length(i)), trim(corchoice_all(itr)%choice(i))
                write(hor_cor(itr)%cat(i)%vec2ll_fname, '(a,".nc")') trim(hor_cor(itr)%cat(i)%vec2ll_fname)
                ! now the correlation length and choice
                hor_cor(itr)%cat(i)%hcorlen = corlen_all(itr)%length(i)
                hor_cor(itr)%cat(i)%hcortyp = corchoice_all(itr)%choice(i)
                hor_cor(itr)%cat(i)%catname = catnames_all(itr)%cat_name(i)
                hor_cor(itr)%cat(i)%file_exists = .true.
                if (vpp_tasks%read_cov_mat) call read_latlon_covariance(hor_cor(itr)%cat(i), status)
            end do ! cat_optim
        end do ! itr

        ! set up pointers from em_cat_info
        do i_reg = 1, var4d_info%nregions
            do itr = 1, var4d_info%ntracers
                do i_cat = 1, var4d_info%tracer(itr)%ncat(i_reg)
                    corlen = em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%corlen
                    cortyp = em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%corchoice
                    catname = em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%name
                    if (em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%optimize) then
                        do i = 1, cat_optim(itr)
                            if (abs(corlen - hor_cor(itr)%cat(i)%hcorlen) <= 1.D-3 .and. &
                                cortyp == hor_cor(itr)%cat(i)%hcortyp .and. &
                                catname == hor_cor(itr)%cat(i)%catname) then
                                    em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%spat_cat_num = i
                                    em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%bh_data => hor_cor(itr)%cat(i)%bh(:,:)
                                    em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%ihor_cat => hor_cor(itr)%cat(i)%ihor_cat(:)
                                exit
                            end if ! found match
                        end do ! cat_optim
                    end if ! optimize
                end do ! i_cat
            end do ! itr
        end do ! i_reg
        n_uniq = sum(cat_optim)

    case('t')
        ! number of unique temporal correlation lengths/structures

        do itr = 1, var4d_info%ntracers
            cat_optim(itr) = 0
            do i_reg = 1, var4d_info%nregions
                do i_cat = 1, var4d_info%tracer(itr)%ncat(i_reg)
                    corlen = em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%tau
                    cortyp = em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%tauchoice
                    catname = em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%name
                    if (em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%optimize) then
                        unique_cat = .true.
                        do i = 1, cat_optim(itr)
                            unique_cat = unique_cat .and. .not. (abs(corlen - corlen_all(itr)%length(i)) <= 1.D-3 &
                                .and. cortyp == corchoice_all(itr)%choice(i) .and. catname == catnames_all(itr)%cat_name(i))
                        end do
                        if (unique_cat) then
                            cat_optim(itr) = cat_optim(itr) + 1
                            corlen_all(itr)%length(cat_optim(itr)) = corlen
                            corchoice_all(itr)%choice(cat_optim(itr)) = cortyp
                            catnames_all(itr)%cat_name(cat_optim(itr)) = catname
                        end if ! unique_cat
                    end if ! optimize
                end do ! i_cat
            end do ! i_reg
        end do ! itr

        ! cat_optim is the number of unique temporal categories per tracer
        ! now fill the time_cor structure
        allocate(time_cor(num_tracers))
        write(tcorr_fname, '(a, "/temporal_correlation.nc4")') trim(vpp_paths%var4d_datadir)
        if (vpp_tasks%read_cov_mat) then
            inquire(file=trim(tcorr_fname), exist=file_exist)
            if (.not. file_exist) then
                if (myid == 0) write(0,'(a, " :: ", a, " does not exist")') rname, trim(tcorr_fname)
                status = 1
                IF_NOTOK_RETURN(status=1)
            end if

            nc_id = nc_open(tcorr_fname, 'r')

            do itr = 1, num_tracers
                allocate(time_cor(itr)%cat(cat_optim(itr)))
                do i = 1, cat_optim(itr)
                    tgrp_id = nc_get_group(nc_id, trim(tracer_names(itr))) ! CHANGE THIS!!
                    grp_id = nc_get_group(tgrp_id, trim(catnames_all(itr)%cat_name(i)))
                    time_cor(itr)%cat(i)%n_time = nc_get_dim(grp_id, 'nt')
                    time_cor(itr)%cat(i)%bt = nc_read_var(grp_id, 'bt')
                    time_cor(itr)%cat(i)%tcorlen = corlen_all(itr)%length(i)
                    time_cor(itr)%cat(i)%tcortyp = corchoice_all(itr)%choice(i)
                    time_cor(itr)%cat(i)%catname = catnames_all(itr)%cat_name(i)
                end do ! cat_optim
            end do ! itr

            call nc_close(nc_id)

            ! set up pointers from em_cat_info
            do i_reg = 1, var4d_info%nregions
                do itr = 1, var4d_info%ntracers
                    do i_cat = 1, var4d_info%tracer(itr)%ncat(i_reg)
                        corlen = em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%tau
                        cortyp = em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%tauchoice
                        catname = em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%name
                        if (em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%optimize) then
                            do i = 1, cat_optim(itr)
                                if (abs(corlen - time_cor(itr)%cat(i)%tcorlen) <= 1.D-3 .and. &
                                    cortyp == time_cor(itr)%cat(i)%tcortyp .and. &
                                    catname == time_cor(itr)%cat(i)%catname) then
                                        em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%temp_cat_num = i
                                        em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%bt_data => time_cor(itr)%cat(i)%bt
                                    exit
                                end if ! found match
                            end do ! cat_optim
                        end if ! optimize
                    end do ! i_cat
                end do ! itr
            end do ! i_reg

        end if ! vpp_tasks%read_cov_mat

        n_uniq = sum(cat_optim)

    case('n')
        ! number of unique category names

        allocate(n_unique_cats(num_tracers))
        n_unique_cats = 0
        allocate(unique_cat_names(num_tracers))

        do itr = 1, var4d_info%ntracers
            cat_all(itr) = 0
            do i_reg = 1, var4d_info%nregions
                do i_cat = 1, var4d_info%tracer(itr)%ncat(i_reg)
                    catname = trim(em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%name)
                    unique_cat = .true.
                    do i = 1, cat_all(itr)
                        unique_cat = unique_cat .and. .not. (trim(catname) == trim(catnames_all(itr)%cat_name(i)))
                    end do
                    if (unique_cat) then
                        cat_all(itr) = cat_all(itr) + 1
                        catnames_all(itr)%cat_name(cat_all(itr)) = catname
                    end if ! unique_cat
                end do ! i_cat
            end do ! i_reg
            ! fill in the unique_cat_names array
            allocate(unique_cat_names(itr)%cat_name(cat_all(itr)))
            do i = 1, cat_all(itr)
                unique_cat_names(itr)%cat_name(i) = trim(catnames_all(itr)%cat_name(i))
            end do
        end do ! itr
        ! cat_all is now the number of unique category names, per tracer
        n_unique_cats = cat_all

        ! set up pointers from em_cat_info
        do i_reg = 1, var4d_info%nregions
            do itr = 1, var4d_info%ntracers
                do i_cat = 1, var4d_info%tracer(itr)%ncat(i_reg)
                    catname = trim(em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%name)
                    do i = 1, cat_all(itr)
                        if (trim(catname) == trim(unique_cat_names(itr)%cat_name(i))) then
                            em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%cat_num = i
                            ! This 'cat_num' will be later used in pp_aggregate, take care
                            exit
                        end if
                    end do ! cat_optim
                end do ! i_cat
            end do ! itr
        end do ! i_reg
        n_uniq = sum(cat_all)

        ! Fill up cat_optimize
        allocate(cat_optimize(num_tracers))
        do itr = 1, num_tracers
            allocate(cat_optimize(itr)%optim(cat_all(itr)))
            cat_optimize(itr)%optim = .false.
            do i_reg = 1, var4d_info%nregions
                do i_cat = 1, var4d_info%tracer(itr)%ncat(i_reg)
                    i = em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%cat_num
                    cat_optimize(itr)%optim(i) = em_cat_info(i_reg)%tracer(itr)%cat(i_cat)%optimize
                end do
            end do
        end do

    end select

    deallocate(corlen_all)
    deallocate(corchoice_all)
    deallocate(catnames_all)
    deallocate(cat_all)

end subroutine get_unique_categories

subroutine Cat_Info_Init( eci, line, status )

    use go_string,only : goReadFromLine
    use go_time,  only : Time_Profile_Init

    implicit none

    ! --- in/out ----------------------------------------------

    type(T_Em_Cat_Info), intent(out)    ::  eci
    character(len=*), intent(inout)     ::  line
    integer, intent(out)                ::  status

    ! --- const -----------------------------------------------

    character(len=*), parameter         ::  rname = mname//'/Cat_Info_Init'

    ! --- local -----------------------------------------------

    integer                             ::  j
    character(len=MAX_FILENAME_LEN)                 ::  cor_string

    ! --- begin -----------------------------------------------


    ! example line:
    !    oceanic flux     ; 156.9  ; 1000.0-e ; 3.0-e-daily+7 ; 1 ; ocean

    ! wetlands
    call goReadFromLine( line, eci%name, status, sep=';' ) ! 'oceanic flux'
    IF_ERROR_RETURN(status=1)

    call goReadFromLine( line, eci%error, status, sep=';' ) ! 156.9
    IF_ERROR_RETURN(status=1)

    call goReadFromLine( line, cor_string, status, sep=';' ) ! 1000.0-e
    IF_ERROR_RETURN(status=1)
    call goReadFromLine( cor_string, eci%corlen, status, sep='-' ) ! 1000.0
    IF_ERROR_RETURN(status=1)
    call goReadFromLine( cor_string, eci%corchoice, status, sep='-' ) ! 'e'
    IF_ERROR_RETURN(status=1)

    call goReadFromLine( line, cor_string, status, sep=';' ) ! 3.0-e-daily+7
    IF_ERROR_RETURN(status=1)
    call goReadFromLine( cor_string, eci%tau, status, sep='-' ) ! 3.0
    IF_ERROR_RETURN(status=1)
    call goReadFromLine( cor_string, eci%tauchoice, status, sep='-' ) ! 'e'
    IF_ERROR_RETURN(status=1)
    call goReadFromLine( cor_string, eci%treskey, status, sep='-' ) ! daily+7
    IF_ERROR_RETURN(status=1)

    ! whether this category is optimized or not
    call goReadFromLine(line, cor_string, status, sep=';') ! 1
    IF_ERROR_RETURN(status=1)
    call goReadFromLine(cor_string, j, status, sep='-') ! 1
    IF_ERROR_RETURN(status=1)
    eci%optimize = .false.
    if (j == 1) eci%optimize = .true.

    call goReadFromLine(line, cor_string, status, sep=';') ! ocean
    IF_ERROR_RETURN(status=1)
    select case (trim(cor_string))
    case ('land', 'Land', 'LAND')
        eci%land_oce = 1
    case ('ocean', 'Ocean', 'OCEAN')
        eci%land_oce = 0
    case default
        eci%land_oce = 2
    end select

    ! setup time profile:
    call Time_Profile_Init( eci%time_profile, var4d_info%var4d_times, trim(eci%treskey), status )
    IF_NOTOK_RETURN(status=1)

    ! ok:
    status = 0

end subroutine Cat_Info_Init

subroutine get_region_specs(zoomed_fname)
    ! Reads Zoomed.nc4 to fill up var4d_info
    ! modules
    use file_netcdf
    use netcdf

    implicit none
    ! in/out
    character(len=*), intent(in)  :: zoomed_fname
    ! constant
    character(len=*), parameter        :: rname = mname//'/get_region_specs'
    ! local
    integer                         :: nc_id, group_id, io_status, num_regions, status
    logical                         :: file_exist
    integer, allocatable            :: ref(:)
    ! begin
    inquire(file=trim(zoomed_fname), exist=file_exist)
    if (.not. file_exist) then
        if (myid == 0) write(0,'(a, " :: ", a, " does not exist")') rname, trim(zoomed_fname)
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if
    nc_id = nc_open(trim(zoomed_fname), 'r')
    var4d_info%nregions = nc_get_dim(nc_id, 'nregions')
    var4d_info%im   = nc_read_var(nc_id, 'im')
    var4d_info%jm   = nc_read_var(nc_id, 'jm')

    ! xref, yref and tref are length (nregions+1), and we need to ignore the first element
    num_regions = var4d_info%nregions
    allocate(var4d_info%xref(num_regions), var4d_info%yref(num_regions), var4d_info%tref(num_regions))
    ref = nc_read_var(nc_id, 'xref')
    var4d_info%xref = ref(2:num_regions+1)
    deallocate(ref)
    ref = nc_read_var(nc_id, 'yref')
    var4d_info%yref = ref(2:num_regions+1)
    deallocate(ref)
    ref = nc_read_var(nc_id, 'tref')
    var4d_info%tref = ref(2:num_regions+1)
    deallocate(ref)

    ! the others are dimension nregions
    var4d_info%xbeg = nc_read_var(nc_id, 'xbeg')
    var4d_info%xend = nc_read_var(nc_id, 'xend')
    var4d_info%ybeg = nc_read_var(nc_id, 'ybeg')
    var4d_info%yend = nc_read_var(nc_id, 'yend')

    var4d_info%dx   = nc_get_attr(nc_id, 'dx')
    var4d_info%dy   = nc_get_attr(nc_id, 'dy')
    var4d_info%zoom_def_name = nc_get_attr(nc_id, 'zoom_def')
    call nc_close(nc_id)
    ! still to fill: region_name, n_hor, tracer, var4d_times

end subroutine get_region_specs

subroutine get_latlon_grid(fname)
    ! Read the zoomed info from Zoomed.nc4 and create vec2ll
    ! --- modules ---------------------------------------------
    use file_netcdf

    implicit none
    ! --- in/out ----------------------------------------------
    character(len=*), intent(in)    :: fname
    ! --- const -----------------------------------------------
    character(len=*), parameter     :: rname = mname//'/get_latlon_grid'
    ! --- local -----------------------------------------------
    logical                             :: file_exist
    integer                             :: nc_id, io_status, n_hor, region, grp_id, i, j, i_hor, status
    integer, pointer, dimension(:,:)    :: zoomed, edge
    ! --- begin -----------------------------------------------

    inquire(file=trim(fname), exist=file_exist)
    if (.not. file_exist) then
        if (myid == 0) write(0,'(a, " :: ", a, " does not exist")') rname, trim(fname)
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    allocate(region_data(var4d_info%nregions))

    nc_id = nc_open(trim(fname), 'r', io_status)
    do region = 1, var4d_info%nregions
        grp_id = nc_get_group(nc_id, trim(var4d_info%region_name(region)))
        region_data(region)%zoomed = nc_read_var(grp_id, 'zoomed')
        region_data(region)%edge = nc_read_var(grp_id, 'edge')
        region_data(region)%n_hor = size(region_data(region)%zoomed, 1) * size(region_data(region)%zoomed, 2)
    end do
    call nc_close(nc_id)

    ! count the total n_hor
    n_hor = 0
    do region = 1, var4d_info%nregions
        zoomed => region_data(region)%zoomed
        edge => region_data(region)%edge
        ! zoomed(i,j) == R are all the boxes that are in region R, including the part of the child region that belongs to R, for emission purposes
        ! edge(i,j) < 0 are the boxes in region R that belong to its parent region, in terms of emission
        do j = 1, var4d_info%jm(region)
            do i = 1, var4d_info%im(region)
                if( zoomed(i,j) == region .and. edge(i,j) .ge. 0 ) n_hor = n_hor + 1
            end do ! i
        end do ! j
        nullify(zoomed, edge)
    end do ! region

    allocate(vec2ll(n_hor))
    var4d_info%n_hor = n_hor
    ! now fill vec2ll
    i_hor = 0
    do region = 1, var4d_info%nregions
        zoomed => region_data(region)%zoomed
        edge => region_data(region)%edge
        do j = 1, var4d_info%jm(region)
            do i = 1, var4d_info%im(region)
                if( zoomed(i,j) /= region .or. edge(i,j) < 0 ) cycle
                i_hor = i_hor + 1
                vec2ll(i_hor)%region = region
                vec2ll(i_hor)%i = i
                vec2ll(i_hor)%j = j
                vec2ll(i_hor)%lon = var4d_info%xbeg(region) + (i-0.5)*var4d_info%dx/var4d_info%xref(region)
                vec2ll(i_hor)%lat = var4d_info%ybeg(region) + (j-0.5)*var4d_info%dy/var4d_info%yref(region)
            end do ! i
        end do ! j
        nullify(zoomed, edge)
    end do ! region

    if (i_hor /= n_hor .and. myid == 0) write(0,'("WARNING: i_hor = ", i5, " and n_hor = ", i5, " are not equal")') i_hor, n_hor

end subroutine get_latlon_grid

subroutine read_latlon_covariance(h_corr, status)
    !-----------------------------------------------------------------------
    ! Read latlon correlation matrix from file
    ! Methinks this routine can also be used to construct the mapping from
    ! i_hor (global) to i_hor (category)
    !-----------------------------------------------------------------------

    ! --- modules ---------------------------------------------

    use file_netcdf

    implicit none
    ! --- in/out ----------------------------------------------

    type(Tcorr_space_tracer), intent(inout) :: h_corr
    integer, intent(out)                    :: status

    ! --- const -----------------------------------------------

    character(len=*), parameter        :: rname = mname//'/read_latlon_covariance'

    ! --- local -----------------------------------------------

    integer                             :: nc_id, io_status, i_hor_global, i_hor_cat, region
    logical                             :: file_exists

    ! --- begin -----------------------------------------------

    inquire(file=trim(h_corr%bh_fname), exist=file_exists)
    if (.not. file_exists) then
        if (myid == 0) write(0,'(a, " :: ", a, " does not exist")') rname, trim(h_corr%bh_fname)
        h_corr%file_exists = .false.
        status = 1
        IF_NOTOK_RETURN(status=1)
    else
        if (myid == 0) write(*,'("Reading correlation from ", a)') trim(h_corr%bh_fname)
    end if

    nc_id = nc_open(trim(h_corr%bh_fname),'r')
    h_corr%bh = nc_read_var(nc_id,'B')
    call nc_close(nc_id)

    ! Now also construct the mapping between i_hor(global) and i_hor(categ)
    allocate(h_corr%ihor_cat(var4d_info%n_hor))
    ! the default should be something insane so that the code crashes if wrong elements are ever accessed
    h_corr%ihor_cat = -1073741824
    i_hor_cat = 1
    do i_hor_global = 1, var4d_info%n_hor
        region = vec2ll(i_hor_global)%region
        if (h_corr%regions_included(region)) then
            h_corr%ihor_cat(i_hor_global) = i_hor_cat
            i_hor_cat = i_hor_cat + 1
        end if
    end do

    ! check whether we match the size of the Bh matrix
    if (size(h_corr%bh, 1) /= i_hor_cat-1) then
        if (myid == 0) then
            write(0, '("WARNING:: bh matrix from file ", a, " has dimension ", i5, " times ", i5)') trim(h_corr%bh_fname), size(h_corr%bh, 1), size(h_corr%bh, 2)
            write(0, '("WARNING:: however, counting regions leads to n_hor = ", i5, " for category ", a)') i_hor_cat-1, trim(h_corr%catname)
        end if
    end if

    status = 0

end subroutine read_latlon_covariance

end module pp_data

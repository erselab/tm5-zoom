!### macro's #####################################################
!
#define IF_NOTOK_RETURN(action) if (status/=0) then; write (gol,'("in ",a)') rname; call goErr; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; write (gol,'("in ",a)') rname; call goErr; action; return; end if
#define PRINT_LINE write(*,'("This is file ", a, ", module ", a, ", line ", i5)') __FILE__, rname, __LINE__
!
!#################################################################

!
!  PRE-DEFINED REGIONS FOR AGGREGATION
!
!   1 ... n_reg_rectangular            rectangular regions
!   n_reg_rectangular+1 ... n_reg      country regions
!
!  Array inreg(n_hor,n_reg)
!    inreg(i,j) = fraction of grid cell i located in region j
!

module pp_regions

  ! --- used modules -------------------------

  use go_print, only : gol, goErr
  use pp_data,  only : MAX_FILENAME_LEN
  use pp_mpi,   only : print_mpi

  ! --- in/out -----------------------------

  implicit none

  private

  public :: define_regions, define_time_periods

  ! --- const ------------------------------

  character(len=*), parameter      :: mname = 'pp_regions'

  ! ---- var -------------------------------

contains

!===========================================================================================================
!===========================================================================================================

subroutine define_time_periods(status)
    ! Just like define_regions, this subroutine constructs an array for each category that specifies how much
    ! of each time window falls within the time intervals defined in agg_time_info. For example, if a certain
    ! category has emissions defined over the following windows:
    !
    ! 2009-01-01 2009-01-03
    ! 2009-01-03 2009-01-05
    ! 2009-01-05 2009-01-07
    ! 2009-01-07 2009-01-09
    ! 2009-01-09 2009-01-11
    !
    ! and if agg_time_info(1) has (2009-01-04, 2009-01-08), then the corresponding array should be
    !
    ! (/ 0.0, 0.5, 1.0, 0.5, 0.0 /)
    !
    ! --- modules ---------------------------------------------
    use pp_data, only : n_agg_time, agg_time_info, n_unique_cats, unique_cat_names, n_agg_time_xtrac
    use pp_data, only : em_cat_info, var4d_info, in_period, vpp_tasks, in_period_dual, xtrac_agg_times
    use pp_data, only : in_period_corr, n_agg_time_corr, corr_agg_times, tracer_names
    use pp_data, only : num_grids, in_period_grid, grid_emis
    use pp_types,only : min_overlap
    use go_time, only : Time_Profile_Covers
    use go_date, only : TDate, operator(==)

    implicit none
    ! --- in/out ----------------------------------------------
    integer, intent(out)    :: status
    ! --- const -----------------------------------------------
    character(len=*), parameter     :: rname = mname//'/define_time_periods'
    ! --- local -----------------------------------------------
    integer                         :: region, i_cat, n_cats, i, nperiod, u_cat, j
    integer                         :: i_time, i_period, n_overlap, itr, num_tracers, i_grid
    character(len=256), allocatable :: cat_names(:)
    integer, allocatable            :: index_array(:), ip(:)
    real, allocatable               :: ff(:), box_frac(:)
    type(TDate)                     :: t1, t2
    ! --- begin -----------------------------------------------
    call print_mpi(rname//": starting")

    num_tracers = var4d_info%ntracers

    allocate(in_period(num_tracers))
    do itr = 1, num_tracers
        allocate(in_period(itr)%cat(n_unique_cats(itr)))
        do i_cat = 1, n_unique_cats(itr)
            in_period(itr)%cat(i_cat)%name = trim(unique_cat_names(itr)%cat_name(i_cat))
        end do
        do region = 1, var4d_info%nregions
            do i_cat = 1, var4d_info%tracer(itr)%ncat(region)
                u_cat = em_cat_info(region)%tracer(itr)%cat(i_cat)%cat_num
                in_period(itr)%cat(u_cat)%time_prof => em_cat_info(region)%tracer(itr)%cat(i_cat)%time_profile
            end do
        end do
    end do

    ! now fill the in_period structure
    do itr = 1, num_tracers
        do i = 1, n_unique_cats(itr)
            nperiod = in_period(itr)%cat(i)%time_prof%n_period
            allocate(in_period(itr)%cat(i)%frac(n_agg_time(itr), nperiod))
            in_period(itr)%cat(i)%frac = 0.0
            ! also allocate the structure agg_time, to hold indices of 1,... nperiod which contribute to
            ! each individual aggregation times
            allocate(in_period(itr)%cat(i)%agg_time(n_agg_time(itr)))

            do i_time = 1, n_agg_time(itr)
                allocate(in_period(itr)%cat(i)%agg_time(i_time)%idx(nperiod))
                in_period(itr)%cat(i)%agg_time(i_time)%num = 0

                t1 = agg_time_info(itr)%agg_times(i_time)%t_start
                t2 = agg_time_info(itr)%agg_times(i_time)%t_end
                call Time_Profile_Covers(in_period(itr)%cat(i)%time_prof, t1, t2, n_overlap, ip, ff, box_frac, status)
                IF_NOTOK_RETURN(status=1)

                do i_period = 1, n_overlap
                    in_period(itr)%cat(i)%frac(i_time,ip(i_period)) = box_frac(i_period)
                end do ! i_period

                j = 1
                do i_period = 1, nperiod
                    if (in_period(itr)%cat(i)%frac(i_time,i_period) .ge. min_overlap) then
                        in_period(itr)%cat(i)%agg_time(i_time)%idx(j) = i_period
                        j = j+1
                    end if
                end do ! i_period
                in_period(itr)%cat(i)%agg_time(i_time)%num = j-1

            end do ! i_time
        end do ! i

        ! finally, set up pointers from em_cat_info to in_period%frac
        do region = 1, var4d_info%nregions
            do i_cat = 1, var4d_info%tracer(itr)%ncat(region)
                u_cat = em_cat_info(region)%tracer(itr)%cat(i_cat)%cat_num
                em_cat_info(region)%tracer(itr)%cat(i_cat)%in_period => in_period(itr)%cat(u_cat)%frac
            end do
        end do
    end do ! itr

    ! Now define the in_period_grid structure for rectangular grids
    if (num_grids > 0) then
        allocate(in_period_grid(num_tracers))
        do itr = 1, num_tracers
            allocate(in_period_grid(itr)%cat(n_unique_cats(itr)))
            do i_cat = 1, n_unique_cats(itr)
                in_period_grid(itr)%cat(i_cat)%name = trim(unique_cat_names(itr)%cat_name(i_cat))
            end do ! i_cat
            do region = 1, var4d_info%nregions
                do i_cat = 1, var4d_info%tracer(itr)%ncat(region)
                    u_cat = em_cat_info(region)%tracer(itr)%cat(i_cat)%cat_num
                    in_period_grid(itr)%cat(u_cat)%time_prof => em_cat_info(region)%tracer(itr)%cat(i_cat)%time_profile
                end do ! i_cat
            end do ! region
        end do ! itr

        ! now fill the in_period_grid structure
        do itr = 1, num_tracers
            do i = 1, n_unique_cats(itr)
                nperiod = in_period_grid(itr)%cat(i)%time_prof%n_period
                ! number of aggregation times is the number of grids
                allocate(in_period_grid(itr)%cat(i)%frac(num_grids, nperiod))
                in_period_grid(itr)%cat(i)%frac = 0.0
                ! also allocate the structure agg_time, to hold indices of 1,... nperiod which contribute to
                ! each individual aggregation times
                allocate(in_period_grid(itr)%cat(i)%agg_time(num_grids))

                do i_grid = 1, num_grids
                    allocate(in_period_grid(itr)%cat(i)%agg_time(i_grid)%idx(nperiod))
                    in_period_grid(itr)%cat(i)%agg_time(i_grid)%num = 0

                    t1 = grid_emis(i_grid)%t_start
                    t2 = grid_emis(i_grid)%t_end
                    call Time_Profile_Covers(in_period_grid(itr)%cat(i)%time_prof, t1, t2, n_overlap, ip, ff, box_frac, status)
                    IF_NOTOK_RETURN(status=1)

                    do i_period = 1, n_overlap
                        in_period_grid(itr)%cat(i)%frac(i_grid,ip(i_period)) = box_frac(i_period)
                    end do ! i_period

                    j = 1
                    do i_period = 1, nperiod
                        if (in_period_grid(itr)%cat(i)%frac(i_grid,i_period) .ge. min_overlap) then
                            in_period_grid(itr)%cat(i)%agg_time(i_grid)%idx(j) = i_period
                            j = j+1
                        end if
                    end do ! i_period
                    in_period_grid(itr)%cat(i)%agg_time(i_grid)%num = j-1

                end do ! i_grid
            end do ! i

            ! finally, set up pointers from em_cat_info to in_period_grid%frac
            do region = 1, var4d_info%nregions
                do i_cat = 1, var4d_info%tracer(itr)%ncat(region)
                    u_cat = em_cat_info(region)%tracer(itr)%cat(i_cat)%cat_num
                    em_cat_info(region)%tracer(itr)%cat(i_cat)%in_period_grid => in_period_grid(itr)%cat(u_cat)%frac
                end do
            end do

        end do ! itr

    end if ! num_grids > 0

    ! Now fill in the within-tracer correlation times
    allocate(in_period_corr(num_tracers))
    do itr = 1, num_tracers
        allocate(in_period_corr(itr)%cat(n_unique_cats(itr)))
        do i_cat = 1, n_unique_cats(itr)
            in_period_corr(itr)%cat(i_cat)%name = trim(unique_cat_names(itr)%cat_name(i_cat))
        end do
        do region = 1, var4d_info%nregions
            do i_cat = 1, var4d_info%tracer(itr)%ncat(region)
                u_cat = em_cat_info(region)%tracer(itr)%cat(i_cat)%cat_num
                in_period_corr(itr)%cat(u_cat)%time_prof => em_cat_info(region)%tracer(itr)%cat(i_cat)%time_profile
            end do
        end do
    end do

    ! now fill in the 'frac' arrays of in_period_corr
    do itr = 1, num_tracers
        do i = 1, n_unique_cats(itr)
            nperiod = in_period_corr(itr)%cat(i)%time_prof%n_period
            allocate(in_period_corr(itr)%cat(i)%frac(n_agg_time_corr(itr), nperiod))
            in_period_corr(itr)%cat(i)%frac = 0.0

            allocate(in_period_corr(itr)%cat(i)%agg_time(n_agg_time_corr(itr)))

            do i_time = 1, n_agg_time_corr(itr)
                allocate(in_period_corr(itr)%cat(i)%agg_time(i_time)%idx(nperiod))
                in_period_corr(itr)%cat(i)%agg_time(i_time)%num = 0

                t1 = corr_agg_times(itr)%agg_times(i_time)%t_start
                t2 = corr_agg_times(itr)%agg_times(i_time)%t_end
                call Time_Profile_Covers(in_period_corr(itr)%cat(i)%time_prof, t1, t2, n_overlap, ip, ff, box_frac, status)
                IF_NOTOK_RETURN(status=1)
                do i_period = 1, n_overlap
                    in_period_corr(itr)%cat(i)%frac(i_time, ip(i_period)) = box_frac(i_period)
                end do ! i_period

                j = 1
                do i_period = 1, nperiod
                    if (in_period_corr(itr)%cat(i)%frac(i_time, i_period) .ge. min_overlap) then
                        in_period_corr(itr)%cat(i)%agg_time(i_time)%idx(j) = i_period
                        j = j+1
                    end if
                end do ! i_period
                in_period_corr(itr)%cat(i)%agg_time(i_time)%num = j-1

            end do ! i_time
        end do ! i (cat)

        ! Set up pointers from em_cat_info to in_period_corr%frac
        do region = 1, var4d_info%nregions
            do i_cat = 1, var4d_info%tracer(itr)%ncat(region)
                u_cat = em_cat_info(region)%tracer(itr)%cat(i_cat)%cat_num
                em_cat_info(region)%tracer(itr)%cat(i_cat)%in_period_corr => in_period_corr(itr)%cat(u_cat)%frac
            end do ! i_cat
        end do ! region
    end do ! itr

    ! now fill in the cross-tracer aggregation times
    ! we need to use a separate 'in_period' variable, called in_period_dual
    allocate(in_period_dual(num_tracers))
    do itr = 1, num_tracers
        allocate(in_period_dual(itr)%cat(n_unique_cats(itr)))
        do i_cat = 1, n_unique_cats(itr)
            in_period_dual(itr)%cat(i_cat)%name = trim(unique_cat_names(itr)%cat_name(i_cat))
        end do
        do region = 1, var4d_info%nregions
            do i_cat = 1, var4d_info%tracer(itr)%ncat(region)
                u_cat = em_cat_info(region)%tracer(itr)%cat(i_cat)%cat_num
                in_period_dual(itr)%cat(u_cat)%time_prof => em_cat_info(region)%tracer(itr)%cat(i_cat)%time_profile
            end do
        end do
    end do

    ! now fill in the 'frac' arrays of in_period_dual
    do itr = 1, num_tracers
        do i = 1, n_unique_cats(itr)
            nperiod = in_period_dual(itr)%cat(i)%time_prof%n_period
            allocate(in_period_dual(itr)%cat(i)%frac(n_agg_time_xtrac, nperiod))
            in_period_dual(itr)%cat(i)%frac = 0.0

            allocate(in_period_dual(itr)%cat(i)%agg_time(n_agg_time_xtrac))

            do i_time = 1, n_agg_time_xtrac
                allocate(in_period_dual(itr)%cat(i)%agg_time(i_time)%idx(nperiod))
                in_period_dual(itr)%cat(i)%agg_time(i_time)%num = 0

                t1 = xtrac_agg_times(i_time)%t_start
                t2 = xtrac_agg_times(i_time)%t_end
                call Time_Profile_Covers(in_period_dual(itr)%cat(i)%time_prof, t1, t2, n_overlap, ip, ff, box_frac, status)
                IF_NOTOK_RETURN(status=1)
                do i_period = 1, n_overlap
                    in_period_dual(itr)%cat(i)%frac(i_time,ip(i_period)) = box_frac(i_period)
                end do ! i_period

                j = 1
                do i_period = 1, nperiod
                    if (in_period_dual(itr)%cat(i)%frac(i_time, i_period) .ge. min_overlap) then
                        in_period_dual(itr)%cat(i)%agg_time(i_time)%idx(j) = i_period
                        j = j+1
                    end if
                end do ! i_period
                in_period_dual(itr)%cat(i)%agg_time(i_time)%num = j-1

            end do ! i_time
        end do ! i

        ! finally, set up pointers from em_cat_info to in_period_dual%frac
        do region = 1, var4d_info%nregions
            do i_cat = 1, var4d_info%tracer(itr)%ncat(region)
                u_cat = em_cat_info(region)%tracer(itr)%cat(i_cat)%cat_num
                em_cat_info(region)%tracer(itr)%cat(i_cat)%in_period_dual => in_period_dual(itr)%cat(u_cat)%frac
            end do
        end do
    end do ! itr

    ! Get the in_period_corr(itr)%agg_times(i_time)%ip to point to the correct time period of agg_time_info(itr)%agg_times
    do itr = 1, num_tracers
        do i_time = 1, n_agg_time_corr(itr)
            allocate(corr_agg_times(itr)%agg_times(i_time)%ip(1))
            corr_agg_times(itr)%agg_times(i_time)%ip = -1 ! nonsense, to crash if index not found

            do i = 1, n_agg_time(itr)
                if (agg_time_info(itr)%agg_times(i)%t_start == corr_agg_times(itr)%agg_times(i_time)%t_start .and. &
                    agg_time_info(itr)%agg_times(i)%t_end == corr_agg_times(itr)%agg_times(i_time)%t_end) then
                    corr_agg_times(itr)%agg_times(i_time)%ip(1) = i
                    exit
                end if
            end do ! i

            if (corr_agg_times(itr)%agg_times(i_time)%ip(1) == -1) then
                write(*,'("Time slot ", i3, " specified for within-tracer correlation does not have a correponding period for tracer ", a)') i_time, trim(tracer_names(itr))
                status = 1
                IF_NOTOK_RETURN(status=1)
            end if

        end do ! i_time
    end do ! itr

    ! now get xtrac_agg_times(i_time)%ip to be the index of agg_time_info(itr)%agg_times which points
    ! to the same time interval
    do i_time = 1, n_agg_time_xtrac
        allocate(xtrac_agg_times(i_time)%ip(num_tracers))
        do itr = 1, num_tracers
            xtrac_agg_times(i_time)%ip(itr) = -1 ! nonsense, to crash if index not found
            do i = 1, n_agg_time(itr)
                if (agg_time_info(itr)%agg_times(i)%t_start == xtrac_agg_times(i_time)%t_start .and. agg_time_info(itr)%agg_times(i)%t_end == xtrac_agg_times(i_time)%t_end) then
                    xtrac_agg_times(i_time)%ip(itr) = i
                    exit
                end if
            end do ! i
            if (xtrac_agg_times(i_time)%ip(itr) == -1) then
                write(*,'("Time slot ", i3, " specified for cross-tracer correlation does not have a correponding period for tracer ", i2)') i_time, itr
                status = 1
                IF_NOTOK_RETURN(status=1)
            end if
        end do ! itr
    end do ! i_time

    call print_mpi(rname//": done")
    status = 0

end subroutine define_time_periods

subroutine define_regions( status )

    ! --- modules ---------------------------------------------
    use pp_data,                   only : n_reg_transcom, n_reg, reg_areas !, n_reg_rectangular
    use pp_data,                   only : inreg, inreg_names, var4d_info, num_grids, reg_land_oce

    implicit none

    ! --- in/out ----------------------------------------------
    integer, intent(out)               :: status

    ! --- const -----------------------------------------------
    character(len=*), parameter        :: rname = mname//'/define_regions'

    ! --- begin -----------------------------------------------
    call print_mpi(rname//": starting")

    status = 0

    allocate(inreg(n_reg,var4d_info%n_hor))
    allocate(reg_areas(n_reg))
    allocate(inreg_names(n_reg))
    allocate(reg_land_oce(n_reg))

    !if ( n_reg_rectangular > 0) call define_regions_rectangular( status )
    !IF_NOTOK_RETURN(status=1)

    if ( n_reg_transcom > 0) call define_regions_transcom(status)
    IF_NOTOK_RETURN(status=1)

    if ( num_grids > 0 ) call define_grid(status)
    IF_NOTOK_RETURN(status=1)

    ! Now create a list of indices per region, which are the elements of (1, ... var4d_info%n_hor) with non-zero
    ! overlap with each region

    if (n_reg > 0) call calculate_region_indices(status)
    IF_NOTOK_RETURN(status=1)

    call print_mpi(rname//": done")
    status = 0

end subroutine define_regions

subroutine calculate_region_indices(status)

    ! For a particular region (say, N American Temperate), calculates the indices within 1, ... var4d_info%n_hor, which
    ! have non-zero overlaps with N American Temperate

    ! --- modules ---------------------------------------------
    use pp_data,                   only : indices_per_region, n_reg, inreg, var4d_info
    use pp_types,                  only : min_overlap

    implicit none

    ! --- in/out ----------------------------------------------
    integer, intent(out)    :: status

    ! --- const -----------------------------------------------
    character(len=*), parameter        :: rname = mname//'/calculate_region_indices'

    ! --- local -----------------------------------------------
    integer                 :: i_reg, i_hor, list_index

    allocate(indices_per_region(n_reg))

    do i_reg = 1, n_reg
        allocate(indices_per_region(i_reg)%idx(var4d_info%n_hor))
        indices_per_region(i_reg)%num = 0
        ! Although we've allocated n_hor elements, only the first 'num' will be meaningful
        ! Fill the rest with nonsense, to trigger an error if they're accessed
        indices_per_region(i_reg)%idx = -9999

        list_index = 1
        do i_hor = 1, var4d_info%n_hor
            if (inreg(i_reg, i_hor) .ge. min_overlap) then
                ! this pixel has a contribution to this region
                indices_per_region(i_reg)%idx(list_index) = i_hor
                list_index = list_index + 1
                indices_per_region(i_reg)%num = indices_per_region(i_reg)%num + 1
            end if
        end do
    end do

    status = 0

end subroutine calculate_region_indices

!===========================================================================================================
!===========================================================================================================

  subroutine define_regions_transcom(status)

    ! --- modules ---------------------------------------------

    use go_rc,                     only : Init, Done, ReadRc, TRcFile
    use go_string,                 only : goSplitLine
    use pp_data,                   only : n_reg_transcom, n_corr_reg !, n_reg_rectangular
    use pp_data,                   only : reg_t3_info, corr_reg_indices
    use pp_data,                   only : var4d_info, vec2ll, rcfile
    use pp_data,                   only : inreg, inreg_names, reg_areas, reg_land_oce
    use netcdf
    use file_netcdf
    use string_functions
    !use pp_data,                   only : vpp_paths
    use pp_data,                   only : coastal_thresh
    use pp_types,                  only : MAX_REGION_NAME_LEN
    use pp_mpi,                    only : myid

    implicit none
    ! --- in/out ----------------------------------------------
    integer, intent(out)               :: status

    ! --- const -----------------------------------------------

    character(len=*), parameter        :: rname = mname//'/define_regions_transcom'

    ! --- local -----------------------------------------------

    type(TrcFile)                      :: rcF

    character(len=MAX_FILENAME_LEN)    :: FFileName

    integer                            :: i_reg_transcom

    character(len=MAX_FILENAME_LEN)    :: line
    character(len=256)                 :: corr_reg_name
    character(len=MAX_REGION_NAME_LEN), allocatable    :: transcom_region_names(:)
    character(len=:), allocatable      :: unified_region_names

    integer                            :: i_transcom, n_transcom

    real, allocatable                  :: region_mask(:,:)      ! fraction region area / grid cell area
    real, allocatable                  :: region_areas(:)       ! surface area of each region, to be read from file
    real, allocatable                  :: land_mask(:,:)

    integer                            :: i_hor, attr_xtype

    real                               :: lon, lat, mask_lon_res, mask_lat_res
    integer                            :: region, mask_lons, mask_lats

    integer                            :: i_reg, nc_id, dimid_lat, dimid_lon, dimid_reg, io_status, varid, varid2, reg_name_total_length
    integer                            :: i, j, i0, j0
    real                               :: dxr, dyr, land_fraction

    ! Debug
    !integer                            :: dim_nhor, dim_nreg, dim_cat, var_lat, var_lon, var_inreg, i_cat, var_lsmask
    !real, allocatable                  :: land_fraction(:,:)
    ! End debug

    ! --- begin -----------------------------------------------
    call print_mpi(rname//": starting")

    call Init( rcF, rcfile, status )
    IF_NOTOK_RETURN(status=1)
    call ReadRc( rcF, 't3_region_file' , FFileName, status)
    IF_NOTOK_RETURN(status=1)

    ! read land_mask
    nc_id = nc_open(FFileName, 'r')

    ! read region names
    io_status = nf90_inquire_attribute(nc_id, NF90_GLOBAL, 'REGION_NAMES', len=reg_name_total_length, xtype=attr_xtype)
    ! Throw an error based on attr_xtype, if it's not a character array
    if (attr_xtype .ne. NF90_CHAR) then
       if (attr_xtype .eq. NF90_STRING) then
          write(0,'("Attribute REGION_NAMES is a string. Netcdf fortran cannot read strings. Please convert to character array")')
       else
          write(0,'("Attribute REGION_NAMES is not a character array, nor is it a string. Do not know what to do")')
       end if
       status = 1
       IF_NOTOK_RETURN(status=1)
    end if
    allocate(character(reg_name_total_length) :: unified_region_names)
    io_status = nf90_get_att(nc_id, NF90_GLOBAL, 'REGION_NAMES', unified_region_names)
    call string_split(unified_region_names, ',', transcom_region_names)
    do i = 1, n_reg_transcom
        reg_t3_info(i)%reg_transcom_name = trim(adjustl(transcom_region_names(i)))
        reg_t3_info(i)%n_transcom = i
    end do

    ! read surface area of all the regions
    region_areas = nc_read_var(nc_id, 'AREA')

    ! read dimensions for region mask
    io_status = nf90_inq_dimid(nc_id, 'LAT', dimid_lat)
    io_status = nf90_inq_dimid(nc_id, 'LON', dimid_lon)
    io_status = nf90_inq_dimid(nc_id, 'REGIONS', dimid_reg)
    io_status = nf90_inq_varid(nc_id, 'T3_REGION', varid)
    mask_lons = nc_get_dim(nc_id, 'LON')
    mask_lats = nc_get_dim(nc_id, 'LAT')
    mask_lon_res = 360.0/mask_lons
    mask_lat_res = 180.0/mask_lats
    allocate(region_mask(mask_lons, mask_lats))

    io_status = nf90_inq_varid(nc_id, 'REGION_IS_LAND', varid2)
    if (io_status == NF90_NOERR) then
        io_status = nf90_get_var(nc_id, varid2, reg_land_oce)
    else
        reg_land_oce(:) = 2
    end if

    allocate(land_mask(mask_lons, mask_lats))
    io_status = nf90_inq_varid(nc_id, 'LSMASK', varid2)
    io_status = nf90_get_var(nc_id, varid2, land_mask)

    ! Debug
    !allocate(land_fraction(n_reg_transcom, var4d_info%n_hor))
    ! End debug

    ! read region mask
    do i_transcom = 1, n_reg_transcom
        i_reg = i_transcom !+ n_reg_rectangular
        ! transfer the correct surface area to reg_areas
        reg_areas(i_reg) = region_areas(i_transcom)
        io_status = nf90_get_var(nc_id, varid, region_mask, start=(/1,1,i_transcom/), count=(/mask_lons,mask_lats,1/))
        ! region_mask is now n_lon x n_lat, with ones for cells within region i_transcom
        inreg(i_reg,:) = 0.0

        ! new code
        allocate(reg_t3_info(i_reg)%inreg(var4d_info%n_hor, 0:2))
        reg_t3_info(i_reg)%inreg = 0.0
        reg_t3_info(i_reg)%reg_area = region_areas(i_reg)
        reg_t3_info(i_reg)%land_oce = reg_land_oce(i_reg)
        ! end new code

        do i_hor = 1, var4d_info%n_hor
            lon = vec2ll(i_hor)%lon
            lat = vec2ll(i_hor)%lat
            region = vec2ll(i_hor)%region
            dxr = var4d_info%dx/var4d_info%xref(region)
            dyr = var4d_info%dy/var4d_info%yref(region)
            ! fill in inreg(i_reg, i_hor) with the fraction of the grid cell i_hor that is inside region i_reg, which in this case is transcom region i_transcom
            ! mask_lon_res is, for example, 0.5 (degrees)
            i0 = int((lon - dxr/2.0 + 180.0)/mask_lon_res + 1)
            j0 = int((lat - dyr/2.0 +  90.0)/mask_lat_res + 1)

            !land_fraction(i_reg, i_hor) = 0.0 ! also calculate the land fraction of i_hor
            land_fraction = 0.0
            do i = i0, i0 + int(dxr/mask_lon_res) - 1
                do j = j0, j0 + int(dyr/mask_lat_res) - 1
                    inreg(i_reg, i_hor) = inreg(i_reg, i_hor) + region_mask(i,j)
                    land_fraction = land_fraction + land_mask(i,j)
                end do
            end do
            inreg(i_reg, i_hor) = inreg(i_reg, i_hor)/(dxr/mask_lon_res)/(dyr/mask_lat_res) ! divide by the total number of region_mask cells within
            land_fraction = land_fraction/(dxr/mask_lon_res)/(dyr/mask_lat_res) ! land fraction of this i_hor pixel

            ! reg_t3_info(i_reg)%inreg(:,i) provides info about what inreg should be in case of ocean (i=0), land (i=1) and mixed or unknown (i=2)
            ! categories. The idea is that sometimes there are flux categories that are known to be purely land or purely ocean, such as biomass burning.
            ! If a category is known to be purely land, e.g., it should not contribute to a mask that is obviously an oceanic mask. Say a coastal pixel
            ! has a certain 'land biosphere' flux. Now suppose an 'ocean' region, such as 'Northern Extra-Tropical Ocean', overlaps with 40% of that pixel.
            ! In the normal case, 40% of that 'land biosphere' flux would end up in that 'Northern Extra-Tropical Ocean' region, which is (a) wrong,
            ! (b) significant in the NH summer. To avoid this, when we are aggregating for an obviously ocean or obviously land region (from the value of
            ! reg_land_oce or reg_t3_info(i_reg)%land_oce), and if a flux category is obviously marked 'land' or 'ocean' in the rc file, we should make
            ! sure that land flux categories do not contribute to ocean aggregate regions and vice versa. In the above example, "Northern Extra-Tropical
            ! Ocean" should get 0% of the land flux and 100% of the ocean flux from that pixel, and "Northern Extra-Tropical Land" should get 100% of
            ! the land flux and 0% of the ocean flux from that pixel. If i_reg refers to "Northern Extra-Tropical Ocean", then this will be achieved by
            ! setting reg_t3_info(i_reg)%inreg(i_hor, 0) = 1, reg_t3_info(i_reg)%inreg(i_hor, 1) = 0, and reg_t3_info(i_reg)%inreg(i_hor, 2) = inreg(i_reg, i_hor).
            ! In words, if a category is explicitly ocean, add the entire flux from that category in this pixel to i_reg (i.e., not just 40%). If a category is
            ! explicitly land, do not add any of the flux from that category to i_reg. If the flux category is neither, add 40% of the flux in that category
            ! from pixel i_hor to region i_reg.

            ! For mixed/unknown categories, or by default, just use fractional area
            reg_t3_info(i_reg)%inreg(i_hor, :) = inreg(i_reg, i_hor)
            ! This entire exercise is necessary only for coastal pixels, and only when there is some overlap of pixel i_hor with region i_reg
            if (land_fraction > coastal_thresh .and. land_fraction < (1.0-coastal_thresh) .and. inreg(i_reg, i_hor) > coastal_thresh) then
                ! Only if the aggregation region is known to be an exclusively land or exclusively ocean region
                if (reg_land_oce(i_reg) == 0 .or. reg_land_oce(i_reg) == 1) then
                    reg_t3_info(i_reg)%inreg(i_hor, reg_land_oce(i_reg)) = 1.0
                    reg_t3_info(i_reg)%inreg(i_hor, 1-reg_land_oce(i_reg)) = 0.0
                end if
            end if

        end do ! i_hor
    end do ! i_transcom or i_reg

    call nc_close(nc_id)

    ! Debug: write out the different inreg-s
    !write(FFileName, '(a, "/inreg.nc")') trim(vpp_paths%outputdir)
    !nc_id = nc_open(FFileName, 'c')

    !io_status = nf90_def_dim(nc_id, 'regions', n_reg_transcom, dim_nreg)
    !io_status = nf90_def_dim(nc_id, 'nhor', var4d_info%n_hor, dim_nhor)
    !io_status = nf90_def_dim(nc_id, 'cats', 3, dim_cat)

    !io_status = nf90_def_var(nc_id, 'lat', NF90_FLOAT, (/ dim_nhor /), var_lat)
    !io_status = nf90_def_var(nc_id, 'lon', NF90_FLOAT, (/ dim_nhor /), var_lon)
    !io_status = nf90_def_var(nc_id, 'inreg', NF90_DOUBLE, (/ dim_cat, dim_nreg, dim_nhor /), var_inreg)
    !io_status = nf90_def_var(nc_id, 'land_fraction', NF90_DOUBLE, (/ dim_nreg, dim_nhor /), var_lsmask)

    !do i_hor = 1, var4d_info%n_hor
        !lon = vec2ll(i_hor)%lon
        !lat = vec2ll(i_hor)%lat
        !io_status = nf90_put_var(nc_id, var_lat, (/lat/), (/ i_hor /), (/ 1 /))
        !io_status = nf90_put_var(nc_id, var_lon, (/lon/), (/ i_hor /), (/ 1 /))
    !end do

    !do i_reg = 1, n_reg_transcom
        !do i_cat = 1, 3
            !io_status = nf90_put_var(nc_id, var_inreg, reg_t3_info(i_reg)%inreg(:, i_cat-1), (/i_cat, i_reg, 1/), (/1, 1, var4d_info%n_hor/))
        !end do
    !end do

    !io_status = nf90_put_var(nc_id, var_lsmask, land_fraction, (/1, 1/), (/n_reg_transcom, var4d_info%n_hor/))

    !call nc_close(nc_id)
    !deallocate(land_fraction)
    ! End debug

    do i_reg = 1, n_reg_transcom
        inreg_names(i_reg) = trim(reg_t3_info(i_reg)%reg_transcom_name)
        !inreg_names(i_reg+n_reg_rectangular) = trim(reg_t3_info(i_reg)%reg_transcom_name)
    end do

    deallocate(region_mask, region_areas, land_mask)

    ! We do not need to calculate the cross-tracer or within-tracer correlations for all the regions for which we are calculating
    ! posterior errors and aggregated fluxes, because that would be expensive. In the rc file, we can specify a list of regions
    ! for which to calculate the posterior correlations. If no such list is given, the correlations are evaluated across all
    ! regions. The regions are spcified as comma-separated names. Here, we read in that string and calculate their indices.
    allocate(corr_reg_indices(n_corr_reg))
    call ReadRc(rcF, 'correlation_regions', unified_region_names, status, default='')
    IF_ERROR_RETURN(status=1)

    if (len(trim(unified_region_names)) == 0) then
        do i_reg = 1, n_corr_reg
            corr_reg_indices(i_reg) = i_reg
        end do
    else
        ! set to something nonsensical to throw an error if not explicitly calculated
        corr_reg_indices = -1
        do i_reg = 1, n_corr_reg-1
            call goSplitLine(unified_region_names, corr_reg_name, ',', unified_region_names, status)
            IF_NOTOK_RETURN(status=1)
            do i_reg_transcom = 1, n_reg_transcom !+ n_reg_rectangular
                if (trim(corr_reg_name) == trim(inreg_names(i_reg_transcom))) then
                    corr_reg_indices(i_reg) = i_reg_transcom
                    exit
                end if
            end do
            !if (i_reg_transcom == n_reg_rectangular+n_reg_transcom .and. corr_reg_indices(i_reg) == -1) then
            if (i_reg_transcom == n_reg_transcom .and. corr_reg_indices(i_reg) == -1) then
                write(*, '("Region ", a, " was not in the list of regions specifed in the mask file")') trim(corr_reg_name)
                status = 1
                IF_NOTOK_RETURN(status=1)
            end if
        end do

        corr_reg_name = trim(unified_region_names)
        i_reg = n_corr_reg
        do i_reg_transcom = 1, n_reg_transcom !+ n_reg_rectangular
            if (trim(corr_reg_name) == trim(inreg_names(i_reg_transcom))) then
                corr_reg_indices(i_reg) = i_reg_transcom
                exit
            end if
        end do
        !if (i_reg_transcom == n_reg_rectangular+n_reg_transcom .and. corr_reg_indices(i_reg) == -1) then
        if (i_reg_transcom == n_reg_transcom .and. corr_reg_indices(i_reg) == -1) then
            write(*, '("Region ", a, " was not in the list of regions specifed in the mask file")') trim(corr_reg_name)
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if
    end if

    call print_mpi(rname//": done")
    status = 0

  end subroutine define_regions_transcom

  !subroutine define_regions_rectangular( status )

    !!-----------------------------------------------------------------------
    !!
    !!-----------------------------------------------------------------------

    !! --- modules ---------------------------------------------

    !use pp_data,                   only : n_reg_rectangular
    !use pp_data,                   only : reg_rect_info
    !use pp_data,                   only : inreg, inreg_names, reg_areas
    !use pp_data,                   only : vec2ll, var4d_info
    !use pp_data,                   only : rcfile
    !use go_rc,                     only : Init, Done, ReadRc, TRcFile
    !use go_string,                 only : goReadFromLine

    !implicit none
    !! --- in/out ----------------------------------------------

    !integer, intent(out)               :: status

    !! --- const -----------------------------------------------

    !character(len=*), parameter        :: rname = mname//'/define_regions_rectangular'

    !! --- local -----------------------------------------------

    !type(TrcFile)                      :: rcF
    !character(len=3)                   :: s_reg
    !character(len=MAX_FILENAME_LEN)    :: line
    !integer                            :: i_reg, i_hor
    !integer                            :: region
    !real                               :: lon1b, lon1t, lat1b, lat1t
    !real                               :: lon2b, lon2t, lat2b, lat2t
    !real                               :: dxr, dyr, xfrac, yfrac

    !! --- begin -----------------------------------------------
    !call print_mpi(rname//": starting")

    !! Open rc file
    !call Init( rcF, rcfile, status )
    !IF_NOTOK_RETURN(status=1)

    !do i_reg = 1, n_reg_rectangular

       !write( s_reg, '(i3.3)' ) i_reg
       !call ReadRc( rcF, 'reg_rectangular.'//s_reg, line, status )
       !IF_NOTOK_RETURN(status=1)

       !call goReadFromLine( line, reg_rect_info(i_reg)%name, status, sep=';' )
       !IF_NOTOK_RETURN(status=1)

       !! Boundaries of region
       !call goReadFromLine( line, reg_rect_info(i_reg)%lat1, status, sep=';' )
       !IF_NOTOK_RETURN(status=1)
       !call goReadFromLine( line, reg_rect_info(i_reg)%lon1, status, sep=';' )
       !IF_NOTOK_RETURN(status=1)
       !call goReadFromLine( line, reg_rect_info(i_reg)%lat2, status, sep=';' )
       !IF_NOTOK_RETURN(status=1)
       !call goReadFromLine( line, reg_rect_info(i_reg)%lon2, status, sep=';' )
       !IF_NOTOK_RETURN(status=1)

       !! Shortcuts to boundaries
       !lon1b = reg_rect_info(i_reg)%lon1
       !lon1t = reg_rect_info(i_reg)%lon2
       !lat1b = reg_rect_info(i_reg)%lat1
       !lat1t = reg_rect_info(i_reg)%lat2

       !! Calculate the surface area
       !reg_areas(i_reg) = calculate_rect_area(lat1b,lat1t,lon1b,lon1t)

       !do i_hor = 1, var4d_info%n_hor

          !region = vec2ll(i_hor)%region

          !dxr = var4d_info%dx/var4d_info%xref(region)
          !dyr = var4d_info%dy/var4d_info%yref(region)

          !! Boundaries of grid cell
          !lon2b = vec2ll(i_hor)%lon - dxr/2.
          !lon2t = vec2ll(i_hor)%lon + dxr/2.
          !lat2b = vec2ll(i_hor)%lat - dyr/2.
          !lat2t = vec2ll(i_hor)%lat + dyr/2.

          !! Fraction of grid cell between boundaries
          !xfrac = max( ( min( lon1t, lon2t ) - max( lon1b, lon2b ) ) / ( lon2t - lon2b ), 0.0 )
          !yfrac = max( ( min( lat1t, lat2t ) - max( lat1b, lat2b ) ) / ( lat2t - lat2b ), 0.0 )

          !inreg(i_reg,i_hor) = xfrac * yfrac

       !end do

    !end do

    !! Close rc file
    !call Done( rcF, status )
    !IF_NOTOK_RETURN(status=1)

    !do i_reg = 1, n_reg_rectangular
        !inreg_names(i_reg) = trim(reg_rect_info(i_reg)%name)
    !end do

    !call print_mpi(rname//": done")
    !status = 0

  !end subroutine define_regions_rectangular

  function calculate_rect_area(lat1, lat2, lon1, lon2)
    ! Given a rectangular region, calculate the surface area in square meters
    ! Formula :
    ! \Delta S = R_e^2 (lon_2 - lon_1) (sin(lat_2)-sin(lat_1))
    ! where lat_2 > lat_1 and lon_2 > lon_1. Also, since all the angles here are in radians,
    ! real latitudes and longitudes should be converted to radians first.
    ! I/O
    implicit none

    real, intent(in) :: lat1, lon1, lat2, lon2
    double precision :: calculate_rect_area
    ! Local
    double precision, parameter :: pi = 3.1415926535897931
    double precision, parameter :: R_e = 6371000.0 ! Radius of Earth in meters, as used by TM5
    double precision, parameter :: d2r = pi/180.   ! conversion factor from degrees to radians

    calculate_rect_area = R_e * R_e * d2r * (lon2-lon1) * (sin(d2r*lat2) - sin(d2r*lat1))

  end function calculate_rect_area

  subroutine define_grid(status)

    ! --- modules ---------------------------------------------
    use pp_data,        only : num_grids, grid_emis, var4d_info, vec2ll

    implicit none
    ! --- in/out ----------------------------------------------
    integer, intent(out)    :: status

    ! --- const -----------------------------------------------
    character(len=*), parameter        :: rname = mname//'/define_grid'

    ! --- local -----------------------------------------------
    integer                 :: i_grid, nlat, nlon, i, j, i_hor, region, num_idx, k
    real                    :: pix_lat_1, pix_lat_2, pix_lon_1, pix_lon_2, lat, lon, dxr, dyr
    real                    :: ovlap_lat_1, ovlap_lat_2, ovlap_lon_1, ovlap_lon_2, ihor_area, ovlap_area
    integer, allocatable    :: idx(:)
    real, allocatable       :: overlap(:)
    character(len=512)      :: print_string

    ! --- begin -----------------------------------------------
    allocate(idx(var4d_info%n_hor))
    allocate(overlap(var4d_info%n_hor))

    do i_grid = 1, num_grids
        nlat = grid_emis(i_grid)%num_lat
        nlon = grid_emis(i_grid)%num_lon

        allocate(grid_emis(i_grid)%inpixel(nlon, nlat))
        allocate(grid_emis(i_grid)%area(nlon, nlat))

        do i = 1, nlon
            pix_lon_1 = grid_emis(i_grid)%lonmin + (i-1)*grid_emis(i_grid)%dlon
            pix_lon_2 = grid_emis(i_grid)%lonmin +     i*grid_emis(i_grid)%dlon

            do j = 1, nlat
                pix_lat_1 = grid_emis(i_grid)%latmin + (j-1)*grid_emis(i_grid)%dlat
                pix_lat_2 = grid_emis(i_grid)%latmin +     j*grid_emis(i_grid)%dlat

                grid_emis(i_grid)%area(i,j) = calculate_rect_area(pix_lat_1, pix_lat_2, pix_lon_1, pix_lon_2)

                num_idx = 0
                idx = 0
                overlap = 0.0

                do i_hor = 1, var4d_info%n_hor
                    ! calculate the fractional contribution of model pixel i_hor to the rectangle contained
                    ! between (pix_lon_1, pix_lon_2) and (pix_lat_1, pix_lat_2)
                    region = vec2ll(i_hor)%region
                    dxr = var4d_info%dx/var4d_info%xref(region)
                    dyr = var4d_info%dy/var4d_info%yref(region)
                    lon = vec2ll(i_hor)%lon - dxr/2.0 ! startpoint lon
                    lat = vec2ll(i_hor)%lat - dyr/2.0 ! satrtpoint lat
                    ! the pixel i_hor is bounded by (lon, lon+dxr), (lat, lat+dyr)
                    ! if i_hor is completely outside the pixel, cycle
                    if (lon .ge. pix_lon_2 .or. lon+dxr .le. pix_lon_1 .or. lat .ge. pix_lat_2 .or. lat+dyr .le. pix_lat_1) cycle

                    ! There is at least some overlap, so calculate the overlap box
                    ovlap_lon_1 = max(lon, pix_lon_1)
                    ovlap_lon_2 = min(lon+dxr, pix_lon_2)
                    ovlap_lat_1 = max(lat, pix_lat_1)
                    ovlap_lat_2 = min(lat+dyr, pix_lat_2)
                    ovlap_area = calculate_rect_area(ovlap_lat_1, ovlap_lat_2, ovlap_lon_1, ovlap_lon_2)
                    ihor_area = calculate_rect_area(lat, lat+dyr, lon, lon+dxr) ! area of the i_hor pixel

                    num_idx = num_idx + 1
                    idx(num_idx) = i_hor
                    overlap(num_idx) = ovlap_area/ihor_area
                end do ! i_hor

                allocate(grid_emis(i_grid)%inpixel(i,j)%indices(num_idx))
                allocate(grid_emis(i_grid)%inpixel(i,j)%ovlap(num_idx))
                grid_emis(i_grid)%inpixel(i,j)%num_indices = num_idx
                grid_emis(i_grid)%inpixel(i,j)%indices = idx(1:num_idx)
                grid_emis(i_grid)%inpixel(i,j)%ovlap = overlap(1:num_idx)

                ! Debug
!                do k = 1, grid_emis(i_grid)%inpixel(i,j)%num_indices
!                    i_hor = grid_emis(i_grid)%inpixel(i,j)%indices(k)
!                    write(print_string,'("For grid ", i1, ", pixel (", i3, ",", i3, ") between lats (", f5.1, ",", f5.1, ") and &
!                        lons (", f6.1, ",", f6.1, ") has overlap ", f6.3, " with horizontal cell in region ", i1, &
!                        " centered at (", f5.1, ",", f6.1, ")")') i_grid, j, i, pix_lat_1, pix_lat_2, pix_lon_1, pix_lon_2, &
!                        grid_emis(i_grid)%inpixel(i,j)%ovlap(k), vec2ll(i_hor)%region, vec2ll(i_hor)%lat, vec2ll(i_hor)%lon
!                    call print_mpi(print_string, 0) ! print to STDERR
!                end do
                ! End debug

            end do ! j
        end do ! i

    end do ! i_grid

    deallocate(idx, overlap)

    status = 0

  end subroutine define_grid

end module pp_regions

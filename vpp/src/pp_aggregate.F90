!### macro's #####################################################
!
#define PRINTLINE write (gol,'("file ", a,", module ", a, ", line ", i5)') __FILE__, rname, __LINE__ ; call goPr
#define IF_NOTOK_RETURN(action) if (status/=0) then; write (gol,'("in ",a)') rname; call goErr; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; write (gol,'("in ",a)') rname; call goErr; action; return; end if
!
!#################################################################

!
!  AGGREGATE FIELDS TO LARGER REGIONS
!

module pp_aggregate

  ! --- used modules -------------------------

  use go_print,                only : gol, goErr, goPr
  !use pp_data,                 only : inreg, in_period, Temis_data, inreg_names
  use pp_mpi,                  only : myid, print_mpi
  use pp_types,                only : min_overlap, Temis_data

  ! --- in/out -----------------------------

  implicit none

  private

  public :: aggregate_field, aggregate_apri_error, aggregate_apos_error
  public :: aggregate_grid, aggregate_apri_grid_error, aggregate_apos_grid_error

  ! --- const ------------------------------

  character(len=*), parameter      :: mname = 'pp_aggregate'

  ! ---- var -------------------------------

contains

!===========================================================================================================
!===========================================================================================================

subroutine aggregate_field( fld_in, fld_out, status )

    !-----------------------------------------------------------------------
    ! Aggregate field to larger regions (just sum)
    !
    ! fld_in is type(Temis_data), dimension(var4d_info%n_hor)
    ! fld_out is type(Tcov_output), dimension(num_tracers)
    !-----------------------------------------------------------------------

    ! --- modules ---------------------------------------------
    use pp_data, only : var4d_info, em_cat_info, n_reg, n_agg_time, n_unique_cats , vec2ll
    use pp_data, only : reg_t3_info, in_period
    use go_date, only : TDate, TIncrDate, SystemDate, operator(-), Pretty_print
    use pp_types,only : Tcov_output
    use omp_lib

    implicit none

    ! --- in/out ----------------------------------------------
    type(Temis_data), intent(in)        :: fld_in(:)
    type(Tcov_output), intent(inout)    :: fld_out(:)
    integer, intent(out)                :: status

    ! --- const -----------------------------------------------
    character(len=*), parameter        :: rname = mname//'/aggregate_field'

    ! --- local -----------------------------------------------
    integer :: i_cat, i_mo, i_hor, i_reg, i, u_cat, region, ntrace, itr
    double precision, pointer   :: inreg(:)
    type(TDate)             :: t0, t1
    type(TIncrDate)         :: dt
    double precision, allocatable :: scratch_d3(:,:,:)
    character(len=512)      :: print_string

    ! --- begin -----------------------------------------------

    call print_mpi(rname//": starting")

    ntrace = var4d_info%ntracers

    ! Initialize output field
    do itr = 1, ntrace
        fld_out(itr)%d3 = 0.0
    end do

    t0 = SystemDate()
    ! Calculate prior/posterior aggregated totals
    do itr = 1, ntrace
        !$omp parallel private(i_hor,region,i_cat,u_cat,i_reg,inreg,i_mo,scratch_d3)
        allocate(scratch_d3, mold=fld_out(itr)%d3)
        scratch_d3 = 0.0
        !$omp do schedule(dynamic)
        do i_hor = 1, var4d_info%n_hor
            region = fld_in(i_hor)%region
            !write(print_string,'(i0, " of ", i0)') i_hor, var4d_info%n_hor
            !call print_mpi(print_string)
            do i_cat = 1, fld_in(i_hor)%tracer(itr)%n_cat
                u_cat = em_cat_info(region)%tracer(itr)%cat(i_cat)%cat_num ! unique category number, for indexing in_period and fld_out
                do i_reg = 1, n_reg
                    inreg => reg_t3_info(i_reg)%inreg(:, em_cat_info(region)%tracer(itr)%cat(i_cat)%land_oce)
                    do i_mo = 1, n_agg_time(itr)
                        !fld_out(itr)%d3(i_reg,i_mo,u_cat) = fld_out(itr)%d3(i_reg,i_mo,u_cat) + inreg(i_hor) * &
                            !sum(in_period(itr)%cat(u_cat)%frac(i_mo,:) * fld_in(i_hor)%tracer(itr)%cat_data(i_cat)%emis_data(:))
                        scratch_d3(i_reg,i_mo,u_cat) = scratch_d3(i_reg,i_mo,u_cat) + inreg(i_hor) * &
                            sum(in_period(itr)%cat(u_cat)%frac(i_mo,:) * fld_in(i_hor)%tracer(itr)%cat_data(i_cat)%emis_data(:))
                    end do ! i_mo
                    nullify(inreg)
                end do ! i_reg
            end do ! i_cat
        end do ! i_hor
        !$omp end do
        !$omp critical
        fld_out(itr)%d3(:,:,:) = fld_out(itr)%d3(:,:,:) + scratch_d3
        !$omp end critical
        deallocate(scratch_d3)
        !$omp end parallel
    end do ! itr
    t1 = SystemDate()
    dt = t1 - t0
    write(print_string, '(a," :: wall time needed for aggregating emissions = ", a)') rname, trim(Pretty_print(dt))
    call print_mpi(print_string)

    ! Now sum over all categories
    do i_reg = 1, n_reg
        do itr = 1, ntrace
            do i_mo = 1, n_agg_time(itr)
                fld_out(itr)%d3(i_reg, i_mo, n_unique_cats(itr)+1) = sum(fld_out(itr)%d3(i_reg, i_mo, 1:n_unique_cats(itr)))
            end do ! i_mo
        end do ! itr
    end do ! i_reg

    call print_mpi(rname//": done")

    status = 0

end subroutine aggregate_field

subroutine aggregate_grid(emis_type, fld_in, status)

    ! Aggregate emissions (prior and posterior) to rectangular grids
    ! emis_type can be 'apri' or 'apos'

    ! --- modules ---------------------------------------------
    use pp_data,        only : var4d_info, x_apri, x_apos, em_cat_info
    use pp_data,        only : in_period_grid, num_grids, grid_emis, n_unique_cats

    implicit none

    ! --- in/out ----------------------------------------------
    character(len=4), intent(in)    :: emis_type
    type(Temis_data), intent(in)    :: fld_in(:) ! either x_apri or x_apos
    integer, intent(out)            :: status

    ! --- const -----------------------------------------------
    character(len=*), parameter     :: rname = mname//'/aggregate_grid'

    ! --- local -----------------------------------------------
    integer                         :: i_grid, itr, i_hor, nlat, nlon, i, j, region, i_cat, u_cat, idx
    real, pointer                   :: emis(:,:,:)
    real                            :: space_frac

    call print_mpi(rname//": starting")

    status = 0

    do i_grid = 1, num_grids
        nlat = grid_emis(i_grid)%num_lat
        nlon = grid_emis(i_grid)%num_lon

        do itr = 1, var4d_info%ntracers
            select case (emis_type)
                case ('apri')
                    emis => grid_emis(i_grid)%flux(itr)%prior_emis
                case ('apos')
                    emis => grid_emis(i_grid)%flux(itr)%poste_emis
            end select

            emis = 0.0

            do i = 1, nlon
                do j = 1, nlat
                    do idx = 1, grid_emis(i_grid)%inpixel(i,j)%num_indices
                        i_hor = grid_emis(i_grid)%inpixel(i,j)%indices(idx)
                        space_frac = grid_emis(i_grid)%inpixel(i,j)%ovlap(idx)
                        region = fld_in(i_hor)%region

                        do i_cat = 1, fld_in(i_hor)%tracer(itr)%n_cat
                            u_cat = em_cat_info(region)%tracer(itr)%cat(i_cat)%cat_num
                            emis(i,j,u_cat) = emis(i,j,u_cat) + space_frac * &
                                sum(in_period_grid(itr)%cat(u_cat)%frac(i_grid,:) * fld_in(i_hor)%tracer(itr)%cat_data(i_cat)%emis_data(:))
                        end do ! i_cat

                    end do ! idx

                    ! Now sum over all categories
                    emis(i,j,n_unique_cats(itr)+1) = sum(emis(i,j,1:n_unique_cats(itr)))

                end do ! j
            end do ! i
        end do ! itr
    end do ! i_grid

    status = 0

    call print_mpi(rname//": done")

end subroutine aggregate_grid

subroutine aggregate_apri_grid_error(dx_apri, status)

    ! --- modules ---------------------------------------------
    use pp_data,        only : grid_emis, num_grids, in_period_grid
    use pp_data,        only : em_cat_info, var4d_info, n_unique_cats
    use go_date,        only : TDate, TIncrDate, SystemDate, operator(-), Pretty_print
    use omp_lib
    use mpi
    use pp_mpi,         only : numcpu, myname
    use pp_types,       only : Titer_map

    implicit none

    ! --- in/out ----------------------------------------------
    type(Temis_data), intent(in)        :: dx_apri(:)
    integer, intent(out)                :: status

    ! --- const -----------------------------------------------
    character(len=*), parameter     :: rname = mname//'/aggregate_apri_grid_error'

    ! --- local -----------------------------------------------
    integer                         :: num_tracers, itr, i_grid, i, j, k, nlat, nlon
    integer                         :: num_trgrid, i_trgrid, num_ll, i_ll
    integer, allocatable            :: trgrid_idx(:,:), ll_idx(:,:)
    type(Titer_map), allocatable    :: myiter(:)
    real, allocatable               :: thread_sum(:,:,:)
    ! A whole bunch of dummy variables
    integer                         :: i1, i2, icpu, ierr, i_hor1, i_hor2, region1, region2, i_cat1, i_cat2
    integer                         :: u_cat1, u_cat2, i_hor_cat1, i_hor_cat2, j1, j2, np_thiscat, ip1, ip2
    real                            :: space_frac, time_frac, corr, sig_prod, spat_corr
    type(TDate)                     :: t0, t1
    type(TIncrDate)                 :: dt
    character(len=512)              :: print_string

    ! --- begin -----------------------------------------------

    call print_mpi(rname//": starting")

    status = 0

    num_tracers = var4d_info%ntracers

    ! Divide the grid definitions and tracers across nodes
    num_trgrid = num_tracers * num_grids
    allocate(trgrid_idx(num_trgrid, 2))
    i_trgrid = 1
    do itr = 1, num_tracers
        do i_grid = 1, num_grids
            trgrid_idx(i_trgrid,:) = (/itr, i_grid/)
            i_trgrid = i_trgrid + 1
            grid_emis(i_grid)%flux(itr)%prior_err = 0.0 ! incidental, do it here
        end do
    end do

    allocate(myiter(0:numcpu-1))
    do i = 0, numcpu-1
        allocate(myiter(i)%idx(num_trgrid))
        myiter(i)%idx = 0
        myiter(i)%num = 0
    end do

    ! Now go through 1 ... num_trgrid and put the indices into myiter.
    do i = 1, num_trgrid
        icpu = mod(i-1, numcpu)
        myiter(icpu)%num = myiter(icpu)%num + 1
        myiter(icpu)%idx(myiter(icpu)%num) = i
    end do

    ! wait for all MPI processes to reach this point
    call MPI_BARRIER(MPI_COMM_WORLD, ierr)
    if (ierr /= MPI_SUCCESS) then
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    t0 = SystemDate()

    do k = 1, myiter(myid)%num
        i_trgrid = myiter(myid)%idx(k)
        itr = trgrid_idx(i_trgrid, 1)
        i_grid = trgrid_idx(i_trgrid, 2)

        nlat = grid_emis(i_grid)%num_lat
        nlon = grid_emis(i_grid)%num_lon

        ! Define a linear iterable for better parallelization
        num_ll = nlat * nlon
        allocate(ll_idx(num_ll,2))
        i_ll = 1
        do i = 1, nlon
            do j = 1, nlat
                ll_idx(i_ll,:) = (/i, j/)
                i_ll = i_ll + 1
            end do
        end do

        allocate(thread_sum(nlon,nlat,n_unique_cats(itr)))
        thread_sum = 0.0

        !$omp parallel do private(i_ll, i, j, i1, i_hor1, region1, i2, i_hor2, region2, space_frac, i_cat1, u_cat1, i_hor_cat1) &
        !$omp private(i_cat2, u_cat2, i_hor_cat2, spat_corr, np_thiscat, j1, ip1, j2, ip2, sig_prod, corr, time_frac) &
        !$omp reduction(+:thread_sum) schedule(dynamic, 10)
        do i_ll = 1, num_ll
            i = ll_idx(i_ll, 1)
            j = ll_idx(i_ll, 2)

            do i1 = 1, grid_emis(i_grid)%inpixel(i,j)%num_indices
                i_hor1 = grid_emis(i_grid)%inpixel(i,j)%indices(i1)
                region1 = dx_apri(i_hor1)%region

                do i2 = 1, grid_emis(i_grid)%inpixel(i,j)%num_indices
                    i_hor2 = grid_emis(i_grid)%inpixel(i,j)%indices(i2)
                    region2 = dx_apri(i_hor2)%region

                    space_frac = grid_emis(i_grid)%inpixel(i,j)%ovlap(i1) * grid_emis(i_grid)%inpixel(i,j)%ovlap(i2)

                    do i_cat1 = 1, dx_apri(i_hor1)%tracer(itr)%n_cat
                        if (.not. em_cat_info(region1)%tracer(itr)%cat(i_cat1)%optimize) cycle ! if a category is not optimized, keep error at zero
                        u_cat1 = em_cat_info(region1)%tracer(itr)%cat(i_cat1)%cat_num
                        i_hor_cat1 = em_cat_info(region1)%tracer(itr)%cat(i_cat1)%ihor_cat(i_hor1)

                        do i_cat2 = 1, dx_apri(i_hor2)%tracer(itr)%n_cat
                            u_cat2 = em_cat_info(region2)%tracer(itr)%cat(i_cat2)%cat_num
                            if (u_cat1 /= u_cat2) cycle ! no cross-category correlation in the prior
                            i_hor_cat2 = em_cat_info(region2)%tracer(itr)%cat(i_cat2)%ihor_cat(i_hor2)
                            spat_corr = em_cat_info(region1)%tracer(itr)%cat(i_cat1)%bh_data(i_hor_cat1,i_hor_cat2) ! spatial correlation

                            np_thiscat = in_period_grid(itr)%cat(u_cat1)%agg_time(i_grid)%num
                            do j1 = 1, np_thiscat
                                ip1 = in_period_grid(itr)%cat(u_cat1)%agg_time(i_grid)%idx(j1)
                                do j2 = 1, np_thiscat
                                    ip2 = in_period_grid(itr)%cat(u_cat1)%agg_time(i_grid)%idx(j2)

                                    sig_prod = dx_apri(i_hor1)%tracer(itr)%cat_data(i_cat1)%emis_data(ip1) * &
                                        dx_apri(i_hor2)%tracer(itr)%cat_data(i_cat2)%emis_data(ip2)
                                    corr = spat_corr * em_cat_info(region1)%tracer(itr)%cat(i_cat1)%bt_data(ip1,ip2)
                                    time_frac = in_period_grid(itr)%cat(u_cat1)%frac(i_grid,ip1) * &
                                        in_period_grid(itr)%cat(u_cat1)%frac(i_grid,ip2)
                                    thread_sum(i,j,u_cat1) = thread_sum(i,j,u_cat1) + space_frac * time_frac * corr * sig_prod
                                end do ! j2
                            end do ! j1
                        end do ! i_cat2
                    end do ! i_cat1
                end do ! i2
            end do ! i1
        end do ! i_ll
        !$omp end parallel do

        grid_emis(i_grid)%flux(itr)%prior_err(:,:,1:n_unique_cats(itr)) = &
            grid_emis(i_grid)%flux(itr)%prior_err(:,:,1:n_unique_cats(itr)) + thread_sum(:,:,:)

        deallocate(ll_idx, thread_sum)

        ! the last category, which is the sum
        grid_emis(i_grid)%flux(itr)%prior_err(:,:,n_unique_cats(itr)+1) = &
            sum(grid_emis(i_grid)%flux(itr)%prior_err(:,:,1:n_unique_cats(itr)), dim=3)
    end do ! k

    ! wait for all MPI processes to reach this point
    call MPI_BARRIER(MPI_COMM_WORLD, ierr)
    if (ierr /= MPI_SUCCESS) then
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    ! Say there are five tracers, two grid aggregation times, and 30 MPI processes. In the first process,
    ! grid_emis(1)%flux(1)%prior_err is non-zero, all other 'prior_err' arrays are zero. In the second process,
    ! grid_emis(2)%flux(1)%prior_err is non-zero, all other 'prior_err' arrays are zero. And so on. Basically,
    ! the prior error for each combination of grid number and tracer is non-zero on exactly one node. So if we
    ! do an MPI reduction for each grid number and tracer across all CPUs, then there will be no double counting
    ! and in the end all 'prior_err' arrays on all CPUs will be correct.
    do i_grid = 1, num_grids
        do itr = 1, num_tracers
            call MPI_ALLREDUCE(MPI_IN_PLACE, grid_emis(i_grid)%flux(itr)%prior_err, size(grid_emis(i_grid)%flux(itr)%prior_err), &
                MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
            if (ierr /= MPI_SUCCESS) then
                status = 1
                IF_NOTOK_RETURN(status=1)
            end if
        end do
    end do

    t1 = SystemDate()
    dt = t1 - t0
    write(print_string, '(a," :: wall time needed for aggregating apri error on grid = ", a)') rname, trim(Pretty_print(dt))
    call print_mpi(print_string)

    deallocate(trgrid_idx, myiter)

    status = 0

    call print_mpi(rname//": done")

end subroutine aggregate_apri_grid_error

subroutine aggregate_apos_grid_error(status)

    ! --- modules ---------------------------------------------
    use pp_data,        only : grid_emis, num_grids, in_period_grid, eig_sys
    use pp_data,        only : em_cat_info, var4d_info, n_unique_cats
    use go_date,        only : TDate, TIncrDate, SystemDate, operator(-), Pretty_print
    use omp_lib
    use mpi
    use pp_mpi,         only : numcpu, myname
    use pp_types,       only : Titer_map

    implicit none

    ! --- in/out ----------------------------------------------
    integer, intent(out)                :: status

    ! --- const -----------------------------------------------
    character(len=*), parameter     :: rname = mname//'/aggregate_apos_grid_error'

    ! --- local -----------------------------------------------
    integer, allocatable            :: outer_loop_idx(:,:), ll_idx(:,:)
    integer                         :: i_outer_loop, n_outer_loop, i_eigen, itr, i_grid, icpu, ierr, i, j, k, nlat, nlon
    integer                         :: num_ll, i_ll, num_tracers
    type(Titer_map), allocatable    :: myiter(:)
    real, allocatable               :: thread_sum(:,:,:)
    ! A bunch of dummy variables
    integer                         :: i1, i_hor1, region1, i2, i_hor2, region2, i_cat1, u_cat1, np_cat1
    integer                         :: j1, ip1, j2, ip2, i_cat2, u_cat2, np_cat2
    real                            :: fac, space_frac, sig_prod, time_frac, add_data
    type(TDate)                     :: t0, t1
    type(TIncrDate)                 :: dt
    character(len=512)              :: print_string

    ! --- begin -----------------------------------------------

    call print_mpi(rname//": starting")

    status = 0

    num_tracers = var4d_info%ntracers

    ! Divide the grid definitions, eigenvalues and tracers across nodes
    n_outer_loop = num_grids * num_tracers * eig_sys%n_eigen
    allocate(outer_loop_idx(n_outer_loop, 3))
    i_outer_loop = 1
    do i_eigen = 1, eig_sys%n_eigen
        do itr = 1, num_tracers
            do i_grid = 1, num_grids
                outer_loop_idx(i_outer_loop,:) = (/i_eigen, itr, i_grid/)
                i_outer_loop = i_outer_loop + 1
            end do
        end do
    end do

    allocate(myiter(0:numcpu-1))
    do i = 0, numcpu-1
        allocate(myiter(i)%idx(n_outer_loop))
        myiter(i)%idx = 0
        myiter(i)%num = 0
    end do

    ! Now go through 1 ... n_outer_loop and put the indices into myiter.
    do i = 1, n_outer_loop
        icpu = mod(i-1, numcpu)
        myiter(icpu)%num = myiter(icpu)%num + 1
        myiter(icpu)%idx(myiter(icpu)%num) = i
    end do

    ! Initialize
    do i_grid = 1, num_grids
        do itr = 1, num_tracers
            grid_emis(i_grid)%flux(itr)%poste_err = 0.0 ! grid_emis(i_grid)%flux(itr)%prior_err to be added later
        end do
    end do

    ! wait for all MPI processes to reach this point
    call MPI_BARRIER(MPI_COMM_WORLD, ierr)
    if (ierr /= MPI_SUCCESS) then
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    t0 = SystemDate()

    do k = 1, myiter(myid)%num
        i_outer_loop = myiter(myid)%idx(k)
        i_eigen = outer_loop_idx(i_outer_loop, 1)
        itr     = outer_loop_idx(i_outer_loop, 2)
        i_grid  = outer_loop_idx(i_outer_loop, 3)

        nlat = grid_emis(i_grid)%num_lat
        nlon = grid_emis(i_grid)%num_lon

        ! Define a linear iterable for better parallelization
        num_ll = nlat * nlon
        allocate(ll_idx(num_ll,2))
        i_ll = 1
        do i = 1, nlon
            do j = 1, nlat
                ll_idx(i_ll,:) = (/i, j/)
                i_ll = i_ll + 1
            end do
        end do

        fac = 1./eig_sys%eigvals(i_eigen) - 1.
        allocate(thread_sum(nlon,nlat,n_unique_cats(itr)+1))
        thread_sum = 0.0

        !$omp parallel do private(i_ll, i, j, i1, i_hor1, region1, i2, i_hor2, region2, space_frac, i_cat1, u_cat1, np_cat1) &
        !$omp private(i_cat2, u_cat2, np_cat2, j1, ip1, j2, ip2, sig_prod, time_frac, add_data) &
        !$omp reduction(+:thread_sum) schedule(dynamic, 10)
        do i_ll = 1, num_ll
            i = ll_idx(i_ll, 1)
            j = ll_idx(i_ll, 2)

            do i1 = 1, grid_emis(i_grid)%inpixel(i,j)%num_indices
                i_hor1 = grid_emis(i_grid)%inpixel(i,j)%indices(i1)
                region1 = eig_sys%eigvecs(i_eigen,i_hor1)%region

                do i2 = 1, grid_emis(i_grid)%inpixel(i,j)%num_indices
                    i_hor2 = grid_emis(i_grid)%inpixel(i,j)%indices(i2)
                    region2 = eig_sys%eigvecs(i_eigen,i_hor2)%region

                    space_frac = grid_emis(i_grid)%inpixel(i,j)%ovlap(i1) * grid_emis(i_grid)%inpixel(i,j)%ovlap(i2)

                    do i_cat1 = 1, eig_sys%eigvecs(i_eigen,i_hor1)%tracer(itr)%n_cat
                        if (.not. em_cat_info(region1)%tracer(itr)%cat(i_cat1)%optimize) cycle
                        u_cat1 = em_cat_info(region1)%tracer(itr)%cat(i_cat1)%cat_num
                        np_cat1 = in_period_grid(itr)%cat(u_cat1)%agg_time(i_grid)%num

                        do i_cat2 = 1, eig_sys%eigvecs(i_eigen,i_hor2)%tracer(itr)%n_cat
                            u_cat2 = em_cat_info(region2)%tracer(itr)%cat(i_cat2)%cat_num
                            if (.not. em_cat_info(region2)%tracer(itr)%cat(i_cat2)%optimize) cycle
                            np_cat2 = in_period_grid(itr)%cat(u_cat2)%agg_time(i_grid)%num

                            do j1 = 1, np_cat1
                                ip1 = in_period_grid(itr)%cat(u_cat1)%agg_time(i_grid)%idx(j1)

                                do j2 = 1, np_cat2
                                    ip2 = in_period_grid(itr)%cat(u_cat2)%agg_time(i_grid)%idx(j2)
                                    sig_prod = eig_sys%eigvecs(i_eigen,i_hor1)%tracer(itr)%cat_data(i_cat1)%emis_data(ip1) * &
                                        eig_sys%eigvecs(i_eigen,i_hor2)%tracer(itr)%cat_data(i_cat2)%emis_data(ip2)
                                    time_frac = in_period_grid(itr)%cat(u_cat1)%frac(i_grid,ip1) * &
                                        in_period_grid(itr)%cat(u_cat2)%frac(i_grid,ip2)
                                    add_data = space_frac * time_frac * sig_prod

                                    if (u_cat1 == u_cat2) thread_sum(i,j,u_cat1) = thread_sum(i,j,u_cat1) + add_data
                                    thread_sum(i,j,n_unique_cats(itr)+1) = thread_sum(i,j,n_unique_cats(itr)+1) + add_data
                                end do ! j2
                            end do ! j1
                        end do ! i_cat2
                    end do ! i_cat1
                end do ! i2
            end do ! i1
        end do ! i_ll
        !$omp end parallel do

        grid_emis(i_grid)%flux(itr)%poste_err = grid_emis(i_grid)%flux(itr)%poste_err + fac * thread_sum

        deallocate(ll_idx, thread_sum)

    end do ! k

    ! wait for all MPI processes to reach this point
    call MPI_BARRIER(MPI_COMM_WORLD, ierr)
    if (ierr /= MPI_SUCCESS) then
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    ! At this point, the poste_err for a given grid spec and tracer is non-zero on multiple nodes, because of the multiple
    ! eigenvalues. However, the contributions from the different eigenvalues need to be summed up, so it's still OK to do
    ! an MPI_ALLREDUCE per grid and tracer.
    do i_grid = 1, num_grids
        do itr = 1, num_tracers
            call MPI_ALLREDUCE(MPI_IN_PLACE, grid_emis(i_grid)%flux(itr)%poste_err, size(grid_emis(i_grid)%flux(itr)%poste_err), &
                MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
            if (ierr /= MPI_SUCCESS) then
                status = 1
                IF_NOTOK_RETURN(status=1)
            end if
            ! Now add the apri error
            grid_emis(i_grid)%flux(itr)%poste_err = grid_emis(i_grid)%flux(itr)%poste_err + grid_emis(i_grid)%flux(itr)%prior_err
        end do
    end do

    t1 = SystemDate()
    dt = t1 - t0
    write(print_string, '(a," :: wall time needed for aggregating apos error on grid = ", a)') rname, trim(Pretty_print(dt))
    call print_mpi(print_string)

    deallocate(outer_loop_idx)

    status = 0

    call print_mpi(rname//": done")

end subroutine aggregate_apos_grid_error

subroutine aggregate_apri_error( dx_apri, var_apri, status )

    !-----------------------------------------------------------------------
    ! Calculate aggregated a priori errors including correlations
    !-----------------------------------------------------------------------

    !-----------------------------------------------
    ! Version 4.0, Sourish Basu, March 2014
    !-----------------------------------------------

    ! --- modules ---------------------------------------------
    use pp_data,                   only : n_reg, n_agg_time, n_unique_cats, reg_areas, in_period_corr, in_period
    use pp_data,                   only : em_cat_info, var4d_info, agg_time_info, cat_optimize, tracer_names
    use pp_data,                   only : corr_apri, cov_apri, vpp_tasks, n_agg_time_corr, corr_agg_times
    use pp_data,                   only : indices_per_region, n_corr_reg, corr_reg_indices
    use pp_types,                  only : Tcov_output
    use go_date,                   only : TDate, TIncrDate, SystemDate, operator(-), Pretty_print
    use omp_lib
    use mpi
    use pp_mpi,                    only : numcpu, myname, print_mpi
    use sorting,                   only : argsort
    use pp_types,                  only : Titer_map
    use pp_inout,                  only : save_step, read_step !, step_file_exists
    use go_date,                   only : timestamp_print
    use pp_data,                   only : partition_iters
    !use pp_data,                   only : inreg
    use pp_data,                   only : reg_t3_info

    implicit none

    ! --- in/out ----------------------------------------------
    type(Temis_data), intent(in)        :: dx_apri(:)
    type(Tcov_output), intent(inout)    :: var_apri(:)
    integer, intent(out)                :: status

    ! --- const -----------------------------------------------
    character(len=*), parameter        :: rname = mname//'/aggregate_apri_error'

    ! --- local -----------------------------------------------
    integer                 :: i_cat1, i_cat2, i_hor1, i_hor2, region1, region2, u_cat1, u_cat2, num_threads, i_hor_cat1, i_hor_cat2
    integer                 :: np_thiscat, ip, ip1, ip2, i_reg, i_mo, i_hor, region, i_cat, u_cat, i_hor_cat, i1, i2, j1, j2
    integer                 :: i_reg1, i_reg2, i_mo1, i_mo2, np1, np2, i_rt, n_rt, i_rt1, i_rt2, n_steps, i_step, k1, k2
    real                    :: sig_prod, corr, space_frac, time_frac, spat_corr, thread_scalar
    real, allocatable       :: thread_sum(:)
    integer, allocatable    :: rt_idx(:,:), rt_idx_pair(:,:)
    type(TDate)             :: t0, t1
    type(TIncrDate)         :: dt
!    type(T_progressbar)    :: pbar
    integer                 :: ierr, i, icpu
    integer, allocatable    :: reg_time_sort(:)
    real, allocatable       :: reg_time_areas(:) ! should be n_reg * n_agg_time, containing the spatiotemporal area of each aggregation region
    type(Titer_map), allocatable    :: myiter(:)
    integer                 :: itr, ntrace, n_rt_pair, i_rt_pair
    character(len=512)      :: print_string
    logical                 :: read_in

    ! --- begin -----------------------------------------------

    call print_mpi(rname//": starting")

    ntrace = var4d_info%ntracers

    ! Initialize
    do itr = 1, ntrace
        var_apri(itr)%d3 = 0.0
        cov_apri(itr)%d4 = 0.0
    end do

    do itr = 1, ntrace

        t0 = SystemDate()

        allocate(thread_sum(n_unique_cats(itr)))

        ! create a list of spacetime indices for convenience of looping over
        n_rt = n_reg * n_agg_time(itr)
        allocate(rt_idx(n_rt,2))
        i_rt = 1
        do i_reg = 1, n_reg
            do i_mo = 1, n_agg_time(itr)
                rt_idx(i_rt,:) = (/i_reg,i_mo/)
                i_rt = i_rt + 1
            end do
        end do

        ! What is the spatiotemporal area (m^2 * sec) of each aggregation region?
        allocate(reg_time_areas(n_rt))
        do i_rt = 1, n_rt
            i_reg = rt_idx(i_rt,1)
            i_mo  = rt_idx(i_rt,2)
            ! The spatiotemporal area of this combination of i_reg and i_mo is the square of (# of spatial indices in i_reg *
            ! # of steps in i_mo). The number of lateral pixels in i_reg is indices_per_region(i_reg)%num.
            reg_time_areas(i_rt) = (indices_per_region(i_reg)%num * agg_time_info(itr)%agg_times(i_mo)%dt_day)**2
            ! If this i_reg and i_mo has a saved step file, set this area to zero since it will require no time
            !if (step_file_exists('apri', itr, i_reg, i_mo, 0)) reg_time_areas(i_rt) = 0.0
        end do

        ! We need to divide the regions 1 to n_reg into numcpu chunks such that all the chunks process roughly
        ! the same spatiotemporal area. Otherwise some chunks (i.e., MPI ranks) finish early because their areas
        ! are small, while other keep working. This is an NP-hard partitioning problem, which is hard to solve exactly.
        ! However, there is a simple solution for the approximate answer. Since this is something we need to do
        ! repeatedly, the algorithm is implemented in pp_data/partition_iters.
        allocate(myiter(0:numcpu-1))
        call partition_iters(reg_time_areas, myiter)
        deallocate(reg_time_areas)

        ! print the burdens for debugging
        do i = 0, numcpu-1
            write(print_string, '("CPU ", i2, " has a total burden of ", es20.12)') i, myiter(i)%burden
            call print_mpi(print_string)
        end do

        !allocate(reg_time_sort(n_rt))
        !reg_time_sort = argsort(reg_time_areas, reverse=.true.) ! sort from highest area to lowest area

        !do i = 0, numcpu-1
            !allocate(myiter(i)%idx(n_rt))
            !myiter(i)%idx = 0
            !myiter(i)%num = 0
        !end do
        !! Now go through 1 ... n_rt in ascending order of areas, and put the indices into myiter. So, e.g.,
        !! the largest spatiotemporal area goes to CPU 0, the next smallest goes to CPU 1, etc.
        !do i = 1, n_rt
            !icpu = mod(i-1, numcpu)
            !myiter(icpu)%num = myiter(icpu)%num + 1
            !myiter(icpu)%idx(myiter(icpu)%num) = reg_time_sort(i)
            !write(print_string, '("CPU ", i2, " got i_reg = ", i3, ", i_mo = ", i3, " with area ", es12.5)') &
                !icpu, rt_idx(i, 1), rt_idx(i, 2), reg_time_areas(reg_time_sort(i))
            !call print_mpi(print_string)
        !end do

        !deallocate(reg_time_sort, reg_time_areas)

        ! wait for all MPI processes to reach this point
        call MPI_BARRIER(MPI_COMM_WORLD, ierr)
        if (ierr /= MPI_SUCCESS) then
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if

        do i = 1, myiter(myid)%num
            i_rt = myiter(myid)%idx(i)
            i_reg = rt_idx(i_rt, 1)
            i_mo = rt_idx(i_rt, 2)
            !write(print_string, '("CPU ", i2, " evaluating i_reg = ", i3, ", i_mo = ", i3)') myid, i_reg, i_mo
            !call timestamp_print(print_string)

            ! This unit calculates var_apri(itr)%d3(i_reg,i_mo,1:n_unique_cats(itr)). On theia, I am resigned to not being able to
            ! calculate var_apri and var_apos for several regions in a long-term inversion using a single job. Therefore, I will
            ! save that array to a netcdf file. At the beginning of this unit, once we know i_reg and i_mo, we will try to read that
            ! netcdf file. If the read fails, we will calculate.
            !read_in = read_step('apri', itr, myid, i, thread_sum)
            read_in = .false.
            if (.not. read_in) then
                thread_sum = 0.0
                !$omp parallel do private(i_hor, region, space_frac, i_cat, u_cat, np_thiscat, i_hor_cat, i_cat1, i_cat2, i_hor2) &
                !$omp private (region2, ip1, ip2, i_hor_cat1, i_hor_cat2, sig_prod, corr, time_frac, u_cat1, u_cat2, spat_corr) &
                !$omp private (i1, i2, j1, j2) reduction(+:thread_sum) schedule(dynamic, 10)
                do i1 = 1, indices_per_region(i_reg)%num
                    ! First the i_hor1 = i_hor2 ( = i_hor) part
                    i_hor = indices_per_region(i_reg)%idx(i1)
                    region = dx_apri(i_hor)%region
                    !space_frac = inreg(i_reg, i_hor)**2
                    do i_cat = 1, dx_apri(i_hor)%tracer(itr)%n_cat
                        if (.not. em_cat_info(region)%tracer(itr)%cat(i_cat)%optimize) cycle ! if a category is not optimized, keep var_apri at zero
                        space_frac = reg_t3_info(i_reg)%inreg(i_hor, em_cat_info(region)%tracer(itr)%cat(i_cat)%land_oce)**2
                        u_cat = em_cat_info(region)%tracer(itr)%cat(i_cat)%cat_num
                        i_hor_cat = em_cat_info(region)%tracer(itr)%cat(i_cat)%ihor_cat(i_hor)
                        spat_corr = em_cat_info(region)%tracer(itr)%cat(i_cat)%bh_data(i_hor_cat,i_hor_cat) ! spatial correlation
                        ! Instead of ip1 and ip2 going over 1 to np_thiscat, would be quicker only to go over the time
                        ! steps with non-zero overlap with aggregation time i_mo
                        np_thiscat = in_period(itr)%cat(u_cat)%agg_time(i_mo)%num
                        do j1 = 1, np_thiscat
                            ip1 = in_period(itr)%cat(u_cat)%agg_time(i_mo)%idx(j1)
                            do j2 = 1, np_thiscat
                                ip2 = in_period(itr)%cat(u_cat)%agg_time(i_mo)%idx(j2)
                                sig_prod = dx_apri(i_hor)%tracer(itr)%cat_data(i_cat)%emis_data(ip1) * dx_apri(i_hor)%tracer(itr)%cat_data(i_cat)%emis_data(ip2)
                                corr = spat_corr * em_cat_info(region)%tracer(itr)%cat(i_cat)%bt_data(ip1,ip2)
                                time_frac = in_period(itr)%cat(u_cat)%frac(i_mo,ip1) * in_period(itr)%cat(u_cat)%frac(i_mo,ip2)
                                !var_apri(i_reg,i_mo,u_cat) = var_apri(i_reg,i_mo,u_cat) + space_frac * time_frac * corr * sig_prod
                                thread_sum(u_cat) = thread_sum(u_cat) + space_frac * time_frac * corr * sig_prod
                            end do ! ip2
                        end do ! ip1
                    end do ! i_cat
                    ! Now the i_hor1 /= i_hor2 part
                    do i2 = i1+1, indices_per_region(i_reg)%num
                        i_hor2 = indices_per_region(i_reg)%idx(i2)
                        region2 = dx_apri(i_hor2)%region
                        !space_frac = inreg(i_reg, i_hor) * inreg(i_reg, i_hor2)
                        do i_cat1 = 1, dx_apri(i_hor)%tracer(itr)%n_cat
                            if (.not. em_cat_info(region)%tracer(itr)%cat(i_cat1)%optimize) cycle ! if a category is not optimized, keep var_apri at zero
                            u_cat1 = em_cat_info(region)%tracer(itr)%cat(i_cat1)%cat_num
                            i_hor_cat1 = em_cat_info(region)%tracer(itr)%cat(i_cat1)%ihor_cat(i_hor)
                            do i_cat2 = 1, dx_apri(i_hor2)%tracer(itr)%n_cat
                                u_cat2 = em_cat_info(region2)%tracer(itr)%cat(i_cat2)%cat_num
                                if (u_cat1 /= u_cat2) cycle ! no cross-category correlation in the prior
                                space_frac = reg_t3_info(i_reg)%inreg(i_hor, em_cat_info(region)%tracer(itr)%cat(i_cat1)%land_oce) * &
                                    reg_t3_info(i_reg)%inreg(i_hor2, em_cat_info(region2)%tracer(itr)%cat(i_cat2)%land_oce)

                                i_hor_cat2 = em_cat_info(region2)%tracer(itr)%cat(i_cat2)%ihor_cat(i_hor2)
                                spat_corr = em_cat_info(region)%tracer(itr)%cat(i_cat1)%bh_data(i_hor_cat1,i_hor_cat2) ! spatial correlation
                                np_thiscat = in_period(itr)%cat(u_cat1)%agg_time(i_mo)%num
                                do j1 = 1, np_thiscat
                                    ip1 = in_period(itr)%cat(u_cat1)%agg_time(i_mo)%idx(j1)
                                    do j2 = 1, np_thiscat
                                        ip2 = in_period(itr)%cat(u_cat1)%agg_time(i_mo)%idx(j2)
                                        sig_prod = dx_apri(i_hor)%tracer(itr)%cat_data(i_cat1)%emis_data(ip1) * dx_apri(i_hor2)%tracer(itr)%cat_data(i_cat2)%emis_data(ip2)
                                        corr = spat_corr * em_cat_info(region)%tracer(itr)%cat(i_cat1)%bt_data(ip1,ip2)
                                        time_frac = in_period(itr)%cat(u_cat1)%frac(i_mo,ip1) * in_period(itr)%cat(u_cat1)%frac(i_mo,ip2)
        !                                    var_apri(i_reg,i_mo,u_cat1) = var_apri(i_reg,i_mo,u_cat1) + 2.0 * space_frac * time_frac * corr * sig_prod
                                        thread_sum(u_cat1) = thread_sum(u_cat1) + 2.0 * space_frac * time_frac * corr * sig_prod ! will be added to var_apri(i_reg,i_mo,u_cat1)
                                    end do ! ip2
                                end do ! ip1
                            end do ! i_cat2
                        end do ! i_cat1
                    end do ! i_hor2
                end do ! i_hor
                !$omp end parallel do
                !call save_step('apri', itr, myid, i, myiter(myid)%num, thread_sum)
            end if ! read_in
            var_apri(itr)%d3(i_reg,i_mo,1:n_unique_cats(itr)) = var_apri(itr)%d3(i_reg,i_mo,1:n_unique_cats(itr)) + thread_sum(:)
        end do ! i

        call MPI_ALLREDUCE(MPI_IN_PLACE, var_apri(itr)%d3, size(var_apri(itr)%d3), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
        if (ierr /= MPI_SUCCESS) then
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if

        ! Now fill in the covariance for the last category, which is the total
        var_apri(itr)%d3(:,:,n_unique_cats(itr)+1) = sum(var_apri(itr)%d3(:,:,1:n_unique_cats(itr)), dim=3)
        ! Do not take the square root here, take it in pp_main.F90

        deallocate(thread_sum, rt_idx, myiter)

        t1 = SystemDate()
        dt = t1 - t0
        write(print_string, '(a," :: [", a, "] wall time needed for diagonals of covariance matrix = ", a)') &
            rname, trim(tracer_names(itr)), trim(Pretty_print(dt))
        call print_mpi(print_string)

        if (vpp_tasks%full_cov .and. var4d_info%optimize(itr)) then

            t0 = SystemDate()

            ! create a list of spacetime indices for convenience of looping over
            ! corr_reg_indices is an array of length n_corr_reg, which contains the indices for the spatial regions we
            ! should evaluate correlations over
            n_rt = n_corr_reg * n_agg_time_corr(itr)
            n_rt_pair = n_rt * (n_rt-1) / 2

            allocate(rt_idx(n_rt,2))
            i_rt = 1
            do i_reg = 1, n_corr_reg
                do i_mo = 1, n_agg_time_corr(itr)
                    rt_idx(i_rt,:) = (/i_reg,i_mo/)
                    i_rt = i_rt + 1
                end do
            end do

            ! now create a list of pairs of spacetime indices
            allocate(rt_idx_pair(n_rt_pair,2))
            i_rt_pair = 1
            do i_rt1 = 1, n_rt
                do i_rt2 = i_rt1+1, n_rt
                    rt_idx_pair(i_rt_pair,:) = (/i_rt1,i_rt2/)
                    i_rt_pair = i_rt_pair + 1
                end do
            end do

            ! what is the spatiotemporal area (m^4 * sec^2) of each pair of aggregation regions?
            allocate(reg_time_areas(n_rt_pair))
            do i_rt = 1, n_rt_pair
                i_rt1 = rt_idx_pair(i_rt, 1)
                i_rt2 = rt_idx_pair(i_rt, 2)
                i_reg1 = rt_idx(i_rt1,1)
                i_reg2 = rt_idx(i_rt2,1)
                i_mo1  = rt_idx(i_rt1,2)
                i_mo2  = rt_idx(i_rt2,2)
                reg_time_areas(i_rt) = reg_areas(corr_reg_indices(i_reg1)) * reg_areas(corr_reg_indices(i_reg2)) * &
                    corr_agg_times(itr)%agg_times(i_mo1)%dt_sec * corr_agg_times(itr)%agg_times(i_mo2)%dt_sec
            end do

            ! We need to divide the pairs of spatiotemporal regions 1 to n_rt_pair into numcpu chunks such that all the
            ! chunks process roughly the same spatiotemporal area. Otherwise some chunks (i.e., MPI ranks) finish early
            ! because their areas are small, while other keep working.
            allocate(reg_time_sort(n_rt_pair))
            reg_time_sort = argsort(reg_time_areas)
            allocate(myiter(0:numcpu-1))
            do i = 0, numcpu-1
                allocate(myiter(i)%idx(n_rt_pair))
                myiter(i)%idx = 0
                myiter(i)%num = 0
            end do
            ! Now go through 1 ... n_rt_pair in ascending order of areas, and put the indices into myiter. So, e.g.,
            ! the pair with the smallest spatiotemporal area goes to CPU 0, the next smallest goes to CPU 1, etc.
            do i = 1, n_rt_pair
                icpu = mod(i-1, numcpu)
                myiter(icpu)%num = myiter(icpu)%num + 1
                myiter(icpu)%idx(myiter(icpu)%num) = reg_time_sort(i)
            end do

            deallocate(reg_time_sort, reg_time_areas)

            ! wait for all MPI processes to reach this point
            call MPI_BARRIER(MPI_COMM_WORLD, ierr)
            if (ierr /= MPI_SUCCESS) then
                status = 1
                IF_NOTOK_RETURN(status=1)
            end if

            do i = 1, myiter(myid)%num
                i_rt_pair = myiter(myid)%idx(i)
                i_rt1 = rt_idx_pair(i_rt_pair, 1)
                i_rt2 = rt_idx_pair(i_rt_pair, 2)

                k1 = rt_idx(i_rt1, 1)
                i_reg1 = corr_reg_indices(k1)
                k2 = rt_idx(i_rt2, 1)
                i_reg2 = corr_reg_indices(k2)

                i_mo1  = rt_idx(i_rt1, 2)
                i_mo2  = rt_idx(i_rt2, 2)

                ! We will spread out the calculation of the covariance between (i_reg1, i_mo1) and (i_reg2, i_mo2)
                ! over multiple threads
                thread_scalar = 0.0
                !$omp parallel do private(i_hor1,i_hor2,region1,region2,i_hor_cat1,i_hor_cat2) &
                !$omp private(i_cat1,i_cat2,u_cat1,u_cat2,np1,np2,ip1,ip2,sig_prod,corr,space_frac,time_frac) &
                !$omp private(i1,i2,j1,j2) reduction(+:thread_scalar) schedule(dynamic,10)
                do i1 = 1, indices_per_region(i_reg1)%num
                    i_hor1 = indices_per_region(i_reg1)%idx(i1)
                    region1 = dx_apri(i_hor1)%region

                    do i2 = 1, indices_per_region(i_reg2)%num
                        i_hor2 = indices_per_region(i_reg2)%idx(i2)
                        region2 = dx_apri(i_hor2)%region
                        !space_frac = inreg(i_reg1, i_hor1) * inreg(i_reg2, i_hor2)

                        do i_cat1 = 1, dx_apri(i_hor1)%tracer(itr)%n_cat
                            if (.not. em_cat_info(region1)%tracer(itr)%cat(i_cat1)%optimize) cycle ! if a category is not optimized, keep cov_apri at zero
                            u_cat1 = em_cat_info(region1)%tracer(itr)%cat(i_cat1)%cat_num
                            i_hor_cat1 = em_cat_info(region1)%tracer(itr)%cat(i_cat1)%ihor_cat(i_hor1)

                            do i_cat2 = 1, dx_apri(i_hor2)%tracer(itr)%n_cat
                                u_cat2 = em_cat_info(region2)%tracer(itr)%cat(i_cat2)%cat_num
                                if (u_cat1 /= u_cat2) cycle ! no cross-category correlation in the prior

                                space_frac = reg_t3_info(i_reg1)%inreg(i_hor1, em_cat_info(region1)%tracer(itr)%cat(i_cat1)%land_oce) * &
                                    reg_t3_info(i_reg2)%inreg(i_hor2, em_cat_info(region2)%tracer(itr)%cat(i_cat2)%land_oce)

                                i_hor_cat2 = em_cat_info(region2)%tracer(itr)%cat(i_cat2)%ihor_cat(i_hor2)
                                np1 = in_period_corr(itr)%cat(u_cat1)%agg_time(i_mo1)%num
                                np2 = in_period_corr(itr)%cat(u_cat2)%agg_time(i_mo2)%num

                                do j1 = 1, np1
                                    ip1 = in_period_corr(itr)%cat(u_cat1)%agg_time(i_mo1)%idx(j1)

                                    do j2 = 1, np2
                                        ip2 = in_period_corr(itr)%cat(u_cat2)%agg_time(i_mo2)%idx(j2)
                                        sig_prod = dx_apri(i_hor1)%tracer(itr)%cat_data(i_cat1)%emis_data(ip1) * dx_apri(i_hor2)%tracer(itr)%cat_data(i_cat2)%emis_data(ip2)
                                        corr = em_cat_info(region1)%tracer(itr)%cat(i_cat1)%bh_data(i_hor_cat1,i_hor_cat2) * em_cat_info(region1)%tracer(itr)%cat(i_cat1)%bt_data(ip1,ip2)
                                        time_frac = in_period_corr(itr)%cat(u_cat1)%frac(i_mo1,ip1) * in_period_corr(itr)%cat(u_cat2)%frac(i_mo2,ip2)
                                        thread_scalar = thread_scalar + space_frac * time_frac * corr * sig_prod
!                                        cov_apri(i_reg1,i_mo1,i_reg2,i_mo2) = cov_apri(i_reg1,i_mo1,i_reg2,i_mo2) + space_frac * time_frac * corr * sig_prod
                                    end do ! ip2
                                end do ! ip1
                            end do ! i_cat2
                        end do ! i_cat1
                    end do ! i_hor2
                end do ! i_hor1
                !$omp end parallel do
                cov_apri(itr)%d4(k1, i_mo1, k2, i_mo2) = cov_apri(itr)%d4(k1, i_mo1, k2, i_mo2) + thread_scalar ! k1, k2 go from 1 to n_corr_reg
            end do ! i

            call MPI_ALLREDUCE(MPI_IN_PLACE, cov_apri(itr)%d4, size(cov_apri(itr)%d4), &
                MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
            if (ierr /= MPI_SUCCESS) then
                status = 1
                IF_NOTOK_RETURN(status=1)
            end if

            ! Now fill in the other half
            do i_rt1 = 1, n_rt
                do i_rt2 = 1, i_rt1-1
                    i_reg1 = rt_idx(i_rt1,1)
                    i_reg2 = rt_idx(i_rt2,1)
                    i_mo1  = rt_idx(i_rt1,2)
                    i_mo2  = rt_idx(i_rt2,2)
                    cov_apri(itr)%d4(i_reg1,i_mo1,i_reg2,i_mo2) = cov_apri(itr)%d4(i_reg2,i_mo2,i_reg1,i_mo1)
                end do
            end do

            ! Now fill the diagonals
            do i_reg = 1, n_corr_reg
                do i_mo = 1, n_agg_time_corr(itr)
                    ip = corr_agg_times(itr)%agg_times(i_mo)%ip(1)
                    cov_apri(itr)%d4(i_reg,i_mo,i_reg,i_mo) = var_apri(itr)%d3(corr_reg_indices(i_reg), ip, n_unique_cats(itr)+1)
                end do
            end do

            ! Divide by the sigmas to get the correlations
            do k1 = 1, n_corr_reg
                i_reg1 = corr_reg_indices(k1)
                do k2 = 1, n_corr_reg
                    i_reg2 = corr_reg_indices(k2)
                    do i_mo1 = 1, n_agg_time_corr(itr)
                        ip1 = corr_agg_times(itr)%agg_times(i_mo1)%ip(1)
                        do i_mo2 = 1, n_agg_time_corr(itr)
                            ip2 = corr_agg_times(itr)%agg_times(i_mo2)%ip(1)
                            sig_prod = sqrt(var_apri(itr)%d3(i_reg1,ip1,n_unique_cats(itr)+1) * var_apri(itr)%d3(i_reg2,ip2,n_unique_cats(itr)+1))
                            corr_apri(itr)%d4(k1,i_mo1,k2,i_mo2) = cov_apri(itr)%d4(k1,i_mo1,k2,i_mo2)/sig_prod
                        end do
                    end do
                end do
            end do

            deallocate(rt_idx, myiter, rt_idx_pair)

            t1 = SystemDate()
            dt = t1 - t0
            write(print_string, '(a," :: [", a, "] wall time needed for off-diagonals of covariance matrix = ", a)') &
                rname, trim(tracer_names(itr)), trim(Pretty_print(dt))
            call print_mpi(print_string)

        end if ! vpp_tasks%full_cov

    end do ! itr

    status = 0
    call print_mpi(rname//": done")

  end subroutine aggregate_apri_error

  subroutine aggregate_apos_error(var_apos, var_apri, status)
    !-----------------------------------------------------------------------
    ! Calculate aggregated posterior error reduction
    ! by eigenmode (evec,eval) of Hessian matrix
    ! var_apos contains only diagonal terms, var_apos all contributions
    !
    ! According to Meirink et al, ACP 8, 6341 - 6353 (2008),
    ! var_apos = var_apri + \sum_1^N (1/eval_i -1 ) (Lv_i) (Lv_i)^T
    ! where Lv_i is the i-th eigenvector in model space. This routine
    ! only calculates the second part of the sum above.
    !-----------------------------------------------------------------------

    ! --- modules ---------------------------------------------

    use pp_data,                   only : n_unique_cats, n_reg, var4d_info, em_cat_info, reg_areas, corr_agg_times
    use pp_data,                   only : n_agg_time, agg_time_info, vpp_paths, xtrac_agg_times, n_agg_time_corr, tracer_names
    use pp_data,                   only : in_period, eig_sys, in_period_dual, n_agg_time_xtrac, in_period_corr
    use pp_data,                   only : corr_apos, vpp_tasks, cov_apri, cov_apos, cov_dual_apos, corr_dual_apos
    use pp_data,                   only : indices_per_region, n_corr_reg, corr_reg_indices
    use pp_types,                  only : Tcov_output, Titer_map
    use go_date,                   only : TDate, TIncrDate, SystemDate, operator(-), Pretty_print
    use omp_lib
    use pp_mpi,                    only : numcpu, myname, print_mpi
    use mpi
    use sorting,                   only : argsort
    use pp_inout,                  only : read_step, save_step !, step_file_exists
    use go_date,                   only : timestamp_print
    use pp_data,                   only : partition_iters
    !use pp_data,                   only : inreg
    use pp_data,                   only : reg_t3_info, vpp_save_steps

    implicit none

    ! --- in/out ----------------------------------------------
    type(Tcov_output), intent(inout)    :: var_apos(:)
    type(Tcov_output), intent(in)       :: var_apri(:)
    integer, intent(out)                :: status

    ! --- const -----------------------------------------------

    character(len=*), parameter        :: rname = mname//'/aggregate_apos_error'

    ! --- local -----------------------------------------------
    integer :: i_eigen, i_reg, i_mo, i_hor, region, ip, ip1, ip2, i_hor1, i_hor2, num_threads, itr
    integer :: region1, region2, i_cat1, i_cat2, u_cat1, u_cat2, np_cat1, np_cat2, i1, i2, j1, j2, k1, k2
    real :: fac, space_frac, sig_prod, time_frac, add_data, junk, sigma1, sigma2, thread_scalar
    real, allocatable :: partial_sum(:,:,:,:)
    real, allocatable :: thread_sum(:) ! Will be allocated inside each thread, of dimension(n_unique_cats+1), and will be added to partial_sum later. This will avoid locks on partial_sum
    real, allocatable :: shared_4d_sum(:,:,:,:,:)
    integer, allocatable :: rt_idx(:,:), rte_idx(:,:), rt_idx_pair(:,:)
    integer :: i_rt1, i_rt2, i_mo1, i_mo2, i_reg1, i_reg2, i_rt, n_rt, n_steps, i_step, n_rte, i_rte, n_rt_pair, i_rt_pair
    integer, allocatable :: thread_progress(:)
    type(TDate) :: t0, t1
    type(TIncrDate) :: dt
    character(len=512) :: debug_fname
    integer :: ierr, i, icpu, tr1, tr2, tr_comb, num_tr_comb
    integer, allocatable    :: reg_time_sort(:)
    real, allocatable       :: reg_time_areas(:) ! should be n_reg * n_agg_time, containing the spatiotemporal area of each aggregation region
    type(Titer_map), allocatable :: myiter(:)
    character(len=512)  :: print_string
    logical :: read_in

    ! --- begin -----------------------------------------------

    call print_mpi(rname//": starting")

    ! Initialize
    do itr = 1, var4d_info%ntracers
        var_apos(itr)%d3 = var_apri(itr)%d3
    end do

    do itr = 1, var4d_info%ntracers

        t0 = SystemDate()

        ! partial_sum(i) will contain (1/eval_i -1 ) (Lv_i) (Lv_i)^T
        allocate(partial_sum(eig_sys%n_eigen, n_reg, n_agg_time(itr), n_unique_cats(itr)+1))
        partial_sum = 0.0

        allocate(thread_sum(n_unique_cats(itr)+1))

        ! create a list of spacetime indices for convenience of looping over
        n_rt = n_reg * n_agg_time(itr)
        allocate(rt_idx(n_rt,2))
        i_rt = 1
        do i_reg = 1, n_reg
            do i_mo = 1, n_agg_time(itr)
                rt_idx(i_rt,:) = (/i_reg,i_mo/)
                i_rt = i_rt + 1
            end do
        end do

        ! Eigenvalues, regions and times will be looped over using a single iterable
        n_rte = eig_sys%n_eigen * n_rt
        allocate(rte_idx(n_rte, 3))
        rte_idx = 0
        i_rte = 1
        do i_eigen = 1, eig_sys%n_eigen
            do i_rt = 1, n_rt
                i_reg = rt_idx(i_rt,1)
                i_mo  = rt_idx(i_rt,2)
                rte_idx(i_rte, :) = (/ i_eigen, i_reg, i_mo /)
                i_rte = i_rte + 1
            end do
        end do

        ! What is the spatiotemporal area (m^2 * sec) of each aggregation region? We actually need to include the eigenvalues
        ! in this sorting as well, because for some eigenvalues the product will exist in previously computed saved step files.
        ! Moreover, the computational burden per (i_reg, i_mo) pair is proportional to the square of
        ! (indices_per_region(i_reg)%num times the length of the i_mo time interval).
        allocate(reg_time_areas(n_rte))
        do i_rte = 1, n_rte
            i_eigen = rte_idx(i_rte, 1)
            i_reg   = rte_idx(i_rte, 2)
            i_mo    = rte_idx(i_rte, 3)
            reg_time_areas(i_rte) = (indices_per_region(i_reg)%num * agg_time_info(itr)%agg_times(i_mo)%dt_day)**2
            ! If this step has been computed in a previous job, reading it will not take any time at all
            !if (step_file_exists('apos', itr, i_reg, i_mo, i_eigen)) reg_time_areas(i_rte) = 0.0
        end do

        ! We need to divide the regions 1 to n_reg into numcpu chunks such that all the chunks process roughly
        ! the same spatiotemporal area. Otherwise some chunks (i.e., MPI ranks) finish early because their areas
        ! are small, while other keep working.
        allocate(myiter(0:numcpu-1))
        call partition_iters(reg_time_areas, myiter)
        deallocate(reg_time_areas)

        ! print the burdens for debugging
        do i = 0, numcpu-1
            write(print_string, '("CPU ", i2, " has a total burden of ", es20.12)') i, myiter(i)%burden
            call print_mpi(print_string)
        end do

        ! wait for all MPI processes to reach this point
        call MPI_BARRIER(MPI_COMM_WORLD, ierr)
        if (ierr /= MPI_SUCCESS) then
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if

        do i = 1, myiter(myid)%num
            i_rte = myiter(myid)%idx(i)
            i_eigen = rte_idx(i_rte, 1)
            i_reg   = rte_idx(i_rte, 2)
            i_mo    = rte_idx(i_rte, 3)

            if (vpp_save_steps) read_in = read_step('apos', itr, myid, i, thread_sum)
            ! read_in = .false.
            if (.not. read_in) then
                thread_sum = 0.0
                !$omp parallel do private (i_hor,region,ip1,ip2,i_hor1,i_hor2,region1,region2,time_frac) &
                !$omp private (add_data,i_cat1,i_cat2,u_cat1,u_cat2,np_cat1,np_cat2,space_frac,sig_prod) &
                !$omp private (i1,i2,j1,j2) reduction (+:thread_sum) schedule (dynamic, 10)
                do i1 = 1, indices_per_region(i_reg)%num
                    ! First the i_hor1 = i_hor2 ( = i_hor) part
                    i_hor = indices_per_region(i_reg)%idx(i1)
                    region = eig_sys%eigvecs(i_eigen,i_hor)%region
                    !space_frac = inreg(i_reg, i_hor)**2

                    do i_cat1 = 1, eig_sys%eigvecs(i_eigen,i_hor)%tracer(itr)%n_cat
                        if (.not. em_cat_info(region)%tracer(itr)%cat(i_cat1)%optimize) cycle ! if a category is not optimized, keep var_apos at zero
                        u_cat1 = em_cat_info(region)%tracer(itr)%cat(i_cat1)%cat_num
                        np_cat1 = in_period(itr)%cat(u_cat1)%agg_time(i_mo)%num

                        do i_cat2 = 1, eig_sys%eigvecs(i_eigen,i_hor)%tracer(itr)%n_cat
                            u_cat2 = em_cat_info(region)%tracer(itr)%cat(i_cat2)%cat_num
                            if (.not. em_cat_info(region)%tracer(itr)%cat(i_cat2)%optimize) cycle
                            np_cat2 = in_period(itr)%cat(u_cat2)%agg_time(i_mo)%num ! WE KNOW THIS IS RIGHT
                            !np_cat2 = in_period(itr)%cat(u_cat1)%agg_time(i_mo)%num ! WE KNOW THIS IS WRONG
                            space_frac = reg_t3_info(i_reg)%inreg(i_hor, em_cat_info(region)%tracer(itr)%cat(i_cat1)%land_oce) * &
                                reg_t3_info(i_reg)%inreg(i_hor, em_cat_info(region)%tracer(itr)%cat(i_cat2)%land_oce)

                            do j1 = 1, np_cat1
                                ip1 = in_period(itr)%cat(u_cat1)%agg_time(i_mo)%idx(j1)

                                do j2 = 1, np_cat2
                                    ip2 = in_period(itr)%cat(u_cat2)%agg_time(i_mo)%idx(j2) ! WE KNOW THIS IS RIGHT
                                    !ip2 = in_period(itr)%cat(u_cat1)%agg_time(i_mo)%idx(j2) ! AND THIS IS WRONG

                                    sig_prod = eig_sys%eigvecs(i_eigen,i_hor)%tracer(itr)%cat_data(i_cat1)%emis_data(ip1) * &
                                        eig_sys%eigvecs(i_eigen,i_hor)%tracer(itr)%cat_data(i_cat2)%emis_data(ip2)
                                    !time_frac = in_period(itr)%cat(u_cat1)%frac(i_mo,ip1) * in_period(itr)%cat(u_cat1)%frac(i_mo,ip2) ! WE KNOW THIS IS WRONG
                                    time_frac = in_period(itr)%cat(u_cat1)%frac(i_mo,ip1) * in_period(itr)%cat(u_cat2)%frac(i_mo,ip2) ! AND THIS IS RIGHT
                                    add_data = space_frac * time_frac * sig_prod
                                    !if (u_cat1 == u_cat2) partial_sum(i_eigen,i_reg,i_mo,u_cat1) = partial_sum(i_eigen,i_reg,i_mo,u_cat1) + add_data
                                    if (u_cat1 == u_cat2) thread_sum(u_cat1) = thread_sum(u_cat1) + add_data
                                    !partial_sum(i_eigen,i_reg,i_mo,n_unique_cats+1) = partial_sum(i_eigen,i_reg,i_mo,n_unique_cats+1) + add_data
                                    thread_sum(n_unique_cats(itr)+1) = thread_sum(n_unique_cats(itr)+1) + add_data
                                end do ! ip2
                            end do ! ip1
                        end do ! i_cat2
                    end do ! i_cat1

                    ! Now the i_hor2 /= i_hor1 part
                    do i2 = i1+1, indices_per_region(i_reg)%num
                        i_hor2 = indices_per_region(i_reg)%idx(i2)
                        region2 = eig_sys%eigvecs(i_eigen,i_hor2)%region
                        !space_frac = inreg(i_reg, i_hor) * inreg(i_reg, i_hor2)

                        do i_cat1 = 1, eig_sys%eigvecs(i_eigen,i_hor)%tracer(itr)%n_cat
                            if (.not. em_cat_info(region)%tracer(itr)%cat(i_cat1)%optimize) cycle ! if a category is not optimized, keep var_apos at zero
                            u_cat1 = em_cat_info(region)%tracer(itr)%cat(i_cat1)%cat_num
                            np_cat1 = in_period(itr)%cat(u_cat1)%agg_time(i_mo)%num

                            do i_cat2 = 1, eig_sys%eigvecs(i_eigen,i_hor2)%tracer(itr)%n_cat
                                u_cat2 = em_cat_info(region2)%tracer(itr)%cat(i_cat2)%cat_num
                                if (.not. em_cat_info(region2)%tracer(itr)%cat(i_cat2)%optimize) cycle ! if a category is not optimized, keep var_apos at zero
                                np_cat2 = in_period(itr)%cat(u_cat2)%agg_time(i_mo)%num

                                space_frac = reg_t3_info(i_reg)%inreg(i_hor, em_cat_info(region)%tracer(itr)%cat(i_cat1)%land_oce) * &
                                    reg_t3_info(i_reg)%inreg(i_hor2, em_cat_info(region2)%tracer(itr)%cat(i_cat2)%land_oce)

                                do j1 = 1, np_cat1
                                    ip1 = in_period(itr)%cat(u_cat1)%agg_time(i_mo)%idx(j1)

                                    do j2 = 1, np_cat2
                                        ip2 = in_period(itr)%cat(u_cat2)%agg_time(i_mo)%idx(j2)
                                        sig_prod = eig_sys%eigvecs(i_eigen,i_hor)%tracer(itr)%cat_data(i_cat1)%emis_data(ip1) * &
                                            eig_sys%eigvecs(i_eigen,i_hor2)%tracer(itr)%cat_data(i_cat2)%emis_data(ip2)
                                        time_frac = in_period(itr)%cat(u_cat1)%frac(i_mo,ip1) * in_period(itr)%cat(u_cat2)%frac(i_mo,ip2)
                                        add_data = 2.0 * space_frac * time_frac * sig_prod
                                        !if (u_cat1 == u_cat2) partial_sum(i_eigen,i_reg,i_mo,u_cat1) = partial_sum(i_eigen,i_reg,i_mo,u_cat1) + add_data
                                        if (u_cat1 == u_cat2) thread_sum(u_cat1) = thread_sum(u_cat1) + add_data
                                        !partial_sum(i_eigen,i_reg,i_mo,n_unique_cats+1) = partial_sum(i_eigen,i_reg,i_mo,n_unique_cats+1) + add_data
                                        thread_sum(n_unique_cats(itr)+1) = thread_sum(n_unique_cats(itr)+1) + add_data
                                    end do ! ip2
                                end do ! ip1
                            end do ! i_cat2
                        end do ! i_cat1
                    end do ! i_hor2
                end do ! i_hor
                !$omp end parallel do
                if (vpp_save_steps) call save_step('apos', itr, myid, i, myiter(myid)%num, thread_sum)
            end if ! read_in

            fac = 1./eig_sys%eigvals(i_eigen) - 1.
            partial_sum(i_eigen, i_reg, i_mo, :) = partial_sum(i_eigen, i_reg, i_mo, :) + fac*thread_sum

        end do ! i

        call MPI_ALLREDUCE(MPI_IN_PLACE, partial_sum, size(partial_sum), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
        if (ierr /= MPI_SUCCESS) then
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if

        deallocate(thread_sum)

        do i_eigen = 1, eig_sys%n_eigen
            var_apos(itr)%d3 = var_apos(itr)%d3 + partial_sum(i_eigen,:,:,:)
        end do ! i_eigen

        deallocate(partial_sum, rt_idx, myiter, rte_idx)

        t1 = SystemDate()
        dt = t1 - t0
        write(print_string, '(a," :: [", a, "] wall time needed for diagonals of covariance matrix = ", a)') &
            rname, trim(tracer_names(itr)), trim(Pretty_print(dt))
        call print_mpi(print_string)

        if (vpp_tasks%full_cov  .and. var4d_info%optimize(itr)) then

            t0 = SystemDate()

            ! create a list of spacetime indices for convenience of looping over
            n_rt = n_corr_reg * n_agg_time_corr(itr)
            n_rt_pair = n_rt * (n_rt-1) / 2

            allocate(rt_idx(n_rt,2))
            i_rt = 1
            do i_reg = 1, n_corr_reg
                do i_mo = 1, n_agg_time_corr(itr)
                    rt_idx(i_rt,:) = (/i_reg,i_mo/)
                    i_rt = i_rt + 1
                end do
            end do

            ! now create a list of pairs of spacetime indices
            allocate(rt_idx_pair(n_rt_pair,2))
            i_rt_pair = 1
            do i_rt1 = 1, n_rt
                do i_rt2 = i_rt1+1, n_rt
                    rt_idx_pair(i_rt_pair,:) = (/i_rt1,i_rt2/)
                    i_rt_pair = i_rt_pair + 1
                end do
            end do

            ! what is the spatiotemporal area (m^4 * sec^2) of each pair of aggregation regions?
            allocate(reg_time_areas(n_rt_pair))
            do i_rt = 1, n_rt_pair
                i_rt1 = rt_idx_pair(i_rt, 1)
                i_rt2 = rt_idx_pair(i_rt, 2)
                i_reg1 = rt_idx(i_rt1,1)
                i_reg2 = rt_idx(i_rt2,1)
                i_mo1  = rt_idx(i_rt1,2)
                i_mo2  = rt_idx(i_rt2,2)
                reg_time_areas(i_rt) = reg_areas(corr_reg_indices(i_reg1)) * reg_areas(corr_reg_indices(i_reg2)) * &
                    corr_agg_times(itr)%agg_times(i_mo1)%dt_sec * corr_agg_times(itr)%agg_times(i_mo2)%dt_sec
            end do

            ! We need to divide the pairs of spatiotemporal regions 1 to n_rt_pair into numcpu chunks such that all the
            ! chunks process roughly the same spatiotemporal area. Otherwise some chunks (i.e., MPI ranks) finish early
            ! because their areas are small, while other keep working.
            allocate(reg_time_sort(n_rt_pair))
            reg_time_sort = argsort(reg_time_areas)

            ! Eigenvalues, regions and times will be looped over using a single iterable
            n_rte = eig_sys%n_eigen * n_rt_pair
            allocate(rte_idx(n_rte, 3))
            rte_idx = 0
            i_rte = 1
            do i_eigen = 1, eig_sys%n_eigen
                ! the regions have been spatiotemporally sorted, so use that sort order
                do i_rt = 1, n_rt_pair
                    i = reg_time_sort(i_rt)
                    rte_idx(i_rte, :) = (/ i_eigen, rt_idx_pair(i,1), rt_idx_pair(i,2) /)
                    i_rte = i_rte + 1
                end do
            end do

            allocate(myiter(0:numcpu-1))
            do i = 0, numcpu-1
                allocate(myiter(i)%idx(n_rte))
                myiter(i)%idx = 0
                myiter(i)%num = 0
            end do

            ! Now go through 1 ... n_rte in ascending order of areas, and put the indices into myiter. So, e.g.,
            ! the smallest spatiotemporal area goes to CPU 0, the next smallest goes to CPU 1, etc.
            do i = 1, n_rte
                icpu = mod(i-1, numcpu)
                myiter(icpu)%num = myiter(icpu)%num + 1
                myiter(icpu)%idx(myiter(icpu)%num) = i
            end do

            deallocate(reg_time_sort, reg_time_areas)

            ! wait for all MPI processes to reach this point
            call MPI_BARRIER(MPI_COMM_WORLD, ierr)
            if (ierr /= MPI_SUCCESS) then
                status = 1
                IF_NOTOK_RETURN(status=1)
            end if

            allocate(shared_4d_sum(eig_sys%n_eigen,n_corr_reg,n_agg_time_corr(itr),n_corr_reg,n_agg_time_corr(itr)))
            shared_4d_sum = 0.0

            do i = 1, myiter(myid)%num
                i_rte = myiter(myid)%idx(i)
                i_eigen = rte_idx(i_rte, 1)
                i_rt1   = rte_idx(i_rte, 2)
                i_rt2   = rte_idx(i_rte, 3)
                k1      = rt_idx(i_rt1, 1)
                i_reg1  = corr_reg_indices(k1)
                k2      = rt_idx(i_rt2, 1)
                i_reg2  = corr_reg_indices(k2)
                i_mo1   = rt_idx(i_rt1, 2)
                i_mo2   = rt_idx(i_rt2, 2)

                thread_scalar = 0.0
                !$omp parallel do private(fac,i_hor1,region1,i_hor2,region2,space_frac) &
                !$omp private (i_cat1,u_cat1,np_cat1,i_cat2,u_cat2,np_cat2,ip1,ip2,sig_prod,time_frac) &
                !$omp private (i1,i2,j1,j2) reduction(+:thread_scalar) schedule(dynamic, 10)
                do i1 = 1, indices_per_region(i_reg1)%num
                    i_hor1 = indices_per_region(i_reg1)%idx(i1)
                    region1 = eig_sys%eigvecs(i_eigen,i_hor1)%region

                    do i2 = 1, indices_per_region(i_reg2)%num
                        i_hor2 = indices_per_region(i_reg2)%idx(i2)
                        region2 = eig_sys%eigvecs(i_eigen,i_hor2)%region
                        !space_frac = inreg(i_reg1, i_hor1) * inreg(i_reg2, i_hor2)

                        do i_cat1 = 1, eig_sys%eigvecs(i_eigen,i_hor1)%tracer(itr)%n_cat
                            if (.not. em_cat_info(region1)%tracer(itr)%cat(i_cat1)%optimize) cycle ! if a category is not optimized, keep var_apos at zero
                            u_cat1 = em_cat_info(region1)%tracer(itr)%cat(i_cat1)%cat_num
                            np_cat1 = in_period_corr(itr)%cat(u_cat1)%agg_time(i_mo1)%num

                            do i_cat2 = 1, eig_sys%eigvecs(i_eigen,i_hor2)%tracer(itr)%n_cat
                                if (.not. em_cat_info(region2)%tracer(itr)%cat(i_cat2)%optimize) cycle ! if a category is not optimized, keep var_apos at zero
                                u_cat2 = em_cat_info(region2)%tracer(itr)%cat(i_cat2)%cat_num
                                np_cat2 = in_period_corr(itr)%cat(u_cat2)%agg_time(i_mo2)%num

                                space_frac = reg_t3_info(i_reg1)%inreg(i_hor1, em_cat_info(region1)%tracer(itr)%cat(i_cat1)%land_oce) * &
                                    reg_t3_info(i_reg2)%inreg(i_hor2, em_cat_info(region2)%tracer(itr)%cat(i_cat2)%land_oce)

                                do j1 = 1, np_cat1
                                    ip1 = in_period_corr(itr)%cat(u_cat1)%agg_time(i_mo1)%idx(j1)

                                    do j2 =1, np_cat2
                                        ip2 = in_period_corr(itr)%cat(u_cat2)%agg_time(i_mo2)%idx(j2)
                                        sig_prod = eig_sys%eigvecs(i_eigen,i_hor1)%tracer(itr)%cat_data(i_cat1)%emis_data(ip1) * &
                                            eig_sys%eigvecs(i_eigen,i_hor2)%tracer(itr)%cat_data(i_cat2)%emis_data(ip2)
                                        time_frac = in_period_corr(itr)%cat(u_cat1)%frac(i_mo1,ip1) * in_period_corr(itr)%cat(u_cat2)%frac(i_mo2,ip2)
                                        thread_scalar = thread_scalar + space_frac * time_frac * sig_prod
                                                !temp_4d_sum(i_reg1,i_mo1,i_reg2,i_mo2) = temp_4d_sum(i_reg1,i_mo1,i_reg2,i_mo2) + space_frac * time_frac * sig_prod
                                                !cov_apos(i_reg1,i_mo1,i_reg2,i_mo2) = cov_apos(i_reg1,i_mo1,i_reg2,i_mo2) + fac * 2.0 * space_frac * time_frac * sig_prod
                                    end do ! ip2
                                end do ! ip1
                            end do ! i_cat2
                        end do ! i_cat1
                    end do ! i_hor2
                end do ! i_hor1
                !$omp end parallel do

                fac = 1./eig_sys%eigvals(i_eigen) - 1.
                shared_4d_sum(i_eigen,k1,i_mo1,k2,i_mo2) = shared_4d_sum(i_eigen,k1,i_mo1,k2,i_mo2) + fac*thread_scalar
            end do ! i

            call MPI_ALLREDUCE(MPI_IN_PLACE, shared_4d_sum, size(shared_4d_sum), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
            if (ierr /= MPI_SUCCESS) then
                status = 1
                IF_NOTOK_RETURN(status=1)
            end if

            cov_apos(itr)%d4 = cov_apri(itr)%d4 + sum(shared_4d_sum, dim=1)

            deallocate(shared_4d_sum)

            ! Now fill in the other half
            do i_rt1 = 1, n_rt
                do i_rt2 = 1, i_rt1-1
                    i_reg1 = rt_idx(i_rt1,1)
                    i_reg2 = rt_idx(i_rt2,1)
                    i_mo1  = rt_idx(i_rt1,2)
                    i_mo2  = rt_idx(i_rt2,2)
                    cov_apos(itr)%d4(i_reg1,i_mo1,i_reg2,i_mo2) = cov_apos(itr)%d4(i_reg2,i_mo2,i_reg1,i_mo1)
                end do
            end do

            ! Now fill the diagonals
            do i_rt = 1, n_rt
                i_reg = rt_idx(i_rt,1)
                i_mo  = rt_idx(i_rt,2)
                ip    = corr_agg_times(itr)%agg_times(i_mo)%ip(1)
                cov_apos(itr)%d4(i_reg,i_mo,i_reg,i_mo) = var_apos(itr)%d3(corr_reg_indices(i_reg),ip,n_unique_cats(itr)+1)
            end do

            ! Divide by the sigmas to get the correlations
            do k1 = 1, n_corr_reg
                i_reg1 = corr_reg_indices(k1)
                do k2 = 1, n_corr_reg
                    i_reg2 = corr_reg_indices(k2)
                    do i_mo1 = 1, n_agg_time_corr(itr)
                        do i_mo2 = 1, n_agg_time_corr(itr)
                            ip1 = corr_agg_times(itr)%agg_times(i_mo1)%ip(1)
                            ip2 = corr_agg_times(itr)%agg_times(i_mo2)%ip(1)
                            sig_prod = sqrt(var_apos(itr)%d3(i_reg1,ip1,n_unique_cats(itr)+1) * var_apos(itr)%d3(i_reg2,ip2,n_unique_cats(itr)+1))
                            corr_apos(itr)%d4(k1,i_mo1,k2,i_mo2) = cov_apos(itr)%d4(k1,i_mo1,k2,i_mo2)/sig_prod
                        end do
                    end do
                end do
            end do
            deallocate(rt_idx, rte_idx, rt_idx_pair, myiter)

            t1 = SystemDate()
            dt = t1 - t0
            write(print_string, '(a," :: [", a, "] wall time needed for off-diagonals of covariance matrix = ", a)') &
                rname, trim(tracer_names(itr)), trim(Pretty_print(dt))
            call print_mpi(print_string)

        end if ! vpp_tasks%full_cov

    end do ! itr

    ! Evaluate cross-tracer correlations
    if (vpp_tasks%crosstracer) then

        t0 = SystemDate()

        ! create a list of spacetime indices for convenience of looping over
        n_rt = n_corr_reg * n_agg_time_xtrac
        allocate(rt_idx(n_rt,2))
        i_rt = 1
        do i_reg = 1, n_corr_reg
            do i_mo = 1, n_agg_time_xtrac
                rt_idx(i_rt,:) = (/i_reg,i_mo/)
                i_rt = i_rt + 1
            end do
        end do

        ! what is the spatiotemporal area (m^2 * sec) of each aggregation region?
        allocate(reg_time_areas(n_rt))
        do i_rt = 1, n_rt
            i_reg = rt_idx(i_rt,1)
            i_mo  = rt_idx(i_rt,2)
            reg_time_areas(i_rt) = reg_areas(corr_reg_indices(i_reg)) * xtrac_agg_times(i_mo)%dt_sec
        end do

        ! We need to divide the regions 1 to n_reg into numcpu chunks such that all the chunks process roughly
        ! the same spatiotemporal area. Otherwise some chunks (i.e., MPI ranks) finish early because their areas
        ! are small, while other keep working.
        allocate(reg_time_sort(n_rt))
        reg_time_sort = argsort(reg_time_areas)

        ! Eigenvalues, regions and times will be looped over using a single iterable
        n_rte = eig_sys%n_eigen * n_rt
        allocate(rte_idx(n_rte, 3))
        rte_idx = 0
        i_rte = 1
        do i_eigen = 1, eig_sys%n_eigen
            ! the regions have been spatiotemporally sorted, so use that sort order
            do i_rt = 1, n_rt
                i = reg_time_sort(i_rt)
                i_reg = rt_idx(i,1)
                i_mo = rt_idx(i,2)
                rte_idx(i_rte, :) = (/ i_eigen, i_reg, i_mo /)
                i_rte = i_rte + 1
            end do
        end do

        allocate(myiter(0:numcpu-1))
        do i = 0, numcpu-1
            allocate(myiter(i)%idx(n_rte))
            myiter(i)%idx = 0
            myiter(i)%num = 0
        end do

        ! Now go through 1 ... n_rte in ascending order of areas, and put the indices into myiter. So, e.g.,
        ! the smallest spatiotemporal area goes to CPU 0, the next smallest goes to CPU 1, etc.
        do i = 1, n_rte
            icpu = mod(i-1, numcpu)
            myiter(icpu)%num = myiter(icpu)%num + 1
            myiter(icpu)%idx(myiter(icpu)%num) = i
        end do

        deallocate(reg_time_sort, reg_time_areas)

        ! wait for all MPI processes to reach this point
        call MPI_BARRIER(MPI_COMM_WORLD, ierr)
        if (ierr /= MPI_SUCCESS) then
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if

        num_tr_comb = var4d_info%ntracers*(var4d_info%ntracers-1)/2

        cov_dual_apos = 0.0

        allocate(thread_sum(num_tr_comb))

        do i = 1, myiter(myid)%num

            i_rte = myiter(myid)%idx(i)
            i_eigen = rte_idx(i_rte, 1)
            k1      = rte_idx(i_rte, 2)
            i_reg   = corr_reg_indices(k1)
            i_mo    = rte_idx(i_rte, 3)

            fac = 1./eig_sys%eigvals(i_eigen) - 1.

            ! we are evaluating the correlation between two tracers for the region i_reg and time period i_mo

            tr_comb = 0
            do tr1 = 1, var4d_info%ntracers
                do tr2 = tr1+1, var4d_info%ntracers
                    tr_comb = tr_comb + 1 ! order will be (1,2), (1,3), (2,3) for three tracers

                    ! If one of the tracers is not being optimized, cycle
                    ! This cannot be placed in the outer tracer loop, even for tr1, because that messes up
                    ! the calculation of tr_comb.
                    if (.not. var4d_info%optimize(tr1)) cycle
                    if (.not. var4d_info%optimize(tr2)) cycle

                    thread_sum = 0.0
                    !$omp parallel do private(i_hor1, i_hor2, region1, region2, space_frac, i_cat1, u_cat1, np_cat1) &
                    !$omp private(i_cat2, u_cat2, np_cat2, ip1, ip2, sig_prod, time_frac) reduction(+:thread_sum) &
                    !$omp private(i1,i2,j1,j2) schedule(dynamic, 10)
                    do i1 = 1, indices_per_region(i_reg)%num
                        i_hor1 = indices_per_region(i_reg)%idx(i1)
                        region1 = eig_sys%eigvecs(i_eigen,i_hor1)%region

                        do i2 = 1, indices_per_region(i_reg)%num
                            i_hor2 = indices_per_region(i_reg)%idx(i2)
                            region2 = eig_sys%eigvecs(i_eigen,i_hor2)%region
                            !space_frac = inreg(i_reg, i_hor1) * inreg(i_reg, i_hor2)

                            do i_cat1 = 1, eig_sys%eigvecs(i_eigen,i_hor1)%tracer(tr1)%n_cat
                                if (.not. em_cat_info(region1)%tracer(tr1)%cat(i_cat1)%optimize) cycle ! if a category is not optimized, keep var_apos at zero
                                u_cat1 = em_cat_info(region1)%tracer(tr1)%cat(i_cat1)%cat_num
                                np_cat1 = in_period_dual(tr1)%cat(u_cat1)%agg_time(i_mo)%num

                                do i_cat2 = 1, eig_sys%eigvecs(i_eigen,i_hor2)%tracer(tr2)%n_cat
                                    if (.not. em_cat_info(region2)%tracer(tr2)%cat(i_cat2)%optimize) cycle ! if a category is not optimized, keep var_apos at zero
                                    u_cat2 = em_cat_info(region2)%tracer(tr2)%cat(i_cat2)%cat_num
                                    np_cat2 = in_period_dual(tr2)%cat(u_cat2)%agg_time(i_mo)%num

                                    space_frac = reg_t3_info(i_reg)%inreg(i_hor1, em_cat_info(region1)%tracer(tr1)%cat(i_cat1)%land_oce) * &
                                        reg_t3_info(i_reg)%inreg(i_hor2, em_cat_info(region2)%tracer(tr2)%cat(i_cat2)%land_oce)

                                    do j1 = 1, np_cat1
                                        ip1 = in_period_dual(tr1)%cat(u_cat1)%agg_time(i_mo)%idx(j1)

                                        do j2 = 1, np_cat2
                                            ip2 = in_period_dual(tr2)%cat(u_cat2)%agg_time(i_mo)%idx(j2)
                                            sig_prod = eig_sys%eigvecs(i_eigen,i_hor1)%tracer(tr1)%cat_data(i_cat1)%emis_data(ip1) * &
                                                eig_sys%eigvecs(i_eigen,i_hor2)%tracer(tr2)%cat_data(i_cat2)%emis_data(ip2)
                                            time_frac = in_period_dual(tr1)%cat(u_cat1)%frac(i_mo,ip1) * in_period_dual(tr2)%cat(u_cat2)%frac(i_mo,ip2)
                                            !cov_dual_apos(tr_comb)%d2(i_reg,i_mo) = cov_dual_apos(tr_comb)%d2(i_reg,i_mo) + fac * space_frac * time_frac * sig_prod
                                            thread_sum(tr_comb) = thread_sum(tr_comb) + space_frac * time_frac * sig_prod

                                        end do !ip2
                                    end do ! ip1
                                end do ! i_cat2
                            end do ! i_cat1
                        end do ! i_hor2
                    end do ! i_hor1
                    !$omp end parallel do

                    cov_dual_apos(:,k1,i_mo) = cov_dual_apos(:,k1,i_mo) + fac * thread_sum

                end do ! tr2
            end do ! tr1

        end do ! i

        call MPI_ALLREDUCE(MPI_IN_PLACE, cov_dual_apos, size(cov_dual_apos), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
        if (ierr /= MPI_SUCCESS) then
            status = 1
            IF_NOTOK_RETURN(status=1)
        end if

        deallocate(rt_idx, myiter, rte_idx)

        ! Now divide cov by sigmas to get corr
        tr_comb = 0
        do tr1 = 1, var4d_info%ntracers
            do tr2 = tr1+1, var4d_info%ntracers
                tr_comb = tr_comb + 1

                if (.not. var4d_info%optimize(tr1)) cycle
                if (.not. var4d_info%optimize(tr2)) cycle

                do i_reg = 1, n_corr_reg
                    do i_mo = 1, n_agg_time_xtrac

                        ! what are the individual tracer sigmas?
                        sigma1 = var_apos(tr1)%d3(corr_reg_indices(i_reg), xtrac_agg_times(i_mo)%ip(tr1), n_unique_cats(tr1)+1)
                        sigma2 = var_apos(tr2)%d3(corr_reg_indices(i_reg), xtrac_agg_times(i_mo)%ip(tr2), n_unique_cats(tr2)+1)
                        sigma1 = sqrt(sigma1)
                        sigma2 = sqrt(sigma2)

                        corr_dual_apos(tr_comb, i_reg, i_mo) = cov_dual_apos(tr_comb, i_reg, i_mo)/(sigma1 * sigma2)

                    end do
                end do
            end do
        end do

        t1 = SystemDate()
        dt = t1 - t0
        write(print_string, '(a," :: wall time needed for cross-tracer correlations = ", a)') &
            rname, trim(Pretty_print(dt))
        call print_mpi(print_string)

    end if ! vpp_tasks%crosstracer

    call print_mpi(rname//": done")

    status = 0

  end subroutine aggregate_apos_error

end module pp_aggregate

!### macro's #####################################################
!
#define PRINTLINE write (*,'("DEBUG :: file ", a,", module ", a, ", line ", i5)') __FILE__, rname, __LINE__
#define IF_NOTOK_STOP(action) if (status/=0) then; write (gol,'("in ",a)') rname; call goErr; action; stop; end if
#define IF_ERROR_STOP(action) if (status> 0) then; write (gol,'("in ",a)') rname; call goErr; action; stop; end if
!
!#################################################################

program pp_main

  ! ----------------------------------------
  !
  ! Calculate emissions (prior and posterior) and errors
  ! aggregated to arbitrary spatial and temporal scales

  ! --- modules ----------------------------

  use pp_data,                 only : vpp_tasks, n_unique_cats, pp_Init, pp_Done
  use pp_data,                 only : vpp_paths, var4d_info, em_cat_info, inreg
  use pp_data,                 only : x_apri, dx_apri, x_apos, dx_apos
  use pp_data,                 only : emis_apri, var_apri, emis_apos, var_apos
  use pp_data,                 only : agg_time_info, n_agg_time, tracer_names
  use pp_inout,                only : read_optim_file, read_eigenvectors, write_output_file, write_output_grid_file
  use pp_regions,              only : define_regions, define_time_periods
  use pp_aggregate,            only : aggregate_field, aggregate_apri_error, aggregate_apos_error
  use pp_aggregate,            only : aggregate_grid, aggregate_apri_grid_error, aggregate_apos_grid_error
  use omp_lib
  use pp_mpi,                  only : myid, init_mpi, done_mpi, numcpu, print_mpi
  use go_print,                only : gol, goErr
  use pp_inout,                only : clean_temp_dir

  implicit none

  ! --- const ------------------------------
  character(len=*), parameter      :: rname = 'pp_main'
  !--- local ------------------------------------------------
  character(len=200)               :: fname, print_string
  integer                          :: i, i_eigen, itr
  real(8), allocatable             :: evec(:,:,:)
  real(8)                          :: eval
  integer                          :: status
  real(8), dimension(:,:), allocatable :: dummyCorMat
  logical                          :: file_exist
  character(len=256)               :: optim_state_filename

  !--- begin ------------------------------------------------

  call init_mpi

  write(print_string,'("--------------------------------------------------------------------")') ;  call print_mpi(print_string)
  write(print_string,'(a,": VAR4D POST PROCESSING")') rname ;                                       call print_mpi(print_string)
  write(print_string,'(a,": Author : Sourish Basu")') rname ;                                       call print_mpi(print_string)
  write(print_string,'(a,": Number of processes = ", i2)') rname, numcpu ;                          call print_mpi(print_string)
  write(print_string,'(a,": Number of threads = ", i3)') rname, omp_get_max_threads() ;             call print_mpi(print_string)
  write(print_string,'("--------------------------------------------------------------------")') ;  call print_mpi(print_string)

  call pp_Init(status)
  IF_NOTOK_STOP(status=1)
  call print_mpi(rname//" :: pp_Init done")

  ! Generate region masks
  call define_regions( status )
  IF_NOTOK_STOP(status=1)

  ! Generate temporal mask
  call define_time_periods(status)
  IF_NOTOK_STOP(status=1)

  write(optim_state_filename,'(a,"/",a)') trim(vpp_paths%var4d_datadir), trim(vpp_paths%optim_filename)

  !============================================================================
  ! Options:
  ! vpp_tasks%apri:      a priori emissions and covariance
  ! vpp_tasks%apos:      a posteriori emissions
  ! vpp_tasks%aposCOV:   a posteriori covariance
  ! vpp_tasks%region:    evaluation per defined regions (rectangular / countries)
  !============================================================================

  if (vpp_tasks%apri) then

    ! APRI
    call read_optim_file( optim_state_filename, 'prior_emission', x_apri, 'em', status )
    IF_NOTOK_STOP(status=1)
    call print_mpi(rname//" :: read_optim_file(x_apri) done")

    ! VAR_APRI
    if (vpp_tasks%apricov) then
        call read_optim_file( optim_state_filename, 'prior_emission_std', dx_apri, 'er', status )
        IF_NOTOK_STOP(status=1)
        call print_mpi(rname//" :: read_optim_file(dx_apri) done")
    end if

    if (vpp_tasks%region .and. sum(n_agg_time) > 0) then

        ! Aggregate (sum) emissions and errors
        call aggregate_field( x_apri, emis_apri, status )
        IF_NOTOK_STOP(status=1)

        write( fname, '(a,"/VPP_APRI.nc")' ) trim(vpp_paths%outputdir)
        if (myid == 0) then
            call write_output_file( fname, emis_apri, status, take_sqrt_in=.false. )
            IF_NOTOK_STOP(status=1)
            write(*,'("Wrote apri emissions to ", a)') trim(fname)
        end if

        if (vpp_tasks%apricov) then

            call aggregate_apri_error(dx_apri, var_apri, status)
            IF_NOTOK_STOP(status=1)

            write( fname, '(a,"/VPP_COV_APRI.nc")' ) trim(vpp_paths%outputdir)
            if (myid == 0) then
                if (vpp_tasks%full_cov) then
                    call write_output_file( fname, var_apri, status, take_sqrt_in=.true., full_cov=.false. )
                    IF_NOTOK_STOP(status=1)
                    write(*,'("Wrote apri errors with correlation to ", a)') trim(fname)
                else
                    call write_output_file( fname, var_apri, status, take_sqrt_in=.true. )
                    IF_NOTOK_STOP(status=1)
                    write(*,'("Wrote apri errors to ", a)') trim(fname)
                end if ! vpp_tasks%full_cov
            end if

        end if

    end if ! vpp_tasks%region .and. sum(n_agg_time) > 0

    if (vpp_tasks%grid) then
        call aggregate_grid('apri', x_apri, status)
        IF_NOTOK_STOP(status=1)

        if (vpp_tasks%apricov) then
            call aggregate_apri_grid_error(dx_apri, status)
            IF_NOTOK_STOP(status=1)
        end if
    end if

  end if ! vpp_tasks%apri

  if (vpp_tasks%apos) then

    call read_optim_file( optim_state_filename, 'poste_emission', x_apos, 'em', status )
    IF_NOTOK_STOP(status=1)
    call print_mpi(rname//" :: read_optim_file(x_apos) done")

    if (vpp_tasks%aposcov) then
        call read_optim_file( optim_state_filename, 'poste_emission_std', dx_apos, 'er', status )
        IF_NOTOK_STOP(status=1)
        call print_mpi(rname//" :: read_optim_file(dx_apos) done")
        call read_eigenvectors(optim_state_filename, status)
        IF_NOTOK_STOP(status=1)
    end if ! vpp_tasks%aposcov

    if(vpp_tasks%region .and. sum(n_agg_time) > 0) then

        ! Aggregate (sum) emissions and errors
        call aggregate_field( x_apos, emis_apos, status )
        IF_NOTOK_STOP(status=1)

        if (myid == 0) then
            write( fname, '(a,"/VPP_APOS.nc")' ) trim(vpp_paths%outputdir)
            call write_output_file( fname, emis_apos, status, take_sqrt_in=.false. )
            IF_NOTOK_STOP(status=1)
            write(*,'("Wrote apos emissions to ", a)') trim(fname)
        end if

        if (vpp_tasks%aposcov) then
            call aggregate_apos_error(var_apos, var_apri, status)
            if (myid == 0) then
                write( fname, '(a,"/VPP_COV_APOS.nc")' ) trim(vpp_paths%outputdir)
                if (vpp_tasks%full_cov) then
                    call write_output_file( fname, var_apos, status, take_sqrt_in=.true., &
                        full_cov=.true., xtrace_corr=vpp_tasks%crosstracer )
                    IF_NOTOK_STOP(status=1)
                    write(*,'("Wrote apos errors with correlation to ", a)') trim(fname)
                else
                    call write_output_file( fname, var_apos, status, take_sqrt_in=.true., &
                        xtrace_corr=vpp_tasks%crosstracer )
                    IF_NOTOK_STOP(status=1)
                    write(*,'("Wrote apos errors to ", a)') trim(fname)
                end if ! vpp_tasks%full_cov
            end if
        end if ! vpp_tasks%aposcov

    end if ! vpp_tasks%region .and. sum(n_agg_time) > 0

    if (vpp_tasks%grid) then
        call aggregate_grid('apos', x_apos, status)
        IF_NOTOK_STOP(status=1)

        if (vpp_tasks%aposcov) then
            call aggregate_apos_grid_error(status)
            IF_NOTOK_STOP(status=1)
        end if

    end if

  end if ! vpp_tasks%apos

  ! Write out the grid-scale aggregates
  if (vpp_tasks%grid) then
    if (myid == 0) then
        write( fname, '(a,"/VPP_GRID.nc")' ) trim(vpp_paths%outputdir)
        call write_output_grid_file( fname, status )
        IF_NOTOK_STOP(status=1)
        write(*,'("Wrote gridded emissions and errors to ", a)') trim(fname)
    end if
  end if ! vpp_tasks%grid

  call pp_Done

  write(print_string,'("--------------------------------------------------------------------")') ;  call print_mpi(print_string)
  write(print_string,'(a,": FINISHED VAR4D POST PROCESSING")') rname ;                              call print_mpi(print_string)
  write(print_string,'("--------------------------------------------------------------------")') ;  call print_mpi(print_string)

  call done_mpi

  call clean_temp_dir

end program pp_main

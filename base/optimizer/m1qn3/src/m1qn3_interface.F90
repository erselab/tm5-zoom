module m1qn3_interface

  use netcdf

  implicit none

  private

  public :: init_M1QN3, simul_M1QN3, done_M1QN3
  public :: indic, df1, dxmin, epsg, impres, io, iter
  public :: imode, omode, sim_max, iz, nrz, rz, m1qn3_cold, reverse
  public :: m1qn3_df1, iter_max, iter_convergence
  public :: n_state
  public :: init_state_vec, J_tot, init_grad
  public :: interface_file_name, outdir

  real                        :: grad_norm         ! norm of gradient
  integer                     :: iter
  real                        :: J_tot, J_para, J_obs
  integer                     :: kstatus, iter_max, m1qn3_restart, n_state, iter_convergence, nrz
  real, allocatable           :: init_state_vec(:), init_grad(:) ! x_0, g_0
  integer, parameter          :: exit_condition = 1
  character(len=256)          :: interface_file_name ! name of netcdf-3 file to communicate between fortran and python
  character(len=256)          :: outdir              ! output directory to save debug file

  !===================================
  ! variables required for m1qn3
  !===================================

  integer                     :: indic       ! (?)

  real                        :: df1         ! expected decrease of f during first iteration
  real                        :: dxmin
  real                        :: epsg
  integer                     :: impres      ! output control variable   0: no print
  !                                                                    >=1: initial and final printouts, error messages
  !
  integer                     :: io          ! unit number for output
  integer                     :: grad_in, stat_in, stat_out  ! unit numbers for communicating with python
  integer                     :: imode(2)    !imode(1)... 0: DIS mode     1: SIS mode
                                             !imode(2)... 0: cold start   1: warm restart
  integer                     :: omode
  integer                     :: sim_max     ! max number of simulations
  integer                     :: iz(5)       ! address of working area
  real, allocatable           :: rz(:)

  character(len=256)          :: rsfile
  integer                     :: iter_tot = 0
  logical                     :: m1qn3_cold = .true., reverse=.false.
  real                        :: m1qn3_df1

  character(len=*), parameter   :: mname = 'm1qn3_interface'

contains

  subroutine error_handler(err_code)

      implicit none

      integer, intent(in) :: err_code
      write(io,'(a)') nf90_strerror(err_code)
      stop 5

  end subroutine error_handler

  !===========================================================================================================
  !===========================================================================================================

  subroutine init_M1QN3
    ! This subroutine sets up variables and sets the initial iteration counter to 0

    use m_option_parser
    implicit none

    !__IO___________________________________________________________________

    !__LOCAL_VARIABLES______________________________________________________

    integer                    :: i
    character(len=4)           :: iters
    character(len=200)         :: debugFile
    integer                     :: num_args, nc_status, nc_id, var_id, dim_id, io_status, path_len
    real                        :: init_f(1)
    type(option_t), allocatable :: program_options(:)
    logical                     :: in_cmd_line, print_help
    character(len=1), parameter :: path_sep = '/'

    !__START_SUBROUTINE______________________________________________________

    call set_parser_options(with_equal_sign = .true.)
    allocate(program_options(3))
    call set_option(program_options, "--state-file",    "",      "", "name of the state trajectory file")
    call set_option(program_options, "--help",          "", .false., "print help to screen and quit")
    call set_option(program_options, "--verbose-level", "",       3, "level of verbosity")

    call check_options(program_options, io_status)
    if (io_status /= 0) then
        write(0,*) "Something wrong with parsing the command line"
        stop 23
    end if
    call parse_options(program_options)

    call get_option_value(program_options, "--help", print_help)
    if (print_help) then
        call print_help_message(program_options, program_name    = "m1qn3", &
                                                 program_version = "1.2", &
                                                 author          = "Sourish Basu", &
                                                 copyright_years = "2014")
        stop 0
    end if

    call get_option_value(program_options, "--state-file", interface_file_name, in_cmd_line)
    if (.not. in_cmd_line) then
        write(0,*) "The name of the state file MUST be specified with the --state-file flag"
        stop 24
    end if

    call get_option_value(program_options, "--verbose-level", impres)

    deallocate(program_options)

    interface_file_name = trim(adjustl(interface_file_name))
    ! Need to extract the folder name to write the debug file
    path_len = scan(interface_file_name, path_sep, back=.true.)
    outdir = trim(adjustl(interface_file_name(1:path_len)))

    !===== set required input variables for M1QN3
    df1 = 1.0    ! expected reduction in cost function: set to J after initial calculation
    io       = 6
    grad_in  = 51
    stat_in  = 52
    stat_out = 53
    imode(1) = 0
    imode(2) = 0
    iter_max = -1 ! nonsense value to fail if not read from state trajectory file
    iter_convergence = -1 ! nonsense value to fail if not read from state trajectory file
    dxmin = 1e-12
!     epsg  = 1.0e-8
    m1qn3_restart = 0
    m1qn3_df1 = 3.0      ! expected reduction in cost in first iteration is m1qn3_df1 * J(x0)

    kstatus = 6
    write(debugFile,"(2a)") trim(outdir), '/m1qn3_debug.out'
    open(unit = io, file=debugFile, form = 'formatted', status='replace')
    iter = 1

    nc_status = nf90_open(interface_file_name, NF90_NOWRITE, nc_id)
    if (nc_status /= NF90_NOERR) call error_handler(nc_status)

    nc_status = nf90_inq_dimid(nc_id, 'n_state', dim_id)
    if (nc_status /= NF90_NOERR) call error_handler(nc_status)

    nc_status = nf90_inquire_dimension(nc_id, dim_id, len=n_state)
    if (nc_status /= NF90_NOERR) call error_handler(nc_status)

    nc_status = nf90_get_att(nc_id, NF90_GLOBAL, 'iter_max', iter_max)
    if (nc_status /= NF90_NOERR) call error_handler(nc_status)
    sim_max  = iter_max   ! avoid endless searches for descent direction...

    nc_status = nf90_get_att(nc_id, NF90_GLOBAL, 'iter_convergence', iter_convergence)
    if (nc_status /= NF90_NOERR) call error_handler(nc_status)

!    nc_status = nf90_get_att(nc_id, NF90_GLOBAL, 'preduc', preduc)
    nc_status = nf90_get_att(nc_id, NF90_GLOBAL, 'preduc', epsg)
    if (nc_status /= NF90_NOERR) call error_handler(nc_status)

    nc_status = nf90_inq_varid(nc_id, 'J_tot', var_id)
    if (nc_status /= NF90_NOERR) call error_handler(nc_status)

    init_f = 0.
    nc_status = nf90_get_var(nc_id, var_id, init_f, start=(/ 1 /), count=(/ 1 /))
    if (nc_status /= NF90_NOERR) call error_handler(nc_status)
    J_tot = init_f(1)

    write(io,*) 'n_state:  ',n_state
    write(io,*) 'iter_max: ',iter_max
    write(io,*) 'iter_convergence: ', iter_convergence
    write(io,*) 'preduc:   ',epsg
    write(io,*) 'J_0:      ',J_tot

    ! read the starting state vector
    allocate(init_state_vec(n_state))

    ! and the scratch space
    nrz = 6*n_state + 1
    allocate(rz(nrz))

    nc_status = nf90_inq_varid(nc_id, 'x_c', var_id)
    if (nc_status /= NF90_NOERR) call error_handler(nc_status)
    nc_status = nf90_get_var(nc_id, var_id, init_state_vec, start=(/ 1, 1 /), count=(/ 1, n_state /))
    if (nc_status /= NF90_NOERR) call error_handler(nc_status)

    if (impres .ge. 6) then
        write(io, *) 'init_state_vec read (init)'
        flush(io)
    endif

    ! read the starting gradient
    allocate(init_grad(n_state))

    nc_status = nf90_inq_varid(nc_id, 'g_c', var_id)
    if (nc_status /= NF90_NOERR) call error_handler(nc_status)
    nc_status = nf90_get_var(nc_id, var_id, init_grad, start=(/ 1, 1 /), count=(/ 1, n_state /))
    if (nc_status /= NF90_NOERR) call error_handler(nc_status)
    nc_status = nf90_close(nc_id)
    if (nc_status /= NF90_NOERR) call error_handler(nc_status)

    if (impres .ge. 6) then
        write(io, *) 'init_grad read (init)'
        flush(io)
    endif

  end subroutine  init_M1QN3

!  subroutine simul_M1QN3(indic, n, x_c1, f, g_c1, izs, rzs, dzs, optim_status)
  subroutine simul_M1QN3(indic, n, x_c1, f, g_c1, optim_status)

    !=========================================================
    ! function called by subroutine m1qn3 (M1QN3 minimization)
    !=========================================================

    ! This is called with some value in x_c1
    ! It is supposed to return the cost function (f) and the gradient (g_c1)

    implicit none

    !__IO___________________________________________________________________

    integer, intent(in)           :: indic     ! (?)
    integer, intent(in)           :: n         ! dimension of state vector
    real, intent(inout)           :: x_c1(n_state)   ! state vector (to be optimized)
    real, intent(out)             :: f         ! cost function
    real, intent(out)             :: g_c1(n_state)   ! df / dx(i))
!    integer, intent(in)           :: izs(*)    ! integer working area  (?)
!    real, intent(in)              :: rzs(*)    ! real working area (?)
    !double precision, intent(in)  :: dzs(*)    ! double precision working area (?)
!    real, intent(in)              :: dzs(*)    ! double precision working area (?)
    integer, intent(in)           :: optim_status

    !__LOCAL_VARIABLES______________________________________________________

    character(len=*), parameter :: rname = mname//'/simul_m1qn3'
    integer :: nc_id, nc_status, var_id, dim_x, dim_g, dim_id, dim_f
    real    :: dummy_J(1)

    !__START_SUBROUTINE______________________________________________________

    ! According to optim_status we have to do different things
    ! Optim_status = 0: incoming x_c1 is a trial point for mlis3. Try to read corresponding gradient, else stop
    ! Optim_status = 1: incoming x_c1 is a new state vector. set m1qn3_finished = 1, then try to read corresponding
    !                   gradient, else stop
    ! Optim_status = 2: m1qn3 is terminated because iter_max has been reached. set m1qn3_finished = 2 and return
    ! Optim_status = 3: m1qn3 is terminated because ||g(k)|| has reached convergence or iter_convergence has been reached.
    !                   Set m1qn3_finished = 3 and return
    ! In previous versions of m1qn3, optim_status=0 and optim_status=1 resulted in different m1qn3_finished attributes.
    !
    ! However, there is no need for that in the present framework. So I changed it for m1qn3_finished to have three values.
    ! 0 denotes not yet converged and not finished either, 1 denotes finished because we ran out of iterations, and 2 denotes
    ! converged. This makes it consistent with congrad as well.

    nc_status = nf90_open(interface_file_name, NF90_WRITE, nc_id)
    if (nc_status /= NF90_NOERR) call error_handler(nc_status)

    select case (optim_status)

        case (0,1)

        nc_status = nf90_put_att(nc_id, NF90_GLOBAL, 'm1qn3_finished', 0)
        if (nc_status /= NF90_NOERR) call error_handler(nc_status)

        ! at the first call, iter=1
        nc_status = nf90_inq_dimid(nc_id, 'dim_x', dim_id)
        if (nc_status /= NF90_NOERR) call error_handler(nc_status)
        nc_status = nf90_inquire_dimension(nc_id, dim_id, len=dim_x)
        if (nc_status /= NF90_NOERR) call error_handler(nc_status)
        nc_status = nf90_inq_dimid(nc_id, 'dim_g', dim_id)
        if (nc_status /= NF90_NOERR) call error_handler(nc_status)
        nc_status = nf90_inquire_dimension(nc_id, dim_id, len=dim_g)
        if (nc_status /= NF90_NOERR) call error_handler(nc_status)
        nc_status = nf90_inq_dimid(nc_id, 'dim_f', dim_id)
        if (nc_status /= NF90_NOERR) call error_handler(nc_status)
        nc_status = nf90_inquire_dimension(nc_id, dim_id, len=dim_f)
        if (nc_status /= NF90_NOERR) call error_handler(nc_status)

        ! If iter >= dim_g, then we need to evaluate the gradient.
        ! So we write the state, then stop the program.
        ! If iter < dim_g, then we don't even need to write the state.
        ! Just read the correct gradient.
        ! If m1qn3_finished == 2, then we write the state, and stop the program.

        if ( iter .ge. dim_g ) then
            nc_status = nf90_inq_varid(nc_id, 'x_c', var_id)
            if (nc_status /= NF90_NOERR) call error_handler(nc_status)
            nc_status = nf90_put_var(nc_id, var_id, x_c1(1:n_state), start=(/ iter+1, 1 /), count=(/ 1, n_state /))
            if (nc_status /= NF90_NOERR) call error_handler(nc_status)
            nc_status = nf90_close(nc_id)
            if (nc_status /= NF90_NOERR) call error_handler(nc_status)
            stop 0
        else
            nc_status = nf90_inq_varid(nc_id, 'g_c', var_id)
            if (nc_status /= NF90_NOERR) call error_handler(nc_status)
            nc_status = nf90_get_var(nc_id, var_id, g_c1, start=(/ iter+1, 1 /), count=(/ 1, n_state /))
            if (nc_status /= NF90_NOERR) call error_handler(nc_status)
            nc_status = nf90_inq_varid(nc_id, 'J_tot', var_id)
            if (nc_status /= NF90_NOERR) call error_handler(nc_status)
            dummy_J = 0.
            nc_status = nf90_get_var(nc_id, var_id, dummy_J, start=(/ iter+1 /), count=(/ 1 /))
            if (nc_status /= NF90_NOERR) call error_handler(nc_status)
            f = dummy_J(1)
            nc_status = nf90_close(nc_id)
            if (nc_status /= NF90_NOERR) call error_handler(nc_status)
        end if
        grad_norm = sqrt( dot_product( g_c1, g_c1 ) )
        iter = iter + 1

        case (2)

        nc_status = nf90_put_att(nc_id, NF90_GLOBAL, 'm1qn3_finished', 1)
        if (nc_status /= NF90_NOERR) call error_handler(nc_status)
        nc_status = nf90_close(nc_id)
        if (nc_status /= NF90_NOERR) call error_handler(nc_status)

        case (3)

        nc_status = nf90_put_att(nc_id, NF90_GLOBAL, 'm1qn3_finished', 2)
        if (nc_status /= NF90_NOERR) call error_handler(nc_status)
        ! To be consistent with ConGrad etc, write out the last state vector, knowing fully
        ! well that it will be a duplicate
        nc_status = nf90_inq_varid(nc_id, 'x_c', var_id)
        if (nc_status /= NF90_NOERR) call error_handler(nc_status)
        nc_status = nf90_put_var(nc_id, var_id, x_c1(1:n_state), start=(/ iter+1, 1 /), count=(/ 1, n_state /))
        if (nc_status /= NF90_NOERR) call error_handler(nc_status)
        nc_status = nf90_close(nc_id)
        if (nc_status /= NF90_NOERR) call error_handler(nc_status)

        case default

        write(io,'(a," received optim_status = ", i2, ", no idea how to handle it!")') rname, optim_status
        nc_status = nf90_close(nc_id)
        if (nc_status /= NF90_NOERR) call error_handler(nc_status)
        stop 25

    end select

    flush(io)

  end subroutine simul_M1QN3

  subroutine done_M1QN3

    implicit none

    close(io)
    deallocate(rz)

  end subroutine done_M1QN3

  !===========================================================================================================
  !===========================================================================================================

!  subroutine output_M1QN3

!    !======================================================
!    ! output of some M1QN3 performance indicators
!    ! (J_para, J_obs, J_tot, grad_norm)
!    ! to TM5_4DVAR_M1QN3.out
!    !
!    !======================================================

!    implicit none

!    !__IO___________________________________________________________________

!    !__LOCAL_VARIABLES______________________________________________________

!    character(len = 200)                 :: FFilename
!    character(len = 200)                 :: fmt

!    !__START_SUBROUTINE______________________________________________________


!    !write(kstatus,'(i4,4e13.4)') iter, J_para, J_obs, J_tot, grad_norm


!  end subroutine output_M1QN3

  !===========================================================================================================
  !===========================================================================================================

end module m1qn3_interface

!### macro's #####################################################
!
#define IF_NOTOK_RETURN(action) if (status/=0) then; write (gol,'("in ",a)') rname; call goErr; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; write (gol,'("in ",a)') rname; call goErr; action; return; end if
!
!#################################################################

module pp_mpi

  use go_print, only : gol, goErr, goPr
  use mpi

  implicit none

  private
  public    :: myid, numcpu, myname, mynamelen
  public    :: init_mpi, done_mpi, print_mpi

  integer   :: myid, numcpu, required, provided, status, mynamelen
  character(len=MPI_MAX_PROCESSOR_NAME)   :: myname
  character(len=*), parameter   :: mname = 'pp_mpi'

contains

  subroutine print_mpi(arg_string, handle)

    use iso_fortran_env,    only : output_unit
    use go_date,            only : SystemDate, TDate

    implicit none

    character(len=*), intent(in)    :: arg_string
    integer, intent(in), optional   :: handle
    integer                         :: file_unit
    type(TDate)                     :: t
    character(len=128)              :: date_str

    if (present(handle)) then
        file_unit = handle
    else
        file_unit = output_unit
    end if

    if (myid == 0) then
        t = SystemDate()
        write(date_str, '("[", i4.4, "-", i2.2, "-", i2.2, " ", i2.2, ":", i2.2, ":", i2.2, "]")') &
            t%year, t%month, t%day, t%hour, t%minute, t%sec
        write(file_unit,'(a,1x,a)') trim(date_str), trim(arg_string)
    end if

  end subroutine print_mpi

  subroutine init_mpi

    implicit none

    integer :: ierr
    character(len=*), parameter :: rname = mname//'/init_mpi'

    required = MPI_THREAD_FUNNELED

    call MPI_INIT_THREAD(required, provided, ierr)
    if (ierr /= MPI_SUCCESS) then
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    ! Determine the MPI rank, number of processes, and processor name
    call MPI_COMM_SIZE(MPI_COMM_WORLD,numcpu,ierr)
    if (ierr /= MPI_SUCCESS) then
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    call MPI_COMM_RANK(MPI_COMM_WORLD,myid,ierr)
    if (ierr /= MPI_SUCCESS) then
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    call MPI_GET_PROCESSOR_NAME(myname,mynamelen,ierr)
    if (ierr /= MPI_SUCCESS) then
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    if (provided .lt. required) then
        ! Insufficient support, exit
        if (myid .eq. 0) then ! only the zeroth node prints an error message
            write(0,*) "Error:  This MPI implementation provides insufficient threading support"
        end if
        call done_mpi
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

  end subroutine init_mpi

  subroutine done_mpi

    implicit none

    integer :: ierr
    character(len=*), parameter :: rname = mname//'/done_mpi'

    call MPI_FINALIZE(ierr)
    if (ierr /= MPI_SUCCESS) then
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

  end subroutine done_mpi

end module pp_mpi

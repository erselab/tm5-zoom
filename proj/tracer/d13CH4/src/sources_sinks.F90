!### macro's ###################################################################
!
#define TRACEBACK write (gol,'("in ",a," (",a,", line",i5,")")') rname, __FILE__, __LINE__; call goErr
#define IF_NOTOK_RETURN(action) if (status/=0) then; TRACEBACK; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; TRACEBACK; action; return; end if
#include "tm5.inc"
!
!
!###############################################################################

module sources_sinks
    !-----------------------------------------------------------------------
    !       purpose
    !       -------
    !       - apply CH4 sources for CH4 FW run
    !       - read k_CH4 file (trace0)
    !       Peter Bergamaschi 12/2004
    !
    !       interface
    !       ---------
    !       call trace0
    !       call trace1
    !       call trace_after_read
    !       call source1
    !       call source2
    !       call trace_end
    !
    !       method
    !       ------
    !       subroutine trace0 is called from start, and is used
    !                to input tracer specific values.
    !       subroutine trace1 is called from start when istart = 2, and provides
    !                a way to do some initialization, that has to be done only
    !                at the beginning of a run.
    !       subroutine trace_after_read is called when new meteo comes available.
    !       subroutine source1 is called every nsrce seconds and provides
    !                the source/sink calculation.
    !       subroutine source2 is called every nsrce seconds and provides
    !                boundary conditions.
    !       subroutine trace_end is called at the end, and deallocates variables
    !                and provides budget output.
    !       in zoom mode, recursive calling of the children is performed
    !
    !-----------------------------------------------------------------------

    ! --- modules ------------------------------

    use dims,       only : nregions
    use chem_param, only : chem_data
    use GO,         only : gol, goErr, goPr


    implicit none

    ! --- in/out -----------------------------

    private

    public :: Sources_Sinks_Init, Sources_Sinks_Done
    public :: trace0
    public :: trace1
    public :: trace_after_read
    public :: source1
    public :: source2
    public :: trace_end
    !  public :: chem_dat

    ! --- const ------------------------------

    character(len=*), parameter     ::  mname = 'module sources_sinks'

    ! --- var --------------------------------

    !  type(chem_data), dimension(nregions), target  :: chem_dat    ! tracers

    ! diffusion files:
    logical                         ::  with_diffusion_files
    character(len=200)              ::  diffusion_dir

    ! timers
    integer     ::  itim_trace0, itim_trace1
    integer     ::  itim_trace_after_read
    integer     ::  itim_calc_kzz
    integer     ::  itim_read_diffusion
    integer     ::  itim_write_diffusion
    integer     ::  itim_read_surface
!    integer     ::  itim_dry_deposition


contains


    ! ============================================================================


    subroutine Sources_Sinks_Init( status )

        use GO, only : GO_Timer_Def
        use GO, only : ReadRc
        use global_data, only : rcF

        ! --- in/out -------------------------------

        integer, intent(out)              ::  status

        ! --- const ----------------------------

        character(len=*), parameter  ::  rname = mname//'/Sources_Sinks_Init'

        ! --- begin --------------------------------

        ! define timers:
        call GO_Timer_Def( itim_trace0          , 'trace0', status )
        IF_NOTOK_RETURN(status=1)
        call GO_Timer_Def( itim_trace1          , 'trace1', status )
        IF_NOTOK_RETURN(status=1)
        call GO_Timer_Def( itim_trace_after_read, 'trace_after_read', status )
        IF_NOTOK_RETURN(status=1)
        call GO_Timer_Def( itim_calc_kzz        , 'calc Kzz', status )
        IF_NOTOK_RETURN(status=1)
        call GO_Timer_Def( itim_read_diffusion  , 'read diffusion', status )
        IF_NOTOK_RETURN(status=1)
        call GO_Timer_Def( itim_write_diffusion , 'write diffusion', status )
        IF_NOTOK_RETURN(status=1)
        call GO_Timer_Def( itim_read_surface    , 'read surface file', status )
        IF_NOTOK_RETURN(status=1)
!        call GO_Timer_Def( itim_dry_deposition  , 'dry deposition', status )
!        IF_NOTOK_RETURN(status=1)

        ! read previously stored diffusion fields ?
        call ReadRc( rcF, 'diffusion.files', with_diffusion_files, status )
        IF_NOTOK_RETURN(status=1)
        ! directory for temporary diffusion files:
        call ReadRc(rcF, 'diffusion.dir', diffusion_dir, status)
        IF_NOTOK_RETURN(status=1)

        ! ok
        status = 0

    end subroutine Sources_Sinks_Init


    ! ***


    subroutine Sources_Sinks_Done( status )

        ! --- in/out -------------------------------

        integer, intent(out)              ::  status

        ! --- const ----------------------------

        character(len=*), parameter  ::  rname = mname//'/Sources_Sinks_Done'

        ! --- begin --------------------------------

        ! ok
        status = 0

    end subroutine Sources_Sinks_Done


    !=====================================================================================================
    !=====================================================================================================


    subroutine trace0( status )
        !-----------------------------------------------------------------------
        !
        !       trace0
        !
        !
        !       purpose
        !       -------
        !       initialise data needed for chemistry,
        !       e.g. read emissions and boundary conditions
        !       routine is calculated at start and at beginning each month...
        !
        !       interface
        !       ---------
        !       call trace0
        !
        !       method
        !       ------
        !       subroutine trace0 is called from module initexit, and provides a way
        !                to input tracer specific values.
        !
        !       external
        !       --------
        !           calc_sm
        !           ini_zoneg
        !           diagbudg
        !
        !       reference
        !       ---------
        !       see above
        !---------------------------------------------------------------------

        use dims,          only : idate, dxy11, nlat180, newsrun
        !    use dims,          only : sec_day,sec_month,sec_year, mlen
        use dims,          only : newsrun
        use dims,          only : revert
        use geometry,      only : calc_dxy
!#ifdef with_budgets
        use budget_global, only : diagbudg, ini_zoneg
        use budget_global, only : apply_budget_global
!#endif
        use GO           , only : GO_Timer_Start, GO_Timer_End
        use GO,            only : ReadRc
        use global_data,   only : rcF
        use toolbox,       only : escape_tm
#ifndef without_chemistry
        use chemistry,     only : chemistry_reset
#endif


#ifdef MPI
        use mpi_const,only : myid,lmloc
#endif

        implicit none

        !__IO___________________________________________________________________

        integer, intent(out)   :: status

        !__LOCAL_VARIABLES______________________________________________________

        integer                :: region

        !__CONST________________________________________________________________


        character(len=*), parameter      :: rname = mname//'/trace0'

        !__START_SUBROUTINE______________________________________________________

        call GO_Timer_Start( itim_trace0, status )
        IF_NOTOK_RETURN(status=1)

        !=======================
        ! general
        !=======================

        !    print * , 'trace0: newmonth ', newmonth
        !    print * , 'trace0: start month ', idate(2)

        ! calculate some conversion factors related to time...
        !    call calc_sm(mlen,sec_day,sec_month,sec_year)

        !=======================
        ! budget
        !=======================

!#ifdef with_budgets
        if ( newsrun ) then

            call ReadRc(rcF, 'budget.global', apply_budget_global, status)
            IF_NOTOK_RETURN(status=1)

            if ( apply_budget_global ) then

                ! the global budget
                call ini_zoneg( status )
                IF_NOTOK_RETURN(status=1)

                do region = 1, nregions
                    call diagbudg(region,1)      ! initialize budget files global
                end do

            end if

        end if
!#endif

        !=======================
        ! surface fields
        !=======================

        !    PB now called from initexit
        !    ! fields for surface processes (1x1 --> coarsened)
        !    if ( newsrun ) call declare_surface_fields

        !=======================
        ! emissions
        ! JFM: this is now called from initexit: start_TM5
        !  because it depends on run_mode and iteration whether this has to be done.
        !=======================
        !    if ( newsrun ) then
        !       call emission_init( status )
        !       if ( status /= 0 ) call escape_tm('trace0: reading emissions failed')
        !    end if

#ifndef without_chemistry
        !=======================
        ! chemistry (OH sink)
        !=======================
        call chemistry_reset( status )
        if ( status /= 0 ) call escape_tm('trace0: initializing chemistry failed')
#endif

        !    print * , 'trace0: end month ', idate(2)

        call GO_Timer_End( itim_trace0, status )
        IF_NOTOK_RETURN(status=1)

        ! ok
        status = 0

    end subroutine trace0


    !=====================================================================================================
    !=====================================================================================================

    subroutine trace1( status )
        !-----------------------------------------------------------------------
        !
        !       purpose
        !       -------
        !       this subroutine determines the initial values for tracer mass and
        !       and its slopes.  it is called from input when istart = 2.
        !
        !       interface
        !       ---------
        !       call trace1
        !
        !       method
        !       ------
        !
        !       reference
        !       ---------
        !       see above
        !
        !-----------------------------------------------------------------------

        use GO         , only : GO_Timer_Start, GO_Timer_End, ReadRc
        use dims,        only : im, jm, lm, adv_scheme, region_name, idate
        use toolbox,     only : print_totalmass
        use global_data, only : mass_dat, rcf
        use zoom_tools,  only : update_parent
        use chem_param,  only : fscale, ntracet, ntrace, ntrace_chem, names
        use ParTools,    only : ntracetloc,ntracet_ar,myid
        use meteodata,   only : m_dat
        use file_netcdf

        implicit none

        !__IO___________________________________________________________________

        integer, intent(out)     :: status

        !__LOCAL_VARIABLES______________________________________________________

        character(len=*), parameter       :: rname = mname//'/trace1'
        real,dimension(:,:,:,:),pointer   :: rm, rxm, rym, rzm
        !    real,dimension(:,:,:,:),pointer   :: rmc
        real,dimension(:,:,:),  pointer   :: m
        real, allocatable                 :: mix_ini_array(:,:,:,:,:)
        integer                           :: region
        integer                           :: n,nn
        real                              :: mix_ini
        logical                           :: iniconc_from_file
        character(len=512)                :: iniconc_file_name
        integer                           :: nc_id, grp_id
        integer                           :: itrac

        !__START_SUBROUTINE______________________________________________________

        call GO_Timer_Start( itim_trace1, status )
        IF_NOTOK_RETURN(status=1)

        call ReadRc(rcF, 'start.2.iniconc_from_file', iniconc_from_file, status)
        IF_NOTOK_RETURN(status=1)

        itrac = -1
        do region=1,nregions

            m => m_dat(region)%data
            rm => mass_dat(region)%rm_t
            rxm => mass_dat(region)%rxm_t
            rym => mass_dat(region)%rym_t
            rzm => mass_dat(region)%rzm_t

            do n=1,ntracet
                if (iniconc_from_file) then
                    ! read initial concentration from a mmix file 
                    call ReadRc(rcF, 'start.2.iniconcfile', iniconc_file_name, status, 'none')
                    if (status .ne. 0) then
                        call ReadRc(rcF, 'start.2.iniconcfile.'//trim(names(n)), iniconc_file_name, status)
                    endif
                    write(*,'(a,a)') 'Reading initial mixing ratio of '//trim(names(n))//' from ', trim(adjustl(iniconc_file_name))
                    nc_id = nc_open(trim(adjustl(iniconc_file_name)), 'r')
                    ! get index of tracer n in file:
                    itrac = nc_get_attr(nc_id, 'index_'//trim(names(n)))
                    grp_id = nc_get_group(nc_id, region_name(region))
                    mix_ini_array = nc_read_var(grp_id, 'mix')
                    call nc_close(nc_id)
                    write(*,'(a,a)') 'Initial mixing ratio read in from ', trim(adjustl(iniconc_file_name))
                    rm(1:im(region),1:jm(region),1:lm(region),n) = mix_ini_array(1:im(region),1:jm(region),1:lm(region),idate(4)/8+1,itrac)*m(1:im(region),1:jm(region),1:lm(region))/fscale(n)
                else
                    ! read uniform initial concentration from rc file
                    call ReadRc(rcF, 'start.2.iniconc.'//trim(names(n)), mix_ini, status)
                    rm(1:im(region),1:jm(region),1:lm(region),n) = mix_ini * m(1:im(region),1:jm(region),1:lm(region)) / fscale(n)
                end if
                if ( adv_scheme == 'slope' ) then
                    rxm(:,:,:,n) = 0.0
                    rym(:,:,:,n) = 0.0
                    rzm(:,:,:,n) = 0.0
                end if
                if (allocated(mix_ini_array)) deallocate(mix_ini_array)
            end do ! tracer

            nullify(m)
            nullify(rm)
            nullify(rxm)
            nullify(rym)
            nullify(rzm)

        end do ! region

        do region = nregions,2,-1
            call update_parent(region)
        end do
        call print_totalmass(1)

        call GO_Timer_End( itim_trace1, status )
        IF_NOTOK_RETURN(status=1)

    end subroutine trace1

    !=====================================================================================================
    !=====================================================================================================

    subroutine trace_after_read

        !
        ! Calculating vertical diffusion after 3-hourly read of data
        ! When available, dkg is read from file
        !

        ! --- modules ------------------------------

        use GO                     , only : GO_Timer_Start, GO_Timer_End
        use diffusion,               only : calc_kzz
        use surface,                 only : read_surface_file
        use toolbox,                 only : escape_tm
!#ifndef without_dry_deposition
!        use dry_deposition,          only : dd_surface_fields
!#endif
        use Emission_fwd,            only : Emission_fwd_After_Read



        ! --- in/out ----------------------------------------------

        ! --- const -----------------------------------------------

        character(len=*), parameter       :: rname = mname//'/trace_after_read'

        ! --- local -----------------------------------------------

        integer                          :: region, status

        ! --- begin -----------------------------------------------

        call GO_Timer_Start( itim_trace_after_read, status )
        IF_NOTOK_RETURN(status=1)

        ! with files ?
        if ( with_diffusion_files ) then

            call read_diffusion( status )
            if ( status > 0 ) then
                ! error reading
                TRACEBACK; status=1; return
            else if ( status < 0 ) then
                ! dkg file could not be found --> calculate
                call GO_Timer_Start( itim_calc_kzz, status )
                IF_NOTOK_RETURN(status=1)
                do region = 1, nregions
                    call calc_kzz(region, status)
                enddo
                call GO_Timer_End( itim_calc_kzz, status )
                IF_NOTOK_RETURN(status=1)

                ! write to file
                call write_diffusion( status )
                IF_NOTOK_RETURN(status=1)
            end if

        else

            ! compute kzz fields:
            call GO_Timer_Start( itim_calc_kzz, status )
            IF_NOTOK_RETURN(status=1)
            do region = 1, nregions
                call calc_kzz(region, status)
            enddo
            call GO_Timer_End( itim_calc_kzz, status )
            IF_NOTOK_RETURN(status=1)

        end if

        call GO_Timer_Start( itim_read_surface, status )
        IF_NOTOK_RETURN(status=1)
        call read_surface_file
        call GO_Timer_End( itim_read_surface, status )
        IF_NOTOK_RETURN(status=1)

!#ifndef without_dry_deposition
!        call GO_Timer_Start( itim_dry_deposition, status )
!        IF_NOTOK_RETURN(status=1)

!        call dd_surface_fields ( status )
!        IF_NOTOK_RETURN(status=1)

!        call GO_Timer_End( itim_dry_deposition, status )
!        IF_NOTOK_RETURN(status=1)
!#endif

        call emission_fwd_after_read( status )
        IF_NOTOK_RETURN(status=1)

        call GO_Timer_End( itim_trace_after_read, status )
        IF_NOTOK_RETURN(status=1)

        ! ok
        status = 0

    end subroutine trace_after_read

    !=====================================================================================================
    !=====================================================================================================


    !---------------------------------------------------------------------
    !
    !       source1
    !
    !
    !       purpose
    !       -------
    !       this subroutine changes the tracer mass and its slopes
    !       by chemical sources
    !
    !       interface
    !       ---------
    !       call source1
    !
    !       method
    !       ------
    !
    !
    !
    !       reference
    !       --------
    !       see above
    !
    !---------------------------------------------------------------------

    subroutine source1(region, tr, status)
        use go,             only : TDate
        use emission,       only : Emission_Fwd_Apply
!#ifndef without_dry_deposition
!        use dry_deposition, only : Dry_Deposition_Apply
!#endif

        !__IO___________________________________________________________________

        integer, intent(in)        :: region
        integer, intent(out)       :: status
        type(tdate), intent(in)    :: tr(2)

        !__CONST________________________________________________________________

        character(len=*), parameter   ::  rname = mname//'/source1'

        !__LOCAL_VARIABLES______________________________________________________
        ! SB Debug
        !    real, pointer    ::  rm(:,:,:,:)
        !    integer          ::  tracer_to_check = 1
        !    real             ::  tracer_sum, prev_sum

        !__START_SUBROUTINE______________________________________________________


        call Emission_Fwd_Apply( region, status )
        IF_NOTOK_RETURN(status=1)

        ! SB Debug
        !    tracer_sum = sum(rm(isr(region):ier(region), jsr(region):jer(region), 1:lm(region), tracer_to_check))
        !    write(*,'(a, " debug :: after EFA on region ", i1, " tracer mass = ", e23.15, ", change = ", e23.15)') rname, region, tracer_sum, tracer_sum-prev_sum
        !    prev_sum = tracer_sum

!#ifndef without_dry_deposition
!        call Dry_Deposition_Apply( region, status )
!        IF_NOTOK_RETURN(status=1)

        ! SB Debug
        !    tracer_sum = sum(rm(isr(region):ier(region), jsr(region):jer(region), 1:lm(region), tracer_to_check))
        !    write(*,'(a, " debug :: after DDA on region ", i1, " tracer mass = ", e23.15, ", change = ", e23.15)') rname, region, tracer_sum, tracer_sum-prev_sum
!#endif

        ! ok:
        status = 0

    end subroutine source1

    !=====================================================================================================
    !=====================================================================================================

    subroutine source2(region)
        ! ---------------------------------------------------------------------
        !
        !       source2
        !
        !
        !       purpose
        !       -------
        !       apply boundary conditions to selected tracers
        !
        !       interface
        !       ---------
        !       call source2
        !
        !       method
        !       ------
        !
        !
        !       external
        !       --------
        !       none
        !
        !       reference
        !       --------
        !       see above
        !
        !
        !---------------------------------------------------------------------

        implicit none

        !__IO___________________________________________________________________

        integer, intent(in)        :: region

        !__LOCAL_VARIABLES______________________________________________________

        !__START_SUBROUTINE______________________________________________________



    end subroutine source2

    !=====================================================================================================
    !=====================================================================================================

    subroutine trace_end(msg, file_name)
        !
        ! deallocate the memory and do everything needed to finalise chemistry
        !
        use dims,          only : region_name, im, jm, lm
        use chem_param,    only : ntracet, ntrace_chem, names
        use global_data,   only : mass_dat
        use io_hdf,        only : io_write, DFACC_WRITE
#ifdef with_budgets
        use budget_global, only : diagbudg
        use budget_global, only : init_mass, apply_budget_global
        use budget_global, only : sum_chemistry, sum_update
        use budget_global, only : sum_sink_oh, sum_sink_cl, sum_sink_o1d, sum_sink_soil
        use budget_global, only : sum_advection, sum_deposition, sum_stratosphere
        use budget_global, only : sum_emission
#endif

        use emission,      only : emission_done
        !    use emission,      only : sum_emission
#ifndef without_chemistry
        use chemistry,     only : chemistry_done
#endif

#ifdef MPI
        use mpi_const, only : my_real, mpi_sum, com_lev, root_t, myid
        use mpi_const, only : ntracetloc, lmloc, tracer_active, ierr, root_k
        use mpi_comm,  only : check_domain
        use mpi_comm,  only : gather_tracer_k, barrier, stopmpi
#endif

        implicit none

        ! input
        character(len=*),intent(in) :: file_name
        character(len=*),intent(in) :: msg

        character(len=*), parameter :: rname = mname//'/trace_end'

        ! local
        character(len=256)       :: frmt
        integer                  :: region, n, ind, io, imr, jmr, lmr
        integer                  :: sfstart, sfend, itr
        real                     :: mass(ntracet)
        integer                  :: status
        !    real,dimension(:,:,:,:), pointer      :: rmc
        !    real,dimension(:,:,:,:), allocatable  :: fieldglob4d

        ! start

        !AJS: save files already written >>>
        !    ! first output of the chemical fields:
        !    if (ntrace_chem>0) then
        !       do region = 1,nregions
!#ifdef MPI
        !          if ( myid == root_k ) then
!#endif
        !             ind = len_trim(file_name)
        !             io = sfstart(file_name(1:ind)//'_'//region_name(region)//'.hdf',DFACC_WRITE)
        !             print *, 'io unit',io, ' on file ',file_name(1:ind)//region_name(region)
!#ifdef MPI
        !          end if
!#endif
        !          imr = im(region)
        !          jmr = jm(region)
        !          lmr = lm(region)
        !          ! allocate global array on all PEs
        !!          allocate(fieldglob4d(imr,jmr,lmr,ntrace_chem))
        !!          rmc => chem_dat(region)%rm_k
        !
!#ifdef MPI
        !!          call gather_tracer_k(fieldglob4d,imr,jmr,lmr,0,0,0,ntrace_chem,rmc,.false.)
        !          if ( myid == root_k ) then
!#else
        !!             fieldglob4d(:,:,:,1:ntrace_chem) = &
        !!                  rmc(:,:,:,ntracet+1:ntracet+ntrace_chem)
!#endif
        !!             call io_write(io,imr,'LON'//region_name(region),&
        !!                  jmr,'LAT'//region_name(region), &
        !!                  lmr,'HYBRID',ntrace_chem,'NTRACE_CHEM',fieldglob4d,'rmc')
        !             print *, 'trace_end: sfend returns:', sfend(io)
!#ifdef MPI
        !          end if
        !          call barrier
!#endif
        !!          nullify(rmc)
        !!          deallocate(fieldglob4d)
        !
        !       end do
        !    endif
        !<<<

#ifdef with_budgets
        if (apply_budget_global) then
            do region =1,nregions

!                call diagbudg(region,3)    !add depdry
                call diagbudg(region,2)    !write output, free memory...

#ifdef MPI
                if ( myid == root_t ) then
#endif
                    do itr = 1, ntracet
                        mass(itr) = sum(mass_dat(region)%rm_t(1:im(region),1:jm(region),1:lm(region),itr))
                    end do

                    write(*,*) '--------------------------------------------------------'
                    write(*,'("Budget of tracers in region ", a, " (Tg)")') trim(region_name(region))
                    write(frmt, '(a,i1,"a20)")') "(a17,", ntracet
                    write(*,frmt) "Tracer   : ", names(1:ntracet)
                    write(*,*) '--------------------------------------------------------'

                    write(frmt, '(a,i1,"es20.5)")') "(a17,", ntracet

                    write(*,frmt) "Initial mass   : ", init_mass(region,:)
                    write(*,frmt) "emitted   : ", sum_emission(region,:)
                    write(*,frmt) "chemistry   : ", sum_chemistry(region,:)
                    write(*,frmt) "update_p   : ", sum_update(region,:)
                    write(*,frmt) "advection   : ", sum_advection(region,:)
                    write(*,frmt) "deposition   : ", sum_deposition(region,:)
                    write(*,frmt) "stratosphere   : ", sum_stratosphere(region,:)
                    write(*,frmt) "OH   : ", sum_sink_oh(region,:)
                    write(*,frmt) "Cl   : ", sum_sink_cl(region,:)
                    write(*,frmt) "O1D   : ", sum_sink_o1d(region,:)
                    write(*,frmt) "Soil   : ", sum_sink_soil(region,:)
                    write(*,frmt) "Final mass   : ", mass
                    write(*,frmt) "Budget error : ", init_mass(region,:)  + sum_emission(region,:) + sum_advection(region,:) + sum_chemistry(region,:) + sum_update(region,:) + sum_deposition(region,:) + sum_stratosphere(region,:) - mass

                    write(*,*) '--------------------------------------------------------'
#ifdef MPI
                end if ! myid == root_t
#endif
            end do ! region
        endif   ! apply_budget_global
#endif

!#ifndef without_chemistry
!        call chemistry_done(status)
!#endif

        !  contains

        !    !=====================================================================================================

        !    subroutine get_format(mm,frmt)
        !      implicit none
        !      real,intent(in) :: mm
        !      character(len=*),intent(out) :: frmt
        !      integer :: is

        !      if(mm > 0) then
        !         is = int(alog10(mm))
        !      else
        !         is = 0
        !      endif

        !      select case ( is )
        !      case ( 1:10 )
        !         write(frmt,'(a9,i1,a1)') '(a30,f14.',10-is,')'
        !      case default
        !         frmt =  '(a30,1pe12.5)'
        !      end select

        !    end subroutine get_format

        !=====================================================================================================
    end subroutine trace_end

    !=====================================================================================================
    !=====================================================================================================

    subroutine read_diffusion( status )

        !
        ! Read vertical diffusion from file and store in conv_dat%dkg
        !
        ! Output:
        !  o status      0 = ok
        !               -1 = file not available for at least one region
        !                1 = read error
        !

        ! --- modules ------------------------------

        use GO                     , only : GO_Timer_Start, GO_Timer_End
        use GO                     , only : pathsep
        use dims,                    only : itau, revert, region_name
        use global_data,             only : conv_dat
        use datetime,                only : tau2date
        use file_hdf,                only : Init, ReadData, Done, THdfFile, TSds

        ! --- in/out ----------------------------------------------

        integer, intent(out)             :: status

        ! --- const -----------------------------------------------

        character(len=*), parameter      :: rname = mname//', read_diffusion'

        ! --- local -----------------------------------------------

        character(len=200)               :: fname
        integer                          :: region
        integer, dimension(6)            :: idater
        logical                          :: exist
        type(THdfFile)                   :: hdf
        type(TSds)                       :: sds

        ! --- begin -----------------------------------------------

        ! start timing:
        call GO_Timer_Start( itim_read_diffusion, status )
        IF_NOTOK_RETURN(status=1)

        if ( revert == 1 ) then
            call tau2date( itau, idater )
        else
            ! read field from 3 hours before
            call tau2date( itau - 3600*3, idater )
        end if

        do region = 1, nregions

            ! Create file name
            write(fname,'(2a,i4.4,a1,i2.2,a1,3a,i4,5i2.2,a)') &
                trim(diffusion_dir), pathsep, idater(1), pathsep, idater(2), pathsep, 'dkg_', &
                trim(region_name(region)), '_', idater, '.hdf'

            inquire( file=trim(fname), exist=exist )

            if ( .not. exist ) then
                write (gol,'(a,": dkg file not found for region",i2)') rname, region; call goPr
                write (gol,'(a,":   ",a)') rname, trim(fname); call goPr
                call GO_Timer_End( itim_read_diffusion, status )
                IF_NOTOK_RETURN(status=1)
                status = -1; return
            end if

            ! info ...
            !write(*,'(a,": reading ", a)') rname, trim(fname)

            ! Open file
            call Init( hdf, fname, 'read', status )
            IF_NOTOK_RETURN(status=1)

            ! Read dkg
            call Init( sds, hdf, 'dkg', status )
            IF_NOTOK_RETURN(status=1)

            call ReadData( sds, conv_dat(region)%dkg, status )
            IF_NOTOK_RETURN(status=1)

            call Done( sds, status )
            IF_NOTOK_RETURN(status=1)

            ! Read blh
            call Init( sds, hdf, 'blh', status )
            IF_NOTOK_RETURN(status=1)

            call ReadData( sds, conv_dat(region)%blh, status )
            IF_NOTOK_RETURN(status=1)

            call Done( sds, status )
            IF_NOTOK_RETURN(status=1)

            ! Close file
            call Done( hdf, status )
            IF_NOTOK_RETURN(status=1)

        end do

        ! end timing:
        call GO_Timer_End( itim_read_diffusion, status )
        IF_NOTOK_RETURN(status=1)

        ! ok
        status = 0

    end subroutine read_diffusion

    !=====================================================================================================
    !=====================================================================================================

    subroutine write_diffusion( status )

        !
        ! Write vertical diffusion to files (for all regions)
        !
        ! Output:
        !  o status      0 = ok, else not ok
        !

        ! --- modules ------------------------------

        use GO                     , only : GO_Timer_Start, GO_Timer_End
        use GO                     , only : pathsep
        use dims,                    only : itau, revert, region_name
        use global_data,             only : conv_dat
        use datetime,                only : tau2date
        use file_hdf,                only : Init, WriteData, Done, THdfFile, TSds
        use misctools,               only : check_dir

        ! --- in/out ----------------------------------------------

        integer, intent(out)             :: status

        ! --- const -----------------------------------------------

        character(len=*), parameter      :: rname = mname//', write_diffusion'

        ! --- local -----------------------------------------------

        character(len=200)               :: fname
        integer                          :: region
        integer, dimension(6)            :: idater
        type(THdfFile)                   :: hdf
        type(TSds)                       :: sds

        ! --- begin -----------------------------------------------

        ! start timing:
        call GO_Timer_Start( itim_write_diffusion, status )
        IF_NOTOK_RETURN(status=1)

        if ( revert == 1 ) then
            call tau2date( itau, idater )
        else
            ! read field from 3 hours before
            call tau2date( itau - 3600*3, idater )
        end if

        do region = 1, nregions

            ! Create file name
            write(fname,'(2a,i4.4,a1,i2.2,a1,3a,i4,5i2.2,a)') &
                trim(diffusion_dir), pathsep, idater(1), pathsep, idater(2), pathsep, 'dkg_', &
                trim(region_name(region)), '_', idater, '.hdf'
            !       write(fname,'(5a,i4,5i2.2,a)') &
            !            trim(diffusion_dir), pathsep, 'dkg_', &
            !            trim(region_name(region)), '_', idater, '.hdf'

            ! info ...
            write (gol,'(a,": creating ", a)') rname, trim(fname); call goPr
            call check_dir(fname)

            ! Create file
            call Init( hdf, fname, 'create', status )
            IF_NOTOK_RETURN(status=1)

            ! Write dkg
            call Init( sds, hdf, 'dkg', shape(conv_dat(region)%dkg), 'real(8)', status )
            IF_NOTOK_RETURN(status=1)

            call WriteData( sds, conv_dat(region)%dkg, status )
            IF_NOTOK_RETURN(status=1)

            call Done( sds, status )
            IF_NOTOK_RETURN(status=1)


            ! Write blh
            call Init( sds, hdf, 'blh', shape(conv_dat(region)%blh), 'real(8)', status )
            IF_NOTOK_RETURN(status=1)

            call WriteData( sds, conv_dat(region)%blh, status )
            IF_NOTOK_RETURN(status=1)

            call Done( sds, status )
            IF_NOTOK_RETURN(status=1)

            ! Close file
            call Done( hdf, status )
            IF_NOTOK_RETURN(status=1)

        end do

        ! end timing:
        call GO_Timer_End( itim_write_diffusion, status )
        IF_NOTOK_RETURN(status=1)

        status = 0

    end subroutine write_diffusion

    !=====================================================================================================
    !=====================================================================================================

end module sources_sinks

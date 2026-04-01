!### macro's ###################################################################
!
#define TRACEBACK write (gol,'("in ",a," (",a,", line",i5,")")') rname, __FILE__, __LINE__; call goErr
#define IF_NOTOK_RETURN(action) if (status/=0) then; TRACEBACK; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; TRACEBACK; action; return; end if
#include "tm5.inc"
!
!###############################################################################
!
! CH4 and CH4 isotopes chemistry
!
module chemistry

    use go,                       only : gol, goerr, readrc
    use chem_param
    use global_data,              only : rcf
    use dims,                     only : idate, nregions, region_name
    use tm5_geometry,             only : lli
    use dims,                     only : im, jm, lm
    use file_netcdf

    implicit none

    ! --- in/out -----------------------------
    private

    public :: Chemistry_Init
    public :: chemistry_step
    public :: Chemistry_Done
    public :: chemistry_apply
    public :: chemistry_reset
    public :: read_chemistry_fields

    ! --- const ------------------------------
    character(len=*), parameter        :: mname = 'module chemistry'

    ! --- var --------------------------------

    ! CH4 loss
    type(d3_struct), dimension(nregions)  :: l_ch4_oh, l_ch4_cl, l_ch4_o1d, l_ch4_oh_strat, is_strat, l_ch4_soil
    integer                               :: ch4_oh_choice, ch4_oh_strat_choice
    integer                               :: ch4_cl_choice, ch4_o1d_choice
    logical                               :: chemistry_apply, save_chem
    character(len=200)                    :: chemistry_inputdir
    real                                  :: oh_scale, cl_scale, o1d_scale, oh_strat_scale, soil_sink_scale

    contains
    subroutine Chemistry_Init(status)
        use toolbox,               only : zfarr

        ! --- in/out ----------------------------------------------
        integer, intent(inout)             :: status

        ! --- const ------------------------------
        character(len=*), parameter      :: rname = mname//',chemistry_init'

        !--- local ------------------------------------------------
        integer             :: imr, jmr, lmr
        integer             :: kk, itemp, region
        real                :: ztrec

        !--- begin ------------------------------------------------

        ! Get information from rcfile
        call readrc(rcf, 'my.chemistry.inputdir', chemistry_inputdir, status)

        ! get which fields to use from rc file
        call readrc(rcf, 'chemistry.oh.choice', ch4_oh_choice, status)
        call readrc(rcf, 'chemistry.cl.choice', ch4_cl_choice, status)
        call readrc(rcf, 'chemistry.o1d.choice', ch4_o1d_choice, status)
        call readrc(rcf, 'chemistry.oh.strat.choice', ch4_oh_strat_choice, status)

        ! read kies
        call readrc(rcf, 'chemistry.kie.soil', kie_13ch4_soil, status)
        call readrc(rcf, 'chemistry.kie.oh', kie_13ch4_oh, status)
        call readrc(rcf, 'chemistry.kie.cl', kie_13ch4_cl, status)
        call readrc(rcf, 'chemistry.kie.o1d', kie_13ch4_o1d, status)

        ! initialize reaction rate CH4+OH, CH4+Cl, CH4+O(1D)
        do kk = 1,ntemp
            itemp = kk+ntlow
            ztrec = 1./real(itemp)
            rrates(kch4oh,kk) = zfarr( 2.45e-12, -1775., ztrec )
            rrates(kch4cl,kk) = zfarr( 7.3e-12, -1280., ztrec )
            rrates(kch4o1d,kk) = zfarr( 1.5e-10, 0., ztrec )
        enddo

        ! get scaling factors:
        call ReadRc(rcF, 'chemistry.oh.strat.scale', OH_strat_scale, status, 1.)
        call ReadRc(rcF, 'chemistry.oh.scale', OH_scale, status, 1.)
        call ReadRc(rcF, 'chemistry.cl.scale', Cl_scale, status, 1.)
        call ReadRc(rcF, 'chemistry.o1d.scale', O1D_scale, status, 1.)
        call readrc(rcf, 'soil_sink.scale', soil_sink_scale, status, 1.)

        ! initialize loss rate fields:
        do region = 1, nregions
            imr = im(region)
            jmr = jm(region)
            lmr = lm(region)
            allocate(L_CH4_OH(region)%d3(imr,jmr,lmr))
            allocate(l_ch4_oh_strat(region)%d3(imr,jmr,lmr))
            allocate(L_CH4_Cl(region)%d3(imr,jmr,lmr))
            allocate(L_CH4_O1D(region)%d3(imr,jmr,lmr))
            allocate(is_strat(region)%d3(imr,jmr,lmr))
            allocate(l_ch4_soil(region)%d3(imr, jmr, lmr))
        enddo

        ! Do we save the chemistry for future runs (adjoint?)
        call readrc(rcf, 'chemistry.save', save_chem, status)

    end subroutine chemistry_init


    subroutine Chemistry_reset(status)
        ! This is the part of the former chemistry_init module, which was called monthly. Now chemistry_init contains only what needs to be done at the very beginning of the simulation, and this chemistry_reset routine contains what needs to be done every month (reading in new oh fields, etc.)

        use dims,                  only : at, bt
        use toolbox,               only : zfarr
        use user_output_chemistry, only : chemistry_savedir
        use meteodata,             only : pclim_dat
        use import_chemistry_fields

        ! --- in/out ----------------------------------------------
        integer, intent(inout)             :: status

        ! --- const ------------------------------
        character(len=*), parameter      :: rname = mname//',chemistry_reset'

        !--- local ------------------------------------------------
        integer             :: ilon, ilat, ilev
        character(len=200)  :: filename_out
        integer             :: region
        logical             :: file_exists
        integer             :: ncf, ncg
        real                :: lat, pres

        !--- begin ------------------------------------------------

        ! determine whether to import chemistry again to to reuse what was saved in previous run:
        write(filename_out, '(a, i4.4, a, i2.2, a)') 'chemistry_', idate(1), '-', idate(2), '.nc4'
        inquire(file=filename_out, exist=file_exists)
        if (file_exists) then
            ncf = nc_open(trim(filename_out), 'r')
            do region = 1, nregions
                ncg = nc_get_group(ncf, region_name(region))
                l_ch4_oh(region)%d3 = nc_read_var(ncg, 'l_ch4_oh')
                l_ch4_cl(region)%d3 = nc_read_var(ncg, 'l_ch4_cl')
                l_ch4_o1d(region)%d3 = nc_read_var(ncg, 'l_ch4_o1d')
                is_strat(region)%d3 = nc_read_var(ncg, 'is_strat')
                l_ch4_soil(region)%d3 = nc_read_var(ncg, 'l_ch4_soil')
            enddo
            call nc_close(ncf)
        else
            ! reset loss rate fields:
            do region = 1, nregions
                l_ch4_oh(region)%d3 = 0.
                l_ch4_oh_strat(region)%d3 = 0.
                l_ch4_cl(region)%d3 = 0.
                l_ch4_o1d(region)%d3 = 0.
                is_strat(region)%d3 = 0.
                l_ch4_soil(region)%d3 = 0.
            enddo

            ! Proceed depending on source of OH data
            call read_ch4_chemistry_oh(ch4_oh_choice, chemistry_inputdir, L_CH4_OH, status)
            call read_ch4_chemistry_oh_strat(ch4_oh_strat_choice, chemistry_inputdir, rrates(kch4oh,:),l_ch4_oh_strat, status)
            call read_ch4_chemistry_cl(ch4_cl_choice, chemistry_inputdir, rrates(kch4cl,:), L_CH4_Cl, status)
            call read_ch4_chemistry_o1d(ch4_o1d_choice, chemistry_inputdir, rrates(kch4o1d,:), L_CH4_O1D, status)
            call read_ch4_soil_sink(chemistry_inputdir, l_ch4_soil, status)
 
            ! Apply scaling factors:
            do region = 1, nregions
                l_ch4_oh(region)%d3 = l_ch4_oh(region)%d3*oh_scale
                l_ch4_oh_strat(region)%d3 = l_ch4_oh_strat(region)%d3*oh_strat_scale
                l_ch4_cl(region)%d3 = l_ch4_cl(region)%d3*cl_scale
                l_ch4_o1d(region)%d3 = l_ch4_o1d(region)%d3*o1d_scale
                l_ch4_soil(region)%d3 = l_ch4_soil(region)%d3*soil_sink_scale
            enddo

            ! Merge the chemistry fields
            do region = 1, nregions
                do ilev = 1, lm(region)
                    do ilat = 1, jm(region)
                        lat = lli(region)%lat(ilat)
                        do ilon = 1, im(region)
                            pres = 0.5*(at(ilev) + at(ilev+1) + pclim_dat(region)%data(ilon,ilat,1)*(bt(ilev)+bt(ilev+1)))
                            if (pres<(30000. - 21500*cos(lat))) then
                                l_ch4_oh(region)%d3(ilon,ilat,ilev) = l_ch4_oh_strat(region)%d3(ilon, ilat, ilev)
                                is_strat(region)%d3(ilon,ilat,ilev) = 1
                            endif
                        enddo
                    enddo
                enddo
            enddo

            ! save chemistry
            if (save_chem) then
                write(filename_out, '(a, i4.4, a, i2.2, a)') trim(chemistry_savedir)//'chemistry_', idate(1), '-', idate(2), '.nc4'
                ncf = nc_open(trim(filename_out), 'c')
                do region = 1, nregions
                    ncg = nc_create_group(ncf, region_name(region))
                    call nc_create_dim(ncg, 'im', im(region))
                    call nc_create_dim(ncg, 'jm', jm(region))
                    call nc_create_dim(ncg, 'lm', lm(region))
                    call nc_dump_var(ncg, 'l_ch4_oh', (/'im','jm','lm'/), l_ch4_oh(region)%d3)
                    call nc_dump_var(ncg, 'l_ch4_cl', (/'im','jm','lm'/), l_ch4_cl(region)%d3)
                    call nc_dump_var(ncg, 'l_ch4_o1d', (/'im','jm','lm'/), l_ch4_o1d(region)%d3)
                    call nc_dump_var(ncg, 'is_strat', (/'im','jm','lm'/), is_strat(region)%d3)
                enddo
                call nc_close(ncf)
            endif
        endif

    end subroutine chemistry_reset

    subroutine chemistry_step(region, tr, status)

        use go,            only : newdate, rtotal, tdate, operator(-)
        use dims,          only : isr, ier, jsr, jer, tref
        use global_data,   only : mass_dat, region_dat
        use meteodata,     only : temper_dat
        use budget_global, only : apply_budget_global, budget_time_profile
        use budget_global, only : sum_chemistry, sum_sink_oh, sum_sink_cl, sum_sink_o1d, sum_sink_soil
        use go,            only : time_profile_index

        ! --- in/out ---------------------------------------------
        integer, intent(in)     :: region
        integer, intent(out)    :: status
        type(tdate), intent(in) :: tr(2)

        ! --- const ----------------------------------------------
        character(len=*), parameter      :: rname = mname//'/Apply'

        ! --- local ----------------------------------------------
        integer     :: imr, jmr, lmr, is, ie, js, je
        integer     :: itemp, i_period, ilon, ilat, ilev
        real        :: dtime, skf, x_oh, x_cl, x_o1d, x_soil, kr_oh, kr_o1d, kr_cl, kr_soil
        real, dimension(:,:,:,:), pointer :: rm, rxm, rym, rzm
        real, dimension(:,:,:), pointer   :: T
        integer, dimension(:,:), pointer  :: zoomed
        real, dimension(2)                :: sum_chem_oh, sum_chem_o1d, sum_chem_cl, sum_chem_soil

        !--- begin ------------------------------------------------

        ! local grid:
        imr = im(region) ; jmr = jm(region) ; lmr = lm(region)
        is = isr(region) ; ie = ier(region)
        js = jsr(region) ; je = jer(region)

        ! Initializations/Shortcuts
        dtime = abs(rtotal(tr(2)-tr(1), 'sec'))

        rm => mass_dat(region)%rm_t
        rxm => mass_dat(region)%rxm_t
        rym => mass_dat(region)%rym_t
        rzm => mass_dat(region)%rzm_t
        T => temper_dat(region)%data
        zoomed => region_dat(region)%zoomed

        if (apply_budget_global) then
            ! get period index
            call time_profile_index(budget_time_profile,newdate(time6=idate), i_period, status)
            IF_NOTOK_RETURN(status=1)
            sum_chem_oh = 0
            sum_chem_soil = 0
            sum_chem_o1d = 0
            sum_chem_cl = 0
        endif
        
        ! main loop
        do ilev = 1, lmr
            do ilat = js, je
                do ilon = is, ie
#ifdef with_zoom
                    if ( zoomed(ilon,ilat) /= region ) cycle
#endif
                    itemp = nint(T(ilon,ilat,ilev) - real(ntlow))
                    ! CH4
                    kr_oh = rrates(kch4oh,itemp)*L_CH4_OH(region)%d3(ilon, ilat, ilev)*dtime
                    kr_cl = rrates(kch4cl,itemp)*L_CH4_Cl(region)%d3(ilon, ilat, ilev)*dtime
                    kr_o1d = rrates(kch4o1d,itemp)*L_CH4_O1D(region)%d3(ilon, ilat, ilev)*dtime
                    kr_soil = l_ch4_soil(region)%d3(ilon, ilat, ilev)*dtime
                    x_oh = rm(ilon,ilat,ilev,ich4)*kr_oh
                    x_cl = rm(ilon,ilat,ilev,ich4)*kr_cl
                    x_o1d = rm(ilon,ilat,ilev,ich4)*kr_o1d
                    x_soil = rm(ilon,ilat,ilev,ich4)*kr_soil
                    sum_chem_oh(1) = sum_chem_oh(1)-x_oh
                    sum_chem_cl(1) = sum_chem_cl(1)-x_cl
                    sum_chem_o1d(1) = sum_chem_o1d(1)-x_o1d
                    sum_chem_soil(1) = sum_chem_soil(1)-x_soil
                    ! scaling factor for reduction of slopes
                    skf = 1.-kr_oh-kr_cl-kr_o1d-kr_soil
                    rm(ilon,ilat,ilev,ich4) = rm(ilon,ilat,ilev,ich4) - x_oh-x_cl-x_o1d-x_soil
#ifdef slopes
                    rxm(ilon,ilat,ilev,ich4) = rxm(ilon,ilat,ilev,ich4) * skf
                    rym(ilon,ilat,ilev,ich4) = rym(ilon,ilat,ilev,ich4) * skf
                    rzm(ilon,ilat,ilev,ich4) = rzm(ilon,ilat,ilev,ich4) * skf
#endif

                    ! 13CH4
                    x_oh = rm(ilon,ilat,ilev,ic13ch4)*kr_oh/kie_13ch4_oh
                    x_cl = rm(ilon,ilat,ilev,ic13ch4)*kr_cl/kie_13ch4_cl
                    x_o1d = rm(ilon,ilat,ilev,ic13ch4)*kr_o1d/kie_13ch4_o1d
                    x_soil = rm(ilon,ilat,ilev,ic13ch4)*kr_soil/kie_13ch4_soil
                    sum_chem_oh(2) = sum_chem_oh(2)-x_oh
                    sum_chem_cl(2) = sum_chem_cl(2)-x_cl
                    sum_chem_o1d(2) = sum_chem_o1d(2)-x_o1d
                    sum_chem_soil(2) = sum_chem_soil(2)-x_soil
                    ! scaling factor for reduction of slopes
                    skf = 1.-kr_oh-kr_cl-kr_o1d-kr_soil
                    rm(ilon,ilat,ilev,ic13ch4) = rm(ilon,ilat,ilev,ic13ch4) - x_oh-x_cl-x_o1d-x_soil
#ifdef slopes
                    rxm(ilon,ilat,ilev,ic13ch4) = rxm(ilon,ilat,ilev,ic13ch4) * skf
                    rym(ilon,ilat,ilev,ic13ch4) = rym(ilon,ilat,ilev,ic13ch4) * skf
                    rzm(ilon,ilat,ilev,ic13ch4) = rzm(ilon,ilat,ilev,ic13ch4) * skf
#endif
                enddo
            enddo
        enddo

        ! update budgets
        if (apply_budget_global) then
            sum_chemistry(region,:) = sum_chemistry(region,:)+sum_chem_oh+sum_chem_cl+sum_chem_o1d+sum_chem_soil
            sum_sink_oh(region, :) = sum_sink_oh(region, :) + sum_chem_oh
            sum_sink_cl(region, :) = sum_sink_cl(region, :) + sum_chem_cl
            sum_sink_o1d(region, :) = sum_sink_o1d(region, :) + sum_chem_o1d
            sum_sink_soil(region, :) = sum_sink_soil(region, :) + sum_chem_soil
        endif

        ! write chemistry output

        nullify (zoomed, rm, rxm, rym, rzm, T)

        ! ok:
        status = 0
    end subroutine chemistry_step

    subroutine chemistry_done(status)
        !---------------------------------------------------------
        ! Deallocate chemistry arrays
        !---------------------------------------------------------
        character(len=*), parameter      :: rname = mname//', chemistry_done'
        integer                          :: region
        integer, intent(out)             :: status

        status=1
        do region = 1, nregions
            deallocate(L_CH4_OH(region)%d3, L_CH4_Cl(region)%d3, L_CH4_O1D(region)%d3, is_strat(region)%d3, l_ch4_soil(region)%d3, l_ch4_oh_strat(region)%d3)
        enddo
        status=0
    end subroutine chemistry_done

    subroutine read_chemistry_fields(x,status)
        ! subroutine is called daily by tracer.F90
        ! kept for compatibility
        ! in the future we can use it to make the ch4 chemistry daily
        integer, intent(in)  :: x
        integer, intent(out) :: status
        status = 0
    end subroutine read_chemistry_fields

end module chemistry

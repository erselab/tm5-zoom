!#### macro's ###################################################################
!
#define TRACEBACK write (gol,'("in ",a," (",a,", line",i5,")")') rname, __FILE__, __LINE__; call goErr
#define IF_NOTOK_RETURN(action) if (status/=0) then; TRACEBACK; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; TRACEBACK; action; return; end if
!
!###############################################################################
!
! CH4 chemistry
!
#include "tm5.inc"

module chemistry

  use chem_param,               only : d3_data, ntrace, emis_data, T_soil_sink, nreac
  use os_specs,                 only : SHORT_STR_LEN, MAX_FILENAME_LEN
  use go,                       only : gol, goErr, goPr
  use TM5_Geometry,             only : lli, levi

  implicit none

  ! --- in/out -----------------------------

  private

  public :: Chemistry_Init, Chemistry_Step, Chemistry_Done
  public :: read_chemistry_fields

  ! --- const ------------------------------

  character(len=*), parameter        :: mname = 'module chemistry'

  ! --- var --------------------------------
  ! It seems that during the adjoint run, mass_dat(region=3)%phlb_t is set to zero. This could be a bug,
  ! but right now I want to work around it instead of fixing it. So we will use a 'climatological phlb'.
  !type(d3_data), dimension(nregions), target    :: phlb_clim
  ! Array for holding OH number density in case where it's specified as mole fraction or something else
!  type(d3_data), dimension(nregions), target    :: OH_num_density

  type(T_soil_sink), allocatable, target :: soil_sink_map(:) ! dimension nregions
  character(len=SHORT_STR_LEN)           :: soil_sink_type
  real                                   :: soil_sink_rxn_rate
  real, allocatable, dimension(:)        :: oh_iav_scale
  logical                                :: oh_iav, apply_soil_sink

  ! timers:
  integer             ::  itim_chemistry

  ! Kinetic isotope effect
  real, dimension(nreac)    :: KIE_A, KIE_B ! KIE = A * exp(B/T)

contains

  subroutine read_chemistry_fields(mode, status)

    !---------------------------------------------------------
    ! This routine is called every newday, and in turn calls routines
    ! that read in relevant fields needed for chemistry. For example,
    ! for CO, this would read in the correct OH field, and the correct
    ! CH4 field for oxidation.
    !---------------------------------------------------------

    ! --- modules ------------------------------
    use dims,           only : itau, newday, newsrun, ndyn
    use read_OH_field,  only : read_CH4_loss_rate, write_CH4_loss_rate, oh_loss_from_file,cl_loss_from_file,od_loss_from_file
    use read_OH_field,  only : Import_OH_Spivakovsky
    use datetime,       only : tau2date
    !use read_OH_field          , only : CH4_OH_loss_rate
    !use read_OH_field          , only : CH4_Cl_loss_rate
    !use read_OH_field          , only : CH4_OD_loss_rate
    !use read_OH_field          , only : CH4_press
    !use read_OH_field          , only : Cl_TROP,pl_TROP

    ! --- in/out ----------------------------------------------
    integer, intent(out)             :: status
    integer, intent(in)              :: mode ! 1 for forward, -1 for adjoint

    ! --- const ------------------------------
    character(len=*), parameter      :: rname = mname//'/read_chemistry_fields'
    integer, dimension(6)            :: read_time

    !--- local ------------------------------------------------

    !--- begin ------------------------------------------------
    write(gol, '(a, ": entering")') rname ; call goPr

    ! Should we read new CH4 loss rates?
    if (newsrun) then
        call tau2date(itau + mode * ndyn/4, read_time)
        ! print *,'calling read ch4 loss',read_time(1),read_time(2),read_time(3)
        call read_CH4_loss_rate(read_time(1), read_time(2), read_time(3), status)
        IF_NOTOK_RETURN(status=1)
        ! print *,'calling read OH'
        call Import_OH_Spivakovsky(status)
        IF_NOTOK_RETURN(status=1)
    end if

    write(gol, '(a, ": done")') rname ; call goPr

  end subroutine read_chemistry_fields

  subroutine Chemistry_Init( status )

    !---------------------------------------------------------
    ! Initialize CH4 loss chemistry:
    !  o calculate reaction rate
    !  o read OH field
    !---------------------------------------------------------

    ! --- modules ------------------------------

    use GO,                 only : GO_Timer_Def, ReadRc, NewDate
    use global_data,        only : rcF
    use meteodata,          only : pclim_dat
    use dims,               only : at, bt, nregions, isr, jsr, ier, jer, lm, region_name
    use file_netcdf
    use read_OH_field,      only : OH_scale, apply_trop_cl_sink

    ! --- in/out ----------------------------------------------

    integer, intent(out)             :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'/Chemistry_Init'

    !--- local ------------------------------------------------

    integer                          :: k, itemp, l, is, ie, js, je, region, alloc_stat
    character(len=MAX_FILENAME_LEN)  :: input_dir, soil_sink_file, oh_iav_file
    character(len=SHORT_STR_LEN)     :: period_name, group_name
    integer                          :: fid, gid, p2_min, p2_max, p2, p1_max, p1, nlat, nlon
    real, allocatable                :: d3_temp(:,:,:), scale_temp(:)
    integer, allocatable             :: dummy_years(:)

    !--- begin ------------------------------------------------

    ! define timers:
    call GO_Timer_Def( itim_chemistry, 'chemistry', status )
    IF_NOTOK_RETURN(status=1)

    status = 0

    call ReadRc( rcF, 'oh.scale', OH_scale , status, default=1.0 )
    IF_ERROR_RETURN(status=1)

    ! Do we want interannually varying OH? Apply the IAV on top of the scale, not instead of.
    call ReadRc(rcF, 'oh.iav', oh_iav, status, default=.false.)
    IF_ERROR_RETURN(status=1)

    if (oh_iav) then
        call ReadRc(rcF, 'oh.iav.file', oh_iav_file, status)
        IF_NOTOK_RETURN(status=1)

        fid = nc_open(oh_iav_file, 'r', status)
        IF_NOTOK_RETURN(status=1)

        dummy_years = nc_read_var(fid, 'years', status)
        IF_NOTOK_RETURN(status=1)

        scale_temp = nc_read_var(fid, 'oh_scale', status)
        IF_NOTOK_RETURN(status=1)

        allocate(oh_iav_scale(minval(dummy_years):maxval(dummy_years)))
        oh_iav_scale = scale_temp

        deallocate(dummy_years, scale_temp)

    end if

    call ReadRc( rcF, 'cl.trop.sink.apply', apply_trop_cl_sink, status, default=.true.)
    IF_ERROR_RETURN(status=1)

    call ReadRc( rcF, 'ch4c13.loss.KIE.A', KIE_A, status )
    IF_NOTOK_RETURN(status=1)

    call ReadRc( rcF, 'ch4c13.loss.KIE.B', KIE_B, status )
    IF_NOTOK_RETURN(status=1)

    call ReadRc(rcF, 'ch4.soil.sink.apply', apply_soil_sink, status, default=.true.)
    IF_ERROR_RETURN(status=1)

    if (apply_soil_sink) then
        call ReadRc(rcF, 'ch4.soil_sink.type', soil_sink_type, status)
        IF_NOTOK_RETURN(status=1)

        call ReadRc(rcF, 'ch4.soil_sink.rate_constant', soil_sink_rxn_rate, status)
        IF_NOTOK_RETURN(status=1)

        select case (trim(soil_sink_type))
            case ('lori')
                period_name = 'month'
            case ('qianlai')
                period_name = 'year'
        end select

        call ReadRc(rcF, 'input.dir', input_dir, status)
        IF_NOTOK_RETURN(status=1)

        allocate(soil_sink_map(nregions))

        do region = 1, nregions
            write(soil_sink_file, '(a, "/soil_sink_map_", a, ".nc")') trim(input_dir), trim(region_name(region))

            fid = nc_open(soil_sink_file, 'r', status)
            IF_NOTOK_RETURN(status=1)

            soil_sink_map(region)%p2 = nc_read_var(fid, trim(period_name), status)
            IF_NOTOK_RETURN(status=1)

            p2_min = minval(soil_sink_map(region)%p2)
            p2_max = maxval(soil_sink_map(region)%p2)
            allocate(soil_sink_map(region)%field_p2(p2_min:p2_max)) ! p2 could refer to month or year

            do p2 = p2_min, p2_max
                write(group_name, '(a, "_", i4.4)') trim(period_name), p2
                gid = nc_get_group(fid, trim(group_name), status)
                IF_NOTOK_RETURN(status=1)

                d3_temp = nc_read_var(gid, 'sink', status)
                IF_NOTOK_RETURN(status=1)

                nlon = size(d3_temp, 1)
                nlat = size(d3_temp, 2)
                p1_max = size(d3_temp, 3)

                allocate(soil_sink_map(region)%field_p2(p2)%field_p1(p1_max))
                allocate(soil_sink_map(region)%field_p2(p2)%p1(p1_max))

                do p1 = 1, p1_max
                    soil_sink_map(region)%field_p2(p2)%p1(p1) = p1
                    allocate(soil_sink_map(region)%field_p2(p2)%field_p1(p1)%surf(nlon,nlat))
                    soil_sink_map(region)%field_p2(p2)%field_p1(p1)%surf = d3_temp(:,:,p1)

                    !! debug
                    !write(gol, '("Total soil sink for ", a, " ", i4, " step ", i2, " is ", f7.2, " Tg CH4/yr")') trim(period_name), p2, p1, sum(soil_sink_map(region)%field_p2(p2)%field_p1(p1)%surf) * 1.0D-12 * 365.25
                    !call goPr
                    !! end debug
                end do
                deallocate(d3_temp)

            end do

            call nc_close(fid)

        end do ! region

    end if ! apply_soil_sink

    status = 0

  end subroutine Chemistry_Init

  subroutine Chemistry_Step( region, tr, status )

    !---------------------------------------------------------
    ! Do CH4 --> CO2 chemistry
    !---------------------------------------------------------

    ! --- modules ------------------------------

    use GO                     , only : GO_Timer_Start, GO_Timer_End
    use GO                     , only : NewDate, Pretty, TDate, operator(-), operator(/), operator(+), rTotal, Get
    use dims,                    only : tref, newday, newsrun
    use dims,                    only : im, jm, lm, isr, ier, jsr, jer
    use dims,                    only : nregions, nsec_read
    use global_data,             only : mass_dat, region_dat
    use meteodata,               only : temper_dat, gph_dat, phlb_dat,m_dat
    use grid_3d,                 only : rebin_levels
#ifdef with_budgets
    use budget_global          , only : nbudg, nbud_vg
    use budget_global          , only : budget_time_profile
    use budget_global,           only : nzon_vg, budrrg, sum_chemistry, budg_dat, apply_budget_global
#endif
    use GO                     , only : Time_Profile_Index
    use chem_param
!    use read_OH_field          , only : OH_Spivakovsky_Bruehl, OH_TM5, OH_MESSY, OH_Bergamaschi
    use binas                  , only : kbolz
    use read_OH_field          , only : OH_3d, OH_scale, apply_trop_cl_sink
    use read_OH_field          , only : CH4_OH_loss_rate, oh_loss_from_file
    use read_OH_field          , only : CH4_Cl_loss_rate, cl_loss_from_file
    use read_OH_field          , only : CH4_OD_loss_rate, od_loss_from_file
    use read_OH_field          , only : cl_trop, pl_trop
    use read_OH_field          , only : CH4_press
    use dims                   , only : itaur, ndyn
    use datetime               , only : tau2date, julday

    ! --- in/out ----------------------------------------------

    integer, intent(in)             :: region
    type(TDate), intent(in)         :: tr(2)
    integer, intent(out)            :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'/Chemistry_Step'

    !--- local ------------------------------------------------

    integer                             :: imr, jmr, lmr, it
    integer                             :: is, ie, js, je
    integer, dimension(:,:), pointer    :: zoomed
    real, dimension(:,:,:,:), pointer   :: rm, rxm, rym, rzm
    real, dimension(:,:,:), pointer     :: m
    real, dimension(:), allocatable     :: hprs_out
    real                                :: x, skf, kr, dtime, pres
    integer                             :: i, j, k, itr, nlevin, ilev, ntr, ireac, nlevin2
    integer                             :: i_period, i_ch4_loss, read_date(6)
    real, dimension(:,:), allocatable   :: krate
    real                                :: lat

    ! Modifications for JPL 2006 chemistry
    real, dimension(:,:,:), pointer     :: temp, phlb, gph ! 3D temperature, pressure boundaries, geopotential height
    real, dimension(:,:,:), allocatable :: ch4_loss
    real, dimension(:,:,:,:), allocatable :: ch4_loss_temp ! lon x lat x alt x time (2) x reactions (3)
    real, dimension(:,:), allocatable   :: ch4_loss_oh,ch4_loss_cl,ch4_loss_od, ch4_loss_spiv, ch4_loss_cltrop ! loss of CH4
    real, dimension(:,:), allocatable   :: KIE(:,:) ! nlat x nlev
    real, dimension(:), allocatable     :: vtemp
    real, dimension(:,:), allocatable   :: skf_ch4 ! scaling factor for rm(ico)
    real, dimension(:), allocatable     :: hprs_in, data_in, hprs_in2, data_in2
    integer                             :: imon1, imon2, jday1,jday2,jday,itau
    real                                :: xmonf, oh_scale_period
    ! SB
    real, pointer                       :: soil_sink(:,:)
    type(TDate)                         :: tmid
    integer                             :: midpt_date(6)

#ifdef with_budgets
    real                             ::  l_sum_chemistry(ntracet)
    real, allocatable                ::  xbud(:,:,:), budrrg_local(:,:,:,:)
    integer                          ::  nzone, nzone_v
#endif

!     ich4=1
    !--- begin ------------------------------------------------

    call GO_Timer_Start( itim_chemistry, status )
    IF_NOTOK_RETURN(status=1)

    !nstep = nsec_read

    ! local grid:
    imr = im(region) ; jmr = jm(region) ; lmr = lm(region)
    is = isr(region) ; ie = ier(region)
    js = jsr(region) ; je = jer(region)

    ! Initializations/Shortcuts

    dtime = abs(rTotal( tr(2) - tr(1), 'sec' ))

    tmid = tr(1) + (tr(2)-tr(1))/2.0
    call Get(tmid, time6=midpt_date)

    if (oh_iav) then
        oh_scale_period = OH_scale * oh_iav_scale(midpt_date(1))
    else
        oh_scale_period = OH_scale
    end if

    if (midpt_date(3).le.15) then
        imon1 = midpt_date(2)-1
        imon2 = midpt_date(2)
    else
        imon1 = midpt_date(2)
        imon2 = midpt_date(2)+1
    end if

    if (imon1 .le. 0) imon1 = 12
    if (imon2 .gt. 12) imon2 = 1

    jday1 = julday(imon1, midpt_date(3), midpt_date(1))
    jday2 = julday(imon2, midpt_date(3), midpt_date(1))
    jday = julday(midpt_date(2), midpt_date(3), midpt_date(1))
    ! fraction of the way through the month
    xmonf = (jday-jday1)/(jday2-jday1)

    if (apply_soil_sink) then
        select case (trim(soil_sink_type))
            case ('lori')
                soil_sink => soil_sink_map(region)%field_p2(midpt_date(2))%field_p1(midpt_date(3))%surf ! points to the day
            case ('qianlai')
                soil_sink => soil_sink_map(region)%field_p2(midpt_date(1))%field_p1(midpt_date(2))%surf ! points to the month
            case default
                write(gol, '("Soil sink type ", a, " not implemented")') trim(soil_sink_type) ; call goErr
                status = 1
                IF_NOTOK_RETURN(status=1)
        end select
    end if

    m => m_dat(region)%data
    rm => mass_dat(region)%rm_t
    rxm => mass_dat(region)%rxm_t
    rym => mass_dat(region)%rym_t
    rzm => mass_dat(region)%rzm_t

    temp => temper_dat(region)%data ! temperature is in Kelvin
    phlb => phlb_dat(region)%data
    gph  => gph_dat(region)%data

    zoomed => region_dat(region)%zoomed

#ifdef with_budgets
    ! collect global budget ?
    if ( apply_budget_global ) then
        ! get period index:
        call Time_Profile_Index( budget_time_profile, NewDate(time6=midpt_date), i_period, status )
        IF_NOTOK_RETURN(status=1)
        ! init local sums:
        l_sum_chemistry = 0.0
        ! allocate local array
        allocate(budrrg_local(nbudg,nbud_vg,ntrace,nreac))
        budrrg_local = 0.0
    end if
#endif

    ! To save computation time, it is better to compute the loss rate during one forward run, and then store it for the future.
    ! The variable we need to store is ch4_loss, since this is needed both for CH4 as well as CO2.
    i_ch4_loss = midpt_date(2) ! temporary, just to get a typical shape
    nlevin = size(CH4_press(region)%d3(1,:,i_ch4_loss))
    nlevin2 = size(pl_TROP(region)%d4(1,1,:,i_ch4_loss))

    !$omp parallel private(ch4_loss, ch4_loss_temp, skf_ch4, ch4_loss_oh, ch4_loss_cl, ch4_loss_od, krate, ch4_loss_spiv, ch4_loss_cltrop) &
    !$omp private(hprs_in, data_in, hprs_out, vtemp, hprs_in2, data_in2, KIE) &
#ifdef with_budgets
    !$omp reduction(+:l_sum_chemistry) reduction(+:budrrg_local) private(xbud, nzone, nzone_v) &
#endif
    !$omp private(i, j, k, it, i_ch4_loss, ilev, lat, itr, ireac)
    allocate(ch4_loss(js:je,lmr,nreac), ch4_loss_temp(js:je,lmr,2,nreac), skf_ch4(js:je,lmr))
    allocate(ch4_loss_oh(js:je,lmr),ch4_loss_cl(js:je,lmr),ch4_loss_od(js:je,lmr),ch4_loss_cltrop(js:je,lmr))
    allocate(krate(js:je,lmr), ch4_loss_spiv(js:je,lmr), KIE(js:je,lmr))
    allocate(hprs_in(nlevin+1),data_in(nlevin), hprs_out(lm(region)+1), vtemp(lm(region)), hprs_in2(nlevin2+1), data_in2(nlevin2))
#ifdef with_budgets
    allocate(xbud(lmr,ntrace,nreac))
#endif

    ch4_loss_temp = 0.0

    !$omp do schedule(dynamic)
    do i = is, ie
        do it = 1,2
            if (it .eq. 1) then
                i_ch4_loss = imon1
            else
                i_ch4_loss = imon2
            end if

            do j = js, je
                ! calculate half level pressures:
                hprs_in(1) = CH4_press(region)%d3(j,1,i_ch4_loss)+0.5*(CH4_press(region)%d3(j,1,i_ch4_loss)-CH4_press(region)%d3(j,2,i_ch4_loss))
                hprs_in(nlevin+1) = 0
                do ilev=1, nlevin-1
                    hprs_in(ilev+1) = (CH4_press(region)%d3(j,ilev,i_ch4_loss)+CH4_press(region)%d3(j,ilev+1,i_ch4_loss))/2.
                end do
                hprs_in(:)=hprs_in(:)*100.     !convert to TM5 pressure units
                hprs_out(:)=phlb(i,j,:)
                data_in(:)=CH4_OH_loss_rate(region)%d3(j,:,i_ch4_loss)
                call rebin_levels(hprs_in,data_in,.TRUE.,hprs_out,vtemp,status)
                ch4_loss_oh(j,:)=vtemp(:)
                do ilev=1,lmr
                    if (hprs_out(ilev).gt.hprs_in(1)) ch4_loss_oh(j,ilev)=data_in(1)
                end do

                data_in(:)=CH4_Cl_loss_rate(region)%d3(j,:,i_ch4_loss)
                call rebin_levels(hprs_in,data_in,.TRUE.,hprs_out,vtemp,status)
                ch4_loss_cl(j,:)=vtemp(:)
                do ilev=1,lmr
                    if (hprs_out(ilev).gt.hprs_in(1)) ch4_loss_cl(j,ilev)=data_in(1)
                end do
                data_in(:)=CH4_OD_loss_rate(region)%d3(j,:,i_ch4_loss)
                call rebin_levels(hprs_in,data_in,.TRUE.,hprs_out,vtemp,status)
                ch4_loss_od(j,:)=vtemp(:)
                do ilev=1,lmr
                    if (hprs_out(ilev).gt.hprs_in(1)) ch4_loss_od(j,ilev)=data_in(1)
                end do

                if (apply_trop_cl_sink) then
                    ! Tropospheric chlorine
                    data_in2(:) = Cl_TROP(region)%d4(i,j,:,i_ch4_loss)
                    hprs_in2(1:nlevin2) = pl_TROP(region)%d4(i,j,:,i_ch4_loss)
                    ! top boundary is undefined, make it zero
                    hprs_in2(nlevin2+1) = 0.0
                    call rebin_levels(hprs_in2,data_in2,.TRUE.,hprs_out,vtemp,status)
                    ch4_loss_cltrop(j,:)=vtemp(:)
                    do ilev=1,lmr
                        if (hprs_out(ilev).gt.hprs_in2(1)) ch4_loss_cltrop(j,ilev)=data_in2(1)
                    end do
                end if

            end do ! j

            if (apply_trop_cl_sink) then
                krate(:,:) = 2.36e-12*((temp(i,:,:)/298.)**1.37)*exp( -939./temp(i,:,:) )  !cm^3 molecule^-1 s^-1
                ch4_loss_cltrop = krate * ch4_loss_cltrop
            else
                ch4_loss_cltrop = 0.0
            end if

            ! Calculate OH+CH4 loss rate using Spivakovsky OH

            krate(:,:) = 2.45e-12*exp( -1775./temp(i,:,:) )  !cm^3 molecule^-1 s^-1
            ch4_loss_spiv(:,:) = krate(:,:)*oh_3d(region)%d4(i,:,:,i_ch4_loss) * oh_scale_period

            ! Merge the chemistry fields
            do j = js, je
                ! lat = -89.5+(j-1)
                lat = lli(region)%lat(j)
                ! combine the OH losses vertically, depending on whether we are above or below the tropopause
                do k = 1, lmr
                    ! if (phlb(i,j,k) < (30000. - 21500.*(cosd(lat)**2))) then
                    if (phlb(i,j,k) < (30000. - 21500.*(cos(lat)**2))) then
                        ! stratosphere
                        ch4_loss_temp(j,k,it,1) = ch4_loss_oh(j,k)
                        ch4_loss_temp(j,k,it,2) = ch4_loss_cl(j,k)
                    else
                        ! troposphere
                        ch4_loss_temp(j,k,it,1) = ch4_loss_spiv(j,k)
                        ! To debug, do not add trop Cl
                        ch4_loss_temp(j,k,it,2) = ch4_loss_cl(j,k) + ch4_loss_cltrop(j,k)
                        !ch4_loss_temp(j,k,it,2) = ch4_loss_cl(j,k)
                        ! End debug
                    end if
                    ch4_loss_temp(j,k,it,3) = ch4_loss_od(j,k)
                end do ! k
            end do ! j
        end do ! it

        ! Interpolate time dimension
        ch4_loss(:,:,:) = ch4_loss_temp(:,:,1,:) + xmonf * (ch4_loss_temp(:,:,2,:) - ch4_loss_temp(:,:,1,:)) ! ch4_loss(js:je,lmr,nreac)

        ! add the soil sink at the surface
        if (apply_soil_sink) then
            ch4_loss(:,2:lmr,4) = 0.0
            ch4_loss(:,    1,4) = -soil_sink_rxn_rate * soil_sink(i,:)
        else
            ch4_loss(:,:,4) = 0.0
        end if

        ! The kinetic isotope effect
        do ireac = 1, nreac
            KIE = KIE_A(ireac) * exp(KIE_B(ireac)/temp(i,:,:))
            ch4_loss(:,:,ireac) = ch4_loss(:,:,ireac)/KIE
        end do

        ch4_loss(:,:,:) = (1.-exp(-dtime * ch4_loss(:,:,:))) ! this, multiplied by rm, is loss in Kg

        ! now subtract the loss depending on region
        skf_ch4(:,:) = 1.0 - sum(ch4_loss(:,:,:), dim=3) ! sum over all three reactions

        do j = js, je
            if (zoomed(i,j) /= region) cycle
            ! The budget term should be calculated here, otherwise we're multiplying rm with skf after changing rm
#ifdef with_budgets
            if (apply_budget_global) then
                do itr = 1, ntrace
                    do ireac = 1, nreac
                        xbud(:,itr,ireac) = -rm(i,j,:,itr) * ch4_loss(j,:,ireac)
                    end do
                    l_sum_chemistry(itr) = l_sum_chemistry(itr) + sum(xbud(:,itr,:))
                end do
                nzone = budg_dat(region)%nzong(i,j)
                do k = 1, lmr
                    nzone_v = nzon_vg(k)
                    ! budrrg(nbudg,nbud_vg,ntrace,nreac,budget_time_profile%n_period)         xbud(lmr,ntrace,nreac)
                    budrrg_local(nzone, nzone_v, :, :) = budrrg_local(nzone, nzone_v, :, :) + xbud(k,:,:) ! [kg]
                    !budrrg(nzone,nzone_v,:,:,i_period) = budrrg(nzone,nzone_v,:,:,i_period) + xbud(k,:,:) ! [kg]
                end do
            end if
#endif
            do itr = 1,ntrace
                rm(i,j,:,itr) = rm(i,j,:,itr) * skf_ch4(j,:)
#ifdef slopes
                rxm(i,j,:,itr) = rxm(i,j,:,itr) * skf_ch4(j,:)
                rym(i,j,:,itr) = rym(i,j,:,itr) * skf_ch4(j,:)
                rzm(i,j,:,itr) = rzm(i,j,:,itr) * skf_ch4(j,:)
            end do
#endif
        end do ! j
    end do ! i
    !$omp end do

#ifdef with_budgets
    deallocate(xbud)
#endif
    deallocate(ch4_loss, skf_ch4, KIE)
    deallocate(ch4_loss_temp, krate, ch4_loss_spiv)
    deallocate(ch4_loss_oh, ch4_loss_cl, ch4_loss_od, ch4_loss_cltrop)
    deallocate(hprs_in, data_in, hprs_out, vtemp, data_in2, hprs_in2)
    !$omp end parallel

#ifdef with_budgets
    ! update budgets
    if ( apply_budget_global ) then
        ! total sum:
        sum_chemistry(region,:) = sum_chemistry(region,:) + l_sum_chemistry
        budrrg(:,:,:,:,i_period) = budrrg(:,:,:,:,i_period) + budrrg_local
        deallocate(budrrg_local)
    end if
#endif

    ! clear:
    if (apply_soil_sink) nullify(soil_sink)

    nullify(zoomed)
    nullify(rm, rxm, rym, rzm)
    nullify(temp, phlb, gph)

    call GO_Timer_End( itim_chemistry, status )
    IF_NOTOK_RETURN(status=1)

    ! ok:
    status = 0

  end subroutine Chemistry_Step

  subroutine Chemistry_Done(status)

    !---------------------------------------------------------
    ! Finish CH4 chemistry
    !---------------------------------------------------------

    ! --- modules ------------------------------

    use file_hdf,                  only : THdfFile, TSds
    use file_hdf,                  only : Init, Done
    use file_hdf,                  only : WriteAttribute, WriteData
    ! For writing out the last CO loss field
    use dims,                      only : ndyn, itaue
    use datetime,                  only : tau2date
    use read_OH_field,             only : write_CH4_loss_rate, oh_loss_from_file

    ! --- in/out ----------------------------------------------
    integer, intent(out)            :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//', Done'

    !--- local ------------------------------------------------

    integer                          :: region
    integer, dimension(6)            :: read_time
    type(THdfFile)                   :: hdf
    type(TSds)                       :: sds

    !--- begin ------------------------------------------------

!    do region = 1, nregions
        ! If we've used precomputed loss rates, the followings fields are not going to be allocated
!       if (allocated(OH_3d(region)%d3)) deallocate(OH_3d(region)%d3)
       !deallocate(phlb_clim(region)%d3)
!       if (allocated(OH_num_density(region)%d3)) deallocate(OH_num_density(region)%d3)
!    end do

    ! Store the last CH4 loss field
    if (.not. oh_loss_from_file) then
        call tau2date(itaue - ndyn/4, read_time)
        call write_CH4_loss_rate(read_time(1), read_time(2), read_time(3), status)
        IF_NOTOK_RETURN(status=1)
    end if

    if (apply_soil_sink) deallocate(soil_sink_map)
    if (oh_iav) deallocate(oh_iav_scale)

    status = 0

  end subroutine Chemistry_Done

end module chemistry

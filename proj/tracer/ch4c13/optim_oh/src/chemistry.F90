#include "tm5.inc"
#include "macros.h"

module chemistry

  use chem_param,               only : T_soil_sink, nreac
  use os_specs,                 only : SHORT_STR_LEN
  use go,                       only : gol, goErr, goPr

  implicit none

  private

  public :: Chemistry_Init, Chemistry_Step, Chemistry_Done
  public :: read_chemistry_fields, calculate_loss_rates_by_reaction
  public :: itim_chemistry, vary_oh_sink, T_variable_scalar, calculate_oh_timestep, oh_variation

  ! --- const ------------------------------
  character(len=*), parameter        :: mname = 'module chemistry'

  type(T_soil_sink), allocatable, target :: soil_sink_map(:) ! dimension nregions
  character(len=SHORT_STR_LEN)           :: soil_sink_type
  real                                   :: soil_sink_rxn_rate
  logical                                :: vary_oh_sink, apply_soil_sink

  ! timers:
  integer             ::  itim_chemistry

  ! Kinetic isotope effect
  real, dimension(nreac)    :: KIE_A, KIE_B ! KIE = A * exp(B/T)

  type T_variable_scalar
    integer, allocatable :: year_month(:,:) ! year/month
    real, allocatable    :: scalar(:)
    integer              :: n_ym
  end type T_variable_scalar

  type(T_variable_scalar)  :: oh_variation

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
    use read_OH_field,  only : read_CH4_loss_rate
    use read_OH_field,  only : Import_OH_Spivakovsky
    use datetime,       only : tau2date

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

        call read_CH4_loss_rate(read_time(1), read_time(2), read_time(3), status)
        IF_NOTOK_RETURN(status=1)

        call Import_OH_Spivakovsky(status)
        IF_NOTOK_RETURN(status=1)
    end if

    write(gol, '(a, ": done")') rname ; call goPr
    status = 0

end subroutine read_chemistry_fields

subroutine read_oh_variation( status )

   use global_data,     only : rcF
   use file_netcdf
   use os_specs,        only : MAX_FILENAME_LEN
   use GO,              only : ReadRc

   ! --- in/out ----------------------------------------------
   integer, intent(out)             :: status

   ! --- const ------------------------------
   character(len=*), parameter      :: rname = mname//'/read_oh_variation'

   !--- local ------------------------------------------------
   character(len=MAX_FILENAME_LEN)  :: oh_timevar_file
   integer, allocatable             :: year_month(:,:)
   integer                          :: fid, num_times
   real, allocatable                :: scale_temp(:)

   !--- begin ------------------------------------------------
   call ReadRc(rcF, 'oh.timevar.file', oh_timevar_file, status)
   IF_NOTOK_RETURN(status=1)

   fid = nc_open(oh_timevar_file, 'r', status)
   IF_NOTOK_RETURN(status=1)

   year_month = nc_read_var(fid, 'months', status)
   IF_NOTOK_RETURN(status=1)

   scale_temp = nc_read_var(fid, 'oh_scale', status)
   IF_NOTOK_RETURN(status=1)

   call nc_close(fid, status)
   IF_NOTOK_RETURN(status=1)

   num_times = size(scale_temp, 1)
   oh_variation%n_ym = num_times
   allocate(oh_variation%year_month(num_times,2))
   allocate(oh_variation%scalar(num_times))

   oh_variation%year_month(:,:) = transpose(year_month)
   oh_variation%scalar(:) = scale_temp

   deallocate(year_month, scale_temp)

   status = 0

end subroutine read_oh_variation

subroutine Chemistry_Init( status )

    !---------------------------------------------------------
    ! Initialize CH4 loss chemistry:
    !  o calculate reaction rate
    !  o read OH field
    !---------------------------------------------------------

    ! --- modules ------------------------------

    use GO,                 only : GO_Timer_Def, ReadRc
    use global_data,        only : rcF
    use dims,               only : at, bt, nregions, isr, jsr, ier, jer, lm, region_name
    use file_netcdf
    use read_OH_field,      only : OH_scale, apply_trop_cl_sink
    use os_specs,           only : MAX_FILENAME_LEN

    ! --- in/out ----------------------------------------------

    integer, intent(out)             :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'/Chemistry_Init'

    !--- local ------------------------------------------------

    integer                          :: k, itemp, l, is, ie, js, je, region, alloc_stat
    character(len=MAX_FILENAME_LEN)  :: input_dir, soil_sink_file, oh_timevar_file
    character(len=SHORT_STR_LEN)     :: period_name, group_name
    integer                          :: fid, gid, p2_min, p2_max, p2, p1_max, p1, nlat, nlon
    real, allocatable                :: d3_temp(:,:,:), scale_temp(:)
    integer, allocatable             :: dummy_years(:)

    !--- begin ------------------------------------------------

    write(gol, '(a, " : Entering")') rname ; call goPr

    ! define timers:
    call GO_Timer_Def( itim_chemistry, 'chemistry', status )
    IF_NOTOK_RETURN(status=1)

    status = 0

    call ReadRc( rcF, 'oh.scale', OH_scale , status, default=1.0 )
    IF_ERROR_RETURN(status=1)

    ! Do we want temporally varying OH? Apply the IAV on top of the scale, not instead of.
    call ReadRc(rcF, 'oh.timevar', vary_oh_sink, status, default=.false.)
    IF_ERROR_RETURN(status=1)

    if (vary_oh_sink) then
      call read_oh_variation(status)
      IF_NOTOK_RETURN(status=1)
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
                end do
                deallocate(d3_temp)

            end do

            call nc_close(fid)

        end do ! region

    end if ! apply_soil_sink

    write(gol, '(a, " : Done")') rname ; call goPr

    status = 0

end subroutine Chemistry_Init

integer function calculate_oh_timestep(tr, status)

   ! --- modules ------------------------------
   use Go,             only : TDate, Get, operator(+), operator(-), operator(/)

   ! --- in/out ----------------------------------------------
   type(TDate), intent(in)     :: tr(2)
   integer, intent(out)        :: status

   ! --- const ------------------------------
   character(len=*), parameter :: rname = mname//'/calculate_oh_timestep'

   !--- local ------------------------------------------------
   integer                     :: midpt_date(6), oh_time, i
   type(TDate)                 :: tmid

   !--- begin ------------------------------------------------

   tmid = tr(1) + (tr(2)-tr(1))/2.0
   call Get(tmid, time6=midpt_date)

   oh_time = -999 ! default should be nonsense
   do i = 1, oh_variation%n_ym
      if (midpt_date(1) == oh_variation%year_month(i,1) .and. midpt_date(2) == oh_variation%year_month(i,2)) then
         oh_time = i
         exit
      end if
   end do
   if (oh_time .le. 0) then
      status = 1
      IF_NOTOK_RETURN(status=1)
   end if

   calculate_oh_timestep = oh_time
   status = 0

end function calculate_oh_timestep

subroutine calculate_loss_rates_by_reaction(region, tr, loss_rate_ch4, loss_rate_cd13c, status, unscaled_oh_loss)

    ! --- modules ------------------------------
    use Go,             only : TDate, Get, operator(+), operator(-), operator(/), Pretty
    use meteodata,      only : temper_dat, phlb_dat
    use read_OH_field,  only : CH4_OH_loss_rate, CH4_Cl_loss_rate, CH4_OD_loss_rate, cl_trop
    use read_OH_field,  only : OH_scale, apply_trop_cl_sink, pl_trop, CH4_press, OH_3d
    use dims,           only : im, jm, lm, isr, ier, jsr, jer
    use grid_3d,        only : rebin_levels
    use TM5_Geometry,   only : lli
    use chem_param,     only : nreac

    ! --- in/out ----------------------------------------------
    integer, intent(in)         :: region
    type(TDate), intent(in)     :: tr(2)
    real, intent(out)           :: loss_rate_ch4(:,:,:,:) ! lon x lat x alt x reaction
    real, intent(out)           :: loss_rate_cd13c(:,:,:,:) ! lon x lat x alt x reaction
    real, intent(out), optional :: unscaled_oh_loss(:,:,:) ! lon x lat x alt, just for OH loss without oh_variation
    integer, intent(out)        :: status

    ! --- const ------------------------------
    character(len=*), parameter :: rname = mname//'/calculate_loss_rates_by_reaction'

    !--- local ------------------------------------------------
    integer                     :: midpt_date(6), nlevin, nlevin2, is, ie, js, je, i, j, k, month, ireac, lmr
    type(TDate)                 :: tmid
    real                        :: oh_scale_period, tp_pres
    real, pointer               :: soil_sink(:,:)
    real, pointer               :: temp(:,:,:), phlb(:,:,:) ! 3D temperature, pressure boundaries
    real, allocatable           :: hprs_in(:), hprs_out(:), data_in(:), vtemp(:), data_in2(:), hprs_in2(:), krate(:,:), KIE(:,:)
    integer                     :: omp_status, oh_time
    real, allocatable           :: ch4_loss_oh(:,:), ch4_loss_cl(:,:), ch4_loss_od(:,:), ch4_loss_cltrop(:,:), ch4_loss_spiv(:,:)
    real, allocatable           :: ch4_loss_total(:,:,:), cd13c_loss_total(:,:,:) ! lat x alt x reaction
    real, allocatable           :: ch4_loss_oh_trop_unscaled(:,:)

    !--- begin ------------------------------------------------

    tmid = tr(1) + (tr(2)-tr(1))/2.0
    call Get(tmid, time6=midpt_date)
    month = midpt_date(2)

    if (vary_oh_sink) then
      oh_time = calculate_oh_timestep(tr, status)
      IF_NOTOK_RETURN(status=1)
      oh_scale_period = OH_scale * oh_variation%scalar(oh_time)
    else
      oh_scale_period = OH_scale
    end if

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

    temp => temper_dat(region)%data ! temperature is in Kelvin
    phlb => phlb_dat(region)%data

    nlevin = size(CH4_press(region)%d3, 2)
    nlevin2 = size(pl_TROP(region)%d4, 3)

    ! local grid:
    lmr = lm(region)
    is = isr(region) ; ie = ier(region)
    js = jsr(region) ; je = jer(region)

    ! Initialize
    loss_rate_ch4 = 0.0 ; loss_rate_cd13c = 0.0

    !$omp parallel private(hprs_in, hprs_out, data_in, data_in2, vtemp, hprs_in2, krate, cd13c_loss_total, KIE) &
    !$omp private(ch4_loss_oh, ch4_loss_cltrop, ch4_loss_od, ch4_loss_cl, ch4_loss_spiv, ch4_loss_total) &
    !$omp private(i, j, k, tp_pres, ireac, ch4_loss_oh_trop_unscaled) &
    !$omp reduction(+:omp_status)
    allocate(hprs_in(nlevin+1), hprs_out(lmr+1), data_in(nlevin), data_in2(nlevin2), vtemp(lmr), hprs_in2(nlevin2+1), krate(js:je,lmr))
    allocate(ch4_loss_oh(js:je,lmr), ch4_loss_cl(js:je,lmr), ch4_loss_od(js:je,lmr), ch4_loss_cltrop(js:je,lmr), ch4_loss_spiv(js:je, lmr))
    allocate(ch4_loss_total(js:je, lmr, nreac), cd13c_loss_total(js:je, lmr, nreac), KIE(js:je, lmr))
    if (present(unscaled_oh_loss)) allocate(ch4_loss_oh_trop_unscaled(js:je, lmr))
    !$omp do schedule(dynamic)
    do i = is, ie
        do j = js, je
            ! calculate half level pressures:
            hprs_in(1) = CH4_press(region)%d3(j,1,month) + 0.5*(CH4_press(region)%d3(j,1,month) - CH4_press(region)%d3(j,2,month))
            hprs_in(nlevin+1) = 0
            do k = 1, nlevin-1
                hprs_in(k+1) = (CH4_press(region)%d3(j,k,month) + CH4_press(region)%d3(j,k+1,month))/2.
            end do
            hprs_in(:)=hprs_in(:)*100.     !convert to TM5 pressure units
            hprs_out(:) = phlb(i,j,:)

            ! Loss due to stratospheric OH
            data_in(:) = CH4_OH_loss_rate(region)%d3(j,:,month)
            call rebin_levels(hprs_in, data_in, .true., hprs_out, vtemp, omp_status)
            ch4_loss_oh(j,:) = vtemp(:)
            do k = 1, lmr
                if (hprs_out(k) > hprs_in(1)) ch4_loss_oh(j,k) = data_in(1)
            end do

            ! Loss due to stratospheric Cl
            data_in(:) = CH4_Cl_loss_rate(region)%d3(j,:,month)
            call rebin_levels(hprs_in, data_in, .true., hprs_out, vtemp, omp_status)
            ch4_loss_cl(j,:) = vtemp(:)
            do k = 1, lmr
                if (hprs_out(k) > hprs_in(1)) ch4_loss_cl(j,k) = data_in(1)
            end do

            ! Loss due to stratospheric O1D
            data_in(:) = CH4_OD_loss_rate(region)%d3(j,:,month)
            call rebin_levels(hprs_in, data_in, .true., hprs_out, vtemp, omp_status)
            ch4_loss_od(j,:) = vtemp(:)
            do k = 1, lmr
                if (hprs_out(k) > hprs_in(1)) ch4_loss_od(j,k) = data_in(1)
            end do

            ! Loss due to tropospheric Cl
            if (apply_trop_cl_sink) then
                data_in2(:) = cl_trop(region)%d4(i,j,:,month)
                hprs_in2(1:nlevin2) = pl_trop(region)%d4(i,j,:,month)
                ! top boundary is undefined, make it zero
                hprs_in2(nlevin2+1) = 0.0
                call rebin_levels(hprs_in2, data_in2, .true., hprs_out, vtemp, omp_status)
                ch4_loss_cltrop(j,:) = vtemp(:)
                do k = 1, lmr
                    if (hprs_out(k) > hprs_in2(1)) ch4_loss_cltrop(j,k) = data_in2(1)
                end do
            end if
        end do ! j

        if (apply_trop_cl_sink) then
            krate(:,:) = 2.36e-12*((temp(i,:,:)/298.)**1.37)*exp( -939./temp(i,:,:) )  !cm^3 molecule^-1 s^-1
            ch4_loss_cltrop = krate * ch4_loss_cltrop
        else
            ch4_loss_cltrop = 0.0
        end if

        ! OH loss in the troposphere
        krate(:,:) = 2.45e-12*exp( -1775./temp(i,:,:) )  !cm^3 molecule^-1 s^-1
        ch4_loss_spiv(:,:) = krate(:,:) * OH_3d(region)%d4(i,:,:,month) * oh_scale_period
        ! do we also need to store the unscaled loss?
        if (present(unscaled_oh_loss)) ch4_loss_oh_trop_unscaled(:,:) = krate(:,:) * OH_3d(region)%d4(i,:,:,month) * OH_scale

        ! Merge the chemistry fields
        do j = js, je
            tp_pres = 30000.0 - 21500.0 * cos(lli(region)%lat(j))**2 ! Tropopause pressure according to Lawrence et al, 2002
            ! combine the OH losses vertically, depending on whether we are above or below the tropopause
            do k = 1, lmr
                if (phlb(i,j,k) < tp_pres) then
                    ! stratosphere
                    ch4_loss_total(j,k,1) = ch4_loss_oh(j,k)
                    ch4_loss_total(j,k,2) = ch4_loss_cl(j,k)
                else
                    ! troposphere
                    ch4_loss_total(j,k,1) = ch4_loss_spiv(j,k)
                    ch4_loss_total(j,k,2) = ch4_loss_cl(j,k) + ch4_loss_cltrop(j,k)
                end if
                ch4_loss_total(j,k,3) = ch4_loss_od(j,k)
            end do ! k
        end do ! j

        ! add the soil sink at the surface
        if (apply_soil_sink) then
            ch4_loss_total(:,2:lmr,4) = 0.0
            ch4_loss_total(:,1,4) = -soil_sink_rxn_rate * soil_sink(i,:)
        else
            ch4_loss_total(:,:,4) = 0.0
        end if

        ! The kinetic isotope effect, only applies to C13
        do ireac = 1, nreac
            KIE = KIE_A(ireac) * exp(KIE_B(ireac)/temp(i,:,:))
            cd13c_loss_total(:,:,ireac) = ch4_loss_total(:,:,ireac)/KIE ! KIE = 1/alpha
        end do ! ireac

        if (present(unscaled_oh_loss)) then
           KIE = KIE_A(1) * exp(KIE_B(1)/temp(i,:,:)) ! for OH
           ch4_loss_oh_trop_unscaled = ch4_loss_oh_trop_unscaled/KIE
        end if

        ! Assign to the shared array loss_rate
        loss_rate_ch4(i,:,:,:) = ch4_loss_total
        loss_rate_cd13c(i,:,:,:) = cd13c_loss_total
        if (present(unscaled_oh_loss)) unscaled_oh_loss(i,:,:) = ch4_loss_oh_trop_unscaled

    end do ! i
    !$omp end do

    deallocate(hprs_in, hprs_out, data_in, data_in2, vtemp, hprs_in2, krate, KIE)
    deallocate(ch4_loss_od, ch4_loss_oh, ch4_loss_cl, ch4_loss_cltrop, ch4_loss_spiv, ch4_loss_total, cd13c_loss_total)
    if (present(unscaled_oh_loss)) deallocate(ch4_loss_oh_trop_unscaled)

    !$omp end parallel

    if (status > 0) then
        status = 1
        IF_NOTOK_RETURN(status=1)
    end if

    nullify(temp, phlb)
    if (apply_soil_sink) nullify(soil_sink)

    status = 0

end subroutine calculate_loss_rates_by_reaction

subroutine Chemistry_Step( region, tr, status )

    !---------------------------------------------------------
    ! Do CH4 --> CO2 chemistry
    !---------------------------------------------------------

    ! --- modules ------------------------------

    use GO,                     only : GO_Timer_Start, GO_Timer_End, Time_Profile_Index
    use GO,                     only : NewDate, TDate, operator(-), operator(/), operator(+), rTotal, Get
    use dims,                   only : im, jm, lm, isr, ier, jsr, jer, tref
    use global_data,            only : mass_dat, region_dat
#ifdef with_budgets
    use budget_global,          only : nbudg, nbud_vg
    use budget_global,          only : budget_time_profile
    use budget_global,          only : nzon_vg, budrrg, sum_chemistry, budg_dat, apply_budget_global
#endif
    use chem_param,             only : ntracet, iCH4, iCD13C

    ! --- in/out ----------------------------------------------

    integer, intent(in)             :: region
    type(TDate), intent(in)         :: tr(2)
    integer, intent(out)            :: status

    ! --- const ------------------------------

    character(len=*), parameter     :: rname = mname//'/Chemistry_Step'

    !--- local ------------------------------------------------

    integer                             :: is, ie, js, je, lmr
    integer, dimension(:,:), pointer    :: zoomed
    real, dimension(:,:,:,:), pointer   :: rm, rxm, rym, rzm
    real                                :: dtime
    integer                             :: i, j, k, itr, ireac, i_period

    real, allocatable                   :: ch4_loss(:,:,:,:), cd13c_loss(:,:,:,:)
    real, allocatable                   :: change_ch4(:,:), change_cd13c(:,:)
    real, allocatable                   :: A11(:,:), A22(:,:)
    type(TDate)                         :: tmid
    integer                             :: midpt_date(6)

#ifdef with_budgets
    real                                ::  l_sum_chemistry(ntracet)
    real, allocatable                   ::  xbud(:,:,:), budrrg_local(:,:,:,:)
    integer                             ::  nzone, nzone_v
#endif

    !--- begin ------------------------------------------------

    call GO_Timer_Start( itim_chemistry, status )
    IF_NOTOK_RETURN(status=1)

    tmid = tr(1) + (tr(2)-tr(1))/2.0
    call Get(tmid, time6=midpt_date)

    ! local grid:
    lmr = lm(region)
    is = isr(region) ; ie = ier(region)
    js = jsr(region) ; je = jer(region)

    dtime = abs(rTotal( tr(2) - tr(1), 'sec' ))

    rm => mass_dat(region)%rm_t
    rxm => mass_dat(region)%rxm_t
    rym => mass_dat(region)%rym_t
    rzm => mass_dat(region)%rzm_t

    zoomed => region_dat(region)%zoomed

#ifdef with_budgets
    ! collect global budget ?
    if ( apply_budget_global ) then
        ! get period index:
        call Time_Profile_Index( budget_time_profile, NewDate(time6=midpt_date), i_period, status )
        IF_NOTOK_RETURN(status=1)
        ! init local sums:
        l_sum_chemistry = 0.0
    end if
    ! allocate local array (have to allocate even if not apply_budget_global to work with openmp)
    allocate(budrrg_local(nbudg,nbud_vg,ntracet,nreac))
    budrrg_local = 0.0
#endif

    allocate(ch4_loss(is:ie, js:je, lmr, nreac), cd13c_loss(is:ie, js:je, lmr, nreac))

    call calculate_loss_rates_by_reaction(region, tr, ch4_loss, cd13c_loss, status)
    IF_NOTOK_RETURN(status=1)

    ! The loss reactions for C and CD (C\times\Delta) are
    !
    ! d(C)/dt = -C\sum_l L_l
    ! d(CD)/dt = -CD\sum_l \alpha_l L_l + C\sum_l L_l (1-\alpha_l)
    !
    ! Since C and CD are coupled by the second equation, we need to solve them by finding the eigensystem of the coefficient matrix.
    ! If we call that matrix A, then A_11 = -\sum_l L_l and A_22 = -\sum_l \alpha_l L_l. A_12 = 0, and turns out that even though
    ! A_21 != 0, the solution can be expressed just in terms of A_11 and A_22.
    !
    ! C(t+dt)  = C(t)  + C(t) * (exp(A_11*dt)-1)
    ! CD(t+dt) = CD(t) + C(t) * (exp(A_22*dt)-exp(A_11*dt)) + CD(t) * (exp(A_22*dt)-1)
    !
    ! Or, in terms of change,
    ! C(t+dt)  = C(t) * exp(A_11*dt)
    ! CD(t+dt) = CD(t) * exp(A_22*dt) + C(t) * (exp(A_22*dt)-exp(A_11*dt))
    !
    ! A_11 is in ch4_loss, A_22 is in cd13c_loss, but we need to sum both of them along the last index
    ! In the code, we'll calculate exp(A_ii*dt) and call it A_ii since that's the only form in which A_ii enters the calculations
    ! This will make the pseudo-code
    !
    ! C(t+dt)  =  C(t) * A11
    ! CD(t+dt) = CD(t) * A22 + C(t) * (A22-A11)

    !$omp parallel private(change_ch4, change_cd13c, A11, A22) &
#ifdef with_budgets
    !$omp reduction(+:l_sum_chemistry) reduction(+:budrrg_local) private(xbud, nzone, nzone_v) &
#endif
    !$omp private(i, j, ireac, itr, k)
    allocate(change_ch4(js:je, lmr), change_cd13c(js:je, lmr), A11(js:je,lmr), A22(js:je,lmr)) ! each thread gets its own copy of these arrays
#ifdef with_budgets
    allocate(xbud(lmr,ntracet,nreac))
#endif
    !$omp do schedule(dynamic)
    do i = is, ie
        A11 = exp(-sum(  ch4_loss(i,:,:,:), dim=3) * dtime) ! sum over all reactions
        A22 = exp(-sum(cd13c_loss(i,:,:,:), dim=3) * dtime) ! sum over all reactions
        change_ch4   = rm(i,js:je,:,iCH4) * (A11-1)
        change_cd13c = rm(i,js:je,:,iCH4) * (A22-A11) + rm(i,js:je,:,iCD13C) * (A22-1)
        do j = js, je
            if (zoomed(i,j) /= region) cycle

#ifdef with_budgets
            ! We can't make an exact budget per reaction, because the total loss is not the sum of losses due to individual
            ! reactions. This is because the sum of two exponentials is not the exponential of the sum of the arguments.
            if (apply_budget_global) then
                xbud(:,iCH4,1) = change_ch4(j,:)     ! dimesions are (js:je, lmr)
                xbud(:,iCD13C,1) = change_cd13c(j,:) ! dimesions are (js:je, lmr)
                xbud(:,:,2:nreac) = 0.0
                do itr = 1, ntracet
                    l_sum_chemistry(itr) = l_sum_chemistry(itr) + sum(xbud(:,itr,:))
                end do
                nzone = budg_dat(region)%nzong(i,j)
                do k = 1, lmr
                    nzone_v = nzon_vg(k)
                    ! budrrg(nbudg,nbud_vg,ntrace,nreac,budget_time_profile%n_period)         xbud(lmr,ntrace,nreac)
                    budrrg_local(nzone, nzone_v, :, :) = budrrg_local(nzone, nzone_v, :, :) + xbud(k,:,:) ! [kg]
                    !budrrg(nzone,nzone_v,:,:,i_period) = budrrg(nzone,nzone_v,:,:,i_period) + xbud(k,:,:) ! [kg]
                end do
            end if ! apply_budget_global
#endif
            rm(i,j,:,iCH4)   = rm(i,j,:,iCH4)   * A11(j,:)
            rm(i,j,:,iCD13C) = rm(i,j,:,iCD13C) * A22(j,:) + rm(i,j,:,iCH4) * (A22(j,:)-A11(j,:))
#ifdef slopes
            rxm(i,j,:,iCH4)   = rxm(i,j,:,iCH4)   * A11(j,:)
            rym(i,j,:,iCH4)   = rym(i,j,:,iCH4)   * A11(j,:)
            rzm(i,j,:,iCH4)   = rzm(i,j,:,iCH4)   * A11(j,:)
            rxm(i,j,:,iCD13C) = rxm(i,j,:,iCD13C) * A22(j,:) + rxm(i,j,:,iCH4) * (A22(j,:)-A11(j,:))
            rym(i,j,:,iCD13C) = rym(i,j,:,iCD13C) * A22(j,:) + rym(i,j,:,iCH4) * (A22(j,:)-A11(j,:))
            rzm(i,j,:,iCD13C) = rzm(i,j,:,iCD13C) * A22(j,:) + rzm(i,j,:,iCH4) * (A22(j,:)-A11(j,:))
#endif
        end do ! j
    end do ! i
    !$omp end do
    deallocate(change_ch4, change_cd13c, A11, A22)
#ifdef with_budgets
    deallocate(xbud)
#endif
    !$omp end parallel

#ifdef with_budgets
    ! update budgets
    if ( apply_budget_global ) then
        ! total sum:
        sum_chemistry(region,:) = sum_chemistry(region,:) + l_sum_chemistry
        budrrg(:,:,:,:,i_period) = budrrg(:,:,:,:,i_period) + budrrg_local
    end if
    deallocate(budrrg_local)
#endif
    ! clear:
    nullify(zoomed)
    nullify(rm, rxm, rym, rzm)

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

    ! --- in/out ----------------------------------------------
    integer, intent(out)            :: status

    ! --- const ------------------------------

    character(len=*), parameter      :: rname = mname//'/Done'

    !--- local ------------------------------------------------

    !--- begin ------------------------------------------------

    if (apply_soil_sink) deallocate(soil_sink_map)
    if (vary_oh_sink) then
      deallocate(oh_variation%year_month)
      deallocate(oh_variation%scalar)
    end if

    status = 0

end subroutine Chemistry_Done

end module chemistry

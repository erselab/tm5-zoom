#include "tm5.inc"
module user_output_chemistry
    use go,             only : readrc
    use global_data,    only : rcf

    implicit none

    private

    public :: user_output_chemistry_step
    public :: user_output_chemistry_done
    public :: user_output_chemistry_init
    public :: chemistry_savedir

    character(len=1)            :: chemistry_output_interval
    character(len=120)          :: chemistry_savedir
    character(len=*), parameter :: mname = 'module user_output_chemistry'

    contains

        subroutine user_output_chemistry_init
            integer                          :: status
            character(len=*), parameter      :: rname = mname//'/Init'
            ! interval at which to save chemistry: monthly (m) or daily (d)
            call readrc(rcf, 'output.chemistry.interval', chemistry_output_interval, status, 'm')
            call readrc(rcf, 'chemistry.savedir', chemistry_savedir, status)
        end subroutine user_output_chemistry_init

        subroutine user_output_chemistry_step(region)
            use budget_global, only : sum_chemistry, sum_sink_oh, sum_sink_cl, sum_sink_o1d, sum_sink_soil
            use file_netcdf
            use dims,          only : newsrun, newmonth, newday, idate, region_name
            use chem_param,    only : ntracet, names

            integer, intent(in)           :: region
            character(len=*), parameter   :: rname = mname//'/Step'
            logical                       :: write_chem, file_exists
            integer                       :: ifile, itrac
            character(len=120)            :: filename
            integer                       :: ncf, ncgr, ncgt

            select case (chemistry_output_interval)
            case ('m')
                write_chem = newmonth .and. .not. newsrun
            case ('d')
                write_chem = newday .and. .not. newsrun
            case ('y')
                write_chem = newmonth .and. .not. newsrun .and. idate(2) .eq. 1
            end select
            if (write_chem) then
                write(filename, '(a, i4.4, a, i2.2, a)') trim(chemistry_savedir)//'removal_', idate(1), '-', idate(2), '.nc4'
                inquire(file=filename, exist=file_exists)
                ncf = nc_open(trim(filename), 'c')
                ncgr = nc_create_group(ncf, region_name(region))
                do itrac = 1, ntracet
                    ncgt = nc_create_group(ncgr, trim(names(itrac)))
                    call nc_create_dim(ncgt, 'global_loss', 1)
                    call nc_dump_var(ncgt, 'loss_total', (/'global_loss'/), (/sum_chemistry(region, itrac)/))
                    call nc_dump_var(ncgt, 'loss_oh', (/'global_loss'/), (/sum_sink_oh(region, itrac)/))
                    call nc_dump_var(ncgt, 'loss_cl', (/'global_loss'/), (/sum_sink_cl(region, itrac)/))
                    call nc_dump_var(ncgt, 'loss_o1d', (/'global_loss'/), (/sum_sink_o1d(region, itrac)/))
                    call nc_dump_var(ncgt, 'loss_soil', (/'global_loss'/), (/sum_sink_soil(region, itrac)/))
                enddo
                call nc_close(ncf)
            endif
        end subroutine user_output_chemistry_step

        subroutine user_output_chemistry_done
            character(len=*), parameter      :: rname = mname//'/Done'

        end subroutine user_output_chemistry_done
end module user_output_chemistry

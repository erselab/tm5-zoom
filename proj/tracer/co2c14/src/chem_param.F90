!### macro's ###################################################################
!
#define TRACEBACK write (gol,'("in ",a," (",a,", line",i5,")")') rname, __FILE__, __LINE__; call goErr
#define IF_NOTOK_RETURN(action) if (status/=0) then; TRACEBACK; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; TRACEBACK; action; return; end if
!
!
!###############################################################################

module chem_param

  use binas, only : xmair

  implicit none

  ! define specific data structures

  type emis_data
     ! emis_data%surf  : any type of surface data
     real,dimension(:,:),pointer     :: surf
  end type emis_data

  type d3_data
     ! d3_data%d3   : 3D data, e.g. nox emissions
     real,dimension(:,:,:),pointer   :: d3
  end type d3_data

  type d3_struct
     ! d3_struct%d3   : 3D data, e.g. nox emissions
     real,dimension(:,:,:),allocatable   :: d3
  end type d3_struct

  type d23_data
     ! d23_data%d23  : lat/pres fields, e.g. o3 climatology in ppmv
     real,dimension(:,:),pointer     :: d23
  end type d23_data

  type d2_data
     ! d2_data%d2  : lat fields, e.g. hno3/o3 ratios at 10 hPa
     real,dimension(:),pointer       :: d2
  end type d2_data

  type isop_data
    ! isop_data%scalef_isop  : (jm,ntim) scalefactor isoprene emissions
     real,dimension(:,:),pointer   :: scalef_isop
  end type isop_data

  type chem_data
     ! chem_data%rm_k  : 'chemistry' tracers are parallel over layers...
     real,dimension(:,:,:,:),pointer :: rm_k
  end type chem_data

  !
  ! definition of the chemistry: #reactions, order of species, etc.
  ! parameters needed for chemistry and rate constants
  !

  !! nmark: number of 'marked' tracers
  !integer, parameter :: nmark = 1
  !character(len=8), dimension(nmark) :: marknam = (/'ocedis14'/)

  ! ntrace: number of tracers for chemistry
  integer, parameter :: ntrace  = 1
  ! ntracet: number of transported tracers, usually same as ntrace, except for chemistry runs
  integer, parameter :: ntracet = ntrace
  ! ntrace_chem: non-transported tracers
  integer, parameter :: ntrace_chem  = ntrace-ntracet
  ! maxtrace: total number of tracers
  integer, parameter :: maxtrace = ntrace + 0
  ! max length of a tracer name
  integer, parameter :: tracer_name_len = 9
  !
  ! components numbers
  !
  integer, parameter :: ic14ocedis = 1
  !
  ! additional fields used in chemistry routine alone
  ! (more meteo-like files in units different from #/cm3)
  !
  integer,parameter                   :: n_extra = 0
  integer,parameter                   :: nstd    = ntracet
  integer, dimension(nstd), parameter :: istd    = (/ic14ocedis/)
  !
  ! species name
  !
  character(len=tracer_name_len), dimension(maxtrace) :: names = (/'c14ocedis'/)
  !
  ! some stuff for the budgets....
  !
  ! nmark: number of 'marked' tracers
  integer, parameter           :: nmark = 1
  integer, parameter           :: njnum = 1
  integer, parameter           :: nrdep = 0
  integer, parameter           :: nreac = 1
  integer, parameter           :: nreacw = 1
  character(len=tracer_name_len), dimension(njnum)  :: jnam    = (/'dummy    '/)
  character(len=tracer_name_len), dimension(nreacw) :: rwnam   = (/'dummy    '/)
  character(len=tracer_name_len), dimension(nreac)  :: ratnam  = (/'dummy    '/)
  character(len=tracer_name_len), dimension(nmark)  :: marknam = (/'dummy    '/)

  ! molar weights of components

  real,    parameter :: xmh=1.0079
  real,    parameter :: xmc=12.01115
  real,    parameter :: xmc14=14.
  real,    parameter :: xms=32.064
  real,    parameter :: xmo=15.9994
  real,    parameter :: xmf=18.9984
  real,    parameter :: xmsf6 = xms + 6.0 * xmf
  real,    parameter :: xmco2 = xmc + 2.0*xmo
  real,    parameter :: xm14co2=xmc14+2*xmo
  !FD real,    parameter :: xmair=28.94
  real,    parameter :: xmh2o=xmh*2+xmo
  ! xmnmv: this is a dummy molecular mass
  real,    parameter :: xmnmv=999.


  real,dimension(maxtrace),parameter :: ra = (/ xm14co2 /)
  real,dimension(maxtrace),parameter :: mixrat_unit = (/ 1.0D6 /)
  character(len=3), dimension(maxtrace), parameter :: mixrat_unit_name = (/'ppm'/)
  ! some tracer emissions are best expressed in Tg/yr, some others in Kg/yr
  real,dimension(maxtrace),parameter :: emis_unit = (/ 1.0 /)
  character(len=2), dimension(maxtrace), parameter :: emis_unit_name = (/ 'Kg' /)

  !   fscale(ntrace): scaling factor for conversion of mixing ratios
  !   in kg tracer per kg air to practical mixing ratio units (e.g. ppm)
  !   In this version: ratio of molecular weight  of tracer to that of air

  real,dimension(maxtrace),parameter :: fscale = xmair/ra(:)*mixrat_unit(:)

  ! tracer indices on which dry depositions should be applied:
  ! deposition parameters:
  integer, parameter   :: ndep = 0

  ! standard ratio 14CO2:12CO2
  real, parameter   :: rstd_default = 1.176D-12
  ! correction from small delta to capital delta
  real, parameter   :: alpha_default = (975.0/(1000.0 - 8.2))**2

end module chem_param

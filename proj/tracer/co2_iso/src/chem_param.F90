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

  ! nmark: number of 'marked' tracers, no idea what this is
  integer, parameter :: nmark = 1
  character(len=6), dimension(nmark) :: marknam = (/ 'failed' /)

  ! ntrace: number of tracers for chemistry
  integer, parameter :: ntrace  = 12
  ! ntracet: number of transported tracers
  integer, parameter :: ntracet = 12
  ! ntrace_chem: non-transported tracers
  integer, parameter :: ntrace_chem  = ntrace-ntracet
  ! maxtrace: total number of tracers
  integer, parameter :: maxtrace = ntrace + 0
  ! max length of a tracer name
  integer, parameter :: tracer_name_len = 6
  !
  ! components numbers
  !
  integer, parameter :: ico2_bg     =  1
  integer, parameter :: ico2_nee    =  2
  integer, parameter :: ico2_oce    =  3
  integer, parameter :: ico2_fire   =  4
  integer, parameter :: ico2_fos    =  5
  integer, parameter :: ic13_bg     =  6
  integer, parameter :: ic13_nee    =  7
  integer, parameter :: ic13_oce    =  8
  integer, parameter :: ic13_fire   =  9
  integer, parameter :: ic13_fos    = 10
  integer, parameter :: ic13_tdiseq = 11
  integer, parameter :: ic13_odiseq = 12
  !
  ! additional fields used in chemistry routine alone
  ! (more meteo-like files in units different from #/cm3)
  !
  integer,parameter                   :: n_extra = 0
  integer,parameter                   :: nstd    = 12
  integer, dimension(nstd), parameter :: istd    = (/ &
      ico2_bg, ico2_nee, ico2_oce, ico2_fire, ico2_fos, &
      ic13_bg, ic13_nee, ic13_oce, ic13_fire, ic13_fos, ic13_tdiseq, ic13_odiseq /)
  !
  ! species name
  !
  character*6, dimension(maxtrace) :: names = (/ &
      'bg    ', 'nee   ', 'oce   ', 'fire  ', 'fos   ', &
      'bg13  ', 'nee13 ', 'oce13 ', 'fire13', 'fos13 ', 'tdiseq', 'odiseq' /)
  !
  ! some stuff for the budgets....
  !
  integer, parameter           :: njnum = 1
  integer, parameter           :: nrdep = 0
  integer, parameter           :: nreac = 1
  integer, parameter           :: nreacw = 1
  character(len=6), dimension(njnum)  :: jnam   = (/'dummy '/)
  character(len=6), dimension(nreacw) :: rwnam  = (/'dummy '/)
  character(len=6), parameter :: ratnam(nreac) = (/ 'dummy ' /)

  ! molar weights of (elemental) components
  real,    parameter :: xmc=12.01115
  real,    parameter :: xmc13=13.
  real,    parameter :: xmo=15.9994

  ! derived ones
  real,    parameter :: xmco2 = xmc + 2.0*xmo
  real,    parameter :: xm13co2 = xmc13 + 2.0*xmo

  ! xmnmv: this is a dummy molecular mass, who knows who needs this
  real,    parameter :: xmnmv=999.

  real,dimension(maxtrace),parameter :: ra = (/ &
      xmco2, xmco2, xmco2, xmco2, xmco2, &
      xm13co2, xm13co2, xm13co2, xm13co2, xm13co2, xm13co2, xm13co2 /)
  real,dimension(maxtrace),parameter :: mixrat_unit = (/ 1.e6, 1.e6, 1.e6, 1.e6, 1.e6, 1.e6, 1.e6, 1.e6, 1.e6, 1.e6, 1.e6, 1.e6 /)
  character(len=3), dimension(maxtrace), parameter :: mixrat_unit_name = &
      (/'ppm', 'ppm', 'ppm', 'ppm', 'ppm', 'ppm', 'ppm', 'ppm', 'ppm', 'ppm', 'ppm', 'ppm'/)
  ! some tracer emissions are best expressed in Tg/yr, some others in Kg/yr
  real,dimension(maxtrace),parameter :: emis_unit = (/ &
      1.0e-9, 1.0e-9, 1.0e-9, 1.0e-9, 1.0e-9, 1.0e-9, 1.0e-9, 1.0e-9, 1.0e-9, 1.0e-9, 1.0e-9, 1.0e-9 /)
  character(len=2), dimension(maxtrace), parameter :: emis_unit_name = (/ &
      'Tg', 'Tg', 'Tg', 'Tg', 'Tg', 'Tg', 'Tg', 'Tg', 'Tg', 'Tg', 'Tg', 'Tg' /)

  !   fscale(ntrace): scaling factor for conversion of mixing ratios
  !   in kg tracer per kg air to practical mixing ratio units (e.g. ppm)
  !   In this version: ratio of molecular weight  of tracer to that of air

  real,dimension(maxtrace),parameter :: fscale = xmair/ra(:)*mixrat_unit(:)

  ! tracer indices on which dry depositions should be applied:
  ! deposition parameters:
  integer, parameter   :: ndep = 0

end module chem_param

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

  ! nmark: number of 'marked' tracers
  integer, parameter :: nmark = 3
  character(len=8), dimension(nmark) :: marknam = (/'CO2_nat ', 'CO2_ff  ', 'C_D14C  '/)

  ! ntrace: number of tracers for chemistry
  integer, parameter :: ntrace  = 3
  ! ntracet: number of transported tracers
  integer, parameter :: ntracet = 3
  ! ntrace_chem: non-transported tracers
  integer, parameter :: ntrace_chem  = ntrace-ntracet
  ! maxtrace: total number of tracers
  integer, parameter :: maxtrace = ntrace + 0
  ! max length of a tracer name
  integer, parameter :: tracer_name_len = 8
  !
  ! components numbers
  !
  integer, parameter :: ico2nat = 1
  integer, parameter :: ico2ff = 2
  integer, parameter :: icd14c = 3
  !
  ! additional fields used in chemistry routine alone
  ! (more meteo-like files in units different from #/cm3)
  !
  integer,parameter                   :: n_extra = 0
  integer,parameter                   :: nstd    = 3
  integer, dimension(nstd), parameter :: istd    = (/ico2nat,ico2ff,icd14c/)
  !
  ! species name
  !
  character*8, dimension(maxtrace) :: names = (/'CO2_nat ', 'CO2_ff  ', 'C_D14C  '/)
  !
  ! some stuff for the budgets....
  !
  integer, parameter           :: njnum = 1
  integer, parameter           :: nrdep = 0
  integer, parameter           :: nreac = 1
  integer, parameter           :: nreacw = 1
  character(len=8), dimension(njnum)  :: jnam   = (/'dummy   '/)
  character(len=8), dimension(nreacw) :: rwnam  = (/'dummy   '/)
  character(len=8), parameter :: ratnam(nreac) = (/ 'dummy   ' /)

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


  real,dimension(maxtrace),parameter :: ra = (/ xmco2 , xmco2, xmco2 /)
  real,dimension(maxtrace),parameter :: mixrat_unit = (/ 1.e6, 1.e6, 1.e6 /)
  character(len=3), dimension(maxtrace), parameter :: mixrat_unit_name = (/'ppm', 'ppm', 'ppm'/)
  ! some tracer emissions are best expressed in Tg/yr, some others in Kg/yr
  real,dimension(maxtrace),parameter :: emis_unit = (/ 1.0e-9, 1.0e-9, 1.0e-9 /)
  character(len=2), dimension(maxtrace), parameter :: emis_unit_name = (/ 'Tg', 'Tg', 'Tg' /)

  !   fscale(ntrace): scaling factor for conversion of mixing ratios
  !   in kg tracer per kg air to practical mixing ratio units (e.g. ppm)
  !   In this version: ratio of molecular weight  of tracer to that of air

  real,dimension(maxtrace),parameter :: fscale = xmair/ra(:)*mixrat_unit(:)


  ! Reactions (only CH4+OH)
!  integer, parameter                 :: nthigh = 330
!  integer, parameter                 :: ntlow = 165
!  integer, parameter                 :: ntemp = nthigh - ntlow
!  integer, parameter                 :: kch4oh = 1
!  integer, parameter                 :: iRCH4OH = 1
!  character(len=8), parameter        :: ratnam(nreac) = (/ 'RCH4OH  ' /)
!  real, dimension(nreac,ntemp)       :: rrates

  ! tracer indices on which dry depositions should be applied:
  ! deposition parameters:
  integer, parameter   :: ndep = 0
!  integer, dimension(ndep),parameter :: idep = (/ico/)

!  real, parameter  ::  ddep_diffrb(1) = (/ 1.2 /)

!  real, parameter  ::  ddep_rsoil(1) = (/ 5000.0 /)

!  real, parameter  ::  ddep_rwat(1) = (/ 1e5 /)

!  real, parameter  ::  ddep_rws(1) = (/ 1e5 /)

!  real, parameter  ::  ddep_rsnow(1) = (/ 1e5 /)

!  real, parameter  ::  ddep_rmes(1) = (/ 5000.0 /)

!  real, parameter  ::  ddep_rcut(1) = (/ 1e5 /)

!  real, parameter  ::  ddep_diffcf(1) = (/ 1.2 /)

!  ! some vd fields are copies:
!  integer, parameter  ::  vd_ncopy = 0   ! dummy
!  integer, parameter  ::  vd_copy_itarget(1) = (/ -999 /)
!  integer, parameter  ::  vd_copy_isource(1) = (/ -999 /)


end module chem_param

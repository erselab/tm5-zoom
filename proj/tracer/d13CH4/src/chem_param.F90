!### macro's ###################################################################
!
#define TRACEBACK write (gol,'("in ",a," (",a,", line",i5,")")') rname, __FILE__, __LINE__; call goErr
#define IF_NOTOK_RETURN(action) if (status/=0) then; TRACEBACK; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; TRACEBACK; action; return; end if
#include "tm5.inc"
!
!###############################################################################

module chem_param
! module cleaned to contain only the necessary information

    use binas, only : xmair

    implicit none

! define data structures
    type emis_data
        real, dimension(:,:), pointer :: surf
    end type emis_data

    type d3_data
        real, dimension(:,:,:), allocatable :: d3
    end type d3_data

    type d3_struct
        real, dimension(:,:,:), allocatable :: d3
    end type d3_struct

    type d23_data
        real, dimension(:,:), pointer :: d23
    end type d23_data

    type d2_data
        real, dimension(:), pointer :: d2
    end type d2_data

    type chem_data
        real, dimension(:,:,:,:), pointer :: rm_k
    end type chem_data

! parameters
    ! ntrace : number of tracers for chemistry
    ! ntracet : number of transported tracers
    ! ntrace_chem : non-transported tracers
    ! maxtrace : total number of tracers
    integer, parameter               :: ntrace = 2
    integer, parameter               :: ntracet = 2
    integer, parameter               :: ntrace_chem = ntrace-ntracet
    integer, parameter               :: maxtrace = ntrace

    ! tracers names and indices:
    integer, parameter                          :: tracer_name_len=8
    character*8, dimension(maxtrace), parameter :: names = (/'CH4     ','C13CH4  '/)
    integer, parameter                          :: ich4 = 1
    integer, parameter                          :: ic13ch4 = 2

    ! molar weights of components
    real, parameter :: xmh = 1.0079
    real, parameter :: xmc12 = 12.0000
    real, parameter :: xmc13 = 13.00335
    real, parameter :: xmc = 12.01115

    real, parameter :: xmch4 = xmc+4*xmh
    real, parameter :: xm13ch4 = xmc+4*xmh

    ! ra ???
    real, dimension(maxtrace), parameter        :: ra = (/xmch4, xm13ch4/)

    !   fscale(ntrace): scaling factor for conversion of mixing ratios
    !   in kg tracer per kg air to practical mixing ratio units (e.g. ppm)
    !   In this version: ratio of molecular weight  of tracer to that of air
    real, dimension(maxtrace), parameter        :: fscale = xmair/ra(:)*1.0e9  !ppb

    ! budget variables
    ! (to be checked:)
    integer, parameter                  :: nreacw = 2
    integer, parameter                  :: njnum = 1
    character(len=8), dimension(njnum)  :: jnam   = (/'dummy   '/)
    character(len=8), dimension(nreacw) :: rwnam  = (/'dummy   ','dummy   '/)
    ! (checked:)
    integer, parameter           :: nreac = 6

    ! reactions:
    ! CH4+OH, CH4+Cl, CH4+O(1D)
    integer, parameter                 :: nthigh = 330
    integer, parameter                 :: ntlow = 165
    integer, parameter                 :: ntemp = nthigh - ntlow
    integer, parameter                 :: kch4oh = 1
    integer, parameter                 :: kch4cl = 2
    integer, parameter                 :: kch4o1d = 3
    integer, parameter                 :: kc13ch4oh = 4
    integer, parameter                 :: kc13ch4cl = 5
    integer, parameter                 :: kc13ch4o1d = 6
    real, dimension(nreac,ntemp)       :: rrates
    character(len=10), parameter       :: ratnam(nreac) = (/ 'RCH4OH    ','RCH4Cl    ','RCH4O1D   ',&
                                                             'RC13CH4OH ','CR13CH4Cl ','RC13CH4O1D' /)
    
! variables
    ! (common variables to be read from rcfile, or set by other routines)

    ! kie's : read from Rcfile in chemistry_init
    real                 :: kie_13ch4_oh
    real                 :: kie_13ch4_o1d
    real                 :: kie_13ch4_cl
    real                 :: kie_13ch4_soil


! additional/redundant variables, for compatibility ...
    ! nmark: number of 'marked' tracers
    integer, parameter :: nmark = ntrace
    character(len=8), dimension(nmark) :: marknam = names

    integer, parameter                  :: nstd = ntrace
    integer, dimension(nstd), parameter :: istd = (/ich4,ic13ch4/)

end module chem_param

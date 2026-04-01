!### macro's #####################################################
!
#define IF_NOTOK_RETURN(action) if (status/=0) then; write (gol,'("in ",a)') rname; call goErr; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; write (gol,'("in ",a)') rname; call goErr; action; return; end if
!
!#################################################################

module pp_types

  use go_time,       only : T_Time_Profile, T_Time_Window
  use go_date,       only : TDate, TIncrDate

  implicit none

  public

  integer, parameter :: MAX_FILENAME_LEN = 512
  integer, parameter :: MAX_REGION_NAME_LEN = 256
  real, parameter    :: min_overlap = 1.0D-10 ! instead of checks like 'in_reg == 0.0', do 'in_reg < min_overlap'

  ! Distributing an interation between processes
  type Titer_map
    integer, allocatable    :: idx(:)
    integer                 :: num
    double precision        :: burden
  end type Titer_map

  ! Mapping of state vector space on lat-lon grid, for one optimized category
  type Tvec2ll
     integer                       :: region    ! region
     integer                       :: i         ! longitude grid cell number
     integer                       :: j         ! latitude grid cell number
     real                          :: lon       ! longitude
     real                          :: lat       ! latitude
  end type Tvec2ll

  type Tregion_data
     integer, allocatable   :: zoomed(:,:)
     integer, allocatable   :: edge(:,:)
     integer                :: n_hor
  end type Tregion_data

  !! Info for rectangular regions
  !type Treg_rect_info
     !character(len=64)             :: name
     !real                          :: lon1  ! western longitude boundary
     !real                          :: lon2  ! eastern
     !real                          :: lat1  ! southern latitude
     !real                          :: lat2  ! northern
  !end type Treg_rect_info

  type Treg_transcom_info
    character(len=MAX_REGION_NAME_LEN) :: reg_transcom_name  ! name of this region
    integer           :: n_transcom         ! the index of this region
    real, allocatable :: inreg(:,:)         ! for each i_hor, the overlap with this region (extra dimension is for land-only, ocean-only and mixed pixel types)
    real              :: reg_area           ! area of this region
    integer(1)        :: land_oce           ! whether this region is purely land (1), purely ocean (0), or mixed/unknown
  end type Treg_transcom_info

  ! How do we hold emissions? I have decided to create an array of dimension n_hor.
  ! For each i_hor, the element will be a structure containing the number of categories,
  ! and n_cat different time series, each time series containing the time windows and
  ! emissions for that time window. This is the only sane way to handle different
  ! time resolutions for different categories.
  type Ttime_series_cat
    ! This is a structure to handle the emission time series at a single grid box
    ! for a single category. Accordingly, it should have the emission data and
    ! the time series.
    real, allocatable, dimension(:) :: emis_data
    type(T_Time_Profile), pointer   :: time_prof
    type(T_Em_Cat_Info), pointer    :: cat_info
  end type Ttime_series_cat

  ! The following structure holds the emission data for a single tracer for the
  ! entire inversion time window.
  type Temis_data_per_tracer
    integer                                           :: n_cat
    type(Ttime_series_cat), allocatable, dimension(:) :: cat_data
  end type Temis_data_per_tracer

  type Temis_data
    integer                                           :: ntrace, region
    character(len=8)                                  :: name
    type(Temis_data_per_tracer), allocatable          :: tracer(:)
  end type Temis_data

  type Teigensystem
    integer                       :: n_eigen
    real, allocatable             :: eigvals(:)
    type(Temis_data), allocatable :: eigvecs(:,:) ! n_eigen x n_hor
  end type Teigensystem

  ! Each tracer can have a different set of time aggregation windows
  type Tagg_period_per_tracer
    character(len=80)               :: name
    real, allocatable               :: frac(:,:) ! n_agg_time x n_period(cat)
    type(T_Time_Profile), pointer   :: time_prof
    ! For each aggregation time in n_agg_time, store the indices of 1, ... n_period(cat) that contribute to that aggregation time
    type(Titer_map), allocatable    :: agg_time(:) ! dimension n_agg_time
  end type Tagg_period_per_tracer

  type Tagg_period
    integer                                     :: ntrace
    character(len=8)                            :: name
    type(Tagg_period_per_tracer), allocatable   :: cat(:)
  end type Tagg_period

  type T_Em_Cat_Info
    ! category name:
    character(len=80)               :: name         ! name of category
    ! temporal resolution:
    character(len=16)               :: treskey      ! 'monthly', ...
    type(T_Time_Profile)            :: time_profile ! time resolution, intervals, etc
    real                            :: error        ! standard deviation (% of mean)
    ! horizontal correlation:
    real                            :: corlen       ! spatial correl length (km)
    character(len=1)                :: corchoice    ! type of spatial corr
    ! temporal correlation:
    real                            :: tau          ! temporal correl length (months)
    character(len=1)                :: tauchoice    ! type of temporal corr
    ! horizontal correlation files/matrices
    character(len=MAX_FILENAME_LEN) :: bh_fname     ! file name containing the Bh matrix
    real, pointer                   :: bh_data(:,:) ! pointer to the bh matrix for this category

    integer, pointer                :: ihor_cat(:)  ! pointer to the ihor_cat for this category
    logical                         :: optimize     ! is this category optimized?
    integer                         :: land_oce     ! 1 = pure land, 0 = pure ocean, 2 = mixed/unknown
    real, pointer                   :: bt_data(:,:) ! pointer to the bt matrix for this category
    real, pointer                   :: in_period(:,:) ! given a set of time aggregation periods, define their fractional contributions from this time profile
    real, pointer                   :: in_period_dual(:,:) ! similar to in_period, but for evaulating cross-tracer correlations
    real, pointer                   :: in_period_corr(:,:) ! similar to in_period, but for evaluating within-tracer correlations
    real, pointer                   :: in_period_grid(:,:) ! similar to in_period, but for evaluating aggregates over rectangular grids
    integer                         :: cat_num      ! should be a number between 1 and n_unique_cats (based on category name)
    integer                         :: temp_cat_num, spat_cat_num ! simular to unique_cat_num, but based on temporal and spatial correlation structure
  end type T_Em_Cat_Info

  ! Information on tracer (name, emissions, emission categories)
  type T_tracer_info
    character(len=8)                :: name          ! tracer name
    integer                         :: n_cat         ! number of categories per region
    type(T_Em_Cat_Info),allocatable :: cat(:)
    end type T_Tracer_info

  type T_tracers_info
    type(T_tracer_info),allocatable :: tracer(:)
  end type T_tracers_info

  type Tcat_numbers
    integer, allocatable            :: ncat(:) ! for each zoom region, how many categories are there?
  end type Tcat_numbers

  type Tvar4d_info
    integer                         :: nregions, ntracers
    character(len=256)              :: zoom_def_name ! such as 'equatorial_asia' or 'glb6x4'
    character(len=64), allocatable  :: region_name(:)
    integer, allocatable            :: im(:), jm(:)   ! # lon / lat grid points
    integer, allocatable            :: xref(:), yref(:), tref(:) ! refinement factors
    integer, allocatable            :: xbeg(:), xend(:), ybeg(:), yend(:) !
    real                            :: dx, dy           ! base resolution
    integer                         :: n_hor
    type(Tcat_numbers), allocatable :: tracer(:)
    type(T_Time_Window)             :: var4d_times ! start and end times of var4d
    logical, allocatable            :: optimize(:) ! dimension ntrace, keeps track of whether a tracer is optimized anywhere
  end type Tvar4d_info

  ! structures for storing correlations
  ! there will be one of these objects per category to be optimized, since each category can have a different n_hor
  type Tcorr_space_tracer
    logical                         :: file_exists ! whether the Bh file already exists for this correlation choice or not
    real, allocatable               :: bh(:,:) ! n_hor(categ) x n_hor(categ)
    integer, allocatable            :: ihor_cat(:) ! dimension n_hor(global), gives mapping from i_hor(global) to i_hor(categ)
    character(len=MAX_FILENAME_LEN) :: bh_fname, vec2ll_fname
    real                            :: hcorlen ! 100.0, 500.0, etc.
    character(len=1)                :: hcortyp ! 'g', 'e'
    character(len=80)               :: catname ! 'natural', 'biomass burning', etc.
    logical, allocatable            :: regions_included(:) ! regions which have this category will be 'true'
  end type Tcorr_space_tracer

  type Tcorr_space
    type(Tcorr_space_tracer), allocatable   :: cat(:)
  end type Tcorr_space

  type Tcorr_time_tracer
    integer           :: n_time, tracnum
    real, allocatable :: bt(:,:)  ! n_time(cat) x n_time(cat)
    real              :: tcorlen
    character(len=1)  :: tcortyp
    character(len=80) :: catname ! 'natural', 'biomass burning', etc.
  end type Tcorr_time_tracer

  type Tcorr_time
    type(Tcorr_time_tracer), allocatable    :: cat(:)
  end type Tcorr_time

  type Tcat_names
    character(len=120), allocatable :: cat_name(:)
  end type Tcat_names

  type Tcat_optimize
    logical, allocatable    :: optim(:)
  end type Tcat_optimize

  type Tcor_choice
    character(len=1), allocatable   :: choice(:) ! 'e', 'g', 'r' etc.
  end type Tcor_choice

  type Tcor_len
    real, allocatable               :: length(:) ! 1000.0, 500.0, etc.
  end type Tcor_len

  ! Info for time aggregations
  type Tagg_time_info_per_tracer
    type(TDate) :: t_start, t_end
    real        :: dt_day, dt_sec
    ! We will use this for storing cross-tracer aggregation times as well, so we need an integer which points to the correct
    ! single-tracer aggregation time window.
    integer, allocatable :: ip(:)
  end type Tagg_time_info_per_tracer

  type Tagg_time_info
    type(Tagg_time_info_per_tracer), allocatable   :: agg_times(:)
  end type Tagg_time_info

! For grid scale aggregation, we need to define a structure that can hold
! (a) The grid defintion, i.e., the lat/lon extents and divisions
! (b) For each pixel in the 2D grid, a list of indices between 1 and n_hor which overlap with that pixel,
!     and the fractional contribution of those indices to that pixel (the equivalent of inreg)
! (c) Arrays to hold the prior and posterior emissions, as well as their errors
  type Tpixel_grid
    ! Information for each pixel in the grid
    integer                 :: num_indices
    integer, allocatable    :: indices(:) ! The indices between 1 and n_hor which contribute to this pixel
    real, allocatable       :: ovlap(:)   ! and their fractional contributions
  end type Tpixel_grid

  type Tgrid_emis_tracer
    real, allocatable, dimension(:,:,:) :: prior_emis, poste_emis, prior_err, poste_err ! num_lon x num_lat x (n_unique_cats+1)
  end type Tgrid_emis_tracer

  type Tgrid_emis
    real                            :: latmin, latmax, lonmin, lonmax, dlat, dlon
    integer                         :: num_lat, num_lon
    type(Tpixel_grid), allocatable  :: inpixel(:,:)
    real, allocatable               :: area(:,:) ! num_lat x num_lon, area of each pixel in m^2
    type(TDate)                     :: t_start, t_end
    real                            :: dt_day, dt_sec
    type(Tgrid_emis_tracer), allocatable    :: flux(:) ! dimension num_tracers
  end type Tgrid_emis
! In the rc file, we will define a set of grids over which to aggregate. Each grid will have a lat/lon extent and division
! specification, as well as a time interval specified. For example, if we want emissions on a 1x1 grid over Jan 2010 and the
! entire 2010, we will need to define two grids, not one.

  type Tpaths
    character(len=MAX_FILENAME_LEN) :: var4d_datadir   ! 4D-Var files
    character(len=MAX_FILENAME_LEN) :: corr_datadir    ! spatial correlation files
    character(len=MAX_FILENAME_LEN) :: outputdir       ! output directory
    character(len=MAX_FILENAME_LEN) :: optim_filename  ! optimized_state.nc4
  end type Tpaths

  type Tvpp_tasks
    logical :: apri         ! calculate a priori emissions and errors
    logical :: apos         ! calculate a posteriori emissions
    logical :: apricov      ! calculate a priori error
    logical :: aposcov      ! calculate a posteriori error
    logical :: region       ! calculate aggregated errors per region
    logical :: full_cov     ! calculate the full covariance matrix, not just the diagonal part
    logical :: crosstracer  ! calculate cross-tracer correlations
    logical :: grid         ! aggregations over rectangular grids
    logical :: read_cov_mat ! whether to read lateral and temporal covariance matrices or not
  end type Tvpp_tasks

  ! Output fields
  type Tcov_output
    real, dimension(:,:,:), allocatable :: d3
  end type Tcov_output

  type Tcorr_output
    real, dimension(:,:,:,:), allocatable   :: d4
  end type Tcorr_output

end module pp_types

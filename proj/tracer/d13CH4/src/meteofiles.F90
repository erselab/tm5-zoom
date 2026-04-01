!###############################################################################
!
! calls to ReadSurfaceField from:
!   diffusion.F90
!   dry_deposition_cbm4.F90
!   sources_sinks_cbm4.F90
!
!### macro's ###################################################################
!
#define TRACEBACK write (gol,'("in ",a," (",a,", line",i5,")")') rname, __FILE__, __LINE__; call goErr
#define IF_NOTOK_RETURN(action) if (status/=0) then; TRACEBACK; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; TRACEBACK; action; return; end if
#include "tm5.inc"
!
!
!###############################################################################

module meteofiles

  use GO, only : gol, goPr, goErr
  use Dims, only : nregions
  use TMM , only : TtmMeteo

  use TM5_Geometry, only : lli, lli_1x1
  use TM5_Geometry, only : levi, levi_ec, levi_tm60

  implicit none

  
  ! --- in/out ----------------------------------------

  private

  public  ::  MeteoFiles_Init, MeteoFiles_Done
  public  ::  tmmd
  public  ::  tmm_output
  public  ::  sourcekey
  public  ::  destkey
  public  ::  sourcekey_glb1x1
  public  ::  sourcekey_glb1x1_an
  public  ::  lli, lli_1x1
  public  ::  levi, levi_ec, levi_tm60
  public  ::  ReadSurfaceField

  
  ! --- const ------------------------------------------
  
  ! module name
  character(len=*), parameter  ::  mname = 'MeteoFiles'  

  ! --- var -----------------------------------
  
  ! Write out meteo?
  logical, save                ::  tmm_output

  ! Interface to TM meteo data
  type(TtmMeteo), save         ::  tmmd 

  ! source key
  character(len=120)            ::  sourcekey(nregions)
  character(len=120)            ::  destkey(nregions)
  character(len=120)            ::  sourcekey_glb1x1
  character(len=120)            ::  sourcekey_glb1x1_an



contains


  ! ============================================================

  subroutine MeteoFiles_Init( status )

    use GO         , only : ReadRc
    use TMM        , only : Init
    use Dims       , only : region_name
    use global_data, only : rcF

    ! --- in/out -------------------------------
        
    integer, intent(out)         ::  status
    
    ! --- const ----------------------------------
    
    character(len=*), parameter  ::  rname = mname//'/MeteoFiles_Init'
    
    ! --- local ----------------------------
    
    integer            ::  n

    ! --- begin ----------------------------
    
    ! setup interface to TM meteo:
    call Init( tmmd, rcF, status )
    IF_NOTOK_RETURN(status=1)
    
    ! read settings from rcfile


    call ReadRc( rcF, 'tmm.output', tmm_output, status, default = .false.)
    IF_NOTOK_RETURN(status=1)
    do n = 1, nregions
      call ReadRc( rcF, 'tmm.sourcekey.'//region_name(n), sourcekey(n), status )
      IF_NOTOK_RETURN(status=1)
      if (tmm_output) then 
         call ReadRc( rcF, 'tmm.destkey.'//trim(region_name(n))//'.ml', destkey(n), status )
         IF_NOTOK_RETURN(status=1)
      endif
    end do
    call ReadRc( rcF, 'tmm.sourcekey.glb1x1', sourcekey_glb1x1, status )
    IF_NOTOK_RETURN(status=1)
    call ReadRc( rcF, 'tmm.sourcekey.glb1x1.an', sourcekey_glb1x1_an, status )
    IF_NOTOK_RETURN(status=1)

    ! ok
    status = 0

  end subroutine MeteoFiles_Init


  ! ***


  subroutine MeteoFiles_Done( status )

    use TMM , only : Done

    ! --- in/out -------------------------------
        
    integer, intent(out)         ::  status
    
    ! --- const ----------------------------------
    
    character(len=*), parameter  ::  rname = mname//'/MeteoFiles_Done'
    
    ! --- local ----------------------------------
    
    ! --- begin ----------------------------

    ! interface to TM meteo:
    call Done( tmmd, status )
    IF_NOTOK_RETURN(status=1)
    
    ! ok
    status = 0

  end subroutine MeteoFiles_Done


  ! ===================================================================
  

  subroutine ReadSurfaceField( field, fieldname, idater, dhour, status )
  
    use GO , only : TDate, NewDate, IncrDate, operator(+)
    use GO , only : wrtgol, AnyDate
    use GO , only : Get_Begin_Of, Get_End_Of
    use TMM, only : ReadField
    use TMM, only : TMeteoInfo

    ! --- in/out ------------------------------------
    
    real, intent(out)               ::  field(:,:)
    character(len=*), intent(in)    ::  fieldname
    integer, intent(in)             ::  idater(6)
    integer, intent(in)             ::  dhour
    integer, intent(out)            ::  status
    
    ! --- const -------------------------------------
    
    character(len=*), parameter  ::  rname = mname//'/ReadSurfaceField'
    
    ! --- local ------------------------------------

    type(TDate)             ::  t1, t2
    integer                 ::  fcday

    character(len=120)      ::  sourcekey_tmp
    type(TDate)             ::  t1_tmp, t2_tmp
    type(TMeteoInfo)        ::  tmi
    character(len=32)       ::  unit

    ! --- begin -----------------------------------

    ! set times to t1+[0,6]
    t1 = NewDate( time6=idater )
    t2 = t1 + IncrDate( hour=dhour )
    fcday = 0
    
    ! info ...
    !write (*,'(a,": reading ",a)') rname, fieldname
    !call wrtgol( rname//': t1 = ', t1 ); call goPr
    !call wrtgol( rname//': t2 = ', t2 ); call goPr
    
    ! defaults:
    sourcekey_tmp = trim(sourcekey_glb1x1)
    t1_tmp = t1
    t2_tmp = t2
    
    ! overwrite some values:
    select case ( fieldname )
      case ( 'lsm', 'oro' )
        sourcekey_tmp = trim(sourcekey_glb1x1_an)
        if ( sourcekey_tmp(1:3) == 'tm5' ) then
          t1_tmp = AnyDate()
          t2_tmp = AnyDate()
        end if
      case ( 'cvl','cvh','sr' )
        sourcekey_tmp = trim(sourcekey_glb1x1_an)
        if ( sourcekey_tmp(1:3) == 'tm5' ) then
          t1_tmp = Get_Begin_Of( t1, 'day' )
          t2_tmp = Get_End_Of( t1, 'day' )
        end if
      case ( 'srols' )
        sourcekey_tmp = trim(sourcekey_glb1x1_an)
        if ( sourcekey_tmp(1:6) == 'tm5-nc' ) then
          t1_tmp = Get_Begin_Of( t1, 'month' )
          t2_tmp = Get_End_Of( t1, 'month' )
        end if
      case ( 'tv01','tv02','tv03','tv04','tv05','tv06','tv07','tv08','tv09','tv10', &
             'tv11','tv12','tv13','tv14','tv15','tv16','tv17','tv18','tv19','tv20')
        sourcekey_tmp = trim(sourcekey_glb1x1_an)
        if ( sourcekey_tmp(1:3) == 'tm5' ) then
          t1_tmp = Get_Begin_Of( t1, 'day' )
          t2_tmp = Get_End_Of( t1, 'day' )
        end if
    end select
    
!    write (gol,'(a,": sourcekey = ",a)') rname, trim(sourcekey_tmp); call goPr

    ! set unit:
    select case ( trim(fieldname) )
      case ( 'oro'   ) ; unit = 'm m/s2'
      case ( 'lsm'   ) ; unit = '%'
      case ( 'sr'    ) ; unit = 'm'
      case ( 'srols' ) ; unit = 'm'
      case ( 'u10m'  ) ; unit = 'm/s'
      case ( 'v10m'  ) ; unit = 'm/s'
      case ( 'sshf'  ) ; unit = 'W/m2'
      case ( 'slhf'  ) ; unit = 'W/m2'
      case ( 'ewss'  ) ; unit = 'N/m2'
      case ( 'nsss'  ) ; unit = 'N/m2'
      case ( 'cp'    ) ; unit = 'm/s'
      case ( 'lsp'   ) ; unit = 'm/s'
      case ( 'blh'   ) ; unit = 'm'
      case ( 'cvl'   ) ; unit = 'unknown'
      case ( 'cvh'   ) ; unit = 'unknown'
      case ( 'ci'    ) ; unit = '0-1'
      case ( 'sd'    ) ; unit = 'm'
      case ( 'swvl1' ) ; unit = 'm3/m3'
      case ( 't2m'   ) ; unit = 'K'
      case ( 'd2m'   ) ; unit = 'K'
      case ( 'src'   ) ; unit = 'm'
      case ( 'ssr'   ) ; unit = 'W/m2'
      case default
        if (fieldname(1:2) == 'tv') then
          unit = '%'
        else
          write (gol,'("no unit defined for field `",a,"`")') trim(fieldname); call goErr
          TRACEBACK; status=1; return
        endif
    end select
    
    ! read surface field from data base:
    call ReadField( tmmd, trim(sourcekey_tmp), fieldname, trim(unit), &
                          t1_tmp, t1_tmp, t2_tmp, &
                          lli_1x1, 'n', field, tmi,status )
    if (status/=0) then; write (*,'("ERROR in ",a)') rname; return; end if

#ifdef with_integer_percent
    ! adhoc conversions ...
    select case ( trim(fieldname) )
      case ( 'lsm'   )
        ! round to integers, othwise fields differ when
        ! reading from netcdf instead of hdf due to
        ! conversion from '%' to '1' to follow cf-conventions:
        field = nint( field )  ! %
    end select
#endif

    ! ok
    status = 0

  end subroutine ReadSurfaceField


end module meteofiles



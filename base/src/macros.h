#define PRINTLINE write(gol, '("Executed line ", i6, " in file ", a)') __LINE__, __FILE__; call goPr
#define TRACEBACK write (gol,'("in ",a," (",a,", line",i5,")")') rname, __FILE__, __LINE__; call goErr
#define IF_NOTOK_RETURN(action) if (status/=0) then; TRACEBACK; action; return; end if
#define IF_ERROR_RETURN(action) if (status> 0) then; TRACEBACK; action; return; end if
#define IF_NOTOK_STOP if (status/=0) then; TRACEBACK; stop; end if

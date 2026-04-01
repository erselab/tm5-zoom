#include "tm5.inc"
module legacy
    ! Here I put some variables that are needed by the d13C-CH4 project but that are no longer present in the main code
    ! and that cannot be avoided without serious rewritting

    implicit none
    public

    integer :: nsrce=24*3600
end module legacy

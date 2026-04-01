program main

use m1qn3_interface,       only : init_M1QN3, simul_M1QN3, done_M1QN3
use m1qn3_interface,       only : indic, df1, dxmin, epsg, imode, omode, m1qn3_cold
use m1qn3_interface,       only : iz, nrz, rz, m1qn3_df1, n_state
use m1qn3_interface,       only : init_state_vec, J_tot, init_grad, io
use m1qn3_core,            only : m1qn3, euclid, ctcabe, ctonbe

implicit none

real              :: cost
real, allocatable :: g_c(:), x_c(:)

call init_M1QN3

allocate(g_c(n_state))
allocate(x_c(n_state))

cost = J_tot
df1  = J_tot/m1qn3_df1    ! expected reduction factor
x_c  = init_state_vec
g_c  = init_grad

deallocate(init_state_vec)
deallocate(init_grad)

!df1 = sqrt(dot_product(g_c,g_c))/10.0

write(io,*) '!==================='
write(io,*) '! M1QN3 minimization'
write(io,*) '!==================='

call m1qn3(simul_M1QN3, euclid, ctonbe, ctcabe, n_state, &
             x_c, cost, g_c, dxmin, df1, epsg, &
             imode, omode, iz, rz, nrz, indic)!, izs, rzs, dzs)

J_tot = cost

if ( omode == 1 ) then
    call simul_M1QN3(indic, n_state, x_c, cost, g_c, 3)!izs, rzs, dzs, 3 )
else if ( omode == 4 .or. omode == 5 ) then
    call simul_M1QN3(indic, n_state, x_c, cost, g_c, 2)!izs, rzs, dzs, 2 )
else
    write(0,'("m1qn3 exits with wrong omode => trouble...:", i5)') omode
    stop 5
end if

call done_M1QN3

end program main

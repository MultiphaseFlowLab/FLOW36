subroutine read_fields(nstep)

use commondata
implicit none
integer :: nstep
character(len=8) :: numfile

 write(numfile,'(i8.8)') nstep
 open(66,file='../results/phi_'//numfile//'.dat',access='stream',status='old',form='unformatted',convert='little_endian')
 read(66) phi
 close(66,status='keep')

return
end



subroutine read_grid

use commondata
implicit none

 open(1,file='../results/x.dat',form='unformatted',access='stream',status='old',convert='little_endian')
 read(1) x
 close(1,status='keep')

 open(2,file='../results/y.dat',form='unformatted',access='stream',status='old',convert='little_endian')
 read(2) y
 close(2,status='keep')

 open(3,file='../results/z.dat',form='unformatted',access='stream',status='old',convert='little_endian')
 read(3) z
 close(3,status='keep')

 write(*,'(a,2(f9.4),a)') 'x range: ',x(1),x(nx),' (outer units)'
 write(*,'(a,2(f9.4),a)') 'y range: ',y(1),y(ny),' (outer units)'
 write(*,'(a,2(f9.4),a)') 'z range: ',z(1),z(nz),' (outer units)'

return
end

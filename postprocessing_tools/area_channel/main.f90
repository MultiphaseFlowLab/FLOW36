program area_channel
! Serial program to compute the interfacial area in the channel, A = int |grad(phi)| dV / 2
! output: ./output/area.dat (iteration, t+, area within the interface band, area without mask)
use commondata
implicit none
integer :: i

call read_input

allocate(x(nx),y(ny),z(nz))
allocate(phi(nx,nz,ny))

call read_grid

open(42,file='./output/area.dat',status='replace',form='formatted')
 write(42,'(a16,3(2x,a18))') 'iteration','t^+','area','area_nomask'
close(42,status='keep')

do i=nstart,nend,dump
  write(*,'(1x,a,i8,a,i8)') 'Step ',i,' out of ',nend
  call read_fields(i)
  call compute_area(i)
enddo

deallocate(x,y,z,phi)

end program area_channel

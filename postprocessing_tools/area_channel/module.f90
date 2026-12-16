module commondata
 implicit none
 integer :: nx, ny, nz
 integer :: nstart, nend, dump
 double precision :: re, dt
 double precision :: band   ! only points with |phi| < 1-2*band are counted in the area
 double precision, allocatable, dimension(:,:,:) :: phi
 double precision, allocatable, dimension(:) :: x, y, z
end module commondata

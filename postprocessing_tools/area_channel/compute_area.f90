subroutine compute_area(nstep)
 ! Interfacial area A = int |grad(phi)| dV / 2
 ! phi goes from -1 to +1 across the interface, so the integral of |grad(phi)| along the
 ! normal is 2 and the volume integral of |grad(phi)|/2 gives the interface area.
 ! Small fluctuations of phi away from the interface also contribute to |grad(phi)|: the area
 ! is therefore computed only in the interface band, |phi| < 1-2*band. Across the band the
 ! integral of |grad(phi)| along the normal is 2*(1-2*band), for any monotonic profile, so the
 ! result is divided by 2*(1-2*band). The unmasked value is also written, as a check.
 ! phi(nx,nz,ny), physical space
 ! x,y: periodic, second-order central differences on the uniform grid
 ! z  : Chebyshev-Gauss-Lobatto points, second-order three-point differences on the
 !      non-uniform grid, one-sided at the walls; trapezoidal weights for the integral
 use commondata
 implicit none
 integer :: nstep
 integer :: i,j,k,ip,im,jp,jm
 double precision :: dx,dy,h1,h2,wz(nz)
 double precision :: dphidx,dphidy,dphidz,gradphi
 double precision :: area,areak,area0,area0k,phimax

 dx=x(2)-x(1)
 dy=y(2)-y(1)
 wz(1)=0.5d0*abs(z(2)-z(1))
 wz(nz)=0.5d0*abs(z(nz)-z(nz-1))
 do k=2,nz-1
   wz(k)=0.5d0*abs(z(k+1)-z(k-1))
 enddo
 phimax=1.0d0-2.0d0*band
 h1=1.0d0
 h2=1.0d0

 area=0.0d0
 area0=0.0d0
 do k=1,nz
   if(k.gt.1 .and. k.lt.nz)then
     h1=z(k)-z(k-1)
     h2=z(k+1)-z(k)
   endif
   areak=0.0d0
   area0k=0.0d0
   do j=1,ny
     jp=j+1
     jm=j-1
     if(jp.gt.ny) jp=1
     if(jm.lt.1)  jm=ny
     do i=1,nx
       ip=i+1
       im=i-1
       if(ip.gt.nx) ip=1
       if(im.lt.1)  im=nx
       dphidx=(phi(ip,k,j)-phi(im,k,j))/(2.0d0*dx)
       dphidy=(phi(i,k,jp)-phi(i,k,jm))/(2.0d0*dy)
       if(k.eq.1)then
         dphidz=(phi(i,2,j)-phi(i,1,j))/(z(2)-z(1))
       elseif(k.eq.nz)then
         dphidz=(phi(i,nz,j)-phi(i,nz-1,j))/(z(nz)-z(nz-1))
       else
         dphidz=(h1*h1*phi(i,k+1,j)-h2*h2*phi(i,k-1,j)+(h2*h2-h1*h1)*phi(i,k,j))/(h1*h2*(h1+h2))
       endif
       gradphi=sqrt(dphidx**2+dphidy**2+dphidz**2)
       area0k=area0k+gradphi
       if(abs(phi(i,k,j)).lt.phimax) areak=areak+gradphi
     enddo
   enddo
   area =area +areak *dx*dy*wz(k)
   area0=area0+area0k*dx*dy*wz(k)
 enddo
 area =area/(2.0d0*phimax)
 area0=area0/2.0d0

 write(*,'(2x,a,es16.8,a,es16.8,a)') 'Interfacial area: ',area,'   (no mask: ',area0,')'

 open(42,file='./output/area.dat',access='append',form='formatted',status='old')
  write(42,'(i16,3(2x,es18.10))') nstep,dble(nstep)*dt*re,area,area0
 close(42,status='keep')

 return
end subroutine compute_area

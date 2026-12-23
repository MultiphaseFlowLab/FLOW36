module fftx_bwd_module
implicit none
contains
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
subroutine fftx_bwd(uc,ur,aliasing)

#define openaccflag openacccompflag
#if openaccflag == 0
use fftw3
#endif
#if openaccflag == 1
use cufft
use openacc
use cufftplans
#endif

implicit none
! aliasing: not used here, the x modes above nk are never stored
integer :: aliasing,nx,npy,npz,nk
real(c_double), dimension(:,:,:) :: ur
real(c_double), dimension(:,:,:,:) :: uc
complex(c_double_complex), allocatable, save :: wt(:,:,:)

!! get dimensions
nx=size(ur,1)
npz=size(ur,2)
npy=size(ur,3)
! modes stored (dealiased, nkx or nkxpsi)
nk=size(uc,1)
!! temp for storing complex fft results
! persistent work arrays (allocated once; managed memory: no allocation, first-touch
! page faults or free at every call); reallocated only if the shape changes
if(allocated(wt))then
 if(any(shape(wt).ne.[nx/2+1,npz,npy])) deallocate(wt)
endif
if(.not.allocated(wt)) allocate(wt(nx/2+1,npz,npy))
#if openaccflag == 0
wt(1:nk,1:npz,1:npy)=dcmplx(uc(1:nk,1:npz,1:npy,1),uc(1:nk,1:npz,1:npy,2))
wt(nk+1:nx/2+1,1:npz,1:npy)=(0.0d0,0.0d0)

call fftw_execute_dft_c2r(plan_x_bwd,wt,ur)

ur=ur/dble(nx)
#endif


#if openaccflag == 1
!$acc data copyin(uc) create(wt) copyout(ur)
!$acc kernels
wt(1:nk,1:npz,1:npy)=dcmplx(uc(1:nk,1:npz,1:npy,1),uc(1:nk,1:npz,1:npy,2))
wt(nk+1:nx/2+1,1:npz,1:npy)=(0.0d0,0.0d0)
!$acc end kernels
!$acc host_data use_device(wt,ur)
gerr=gerr+cufftExecZ2D(cudaplan_x_bwd,wt,ur)
!$acc end host_data
!$acc end data
!$acc kernels
ur=ur/dble(nx)
!$acc end kernels
#endif

! wt kept allocated for the next call
end subroutine


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
subroutine fftx_bwd_fg(uc,ur,aliasing)

#define openaccflag openacccompflag
#if openaccflag == 0
use fftw3
#endif
#if openaccflag == 1
use cufft
use openacc
use cufftplans
#endif

implicit none
! aliasing: not used here, the x modes above nk are never stored
integer :: aliasing,nx,npy,npz,nk
real(c_double), dimension(:,:,:) :: ur
real(c_double), dimension(:,:,:,:) :: uc
complex(c_double_complex), allocatable :: wt(:,:,:)

!! get dimensions
nx=size(ur,1)
npz=size(ur,2)
npy=size(ur,3)
! modes stored (dealiased, nkx or nkxpsi)
nk=size(uc,1)
!! temp for storing complex fft results
allocate(wt(nx/2+1,npz,npy))

#if openaccflag == 0
wt(1:nk,1:npz,1:npy)=dcmplx(uc(1:nk,1:npz,1:npy,1),uc(1:nk,1:npz,1:npy,2))
wt(nk+1:nx/2+1,1:npz,1:npy)=(0.0d0,0.0d0)

call fftw_execute_dft_c2r(plan_x_bwd_fg,wt,ur)

ur=ur/dble(nx)
#endif

#if openaccflag == 1
!$acc data copyin(uc) create(wt) copyout(ur)
!$acc kernels
wt(1:nk,1:npz,1:npy)=dcmplx(uc(1:nk,1:npz,1:npy,1),uc(1:nk,1:npz,1:npy,2))
wt(nk+1:nx/2+1,1:npz,1:npy)=(0.0d0,0.0d0)
!$acc end kernels
!$acc host_data use_device(wt,ur)
gerr=gerr+cufftExecZ2D(cudaplan_x_bwd_fg,wt,ur)
!$acc end host_data
!$acc kernels
ur=ur/dble(nx)
!$acc end kernels
!$acc end data
#endif

deallocate(wt)
end subroutine
end module

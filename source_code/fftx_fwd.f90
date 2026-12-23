module fftx_fwd_module
implicit none
contains
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
subroutine fftx_fwd(u,uc,aliasing)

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
integer :: aliasing,nx,npz,npy,nk
real(c_double), dimension(:,:,:) :: u
real(c_double), dimension(:,:,:,:) :: uc
complex(c_double_complex), allocatable, save :: wt(:,:,:)

!! get dimensions
nx=size(u,1)
npz=size(u,2)
npy=size(u,3)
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
call fftw_execute_dft_r2c(plan_x_fwd,u,wt)

uc(1:nk,1:npz,1:npy,1)=dble(wt(1:nk,1:npz,1:npy))
uc(1:nk,1:npz,1:npy,2)=aimag(wt(1:nk,1:npz,1:npy))
#endif


#if openaccflag == 1
!$acc data copyin(u)  create(wt) copyout(uc)
!$acc host_data use_device(u,wt)
gerr=gerr+cufftExecD2Z(cudaplan_x_fwd,u,wt)
!$acc end host_data
!$acc kernels
uc(1:nk,1:npz,1:npy,1)=dble(wt(1:nk,1:npz,1:npy))
uc(1:nk,1:npz,1:npy,2)=aimag(wt(1:nk,1:npz,1:npy))
!$acc end kernels
!$acc end data
#endif

! wt kept allocated for the next call
end subroutine
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
subroutine fftx_fwd_fg(u,uc,aliasing)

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
integer :: aliasing,nx,npz,npy,nk
real(c_double), dimension(:,:,:) :: u
real(c_double), dimension(:,:,:,:) :: uc
complex(c_double_complex),  allocatable :: wt(:,:,:)

!! get dimensions (npsix, npsiy, npsiz)
nx=size(u,1)
npz=size(u,2)
npy=size(u,3)
! modes stored (dealiased, nkx or nkxpsi)
nk=size(uc,1)
!! temp for storing complex fft results
allocate(wt(nx/2+1,npz,npy))

#if openaccflag == 0
call fftw_execute_dft_r2c(plan_x_fwd_fg,u,wt)

uc(1:nk,1:npz,1:npy,1)=dble(wt(1:nk,1:npz,1:npy))
uc(1:nk,1:npz,1:npy,2)=aimag(wt(1:nk,1:npz,1:npy))
#endif


#if openaccflag == 1
!$acc data copyin(u) create(wt) copyout(wt)
!$acc host_data use_device(u,wt)
gerr=gerr+cufftExecD2Z(cudaplan_x_fwd_fg,u,wt)
!$acc end host_data
!$acc kernels
uc(1:nk,1:npz,1:npy,1)=dble(wt(1:nk,1:npz,1:npy))
uc(1:nk,1:npz,1:npy,2)=aimag(wt(1:nk,1:npz,1:npy))
!$acc end kernels
!$acc end data
#endif

deallocate(wt)
end subroutine
end module

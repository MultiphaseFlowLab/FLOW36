subroutine read_input

use commondata
implicit none
integer :: begin, finish, step, ndump

 open(unit=66,file='./input_area.f90',form='formatted',status='old',action='read')
 read(66,*) begin
 read(66,*) finish
 read(66,*) step
 read(66,*) band
 close(66)

 ! simulation parameters (only the first part of the file is needed)
 open(66,file='../sc_compiled/input.f90',form='formatted',status='old',action='read')
 read(66,*)
 read(66,*) !restart
 read(66,*) !nt_restart
 read(66,*) !in_cond
 read(66,*)
 read(66,'(i5)') nx
 read(66,'(i5)') ny
 read(66,'(i5)') nz
 read(66,*)
 read(66,'(f16.6)') re
 read(66,*) !Co
 read(66,*) !gradpx
 read(66,*) !gradpy
 read(66,*) !CPI
 read(66,*) !Re pow
 read(66,*)
 read(66,*) !Lx
 read(66,*) !Ly
 read(66,*)
 read(66,'(i8)') nstart
 read(66,'(i8)') nend
 read(66,'(i8)') ndump
 read(66,*) !sdump
 read(66,*) !dump_failure
 read(66,*) !stat_dump
 read(66,*) !stat_start
 read(66,'(es16.6)') dt
 close(66,status='keep')

 if(begin.gt.nstart) nstart=begin
 if((finish.lt.nend).and.(finish.ge.0)) nend=finish
 dump=ndump
 if(step.gt.dump) dump=step

 write(*,'(1x,a)') repeat('-',70)
 write(*,'(1x,a)') '     Interfacial area, A = int |grad(phi)| dV / 2'
 write(*,'(1x,a)') repeat('-',70)
 write(*,'(1x,a,3(i5,a))') 'Nx * Ny * Nz = ',nx,' * ',ny,' * ',nz,' '
 write(*,'(1x,a,f8.2,a,es12.4)') 'Re = ',re,'   dt = ',dt
 write(*,'(1x,a,f6.3)') 'Area from points with |phi| < ',1.0d0-2.0d0*band
 write(*,'(1x,a,i8,a,i8,a,i8)') 'from ',nstart,' to ',nend,' with step ',dump
 write(*,'(1x,a)') repeat('-',70)
 write(*,*)

return
end

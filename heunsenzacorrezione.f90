program heunconcorrezione
use mpi
implicit real*8 (a-h,o-z)

! Integration of the unstable potential in Spagnolo SciPost paper
! Algoritmo di Heun con correzione per la boundary
integer, parameter :: nd=13,nalgo=9,nr=100,nrm=2*nr+1
integer, parameter :: nito = 5, nstra = nito+1
integer :: ierr, rank, size, idum, i, jj, inner, ix, root
integer :: ninner,ncorr_local,ncorr_global
integer :: status(MPI_STATUS_SIZE)
real*8 :: dh, d1, x0, xs, dx, d0, dd, time, m, m2, l1, l2
real*8 :: levy, ran3, rnor, f0, pi, ran2
!real*8 :: residui(nalgo),resiass(nalgo), 
real*8 :: rho_local(-nr:nr,nd),rho_global(-nr:nr,nd)
real*8 :: time_local(nd),time_global(nd),ds(nd)
integer :: offset


external rnor,levy

! Function definitions
!interface
!function rnor(idum) z
!integer :: idum
!real*8 :: rnor
!end function rnor
!end interface
  ! Function definitions
f0(x) = x*x - m2


call MPI_Init(ierr)
call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
call MPI_Comm_size(MPI_COMM_WORLD, size, ierr)

root = 0
pi = 4.d0*datan(1.d0)
do ifig = 2,3

 m = 1.d0
 m2 = m*m
 rho_local = 0.d0
 rho_global = 0.d0
 do idh = 7,8
  dh = 10.d0**(-idh*0.5d0)
  idum = -17 - 1000*rank - idh*10  ! Different seed for each rank
  ncheck = 100

  do ialgo = 1,nalgo
   time_local = 0.d0
   time_global = 0.d0

   do id = 1,nd

    d1 = 10.d0**(-3.d0 + (id-1)*0.4d0)
    ds(id) = d1
    if (ifig.eq.2) then
     l1 = 0 - 0.5d0*(ialgo-1) !-4.d0
     l2 = 4.d0 ! 3.d0 + 0.5d0*(ialgo-1)
     xs = 3.d0 ! 2.15d0 ! 3.d0
    else 
     l1 = -4.d0
     l2 = 3.d0 + 0.5d0*(ialgo-1)
     xs = 3.d0 ! 2.15d0 ! 3.d0
    endif 

    alpha = 1.d0
    beta = 0.d0
    amu = 0.d0
    sigma = (dh*d1)**(1.d0/alpha)

    nave = 2000000

    dr = 10.d0/sigma
    ncorr_local = 0
    ncorr_global = 0
    do iave = 1,nave 
     x0 = xs
     time = 0.d0
     do while (x0 .le. l2 .and. x0 .ge. l1)
      wlevy = sigma*levy(alpha,1.d0,beta,amu,idum)
      x1 = x0 + dh*f0(x0) + wlevy
      time = time + dh
      x0 = 0.5d0*(x0 + dh*f0(x1)+wlevy + x1)
      irho = nint(wlevy*dr)
      if(irho.ge.-nr.and.irho.le.-nr) rho_local(irho,id) = rho_local(irho,id) + 1.d0
! Correzione L2
!      w = (sigma**2+(x1-x0)**2)/(sigma**2+(x1+x0-2*l2)**2)
!      if(ran2(idum).lt.w) then
!       x0 = l2+1.d0
!       ncorr_local = ncorr_local + 1
!      else
! Correzione L1
!       w = (sigma**2+(x1-x0)**2)/(sigma**2+(x1+x0-2*l1)**2)
!       if(ran2(idum).lt.w) then
!        x0 = l1-1.d0
!        ncorr_local = ncorr_local + 1
!       else
!        x0 = x1
!       endif
!      endif
! End correction
     enddo

     time_local(id) = time_local(id) + time-0.5d0*dh
    enddo
!    jj = 1
!    call MPI_Reduce(ncorr_local, ncorr_global, jj, MPI_INTEGER, MPI_SUM, root, MPI_COMM_WORLD, ierr)
!    if (rank==root) print *,"Numero di correzioni ", ncorr_global,ifig,idh,ialgo,id
   enddo

   call MPI_Reduce(time_local, time_global, nd, MPI_DOUBLE_PRECISION, MPI_SUM, root, MPI_COMM_WORLD, ierr)

   if (rank == root) then
    time_global = time_global/(nave*size)
   endif
   if (rank == root) then
    td = 0.5d0/m*dlog((l2-m)*(xs+m)/((l2+m)*(xs-m)))
    if (l1.lt.-m) c1 = (m/(xs-m)+0.5d0*dlog((xs-m)/(xs+m)))
    if (l1.eq.-m) c1 = (m/(xs-m)+0.5d0*dlog((xs-m)/(xs+m)))/2
    if (l1.gt.-m) c1 = 0.d0
    tmrt0 = td + c1
    do ii = 1,nd
     write(100*idh+20+10*(ifig-2)+ialgo,'(7(1x,e13.6))') ds(ii),time_global(ii),tmrt0,td,dh,l1,l2
    enddo
    write(100*idh+10*(ifig-2),'(7(1x,e13.6))') l2,time_global(1),tmrt0,td,ds(1),l1,dh
   endif
   close(100*idh+20+10*(ifig-2)+ialgo)
  enddo
 enddo
enddo

print *,"dimensioni prima = ",nrm*nd
call MPI_Reduce(rho_local, rho_global, nrm*nd, MPI_DOUBLE_PRECISION, MPI_SUM, root, MPI_COMM_WORLD, ierr)

print *,"ierr = ",ierr
if (rank==root) then
 do id = 1,nd
  do ix = -nr,nr
   write(40+id,*) ix/dr,rho_global(ix,id)/(nave*size)
  enddo
 enddo
endif

call MPI_Finalize(ierr)
end program heunconcorrezione
!
!Notes:
!
!
!
! set key autotitle columnhead
!

!To compile:

!mpif90 -O2 -o mpi\_rho mpi\_rho.f90

!To run:

!mpirun -np 4 ./mpi\_rho



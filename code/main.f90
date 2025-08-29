PROGRAM main
use, intrinsic :: iso_fortran_env, d=>real64
use header
use utils
use mpi
use fzero
implicit none
! -----------------------------------------------------------------------------
! Variables:
include "size.h"
integer :: i
real(d) :: gridk(1:Nk),gridm(1:Nm),gridk1(1:Nk1),dk1(1:Nk1),log_dK,log_dM,log_dK1
real(d) :: k0,k1,k2,Kv0(2),Kv1(2),Kv2(2),m0,o0,A0,a1,a2,p,S
real(d) :: A1lsum,A1lred,A1rred,A2lsum,A2lred,A2rred
real(d) :: intlsum,intlred,intrred
real(d) :: CL,CL_PSI,CL_ES,CL_ID
! Functions:
character(len=20) :: int2str
real(d) :: findomega
integer :: findPSI,findES,findID
! Other:
integer :: ierr,ncore,id_core,lcore ! MPI
integer :: iarray,im0,iml,ik0,ik1,ik2,iunit ! indices
! Outputs:
real(d),allocatable,dimension(:,:) :: A,At,At_PSI,At_ES,At_ID
allocate(A(Nk,Nm/ncore0))
allocate(At,At_PSI,At_ES,At_ID, mold=A)
! -----------------------------------------------------------------------------
! ! MPI
call mpi_init(ierr)
call mpi_comm_size(mpi_comm_world,  ncore,ierr)
call mpi_comm_rank(mpi_comm_world,id_core,ierr)
if (ncore/=ncore0) then
   print *, "   --> Number of cores are not consistent!"
   stop
end if
lcore=Nm/ncore
! -----------------------------------------------------------------------------
! ! Wavenumber space
log_dK =(log10(MaxK)-log10(MinK))/(Nk-1)
do i=1,Nk
	gridk(i)=10.0d0**(log10(MinK)+(i-1)*log_dK)
end do

log_dM =(log10(MaxM)-log10(MinM))/(Nm-1)
do i=1,Nk
   gridm(i)=10.0d0**(log10(MinM)+(i-1)*log_dM)
end do

log_dK1=(log10(MaxK)-log10(MinK))/(Nk1-1)
do i=1,Nk1
	gridk1(i)=10.0d0**(log10(MinK)+(i-1)*log_dK1)
end do

do i=1,Nk1-1
   dk1(i)=gridk1(i+1)-gridk1(i)
end do
dk1(Nk1)=dk1(Nk1-1)
! =============================================================================
!!                                 Iteration
! =============================================================================
call tic()
do im0=1+id_core*lcore, lcore+id_core*lcore
   iml=im0-id_core*lcore
   m0=gridm(im0)
   print *, "   --> calculating im =", im0, " on Processor #", id_core
do ik0=1,Nk
   k0=gridk(ik0)
   Kv0=(/ k0,0.d0 /)
   o0=findomega(k0,m0,p_factor,p_f,p_N) ! frequency 0
   call findGM(k0,m0,o0,A0)

   CL=0
   CL_PSI=0
   CL_ES =0
   CL_ID =0

   do ik1=1,Nk1
      k1=gridk1(ik1) ! magnitude 1
   do ik2=1,Nk1
      k2=gridk1(ik2) ! magnitude 2
      ! ------------------------------------------------------------------------
      if ((k1+k2-k0>p_error).and.(k0+k2-k1>p_error).and.(k0+k1-k2>p_error)) then
         p=(k0+k1+k2)/2
         S=sqrt(p*(p-k0)*(p-k1)*(p-k2)) ! triangle area
         a1=acos( (k0**2+k1**2-k2**2)/(2*k0*k1) ) ! angle 1
         a2=acos( (k0**2+k2**2-k1**2)/(2*k0*k2) ) ! angle 2
         Kv1=k1*(/  cos(a1), sin(a1) /) ! vector 1
         Kv2=k2*(/  cos(a2),-sin(a2) /) ! vector 2

         call setValues(o0,m0,k1,k2)

         !---------------------------------------------------------------------
         !!                  Summation interaction p2=p0-p1
         !---------------------------------------------------------------------
         call rootSum ! returns both left and right roots

         if (exist_mlsum.eq.1) then ! left root exists
            call findGM (k1,m1lsum,o1lsum,A1lsum) ! action
            call findGM (k2,m2lsum,o2lsum,A2lsum)
            call findIntSum (k0,k1,k2,Kv0,Kv1,Kv2, m1lsum,m2lsum,o0,o1lsum,o2lsum,A0,A1lsum,A2lsum,S,intlsum)

            intlsum=intlsum*2 ! Include the right root
            intlsum=intlsum*dk1(ik1)*dk1(ik2)
				CL    =CL    +intlsum
            CL_PSI=CL_PSI+intlsum*findPSI(o0,o2lsum,o1lsum,m0,m2lsum,m1lsum, ro_PSI,rm_PSI)
            CL_ES =CL_ES +intlsum*findES (o0,o2lsum,o1lsum,m0,m2lsum,m1lsum, ro_ES, rm_ES )
            CL_ID =CL_ID +intlsum*findID (o0,o2lsum,o1lsum,m0,m2lsum,m1lsum, ro_ID, rm_ID )
         endif

         !---------------------------------------------------------------------
         !!                  Reduction interaction p2=p1-p0
         !---------------------------------------------------------------------
         Kv2=-Kv2 ! vector 2
         call rootRed ! returns both left and right roots

         if (exist_mlred.eq.1) then ! left root exists
            call findGM (k1,m1lred,o1lred,A1lred) ! action
            call findGM (k2,m2lred,o2lred,A2lred)
            call findIntRed (k0,k1,k2,Kv0,Kv1,Kv2, m1lred,m2lred,o0,o1lred,o2lred,A0,A1lred,A2lred,S,intlred)

            intlred=intlred*dk1(ik1)*dk1(ik2)
				CL    =CL    +intlred
            CL_PSI=CL_PSI+intlred*findPSI(o1lred,o2lred,o0,m1lred,m2lred,m0, ro_PSI,rm_PSI)
            CL_ES =CL_ES +intlred*findES (o1lred,o2lred,o0,m1lred,m2lred,m0, ro_ES, rm_ES )
            CL_ID =CL_ID +intlred*findID (o1lred,o2lred,o0,m1lred,m2lred,m0, ro_ID, rm_ID )
         endif

         if (exist_mrred.eq.1) then ! right root exists
            call findGM (k1,m1rred,o1rred,A1rred) ! action
            call findGM (k2,m2rred,o2rred,A2rred)
            call findIntRed (k0,k1,k2,Kv0,Kv1,Kv2, m1rred,m2rred,o0,o1rred,o2rred,A0,A1rred,A2rred,S,intrred)

				intrred=intrred*dk1(ik1)*dk1(ik2)
            CL    =CL    +intrred
            CL_PSI=CL_PSI+intrred*findPSI(o1rred,o0,o2rred,m1rred,m0,m2rred, ro_PSI,rm_PSI)
            CL_ES =CL_ES +intrred*findES (o1rred,o0,o2rred,m1rred,m0,m2rred, ro_ES, rm_ES )
            CL_ID =CL_ID +intrred*findID (o1rred,o0,o2rred,m1rred,m0,m2rred, ro_ID, rm_ID )
         endif

      end if ! triangle condition
   end do ! end ik2
   end do ! end ik1
   ! ------------------------------------------------------
   A     (ik0,iml)=A0
   At    (ik0,iml)=CL
   At_PSI(ik0,iml)=CL_PSI
   At_ES (ik0,iml)=CL_ES
   At_ID (ik0,iml)=CL_ID
end do ! end ik0

! ---------------------------------------------------------
! Write to files for each m0
iunit=(id_core+1)+1100
open (iunit, file='output'//job//'/A_'//trim(int2str(id_core+1))//'.txt')
do ik0=1,Nk
   write(iunit, '(ES14.7,X)', advance='no') A(ik0,iml)
end do
write(iunit,*) ''

iunit=(id_core+1)+1300
open (iunit, file='output'//job//'/At_'//trim(int2str(id_core+1))//'.txt')
do ik0=1,Nk
   write(iunit, '(ES14.7,X)', advance='no') At(ik0,iml)
end do
write(iunit,*) ''

iunit=(id_core+1)+2200
open (iunit, file='output'//job//'/AtPSI_'//trim(int2str(id_core+1))//'.txt')
do ik0=1,Nk
   write(iunit, '(ES14.7,X)', advance='no') At_PSI(ik0,iml)
end do
write(iunit,*) ''

iunit=(id_core+1)+2500
open (iunit, file='output'//job//'/AtES_'//trim(int2str(id_core+1))//'.txt')
do ik0=1,Nk
   write(iunit, '(ES14.7,X)', advance='no') At_ES(ik0,iml)
end do
write(iunit,*) ''

iunit=(id_core+1)+2800
open (iunit, file='output'//job//'/AtID_'//trim(int2str(id_core+1))//'.txt')
do ik0=1,Nk
   write(iunit, '(ES14.7,X)', advance='no') At_ID(ik0,iml)
end do
write(iunit,*) ''

! ---------------------------------------------------------
end do ! end im0

! ---------------------------------------------------------
! ! Save info
if (id_core==0) then
   iunit=(id_core+1)+3000
   open (iunit, file='output'//job//'/0info.txt')
   write(iunit,'(A11,A7)')      "Dir  = ",'output'//job
   write(iunit,'(A11,I4)')    "Cores  = ",ncore0
   write(iunit,'(A11,I4)')       "Nk  = ",Nk
   write(iunit,'(A11,I4)')       "Nm  = ",Nm
   write(iunit,'(A11,I4)')      "Nk1  = ",Nk1
   write(iunit,'(A11,E8.2)') "max(k)  = ",MaxK
   write(iunit,'(A11,E8.2)') "max(m)  = ",MaxM*p_factor
   write(iunit,'(A11,E8.2)') "min(k)  = ",MinK
   write(iunit,'(A11,E8.2)') "min(m)  = ",MinM*p_factor
   write(iunit,'(A11,E8.2)') "p_error = ",p_error
   write(iunit,*) '-----------------------------------------------'
   write(iunit,'(A11,E8.2)')      "f = ",p_f
   write(iunit,'(A11,E8.2)')      "N = ",p_N
   write(iunit,'(A11,E8.2)') "factor = ",p_factor
   write(iunit,*) '-----------------------------------------------'
   write(iunit,'(A21,E8.2)') " Wave energy level = ",p_E0
   write(iunit,'(A21,E8.2)') " Tide energy level = ",p_E1
   write(iunit,*) '-----------------------------------------------'
   write(iunit,'(A32,F5.1)') " Wavenumber spectral slope s_m = ",s_m
   write(iunit,'(A32,F5.1)') " Frequency  spectral slope s_o = ",s_o
   write(iunit,*) '-----------------------------------------------'
   write(iunit,'(A34,F5.1,F5.1,F5.1)') "PSI frequency-halving error     =",ro_PSI
   write(iunit,'(A34,F5.1,F5.1,F5.1)') "PSI wavenumber-separation ratio =",rm_PSI
   write(iunit,'(A34,F5.1,F5.1,F5.1)') "ES  frequency-separation ratio  =",ro_ES
   write(iunit,'(A34,F5.1,F5.1,F5.1)') "ES  wavenumber-halving error    =",rm_ES
   write(iunit,'(A34,F5.1,F5.1,F5.1)') "ID  frequency-separation ratio  =",ro_ID
   write(iunit,'(A34,F5.1,F5.1,F5.1)') "ID  wavenumber-separation ratio =",rm_ID
   close(iunit)
	
	iunit=(id_core+1)+3100
	open (iunit, file='output'//job//'/gridk.txt')
	do i=1,Nk
	   write(iunit, '(ES14.7,X)', advance='no') gridk(i)
	end do
	write(iunit,*) ''

	iunit=(id_core+1)+3200
	open (iunit, file='output'//job//'/gridm.txt')
	do i=1,Nm
	   write(iunit, '(ES14.7,X)', advance='no') gridm(i)*p_factor
	end do
	write(iunit,*) ''
	
	iunit=(id_core+1)+3300
	open (iunit, file='output'//job//'/gridk1.txt')
	do i=1,Nk1
	   write(iunit, '(ES14.7,X)', advance='no') gridk1(i)
	end do
	write(iunit,*) ''
	
end if ! end (id_core==0)
! ---------------------------------------------------------

call toc()
call mpi_finalize(ierr)

end PROGRAM main

! =============================================================================
pure function findomega(k,mI,factor,p_f,p_N) ! isopycnal wavenumber
   use, intrinsic :: iso_fortran_env, d=>real64
   implicit none
   real(d), intent(in) :: k,mI,factor,p_f,p_N
   real(d) :: findomega,m
   m=factor*mI
   findomega=sqrt(  ( (p_N*k)**2+(p_f*m)**2 )/( k**2+m**2 )  )
   return
end function findomega

pure function int2str(k)
   ! "Convert an integer to string."
   implicit none
   integer, intent(in) :: k
   character(len=20) :: int2str
   write (int2str, *) k
   int2str = adjustl(int2str)
end function int2str

pure function findPSI(ob,ol,or,mb,ml,mr,ro,rm)
   use, intrinsic :: iso_fortran_env, d=>real64
   implicit none
   real(d), intent(in) :: ob,ol,or,mb,ml,mr,ro,rm
   integer :: findPSI
   if ((abs(ol-or)<ob*ro).and.(abs(mr)>abs(mb)*rm).and.(abs(ml)>abs(mb)*rm)) then
      findPSI=1
   else
      findPSI=0
   endif
end

pure function findES(ob,ol,or,mb,ml,mr,ro,rm)
   use, intrinsic :: iso_fortran_env, d=>real64
   implicit none
   real(d), intent(in) :: ob,ol,or,mb,ml,mr,ro,rm
   integer :: findES
   if ((abs(mr+mb)<abs(ml)*rm).and.(ob>ol*ro).and.(or>ol*ro)) then
      findES=1
   else
      findES=0
   endif
end

pure function findID(ob,ol,or,mb,ml,mr,ro,rm)
   use, intrinsic :: iso_fortran_env, d=>real64
   implicit none
   real(d), intent(in) :: ob,ol,or,mb,ml,mr,ro,rm
   integer :: findID
   if ((ob>or*ro).and.(ol>or*ro).and.(abs(mb)>abs(mr)*rm).and.(abs(ml)>abs(mr)*rm)) then
      findID=1
   else
      findID=0
   endif
end
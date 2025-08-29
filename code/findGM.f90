subroutine findGM(k,mI,o,nkm)
	use, intrinsic :: iso_fortran_env, d=>real64 
	use header,only : pi,p_f,p_N,p_N0,p_factor,p_E0,p_E1,s_m,s_o,s_NI,intB
	implicit none

	real(d), intent(in) :: k,mI,o
	real(d), intent(out):: nkm
	real(d), parameter  :: b=1300,r=2,jstar=4
	real(d) :: m,mstar,intA,funcA,funcB,Eom
! 	real(d) :: m0,o0,del,sig,d,int,funcC,funcD

	
	m=abs(mI)*p_factor
	mstar=pi*jstar/b*p_N/p_N0
	intA=1/(r*gamma(-s_m/r)/gamma(1.d0/r)/gamma((-s_m-1.d0)/r))
	funcA= (1.d0+(m/mstar)**r)**(s_m/r) /mstar/intA
	funcB=o**(s_o-2*s_NI)*(o**2-p_f**2)**s_NI /intB

! 	m0=2*pi/1000*5
! 	del=2*pi/2000
! 	sig=del/3
!  d=(m-m0)/sig
! 	int=m0
! 	funcC=(1-tanh(d))/2/int
!
! 	o0=3*p_f
! 	del=p_f
! 	sig=del/3
!  d=(m-m0)/sig
! 	int=sig*sqrt(2*pi)
! 	funcD=exp(-.5*d**2)/int

! 	Eom=p_N/p_N0*(funcA*funcB*p_E0 + funcC*funcD*p_E1)
	Eom=p_N/p_N0*funcA*funcB*p_E0
	nkm=Eom/(2.d0*pi) * (p_N**2-o**2)*(k**2+m**2)**(-1)*o**(-2)

end subroutine findGM
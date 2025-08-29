MODULE header
use, intrinsic :: iso_fortran_env, d=>real64
implicit none
! -----------------------------------------------------------------------------
real(d), parameter :: pi=4.D0*DATAN(1.D0)
real(d), parameter :: p_g=9.81, p_rho=1027, p_error=2e-4
real(d), parameter :: p_f0=7.83608494805175e-05, p_N0=0.00523598775598299
real(d), parameter :: p_f =7.83608494805175e-05, p_N =0.00523598775598299
! -----------------------------------------------------------------------------
real(d), parameter :: p_E0=3e-3, p_E1=0e-3
! -----------------------------------------------------------------------------
real(d), parameter :: MinK=0.16/1080, MaxK=0.16, MinM_v=3.2/1080, MaxM_v=3.2
real(d) :: p_factor=p_rho*p_N**2/p_g
real(d) :: MinM    =MinM_v*p_g/p_rho/p_N**2
real(d) :: MaxM    =MaxM_v*p_g/p_rho/p_N**2
real(d) :: MaxMroot=MaxM_v*p_g/p_rho/p_N**2
! -----------------------------------------------------------------------------
real(d), parameter :: s_m =-2.0
! -----------------------------------------------------------------------------
! real(d), parameter :: s_o=-1.5,s_NI=-0.5,i! ntB=296.205
! real(d), parameter :: s_o=-1.6,s_NI=-0.5,intB=662.134
! real(d), parameter :: s_o=-1.7,s_NI=-0.5,intB=1517.98
! real(d), parameter :: s_o=-1.8,s_NI=-0.5,intB=3543.49
! real(d), parameter :: s_o=-1.9,s_NI=-0.5,intB=8384.19
real(d), parameter :: s_o=-2.0,s_NI=-0.5,intB=20045.7
! real(d), parameter :: s_o=-2.1,s_NI=-0.5,intB=48325.1
! real(d), parameter :: s_o=-2.2,s_NI=-0.5,intB=117283
! real(d), parameter :: s_o=-2.3,s_NI=-0.5,intB=286221
! real(d), parameter :: s_o=-2.4,s_NI=-0.5,intB=701741
! real(d), parameter :: s_o=-2.5,s_NI=-0.5,intB=1727260
! -----------------------------------------------------------------------------
real(d), parameter :: ro_PSI=.1, rm_PSI=5, ro_ES=5, rm_ES=.1, ro_ID=4, rm_ID=4
! -----------------------------------------------------------------------------
END MODULE header

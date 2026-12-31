! The similarity solution of Neumann for freezing: solid below the interface at y=s(t),
! T(0)=Ts, T(s)=0, T(inf)=Tl, s=2*lam*sqrt(ks*(t+t0)), and s=s0 when t=0.
MODULE StefanNeumannMod
  USE DefUtils
  REAL(KIND=dp), PARAMETER :: Ts=-1.0_dp, Tl=0.5_dp, ks=1.0_dp, kl=0.5_dp, s0=0.3_dp
  REAL(KIND=dp), SAVE :: lam=-1.0_dp, t0
CONTAINS
  FUNCTION f(x,L) RESULT(r)
    REAL(KIND=dp) :: x,L,r,q
    q = SQRT(ks/kl)
    r = -ks*Ts*EXP(-x**2)/(ERF(x)*SQRT(PI*ks)) - kl*Tl*EXP(-(x*q)**2)/(ERFC(x*q)*SQRT(PI*kl)) - L*x*SQRT(ks)
  END FUNCTION
  SUBROUTINE Setup()
    REAL(KIND=dp) :: a,b,c,L
    INTEGER :: i
    LOGICAL :: F1
    IF(lam>0) RETURN
    L = ListGetConstReal(CurrentModel % Simulation,'Neumann Latent Heat')
    a=1d-6; b=4
    DO i=1,200
      c=(a+b)/2
      IF(f(c,L)>0) THEN; a=c; ELSE; b=c; END IF
    END DO
    t0=(s0/(2*a*SQRT(ks)))**2
    lam=a
  END SUBROUTINE
  FUNCTION Exact(y,t) RESULT(r)
    REAL(KIND=dp) :: y,t,r,q
    CALL Setup()
    q=SQRT(ks/kl)
    IF( y < 2*lam*SQRT(ks*(t+t0)) ) THEN
      r = Ts - Ts*ERF(y/(2*SQRT(ks*(t+t0))))/ERF(lam)
    ELSE
      r = Tl - Tl*ERFC(y/(2*SQRT(kl*(t+t0))))/ERFC(lam*q)
    END IF
  END FUNCTION
END MODULE
FUNCTION InitialTemperature(Model,n,t) RESULT(r)
  USE StefanNeumannMod
  TYPE(Model_t) :: Model
  INTEGER :: n
  REAL(KIND=dp) :: t,r
  r = Exact(Model % Nodes % y(n),0.0_dp)
END FUNCTION
FUNCTION TopTemperature(Model,n,t) RESULT(r)
  USE StefanNeumannMod
  TYPE(Model_t) :: Model
  INTEGER :: n
  REAL(KIND=dp) :: t,r
  r = Exact(1.0_dp,GetTime())
END FUNCTION

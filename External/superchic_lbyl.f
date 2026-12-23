*     One-loop scalar integrals for the gamma gamma -> gamma gamma process
*     (massless external legs, one single mass running in the loop).
*
*     Extracted from SuperChic 5.7.3 (https://superchic.hepforge.org, GPLv3),
*     by L.A. Harland-Lang et al., files src/LbyL/{B0F2M,C01_gen,D0404M,
*     xspenz}.f, themselves adapted from CalcHEP and H. Kuijf's Spence
*     function.
*
*     Modifications for CepGen:
*      - symbols are prefixed (sclbl_) to avoid clashes with other libraries,
*      - only the C0 case with equal masses and massless legs is kept, with a
*        sign and argument convention common to all functions.
*
*     All functions take (real) Mandelstam invariant(s), positive when
*     time-like, and a complex squared mass m^2-i*eps.

*     --- finite part of the two-point function
      complex*16 function sclbl_b0(q2,m2)
      implicit none
      real*8 q2
      complex*16 m2,beta
      beta=sqrt(1d0-4d0*m2/q2)
      sclbl_b0=-beta*log((beta+1d0)*(beta+1d0)/(-4d0*m2/q2))
      end

*     --- three-point function, for two massless external legs
      complex*16 function sclbl_c0(q2,m2)
      implicit none
      real*8 q2
      complex*16 m2,x1q,sclbl_spence
      x1q=(1d0+sqrt(1d0-4d0*m2/q2))/2d0
      sclbl_c0=-1d0/q2*(sclbl_spence(1d0/x1q)+sclbl_spence(q2/m2*x1q))
      end

*     --- four-point function, for four massless external legs
      complex*16 function sclbl_d0(aq2,ap2,am12)
      implicit none
      real*8 aq2,ap2,tet,x,zet2
      complex*16 am12,ipi,sclbl_spence
      complex*16 a1,a2,a3,la3,a2a3,a1a3
      parameter (zet2=1.6449340668482264364724151666460251d0)
      tet(x)=merge(0d0,1d0,x.lt.0d0)
*
      ipi=dcmplx(0d0,1d0)*4d0*datan(1d0)
      a1=sqrt(1d0-4d0*am12/aq2)
      a2=sqrt(1d0-4d0*am12/ap2)
      a3=sqrt(1d0-4d0*dble(am12)*(aq2+ap2)/aq2/ap2)
      la3 =4d0*am12*(aq2+ap2)/aq2/ap2/(1d0+a3)
      a2a3=4d0*am12/aq2/(a2+a3)
      a1a3=4d0*am12/ap2/(a1+a3)
*
      sclbl_d0=-2d0/aq2/ap2/a3*(
     & +sclbl_spence((1d0+a3)/(a1+a3))
     & -sclbl_spence(la3/a1a3)
     & -sclbl_spence(-a1a3/(1d0+a3))-0.5d0*log(a1a3/(1d0+a3))**2-zet2
     & -sclbl_spence(-la3/(a1+a3))
     & +sclbl_spence((1d0+a3)/(a2+a3))
     & -sclbl_spence(la3/a2a3)
     & -sclbl_spence(-a2a3/(1d0+a3))-0.5d0*log(a2a3/(1d0+a3))**2-zet2
     & -sclbl_spence(-la3/(a2+a3))
     & +log(1d0+1d0/a3)*2d0*ipi*tet(-dimag(a1+a3)))
      if (aq2*ap2.ge.0d0.or.4d0*dble(am12)-aq2.ge.0d0)
     & sclbl_d0=dble(sclbl_d0)
      end

*     --- complex Spence function (H. Kuijf, 1988)
      complex*16 function sclbl_spence(x)
      implicit none
      real*8 zet2
      complex*16 x,sclbl_spence_series
      parameter (zet2=1.6449340668482264364724151666460251d0)
      if (abs(1d0-x).lt.1d-13) then
        sclbl_spence=zet2
      else if (abs(1d0-x).lt.0.5d0) then
        sclbl_spence=zet2-log(1d0-x)*log(x)-sclbl_spence_series(1d0-x)
      else if (abs(x).gt.1d0) then
        sclbl_spence=-zet2-0.5d0*log(-x)**2-sclbl_spence_series(1d0/x)
      else
        sclbl_spence=sclbl_spence_series(x)
      endif
      end

*     --- series expansion of the above, in powers of -log(1-x)
      complex*16 function sclbl_spence_series(x)
      implicit none
      complex*16 x,sum,z,z2
      z=-log(1d0-x)
      z2=z*z
      sum=43867d0/798d0
      sum=sum*z2/342d0-3617d0/510d0
      sum=sum*z2/272d0+7d0/6d0
      sum=sum*z2/210d0-691d0/2730d0
      sum=sum*z2/156d0+5d0/66d0
      sum=sum*z2/110d0-1d0/30d0
      sum=sum*z2/72d0+1d0/42d0
      sum=sum*z2/42d0-1d0/30d0
      sum=sum*z2/20d0+1d0/6d0
      sclbl_spence_series=z2*z*sum/6d0-0.25d0*z2+z
      end

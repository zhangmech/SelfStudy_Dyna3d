      subroutine f3dm23(cm,bqs,tnew,fval,thrmpr)
c     implicit double precision (a-h,o-z)                                    dp
c
c     thermal-orthotropic-elastic material
c     this model is like model 21 except that the modulii are
c     temperature dependent
c
c     valid for large displacements and rotations but small strain
c     major reference: cook,'concepts and applications for finite
c                      element analysis',wiley
c     (this model has not been completely debugged)
c
      common/bk01/itherm,itemp,ntmp0,ntmp1
      common/bk02/iburn,dt1,dt2,isdo
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux8/
     & x1(128),x2(128),x3(128),x4(128),
     & x5(128),x6(128),x7(128),x8(128),
     & y1(128),y2(128),y3(128),y4(128),
     & y5(128),y6(128),y7(128),y8(128),
     & z1(128),z2(128),z3(128),z4(128),
     & z5(128),z6(128),z7(128),z8(128)
      common/aux14/
     &sig1(128),sig2(128),sig3(128),sig4(128),sig5(128),sig6(128),
     &px1(128),px2(128),px3(128),px4(128),py1(128),py2(128),
     &py3(128),py4(128),pz1(128),pz2(128),pz3(128),pz4(128),
     &xl1(128),xm1(128),xn1(128),xl2(128),xm2(128),xn2(128),tref(128),
     &otmp(128),ctmp(128),x17(128),x28(128),x35(128),x46(128),
     &y17(128),y28(128),
     &y35(128),y46(128),z17(128),z28(128),z35(128),z46(128),
     &df11(128),df22(128),df33(128),df12(128),df23(128),
     &df31(128),rx(128),
     &sp1(128),sp2(128),sp3(128),sp4(128),sp5(128),sp6(128),
     &eps1(128),eps2(128),eps3(128),eps4(128),eps5(128),eps6(128),
     &eps7(128),eps8(128),eps9(128),qf(128),q1(128),q2(128),
     &q3(128),q4(128),q5(128),q6(128),q7(128),q8(128),q9(128)
      common/aux18/dde(128),df(128)
      common/aux19/epsr(128),epss(128),epst(128),xl3(128),xm3(128),
     1 xn3(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux35/rhoa(128),cb(128),davg(128),cc(128)
      common/aux36/lft,llt
      common/aux40/e1(128),e2(128),e3(128),e4(128),e5(128),e6(128)
      common/aux41/qs(128)
      common/ortho/c11,c21,c31,c41,c51,c61,c12,c22,c32,c42,c52,c62,
     1 c13,c23,c33,c43,c53,c63,c14,c24,c34,c44,c54,c64,c15,c25,c35,
     2 c45,c55,c65,c16,c26,c36,c46,c56,c66
      dimension cm(*),c(6,6),temp(6,6),d(6,6),t(6,6),thrmpr(48,*),
     1 bqs(*),fval(*),tnew(*),thrmo(21),thrmn(21)
c
      equivalence (c11,c)
c
c     compute deformation gradients in undeformed configuration
c
      mx=48*(mxt(lft)-1)
      sndspd=cm(mx+21)
      numpts=nint(cm(mx+1))
      do 10 i=1,36
   10 d(i,1)=0.0
      if (itemp.gt.0) then
      do 12 i=lft,llt
   12 ctmp(i)=fval(itemp)
      else
      do 14 i=lft,llt
   14 ctmp(i)=.125*(tnew(ix1(i))+tnew(ix2(i))+tnew(ix3(i))+tnew(ix4(i))+
     1              tnew(ix5(i))+tnew(ix6(i))+tnew(ix7(i))+tnew(ix8(i)))
      endif
      do 20 i=lft,llt
      x17(i)=x1(i)-x7(i)
      x28(i)=x2(i)-x8(i)
      x35(i)=x3(i)-x5(i)
      x46(i)=x4(i)-x6(i)
      y17(i)=y1(i)-y7(i)
      y28(i)=y2(i)-y8(i)
      y35(i)=y3(i)-y5(i)
      y46(i)=y4(i)-y6(i)
      z17(i)=z1(i)-z7(i)
      z28(i)=z2(i)-z8(i)
      z35(i)=z3(i)-z5(i)
      z46(i)=z4(i)-z6(i)
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i)+dde(i)*bqs(i))*dt1
   20 continue
      do 30 i=lft,llt
      eps1(i)=px1(i)*x17(i)+px2(i)*x28(i)+px3(i)*x35(i)+px4(i)*x46(i)
      eps2(i)=py1(i)*x17(i)+py2(i)*x28(i)+py3(i)*x35(i)+py4(i)*x46(i)
      eps3(i)=pz1(i)*x17(i)+pz2(i)*x28(i)+pz3(i)*x35(i)+pz4(i)*x46(i)
      eps4(i)=px1(i)*y17(i)+px2(i)*y28(i)+px3(i)*y35(i)+px4(i)*y46(i)
      eps5(i)=py1(i)*y17(i)+py2(i)*y28(i)+py3(i)*y35(i)+py4(i)*y46(i)
      eps6(i)=pz1(i)*y17(i)+pz2(i)*y28(i)+pz3(i)*y35(i)+pz4(i)*y46(i)
      eps7(i)=px1(i)*z17(i)+px2(i)*z28(i)+px3(i)*z35(i)+px4(i)*z46(i)
      eps8(i)=py1(i)*z17(i)+py2(i)*z28(i)+py3(i)*z35(i)+py4(i)*z46(i)
   30 eps9(i)=pz1(i)*z17(i)+pz2(i)*z28(i)+pz3(i)*z35(i)+pz4(i)*z46(i)
c
c     green-st.venant strain  e=(c-1)/2
c     where c is the right cauchy-green tensor
c
      do 40 i=lft,llt
      e1(i)=.5*(eps1(i)*eps1(i)+eps4(i)*eps4(i)+eps7(i)*eps7(i)-1.)
      e2(i)=.5*(eps2(i)*eps2(i)+eps5(i)*eps5(i)+eps8(i)*eps8(i)-1.)
      e3(i)=.5*(eps3(i)*eps3(i)+eps6(i)*eps6(i)+eps9(i)*eps9(i)-1.)
      e4(i)=eps1(i)*eps2(i)+eps4(i)*eps5(i)+eps7(i)*eps8(i)
      e5(i)=eps2(i)*eps3(i)+eps5(i)*eps6(i)+eps8(i)*eps9(i)
   40 e6(i)=eps1(i)*eps3(i)+eps4(i)*eps6(i)+eps7(i)*eps9(i)
c
      do 50 i=lft,llt
      xl3(i)=xm1(i)*xn2(i)-xm2(i)*xn1(i)
      xm3(i)=xn1(i)*xl2(i)-xn2(i)*xl1(i)
   50 xn3(i)=xl1(i)*xm2(i)-xl2(i)*xm1(i)
c
c     calculate transformation matrix
c
      do 80 i=lft,llt
      t(1,1)=xl1(i)*xl1(i)
      t(1,2)=xm1(i)*xm1(i)
      t(1,3)=xn1(i)*xn1(i)
      t(1,4)=xl1(i)*xm1(i)
      t(1,5)=xm1(i)*xn1(i)
      t(1,6)=xn1(i)*xl1(i)
      t(2,1)=xl2(i)*xl2(i)
      t(2,2)=xm2(i)*xm2(i)
      t(2,3)=xn2(i)*xn2(i)
      t(2,4)=xl2(i)*xm2(i)
      t(2,5)=xm2(i)*xn2(i)
      t(2,6)=xn2(i)*xl2(i)
      t(3,1)=xl3(i)*xl3(i)
      t(3,2)=xm3(i)*xm3(i)
      t(3,3)=xn3(i)*xn3(i)
      t(3,4)=xl3(i)*xm3(i)
      t(3,5)=xm3(i)*xn3(i)
      t(3,6)=xn3(i)*xl3(i)
      t(4,1)=2.*xl1(i)*xl2(i)
      t(4,2)=2.*xm1(i)*xm2(i)
      t(4,3)=2.*xn1(i)*xn2(i)
      t(4,4)=xl1(i)*xm2(i)+xl2(i)*xm1(i)
      t(4,5)=xm1(i)*xn2(i)+xm2(i)*xn1(i)
      t(4,6)=xn1(i)*xl2(i)+xn2(i)*xl1(i)
      t(5,1)=2.*xl2(i)*xl3(i)
      t(5,2)=2.*xm2(i)*xm3(i)
      t(5,3)=2.*xn2(i)*xn3(i)
      t(5,4)=xl2(i)*xm3(i)+xl3(i)*xm2(i)
      t(5,5)=xm2(i)*xn3(i)+xm3(i)*xn2(i)
      t(5,6)=xn2(i)*xl3(i)+xn3(i)*xl2(i)
      t(6,1)=2.*xl3(i)*xl1(i)
      t(6,2)=2.*xm3(i)*xm1(i)
      t(6,3)=2.*xn3(i)*xn1(i)
      t(6,4)=xl3(i)*xm1(i)+xl1(i)*xm3(i)
      t(6,5)=xm3(i)*xn1(i)+xm1(i)*xn3(i)
      t(6,6)=xn3(i)*xl1(i)+xn1(i)*xl3(i)
      call itrpo (thrmpr,ctmp(i),thrmpr(1,2),thrmn,numpts)
      s11n=1./thrmn(1)
      s22n=1./thrmn(2)
      s33n=1./thrmn(3)
      s44n=1./thrmn(10)
      s55n=1./thrmn(11)
      s66n=1./thrmn(12)
      s12n=-thrmn(4)*s22n
      s13n=-thrmn(5)*s33n
      s23n=-thrmn(6)*s33n
      alan=thrmn(7)
      albn=thrmn(8)
      alcn=thrmn(9)
      deltem=ctmp(i)-tref(i)
      s1122=s11n*s22n
      s1123=s11n*s23n
      s2213=s22n*s13n
      s1212=s12n*s12n
      s1223=s12n*s23n
      si=1./(s1122*s33n-s1123*s23n-s2213*s13n-
     1  s33n*s1212+2.*s1223*s13n)
      d(1,1)=si*(s22n*s33n-s23n*s23n)
      d(1,2)=si*(s13n*s23n-s33n*s12n)
      d(2,2)=si*(s33n*s11n-s13n*s13n)
      d(2,3)=si*(s12n*s13n-s1123)
      d(3,3)=si*(s1122-s1212)
      d(1,3)=si*(s1223-s2213)
      d(4,4)=1./s44n
      d(5,5)=1./s55n
      d(6,6)=1./s66n
      d(3,2)=d(2,3)
      d(3,1)=d(1,3)
      d(2,1)=d(1,2)
      epsr(i)=deltem*alan
      epss(i)=deltem*albn
      epst(i)=deltem*alcn
c
c     transform constitutive matrix
c
      do 60 m=1,6
      do 60 n=1,6
      temp(m,n)=0.0
      do 60 k=1,6
   60 temp(m,n)=temp(m,n)+d(m,k)*t(k,n)
      do 70 m=1,6
      do 70 n=m,6
      c(m,n)=0.0
      do 70 k=1,6
      c(m,n)=c(m,n)+t(k,m)*temp(k,n)
   70 c(n,m)=c(m,n)
c
      e1(i)=e1(i)-t(1,1)*epsr(i)-t(2,1)*epss(i)-t(3,1)*epst(i)
      e2(i)=e2(i)-t(1,2)*epsr(i)-t(2,2)*epss(i)-t(3,2)*epst(i)
      e3(i)=e3(i)-t(1,3)*epsr(i)-t(2,3)*epss(i)-t(3,3)*epst(i)
      e4(i)=e4(i)-2.*(t(1,4)*epsr(i)+t(2,4)*epss(i)+t(3,4)*epst(i))
      e5(i)=e5(i)-2.*(t(1,5)*epsr(i)+t(2,5)*epss(i)+t(3,5)*epst(i))
      e6(i)=e6(i)-2.*(t(1,6)*epsr(i)+t(2,6)*epss(i)+t(3,6)*epst(i))
      sp1(i)=c11*e1(i)+c12*e2(i)+c13*e3(i)+c14*e4(i)+c15*e5(i)+c16*e6(i)
      sp2(i)=c21*e1(i)+c22*e2(i)+c23*e3(i)+c24*e4(i)+c25*e5(i)+c26*e6(i)
      sp3(i)=c31*e1(i)+c32*e2(i)+c33*e3(i)+c34*e4(i)+c35*e5(i)+c36*e6(i)
      sp4(i)=c41*e1(i)+c42*e2(i)+c43*e3(i)+c44*e4(i)+c45*e5(i)+c46*e6(i)
      sp5(i)=c51*e1(i)+c52*e2(i)+c53*e3(i)+c54*e4(i)+c55*e5(i)+c56*e6(i)
   80 sp6(i)=c61*e1(i)+c62*e2(i)+c63*e3(i)+c64*e4(i)+c65*e5(i)+c66*e6(i)
c
c     cauchy stress
c
      do 90 i=lft,llt
      rx(i)=1./df(i)
      q1(i)=eps1(i)*sp1(i)+eps2(i)*sp4(i)+eps3(i)*sp6(i)
      q2(i)=eps2(i)*sp2(i)+eps1(i)*sp4(i)+eps3(i)*sp5(i)
      q3(i)=eps3(i)*sp3(i)+eps1(i)*sp6(i)+eps2(i)*sp5(i)
      q4(i)=eps4(i)*sp1(i)+eps5(i)*sp4(i)+eps6(i)*sp6(i)
      q5(i)=eps5(i)*sp2(i)+eps4(i)*sp4(i)+eps6(i)*sp5(i)
      q6(i)=eps6(i)*sp3(i)+eps4(i)*sp6(i)+eps5(i)*sp5(i)
      q7(i)=eps7(i)*sp1(i)+eps8(i)*sp4(i)+eps9(i)*sp6(i)
      q8(i)=eps8(i)*sp2(i)+eps7(i)*sp4(i)+eps9(i)*sp5(i)
   90 q9(i)=eps9(i)*sp3(i)+eps7(i)*sp6(i)+eps8(i)*sp5(i)
c
      do 100 i=lft,llt
      sig1(i)=rx(i)*(eps1(i)*q1(i)+eps2(i)*q2(i)+eps3(i)*q3(i))
      sig2(i)=rx(i)*(eps4(i)*q4(i)+eps5(i)*q5(i)+eps6(i)*q6(i))
      sig3(i)=rx(i)*(eps7(i)*q7(i)+eps8(i)*q8(i)+eps9(i)*q9(i))
      sig4(i)=rx(i)*(eps4(i)*q1(i)+eps5(i)*q2(i)+eps6(i)*q3(i))
      sig5(i)=rx(i)*(eps7(i)*q4(i)+eps8(i)*q5(i)+eps9(i)*q6(i))
      sig6(i)=rx(i)*(eps7(i)*q1(i)+eps8(i)*q2(i)+eps9(i)*q3(i))
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i))*dt1+einc(i)
  100 cb(i)=sndspd
c
      return
      end
      subroutine f3dm2 (cm,bqs)
c     implicit double precision (a-h,o-z)                                    dp
c
c     orthotropic-elastic material
c
c     valid for large displacements and rotations but small strain
c     major reference: cook,'concepts and applications for finite
c                      element analysis',wiley
c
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
     &xl1(128),xm1(128),xn1(128),xl2(128),
     &xm2(128),xn2(128),xl3(128),xm3(128),xn3(128),
     &x17(128),x28(128),x35(128),x46(128),y17(128),y28(128),
     &y35(128),y46(128),z17(128),z28(128),z35(128),z46(128),
     &df11(128),df22(128),df33(128),df12(128),df23(128),df31(128),
     &rx(128),sp1(128),sp2(128),sp3(128),
     &sp4(128),sp5(128),sp6(128),
     &eps1(128),eps2(128),eps3(128),eps4(128),eps5(128),eps6(128),
     &eps7(128),eps8(128),eps9(128),qf(128),q1(128),q2(128),
     &q3(128),q4(128),q5(128),q6(128),q7(128),q8(128),q9(128)
      common/aux18/dde(128),df(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux35/rhoa(128),cb(128),davg(128),cc(128)
      common/aux36/lft,llt
      common/aux40/e1(128),e2(128),e3(128),e4(128),e5(128),e6(128)
      common/aux41/qs(128)
      common/ortho/c11,c21,c31,c41,c51,c61,c12,c22,c32,c42,c52,c62,
     1 c13,c23,c33,c43,c53,c63,c14,c24,c34,c44,c54,c64,c15,c25,c35,
     2 c45,c55,c65,c16,c26,c36,c46,c56,c66
      dimension cm(*),bqs(*),c(6,6,128),tm(6,6,128),d(6,6),
     1  t(6,6,128)
c
c
c     compute deformation gradients in undeformed configuration
c
      k=48*(mxt(lft)-1)+13
      do 10 i=1,6
      do 10 j=1,6
      d(i,j)=cm(k)
   10 k=k+1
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
      do 55 i=lft,llt
      t(1,1,i)=xl1(i)*xl1(i)
      t(1,2,i)=xm1(i)*xm1(i)
      t(1,3,i)=xn1(i)*xn1(i)
      t(1,4,i)=xl1(i)*xm1(i)
      t(1,5,i)=xm1(i)*xn1(i)
      t(1,6,i)=xn1(i)*xl1(i)
      t(2,1,i)=xl2(i)*xl2(i)
      t(2,2,i)=xm2(i)*xm2(i)
      t(2,3,i)=xn2(i)*xn2(i)
      t(2,4,i)=xl2(i)*xm2(i)
      t(2,5,i)=xm2(i)*xn2(i)
      t(2,6,i)=xn2(i)*xl2(i)
      t(3,1,i)=xl3(i)*xl3(i)
      t(3,2,i)=xm3(i)*xm3(i)
      t(3,3,i)=xn3(i)*xn3(i)
      t(3,4,i)=xl3(i)*xm3(i)
      t(3,5,i)=xm3(i)*xn3(i)
      t(3,6,i)=xn3(i)*xl3(i)
      t(4,1,i)=2.*xl1(i)*xl2(i)
      t(4,2,i)=2.*xm1(i)*xm2(i)
      t(4,3,i)=2.*xn1(i)*xn2(i)
      t(4,4,i)=xl1(i)*xm2(i)+xl2(i)*xm1(i)
      t(4,5,i)=xm1(i)*xn2(i)+xm2(i)*xn1(i)
      t(4,6,i)=xn1(i)*xl2(i)+xn2(i)*xl1(i)
      t(5,1,i)=2.*xl2(i)*xl3(i)
      t(5,2,i)=2.*xm2(i)*xm3(i)
      t(5,3,i)=2.*xn2(i)*xn3(i)
      t(5,4,i)=xl2(i)*xm3(i)+xl3(i)*xm2(i)
      t(5,5,i)=xm2(i)*xn3(i)+xm3(i)*xn2(i)
      t(5,6,i)=xn2(i)*xl3(i)+xn3(i)*xl2(i)
      t(6,1,i)=2.*xl3(i)*xl1(i)
      t(6,2,i)=2.*xm3(i)*xm1(i)
      t(6,3,i)=2.*xn3(i)*xn1(i)
      t(6,4,i)=xl3(i)*xm1(i)+xl1(i)*xm3(i)
      t(6,5,i)=xm3(i)*xn1(i)+xm1(i)*xn3(i)
      t(6,6,i)=xn3(i)*xl1(i)+xn1(i)*xl3(i)
   55 continue
c
c     transform constitutive matrix
c
c.... calculate tm=d*t
c
      do 60 m=1,6
      do 60 n=1,6
      do 58 i=lft,llt
      tm(m,n,i)=d(m,1)*t(1,n,i)+d(m,2)*t(2,n,i)+d(m,3)*t(3,n,i)
     1           +d(m,4)*t(4,n,i)+d(m,5)*t(5,n,i)+d(m,6)*t(6,n,i)
   58 continue
   60 continue
c
c.... compute c=t-transpose*tm
c
      do 70 m=1,6
      do 70 n=1,6
      do 65 i=lft,llt
      c(m,n,i)=t(1,m,i)*tm(1,n,i)+t(2,m,i)*tm(2,n,i)+t(3,m,i)*tm(3,n,i)
     1        +t(4,m,i)*tm(4,n,i)+t(5,m,i)*tm(5,n,i)+t(6,m,i)*tm(6,n,i)
   65 continue
   70 continue
c
      do 80 i=lft,llt
      sp1(i)=c(1,1,i)*e1(i)+c(1,2,i)*e2(i)+c(1,3,i)*e3(i)
     1      +c(1,4,i)*e4(i)+c(1,5,i)*e5(i)+c(1,6,i)*e6(i)
      sp2(i)=c(2,1,i)*e1(i)+c(2,2,i)*e2(i)+c(2,3,i)*e3(i)
     1      +c(2,4,i)*e4(i)+c(2,5,i)*e5(i)+c(2,6,i)*e6(i)
      sp3(i)=c(3,1,i)*e1(i)+c(3,2,i)*e2(i)+c(3,3,i)*e3(i)
     1      +c(3,4,i)*e4(i)+c(3,5,i)*e5(i)+c(3,6,i)*e6(i)
      sp4(i)=c(4,1,i)*e1(i)+c(4,2,i)*e2(i)+c(4,3,i)*e3(i)
     1      +c(4,4,i)*e4(i)+c(4,5,i)*e5(i)+c(4,6,i)*e6(i)
      sp5(i)=c(5,1,i)*e1(i)+c(5,2,i)*e2(i)+c(5,3,i)*e3(i)
     1      +c(5,4,i)*e4(i)+c(5,5,i)*e5(i)+c(5,6,i)*e6(i)
      sp6(i)=c(6,1,i)*e1(i)+c(6,2,i)*e2(i)+c(6,3,i)*e3(i)
     1      +c(6,4,i)*e4(i)+c(6,5,i)*e5(i)+c(6,6,i)*e6(i)
   80 continue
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
  100 cb(i)=  max(d(1,1),d(2,2),d(3,3))
c
      return
      end
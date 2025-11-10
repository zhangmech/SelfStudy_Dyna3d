      subroutine f3dm7 (cm,bqs,ihg)
c     implicit double precision (a-h,o-z)                                    dp
c
c     finite elastic continuum rubber
c
c     p.j.blatz and w.l.ko, application of finite elastic theory to the
c     deformation of rubbery materials,transactions of the society of
c     rheology,vol.vi,223-251,(1962).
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
     &px5(128),px6(128),px7(128),px8(128),py5(128),py6(128),
     &py7(128),py8(128),pz5(128),pz6(128),pz7(128),pz8(128),
     &x17(128),x28(128),x35(128),x46(128),y17(128),y28(128),
     &y35(128),y46(128),z17(128),z28(128),z35(128),z46(128),
     &df11(128),df22(128),df33(128),df12(128),df23(128),df31(128),
     &c11(128),c22(128),c33(128),
     &c44(128),c55(128),c66(128),c12(128),
     &c13(128),c23(128),df2(128),c11c(128),c22c(128),c33c(128),
     &rx(128),sp1(128),sp2(128),sp3(128),
     &sp4(128),sp5(128),sp6(128),
     &eps1(128),eps2(128),eps3(128),eps4(128),eps5(128),eps6(128),
     &eps7(128),eps8(128),eps9(128),q1(128),q2(128),q3(128),
     & q4(128),q5(128),q6(128),q7(128),q8(128),q9(128),qf(128)
      common/aux18/dde(128),df(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux35/rhoa(128),cb(128),davg(128),cc(128)
      common/aux36/lft,llt
      common/aux40/eg1(128),eg2(128),eg3(128),eg4(128),eg5(128),
     1 eg6(128)
      dimension cm(*),bqs(*)
c
c     compute deformation gradients in undeformed configuration
c
      mx=48*(mxt(lft)-1)
      qs=cm(mx+1)
      pr=cm(mx+2)
      if (ihg.ne.3.and.ihg.lt.5) then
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
      else
      do 31  i=lft,llt
      eps1(i)=px1(i)*x1(i)+px2(i)*x2(i)+px3(i)*x3(i)+px4(i)*x4(i)+
     & px5(i)*x5(i)+px6(i)*x6(i)+px7(i)*x7(i)+px8(i)*x8(i)
      eps5(i)=py1(i)*y1(i)+py2(i)*y2(i)+py3(i)*y3(i)+py4(i)*y4(i)+
     & py5(i)*y5(i)+py6(i)*y6(i)+py7(i)*y7(i)+py8(i)*y8(i)
      eps9(i)=pz1(i)*z1(i)+pz2(i)*z2(i)+pz3(i)*z3(i)+pz4(i)*z4(i)+
     & pz5(i)*z5(i)+pz6(i)*z6(i)+pz7(i)*z7(i)+pz8(i)*z8(i)
   31 eps2(i)=py1(i)*x1(i)+py2(i)*x2(i)+py3(i)*x3(i)+py4(i)*x4(i)+
     & py5(i)*x5(i)+py6(i)*x6(i)+py7(i)*x7(i)+py8(i)*x8(i)
      do 33 i=lft,llt
      eps3(i)=pz1(i)*x1(i)+pz2(i)*x2(i)+pz3(i)*x3(i)+pz4(i)*x4(i)+
     & pz5(i)*x5(i)+pz6(i)*x6(i)+pz7(i)*x7(i)+pz8(i)*x8(i)
      eps6(i)=pz1(i)*y1(i)+pz2(i)*y2(i)+pz3(i)*y3(i)+pz4(i)*y4(i)+
     & pz5(i)*y5(i)+pz6(i)*y6(i)+pz7(i)*y7(i)+pz8(i)*y8(i)
      eps4(i)=px1(i)*y1(i)+px2(i)*y2(i)+px3(i)*y3(i)+px4(i)*y4(i)+
     & px5(i)*y5(i)+px6(i)*y6(i)+px7(i)*y7(i)+px8(i)*y8(i)
      eps7(i)=px1(i)*z1(i)+px2(i)*z2(i)+px3(i)*z3(i)+px4(i)*z4(i)+
     & px5(i)*z5(i)+px6(i)*z6(i)+px7(i)*z7(i)+px8(i)*z8(i)
   33 eps8(i)=py1(i)*z1(i)+py2(i)*z2(i)+py3(i)*z3(i)+py4(i)*z4(i)+
     & py5(i)*z5(i)+py6(i)*z6(i)+py7(i)*z7(i)+py8(i)*z8(i)
      endif
c
c     left cauchy-green tensor
c
      do 40 i=lft,llt
      eg1(i)=eps1(i)*eps1(i)+eps2(i)*eps2(i)+eps3(i)*eps3(i)
      eg2(i)=eps4(i)*eps4(i)+eps5(i)*eps5(i)+eps6(i)*eps6(i)
      eg3(i)=eps7(i)*eps7(i)+eps8(i)*eps8(i)+eps9(i)*eps9(i)
      eg4(i)=eps1(i)*eps4(i)+eps2(i)*eps5(i)+eps3(i)*eps6(i)
      eg5(i)=eps4(i)*eps7(i)+eps5(i)*eps8(i)+eps6(i)*eps9(i)
      eg6(i)=eps1(i)*eps7(i)+eps2(i)*eps8(i)+eps3(i)*eps9(i)
   40 continue
c
c     cauchy stress
c
      factor=1./(1.-2.*pr)
      sounds=qs*(1.+pr)*factor +4.*qs/3.
      do 50 i=lft,llt
      rx(i)=qs/df(i)
      qf(i)=qs*(1./df(i))**factor
      sig1(i)=eg1(i)*rx(i)-qf(i)
      sig2(i)=eg2(i)*rx(i)-qf(i)
      sig3(i)=eg3(i)*rx(i)-qf(i)
      sig4(i)=eg4(i)*rx(i)
      sig5(i)=eg5(i)*rx(i)
      sig6(i)=eg6(i)*rx(i)
      cb(i)=sounds
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i))*dt1+einc(i)
   50 continue
c
      return
      end
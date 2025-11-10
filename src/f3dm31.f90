      subroutine f3dm31 (cm)
c     implicit double precision (a-h,o-z)                                    dp
c
c     non linear elastic material
c
c     frazer-nash consultancy hyperelastic material model
c     ---------------------------------------------------
c
c     subroutine developed by  dr c.j.kenchington/ s.a.challener
c     at frazer-nash consultancy ltd,leatherhead,surrey,england
c                 november 1987
c
c     ref: 'a non-linear elastic material model for dyna3d'
c           dr c.j.kenchington
c           presented at dyna3d user group conference 1988
c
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
      common/aux40/e1(128),e2(128),e3(128),e4(128),e5(128),
     1 e6(128),var1(128),var2(128),var3(128),var4(128),var5(128),
     & snd1(128),snd2(128),snd3(128)
      dimension cm(1)
c
c     pick up strain energy coefficients
c
      mx=48*(mxt(lft)-1)
      g001=cm(mx+1)
      g010=cm(mx+2)
      g020=cm(mx+3)
      g100=cm(mx+4)
      g101=cm(mx+5)
      g110=cm(mx+6)
      g200=cm(mx+7)
      g210=cm(mx+8)
      g300=cm(mx+9)
      g400=cm(mx+10)
c
c     compute deformation gradients in undeformed configuration
c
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
   20 z46(i)=z4(i)-z6(i)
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
c     green-st.venant strain e=(c-1)/2
c
c     where c is the right-green tensor
c
      do 40 i=lft,llt
      e1(i)=.5*(eps1(i)*eps1(i)+eps4(i)*eps4(i)+eps7(i)*eps7(i)-1.)
      e2(i)=.5*(eps2(i)*eps2(i)+eps5(i)*eps5(i)+eps8(i)*eps8(i)-1.)
      e3(i)=.5*(eps3(i)*eps3(i)+eps6(i)*eps6(i)+eps9(i)*eps9(i)-1.)
      e4(i)=.5*(eps1(i)*eps2(i)+eps4(i)*eps5(i)+eps7(i)*eps8(i))
      e5(i)=.5*(eps2(i)*eps3(i)+eps5(i)*eps6(i)+eps8(i)*eps9(i))
   40 e6(i)=.5*(eps1(i)*eps3(i)+eps4(i)*eps6(i)+eps7(i)*eps9(i))
c
c     carry out checks for strain limits
c
      do 50 i=lft,llt
      if ( (max(e1(i),e2(i),e3(i)).gt.cm(mx+16)) .or.
     .     (min(e1(i),e2(i),e3(i)).lt.cm(mx+17)) ) then
      if (cm(mx+11).eq.0.0) then
      write(13,999)
      write( *,999)
      call adios(2)
      else
c
      if (cm(mx+30).lt.0.5) then
      cm(mx+30)=1.0
      write(13,999)
      write( *,999)
      endif
c
      endif
      endif
   50 continue
c
c     calculate green st venant strain invariants
c
      do 60 i=lft,llt
      var1(i)=e1(i)+e2(i)+e3(i)
      var2(i)=e1(i)*e2(i)+e2(i)*e3(i)+e1(i)*e3(i)-e4(i)*e4(i)
     .-e5(i)*e5(i)-e6(i)*e6(i)
   60 var3(i)=e1(i)*e2(i)*e3(i)+2.*e4(i)*e5(i)*e6(i)
     .-e1(i)*e5(i)*e5(i)-e2(i)*e6(i)*e6(i)-e3(i)*e4(i)*e4(i)
c
c    calculate equation constants
c
      do 70 i=lft,llt
      var4(i)=g100+g110*var2(i)+g101*var3(i)+2.*g200*var1(i)
     .+2.*g210*var1(i)*var2(i)+3.*g300*var1(i)**2+4.*g400*var1(i)**3
   70 var5(i)=g010+g110*var1(i)+2.*g020*var2(i)+g210*var1(i)**2
c
c     second piola kirchoff stress
c
      do 80 i=lft,llt
      sp1(i)=var4(i)+var5(i)*(e2(i)+e3(i))+(g001+g101*var1(i))
     .*(e2(i)*e3(i)-e5(i)*e5(i))
      sp2(i)=var4(i)+var5(i)*(e1(i)+e3(i))+(g001+g101*var1(i))
     .*(e1(i)*e3(i)-e6(i)*e6(i))
      sp3(i)=var4(i)+var5(i)*(e1(i)+e2(i))+(g001+g101*var1(i))
     .*(e1(i)*e2(i)-e4(i)*e4(i))
      sp4(i)=(g001+g101*var1(i))*(e5(i)*e6(i)-e3(i)*e4(i))-var5(i)*e4(i)
      sp5(i)=(g001+g101*var1(i))*(e4(i)*e6(i)-e1(i)*e5(i))-var5(i)*e5(i)
   80 sp6(i)=(g001+g101*var1(i))*(e4(i)*e5(i)-e2(i)*e6(i))-var5(i)*e6(i)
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
  100 sig6(i)=rx(i)*(eps7(i)*q1(i)+eps8(i)*q2(i)+eps9(i)*q3(i))
c
c     calculate the effective youngs modulus for the speed of sound
c
      do 110 i=lft,llt
      snd1(i)=2.*(g200+3.*g300*var1(i)+6.*g400*var1(i)**2
     .+g110*(e2(i)+e3(i))+g210*(2.*var1(i)*(e2(i)+e3(i))+var2(i))
     .+g020*(e2(i)+e3(i))**2+g101*(e2(i)*e3(i)-e5(i)*e5(i)))
c
      snd2(i)=2.*(g200+3.*g300*var1(i)+6.*g400*var1(i)**2
     .+g110*(e1(i)+e3(i))+g210*(2.*var1(i)*(e1(i)+e3(i))+var2(i))
     .+g020*(e1(i)+e3(i))**2+g101*(e1(i)*e3(i)-e6(i)*e6(i)))
c
      snd3(i)=2.*(g200+3.*g300*var1(i)+6.*g400*var1(i)**2
     .+g110*(e1(i)+e2(i))+g210*(2.*var1(i)*(e1(i)+e2(i))+var2(i))
     .+g020*(e1(i)+e2(i))**2+g101*(e1(i)*e2(i)-e4(i)*e4(i)))
c
  110 cb(i)=  max(snd1(i),snd2(i),snd3(i))
c
  999 format (5x,'strain range exceeded')
      return
      end
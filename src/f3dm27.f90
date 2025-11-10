      subroutine f3dm27(cm,bqs,ihg)
c     implicit double precision (a-h,o-z)                                    dp
c
c     hyperelastic mooney-rivlin material
c
c          w = a*(i-3) + b*(ii-3)
c            + c*[iii**(-2)-1] + d*(iii-1)**2
c
c      where:   c = a/2 + b
c               d = [a*(5*pr-2) + b*(11*pr-5)] / (2-4*pr)
c               a , b , pr  are input variables
c               i , ii , iii  are invariants of right c-g tensor
c
c                                                        bnm 3/89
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
     &egi1(128),egi2(128),egi3(128),egi4(128),
     &egi5(128),egi6(128),cdfac(128),trace(128),cdeti(128),cdet(128),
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
c
      dimension cm(*),bqs(*)
c
      print*, 'get in f3dm27', lft,llt
            print*, 'xxXkk=', 
     1   x1(1), x2(1), x3(1), x4(1), x5(1), x6(1), x7(1), x8(1),
     1   y1(1), y2(1), y3(1), y4(1), y5(1), y6(1), y7(1), y8(1),
     1   z1(1), z2(1), z3(1), z4(1), z5(1), z6(1), z7(1), z8(1)   

      mx=48*(mxt(lft)-1)
      ta=2.*cm(mx+1)
      tb=2.*cm(mx+2)
      pr=cm(mx+3)
      tc=0.5*ta + tb
      dd=(ta*(5.*pr-2.) + tb*(11.*pr-5.))/(4.-8.*pr)
      scb=2.*(ta+tb)*(1.+pr)/(3.-6.*pr)
      print*, 'get in f3dm27', cm(mx+1), cm(mx+2), cm(mx+3)
c
c     compute deformation gradients in undeformed configuration
c
      !ihg = 3
      print*, 'ihg=', ihg
      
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
      eps9(i)=pz1(i)*z17(i)+pz2(i)*z28(i)+pz3(i)*z35(i)+pz4(i)*z46(i)
      
      print*, 'X=', 
     1   x1(i), x2(i), x3(i), x4(i), x5(i), x6(i), x7(i), x8(i),
     1   y1(i), y2(i), y3(i), y4(i), y5(i), y6(i), y7(i), y8(i),
     1   z1(i), z2(i), z3(i), z4(i), z5(i), z6(i), z7(i), z8(i)      
      
      print*,'eps1=', eps1(i),eps2(i),eps3(i),eps4(i),eps5(i),eps6(i),
     3               eps7(i),eps8(i),eps9(i)
   30 continue
      
      else
      
      print*, 'get in f3dm27', lft,llt   
      
      x3(1) = x3(1) + 2.d0
      x4(1) = x4(1) + 2.d0
      x7(1) = x7(1) + 2.d0
      x8(1) = x8(1) + 2.d0
          
      do 31  i=lft,llt
      eps1(i)=px1(i)*x1(i)+px2(i)*x2(i)+px3(i)*x3(i)+px4(i)*x4(i)+
     & px5(i)*x5(i)+px6(i)*x6(i)+px7(i)*x7(i)+px8(i)*x8(i)
      eps5(i)=py1(i)*y1(i)+py2(i)*y2(i)+py3(i)*y3(i)+py4(i)*y4(i)+
     & py5(i)*y5(i)+py6(i)*y6(i)+py7(i)*y7(i)+py8(i)*y8(i)
      eps9(i)=pz1(i)*z1(i)+pz2(i)*z2(i)+pz3(i)*z3(i)+pz4(i)*z4(i)+
     & pz5(i)*z5(i)+pz6(i)*z6(i)+pz7(i)*z7(i)+pz8(i)*z8(i)
      eps2(i)=py1(i)*x1(i)+py2(i)*x2(i)+py3(i)*x3(i)+py4(i)*x4(i)+
     & py5(i)*x5(i)+py6(i)*x6(i)+py7(i)*x7(i)+py8(i)*x8(i)
      
   31 continue  
      
      do 33 i=lft,llt
      eps3(i)=pz1(i)*x1(i)+pz2(i)*x2(i)+pz3(i)*x3(i)+pz4(i)*x4(i)+
     & pz5(i)*x5(i)+pz6(i)*x6(i)+pz7(i)*x7(i)+pz8(i)*x8(i)
      eps6(i)=pz1(i)*y1(i)+pz2(i)*y2(i)+pz3(i)*y3(i)+pz4(i)*y4(i)+
     & pz5(i)*y5(i)+pz6(i)*y6(i)+pz7(i)*y7(i)+pz8(i)*y8(i)
      eps4(i)=px1(i)*y1(i)+px2(i)*y2(i)+px3(i)*y3(i)+px4(i)*y4(i)+
     & px5(i)*y5(i)+px6(i)*y6(i)+px7(i)*y7(i)+px8(i)*y8(i)
      eps7(i)=px1(i)*z1(i)+px2(i)*z2(i)+px3(i)*z3(i)+px4(i)*z4(i)+
     & px5(i)*z5(i)+px6(i)*z6(i)+px7(i)*z7(i)+px8(i)*z8(i)
      eps8(i)=py1(i)*z1(i)+py2(i)*z2(i)+py3(i)*z3(i)+py4(i)*z4(i)+
     & py5(i)*z5(i)+py6(i)*z6(i)+py7(i)*z7(i)+py8(i)*z8(i)

      print*, 'PX=', 
     1   px1(i), px2(i), px3(i), px4(i), px5(i), px6(i), px7(i), px8(i),
     1   py1(i), py2(i), py3(i), py4(i), py5(i), py6(i), py7(i), py8(i),
     1   pz1(i), pz2(i), pz3(i), pz4(i), pz5(i), pz6(i), pz7(i), pz8(i)
      
      print*, 'X=', i
      print*,  x1(i), y1(i), z1(i)
      print*,  x2(i), y2(i), z2(i)
      print*,  x3(i), y3(i), z3(i)
      print*,  x4(i), y4(i), z4(i)
      print*,  x5(i), y5(i), z5(i)
      print*,  x6(i), y6(i), z6(i)
      print*,  x7(i), y7(i), z7(i)
      print*,  x8(i), y8(i), z8(i)

      
      print*,'defGrad='
      print*, eps1(1),eps2(1),eps3(1)
      print*, eps4(1),eps5(1),eps6(1)
      print*, eps7(1),eps8(1),eps9(1)
      
  33  continue
      

      
      endif
      
      
      !pause
c
c     right cauchy-green tensor
c
      do 40 i=lft,llt
      eg1(i)=eps1(i)*eps1(i)+eps4(i)*eps4(i)+eps7(i)*eps7(i)
      eg2(i)=eps2(i)*eps2(i)+eps5(i)*eps5(i)+eps8(i)*eps8(i)
      eg3(i)=eps3(i)*eps3(i)+eps6(i)*eps6(i)+eps9(i)*eps9(i)
      eg4(i)=eps1(i)*eps2(i)+eps4(i)*eps5(i)+eps7(i)*eps8(i)
      eg5(i)=eps2(i)*eps3(i)+eps5(i)*eps6(i)+eps8(i)*eps9(i)
      eg6(i)=eps1(i)*eps3(i)+eps4(i)*eps6(i)+eps7(i)*eps9(i)
   40 continue
c
c     determinant, trace, and inverse
      do 50 i=lft,llt
      cdet(i)=df(i)*df(i)
      rx(i)=1./df(i)
      cdeti(i)=rx(i)*rx(i)
      trace(i)=eg1(i)+eg2(i)+eg3(i)
      egi1(i)=cdeti(i)*(eg2(i)*eg3(i)-eg5(i)*eg5(i))
      egi2(i)=cdeti(i)*(eg1(i)*eg3(i)-eg6(i)*eg6(i))
      egi3(i)=cdeti(i)*(eg1(i)*eg2(i)-eg4(i)*eg4(i))
      egi4(i)=cdeti(i)*(eg5(i)*eg6(i)-eg4(i)*eg3(i))
      egi5(i)=cdeti(i)*(eg4(i)*eg6(i)-eg1(i)*eg5(i))
      egi6(i)=cdeti(i)*(eg4(i)*eg5(i)-eg2(i)*eg6(i))
   50 continue
c
c     second p-k stress
      do 60 i=lft,llt
      cdfac(i)=4.*dd*cdet(i)*(cdet(i)-1.)-2.*tc*cdeti(i)*cdeti(i)
      sp1(i)=ta+tb*(trace(i)-eg1(i))+cdfac(i)*egi1(i)
      sp2(i)=ta+tb*(trace(i)-eg2(i))+cdfac(i)*egi2(i)
      sp3(i)=ta+tb*(trace(i)-eg3(i))+cdfac(i)*egi3(i)
      sp4(i)=-eg4(i)*tb+cdfac(i)*egi4(i)
      sp5(i)=-eg5(i)*tb+cdfac(i)*egi5(i)
      sp6(i)=-eg6(i)*tb+cdfac(i)*egi6(i)
   60 continue
c
c     cauchy stress
      do 70 i=lft,llt
      q1(i)=eps1(i)*sp1(i)+eps2(i)*sp4(i)+eps3(i)*sp6(i)
      q2(i)=eps2(i)*sp2(i)+eps1(i)*sp4(i)+eps3(i)*sp5(i)
      q3(i)=eps3(i)*sp3(i)+eps1(i)*sp6(i)+eps2(i)*sp5(i)
      q4(i)=eps4(i)*sp1(i)+eps5(i)*sp4(i)+eps6(i)*sp6(i)
      q5(i)=eps5(i)*sp2(i)+eps4(i)*sp4(i)+eps6(i)*sp5(i)
      q6(i)=eps6(i)*sp3(i)+eps4(i)*sp6(i)+eps5(i)*sp5(i)
      q7(i)=eps7(i)*sp1(i)+eps8(i)*sp4(i)+eps9(i)*sp6(i)
      q8(i)=eps8(i)*sp2(i)+eps7(i)*sp4(i)+eps9(i)*sp5(i)
      q9(i)=eps9(i)*sp3(i)+eps7(i)*sp6(i)+eps8(i)*sp5(i)
   70 continue
c
      do 80 i=lft,llt
      sig1(i)=rx(i)*(eps1(i)*q1(i)+eps2(i)*q2(i)+eps3(i)*q3(i))
      sig2(i)=rx(i)*(eps4(i)*q4(i)+eps5(i)*q5(i)+eps6(i)*q6(i))
      sig3(i)=rx(i)*(eps7(i)*q7(i)+eps8(i)*q8(i)+eps9(i)*q9(i))
      sig4(i)=rx(i)*(eps4(i)*q1(i)+eps5(i)*q2(i)+eps6(i)*q3(i))
      sig5(i)=rx(i)*(eps7(i)*q4(i)+eps8(i)*q5(i)+eps9(i)*q6(i))
      sig6(i)=rx(i)*(eps7(i)*q1(i)+eps8(i)*q2(i)+eps9(i)*q3(i))
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i))*dt1+einc(i)
   80 continue
c
c     soundspeed
      do 90 i=lft,llt
      cb(i)=scb
   90 continue
c
      return
      end
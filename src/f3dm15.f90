      subroutine f3dm15 (cm)
c     implicit double precision (a-h,o-z)                                    dp
c
c     power law isotropic elastic plastic material
c
      common/bk02/iburn,dt1,dt2,isdo
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux11/po(128),sigo(128,6),deps(128),ak2(128),
     1 aj2(128),depn(128),scle(128),depi(128),
     2 t1(128),t2(128),t3(128),t4(128),t5(128),t6(128),ak(128)
      common/aux14/
     &sig1(128),sig2(128),sig3(128),sig4(128),
     &sig5(128),sig6(128),epx(128),
     &epx2(128),epx3(128),epx4(128),epx5(128),epx6(128),tmpf(128),
     &epsf(128),sj2(128),a(128),b(128),ywh(128),akt(128),
     &scale(128),d1d(128),d2d(128),d3d(128),effs(128),tmp(128),
     &efrc(128),sgmd(128)
      common/aux18/dd(128),def(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux35/rhoa(128),cb(128),davg(128),pp(128)
      common/aux36/lft,llt
      common/aux41/qq1(128),cbb(128),aj1(128)
      common/aux43/xm(128),p(128),xmua(128),specen(128),cc(128)
      common/eosd/pc(128),shrm(128)
      common/double/iprec,ncpw,unit
      dimension cm(*)
      data third /-.333333333333333/
      data zero,one /0.0,1.0/
      data iter /20/
c
      mx =48*(mxt(lft)-1)
      g  =cm(mx+1)
      ac =cm(mx+2)
      bc =cm(mx+3)
      xn  =cm(mx+4)
      c  =cm(mx+5)
      xm1  =cm(mx+6)
      tmpm=cm(mx+7)
      tmpr=cm(mx+8)
      epsi=1./cm(mx+9)
      cpi =1./cm(mx+10)/rhoa(lft)
      ispl=nint(cm(mx+12))-1
      cd1 =cm(mx+17)
      cd2 =cm(mx+18)
      cd3 =cm(mx+19)
      cd4 =cm(mx+20)
      cd5 =cm(mx+21)
      cd6 =cm(mx+22)
      xn1=xn-1.
      gdt=2.*dt1*g
      xmu3=3.0*g
      gd2=.5*gdt
      tfc=1./(tmpm-tmpr)
      opti=cm(mx+13)
c
      do 20 i=lft,llt
      pc(i)=epx5(i)
      shrm(i)=g
      davg(i)=third*(d1(i)+d2(i)+d3(i))
      d1d(i) =d1(i)+davg(i)
      d2d(i) =d2(i)+davg(i)
      d3d(i) =d3(i)+davg(i)
      epx2(i)=  max(epx2(i),zero)
      tmp(i) =tfc*xm(i)*epx2(i)*cpi
      tmpf(i)=1.0-tmp(i)**xm1
      effs(i)=2.*(d1d(i)**2+d2d(i)**2+d3d(i)**2
     &       +.5*(d4(i)**2+d5(i)**2+d6(i)**2))/3.
      effs(i)=  max(.0020*unit,epsi*sqrt(effs(i)))
      effs(i)=log(effs(i))
      epsf(i)=tmpf(i)*(1.+c*effs(i))
      epx(i)=epx(i)+.0001
      t1(i)  =sig1(i)+po(i)+gdt*d1d(i)
      t2(i)  =sig2(i)+po(i)+gdt*d2d(i)
      t3(i)  =sig3(i)+po(i)+gdt*d3d(i)
      t4(i)  =sig4(i)+gd2*d4(i)
      t5(i)  =sig5(i)+gd2*d5(i)
   20 t6(i)  =sig6(i)+gd2*d6(i)
      if (ispl.eq.2) then
      do 30 i=lft,llt
      davg(i) =po(i)-epx5(i)
      scale(i)=.5+sign(.5*unit,davg(i))
      pc(i)   =scale(i)*epx5(i)
      sig1(i)=scale(i)*sig1(i)
      sig2(i)=scale(i)*sig2(i)
      sig3(i)=scale(i)*sig3(i)
      sig4(i)=scale(i)*sig4(i)
      sig5(i)=scale(i)*sig5(i)
      sig6(i)=scale(i)*sig6(i)
      t1(i)  =scale(i)*t1(i)
      t2(i)  =scale(i)*t2(i)
      t3(i)  =scale(i)*t3(i)
      t4(i)  =scale(i)*t4(i)
      t5(i)  =scale(i)*t5(i)
      t6(i)  =scale(i)*t6(i)
   30 epx5(i)=pc(i)
      endif
      do 40 i=lft,llt
      a(i) =ac*epsf(i)
      b(i) =bc*epsf(i)
      ak(i)=a(i)+b(i)*epx(i)**xn
      aj2(i)=1.5*(t1(i)**2+t2(i)**2+t3(i)**2)
     &      +3.*(t4(i)*t4(i)+t5(i)*t5(i)+t6(i)*t6(i))
      ak2(i)=aj2(i)-ak(i)*ak(i)
      scle(i)=.50+sign(.5*unit,ak2(i))
   40 aj1(i)=sqrt(aj2(i))+1.-scle(i)
      if (opti.ne.0.0) then
      do 80 i=lft,llt
      if (scle(i).eq.0.0) go to 80
      xnb=xn*b(i)
      depi(i)=(aj1(i)-a(i)-b(i)*epx(i)**xn)/(xmu3+xnb*epx(i)**xn1)
      depsav=depi(i)
      do 70 ite=1,iter
      funct=xmu3*depi(i)+a(i)+b(i)*(epx(i)+depi(i))**xn-aj1(i)
      fntpr=xmu3+xnb*(epx(i)+depi(i))**xn1
      deldp=-funct/fntpr
      depi(i)=depi(i)+deldp
      if (abs(deldp/depi(i)).lt.000.000010) go to 80
   70 continue
      depi(i)=depsav
   80 continue
      else
      do 90 i=lft,llt
      xnb=xn*b(i)
   90 depi(i)=scle(i)*(aj1(i)-a(i)-b(i)*epx(i)**xn)/
     1  (xmu3+xnb*epx(i)**xn1)
      endif
      do 100 i=lft,llt
      depi(i)=scle(i)*  max(zero,depi(i))
      epx(i)=epx(i)+depi(i)
      ak(i)=a(i)+b(i)*epx(i)**xn
      deps(i)=1.-scle(i)*(1.0-ak(i)/aj1(i))
  100 continue
      do 110 i=lft,llt
      epx(i) =epx(i) -.0001
      sig1(i)=deps(i)*t1(i)
      sig2(i)=deps(i)*t2(i)
      sig3(i)=deps(i)*t3(i)
      sig4(i)=deps(i)*t4(i)
      sig5(i)=deps(i)*t5(i)
      sig6(i)=deps(i)*t6(i)
  110 continue
      if (cd6.gt.0.0) then
      do 120 i=lft,llt
      aj2(i)=1.5*(sig1(i)**2+sig2(i)**2+sig3(i)**2)
     &      +3.*(sig4(i)*sig4(i)+sig5(i)*sig5(i)+sig6(i)*sig6(i))
      sj2(i)=cd3*po(i)/(sqrt(aj2(i))+1.e-20)
      efrc(i)=(cd1+cd2*exp(sj2(i)))*(1.+cd4*effs(i))*(1.+cd5*tmp(i))
      epx6(i)=epx6(i)+depi(i)/efrc(i)
  120 continue
      do 130 i=lft,llt
      if(epx6(i).ge.1.0) then
      epx6(i)=1.0
      pc(i)  =0.0
      sig1(i)=0.0
      sig2(i)=0.0
      sig3(i)=0.0
      sig4(i)=0.0
      sig5(i)=0.0
      sig6(i)=0.0
      endif
  130 continue
      endif
      if(ispl.eq.1) then
      do 150 i=lft,llt
      aj2(i)=.5*(sig1(i)**2+sig2(i)**2+sig3(i)**2)+sig4(i)**2+sig5
     1 (i)**2+sig6(i)**2+1.e-12
  150 sj2(i)=sig1(i)*sig5(i)**2+sig2(i)*sig6(i)**2+sig3(i)*sig4(i)
     1      **2-sig1(i)*sig2(i)*sig3(i)-2.*sig4(i)*sig5(i)*sig6(i)
      do 160 i=lft,llt
      akt(i)=-sqrt(27./aj2(i))*sj2(i)*0.5/aj2(i)
      akt(i)=sign(  min(abs(akt(i)),one),akt(i))
  160 ywh(i)=acos(akt(i))*third
      do 170 i=lft,llt
  170 sj2(i)=2.*sqrt(aj2(i)*third)*cos(ywh(i))
      do 180 i=lft,llt
  180 davg(i)=po(i)-sj2(i)-epx5(i)
      do 190 i=lft,llt
  190 scale(i)=.50+sign(.5*unit,davg(i))
      do 200 i=lft,llt
      epx(i) =epx(i)-scle(i)*depi(i)
      pc(i)  =scale(i)*epx5(i)
      sig1(i)=scale(i)*sig1(i)
      sig2(i)=scale(i)*sig2(i)
      sig3(i)=scale(i)*sig3(i)
      sig4(i)=scale(i)*sig4(i)
      sig5(i)=scale(i)*sig5(i)
  200 sig6(i)=scale(i)*sig6(i)
      do 210 i=lft,llt
  210 epx5(i)=pc(i)
      endif
      return
      end
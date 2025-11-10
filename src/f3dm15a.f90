c     subroutine f3dm25(cm)                                             cray1
      subroutine f3dm25a(cm)                                            vax75
c
c.... optional vectorized version
c
c     implicit double precision(a-h,o-z)                                vax75
      parameter(tol=1.0e-7)
c     common/bk02/iburn,dt1,dt2,isdo                                    cray1
c     common/aux2/dd1(128),dd2(128),dd3(128),dd4(128),dd5(128),         cray1
c    1 dd6(128),wzzdt(128),wyydt(128),wxxdt(128)                        cray1
c     common/aux14/                                                     cray1
c    1 sig1(128),sig2(128),sig3(128),sig4(128),                         cray1
c    2 sig5(128),sig6(128),epx1(128), capa(128),                        cray1
c    3 epa1(128),epa2(128),epa4(128),epa5(128),epa6(128)                cray1
c     common/aux18/dd(128),def(128)                                     cray1
c     common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),        cray1
c    1             ix6(128),ix7(128),ix8(128),mxt(128),nmel             cray1
c     common/aux35/rhoa(128),cb(128),davg(128),p(128)                   cray1
c     common/aux36/lft,llt                                              cray1
      common/dbk02/iburn,dt1,dt2,isdo                                   vax75
      common/daux2/dd1(128),dd2(128),dd3(128),dd4(128),dd5(128),        vax75
     1 dd6(128),wzzdt(128),wyydt(128),wxxdt(128)                        vax75
      common/daux14/                                                    vax75
     1 sig1(128),sig2(128),sig3(128),sig4(128),                         vax75
     2 sig5(128),sig6(128),epx1(128), capa(128),                        vax75
     3 epa1(128),epa2(128),epa4(128),epa5(128),epa6(128)                vax75
      common/daux18/dd(128),def(128)                                    vax75
      common/daux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),       vax75
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel             vax75
      common/daux35/rhoa(128),cb(128),davg(128),p(128)                  vax75
      common/daux36/lft,llt                                             vax75
      common/dauxplt/ el,xl,evpi,sj1,sj2,tmises,fj1,xmtype,xit,nocon    vax75
      common/double/iprec,ncpw,unit
      dimension gtr11(128),gtr22(128),gtr33(128),gtr12(128),
     1          gtr23(128),gtr31(128)
      dimension s1(128),s2(128),s3(128),s4(128),s5(128),s6(128),
     1      x1tr(128),
     1      x2dtr(128),x1(128),x2d(128),tmises(128),tcrit(128)
      dimension f1tr(128),fe(128),fep(128),fc2tr(128),f2tr(128)
      dimension capan(128),capal(128),xk(128),
     1          evpn(128),devp(128),
     2          xkn(128),elcapn(128),
     3          devpb(128),x1crt(128),evp(128),iupd(128),imode(128),
     4          iter(128)
      dimension dhdk(128),dfdk(128),elcap(128),omega(128),dcd(128),
     1  f(128),delcap(128),delam(128),fac1(128),fac2(128),
     1  sdtr11(128),sdtr22(128),sdtr33(128),sdev(6,128),fbar(128)
      dimension  cm(1)
      data third /0.333333333333333/
c
c.... mtype :  0 = tension cutoff, 1 = elastic, 2 = failure,
c....          3 = cap mode,       4= compression corner mode
c....          5 = tension corner mode
c....          6 = 'gap region' (cap will catch up)
c.... ltype : 1 = soil, 2 = rock
c
      unit=1.0
      geop=0.
      mx=48*(mxt(lft)-1)
      bulk=cm(mx+1)
      shear=cm(mx+2)
      alpha=cm(mx+3)
      theta=cm(mx+4)
      gama=cm(mx+5)
      beta=cm(mx+6)
      r=cm(mx+7)
      d=cm(mx+8)
      w=cm(mx+9)
      cbar=cm(mx+18)
      falfac=cm(mx+19)
      alpha=alpha-falfac
      z=cm(mx+10)
      nplot=cm(mx+11)
      ivec=1
      if (cm(mx+17).ne.0.) ivec=0
      if (falfac .ne. 0.) then
      do 500 i=lft,llt
      trs=(sig1(i)+sig2(i)+sig3(i))/3.
      sdev(1,i)=sig1(i)-trs
      sdev(2,i)=sig2(i)-trs
      sdev(3,i)=sig3(i)-trs
      sdev(4,i)=sig4(i)
      sdev(5,i)=sig5(i)
      sdev(6,i)=sig6(i)
  500 continue
      do 510 i=lft,llt
      sig1(i)=sig1(i)-epa1(i)
      sig2(i)=sig2(i)-epa2(i)
      sig3(i)=sig3(i)+epa1(i)+epa2(i)
      sig4(i)=sig4(i)-epa4(i)
      sig5(i)=sig5(i)-epa5(i)
      sig6(i)=sig6(i)-epa6(i)
  510 continue
      endif
      ltype=cm(mx+12)
      tcut=cm(mx+13)
      fcut=cm(mx+16)
      t=max(fcut,tcut+3.*geop)
      fet=alpha - gama*exp(-beta*t) + theta*t
      fept = gama*beta*exp(-beta*t) + theta
c
      do 10 i=lft,llt
      cb(i)=bulk+4.*shear/3.
      sig1(i) = -sig1(i)
      sig2(i) = -sig2(i)
      sig3(i) = -sig3(i)
      sig4(i) = -sig4(i)
      sig5(i) = -sig5(i)
      sig6(i) = -sig6(i)
      dd1(i) = -dd1(i)
      dd2(i) = -dd2(i)
      dd3(i) = -dd3(i)
      dd4(i) = -dd4(i)/2.0
      dd5(i) = -dd5(i)/2.0
      dd6(i) = -dd6(i)/2.0
      iter(i)=0
   10 continue
      do 11 i=lft,llt
      davg(i)=(1./3.)*dd(i)
      p(i)=3.0*bulk*dt1*davg(i)
      gtr11(i) = sig1(i) + p(i) +2.0*shear*dt1*(dd1(i) - davg(i))
      gtr22(i) = sig2(i) + p(i) +2.0*shear*dt1*(dd2(i) - davg(i))
      gtr33(i) = sig3(i) + p(i) +2.0*shear*dt1*(dd3(i) - davg(i))
      gtr12(i) = sig4(i)        +2.0*shear*dt1* dd4(i)
      gtr23(i) = sig5(i)        +2.0*shear*dt1* dd5(i)
      gtr31(i) = sig6(i)        +2.0*shear*dt1* dd6(i)
      x1tr(i) = gtr11(i) + gtr22(i) + gtr33(i)
      s1(i) = gtr11(i) - (1./3.)*x1tr(i)
      s2(i) = gtr22(i) - (1./3.)*x1tr(i)
      s3(i) = gtr33(i) - (1./3.)*x1tr(i)
      sdtr11(i)=s1(i)
      sdtr22(i)=s2(i)
      sdtr33(i)=s3(i)
      x2dtr(i)=0.5*(s1(i)**2 + s2(i)**2 + s3(i)**2
     1 + 2.*(gtr12(i)**2 + gtr23(i)**2 + gtr31(i)**2) )
      x2dtr(i)=sqrt(x2dtr(i))
   11 continue
      do 13 i=lft,llt
      fe(i) = alpha - gama*exp(-beta*capa(i)) + theta*capa(i)
      xkn(i) = capa(i) + r*fe(i)
      elcapn(i) = max(capa(i),0.0*unit)
      tmises(i)=abs(xkn(i) - elcapn(i))/r
   13 continue
c
      do 12 i=lft,llt
      fe(i) = alpha - gama*exp(-beta*x1tr(i)) + theta*x1tr(i)
      f1tr(i) = x2dtr(i) - min(fe(i),tmises(i))
      tcrit(i) = t - 9.*bulk/shear*(x2dtr(i) - fet)*fept
      fe(i) = alpha - gama*exp(-beta*elcapn(i)) + theta*elcapn(i)
      fep(i) = beta*gama*exp(-beta*elcapn(i)) + theta
      fc2tr(i)=((xkn(i)-elcapn(i))**2-(x1tr(i)-elcapn(i))**2)/r**2
      f2tr(i)=x2dtr(i)**2 - fc2tr(i)
      x1crt(i) = elcapn(i) - (x2dtr(i) - fe(i))
     1    *9.*bulk*fep(i)/shear
      fe(i) = alpha - gama*exp(-beta*capa(i)) + theta*capa(i)
      capal(i) = min(0.0*unit,capa(i) - tol*fe(i))
      fe(i) = alpha - gama*exp(-beta*capal(i)) + theta*capal(i)
      xk(i) = capal(i) + r*fe(i)
      evpn(i) =  w*(1. - exp(d*(z-xkn(i))))
      devpb(i) = w*(1. - exp(d*(z-xk(i)))) - evpn(i)
      capan(i) = capa(i)
      iupd(i)=1
   12 continue
      do 20 i=lft,llt
      if( (x1tr(i).le. t) .and. (x2dtr(i).le.fet) .and. (ltype.eq.1)
     1  .and. (capan(i).gt.0.0) .and. (devpb(i).ge.0.0) ) then
           imode(i)=2
      elseif( (x1tr(i).le. t) .and. (x2dtr(i).le.fet) .and.
     1   (ltype.eq.1)
     1  .and. (capan(i).gt.0.0) .and. (devpb(i).lt.0.0) ) then
           imode(i)=7
      elseif( (x1tr(i).le. t) .and. (x2dtr(i).le.fet) .and.
     1  ((ltype.eq.2).or.(capan(i).le.0.0)) ) then
           imode(i)=3
      elseif( (x1tr(i).le. t) .and. (x2dtr(i).gt.fet) .and.
     1  (x1tr(i).le.tcrit(i)) .and. (ltype.eq.1)
     2  .and. (capan(i).gt.0.0) .and. (devpb(i).ge.0.0) ) then
           imode(i)=4
      elseif( (x1tr(i).le. t) .and. (x2dtr(i).gt.fet) .and.
     1  (x1tr(i).le.tcrit(i)) .and. (ltype.eq.1)
     2  .and. (capan(i).gt.0.0) .and. (devpb(i).lt.0.0) ) then
           imode(i)=6
      elseif( (x1tr(i).le. t) .and. (x2dtr(i).gt.fet) .and.
     1  (x1tr(i).le.tcrit(i)) .and. ((ltype.eq.2) .or.
     2  (capan(i).le.0.0) ) ) then
           imode(i)=5
      elseif( (x1tr(i).le. t) .and. (x2dtr(i).gt.fet) .and.
     1  (x1tr(i).gt.tcrit(i)) .and. (capan(i).ge.0.0) ) then
           imode(i)=10
      elseif( (x1tr(i).le. t) .and. (x2dtr(i).gt.fet) .and.
     1  (x1tr(i).gt.tcrit(i)) .and. (capan(i).lt.0.0) ) then
           imode(i)=8
      elseif( (x1tr(i).gt. t) .and. (x1tr(i).le.elcapn(i))
     1  .and. (f1tr(i).le.tol) ) then
           imode(i)=1
      elseif( (x1tr(i).gt. t) .and. (x1tr(i).le.elcapn(i))
     1  .and. (f1tr(i).gt.tol) .and. (x1tr(i).ge. x1crt(i)) ) then
           imode(i)=9
      elseif( (x1tr(i).gt. t) .and. (x1tr(i).le.elcapn(i))
     1  .and. (f1tr(i).gt.tol) .and. (x1tr(i).lt. x1crt(i))
     2  .and. (capan(i).ge.0.0) ) then
           imode(i)=10
      elseif( (x1tr(i).gt. t) .and. (x1tr(i).le.elcapn(i))
     1  .and. (f1tr(i).gt.tol) .and. (x1tr(i).lt. x1crt(i))
     2  .and. (capan(i).lt.0.0) ) then
           imode(i)=8
      elseif( (x1tr(i).gt. t) .and. (x1tr(i).gt.elcapn(i))
     1  .and. (f2tr(i).lt.tol)) then
           imode(i)=1
      elseif( (x1tr(i).gt. t) .and. (x1tr(i).gt.elcapn(i))
     1  .and. (f2tr(i).ge.tol)) then
           imode(i)=11
      else
           stop 'f3dm251'
      endif
   20 continue
c
      do 110 i=lft,llt
      if(imode(i).eq.1) then
      x1(i) = x1tr(i)
      x2d(i) = x2dtr(i)
      capa(i) = capan(i)
      p(i) = third*x1(i) + geop
      sig1(i) = s1(i) + p(i)
      sig2(i) = s2(i) + p(i)
      sig3(i) = s3(i) + p(i)
      sig4(i) = gtr12(i)
      sig5(i) = gtr23(i)
      sig6(i) = gtr31(i)
      fe(i) = alpha - gama*exp(-beta*capa(i)) + theta*capa(i)
      xk(i) = capa(i) + r*fe(i)
      evp(i) = w*(1. - exp(d*(z-xk(i))))
      iupd(i)=0
      endif
  110 continue
      idone=0
      do 15 i=lft,llt
      idone=idone+iupd(i)
   15 continue
      if(idone.eq.0) go to 900
      do 30 i=lft,llt
      if(imode(i).eq.2) then
      x1(i)=t
      x2d(i)=x2dtr(i)
      capa(i)=0.0
      p(i)=third*x1(i) + geop
      sig1(i) = s1(i) + p(i)
      sig2(i) = s2(i) + p(i)
      sig3(i) = s3(i) + p(i)
      sig4(i) = gtr12(i)
      sig5(i) = gtr23(i)
      sig6(i) = gtr31(i)
      xk(i) = alpha - gama
      evp(i)=w*(1. - exp(d*(z-xk(i))))
      iupd(i)=0
      endif
   30 continue
      do 50 i=lft,llt
      if(imode(i).eq.3) then
      x1(i)=t
      x2d(i)=x2dtr(i)
      capa(i)=capan(i)
      p(i)=third*x1(i) + geop
      sig1(i) = s1(i) + p(i)
      sig2(i) = s2(i) + p(i)
      sig3(i) = s3(i) + p(i)
      sig4(i) = gtr12(i)
      sig5(i) = gtr23(i)
      sig6(i) = gtr31(i)
      fe(i) = alpha - gama*exp(-beta*capa(i)) + theta*capa(i)
      xk(i) = capa(i) + r*fe(i)
      evp(i)=w*(1. - exp(d*(z-xk(i))))
      iupd(i)=0
      endif
   50 continue
c
c.... new mode
c
      do 60 i=lft,llt
      if(imode(i).eq.4) then
      x1(i)=t
      x2d(i)=fet
      capa(i)=0.0
      p(i)=third*x1(i) + geop
      ratio = x2d(i)/x2dtr(i)
      sig1(i) = s1(i)*ratio + p(i)
      sig2(i) = s2(i)*ratio + p(i)
      sig3(i) = s3(i)*ratio + p(i)
      sig4(i) = gtr12(i)*ratio
      sig5(i) = gtr23(i)*ratio
      sig6(i) = gtr31(i)*ratio
      fe(i) = alpha - gama*exp(-beta*capa(i)) + theta*capa(i)
      xk(i) = capa(i) + r*fe(i)
      evp(i)=w*(1. - exp(d*(z-xk(i))))
      iupd(i)=0
      endif
   60 continue
      do 80 i=lft,llt
      if(imode(i).eq.5) then
      x1(i)=t
      x2d(i)=fet
      capa(i) = capan(i)
      p(i) = third*x1(i) + geop
      ratio=x2d(i)/x2dtr(i)
      sig1(i) = s1(i)*ratio + p(i)
      sig2(i) = s2(i)*ratio + p(i)
      sig3(i) = s3(i)*ratio + p(i)
      sig4(i) = gtr12(i)*ratio
      sig5(i) = gtr23(i)*ratio
      sig6(i) = gtr31(i)*ratio
      fe(i) = alpha - gama*exp(-beta*capa(i)) + theta*capa(i)
      xk(i) = capa(i) + r*fe(i)
      evp(i) = w*(1. - exp(d*(z-xk(i))))
      iupd(i)=0
      endif
   80 continue
      do 70 i=lft,llt
      if (imode(i).eq.6) then
      x1(i)=t
      x2d(i)=fet
      x1old = sig1(i) + sig2(i) + sig3(i)
      devp(i) =  dd(i) - (x1(i) - x1old)/(3.*bulk)
      xhat = min(devpb(i),devp(i))
      capa(i) = capa(i) + devp(i)*(capal(i) - capan(i))/xhat
      capa(i) = max(capa(i),0.0*unit)
      p(i) = third*x1(i) + geop
      ratio=x2d(i)/x2dtr(i)
      sig1(i) = s1(i)*ratio + p(i)
      sig2(i) = s2(i)*ratio + p(i)
      sig3(i) = s3(i)*ratio + p(i)
      sig4(i) = gtr12(i)*ratio
      sig5(i) = gtr23(i)*ratio
      sig6(i) = gtr31(i)*ratio
      fe(i) = alpha - gama*exp(-beta*capa(i)) + theta*capa(i)
      xk(i) = capa(i) + r*fe(i)
      evp(i) = w*(1. - exp(d*(z-xk(i))))
      iupd(i)=0
      endif
   70 continue
      do 40 i=lft,llt
      if( imode(i).eq.7) then
      x1(i)=t
      x2d(i)=x2dtr(i)
      x1old = sig1(i) + sig2(i) + sig3(i)
      devp(i) =  dd(i) - (x1(i) - x1old)/(3.*bulk)
      xhat = min(devpb(i),devp(i))
      capa(i) = capa(i) + devp(i)*(capal(i) - capan(i))/xhat
      capa(i) = max(capa(i),0.0*unit)
      p(i) = third*x1(i) + geop
      sig1(i) = s1(i) + p(i)
      sig2(i) = s2(i) + p(i)
      sig3(i) = s3(i) + p(i)
      sig4(i) = gtr12(i)
      sig5(i) = gtr23(i)
      sig6(i) = gtr31(i)
      fe(i) = alpha - gama*exp(-beta*capa(i)) + theta*capa(i)
      xk(i) = capa(i) + r*fe(i)
      evp(i) = w*(1. - exp(d*(z-xk(i))))
      iupd(i)=0
      endif
   40 continue
c
c.... new mode
c
      do 100 i=lft,llt
      if(imode(i).eq.8) then
      x1(i) = x1tr(i)
      fe(i) = alpha - gama*exp(-beta*x1(i)) + theta*x1(i)
      x2d(i)=min(fe(i),tmises(i))
      capa(i) = capan(i)
      ratio = x2d(i)/x2dtr(i)
      p(i) = third*x1(i) + geop
      sig1(i) = s1(i)*ratio + p(i)
      sig2(i) = s2(i)*ratio + p(i)
      sig3(i) = s3(i)*ratio + p(i)
      sig4(i) = gtr12(i)*ratio
      sig5(i) = gtr23(i)*ratio
      sig6(i) = gtr31(i)*ratio
      fe(i) = alpha - gama*exp(-beta*capa(i)) + theta*capa(i)
      xk(i) = capa(i) + r*fe(i)
      evp(i) = w*(1. - exp(d*(z-xk(i))))
      iupd(i)=0
      endif
  100 continue
      do 120 i=lft,llt
      if(imode(i).eq.9) then
      x1(i) = elcapn(i)
      x2d(i) = alpha - gama*exp(-beta*x1(i)) + theta*x1(i)
      capa(i) = capan(i)
      ratio = x2d(i)/x2dtr(i)
      p(i) = third*x1(i) + geop
      sig1(i) = s1(i)*ratio + p(i)
      sig2(i) = s2(i)*ratio + p(i)
      sig3(i) = s3(i)*ratio + p(i)
      sig4(i) = gtr12(i)*ratio
      sig5(i) = gtr23(i)*ratio
      sig6(i) = gtr31(i)*ratio
      fe(i) = alpha - gama*exp(-beta*capa(i)) + theta*capa(i)
      xk(i) = capa(i) + r*fe(i)
      evp(i) = w*(1. - exp(d*(z-xk(i))))
      iupd(i)=0
      endif
  120 continue
      idone=0
      do 25 i=lft,llt
      idone=idone+iupd(i)
   25 continue
      if(idone.eq.0) go to 900
c
      do 90 i=lft,llt
      if(imode(i).eq.10 .and. ivec.eq.0) then
      sig1(i)=gtr11(i)
      sig2(i)=gtr22(i)
      sig3(i)=gtr33(i)
      sig4(i)=gtr12(i)
      sig5(i)=gtr23(i)
      sig6(i)=gtr31(i)
c
      call feit (capan(i),x1tr(i),x2dtr(i),t,alpha,gama,beta,
     1 theta,w,d,r,bulk,shear,x1(i),capa(i),sig1(i),sig2(i),
     2 sig3(i),sig4(i),sig5(i),sig6(i),iter(i),nocon)
c
      if(x1(i) .gt. elcapn(i)) x1(i)=elcapn(i)
      if( (ltype.eq.2) .or. (capan(i).eq.0.0) ) capa(i)=capan(i)
      if( x1(i) .gt. capa(i)) capa(i) = x1(i)
      if((ltype.eq.1).and.(capan(i).ge.0.0))
     1    capa(i)=max(capa(i),0.0*unit)
      fe(i) = alpha - gama*exp(-beta*x1(i)) + theta*x1(i)
      x2d(i)=min(fe(i),tmises(i))
      ratio = x2d(i)/x2dtr(i)
      p(i) = third*x1(i) + geop
      sig1(i) = s1(i)*ratio + p(i)
      sig2(i) = s2(i)*ratio + p(i)
      sig3(i) = s3(i)*ratio + p(i)
      sig4(i) = gtr12(i)*ratio
      sig5(i) = gtr23(i)*ratio
      sig6(i) = gtr31(i)*ratio
      fe(i) = alpha - gama*exp(-beta*capa(i)) + theta*capa(i)
      xk(i) = capa(i) + r*fe(i)
      evp(i) = w*(1. - exp(d*(z-xk(i))))
      iupd(i)=0
      endif
   90 continue
c
      do 95 i=lft,llt
      if(imode(i).eq.10 .and. ivec.eq.1) then
      sig1(i)=gtr11(i)
      sig2(i)=gtr22(i)
      sig3(i)=gtr33(i)
      sig4(i)=gtr12(i)
      sig5(i)=gtr23(i)
      sig6(i)=gtr31(i)
      iter(i)=4
      capa(i)=capan(i)
      x1(i)=x1tr(i)
      x2d(i)=x2dtr(i)
      s1(i)=sig1(i)-x1tr(i)/3.
      s2(i)=sig2(i)-x1tr(i)/3.
      s3(i)=sig3(i)-x1tr(i)/3.
      s4(i)=sig4(i)
      s5(i)=sig5(i)
      s6(i)=sig6(i)
      xk(i)=capa(i)+r*(alpha-gama*exp(-beta*capa(i))+theta*capa(i))
      dhdk(i)=w*d*exp(-d*xk(i))*(1.+r*(theta+gama*beta
     1     *exp(-beta*capa(i))))
      omega(i)=theta+gama*beta*exp(-beta*x1(i))
      dcd(i)=shear+9.*bulk*omega(i)**2
      f(i)=x2d(i)-(alpha-gama*exp(-beta*x1(i))+theta*x1(i))
      delcap(i)=-3.*omega(i)*f(i)/(dcd(i)*dhdk(i))
      delam(i)=-dhdk(i)*delcap(i)/(3.*omega(i))
      capa(i)=capa(i)+delcap(i)
      xk(i)=capa(i)+r*(alpha-gama*exp(-beta*capa(i))+theta*capa(i))
      fac1(i)=shear/x2d(i)
      fac2(i)=3.*bulk*omega(i)
      sig1(i)=sig1(i)-delam(i)*(fac1(i)*s1(i)-fac2(i))
      sig2(i)=sig2(i)-delam(i)*(fac1(i)*s2(i)-fac2(i))
      sig3(i)=sig3(i)-delam(i)*(fac1(i)*s3(i)-fac2(i))
      sig4(i)=sig4(i)-delam(i)*fac1(i)*s4(i)
      sig5(i)=sig5(i)-delam(i)*fac1(i)*s5(i)
      sig6(i)=sig6(i)-delam(i)*fac1(i)*s6(i)
      x1(i)=sig1(i)+sig2(i)+sig3(i)
      s1(i)=sig1(i)-x1(i)/3.
      s2(i)=sig2(i)-x1(i)/3.
      s3(i)=sig3(i)-x1(i)/3.
      s4(i)=sig4(i)
      s5(i)=sig5(i)
      s6(i)=sig6(i)
      x2d(i)=sqrt(.5*(s1(i)**2+s2(i)**2+s3(i)**2)
     1       +s4(i)**2+s5(i)**2+s6(i)**2)
      xk(i)=capa(i)+r*(alpha-gama*exp(-beta*capa(i))+theta*capa(i))
      dhdk(i)=w*d*exp(-d*xk(i))*(1.+r*(theta+gama*beta
     1  *exp(-beta*capa(i))))
      omega(i)=theta+gama*beta*exp(-beta*x1(i))
      dcd(i)=shear+9.*bulk*omega(i)**2
      f(i)=x2d(i)-(alpha-gama*exp(-beta*x1(i))+theta*x1(i))
      delcap(i)=-3.*omega(i)*f(i)/(dcd(i)*dhdk(i))
      delam(i)=-dhdk(i)*delcap(i)/(3.*omega(i))
      capa(i)=capa(i)+delcap(i)
      xk(i)=capa(i)+r*(alpha-gama*exp(-beta*capa(i))+theta*capa(i))
      fac1(i)=shear/x2d(i)
      fac2(i)=3.*bulk*omega(i)
      sig1(i)=sig1(i)-delam(i)*(fac1(i)*s1(i)-fac2(i))
      sig2(i)=sig2(i)-delam(i)*(fac1(i)*s2(i)-fac2(i))
      sig3(i)=sig3(i)-delam(i)*(fac1(i)*s3(i)-fac2(i))
      sig4(i)=sig4(i)-delam(i)*fac1(i)*s4(i)
      sig5(i)=sig5(i)-delam(i)*fac1(i)*s5(i)
      sig6(i)=sig6(i)-delam(i)*fac1(i)*s6(i)
      x1(i)=sig1(i)+sig2(i)+sig3(i)
      s1(i)=sig1(i)-x1(i)/3.
      s2(i)=sig2(i)-x1(i)/3.
      s3(i)=sig3(i)-x1(i)/3.
      s4(i)=sig4(i)
      s5(i)=sig5(i)
      s6(i)=sig6(i)
      x2d(i)=sqrt(.5*(s1(i)**2+s2(i)**2+s3(i)**2)
     1       +s4(i)**2+s5(i)**2+s6(i)**2)
      endif
   95 continue
      do 97 i=lft,llt
      if(imode(i).eq.10 .and. ivec.eq.1) then
      xk(i)=capa(i)+r*(alpha-gama*exp(-beta*capa(i))+theta*capa(i))
      dhdk(i)=w*d*exp(-d*xk(i))*(1.+r*(theta+gama
     1  *beta*exp(-beta*capa(i))))
      omega(i)=theta+gama*beta*exp(-beta*x1(i))
      dcd(i)=shear+9.*bulk*omega(i)**2
      f(i)=x2d(i)-(alpha-gama*exp(-beta*x1(i))+theta*x1(i))
      delcap(i)=-3.*omega(i)*f(i)/(dcd(i)*dhdk(i))
      delam(i)=-dhdk(i)*delcap(i)/(3.*omega(i))
      capa(i)=capa(i)+delcap(i)
      xk(i)=capa(i)+r*(alpha-gama*exp(-beta*capa(i))+theta*capa(i))
      fac1(i)=shear/x2d(i)
      fac2(i)=3.*bulk*omega(i)
      sig1(i)=sig1(i)-delam(i)*(fac1(i)*s1(i)-fac2(i))
      sig2(i)=sig2(i)-delam(i)*(fac1(i)*s2(i)-fac2(i))
      sig3(i)=sig3(i)-delam(i)*(fac1(i)*s3(i)-fac2(i))
      sig4(i)=sig4(i)-delam(i)*fac1(i)*s4(i)
      sig5(i)=sig5(i)-delam(i)*fac1(i)*s5(i)
      sig6(i)=sig6(i)-delam(i)*fac1(i)*s6(i)
      x1(i)=sig1(i)+sig2(i)+sig3(i)
      s1(i)=sig1(i)-x1(i)/3.
      s2(i)=sig2(i)-x1(i)/3.
      s3(i)=sig3(i)-x1(i)/3.
      s4(i)=sig4(i)
      s5(i)=sig5(i)
      s6(i)=sig6(i)
      x2d(i)=sqrt(.5*(s1(i)**2+s2(i)**2+s3(i)**2)
     1       +s4(i)**2+s5(i)**2+s6(i)**2)
      xk(i)=capa(i)+r*(alpha-gama*exp(-beta*capa(i))+theta*capa(i))
      dhdk(i)=w*d*exp(-d*xk(i))*(1.+r*(theta+gama
     1   *beta*exp(-beta*capa(i))))
      omega(i)=theta+gama*beta*exp(-beta*x1(i))
      dcd(i)=shear+9.*bulk*omega(i)**2
      f(i)=x2d(i)-(alpha-gama*exp(-beta*x1(i))+theta*x1(i))
      delcap(i)=-3.*omega(i)*f(i)/(dcd(i)*dhdk(i))
      delam(i)=-dhdk(i)*delcap(i)/(3.*omega(i))
      capa(i)=capa(i)+delcap(i)
      xk(i)=capa(i)+r*(alpha-gama*exp(-beta*capa(i))+theta*capa(i))
      fac1(i)=shear/x2d(i)
      fac2(i)=3.*bulk*omega(i)
      sig1(i)=sig1(i)-delam(i)*(fac1(i)*s1(i)-fac2(i))
      sig2(i)=sig2(i)-delam(i)*(fac1(i)*s2(i)-fac2(i))
      sig3(i)=sig3(i)-delam(i)*(fac1(i)*s3(i)-fac2(i))
      sig4(i)=sig4(i)-delam(i)*fac1(i)*s4(i)
      sig5(i)=sig5(i)-delam(i)*fac1(i)*s5(i)
      sig6(i)=sig6(i)-delam(i)*fac1(i)*s6(i)
      x1(i)=sig1(i)+sig2(i)+sig3(i)
      s1(i)=sig1(i)-x1(i)/3.
      s2(i)=sig2(i)-x1(i)/3.
      s3(i)=sig3(i)-x1(i)/3.
      s4(i)=sig4(i)
      s5(i)=sig5(i)
      s6(i)=sig6(i)
      x2d(i)=sqrt(.5*(s1(i)**2+s2(i)**2+s3(i)**2)
     1       +s4(i)**2+s5(i)**2+s6(i)**2)
      endif
   97 continue
      do 98 i=lft,llt
      if(imode(i).eq.10 .and. ivec.eq.1) then
      if(x1(i) .gt. elcapn(i)) x1(i)=elcapn(i)
      if( (ltype.eq.2) .or. (capan(i).eq.0.0) ) capa(i)=capan(i)
      if( x1(i) .gt. capa(i)) capa(i) = x1(i)
      if((ltype.eq.1).and.(capan(i).ge.0.0))
     1        capa(i)=max(capa(i),0.0*unit)
      endif
   98 continue
c
      do 99 i=lft,llt
      if(imode(i).eq.10 .and. ivec.eq.1) then
      fe(i) = alpha - gama*exp(-beta*x1(i)) + theta*x1(i)
      x2d(i)=min(fe(i),tmises(i))
      ratio = x2d(i)/x2dtr(i)
      p(i) = third*x1(i) + geop
      sig1(i) = sdtr11(i)*ratio + p(i)
      sig2(i) = sdtr22(i)*ratio + p(i)
      sig3(i) = sdtr33(i)*ratio + p(i)
      sig4(i) = gtr12(i)*ratio
      sig5(i) = gtr23(i)*ratio
      sig6(i) = gtr31(i)*ratio
      fe(i) = alpha - gama*exp(-beta*capa(i)) + theta*capa(i)
      xk(i) = capa(i) + r*fe(i)
      evp(i) = w*(1. - exp(d*(z-xk(i))))
      iupd(i)=0
      endif
   99 continue
      do 160 i=lft,llt
      if(imode(i).eq.11 .and. ivec.eq.0) then
      sig1(i)=gtr11(i)
      sig2(i)=gtr22(i)
      sig3(i)=gtr33(i)
      sig4(i)=gtr12(i)
      sig5(i)=gtr23(i)
      sig6(i)=gtr31(i)
c
      call fcit (capan(i),x1tr(i),x2dtr(i),t,alpha,gama,beta,
     1 theta,w,d,r,bulk,shear,x1(i),capa(i),sig1(i),sig2(i),
     2 sig3(i),sig4(i),sig5(i),sig6(i),iter(i),nocon)
c
      fe(i) = alpha - gama*exp(-beta*capa(i)) + theta*capa(i)
      xk(i) = capa(i) + r*fe(i)
      evp(i) = w*(1. - exp(d*(z-xk(i))))
      iupd(i)=0
      endif
  160 continue
      do 165 i=lft,llt
      if(imode(i).eq.11 .and. ivec.eq.1) then
      sig1(i)=gtr11(i)
      sig2(i)=gtr22(i)
      sig3(i)=gtr33(i)
      sig4(i)=gtr12(i)
      sig5(i)=gtr23(i)
      sig6(i)=gtr31(i)
      iter(i)=4
      capa(i)=capan(i)
      x1(i)=x1tr(i)
      x2d(i)=x2dtr(i)
      s1(i)=sig1(i)-x1tr(i)/3.
      s2(i)=sig2(i)-x1tr(i)/3.
      s3(i)=sig3(i)-x1tr(i)/3.
      s4(i)=sig4(i)
      s5(i)=sig5(i)
      s6(i)=sig6(i)
      xk(i)=capa(i)+r*(alpha-gama*exp(-beta*capa(i))+theta*capa(i))
      dhdk(i)=w*d*exp(-d*xk(i))*(1.+r*(theta+gama
     1    *beta*exp(-beta*capa(i))))
      if(capa(i).ge.0.0) then
      dfdk(i)=-2.*(abs(x1(i)-capa(i))/r**2
     1    + (alpha-gama*exp(-beta*capa(i))
     1    +theta*capa(i))*(theta+gama*beta*exp(-beta*capa(i))))
      else
      dfdk(i)=-2.*xk(i)*(1.+r*(theta+gama*beta
     1    *exp(-beta*capa(i))))/r**2
      endif
      elcap(i)=max(capa(i),0.0*unit)
      omega(i)=min(-2.*abs(x1(i)-elcap(i))/r**2,-1.e-15*unit)
      dcd(i)=4.*shear*x2d(i)**2 + 9.*bulk*(2.*(x1(i)
     1   -elcap(i))/r**2)**2
      f(i)=x2d(i)**2 + (x1(i)-elcap(i))**2/r**2
     1     - (xk(i)-elcap(i))**2/r**2
      delcap(i)=-f(i)/(dfdk(i)+(dcd(i)*dhdk(i))/(3.*omega(i)))
      delam(i)=-dhdk(i)*delcap(i)/(3.*omega(i))
      capa(i)=capa(i)+delcap(i)
      xk(i)=capa(i)+r*(alpha-gama*exp(-beta*capa(i))+theta*capa(i))
c     elcap=max(capa(i),0.0*unit)
      fac1(i)=2.*shear
      fac2(i)=6.*bulk*abs(x1(i)-elcap(i))/r**2
      sig1(i)=sig1(i)-delam(i)*(fac1(i)*s1(i)+fac2(i))
      sig2(i)=sig2(i)-delam(i)*(fac1(i)*s2(i)+fac2(i))
      sig3(i)=sig3(i)-delam(i)*(fac1(i)*s3(i)+fac2(i))
      sig4(i)=sig4(i)-delam(i)*fac1(i)*s4(i)
      sig5(i)=sig5(i)-delam(i)*fac1(i)*s5(i)
      sig6(i)=sig6(i)-delam(i)*fac1(i)*s6(i)
      x1(i)=sig1(i)+sig2(i)+sig3(i)
      s1(i)=sig1(i)-x1(i)/3.
      s2(i)=sig2(i)-x1(i)/3.
      s3(i)=sig3(i)-x1(i)/3.
      s4(i)=sig4(i)
      s5(i)=sig5(i)
      s6(i)=sig6(i)
      x2d(i)=sqrt(.5*(s1(i)**2+s2(i)**2+s3(i)**2)
     1 +s4(i)**2+s5(i)**2+s6(i)**2)
      endif
  165 continue
      do 166 i=lft,llt
      if(imode(i).eq.11 .and. ivec.eq.1) then
      xk(i)=capa(i)+r*(alpha-gama*exp(-beta*capa(i))+theta*capa(i))
      dhdk(i)=w*d*exp(-d*xk(i))*(1.+r*(theta+gama
     1    *beta*exp(-beta*capa(i))))
      if(capa(i).ge.0.0) then
      dfdk(i)=-2.*(abs(x1(i)-capa(i))/r**2
     1    + (alpha-gama*exp(-beta*capa(i))
     1    +theta*capa(i))*(theta+gama*beta*exp(-beta*capa(i))))
      else
      dfdk(i)=-2.*xk(i)*(1.+r*(theta+gama*beta
     1    *exp(-beta*capa(i))))/r**2
      endif
      elcap(i)=max(capa(i),0.0*unit)
      omega(i)=min(-2.*abs(x1(i)-elcap(i))/r**2,-1.e-15*unit)
      dcd(i)=4.*shear*x2d(i)**2 + 9.*bulk*(2.*(x1(i)
     1   -elcap(i))/r**2)**2
      f(i)=x2d(i)**2 + (x1(i)-elcap(i))**2/r**2
     1     - (xk(i)-elcap(i))**2/r**2
      delcap(i)=-f(i)/(dfdk(i)+(dcd(i)*dhdk(i))/(3.*omega(i)))
      delam(i)=-dhdk(i)*delcap(i)/(3.*omega(i))
      capa(i)=capa(i)+delcap(i)
      xk(i)=capa(i)+r*(alpha-gama*exp(-beta*capa(i))+theta*capa(i))
c     elcap=max(capa(i),0.0*unit)
      fac1(i)=2.*shear
      fac2(i)=6.*bulk*abs(x1(i)-elcap(i))/r**2
      sig1(i)=sig1(i)-delam(i)*(fac1(i)*s1(i)+fac2(i))
      sig2(i)=sig2(i)-delam(i)*(fac1(i)*s2(i)+fac2(i))
      sig3(i)=sig3(i)-delam(i)*(fac1(i)*s3(i)+fac2(i))
      sig4(i)=sig4(i)-delam(i)*fac1(i)*s4(i)
      sig5(i)=sig5(i)-delam(i)*fac1(i)*s5(i)
      sig6(i)=sig6(i)-delam(i)*fac1(i)*s6(i)
      x1(i)=sig1(i)+sig2(i)+sig3(i)
      s1(i)=sig1(i)-x1(i)/3.
      s2(i)=sig2(i)-x1(i)/3.
      s3(i)=sig3(i)-x1(i)/3.
      s4(i)=sig4(i)
      s5(i)=sig5(i)
      s6(i)=sig6(i)
      x2d(i)=sqrt(.5*(s1(i)**2+s2(i)**2+s3(i)**2)
     1 +s4(i)**2+s5(i)**2+s6(i)**2)
      endif
  166 continue
      do 167 i=lft,llt
      if(imode(i).eq.11 .and. ivec.eq.1) then
      xk(i)=capa(i)+r*(alpha-gama*exp(-beta*capa(i))+theta*capa(i))
      dhdk(i)=w*d*exp(-d*xk(i))*(1.+r*(theta+gama
     1    *beta*exp(-beta*capa(i))))
      if(capa(i).ge.0.0) then
      dfdk(i)=-2.*(abs(x1(i)-capa(i))/r**2
     1    + (alpha-gama*exp(-beta*capa(i))
     1    +theta*capa(i))*(theta+gama*beta*exp(-beta*capa(i))))
      else
      dfdk(i)=-2.*xk(i)*(1.+r*(theta+gama*beta
     1    *exp(-beta*capa(i))))/r**2
      endif
      elcap(i)=max(capa(i),0.0*unit)
      omega(i)=min(-2.*abs(x1(i)-elcap(i))/r**2,-1.e-15*unit)
      dcd(i)=4.*shear*x2d(i)**2 + 9.*bulk*(2.*(x1(i)
     1   -elcap(i))/r**2)**2
      f(i)=x2d(i)**2 + (x1(i)-elcap(i))**2/r**2
     1     - (xk(i)-elcap(i))**2/r**2
      delcap(i)=-f(i)/(dfdk(i)+(dcd(i)*dhdk(i))/(3.*omega(i)))
      delam(i)=-dhdk(i)*delcap(i)/(3.*omega(i))
      capa(i)=capa(i)+delcap(i)
      xk(i)=capa(i)+r*(alpha-gama*exp(-beta*capa(i))+theta*capa(i))
c     elcap=max(capa(i),0.0*unit)
      fac1(i)=2.*shear
      fac2(i)=6.*bulk*abs(x1(i)-elcap(i))/r**2
      sig1(i)=sig1(i)-delam(i)*(fac1(i)*s1(i)+fac2(i))
      sig2(i)=sig2(i)-delam(i)*(fac1(i)*s2(i)+fac2(i))
      sig3(i)=sig3(i)-delam(i)*(fac1(i)*s3(i)+fac2(i))
      sig4(i)=sig4(i)-delam(i)*fac1(i)*s4(i)
      sig5(i)=sig5(i)-delam(i)*fac1(i)*s5(i)
      sig6(i)=sig6(i)-delam(i)*fac1(i)*s6(i)
      x1(i)=sig1(i)+sig2(i)+sig3(i)
      s1(i)=sig1(i)-x1(i)/3.
      s2(i)=sig2(i)-x1(i)/3.
      s3(i)=sig3(i)-x1(i)/3.
      s4(i)=sig4(i)
      s5(i)=sig5(i)
      s6(i)=sig6(i)
      x2d(i)=sqrt(.5*(s1(i)**2+s2(i)**2+s3(i)**2)
     1 +s4(i)**2+s5(i)**2+s6(i)**2)
      endif
  167 continue
c
      do 168 i=lft,llt
      if(imode(i).eq.11 .and. ivec.eq.1) then
      xk(i)=capa(i)+r*(alpha-gama*exp(-beta*capa(i))+theta*capa(i))
      dhdk(i)=w*d*exp(-d*xk(i))*(1.+r*(theta+gama
     1    *beta*exp(-beta*capa(i))))
      if(capa(i).ge.0.0) then
      dfdk(i)=-2.*(abs(x1(i)-capa(i))/r**2
     1    + (alpha-gama*exp(-beta*capa(i))
     1    +theta*capa(i))*(theta+gama*beta*exp(-beta*capa(i))))
      else
      dfdk(i)=-2.*xk(i)*(1.+r*(theta+gama*beta
     1    *exp(-beta*capa(i))))/r**2
      endif
      elcap(i)=max(capa(i),0.0*unit)
      omega(i)=min(-2.*abs(x1(i)-elcap(i))/r**2,-1.e-15*unit)
      dcd(i)=4.*shear*x2d(i)**2 + 9.*bulk*(2.*(x1(i)
     1   -elcap(i))/r**2)**2
      f(i)=x2d(i)**2 + (x1(i)-elcap(i))**2/r**2
     1     - (xk(i)-elcap(i))**2/r**2
      delcap(i)=-f(i)/(dfdk(i)+(dcd(i)*dhdk(i))/(3.*omega(i)))
      delam(i)=-dhdk(i)*delcap(i)/(3.*omega(i))
      capa(i)=capa(i)+delcap(i)
      xk(i)=capa(i)+r*(alpha-gama*exp(-beta*capa(i))+theta*capa(i))
c     elcap=max(capa(i),0.0*unit)
      fac1(i)=2.*shear
      fac2(i)=6.*bulk*abs(x1(i)-elcap(i))/r**2
      sig1(i)=sig1(i)-delam(i)*(fac1(i)*s1(i)+fac2(i))
      sig2(i)=sig2(i)-delam(i)*(fac1(i)*s2(i)+fac2(i))
      sig3(i)=sig3(i)-delam(i)*(fac1(i)*s3(i)+fac2(i))
      sig4(i)=sig4(i)-delam(i)*fac1(i)*s4(i)
      sig5(i)=sig5(i)-delam(i)*fac1(i)*s5(i)
      sig6(i)=sig6(i)-delam(i)*fac1(i)*s6(i)
      x1(i)=sig1(i)+sig2(i)+sig3(i)
      s1(i)=sig1(i)-x1(i)/3.
      s2(i)=sig2(i)-x1(i)/3.
      s3(i)=sig3(i)-x1(i)/3.
      s4(i)=sig4(i)
      s5(i)=sig5(i)
      s6(i)=sig6(i)
      x2d(i)=sqrt(.5*(s1(i)**2+s2(i)**2+s3(i)**2)
     1 +s4(i)**2+s5(i)**2+s6(i)**2)
      if(x1(i).lt.elcap(i)) then
      x1(i)=elcap(i)+abs(x1(i)-elcap(i))
      sig1(i)=s1(i)+x1(i)/3.
      sig2(i)=s2(i)+x1(i)/3.
      sig3(i)=s3(i)+x1(i)/3.
      endif
      fe(i) = alpha - gama*exp(-beta*capa(i)) + theta*capa(i)
      xk(i) = capa(i) + r*fe(i)
      evp(i) = w*(1. - exp(d*(z-xk(i))))
      iupd(i)=0
      endif
  168 continue
  900 continue
      idone=0
      do 180 i=lft,llt
      sig1(i) = -sig1(i)
      sig2(i) = -sig2(i)
      sig3(i) = -sig3(i)
      sig4(i) = -sig4(i)
      sig5(i) = -sig5(i)
      sig6(i) = -sig6(i)
      dd1(i) = -dd1(i)
      dd2(i) = -dd2(i)
      dd3(i) = -dd3(i)
      dd4(i) = -dd4(i)*2.0
      dd5(i) = -dd5(i)*2.0
      dd6(i) = -dd6(i)*2.0
      idone=idone+iupd(i)
  180 continue
      do 190 i=lft,llt
      if (nplot.eq.0) epx1(i)=0.0
      if (nplot.eq.1) epx1(i)=capa(i)
      if (nplot.eq.2) epx1(i)=xk(i)
      if (nplot.eq.3) epx1(i)=evp(i)
      if (nplot.eq.4) epx1(i)=x1(i)
      if (nplot.eq.5) epx1(i)=x2d(i)
      if (nplot.eq.6) epx1(i)=tmises(i)
      if (nplot.eq.7) epx1(i)=0.0
      if (nplot.eq.8) epx1(i)=imode(i)
      if (nplot.eq.9) epx1(i)=iter(i)
  190 continue
      if(idone.ne.0) stop 'f3dm252'
      if (falfac .ne. 0.) then
      do 600 i=lft,llt
      epa3=-epa1(i)-epa2(i)
      fac7= 0.5*(sig1(i)*epa1(i)+sig2(i)*epa2(i)+sig3(i)*epa3
     1    +2.*(sig4(i)*epa4(i)+sig5(i)*epa5(i)+sig6(i)*epa6(i)))
      fac8 = alpha - gama*exp(-beta*x1(i)) + theta*x1(i)
      fbar(i)=max(0.0*unit,1.-fac7/(1.*falfac*fac8))
  600 continue
      fac7=1./(2.*shear)
      do 610 i=lft,llt
      dtrs=(dd1(i)+dd2(i)+dd3(i))/3.
      ddev1=dd1(i)-dtrs
      ddev2=dd2(i)-dtrs
      strs=(sig1(i)+sig2(i)+sig3(i))/3.
      sx1=sig1(i)-strs
      sx2=sig2(i)-strs
      epa1(i)=epa1(i)+cbar*fbar(i)*(ddev1*dt1
     1        -fac7*(sx1-(sdev(1,i)-epa1(i))))
      epa2(i)=epa2(i)+cbar*fbar(i)*(ddev2*dt1
     1        -fac7*(sx2-(sdev(2,i)-epa2(i))))
      epa4(i)=epa4(i)+cbar*fbar(i)*(dd4(i)/2.*dt1
     1        -fac7*(sig4(i)-(sdev(4,i)-epa4(i))))
      epa5(i)=epa5(i)+cbar*fbar(i)*(dd5(i)/2.*dt1
     1        -fac7*(sig5(i)-(sdev(5,i)-epa5(i))))
      epa6(i)=epa6(i)+cbar*fbar(i)*(dd6(i)/2.*dt1
     1        -fac7*(sig6(i)-(sdev(6,i)-epa6(i))))
  610 continue
c
c.... radial return
c
      do 620 i=lft,llt
      epa3=-epa1(i)-epa2(i)
      anorm=sqrt(0.5*(epa1(i)**2+epa2(i)**2+epa3**2+2.*(epa4(i)**2
     1  +epa5(i)**2+epa6(i)**2)))
      if (anorm .gt. falfac) then
      fac8=falfac/anorm
      epa1(i)=epa1(i)*fac8
      epa2(i)=epa2(i)*fac8
      epa4(i)=epa4(i)*fac8
      epa5(i)=epa5(i)*fac8
      epa6(i)=epa6(i)*fac8
      endif
  620 continue
      do 630 i=lft,llt
      sig1(i)=sig1(i)+epa1(i)
      sig2(i)=sig2(i)+epa2(i)
      sig3(i)=sig3(i)-epa1(i)-epa2(i)
      sig4(i)=sig4(i)+epa4(i)
      sig5(i)=sig5(i)+epa5(i)
      sig6(i)=sig6(i)+epa6(i)
  630 continue
      endif
      return
      end
      subroutine shl15s (cm,capa)
c     implicit double precision (a-h,o-z)                                    dp
c
c     johnson/cook material model adapted for shell analysis
c
      common/bk02/iburn,dt1,dt2,isdo
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux11/po(128),
     1 sign1(128),sig33s(128),da4(128),
     2 da5(128),da6(128),t456(128),d1d2(128),da1(128),
     3 da2(128),da3(128),deps(128),ak2(128),
     4 aj2(128),depn(128),aks(128),scl1(128),scle(128),depi(128),
     5 t1(128),t2(128),t3(128),t4(128),t5(128),t6(128),ak(128),
     6 epslst(128),epsnew(128),sg3new(128),ywh(128),
     7 sg3lst(128),effs(128),qs(128),d1d(128),d2d(128),d3d(128)
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),epx(128),fail(128),xm(128),
     3 epx5(128),epx6(128),efrc(128),akt(128),sj2(128),
     4 b(128),tmp(128),tmpf(128),epsf(128),a(128),aux(128,47),
     5 dtflp(128),dtflm(128),sg1a(128),sg2a(128)
      common/aux18/dd(128),def(128)
      common/aux33/
     1 ix1(128),ix2(128),ix3(128),ix4(128),ixs(128,4),mxt(128)
      common/aux35/rhoa(128),cb(128),davg(128),p(128)
      common/aux36/lft,llt
      common/aux41/qq1(128),cbb(128),aj1(128)
      common/sound/ss,sndsp(128),diagm(128),sarea(128),dxl(128)
      common/hourg/ymod,gmod,ifsv
      common/hour11/ebar(128),ebarmn(128),eyld(128),etanmd(128)
      common/failu/sieu(128),failu(128)
      common/ssbsis/h(8,5,5),hpr(8,5,5),hps(8,5,5),hpt(8,5,5),ipt,
     1 nip,wgts(5,5),zet(5,5)
      common/double/iprec,ncpw,unit
      dimension cm(*)
      data third/-.3333333333333/
      data zero/0.0/
c
      mx=48*(mxt(lft)-1)
      ymd=cm(mx+41)
      pr=cm(mx+42)
      tf=cm(mx+43)
      gm=ymd/(1.+pr)
      blkd=-ymd/(1.-2.*pr)
      wq1s=ymd*pr/((1.0+pr)*(1.0-2.0*pr))
      wq2s=.5*gm
      wq3s=wq1s+2.0*wq2s
      wq4s=capa*wq2s
      wq3s=1./wq3s
      dti=1.0
      if (dt1.gt.1.e-14) dti=1./dt1
      ymod=ymd
      gmod=wq4s
      ss=.66666666666667*gm+third*blkd
      ac=cm(mx+2)
      bc=cm(mx+3)
      xn=cm(mx+4)
      c=cm(mx+5)
      xm2=cm(mx+6)
      tmpm=cm(mx+7)
      tmpr=cm(mx+8)
      epsi=1./cm(mx+9)
      if (cm(mx+10).ne.0.0) then
      cpi=1./cm(mx+10)/rhoa(lft)
      else
      cpi=0.
      endif
      ispl=nint(cm(mx+12))-1
      cd1=cm(mx+17)
      cd2=cm(mx+18)
      cd3=cm(mx+19)
      cd4=cm(mx+20)
      cd5=cm(mx+21)
      cd6=cm(mx+22)
      xn1=xn-1.
      gdt=dt1*gm
      xmu3=1.5*gm
      gd2=.5*gdt
      tfc=1./(tmpm-tmpr)
      opti=cm(mx+13)
c
c     compute stress increment and add to rotated stresses
c
      do 10 i=lft,llt
      ebar(i)=ymd
      etanmd(i)=ymd
      cb(i)=ss
      d1d2(i)=d1(i)+d2(i)
      d3(i)=-(sig3(i)+wq1s*d1d2(i))*wq3s
      dmean=third*(d1(i)+d2(i)+d3(i))
      d1d(i)=d1(i)+dmean
      d2d(i)=d2(i)+dmean
      d3d(i)=d3(i)+dmean
      effs(i)=2.*(d1d(i)**2+d2d(i)**2+d3d(i)**2+.5*(d4(i)**2+d5(i)**2+d6
     1 (i)**2))/3.
      effs(i)=dti*sqrt(effs(i))
      tmp(i)=  max(zero,tfc*xm(i)*sieu(i)*cpi)
      tmpf(i)=1.0-tmp(i)**xm2
      effs(i)=  max(.0020*unit,epsi*effs(i))
      effs(i)=log(effs(i))
      epsf(i)=tmpf(i)*(1.+c*effs(i))
      epx(i)=epx(i)+.0001
   10 continue
c
      if (tf.ne.0.) then
c
      if (ipt.eq.1) then
      do 20 i=lft,llt
      failu(i)=0.0
   20 continue
c
      if (tf.gt.0.0) then
c
c     if dt for element falls below minimum, tf, then set the
c     effective plastic strain to value that exceeds failure
c     value
c
      snds=sqrt(ss*(1./rhoa(lft)))
      do 30 i=lft,llt
      dtck=sarea(i)/(sqrt(diagm(i))*snds)
      dtflp(i)=.5+sign(.5*unit,tf-dtck)
      dtflm(i)=1.-dtflp(i)
      fail(i)=dtflm(i)*fail(i)
   30 continue
      endif
c
      else
c
      if (tf.gt.0.0) then
      do 40 i=lft,llt
      fail(i)=dtflm(i)*fail(i)
   40 continue
      endif
      endif
      endif
c
      do 50 i=lft,llt
      a(i)=ac*epsf(i)
      b(i)=bc*epsf(i)
      ak(i)=a(i)+b(i)*epx(i)**xn
      eyld(i)=ak(i)
   50 aks(i)=ak(i)*ak(i)
      do 60 i=lft,llt
      da4(i)=sig4(i)+wq2s*d4(i)
      da5(i)=sig5(i)+wq4s*d5(i)
      da6(i)=sig6(i)+wq4s*d6(i)
      t4(i)=da4(i)
      t5(i)=da5(i)
      t6(i)=da6(i)
      t456(i)=3.*(t4(i)*t4(i)+t5(i)*t5(i)+t6(i)*t6(i))
      blkg=third*(blkd+gm)
      p(i)=blkg*(d1d2(i)+d3(i))
      sg1a(i)=sig1(i)+gm*d1(i)
      sg2a(i)=sig2(i)+gm*d2(i)
      da1(i)=sg1a(i)+p(i)
      da2(i)=sg2a(i)+p(i)
      da3(i)=sig3(i)+p(i)+gm*d3(i)
      p(i)=third*(da1(i)+da2(i)+da3(i))
      t1(i)=p(i)+da1(i)
      t2(i)=p(i)+da2(i)
      t3(i)=-(t1(i)+t2(i))
      aj2(i)=1.5*(t1(i)**2+t2(i)**2+t3(i)**2)+t456(i)
      ak2(i)=aj2(i)-aks(i)
      scle(i)=.50+sign(.5*unit,ak2(i))
      scl1(i)=1.-scle(i)
      depi(i)=0.0
      einc(i)=d1(i)*sig1(i)+d2(i)*sig2(i)+d4(i)*sig4(i)+d5(i)*sig5(i)+d6
     1 (i)*sig6(i)
   60 continue
      scl=0.
      do 70 i=lft,llt
   70 scl=scl+scle(i)
      if (nint(scl).eq.0.) then
      do 80 i=lft,llt
      sig1(i)=fail(i)*da1(i)
      sig2(i)=fail(i)*da2(i)
      sig3(i)=0.
      sig4(i)=fail(i)*da4(i)
      sig5(i)=fail(i)*da5(i)
      sig6(i)=fail(i)*da6(i)
      epx(i)=epx(i)-.0001
      einc(i)=d1(i)*sig1(i)+d2(i)*sig2(i)+d4(i)*sig4(i)+d5(i)*sig5(i)+d6
     1 (i)*sig6(i)+einc(i)
      failu(i)=  max(fail(i),failu(i))
   80 continue
      return
      endif
      do 90 i=lft,llt
      fac1=1.5*gm
      sg3new(i)=da3(i)
      epsnew(i)=d3(i)
      d3(i)=scle(i)*(-d1d2(i))+d3(i)*(1.-scle(i))
      deps(i)=0.0
   90 continue
      do 110 i=lft,llt
      if (scle(i).eq.0.0) go to 110
      etanmd(i)=xnb*epx(i)**xn1
      ebar(i)=etanmd(i)
      do 100 iter=1,20
      p(i)=blkg*(d1d2(i)+d3(i))
      da1(i)=sg1a(i)+p(i)
      da2(i)=sg2a(i)+p(i)
      da3(i)=sig3(i)+p(i)+gm*d3(i)
      p(i)=third*(da1(i)+da2(i)+da3(i))
      t1(i)=p(i)+da1(i)
      t2(i)=p(i)+da2(i)
      t3(i)=-(t1(i)+t2(i))
      aj2(i)=1.5*(t1(i)**2+t2(i)**2+t3(i)**2)+t456(i)
      aj1(i)=sqrt(aj2(i))
      xnb=xn*b(i)
      depi(i)=(aj1(i)-a(i)-b(i)*epx(i)**xn)/(xmu3+xnb*epx(i)**xn1)
      depi(i)=  max(zero,depi(i))
      deps(i)=fac1*depi(i)/aj1(i)
      sg3lst(i)=sg3new(i)
      sg3new(i)=da3(i)-deps(i)*t3(i)
      epslst(i)=epsnew(i)
      epsnew(i)=d3(i)
      demn=1.e-14+(sg3new(i)-sg3lst(i))
      d3(i)=(epslst(i)-sg3lst(i)*(epsnew(i)-epslst(i))/demn)
      if (abs(epsnew(i)-epslst(i))/(abs(d3(i))+1.e-07).lt..0001) go to 1
     1 10
  100 continue
  110 continue
      do 120 i=lft,llt
      sig1(i)=da1(i)-deps(i)*t1(i)
      sig2(i)=da2(i)-deps(i)*t2(i)
      sig3(i)=0.0
      sig4(i)=da4(i)-deps(i)*t4(i)
      sig5(i)=da5(i)-deps(i)*t5(i)
      sig6(i)=da6(i)-deps(i)*t6(i)
      epx(i)=epx(i)+fail(i)*depi(i)-.0001
      einc(i)=d1(i)*sig1(i)+d2(i)*sig2(i)+d4(i)*sig4(i)+d5(i)*sig5(i)+d6
     1 (i)*sig6(i)+einc(i)
  120 continue
c
c     johnson/cook damage model
c
      if (cd6.gt.0.0) then
      do 130 i=lft,llt
      po(i)=third*(sig1(i)+sig2(i))
      t1(i)=sig1(i)+po(i)
      t2(i)=sig2(i)+po(i)
      t3(i)=po(i)
      aj2(i)=1.5*(t1(i)**2+t2(i)**2+t3(i)**2)+3.*(sig4(i)*sig4(i)+sig5(i
     1 )*sig5(i)+sig6(i)*sig6(i))
      sj2(i)= cd3*po(i)/(sqrt(aj2(i))+1.e-20)
      efrc(i)=(cd1+cd2*exp(sj2(i)))*(1.+cd4*effs(i))*(1.+cd5*tmp(i))
      epx6(i)=epx6(i)+depi(i)/efrc(i)
  130 continue
      do 140 i=lft,llt
      if (epx6(i).ge.1.0) then
      epx6(i)=1.0
      fail(i)=0.0
      endif
  140 continue
      endif
c
      if (ispl.eq.1) then
      do 150 i=lft,llt
      po(i)=third*(sig1(i)+sig2(i))
      t1(i)=sig1(i)+po(i)
      t2(i)=sig2(i)+po(i)
      t3(i)=po(i)
      aj2(i)=.5*(t1(i)**2+t2(i)**2+t3(i)**2)+sig4(i)**2+sig5(i)**2+sig6
     1 (i)**2+1.e-12
      sj2(i)=t1(i)*sig5(i)**2+t2(i)*sig6(i)**2+t3(i)*sig4(i)**2-t1(i)*t2
     1 (i)*t3(i)-2.*sig4(i)*sig5(i)*sig6(i)
      akt(i)=-sqrt(27./aj2(i))*sj2(i)*0.5/aj2(i)
      akt(i)=sign(  min(abs(akt(i)),1.*unit),akt(i))
      ywh(i)=acos(akt(i))*abs(third)
      sj2(i)=2.*sqrt(aj2(i)*abs(third))*cos(ywh(i))
      davg(i)=po(i)-sj2(i)-epx5(i)
      fail(i)=  min(fail(i),.5*unit+sign(.5*unit,davg(i)))
      epx(i)=epx(i)-(1.-fail(i))*depi(i)
  150 epx5(i)=fail(i)*epx5(i)
      endif
c
      if (ispl.eq.2) then
      do 160 i=lft,llt
      davg(i)=po(i)-epx5(i)
      fail(i)=  min(fail(i),.5*unit+sign(.5*unit,davg(i)))
  160 epx5(i)=fail(i)*epx5(i)
      endif
c
      do 170 i=lft,llt
      sig1(i)=fail(i)*sig1(i)
      sig2(i)=fail(i)*sig2(i)
      sig3(i)=fail(i)*sig3(i)
      sig4(i)=fail(i)*sig4(i)
      sig5(i)=fail(i)*sig5(i)
      sig6(i)=fail(i)*sig6(i)
      failu(i)=  max(fail(i),failu(i))
  170 continue
c
      return
      end
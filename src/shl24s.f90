      subroutine shl24s (cm,npc,plc,capa)
c     implicit double precision (a-h,o-z)                                    dp
c
c     elastic-plastic material with piecewise linear isotropic and
c     failure based on plastic strain and dt
c
      common/bk02/iburn,dt1,dt2,isdo
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux11/po(128),
     1 sign1(128),sig33s(128),da4(128),
     2 da5(128),da6(128),t456(128),d1d2(128),da1(128),
     3 da2(128),da3(128),deps(128),ak2(128),
     4 aj2(128),depn(128),aks(128),scl1(128),scle(128),depi(128),
     5 t1(128),t2(128),t3(128),t4(128),fac1qh(128),qhs(128),
     6 ak(128),epslst(128),epsnew(128),sg3new(128),sg3lst(128),
     7 value(128)
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),  ep(128),epx1(128),epx2(128),
     3 epx4(128),epx5(128),epx6(128),epx3(128),effs(128),
     4 d1d(128),d2d(128),d3d(128),dtflp(128),dtflm(128),
     5 aux(128,38),fac1(128),sg1a(128),sg2a(128),
     5 g(128),fac2qh(128),wq1(128),wq2(128),wq3(128),
     6 wq4(128),blk(128),blkg(128),wq5(128),qh(128),ym(128)
      common/aux18/dd(128),def(128)
      common/aux33/
     1 ix1(128),ix2(128),ix3(128),ix4(128),ixs(128,4),mxt(128)
      common/aux35/rhoa(128),cb(128),davg(128),p(128)
      common/aux36/lft,llt
      common/aux41/qq1(128),cbb(128),aj1(128)
      common/sound/sndspd,sndsp(128),diagm(128),sarea(128),dxl(128)
      common/hourg/ymod,gmod,ifsv
      common/hour11/ebar(128),ebarmn(128),eyld(128),etanmd(128)
      common/failu/sieu(128),failu(128)
      common/tsarry/tslimt,tsarry(128)
      common/ssbsis/h(8,5,5),hpr(8,5,5),hps(8,5,5),hpt(8,5,5),ipt,
     1 nip,wgts(5,5),zet(5,5)
      common/double/iprec,ncpw,unit
      dimension  fail(128),plc(1),npc(1),cm(1)
      data third/-.3333333333333/
c
      mx=48*(mxt(lft)-1)
      qt=cm(mx+4)
      fs=cm(mx+5)
      tf=cm(mx+47)
      i1=cm(mx+48)
      qs=cm(mx+3)
      pr=cm(mx+2)
      fac3=pr/((1.0+pr)*(1.0-2.0*pr))
      fac4=1./(1.+pr)
      fac5=-1./(1.-2.*pr)
      ymod=cm(mx+1)
      gmod=.5*ymod/(1+pr)
      qhrd=ymod*qt/(ymod-qt)
      sndspd=cm(mx+1)/(1.-pr**2)
c
      do 5 i=lft,llt
      ym(i)  =tsarry(i)*cm(mx+1)
      qh(i)  =tsarry(i)*qhrd
      g(i)   =fac4*ym(i)
      fac1(i)=1.5*g(i)
      blk(i) =fac5*ym(i)
      wq1(i) =fac3*ym(i)
      wq2(i) =.5*g(i)
      wq3(i) =1./(wq1(i)+2.0*wq2(i))
      wq4(i) =capa*wq2(i)
      wq5(i) =-wq1(i)*wq3(i)
      ebar(i)=ym(i)
      etanmd(i)=qh(i)
    5 continue
      if (fs.eq.0.0) fs=10.e+20
      fsp =fs+.0001
c
c     compute stress increment and add to rotated stresses
c
      if (ipt.eq.1) then
      do 10 i=lft,llt
      failu(i)=0.0
   10 continue
c
      if (tf.gt.0.0) then
c
c     if dt for element falls below minimum, tf, then set the
c     effective plastic strain to value that exceeds failure
c     value
c
      snds=sqrt(sndspd*(1./rhoa(lft)))
      do 12 i=lft,llt
      dtck=sarea(i)/(sqrt(diagm(i))*snds)
      dtflp(i)=.5+sign(.5*unit,tf-dtck)
      dtflm(i)=1.-dtflp(i)
      ep(i)=fsp*dtflp(i)+ep(i)*dtflm(i)
   12 continue
      endif
c
      else
c
      if (tf.gt.0.0) then
      do 14 i=lft,llt
      ep(i)=fsp*dtflp(i)+ep(i)*dtflm(i)
   14 continue
      endif
c
      endif
      dti=1.0
      if (dt1.gt.1.e-14) dti=1./dt1
      do 20 i=lft,llt
      qhs(i)=qh(i)
      cb(i)=sndspd
      d1d2(i)=d1(i)+d2(i)
      fail(i)=1.0
      effs(i)=1.0
      d3(i)=d1d2(i)*wq5(i)
      da4(i)=sig4(i)+wq2(i)*d4(i)
      da5(i)=sig5(i)+wq4(i)*d5(i)
      da6(i)=sig6(i)+wq4(i)*d6(i)
      t456(i)=3.*(da4(i)*da4(i)+da5(i)*da5(i)+da6(i)*da6(i))
      ak(i)  =qs+qh(i)*ep(i)
      value(i)=1.0
   20 continue
c
c     variable hardening moduli
c
      if (cm(mx+7).ne.0.0) then
      call vyield (cm(mx+6),cm(mx+14),ep,ak,qhs)
      do 15 i=lft,llt
      qhs(i)=tsarry(i)*qhs(i)
      etanmd(i)=qhs(i)
   15 continue
      endif
c
      if (i1.ne.0) then
      i2= npc(i1)
      n1=(npc(i1+1)-i2)/2
      do 30 i=lft,llt
      davg(i)=third*(d1(i)+d2(i)+d3(i))
      d1d(i) =d1(i)+davg(i)
      d2d(i) =d2(i)+davg(i)
      d3d(i) =d3(i)+davg(i)
      effs(i)=2.*(d1d(i)**2+d2d(i)**2+d3d(i)**2
     &       +.5*(d4(i)**2+d5(i)**2+d6(i)**2))/3.
      effs(i) =dti*sqrt(effs(i))
   30 continue
      call gtpcve(plc(i2),effs,n1,value,lft,llt)
      endif
c
      do 40 i=lft,llt
      blkg(i)  =third*(blk(i)+g(i))
      ak(i)=value(i)*ak(i)
      eyld(i)=ak(i)
      aks(i)=ak(i)*ak(i)
      sg1a(i)=sig1(i)+g(i)*d1(i)
      sg2a(i)=sig2(i)+g(i)*d2(i)
      p(i)=blkg(i)*(d1d2(i)+d3(i))
      da1(i)=sg1a(i)+p(i)
      da2(i)=sg2a(i)+p(i)
      da3(i)=sig3(i)+p(i)+g(i)*d3(i)
      p(i) =third*(da1(i)+da2(i)+da3(i))
      t1(i)=p(i)+da1(i)
      t2(i)=p(i)+da2(i)
      t3(i)=-(t1(i)+t2(i))
      aj2(i)=1.5*(t1(i)**2+t2(i)**2+t3(i)**2)+t456(i)
      ak2(i)=aj2(i)-aks(i)
      scle(i)=(.5+sign(.5*unit,ak2(i)))*(.5+sign(.5*unit,fs-ep(i)))
      ebar(i)=qhs(i)*scle(i)+ym(i)*(1.-scle(i))
      scl1(i)=1.-scle(i)
      depi(i)=0.0
      einc(i)=d1(i)*sig1(i)+d2(i)*sig2(i)+d4(i)*sig4(i)+d5(i)*sig5(i)
     1       +d6(i)*sig6(i)
   40 continue
      scl=0.
      do 45 i=lft,llt
   45 scl=scl+scle(i)
      if (nint(scl).eq.0.) then
      do 46 i=lft,llt
      sig1(i)=da1(i)
      sig2(i)=da2(i)
      sig3(i)=0.
      sig4(i)=da4(i)
      sig5(i)=da5(i)
      sig6(i)=da6(i)
      einc(i)=d1(i)*sig1(i)+d2(i)*sig2(i)+d4(i)*sig4(i)+d5(i)*sig5(i)
     1       +d6(i)*sig6(i)+einc(i)
   46 continue
      go to 80
      endif
      do 50 i=lft,llt
      fac1qh(i)=1./(fac1(i)+qhs(i))
      fac2qh(i)=fac1(i)*fac1qh(i)
      sg3new(i)=da3(i)
      epsnew(i)=d3(i)
      d3(i)=scle(i)*(-d1d2(i))+d3(i)*(1.-scle(i))
      p(i)=blkg(i)*(d1d2(i)+d3(i))
      da1(i)=sg1a(i)+p(i)
      da2(i)=sg2a(i)+p(i)
      da3(i)=sig3(i)+p(i)+g(i)*d3(i)
      p(i) =third*(da1(i)+da2(i)+da3(i))
      t1(i)=p(i)+da1(i)
      t2(i)=p(i)+da2(i)
      t3(i)=-(t1(i)+t2(i))
      aj1(i)=sqrt(1.5*(t1(i)**2+t2(i)**2+t3(i)**2)+t456(i))+scl1(i)
   50 continue
      do 60 i=lft,llt
      deps(i)=scle(i)*(aj1(i)-ak(i))*fac2qh(i)/aj1(i)
      sg3lst(i)=sg3new(i)
      sg3new(i)=da3(i)  -deps(i)*t3(i)
      epslst(i)=epsnew(i)
      epsnew(i)=d3(i)
      demn=1.e-14+(sg3new(i)-sg3lst(i))
      d3(i)=scle(i)*(epslst(i)-sg3lst(i)*(epsnew(i)-epslst(i))/demn)
     &     +d3(i)*scl1(i)
      p(i)=blkg(i)*(d1d2(i)+d3(i))
      da1(i)=sg1a(i)+p(i)
      da2(i)=sg2a(i)+p(i)
      da3(i)=sig3(i)+p(i)+g(i)*d3(i)
      p(i) =third*(da1(i)+da2(i)+da3(i))
      t1(i)=p(i)+da1(i)
      t2(i)=p(i)+da2(i)
      t3(i)=-(t1(i)+t2(i))
      aj1(i)=sqrt(1.5*(t1(i)**2+t2(i)**2+t3(i)**2)+t456(i))+scl1(i)
      deps(i)=scle(i)*(aj1(i)-ak(i))*fac2qh(i)/aj1(i)
      sg3lst(i)=sg3new(i)
      sg3new(i)=da3(i)  -deps(i)*t3(i)
      epslst(i)=epsnew(i)
      epsnew(i)=d3(i)
      demn=1.e-14+(sg3new(i)-sg3lst(i))
      d3(i)=scle(i)*(epslst(i)-sg3lst(i)*(epsnew(i)-epslst(i))/demn)
     &     +d3(i)*scl1(i)
      p(i)=blkg(i)*(d1d2(i)+d3(i))
      da1(i)=sg1a(i)+p(i)
      da2(i)=sg2a(i)+p(i)
      da3(i)=sig3(i)+p(i)+g(i)*d3(i)
      p(i) =third*(da1(i)+da2(i)+da3(i))
      t1(i)=p(i)+da1(i)
      t2(i)=p(i)+da2(i)
      t3(i)=-(t1(i)+t2(i))
      aj1(i)=sqrt(1.5*(t1(i)**2+t2(i)**2+t3(i)**2)+t456(i))+scl1(i)
      depi(i)=scle(i)*(aj1(i)-ak(i))*fac1qh(i)
      deps(i)=fac1(i)*depi(i)/aj1(i)
   60 continue
      do 70 i=lft,llt
      sig1(i)=da1(i) -deps(i)*t1(i)
      sig2(i)=da2(i) -deps(i)*t2(i)
      sig3(i)=0.0
      sig4(i)=da4(i) -deps(i)*da4(i)
      sig5(i)=da5(i) -deps(i)*da5(i)
      sig6(i)=da6(i) -deps(i)*da6(i)
      ep(i)  =  ep(i)+depi(i)
      einc(i)=d1(i)*sig1(i)+d2(i)*sig2(i)+d4(i)*sig4(i)+d5(i)*sig5(i)
     1       +d6(i)*sig6(i)+einc(i)
   70 continue
   80 do 90 i=lft,llt
      fail(i) =fail(i)*(.5+sign(.5*unit,fs-ep(i)))
      sig1(i) =fail(i)*sig1(i)
      sig2(i) =fail(i)*sig2(i)
      sig3(i) =fail(i)*sig3(i)
      sig4(i) =fail(i)*sig4(i)
      sig5(i) =fail(i)*sig5(i)
      sig6(i) =fail(i)*sig6(i)
      ep(i)   =fail(i)*ep(i)+(1.-fail(i))*(fs+.000001)
      einc(i) =fail(i)*einc(i)
      failu(i)=  max(fail(i),failu(i))
   90 continue
      return
      end
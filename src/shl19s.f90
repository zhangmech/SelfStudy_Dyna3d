      subroutine shl19s (cm,npc,plc,capa)
c     implicit double precision (a-h,o-z)                                    dp
c
c     elastic-plastic material with strain rate sensitivity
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
     6 epslst(128),epsnew(128),sg3new(128),blkg(128),
     7 sg3lst(128),effs(128),qs(128),d1d(128),d2d(128),d3d(128)
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),ep(128),fail(128),ymold(128),qh(128),
     3 fac1(128),blk(128),g(128),fac1qh(128),ym(128),fs(128),
     4 aj3(128),wq1(128),wq2(128),wq3(128),wq4(128),aux(128,47),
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
      common/tsarry/tslimt,tsarry(128)
      common/ssbsis/h(8,5,5),hpr(8,5,5),hps(8,5,5),hpt(8,5,5),ipt,
     1 nip,wgts(5,5),zet(5,5)
      common/double/iprec,ncpw,unit
      dimension  cm(1),npc(1),plc(1)
      data third/-.3333333333333/
c
      mx  =48*(mxt(lft)-1)
      ymd =cm(mx+1)
      pr  =cm(mx+2)
      i1  =cm(mx+3)
      j1  =cm(mx+5)
      k1  =cm(mx+6)
      l1  =cm(mx+7)
      tf  =cm(mx+8)
      qhd =cm(mx+1)*cm(mx+4)/(cm(mx+1)-cm(mx+4))
      gm  =ymd/(1.+pr)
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
      ss  =.66666666666667*gm+third*blkd
c
c     compute stress increment and add to rotated stresses
c
      do 10 i=lft,llt
      ebar(i)=ymd
      etanmd(i)=qhd
      cb(i)=ss
      d1d2(i)=d1(i)+d2(i)
      d3(i)=-(sig3(i)+wq1s*d1d2(i))*wq3s
      davg(i)=third*(d1(i)+d2(i)+d3(i))
      d1d(i) =d1(i)+davg(i)
      d2d(i) =d2(i)+davg(i)
      d3d(i) =d3(i)+davg(i)
      effs(i)=2.*(d1d(i)**2+d2d(i)**2+d3d(i)**2
     &       +.5*(d4(i)**2+d5(i)**2+d6(i)**2))/3.
      effs(i) =dti*sqrt(effs(i))
   10 continue
c
      if (l1.ne.0.or.tf.ne.0.) then
c
      if (ipt.eq.1) then
      do 11 i=lft,llt
      failu(i)=0.0
   11 continue
c
      if (tf.gt.0.0) then
c
c     if dt for element falls below minimum, tf, then set the
c     effective plastic strain to value that exceeds failure
c     value
c
      snds=sqrt(ss*(1./rhoa(lft)))
      do 12 i=lft,llt
      dtck=sarea(i)/(sqrt(diagm(i))*snds)
      dtflp(i)=.5+sign(.5*unit,tf-dtck)
      dtflm(i)=1.-dtflp(i)
      fail(i)=dtflm(i)*fail(i)
   12 continue
      endif
c
      else
c
      if (tf.gt.0.0) then
      do 13 i=lft,llt
      fail(i)=dtflm(i)*fail(i)
   13 continue
      endif
c
      endif
      endif
      i2= npc(i1)
      if (j1.ne.0) then
      j2= npc(j1)
      else
      j2=i2
      endif
      if (k1.ne.0) then
      k2= npc(k1)
      else
      k2=i2
      endif
      if (l1.ne.0) then
      l2= npc(l1)
      else
      l2=i2
      endif
      n1=(npc(i1+1)-i2)/2
c
c     interpolate to obtain qs, ym, and qh
c     assuming same number of points in all 3 curves, same intervals
c     (n1=no. of points in curve)
c
      call gtp19 (plc(i2),plc(j2),plc(k2),plc(l2),effs,n1,qs,
     1 ym, qh,fs,lft,llt)
c
      do 14 i=lft,llt
      ym(i)=tsarry(i)*ym(i)
      qh(i)=tsarry(i)*qh(i)
   14 continue
c
      if (j1.eq.0) then
      do 15 i=lft,llt
   15 ym(i)=tsarry(i)*ymd
      else
      demn1 =1./(2.*(1.+pr))
      demn2 =1./(3.*(1.-2.*pr))
      do 16 i=lft,llt
      gmold=ymold(i)*demn1
      h1=(sig1(i)-pr*sig2(i))/ymold(i)
      h2=(sig2(i)-pr*sig1(i))/ymold(i)
      h4= sig4(i)/gmold
      h5= sig5(i)/gmold
      h6= sig6(i)/gmold
      blkmd=ym(i)*demn2
      shrmd=ym(i)*demn1
      xk43g=blkmd+4.*shrmd/3.
      xk23g=blkmd-2.*shrmd/3.
      wq1s=ym(i)*pr/((1.0+pr)*(1.0-2.0*pr))
      wq3s=1./(wq1s+2.0*shrmd)
      h3=-wq1s*(h1+h2)*wq3s
      sig1(i)=xk43g*h1+xk23g*(h2+h3)
      sig2(i)=xk43g*h2+xk23g*(h1+h3)
      sig3(i)=0.0
      sig4(i)=shrmd*h4
      sig5(i)=shrmd*h5
      sig6(i)=shrmd*h6
      ymold(i)=ym(i)
   16 continue
      endif
      if (k1.eq.0) then
      do 17 i=lft,llt
   17 qh(i)=tsarry(i)*qhd
      else
      do 18 i=lft,llt
   18 qh(i)=ym(i)*qh(i)/(ym(i)-qh(i))
      endif
      facnt=-1.0/(1.-2.*pr)
      facnu= 1.0/(1.+pr)
      facnv=pr/((1.0+pr)*(1.0-2.0*pr))
      do 20 i=lft,llt
      blk(i)=ym(i)*facnt
      g(i)  =ym(i)*facnu
      wq1(i)=ym(i)*facnv
      wq2(i)=.5*g(i)
      wq3(i)=wq1(i)+2.0*wq2(i)
      wq4(i)=capa*wq2(i)
      wq3(i)=1./wq3(i)
      ak(i)  =qs(i)+qh(i)*ep(i)
      aks(i) =ak(i)*ak(i)
      ebar(i)=ym(i)
      eyld(i)=qs(i)
      etanmd(i)=qh(i)
   20 continue
      do 40 i=lft,llt
      da4(i)=sig4(i)+wq2(i)*d4(i)
      da5(i)=sig5(i)+wq4(i)*d5(i)
      da6(i)=sig6(i)+wq4(i)*d6(i)
      t4(i)=da4(i)
      t5(i)=da5(i)
      t6(i)=da6(i)
      t456(i)=3.*(t4(i)*t4(i)+t5(i)*t5(i)+t6(i)*t6(i))
      d3(i)=-(sig3(i)+wq1(i)*d1d2(i))*wq3(i)
      blkg(i)=third*(blk(i)+g(i))
      p(i)=blkg(i)*(d1d2(i)+d3(i))
      sg1a(i)=sig1(i)+g(i)*d1(i)
      sg2a(i)=sig2(i)+g(i)*d2(i)
      da1(i)=sg1a(i)+p(i)
      da2(i)=sg2a(i)+p(i)
      da3(i)=sig3(i)+p(i)+g(i)*d3(i)
      p(i) =third*(da1(i)+da2(i)+da3(i))
      t1(i)=p(i)+da1(i)
      t2(i)=p(i)+da2(i)
      t3(i)=-(t1(i)+t2(i))
      aj2(i)=1.5*(t1(i)**2+t2(i)**2+t3(i)**2)+t456(i)
      ak2(i)=aj2(i)-aks(i)
      scle(i)=.50+sign(.5*unit,ak2(i))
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
      if (l1.eq.0.and.tf.eq.0.0) return
      do 48 i=lft,llt
      aj3(i)=sqrt(aj2(i))
      fail(i)=fail(i)*(.5+sign(.5,fs(i)-aj3(i)))
      sig1(i)=fail(i)*sig1(i)
      sig2(i)=fail(i)*sig2(i)
      sig3(i)=fail(i)*sig3(i)
      sig4(i)=fail(i)*sig4(i)
      sig5(i)=fail(i)*sig5(i)
      sig6(i)=fail(i)*sig6(i)
      failu(i)=max(fail(i),failu(i))
   48 continue
      return
      endif
      do 47 i=lft,llt
      fac1(i)  =1.5*g(i)
      fac1qh(i)=1./(fac1(i)+qh(i))
      sg3new(i)=da3(i)
      epsnew(i)=d3(i)
      d3(i)=scle(i)*(-d1d2(i))+d3(i)*(1.-scle(i))
      deps(i)=0.0
   47 continue
      do 60 i=lft,llt
      p(i)=blkg(i)*(d1d2(i)+d3(i))
      da1(i)=sg1a(i)+p(i)
      da2(i)=sg2a(i)+p(i)
      da3(i)=sig3(i)+p(i)+g(i)*d3(i)
      p(i) =third*(da1(i)+da2(i)+da3(i))
      t1(i)=p(i)+da1(i)
      t2(i)=p(i)+da2(i)
      t3(i)=-(t1(i)+t2(i))
      aj2(i)=1.5*(t1(i)**2+t2(i)**2+t3(i)**2)+t456(i)
      aj3(i) =sqrt(aj2(i))
      aj1(i) =aj3(i)+scl1(i)
      depi(i)=scle(i)*(aj1(i)-ak(i))*fac1qh(i)
      deps(i)=fac1(i)*depi(i)/aj1(i)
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
      aj2(i)=1.5*(t1(i)**2+t2(i)**2+t3(i)**2)+t456(i)
      aj3(i) =sqrt(aj2(i))
      aj1(i) =aj3(i)+scl1(i)
      depi(i)=scle(i)*(aj1(i)-ak(i))*fac1qh(i)
      deps(i)=fac1(i)*depi(i)/aj1(i)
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
      aj2(i)=1.5*(t1(i)**2+t2(i)**2+t3(i)**2)+t456(i)
      aj3(i) =sqrt(aj2(i))
      aj1(i) =aj3(i)+scl1(i)
      depi(i)=scle(i)*(aj1(i)-ak(i))*fac1qh(i)
      deps(i)=fac1(i)*depi(i)/aj1(i)
      ebar(i)=qh(i)*scle(i)+ym(i)*(1.-scle(i))
   60 continue
      do 70 i=lft,llt
      sig1(i)=da1(i)-deps(i)*t1(i)
      sig2(i)=da2(i)-deps(i)*t2(i)
      sig3(i)=0.0
      sig4(i)=da4(i)-deps(i)*t4(i)
      sig5(i)=da5(i)-deps(i)*t5(i)
      sig6(i)=da6(i)-deps(i)*t6(i)
      ep(i)  =  ep(i)+depi(i)
      einc(i)=d1(i)*sig1(i)+d2(i)*sig2(i)+d4(i)*sig4(i)+d5(i)*sig5(i)
     1       +d6(i)*sig6(i)+einc(i)
   70 continue
      if (l1.eq.0.and.tf.eq.0.0) return
      do 90 i=lft,llt
      fail(i) =fail(i)*(.5+sign(.5*unit,fs(i)-aj3(i)))
      sig1(i) =fail(i)*sig1(i)
      sig2(i) =fail(i)*sig2(i)
      sig3(i) =fail(i)*sig3(i)
      sig4(i) =fail(i)*sig4(i)
      sig5(i) =fail(i)*sig5(i)
      sig6(i) =fail(i)*sig6(i)
      failu(i)=  max(fail(i),failu(i))
   90 continue
c
      return
      end
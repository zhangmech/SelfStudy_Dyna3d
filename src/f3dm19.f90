      subroutine f3dm19 (cm,bqs,npc,plc)
c     implicit double precision (a-h,o-z)                                    dp
c
c     viscoplastic material model
c
      common/bk02/iburn,dt1,dt2,isdo
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux11/po(128),
     1 da1(128),da2(128),da3(128),deps(128),ak2(128),
     2 aj2(128),depn(128),scle(128),depi(128),
     3 t1(128),t2(128),t3(128),t4(128),t5(128),t6(128),ak(128)
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),epx(128),fail(128),ymold(128),fs(128),
     3 aj3(128),d1d(128),d2d(128),d3d(128),qk(128),effs(128)
      common/aux18/dd(128),def(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux35/rhoa(128),cb(128),davg(128),p(128)
      common/aux36/lft,llt
      common/aux41/qq1(128),cbb(128),aj1(128)
      common/double/iprec,ncpw,unit
      dimension cm(*),bqs(*),npc(1),plc(1),qh(128),fac1(128),blk(128),
     1 g(128),fac1qh(128),ym(128),gdt(128),gd2(128)
      data third/-.333333333333333/
c
      mx =48*(mxt(lft)-1)
      ymd=cm(mx+1)
      pr=cm(mx+2)
      i1=nint(cm(mx+3))
      j1=nint(cm(mx+5))
      k1=nint(cm(mx+6))
      l1=nint(cm(mx+7))
      qhd =cm(mx+1)*cm(mx+4)/(cm(mx+1)-cm(mx+4))
      q1=ymd*pr/((1.0+pr)*(1.0-2.0*pr))
      gm=ymd/(1.+pr)
      ss=q1+gm
c
      do 10 i=lft,llt
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i)+dd(i)*bqs(i))*dt1
      cb(i) =ss
      davg(i)=third*(d1(i)+d2(i)+d3(i))
      d1d(i) =d1(i)+davg(i)
      d2d(i) =d2(i)+davg(i)
      d3d(i) =d3(i)+davg(i)
      effs(i)=2.*(d1d(i)**2+d2d(i)**2+d3d(i)**2
     &       +.5*(d4(i)**2+d5(i)**2+d6(i)**2))/3.
   10 effs(i) =sqrt(effs(i))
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
c     interpolate to obtain qk, ym, and qh
c     assuming same number of points in all 3 curves, same intervals
c     (n1=no. of points in curve)
c
      call gtp19 (plc(i2),plc(j2),plc(k2),plc(l2),effs,n1,qk,
     1 ym, qh,fs,lft,llt)
c
      if (j1.eq.0) then
      do 15 i=lft,llt
   15 ym(i)=ymd
      else
      demn1 =1./(2.*(1.+pr))
      demn2 =1./(3.*(1.-2.*pr))
      do 16 i=lft,llt
      gmold=ymold(i)*demn1
      h1=(sig1(i)-pr*(sig2(i)+sig3(i)))/ymold(i)
      h2=(sig2(i)-pr*(sig1(i)+sig3(i)))/ymold(i)
      h3=(sig3(i)-pr*(sig1(i)+sig2(i)))/ymold(i)
      h4= sig4(i)/gmold
      h5= sig5(i)/gmold
      h6= sig6(i)/gmold
      blkmd=ym(i)*demn2
      shrmd=ym(i)*demn1
      xk43g=blkmd+4.*shrmd/3.
      xk23g=blkmd-2.*shrmd/3.
      sig1(i)=xk43g*h1+xk23g*(h2+h3)
      sig2(i)=xk43g*h2+xk23g*(h1+h3)
      sig3(i)=xk43g*h3+xk23g*(h1+h2)
      sig4(i)=shrmd*h4
      sig5(i)=shrmd*h5
      sig6(i)=shrmd*h6
      ymold(i)=ym(i)
   16 continue
      endif
      if (k1.eq.0) then
      do 17 i=lft,llt
   17 qh(i)=qhd
      else
      do 18 i=lft,llt
   18 qh(i)=ym(i)*qh(i)/(ym(i)-qh(i))
      endif
      facnt=-dt1/(1.-2.*pr)
      facnu= 1.0/(1.+pr)
      do 20 i=lft,llt
      blk(i)=ym(i)*facnt
      g(i)  =ym(i)*facnu
      gdt(i)=dt1*g(i)
      gd2(i)=.5*gdt(i)
      p(i)=blk(i)*davg(i)
      da1(i)=sig1(i)+p(i)+gdt(i)*d1d(i)
      da2(i)=sig2(i)+p(i)+gdt(i)*d2d(i)
      da3(i)=sig3(i)+p(i)+gdt(i)*d3d(i)
      t4(i) =sig4(i)+gd2(i)*d4(i)
      t5(i) =sig5(i)+gd2(i)*d5(i)
      t6(i) =sig6(i)+gd2(i)*d6(i)
   20 ak(i) =qk(i)+qh(i)*epx(i)
      do 60 i=lft,llt
      p(i) =third*(da1(i)+da2(i)+da3(i))
      t1(i)=p(i)+da1(i)
      t2(i)=p(i)+da2(i)
      t3(i)=p(i)+da3(i)
      aj2(i)=1.5*(t1(i)**2+t2(i)**2+t3(i)**2)
     & +3.*(t4(i)*t4(i)+t5(i)*t5(i)+t6(i)*t6(i))
      ak2(i)=aj2(i)-ak(i)*ak(i)
      scle(i)=.50+sign(.5*unit,ak2(i))
      fac1(i)=1.5*g(i)
   60 fac1qh(i)=1./(fac1(i)+qh(i))
      do 120 i=lft,llt
      aj3(i)=sqrt(aj2(i))
  120 aj1(i)=aj3(i)+1.0-scle(i)
      do 130 i=lft,llt
      depi(i)=scle(i)*(aj1(i)-ak(i))*fac1qh(i)
      epx(i) =epx(i)+fail(i)*depi(i)
      deps(i)=fac1(i)*depi(i)/aj1(i)
      sig1(i)=da1(i)-deps(i)*t1(i)
      sig2(i)=da2(i)-deps(i)*t2(i)
      sig3(i)=da3(i)-deps(i)*t3(i)
      sig4(i)= t4(i)-deps(i)*t4(i)
      sig5(i)= t5(i)-deps(i)*t5(i)
  130 sig6(i)= t6(i)-deps(i)*t6(i)
      if (l1.ne.0) then
      do 140 i=lft,llt
      fail(i) =fail(i)*(.5+sign(.5*unit,fs(i)-aj3(i)))
      sig1(i) =fail(i)*sig1(i)
      sig2(i) =fail(i)*sig2(i)
      sig3(i) =fail(i)*sig3(i)
      sig4(i) =fail(i)*sig4(i)
      sig5(i) =fail(i)*sig5(i)
      sig6(i) =fail(i)*sig6(i)
  140 continue
      endif
      do 150 i=lft,llt
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i))*dt1+einc(i)
  150 continue
      return
c
      end
      subroutine f3dm26 (cm,bqs,npc,plc)
c     implicit double precision (a-h,o-z)                                    dp
c
c     model of crushable honeycomb
c
      common/bk02/iburn,dt1,dt2,isdo
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux11/po(128),
     1 scle0(128),scle1(128),qx(128),qy(128),qz(128),
     2 sigu1(128),sigu2(128),sigu3(128),sigu4(128),sigu5(128),
     3 sigu6(128),sigc1(128),sigc2(128),sigc3(128),sigc4(128),
     4 sigc5(128),sigc6(128),scl1(128),scle(128),depi(128),
     5 t1(128),t2(128),t3(128),t4(128),t5(128),t6(128),ak(128),
     6 epslst(128),epsnew(128),sg3new(128),blkg(128),
     7 sg3lst(128),effs(128),qs(128),d1d(128),d2d(128),d3d(128)
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),df(128),fail(128),ymold(128),qh(128),
     3 fac1(128),fac1qh(128),fs(128),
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
      common/failu/sieu(128),failu(128)
      common/double/iprec,ncpw,unit
      common/ssbsis/h(8,5,5),hpr(8,5,5),hps(8,5,5),hpt(8,5,5),ipt,
     1 nip,wgts(5,5),zet(5,5)
      dimension  cm(*),bqs(*),npc(1),plc(1)
      data third/-.3333333333333/
      data zero,one /0.0,1.0/
c
      mx  =48*(mxt(lft)-1)
      ym  =cm(mx+1)
      pr  =cm(mx+2)
      sgy0=cm(mx+3)
      i1  =cm(mx+4)
      j1  =cm(mx+5)
      k1  =cm(mx+6)
      l1  =cm(mx+7)
      dffl=cm(mx+8)
      ymx0=cm(mx+9)
      ymy0=cm(mx+10)
      ymz0=cm(mx+11)
      gxy0=cm(mx+12)
      gyz0=cm(mx+13)
      gzx0=cm(mx+14)
      ymymx0=ym-cm(mx+9)
      ymymy0=ym-cm(mx+10)
      ymymz0=ym-cm(mx+11)
      g   =ym /(1.+pr)
      gdt =dt1*g
      gd2 =.5*gdt
      gmgxy0=0.5*g -cm(mx+12)
      gmgyz0=0.5*g -cm(mx+13)
      gmgzx0=0.5*g -cm(mx+14)
      blkd=-ym /(1.-2.*pr)
      ss  =.66666666666667*g +third*blkd
      blk = dt1*blkd
c
c     global to local transformation matrix
c
      call lcsm26
c
c     transform stresses and strains to local system
c
      call ldsm26
      call ldem26
c
c     compute trial stress
c
      onemdf=1.0/(1.0-dffl)
      do 20 i=lft,llt
      df(i)=  min(df(i),def(i))
      factr=(df(i)-dffl)*onemdf
      scle1(i)=  min(one,factr)
      scle1(i)=  max(zero,scle1(i))
      scle0(i)=1.-scle1(i)
      cb(i)=ss
      dvge=third*(d1(i)+d2(i)+d3(i))
      prssur=blk*dvge
      ymx=dt1*(ymx0+ymymx0*scle0(i))
      ymy=dt1*(ymy0+ymymy0*scle0(i))
      ymz=dt1*(ymz0+ymymz0*scle0(i))
      gxy=dt1*(gxy0+gmgxy0*scle0(i))
      gyz=dt1*(gyz0+gmgyz0*scle0(i))
      gzx=dt1*(gzx0+gmgzx0*scle0(i))
      sigu1(i)=sig1(i)+ymx*d1(i)
      sigu2(i)=sig2(i)+ymy*d2(i)
      sigu3(i)=sig3(i)+ymz*d3(i)
      sigu4(i)=sig4(i)+gxy*d4(i)
      sigu5(i)=sig5(i)+gyz*d5(i)
      sigu6(i)=sig6(i)+gzx*d6(i)
      sigc1(i)=sig1(i)+prssur+gdt*(d1(i)+dvge)
      sigc2(i)=sig2(i)+prssur+gdt*(d2(i)+dvge)
      sigc3(i)=sig3(i)+prssur+gdt*(d3(i)+dvge)
      sigc4(i)=sig4(i)+gd2*d4(i)
      sigc5(i)=sig5(i)+gd2*d5(i)
      sigc6(i)=sig6(i)+gd2*d6(i)
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i)+dd(i)*bqs(i))*dt1
   20 continue
c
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
c     assuming same number of points in all 3 curves, same intervals
c     (n1=# of points in curve)
c
      call gtp19 (plc(i2),plc(j2),plc(k2),plc(l2),def,n1,qx,
     1 qy,qz,qs,lft,llt)
c
      if (j1.eq.0) then
      do 30 i=lft,llt
   30 qy(i)=qx(i)
      endif
      if (k1.eq.0) then
      do 40 i=lft,llt
   40 qz(i)=qy(i)
      endif
      if (l1.eq.0) then
      do 50 i=lft,llt
   50 qs(i)=qz(i)
      endif
      do 60 i=lft,llt
      qxx=qx(i)/(abs(sigu1(i))+1.e-15)
      qyy=qy(i)/(abs(sigu2(i))+1.e-15)
      qzz=qz(i)/(abs(sigu3(i))+1.e-15)
      qxy=qs(i)/(abs(sigu4(i))+1.e-15)
      qyz=qs(i)/(abs(sigu5(i))+1.e-15)
      qzx=qs(i)/(abs(sigu6(i))+1.e-15)
      sigu1(i)=   min(1.0*unit,qxx)*sigu1(i)
      sigu2(i)=   min(1.0*unit,qyy)*sigu2(i)
      sigu3(i)=   min(1.0*unit,qzz)*sigu3(i)
      sigu4(i)=   min(1.0*unit,qxy)*sigu4(i)
      sigu5(i)=   min(1.0*unit,qyz)*sigu5(i)
      sigu6(i)=   min(1.0*unit,qzx)*sigu6(i)
   60 continue
      seps=1.e-30*g
      do 70 i=lft,llt
      aj2  =.5*(sigc1(i)**2+sigc2(i)**2+sigc3(i)**2)+sigc4(i)**2+sigc5
     1      (i)**2+sigc6(i)**2
      sj2  =sqrt(3.*aj2)
      scale=(sgy0+seps)/(  max(sgy0,sj2)+seps)
      presr=third*(sigc1(i)+sigc2(i)+sigc3(i))
      sigc1(i)=scale*(presr+sigc1(i))-presr
      sigc2(i)=scale*(presr+sigc2(i))-presr
      sigc3(i)=scale*(presr+sigc3(i))-presr
      sigc4(i)=scale*sigc4(i)
      sigc5(i)=scale*sigc5(i)
      sigc6(i)=scale*sigc6(i)
      scle1(i)=.5-sign(.5*unit,scle0(i)-.999)
      scle0(i)=1.-scle1(i)
   70 continue
      do 80 i=lft,llt
      sig1(i)=scle0(i)*sigc1(i)+scle1(i)*sigu1(i)
      sig2(i)=scle0(i)*sigc2(i)+scle1(i)*sigu2(i)
      sig3(i)=scle0(i)*sigc3(i)+scle1(i)*sigu3(i)
      sig4(i)=scle0(i)*sigc4(i)+scle1(i)*sigu4(i)
      sig5(i)=scle0(i)*sigc5(i)+scle1(i)*sigu5(i)
      sig6(i)=scle0(i)*sigc6(i)+scle1(i)*sigu6(i)
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i))*dt1+einc(i)
   80 continue
c
c     global stresses
c
      call gblm26
c
      return
      end
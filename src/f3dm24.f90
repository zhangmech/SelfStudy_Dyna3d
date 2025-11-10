      subroutine f3dm24 (cm,bqs,npc,plc)
c     implicit double precision (a-h,o-z)                                    dp
c
c     isotropic elastic-plastic material w/rate dependence
c
      common/bk02/iburn,dt1,dt2,isdo
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux11/po(128),
     1 da1(128),da2(128),da3(128),deps(128),ak2(128),
     2 aj2(128),depn(128),scle(128),depi(128),
     3 q1(128),q2(128),q3(128),q4(128),fac1(128),qhs(128),ak(128)
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),ep(128),
     3 epx1(128),epx2(128),epx4(128),epx5(128),epx6(128),
     4 value(128),effs(128)
      common/aux18/dd(128),def(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux35/rhoa(128),cb(128),davg(128),p(128)
      common/aux36/lft,llt
      common/aux41/qq1(128),cbb(128),aj1(128)
      common/double/iprec,ncpw,unit
      dimension  cm(*),bqs(*),npc(*),plc(*)
      data third/.3333333333333/
c
      mx=48*(mxt(lft)-1)
      ym=cm(mx+1)
      pr=cm(mx+2)
      qs=cm(mx+3)
      qt=cm(mx+4)
      fs=cm(mx+5)
      i1=cm(mx+48)
      qh=ym*qt/(ym-qt)
      g =ym/(1.+pr)
      bk=-ym/(1.-2.*pr)
      ss=.66666666666667*g-third*bk
      gdt=dt1*g
      gd2=.5*gdt
      blk=dt1*bk
c
c     compute trial stress
c
      do 20 i=lft,llt
      value(i)=1.0
      cb(i)  =ss
      qhs(i) =qh
      davg(i)=-third*(d1(i)+d2(i)+d3(i))
      p(i)   =blk*davg(i)
      po(i)  =po(i)-p(i)
      if(ep(i).gt.fs) qh=qh*.001
      ak(i)  =qs+qh*ep(i)
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i)+dd(i)*bqs(i))*dt1
      sig1(i)=sig1(i)+p(i)+gdt*(d1(i)+davg(i))
      sig2(i)=sig2(i)+p(i)+gdt*(d2(i)+davg(i))
      sig3(i)=sig3(i)+p(i)+gdt*(d3(i)+davg(i))
      sig4(i)=sig4(i)+gd2*d4(i)
      sig5(i)=sig5(i)+gd2*d5(i)
   20 sig6(i)=sig6(i)+gd2*d6(i)
c
c     variable hardening moduli
c
      if (cm(mx+7).ne.0.0) then
      call vyield (cm(mx+6),cm(mx+14),ep,ak,qhs)
      endif
      if (i1.ne.0) then
      i2=npc(i1)
      n1=(npc(i1+1)-i2)/2
      do 30 i=lft,llt
      d1d=d1(i)+davg(i)
      d2d=d2(i)+davg(i)
      d3d=d3(i)+davg(i)
      effs(i)=sqrt(2.*(d1d**2+d2d**2+d3d**2
     1       +0.5*(d4(i)**2+d5(i)**2+d6(i)**2))/2.)
   30 continue
      call gtpcve(plc(i2),effs,n1,value,lft,llt)
      endif
c
      fac2=1.5*g
      do 40 i=lft,llt
      ak(i)=value(i)*ak(i)
      if(ep(i).gt.fs) ak(i)=ak(i)*.001
      if(ep(i).gt.fs) qhs(i)=qhs(i)*.001
      q1(i)=po(i)+sig1(i)
      q2(i)=po(i)+sig2(i)
      q3(i)=po(i)+sig3(i)
      aj2(i)=sig4(i)*sig4(i)+sig5(i)*sig5(i)+sig6(i)*sig6(i)
     1      -q1(i)*q2(i)-q2(i)*q3(i)-q1(i)*q3(i)
      ak2(i)=3.0*aj2(i)-ak(i)*ak(i)
      fac1(i)=1./(fac2+qhs(i))
   40 scle(i)=.5*(1.0+sign(1.*unit,ak2(i)))
      do 50 i=lft,llt
   50 aj1(i)=sqrt(3.0*abs(aj2(i)))+1.0-scle(i)
      do 70 i=lft,llt
      depi(i)=scle(i)*fac1(i)*(aj1(i)-ak(i))
      ep(i)=ep(i)+depi(i)
      deps(i)=scle(i)*fac2*depi(i)/aj1(i)
      sig1(i)=sig1(i)-deps(i)*q1(i)
      sig2(i)=sig2(i)-deps(i)*q2(i)
      sig3(i)=sig3(i)-deps(i)*q3(i)
      sig4(i)=sig4(i)-deps(i)*sig4(i)
      sig5(i)=sig5(i)-deps(i)*sig5(i)
      sig6(i)=sig6(i)-deps(i)*sig6(i)
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i))*dt1+einc(i)
   70 continue
c
      return
      end
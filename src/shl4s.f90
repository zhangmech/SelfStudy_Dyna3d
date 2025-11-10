      subroutine shl4s (cm,tnew,fval)
c     implicit double precision (a-h,o-z)                                    dp
c
c     thermoelastic-plastic shell model
c
      common/bk01/itherm,itemp,ntmp0,ntmp1
      common/bk02/iburn,dt1,dt2,isdo
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux11/po(128),
     1 sign1(128),sig33s(128),epx3(128),da4(128),
     2 da5(128),da6(128),t456(128),da1(128),
     3 da2(128),da3(128),deps(128),ak2(128),
     4 aj2(128),depn(128),scle(128),depi(128),
     5 t1(128),t2(128),t3(128),t4(128),t5(128),t6(128),ak(128)
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),ep(128),tref(128),otmp(128),ctmp(128),
     3 h1(128),h2(128),h3(128),h4(128),h5(128),h6(128),
     5 g1(128),g2(128),g3(128),g4(128),g5(128),g6(128),
     6 ym(128),pv(128),qs(128),qh(128),ap(128),
     7 s1(128),s2(128),s3(128),s4(128),s5(128),s6(128),
     8 s7(128),s8(128),c11i(128),c12i(128),d11t(128),d12t(128),
     9 d44t(128)
      common/aux18/dd(128),def(128)
      common/aux19/q1(128),q2(128),q3(128),q4(128)
      common/aux20/dymt(128),dpvt(128),dqst(128),dhmt(128),
     1 dalt(128),deltem(128),xmidtm(128),pres(128)
      common/aux33/
     1 ix1(128),ix2(128),ix3(128),ix4(128),ixs(128,4),mxt(128)
      common/aux35/rhoa(128),cb(128),davg(128),p(128)
      common/aux36/lft,llt
      common/aux40/
     1 a11(128),a12(128),a13(128),a21(128),a22(128),a23(128),
     2 a31(128),a32(128),a33(128),s11(128),s12(128),s13(128),
     3 s21(128),s22(128),s23(128),s31(128),s32(128),s33(128)
      common/aux41/qq1(128),cbb(128),aj1(128),teps(128)
      common/sound/sndspd,sndsp(128),diagm(128),sarea(128),dxl(128)
      common/hourg/ymod,gmod,ifsv
      common/hour11/ebar(128),ebarmn(128),eyld(128),etanmd(128)
      common/double/iprec,ncpw,unit
      dimension  cm(*),tnew(*),fval(*),thrmo(5),thrmn(5)
c
      data third/-.3333333333333/
      mx=48*(mxt(lft)-1)
c     temperature at element center
c
      if (itemp.lt.0) go to 20
      do 10 i=lft,llt
   10 ctmp(i)=fval(itemp)
      go to 40
   20 do 30 i=lft,llt
      ctmp(i)=.25*(tnew(ix1(i))+tnew(ix2(i))+tnew(ix3(i))+tnew(ix4(i)))
   30 continue
c
c     elas=0. if elastic properties
c
   40 elas=cm(mx+33)+cm(mx+34)
c
      do 50 i=lft,llt
      deltem(i)=ctmp(i)-otmp(i)
   50 xmidtm(i)=.5*(ctmp(i)+otmp(i))
c
c     get material properties at beginning and ending temperatures
c
      do 60 i=lft,llt
      dt=deltem(i)
      if (abs(dt).lt.1.e-20) dt=1.0
      dti=1./dt
      call itrpm (cm(mx+1),cm(mx+9),otmp(i),cm(mx+9),thrmo)
      call itrpm (cm(mx+1),cm(mx+9),ctmp(i),cm(mx+9),thrmn)
      ym(i)=.50*(thrmo(1)+thrmn(1))
      pv(i)=.50*(thrmo(2)+thrmn(2))
      qs(i)=.50*(thrmo(4)+thrmn(4))
      qh(i)=.50*(thrmo(5)+thrmn(5))
      ap(i)=.50*(thrmo(3)+thrmn(3))
      dymt(i)=dti*(thrmn(1)-thrmo(1))
      dpvt(i)=dti*(thrmn(2)-thrmo(2))
      dqst(i)=dti*(thrmn(4)-thrmo(4))
      dhmt(i)=dti*(thrmn(5)-thrmo(5))
      dalt(i)=thrmn(3)-thrmo(3)
      ebar(i)=ym(i)
      eyld(i)=qs(i)
      etanmd(i)=qh(i)
   60 continue
c
      sndspd=0.0
      ymod=0.
      gmod=0.
      do 70 i=lft,llt
      s1(i)=(1.+pv(i))*(1.0-2.0*pv(i))
      s2(i)=(1.-pv(i))/s1(i)
      s3(i)=ym(i)/(1.+pv(i))
      s4(i)=s3(i)/2.
      s5(i)=s3(i)/(1.-2.*pv(i))
      s6(i)=s5(i)*pv(i)
      s7(i)=s5(i)-s6(i)
      s8(i)=-ym(i)/(1-2.*pv(i))
      cb(i)=s6(i)+s3(i)
      ymod=  max(ymod,ym(i))
      gmod=  max(gmod,s4(i))
   70 sndspd=max(sndspd,cb(i))
c
      do 80 i=lft,llt
      c11i(i)=1.0/ym(i)
      c12i(i)=-pv(i)/ym(i)
      d11t(i)=dymt(i)*s2(i)+dpvt(i)*((s2(i)*(1.0+4.0*pv(i))*ym(i)-ym(i))
     1 /s1(i))
      d12t(i)=dymt(i)*pv(i)/s1(i)+dpvt(i)*((ym(i)+pv(i)*ym(i)*(1.+4.*pv
     1 (i))/s1(i))/s1(i))
   80 d44t(i)=(dymt(i)-dpvt(i)*s3(i))/(2.*(1.+pv(i)))
c
      do 90 i=lft,llt
      h1(i)=c11i(i)*sig1(i)+c12i(i)*(sig2(i)+sig3(i))
      h2(i)=c11i(i)*sig2(i)+c12i(i)*(sig1(i)+sig3(i))
      h3(i)=c11i(i)*sig3(i)+c12i(i)*(sig1(i)+sig2(i))
      h4(i)=sig4(i)/s4(i)
      h5(i)=sig5(i)/s4(i)
   90 h6(i)=sig6(i)/s4(i)
c
      do 100 i=lft,llt
      g1(i)=d11t(i)*h1(i)+d12t(i)*(h2(i)+h3(i))
      g2(i)=d11t(i)*h2(i)+d12t(i)*(h1(i)+h3(i))
      g3(i)=d11t(i)*h3(i)+d12t(i)*(h2(i)+h1(i))
      g4(i)=d44t(i)*h4(i)
      g5(i)=d44t(i)*h5(i)
  100 g6(i)=d44t(i)*h6(i)
c
      do 110 i=lft,llt
  110 teps(i)=ap(i)*deltem(i)+dalt(i)*(xmidtm(i)-tref(i))
c
      do 130 i=lft,llt
      d1(i)=d1(i)-teps(i)
      d2(i)=d2(i)-teps(i)
      d3(i)=-(sig3(i)+s6(i)*(d1(i)+d2(i))+g3(i)*deltem(i))/s7(i)
      sig4(i)=sig4(i)+s4(i)*d4(i)
      sig5(i)=sig5(i)+s4(i)*d5(i)
  130 sig6(i)=sig6(i)+s4(i)*d6(i)
c
c     compute stress increment and add to rotated stresses
c
      do 150 i=lft,llt
      da4(i)=sig4(i)+g4(i)*deltem(i)
      da5(i)=sig5(i)+g5(i)*deltem(i)
      da6(i)=sig6(i)+g6(i)*deltem(i)
      t4(i)=da4(i)
      t5(i)=da5(i)
      t6(i)=da6(i)
      t456(i)=3.*(t4(i)*t4(i)+t5(i)*t5(i)+t6(i)*t6(i))
  150 ak(i)=qs(i)+qh(i)*ep(i)
      do 160 i=lft,llt
      da1(i)=sig1(i)+s7(i)*d1(i)+s6(i)*d2(i)+s6(i)*d3(i)
      da2(i)=sig2(i)+s6(i)*d1(i)+s7(i)*d2(i)+s6(i)*d3(i)
      da3(i)=sig3(i)+s6(i)*d1(i)+s6(i)*d2(i)+s7(i)*d3(i)
      da1(i)=da1(i)+g1(i)*deltem(i)
      da2(i)=da2(i)+g2(i)*deltem(i)
      da3(i)=da3(i)+g3(i)*deltem(i)
      p(i) =third*(da1(i)+da2(i)+da3(i))
      t1(i)=p(i)+da1(i)
      t2(i)=p(i)+da2(i)
      t3(i)=p(i)+da3(i)
      aj2(i)=1.5*(t1(i)**2+t2(i)**2+t3(i)**2)+t456(i)
      ak2(i)=aj2(i)-ak(i)*ak(i)
      scle(i)=.50+sign(.5*unit,ak2(i))
      aj1(i) =0.0
      depi(i)=0.0
      deps(i)=0.0
  160 continue
      scl=0.
      do 170 i=lft,llt
  170 scl=scl+scle(i)
      if (nint(scl).eq.0.) then
      do 180 i=lft,llt
      sig1(i)=da1(i)
      sig2(i)=da2(i)
      sig3(i)=0.
      sig4(i)=da4(i)
      sig5(i)=da5(i)
      sig6(i)=da6(i)
  180 continue
      go to 220
      endif
      do 200 i=lft,llt
      if (scle(i).eq.0.)  go to 200
      sg3old=da3(i)  -deps(i)*t3(i)
      sg3new=sg3old
      epsnew=d3(i)
      d3(i)=-d1(i)-d2(i)
      ebar(i)=qh(i)*scle(i)+ym(i)*(1.-scle(i))
      do 190 iter=2,20
      fac1qh=1./(1.5*s3(i)+qh(i))
      da1(i)=sig1(i)+s7(i)*d1(i)+s6(i)*d2(i)+s6(i)*d3(i)
      da2(i)=sig2(i)+s6(i)*d1(i)+s7(i)*d2(i)+s6(i)*d3(i)
      da3(i)=sig3(i)+s6(i)*d1(i)+s6(i)*d2(i)+s7(i)*d3(i)
      da1(i)=da1(i)+g1(i)*deltem(i)
      da2(i)=da2(i)+g2(i)*deltem(i)
      da3(i)=da3(i)+g3(i)*deltem(i)
      p(i) =third*(da1(i)+da2(i)+da3(i))
      t1(i)=p(i)+da1(i)
      t2(i)=p(i)+da2(i)
      t3(i)=p(i)+da3(i)
      aj2(i)=1.5*(t1(i)**2+t2(i)**2+t3(i)**2)+t456(i)
      ak2(i)=aj2(i)-ak(i)*ak(i)
      scle(i)=.50+sign(.5*unit,ak2(i))
      aj1(i) =sqrt(aj2(i))+1.0-scle(i)
      depi(i)=scle(i)*(aj1(i)-ak(i))*fac1qh
      deps(i)=1.5*s3(i)*depi(i)/aj1(i)
      sg3old=da3(i)  -deps(i)*t3(i)
      sg3lst=sg3new
      sg3new=sg3old
      epslst=epsnew
      epsnew=d3(i)
      demn=1.e-20+sg3new-sg3lst
      if (abs(demn).lt.1.e-14) go to 200
      d3(i)=epslst-sg3lst*(epsnew-epslst)/demn
      if(abs(epsnew-epslst)/abs(d3(i)).lt.00.00001) go to 200
  190 continue
  200 continue
      do 210 i=lft,llt
      sig1(i)=da1(i)-deps(i)*t1(i)
      sig2(i)=da2(i)-deps(i)*t2(i)
      sig3(i)=0.0
      sig4(i)=da4(i)-deps(i)*t4(i)
      sig5(i)=da5(i)-deps(i)*t5(i)
      sig6(i)=da6(i)-deps(i)*t6(i)
      ep(i)  = ep(i)+depi(i)
  210 continue
  220 continue
c
  250 do 260 i=lft,llt
  260 otmp(i)=ctmp(i)
      return
      end
      subroutine f3dm4(cm,bqs,tnew,fval)
c     implicit double precision (a-h,o-z)                                    dp
c
c     thermoelastic-plastic
c
      common/bk01/itherm,itemp,ntmp0,ntmp1
      common/bk02/iburn,dt1,dt2,isdo
      common/bk28/summss,xke,xpe,tt
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux11/po(128),
     1 h1(128),h2(128),h3(128),h4(128),h5(128),h6(128),
     2 aj2(128),depn(128),scle(128),depi(128),
     3 g1(128),g2(128),g3(128),g4(128),g5(128),g6(128),ep(128)
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),epx1(128),
     3 tref(128),otmp(128),ctmp(128),ym(128),
     4 pv(128),qs(128),qh(128),ap(128),shrm(128)
      common/aux18/dd(128),def(128)
      common/aux19/q1(128),q2(128),q3(128),q4(128),scale(128),
     1 cc(128),ak(128)
      common/aux20/dymt(128),dpvt(128),dqst(128),dhmt(128),
     1 dalt(128),deltem(128),xmidtm(128),pres(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux35/rhoa(128),cb(128),davg(128),p(128)
      common/aux36/lft,llt
      common/aux40/
     & s1(128),s2(128),s3(128),s4(128),s5(128),s6(128),
     & s7(128),c11i(128),c12i(128),d11t(128),d12t(128),d44t(128)
      common/aux41/qq1(128),cbb(128),sj2(128),teps(128)
      common/double/iprec,ncpw,unit
c
      dimension cm(*),bqs(*),tnew(1),fval(1),thrmo(5),thrmn(5)
c
      data zero /0.0/
c
      mx=48*(mxt(lft)-1)
c
c     temperature at element center
c
      if (itemp.lt.0) go to 20
      do 10 i=lft,llt
   10 ctmp(i)=fval(itemp)
      go to 40
   20 do 30 i=lft,llt
   30 ctmp(i)=.125*(tnew(ix1(i))+tnew(ix2(i))+tnew(ix3(i))+tnew(ix4(i))+
     1              tnew(ix5(i))+tnew(ix6(i))+tnew(ix7(i))+tnew(ix8(i)))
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
      qs(i)=thrmn(4)
      qh(i)=.50*(thrmo(5)+thrmn(5))
      ap(i)=.50*(thrmo(3)+thrmn(3))
      dymt(i)=dti*(thrmn(1)-thrmo(1))
      dpvt(i)=dti*(thrmn(2)-thrmo(2))
      dqst(i)=dti*(thrmn(4)-thrmo(4))
      dhmt(i)=dti*(thrmn(5)-thrmo(5))
   60 dalt(i)=thrmn(3)-thrmo(3)
c
      do 70 i=lft,llt
      s1(i)=(1.+pv(i))*(1.0-2.0*pv(i))
      s2(i)=(1.-pv(i))/s1(i)
      s3(i)=ym(i)/(1.+pv(i))
      s4(i)=s3(i)/2.
      s5(i)=s3(i)/(1.-2.*pv(i))
      s6(i)=s5(i)*pv(i)
      s7(i)=s5(i)-s6(i)
      cb(i)=s6(i)+s3(i)
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i)+dd(i)*bqs(i))*dt1
   70 continue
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
      do 120 i=lft,llt
      h1(i)=dt1*d1(i)-teps(i)
      h2(i)=dt1*d2(i)-teps(i)
      h3(i)=dt1*d3(i)-teps(i)
      h4(i)=dt1*d4(i)
      h5(i)=dt1*d5(i)
  120 h6(i)=dt1*d6(i)
c
      do 130 i=lft,llt
      sig1(i)=sig1(i)+s7(i)*h1(i)+s6(i)*h2(i)+s6(i)*h3(i)
      sig2(i)=sig2(i)+s6(i)*h1(i)+s7(i)*h2(i)+s6(i)*h3(i)
      sig3(i)=sig3(i)+s6(i)*h1(i)+s6(i)*h2(i)+s7(i)*h3(i)
      sig4(i)=sig4(i)+s4(i)*h4(i)
      sig5(i)=sig5(i)+s4(i)*h5(i)
  130 sig6(i)=sig6(i)+s4(i)*h6(i)
c
      do 140 i=lft,llt
      sig1(i)=sig1(i)+g1(i)*deltem(i)
      sig2(i)=sig2(i)+g2(i)*deltem(i)
      sig3(i)=sig3(i)+g3(i)*deltem(i)
      sig4(i)=sig4(i)+g4(i)*deltem(i)
      sig5(i)=sig5(i)+g5(i)*deltem(i)
  140 sig6(i)=sig6(i)+g6(i)*deltem(i)
c
      if (elas.eq.0.0) go to 210
c
c     scale back deviatoric stress to yield surface
c
      do 150 i=lft,llt
      shrm(i)=ym(i)/(2.*(1.+pv(i)))
      pres(i)=-(sig1(i)+sig2(i)+sig3(i))/3.0
  150 ak(i)=qs(i)+qh(i)*epx1(i)
      do 160 i=lft,llt
      sig1(i)=sig1(i)+pres(i)
      sig2(i)=sig2(i)+pres(i)
  160 sig3(i)=sig3(i)+pres(i)
      do 170 i=lft,llt
      aj2(i)=.5*(sig1(i)**2+sig2(i)**2+sig3(i)**2)+sig4(i)**2+sig5
     1 (i)**2+sig6(i)**2
      sj2(i)=sqrt(3.*aj2(i))
  170 scale(i)=ak(i)-sj2(i)
      do 180 i=lft,llt
      sj2(i)=  max(1.e-30*unit,sj2(i))
  180 cc(i)=sign(1.*unit,scale(i))
      do 190 i=lft,llt
  190 scale(i)=(1.-cc(i))*.5*ak(i)/sj2(i)+  max(zero,cc(i))
      do 200 i=lft,llt
      sig1(i)=scale(i)*sig1(i)-pres(i)
      sig2(i)=scale(i)*sig2(i)-pres(i)
      sig3(i)=scale(i)*sig3(i)-pres(i)
      sig4(i)=scale(i)*sig4(i)
      sig5(i)=scale(i)*sig5(i)
      sig6(i)=scale(i)*sig6(i)
      epx1(i)=epx1(i)+(1.-scale(i))*sj2(i)/(3.*shrm(i)+qh(i))
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i))*dt1+einc(i)
  200 continue
c
  210 do 220 i=lft,llt
  220 otmp(i)=ctmp(i)
c
      return
      end
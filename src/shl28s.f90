      subroutine shl28s (cm,capa)
c     implicit double precision (a-h,o-z)                                    dp
c
c     elastic-plastic material with isotropic and kinematic hardening
c
      common/aux00/
     & sig1m(128),sig2m(128),sig4m(128),sig1n(128),sig2n(128),
     & sig4n(128),sig5n(128),sig6n(128),sig5l(128),sig6l(128)
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux5/
     &b1vx(128),b1vy(128),b1vz(128),b2vx(128),b2vy(128),b2vz(128),
     &b1tx(128),b1ty(128),b2tx(128),b2ty(128),bxyv(128),bxyt(128),
     &epyz(128),epzx(128)
      common/aux13/
     &zeta(128),thick(128),fga(128),fgb(128),fgc(128),
     &gl11(128),gl12(128),gl13(128),gl21(128),gl22(128),gl23(128),
     &gl31(128),gl32(128),gl33(128),
     &x1(128),y1(128),z1(128),x2(128),y2(128),z2(128),
     &x3(128),y3(128),z3(128),x4(128),y4(128),z4(128)
      common/aux14/
     1rsl1(128),rsl2(128),rsl3(128),rsl4(128),
     2rsl5(128),rsl6(128),eps(128),rsl7(128),rsl8(128),
     3rtl1(128),rtl2(128),rtl3(128),rtl4(128),
     4rtl5(128),rtl6(128),rtl7(128),rtl8(128)
      common/aux33/
     1 ix1(128),ix2(128),ix3(128),ix4(128),ixs(128,4),mxt(128)
      common/aux36/lft,llt
      common/sound/sndspd,sndsp(128),diagm(128),sarea(128),dxl(128)
      common/hourg/ymod,gmod,ifsv
      common/hour11/ebar(128),ebarmn(128),eyld(128),etanmd(128)
      common/shlopt/istrn,istupd,ibelyt,miter
      common/double/iprec,ncpw,unit
      dimension  cm(*)
c
      mx=48*(mxt(lft)-1)
      qh=cm(mx+26)
      q0=cm(mx+11)
      ym=cm(mx+1)
      pr=cm(mx+6)
      ss=cm(mx+2)
      g=ym/(1.+pr)
      fac1qh=qh+1.5*g
      wq1=ym*pr/((1.0+pr)*(1.0-2.0*pr))
      wq2=.5*g
      wq3=wq1+2.0*wq2
      wq4=capa*wq2
      wq3=1./wq3
      ymod=ym
      gmod=wq4
      sndspt=ym/(1.-pr**2)
      sndspd=  max(sndspt,sndspd)
      a1=ym/(1.-pr**2)
      b1=pr*a1
      c1=.5*g
      ts=capa*c1
      sq3=4./sqrt(3.0)
      tol=1.e-30
c
c     elastic update of resultants
c
      do 10 i=lft,llt
      eyld(i)=q0
      etanmd(i)=qh
      rtl1(i)=rsl1(i)
      rtl2(i)=rsl2(i)
      rtl3(i)=rsl3(i)
      rtl4(i)=rsl4(i)
      rtl5(i)=rsl5(i)
      rtl6(i)=rsl6(i)
      rtl7(i)=rsl7(i)
      rtl8(i)=rsl8(i)
      bfac=thick(i)*thick(i)*thick(i)/12.0
      rsl1(i)=rsl1(i)+thick(i)*(a1*b1vx(i)+b1*b2vy(i))
      rsl2(i)=rsl2(i)+thick(i)*(b1*b1vx(i)+a1*b2vy(i))
      rsl3(i)=rsl3(i)+thick(i)* c1*bxyv(i)
      rsl4(i)=rsl4(i)+thick(i)* ts*epyz(i)
      rsl5(i)=rsl5(i)+thick(i)* ts*epzx(i)
      rsl6(i)=rsl6(i)+bfac*(a1*b1ty(i)-b1*b2tx(i))
      rsl7(i)=rsl7(i)+bfac*(b1*b1ty(i)-a1*b2tx(i))
      rsl8(i)=rsl8(i)+bfac* c1*bxyt(i)
   10 continue
c
c     treat plastic behavior by radial return
c
      if (q0.ne.0) then
      do 20 i=lft,llt
      qs=q0+qh*eps(i)
      xnbar=rsl1(i)*(rsl1(i)-rsl2(i))+rsl2(i)**2+3.*(rsl3(i)**2
     1    +rsl4(i)**2+rsl5(i)**2)
      xmbar=rsl6(i)*(rsl6(i)-rsl7(i))+rsl7(i)**2+3.*rsl8(i)**2
      xmnbr=rsl6(i)*(rsl1(i)-.5*rsl2(i))+rsl7(i)*(rsl2(i)-.5*rsl1(i))
     1         +3.* rsl3(i)*rsl8(i)
      yldr=sqrt(xnbar+sq3*abs(xmnbr)/thick(i)+16.*xmbar/thick(i)**2)+tol
      qsrsl=qs*thick(i)
      sclr =qsrsl-yldr
      cc   =sign(.5*unit,sclr)
      sclr =(.5-cc)*qsrsl/yldr+.5+cc
      ebarmn(i)=(.5-cc)*qh + (.5+cc)*ym
      rsl1(i)=sclr*rsl1(i)
      rsl2(i)=sclr*rsl2(i)
      rsl3(i)=sclr*rsl3(i)
      rsl4(i)=sclr*rsl4(i)
      rsl5(i)=sclr*rsl5(i)
      rsl6(i)=sclr*rsl6(i)
      rsl7(i)=sclr*rsl7(i)
      rsl8(i)=sclr*rsl8(i)
      eps(i)=eps(i)+(1.-sclr)*yldr/(fac1qh*thick(i))
   20 continue
      endif
c
      do 30 i=lft,llt
      sig1n(i)=rsl1(i)
      sig2n(i)=rsl2(i)
      sig4n(i)=rsl3(i)
      sig5n(i)=rsl4(i)
      sig6n(i)=rsl5(i)
      sig1m(i)=rsl6(i)
      sig2m(i)=rsl7(i)
      sig4m(i)=rsl8(i)
      sig5l(i)=-.25*sarea(i)*rsl4(i)
      sig6l(i)= .25*sarea(i)*rsl5(i)
      rtl1(i)=rsl1(i)+rtl1(i)
      rtl2(i)=rsl2(i)+rtl2(i)
      rtl3(i)=rsl3(i)+rtl3(i)
      rtl4(i)=rsl4(i)+rtl4(i)
      rtl5(i)=rsl5(i)+rtl5(i)
      rtl6(i)=rsl6(i)+rtl6(i)
      rtl7(i)=rsl7(i)+rtl7(i)
      rtl8(i)=rsl8(i)+rtl8(i)
      einc(i)=(rtl1(i)*b1vx(i)+rtl2(i)*b2vy(i)+rtl3(i)*bxyv(i)+rtl4(i)
     1*epyz(i)+rtl5(i)*epzx(i)+rtl6(i)*b1ty(i)-rtl7(i)*b2tx(i)
     2        +rtl8(i)*bxyt(i))*.50*sarea(i)
   30 continue
      return
      end
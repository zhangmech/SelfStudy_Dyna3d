      subroutine f3dm17 (cm,xyz,nnm1)
c     implicit double precision (a-h,o-z)                                    dp
c
c*********************************************************************
c*                                                                   *
c*    elastic-plastic material with isotropic hardening              *
c*    and fracture using max. sig fracture criterion                 *
c*                                                                   *
c*********************************************************************
c
c***  fracture flag values
c***       ff .lt. 0.  not fractured
c***       0 .lt. ff .lt. 1. single fracture surface
c***       ff .eq. 3. isotropic failure
c
c
      logical convg
c
      common/bk02/iburn,dt1,dt2,isdo
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux11/po(128),
     1 da1(128),da2(128),da3(128),deps(128),ak2(128),
     2 aj2(128),depn(128),scle(128),depi(128),
     3 q1(128),q2(128),q3(128),q4(128),q5(128),q6(128),ak(128)
      common/aux14/
     &      sign1(128),sign2(128),sign3(128),sign4(128),
     &      sign5(128),sign6(128),ep(128),
     &      epx2(128),epx3(128),epx4(128),
     &      ff(128),e11(128),e21(128),e31(128),
     &      e12(128),e22(128),e32(128),
     &      s56(128),s45(128),c11(128),ui1(128),ui2(128),
     &      ui3(128),ui1s(128),q(128),rp(128),xmod(128),
     &      scl0(128),scl1(128),scl2(128),sdetm(128),ct3(128),
     &      st3(128),el1(128),el2(128),el3(128),s44(128),
     &      s55(128),s66(128),pn(128),osmax(128)
      common/aux18/dd(128),def(128)
      common/bkfr/x1,y1,z1,x2,y2,z2,x3,y3,z3,x4,y4,z4,
     1            x5,y5,z5,x6,y6,z6,x7,y7,z7,x8,y8,z8
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux35/rhoa(128),cb(128),davg(128),p(128)
      common/aux36/lft,llt
      common/aux41/qq1(128),cbb(128),aj1(128)
      common/bk28/summss,xke,xpe,tt
      common/eosd/pc(128),shrm(128)
      common/aux15/qp(128),sie(128),dvol(128),volold(128),r2v(128),
     1 r1v(128),b2df(128),facm(128),pnew(128)
      common/double/iprec,ncpw,unit
      dimension  cm(1),xyz(3,1)
c
      dimension  r(3,3),ev(3,3),b(2,6),db(6),
     1           ipq(3),ipi(3),dp(6),s(6),eta(3),re(3)
c
      data o3,root3/3.333333333333333e-01,1.732050807568877e+00/
      data o8/.1250e0/
      data ipq/2,3,1/,ipi/3,1,2/
      data s/0.,0.,0.,0.,0.,0./
      data zero/0.0/
c
      mx=48*(mxt(lft)-1)
      pcrit=cm(mx+27)
      qh=cm(mx+26)
      fs=cm(mx+21)
      qs=cm(mx+11)
      ym=cm(mx+1)
      pr=cm(mx+6)
      ss=cm(mx+2)
      g=ym/(1.+pr)
      gdt=dt1*g
      gd2=.5*gdt
      blk=-dt1*ym/((1.-2.*pr))
      blkgdt=-o3*(blk+gdt)
c
c*********************************************************************
c*                                                                   *
c*    max. sig. fracture criterion                                   *
c*                                                                   *
c*********************************************************************
c
      do 10 i=lft,llt
      osmax(i)=1./  max(1.*unit,abs(sign1(i)),
     1    abs(sign2(i)),abs(sign3(i)))
      sign1(i)=osmax(i)*sign1(i)
      sign2(i)=osmax(i)*sign2(i)
      sign3(i)=osmax(i)*sign3(i)
      sign4(i)=osmax(i)*sign4(i)
      sign5(i)=osmax(i)*sign5(i)
      sign6(i)=osmax(i)*sign6(i)
   10 continue
c
      do 20 i=lft,llt
      s44(i)=sign4(i)**2
      s55(i)=sign5(i)**2
      s66(i)=sign6(i)**2
      s56(i)=sign5(i)*sign6(i)
      s45(i)=sign4(i)*sign5(i)
      c11(i)=sign2(i)*sign3(i)-s55(i)
      ui1(i)=o3*(sign1(i)+sign2(i)+sign3(i))
      ui2(i)=c11(i)+sign1(i)*sign2(i)+sign3(i)*sign1(i)
     1      -s44(i)-s66(i)
      ui3(i)=sign1(i)*c11(i)+sign4(i)*(s56(i)-sign4(i)*sign3(i))
     1      +sign6(i)*(s45(i)-sign2(i)*sign6(i))
      ui1s(i)=ui1(i)**2
   20 continue
c
      do 30 i=lft,llt
      q(i)=sqrt(-min(o3*ui2(i)-ui1s(i),zero))
      rp(i)=.50*(ui3(i)-ui1(i)*ui2(i))+ui1(i)*ui1s(i)
      xmod(i)=q(i)**3
      scl1(i)=.50+sign(.5*unit,xmod(i)-1.0e-30)
   30 continue
c
      do 40 i=lft,llt
      scl2(i)=.50+sign(.5*unit,xmod(i)-abs(rp(i)))
      scl0(i)=  min(scl1(i),scl2(i))
      scl1(i)=1.0-scl0(i)
      el1(i)=rp(i)/(xmod(i)+scl1(i))
      sdetm(i)=acos(el1(i))*o3
      q(i)=scl0(i)*q(i)
      ct3(i)=q(i)*cos(sdetm(i))
      st3(i)=q(i)*root3*sin(sdetm(i))
   40 continue
c
      do 50 i=lft,llt
      sdetm(i)=scl1(i)*sqrt(  max(zero,rp(i)))
      el1(i)=2.00*(ct3(i)+sdetm(i))+ui1(i)
      el2(i)=-ct3(i)+st3(i)-sdetm(i)+ui1(i)
      el3(i)=-ct3(i)-st3(i)-sdetm(i)+ui1(i)
      osmax(i)=1./osmax(i)
      sign1(i)=osmax(i)*sign1(i)
      sign2(i)=osmax(i)*sign2(i)
      sign3(i)=osmax(i)*sign3(i)
      sign4(i)=osmax(i)*sign4(i)
      sign5(i)=osmax(i)*sign5(i)
      sign6(i)=osmax(i)*sign6(i)
   50 continue
c
      do 60 i=lft,llt
      el1(i)=  max(el1(i),el2(i),el3(i))*osmax(i)
      q(i)=sign(1.*unit,ff(i)+.50)
      ff(i)=.50*(1.0+q(i))*ff(i)+(1.0-q(i))*sign(1.*unit,el1(i)-fs)
   60 continue
c
c***  isotropic failure
c***  failure delayed until normal stress is relaxed to zero
   65 do 70 i=lft,llt
      if (ff(i).ne.0.0.or.el1(i).lt.fs) go to 70
      ff(i)=3.0
      nelpt=nnm1+i
      write(13,1) nelpt,tt
   70 continue
c
c*********************************************************************
c*                                                                   *
c*    map fracture surface                                           *
c*                                                                   *
c*********************************************************************
c
      do 200 i=lft,llt
      if (ff(i).lt.1.50.or.ff(i).gt.2.5) go to 200
      ff(i)=1.0
c
      nelpt=nnm1+i
      write(13,2) nelpt,tt
c
      r(1,1)=sign1(i)
      r(2,2)=sign2(i)
      r(3,3)=sign3(i)
      r(1,2)=sign4(i)
      r(2,1)=r(1,2)
      r(2,3)=sign5(i)
      r(3,2)=r(2,3)
      r(1,3)=sign6(i)
      r(3,1)=r(1,3)
c
      do 110 k=1,3
      do 105 j=1,3
      ev(j,k)=0.0
  105 continue
      ev(k,k)=1.0
  110 continue
c
      omag=1.0/  max(1.0*unit,r(1,1)**2+r(2,2)**2+r(3,3)**2)
c
c***  calculate stress tensor eigenvectors
      do 140 iter=1,20
      do 130 ip=1,3
      iq=ipq(ip)
      ii=ipi(ip)
c
      a=sign(.5*unit,r(ip,ip)-r(iq,iq))*  max(abs(r(ip,ip)-r(iq,iq)),
     1  1.e-6*unit)
      otwob=.50/sqrt(r(ip,iq)**2+a**2)
      ct=sqrt(.50+abs(a)*otwob)
      st=-sign(1.*unit,a)*r(ip,iq)*otwob/ct
c
      ctsq=ct**2
      stsq=st**2
      ctst=2.0*ct*st*r(ip,iq)
c
      rpp=r(ip,ip)
      r(ip,ip)=ctsq*rpp+stsq*r(iq,iq)-ctst
      r(iq,iq)=ctsq*r(iq,iq)+stsq*rpp+ctst
      rpi=r(ip,ii)
      r(ip,ii)=ct*rpi-st*r(iq,ii)
      r(iq,ii)=st*rpi+ct*r(iq,ii)
      r(ii,ip)=r(ip,ii)
      r(ii,iq)=r(iq,ii)
      r(ip,iq)=0.
      r(iq,ip)=0.
c
      do 120 ii=1,3
      evip=ev(ii,ip)
      ev(ii,ip)=ct*evip-st*ev(ii,iq)
      ev(ii,iq)=st*evip+ct*ev(ii,iq)
  120 continue
c
  130 continue
c
      if ((r(1,2)**2+r(1,3)**2+r(2,3)**2)*omag.lt.1.0e-6) go to 150
c
  140 continue
c
      write(13,3)
c
  150 iv=1
      if (r(2,2).gt.r(1,1)) iv=2
      if (r(3,3).gt.r(iv,iv)) iv=3
c
c***  fracture normal
      xn=ev(1,iv)
      yn=ev(2,iv)
      zn=ev(3,iv)
c
      x1=xyz(1,ix1(i))
      y1=xyz(2,ix1(i))
      z1=xyz(3,ix1(i))
      x2=xyz(1,ix2(i))
      y2=xyz(2,ix2(i))
      z2=xyz(3,ix2(i))
      x3=xyz(1,ix3(i))
      y3=xyz(2,ix3(i))
      z3=xyz(3,ix3(i))
      x4=xyz(1,ix4(i))
      y4=xyz(2,ix4(i))
      z4=xyz(3,ix4(i))
      x5=xyz(1,ix5(i))
      y5=xyz(2,ix5(i))
      z5=xyz(3,ix5(i))
      x6=xyz(1,ix6(i))
      y6=xyz(2,ix6(i))
      z6=xyz(3,ix6(i))
      x7=xyz(1,ix7(i))
      y7=xyz(2,ix7(i))
      z7=xyz(3,ix7(i))
      x8=xyz(1,ix8(i))
      y8=xyz(2,ix8(i))
      z8=xyz(3,ix8(i))
c
c***  jacobian for e1, e2, e3 equal to 0.0
      dxe1=o8*(x2-x1+x3-x4+x6-x5+x7-x8)
      dxe2=o8*(x4-x1+x3-x2+x8-x5+x7-x6)
      dxe3=o8*(x5-x1+x6-x2+x8-x4+x7-x3)
c
      dye1=o8*(y2-y1+y3-y4+y6-y5+y7-y8)
      dye2=o8*(y4-y1+y3-y2+y8-y5+y7-y6)
      dye3=o8*(y5-y1+y6-y2+y8-y4+y7-y3)
c
      dze1=o8*(z2-z1+z3-z4+z6-z5+z7-z8)
      dze2=o8*(z4-z1+z3-z2+z8-z5+z7-z6)
      dze3=o8*(z5-z1+z6-z2+z8-z4+z7-z3)
c
      xavg=o8*(x1+x2+x3+x4+x5+x6+x7+x8)
      yavg=o8*(y1+y2+y3+y4+y5+y6+y7+y8)
      zavg=o8*(z1+z2+z3+z4+z5+z6+z7+z8)
c
      odet=1./(dxe1*(dye2*dze3-dye3*dze2)
     1        +dxe2*(dye3*dze1-dye1*dze3)
     1        +dxe3*(dye1*dze2-dye2*dze1))
c
      elmean=(8./odet)**o3
      orn=.1*elmean/sqrt(xn**2+yn**2+zn**2)
      epsc=1.e-6*elmean
c
      xn=orn*xn
      yn=orn*yn
      zn=orn*zn
c
c***  map fracture surface to two vectors perpendicular to the
c***  fracture normal
      rsq=xn**2+yn**2
      if (rsq.lt.1.e-2) go to 155
      re(1)=-yn
      re(2)=xn
      re(3)=0.
      go to 157
  155 re(1)=zn
      re(2)=0.
      re(3)=-xn
c
  157 do 180 l=1,2
      ierr=0
      call frcmap(re,eta,ierr)
      if (ierr.ne.0) write(13,4)
c
  165 if (l.eq.2) go to 170
      e11(i)=eta(1)
      e21(i)=eta(2)
      e31(i)=eta(3)
c
      r1n=yn*re(3)-zn*re(2)
      r2n=zn*re(1)-xn*re(3)
      r3n=xn*re(2)-yn*re(1)
c
      orn=.1*elmean/sqrt(r1n**2+r2n**2+r3n**2)
c
      re(1)=orn*r1n
      re(2)=orn*r2n
      re(3)=orn*r3n
c
      go to 180
c
  170 e12(i)=eta(1)
      e22(i)=eta(2)
      e32(i)=eta(3)
c
  180 continue
c
  200 continue
c
c
c*********************************************************************
c*                                                                   *
c*    radial return for isotropic plasticity                         *
c*                                                                   *
c*********************************************************************
c
c***  compute trial stress
      do 210 i=lft,llt
      shrm(i)=ss
      pc(i)=pcrit
      davg(i)=-o3*(d1(i)+d2(i)+d3(i))
      q1(i)=sign1(i)
      q2(i)=sign2(i)
      q3(i)=sign3(i)
      q4(i)=sign4(i)
      q5(i)=sign5(i)
      q6(i)=sign6(i)
  210 continue
      do 220 i=lft,llt
      sign1(i)=sign1(i)+po(i)+gdt*(d1(i)+davg(i))
      sign2(i)=sign2(i)+po(i)+gdt*(d2(i)+davg(i))
      sign3(i)=sign3(i)+po(i)+gdt*(d3(i)+davg(i))
      sign4(i)=sign4(i)+gd2*d4(i)
      sign5(i)=sign5(i)+gd2*d5(i)
      sign6(i)=sign6(i)+gd2*d6(i)
  220 continue
c
c***  radial return
      do 230 i=lft,llt
      ak(i)=qs+qh*ep(i)
  230 continue
      do 240 i=lft,llt
      aj2(i)=sign4(i)**2+sign5(i)**2+sign6(i)**2-sign1(i)*sign2(i)
     1      -sign2(i)*sign3(i)-sign3(i)*sign1(i)
      ak2(i)=3.0*aj2(i)-ak(i)*ak(i)
  240 scle(i)=.5*(1.0+sign(1.*unit,ak2(i)))
      fac1=1./(1.5*g+qh)
      fac2=1.5*g
      fac3=qh
      fac12=fac1*fac2
      do 250 i=lft,llt
  250 aj1(i)=sqrt(3.0*abs(aj2(i)))+1.0-scle(i)
      do 260 i=lft,llt
      depi(i)=scle(i)*fac1*(aj1(i)-ak(i))
      ep(i)=ep(i)+depi(i)
  260 deps(i)=fac2*depi(i)/aj1(i)
      do 270 i=lft,llt
      sign1(i)=(1.0-deps(i))*sign1(i)
      sign2(i)=(1.0-deps(i))*sign2(i)
      sign3(i)=(1.0-deps(i))*sign3(i)
      sign4(i)=(1.0-deps(i))*sign4(i)
      sign5(i)=(1.0-deps(i))*sign5(i)
      sign6(i)=(1.0-deps(i))*sign6(i)
  270 continue
c
c*********************************************************************
c*                                                                   *
c*    fractured elements                                             *
c*                                                                   *
c*********************************************************************
c
      do 800 i=lft,llt
c
c***  if the element is not fractured, then skip
c***  if it failed isotropically, then zero the stresses
c***  if it is a single surface fracture and is in
c***  compression, then skip
      if (ff(i).lt.-.5) go to 800
      if (ff(i).gt.1.5) go to 700
      s1old=xn*(xn*sign1(i)+2.*(yn*sign4(i)
     1     +zn*sign6(i)))+yn*(yn*sign2(i)
     1     +2.*zn*sign5(i))+zn**2*sign3(i)
      if (def(i).lt.1..and.s1old.lt.0.) go to 800
c
c***  single surface fracture in tension
      x1=xyz(1,ix1(i))
      y1=xyz(2,ix1(i))
      z1=xyz(3,ix1(i))
      x2=xyz(1,ix2(i))
      y2=xyz(2,ix2(i))
      z2=xyz(3,ix2(i))
      x3=xyz(1,ix3(i))
      y3=xyz(2,ix3(i))
      z3=xyz(3,ix3(i))
      x4=xyz(1,ix4(i))
      y4=xyz(2,ix4(i))
      z4=xyz(3,ix4(i))
      x5=xyz(1,ix5(i))
      y5=xyz(2,ix5(i))
      z5=xyz(3,ix5(i))
      x6=xyz(1,ix6(i))
      y6=xyz(2,ix6(i))
      z6=xyz(3,ix6(i))
      x7=xyz(1,ix7(i))
      y7=xyz(2,ix7(i))
      z7=xyz(3,ix7(i))
      x8=xyz(1,ix8(i))
      y8=xyz(2,ix8(i))
      z8=xyz(3,ix8(i))
c
      xavg=o8*(x1+x2+x3+x4+x5+x6+x7+x8)
      yavg=o8*(y1+y2+y3+y4+y5+y6+y7+y8)
      zavg=o8*(z1+z2+z3+z4+z5+z6+z7+z8)
c
c***  calculate the local fracture coordinate system
c***  r(i,3) is the normal to the fracture system
      e1=e11(i)
      e2=e21(i)
      e3=e31(i)
c
      do 320 l=1,2
c
      ope1=1.+e1
      ome1=1.-e1
      ope2=1.+e2
      ome2=1.-e2
      ope3=1.+e3
      ome3=1.-e3
c
      x=  o8*(((x1*ome1+x2*ope1)*ome2
     1        +(x3*ope1+x4*ome1)*ope2)*ome3
     1       +((x5*ome1+x6*ope1)*ome2
     1        +(x7*ope1+x8*ome1)*ope2)*ope3)-xavg
c
      y=  o8*(((y1*ome1+y2*ope1)*ome2
     1        +(y3*ope1+y4*ome1)*ope2)*ome3
     1       +((y5*ome1+y6*ope1)*ome2
     1        +(y7*ope1+y8*ome1)*ope2)*ope3)-yavg
c
      z=  o8*(((z1*ome1+z2*ope1)*ome2
     1        +(z3*ope1+z4*ome1)*ope2)*ome3
     1       +((z5*ome1+z6*ope1)*ome2
     1        +(z7*ope1+z8*ome1)*ope2)*ope3)-zavg
c
      if (l.eq.2) go to 310
c
      omag=1./sqrt(x**2+y**2+z**2)
      r(2,1)=omag*x
      r(2,2)=omag*y
      r(2,3)=omag*z
c
      e1=e12(i)
      e2=e22(i)
      e3=e32(i)
c
      go to 320
c
  310 r(1,1)=r(2,2)*z-r(2,3)*y
      r(1,2)=r(2,3)*x-r(2,1)*z
      r(1,3)=r(2,1)*y-r(2,2)*x
c
      omag=1./sqrt(r(1,1)**2+r(1,2)**2+r(1,3)**2)
      r(1,1)=omag*r(1,1)
      r(1,2)=omag*r(1,2)
      r(1,3)=omag*r(1,3)
c
      r(3,1)=r(1,2)*r(2,3)-r(1,3)*r(2,2)
      r(3,2)=r(1,3)*r(2,1)-r(1,1)*r(2,3)
      r(3,3)=r(1,1)*r(2,2)-r(1,2)*r(2,1)
c
  320 continue
c
c***  use stresses from last step
  330 sign1(i)=q1(i)
      sign2(i)=q2(i)
      sign3(i)=q3(i)
      sign4(i)=q4(i)
      sign5(i)=q5(i)
      sign6(i)=q6(i)
c
      ep(i)=ep(i)-depi(i)
c
c***  for compressive strain but positive normal stress,
c***  retain strain rates but make the normal stress zero
      if (def(i).ge.1.0) go to 335
      ff(i)=0.
      db(1)=d1(i)
      db(2)=d2(i)
      db(3)=d3(i)
      db(4)=d4(i)
      db(5)=d5(i)
      db(6)=d6(i)
      go to 340
c
c***  project strain rates so that the shear rates are zero
c***  in the local coordinate system
  335 b(1,1)=r(1,1)*r(2,1)
      b(2,1)=r(1,1)*r(3,1)
      b(1,2)=r(1,2)*r(2,2)
      b(2,2)=r(1,2)*r(3,2)
      b(1,3)=r(1,3)*r(2,3)
      b(2,3)=r(1,3)*r(3,3)
      b(1,4)=.50*(r(1,1)*r(2,2)+r(1,2)*r(2,1))
      b(2,4)=.50*(r(1,1)*r(3,2)+r(1,2)*r(3,1))
      b(1,5)=.50*(r(1,2)*r(2,3)+r(1,3)*r(2,2))
      b(2,5)=.50*(r(1,2)*r(3,3)+r(1,3)*r(3,2))
      b(1,6)=.50*(r(1,1)*r(2,3)+r(1,3)*r(2,1))
      b(2,6)=.50*(r(1,1)*r(3,3)+r(1,3)*r(3,1))
c
      bbt1=b(1,1)*b(1,1)+b(1,2)*b(1,2)+b(1,3)*b(1,3)
     1    +b(1,4)*b(1,4)+b(1,5)*b(1,5)+b(1,6)*b(1,6)
      bbt2=b(1,1)*b(2,1)+b(1,2)*b(2,2)+b(1,3)*b(2,3)
     1    +b(1,4)*b(2,4)+b(1,5)*b(2,5)+b(1,6)*b(2,6)
      bbt3=b(2,1)*b(2,1)+b(2,2)*b(2,2)+b(2,3)*b(2,3)
     1    +b(2,4)*b(2,4)+b(2,5)*b(2,5)+b(2,6)*b(2,6)
c
      obbt=1.0/(bbt1*bbt3-bbt2*bbt2)
      r1=b(1,1)*d1(i)+b(1,2)*d2(i)+b(1,3)*d3(i)
     1  +b(1,4)*d4(i)+b(1,5)*d5(i)+b(1,6)*d6(i)
      r2=b(2,1)*d1(i)+b(2,2)*d2(i)+b(2,3)*d3(i)
     1  +b(2,4)*d4(i)+b(2,5)*d5(i)+b(2,6)*d6(i)
      sol1=obbt*(r1*bbt3-r2*bbt2)
      sol2=obbt*(r2*bbt1-r1*bbt2)
c
      db(1)=d1(i)-sol1*b(1,1)-sol2*b(2,1)
      db(2)=d2(i)-sol1*b(1,2)-sol2*b(2,2)
      db(3)=d3(i)-sol1*b(1,3)-sol2*b(2,3)
      db(4)=d4(i)-sol1*b(1,4)-sol2*b(2,4)
      db(5)=d5(i)-sol1*b(1,5)-sol2*b(2,5)
      db(6)=d6(i)-sol1*b(1,6)-sol2*b(2,6)
c
c***  stresses and strain rates are rotated into local
c***  coordinate system.
  340 d1old=r(1,1)*(r(1,1)*d1(i)+r(1,2)*d4(i)
     1     +r(1,3)*d6(i))+r(1,2)*(r(1,2)*d2(i)
     1     +r(1,3)*d5(i))+r(1,3)**2*d3(i)
c
      s(1)=r(1,1)*(r(1,1)*sign1(i)+2.*(r(1,2)*sign4(i)
     1    +r(1,3)*sign6(i)))+r(1,2)*(r(1,2)*sign2(i)
     1    +2.*r(1,3)*sign5(i))+r(1,3)**2*sign3(i)
      dp(1)=r(1,1)*(r(1,1)*db(1)+r(1,2)*db(4)+r(1,3)*db(6))
     1     +r(1,2)*(r(1,2)*db(2)+r(1,3)*db(5))+r(1,3)**2*db(3)
      s(2)=r(2,1)*(r(2,1)*sign1(i)+2.*(r(2,2)*sign4(i)
     1    +r(2,3)*sign6(i)))+r(2,2)*(r(2,2)*sign2(i)
     1    +2.*r(2,3)*sign5(i))+r(2,3)**2*sign3(i)
      dp(2)=r(2,1)*(r(2,1)*db(1)+r(2,2)*db(4)+r(2,3)*db(6))
     1     +r(2,2)*(r(2,2)*db(2)+r(2,3)*db(5))+r(2,3)**2*db(3)
      s(3)=r(3,1)*(r(3,1)*sign1(i)+2.*(r(3,2)*sign4(i)
     1    +r(3,3)*sign6(i)))+r(3,2)*(r(3,2)*sign2(i)
     1    +2.*r(3,3)*sign5(i))+r(3,3)**2*sign3(i)
      dp(3)=r(3,1)*(r(3,1)*db(1)+r(3,2)*db(4)+r(3,3)*db(6))
     1     +r(3,2)*(r(3,2)*db(2)+r(3,3)*db(5))+r(3,3)**2*db(3)
      s(5)=r(2,1)*(r(3,1)*sign1(i)+r(3,2)*sign4(i)+r(3,3)*sign6(i))
     1    +r(2,2)*(r(3,1)*sign4(i)+r(3,2)*sign2(i)+r(3,3)*sign5(i))
     1    +r(2,3)*(r(3,1)*sign6(i)+r(3,2)*sign5(i)+r(3,3)*sign3(i))
      dp(5)=r(2,1)*(2.*r(3,1)*db(1)+r(3,2)*db(4)+r(3,3)*db(6))
     1     +r(2,2)*(2.*r(3,2)*db(2)+r(3,1)*db(4)+r(3,3)*db(5))
     1     +r(2,3)*(2.*r(3,3)*db(3)+r(3,2)*db(5)+r(3,1)*db(6))
c
c***  secant iteration to drive the normal stress to zero
c***  normal stress relaxed to zero over several cycles
c***  using parabola. see recursive expression for ff.
      s(2)=s(2)+gdt*dp(2)
      s(3)=s(3)+gdt*dp(3)
      s(5)=s(5)+gd2*dp(5)
      d1new=-d1old
      aksq=ak(i)**2
      convg=.false.
      sigma=ff(i)*fs
      ff(i)=  max(zero,ff(i)-.1*sqrt(1-ff(i))-.0025)
      shrsq=s(5)**2
      dp2n3=dp(2)+dp(3)
c
      do 500 iter=1,20
c
      pni=blkgdt*(d1new+dp2n3)
      s1new=s(1)+pni+gdt*d1new
      s2i=s(2)+pni
      s3i=s(3)+pni
      ui1i=o3*(s1new+s2i+s3i)
c
      aj2i=shrsq-s1new*s2i-s2i*s3i-s3i*s1new
      ak2i=3.0*aj2i-aksq
      scli=.5*(1.0+sign(1.*unit,ak2i))
      aj1i=sqrt(3.0*abs(aj2i))+1.0-scli
      depsi=fac12*scli*(aj1i-ak(i))/aj1i
      s1new=s1new-depsi*(s1new-ui1i)
c
      if (convg) go to 550
      d1sav=d1new
      den1=s1old-s1new
      if (den1.ne.0.) go to 480
      convg=.true.
      go to 500
c
  480 d1new=d1new-(d1old-d1new)*(s1new-sigma)/den1
      den2=  max(1.e-4*unit,abs(d1new),abs(d1sav))
      if (abs((d1new-d1sav)/den2).lt.1.0e-6) convg=.true.
      d1old=d1sav
      s1old=s1new
c
  500 continue
c
      nelpt=nnm1+i
      if (.not.convg) write(13,5) nelpt,tt,d1new,d1sav
c
  550 s(1)=s1new
      s(2)=s2i-depsi*(s2i-ui1i)
      s(3)=s3i-depsi*(s3i-ui1i)
      s(5)=s(5)-depsi*s(5)
c
c***  rotate stresses back into global frame
      sign1(i)=r(2,1)*(r(2,1)*s(2)+2.*r(3,1)*s(5))
     1        +r(3,1)**2*s(3)+r(1,1)**2*s(1)
      sign2(i)=r(2,2)*(r(2,2)*s(2)+2.*r(3,2)*s(5))
     1        +r(3,2)**2*s(3)+r(1,2)**2*s(1)
      sign3(i)=r(2,3)*(r(2,3)*s(2)+2.*r(3,3)*s(5))
     1        +r(3,3)**2*s(3)+r(1,3)**2*s(1)
      sign4(i)=r(2,1)*(r(2,2)*s(2)+r(3,2)*s(5))+r(1,1)*r(1,2)
     1        *s(1)+r(3,1)*(r(2,2)*s(5)+r(3,2)*s(3))
      sign5(i)=r(2,2)*(r(2,3)*s(2)+r(3,3)*s(5))+r(1,2)*r(1,3)
     1        *s(1)+r(3,2)*(r(2,3)*s(5)+r(3,3)*s(3))
      sign6(i)=r(2,1)*(r(2,3)*s(2)+r(3,3)*s(5))+r(1,1)*r(1,3)
     1        *s(1)+r(3,1)*(r(2,3)*s(5)+r(3,3)*s(3))
      go to 800
c
c***  zero deviator for isotropically failed elements
  700 sign1(i)=0.
      sign2(i)=0.
      sign3(i)=0.
      sign4(i)=0.
      sign5(i)=0.
      sign6(i)=0.
      ep(i)=ep(i)-depi(i)
c
  800 continue
c
      return
c
    1 format(' total failure of element ',i5,' at time = ',1pe14.7)
    2 format(1x/' element ',i5,' fractured at time = ',1pe14.7)
    3 format(' eigenvector convergence failure')
    4 format(' fracture surface convergence failure')
    5 format(' normal stress .ne. 0 on element ',
     1      i5,' at ',1pe14.7,' d:',2(1x,1pe14.7))
c
      end
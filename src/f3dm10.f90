      subroutine f3dm10(cm)
c     implicit double precision (a-h,o-z)                                    dp
      common/bk02/iburn,dt1,dt2,isdo
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux11/po(128)
      common/aux14/
     &sign1(128),sign2(128),sign3(128),sign4(128),
     &sign5(128),sign6(128),
     &epx1(128),epx2(128),epx3(128),epx4(128),epx5(128),aux(128,5)
      common/aux18/dd(128),df(128)
      common/aux19/sp,bfac(128),dr1v(128),dr2v(128),w1
      common/aux20/
     & aj2(128),sj2(128),scale(128),fjl(128),cc(128),p(128),
     & pold(128),davg(128),fjk(128),specen(128),ak(128),akt(128),
     & ywh(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux35/rhoa(128),cxxa(128)
      common/aux36/lft,llt
      common/eosd/pc(128),shrm(128)
      common/double/iprec,ncpw,unit
      dimension  cm(1)
      data third/.3333333333333/
      data zero /0.0/
      mx=48*(mxt(lft)-1)
      sp=0.0
      g=cm(mx+1)
      qh=cm(mx+3)
      qs=cm(mx+2)
      a1=cm(mx+5)
      a2=cm(mx+6)
      ispall=cm(mx+8)-1.
      npt=cm(mx+16)
      g2=2.*dt1*g
      do 10 i=lft,llt
   10 davg(i)=-third*(d1(i)+d2(i)+d3(i))
      do 20 i=lft,llt
      shrm(i)=g
      akt(i)=qh
      pc(i)=epx5(i)
   20 ak(i)=qs+qh*epx1(i)+(a1+a2*po(i))*  max(zero,po(i))
      do 30 i=lft,llt
      sign1(i)=sign1(i)+po(i)+g2*(d1(i)+davg(i))
      sign2(i)=sign2(i)+po(i)+g2*(d2(i)+davg(i))
      sign3(i)=sign3(i)+po(i)+g2*(d3(i)+davg(i))
      sign4(i)=sign4(i)+.50*g2*d4(i)
      sign5(i)=sign5(i)+.50*g2*d5(i)
   30 sign6(i)=sign6(i)+.50*g2*d6(i)
      if (ispall.ne.2) go to 80
      do 40 i=lft,llt
   40 davg(i)=po(i)-epx5(i)
      do 50 i=lft,llt
   50 scale(i)=.50*(1.+sign(1.*unit,davg(i)))
      do 60 i=lft,llt
      pc(i)=scale(i)*epx5(i)
      sign1(i)=scale(i)*sign1(i)
      sign2(i)=scale(i)*sign2(i)
      sign3(i)=scale(i)*sign3(i)
      sign4(i)=scale(i)*sign4(i)
      sign5(i)=scale(i)*sign5(i)
   60 sign6(i)=scale(i)*sign6(i)
      do 70 i=lft,llt
   70 epx5(i)=pc(i)
   80 if (npt.eq.0) go to 100
      call yields(npt,cm(mx+17),cm(mx+33),epx1,ak,akt,lft,llt)
  100 do 110 i=lft,llt
      aj2(i)=.5*(sign1(i)**2+sign2(i)**2+sign3(i)**2)+sign4(i)**2+sign5
     1 (i)**2+sign6(i)**2
      sj2(i)=sqrt(3.*aj2(i))
  110 continue
c.... calculate increment in effective plastic strain & new yield stress
      thrg=third/g
      do 120 i=lft,llt
      cc(i)=dim(sj2(i),ak(i))/(1.e-30+dim(1.*unit,-thrg*akt(i)))
      cc(i)=thrg*  min(sj2(i),cc(i))
      ak(i)=  max(ak(i)+akt(i)*cc(i),zero)
  120 continue
c.... calculate factor to scale stresses back to yield surface
      seps=1.e-30*g
      do 130 i=lft,llt
      scale(i)=(ak(i)+seps)/(  max(ak(i),sj2(i))+seps)
  130 continue
c.... scale back stress and increment plastic strain
      do 140 i=lft,llt
      sign1(i)=scale(i)*sign1(i)
      sign2(i)=scale(i)*sign2(i)
      sign3(i)=scale(i)*sign3(i)
      sign4(i)=scale(i)*sign4(i)
      sign5(i)=scale(i)*sign5(i)
      sign6(i)=scale(i)*sign6(i)
      epx1(i)=epx1(i)+cc(i)
  140 continue
      if(ispall.ne.1) return
      do 150 i=lft,llt
      aj2(i)=.5*(sign1(i)**2+sign2(i)**2+sign3(i)**2)+sign4(i)**2+sign5
     1 (i)**2+sign6(i)**2+1.e-12
  150 sj2(i)=sign1(i)*sign5(i)**2+sign2(i)*sign6(i)**2+sign3(i)*sign4(i)
     1      **2-sign1(i)*sign2(i)*sign3(i)-2.*sign4(i)*sign5(i)*sign6(i)
      do 160 i=lft,llt
      akt(i)=-sqrt(27./aj2(i))*sj2(i)*0.5/aj2(i)
      akt(i)=sign(min(abs(akt(i)),1.*unit),akt(i))
  160 ywh(i)=acos(akt(i))*third
      do 170 i=lft,llt
  170 sj2(i)=2.*sqrt(aj2(i)*third)*cos(ywh(i))
      do 180 i=lft,llt
  180 davg(i)=po(i)-sj2(i)-epx5(i)
      do 190 i=lft,llt
  190 scale(i)=.50*(1.+sign(1.*unit,davg(i)))
      do 200 i=lft,llt
      pc(i)   =scale(i)*epx5(i)
      sign1(i)=scale(i)*sign1(i)
      sign2(i)=scale(i)*sign2(i)
      sign3(i)=scale(i)*sign3(i)
      sign4(i)=scale(i)*sign4(i)
      sign5(i)=scale(i)*sign5(i)
  200 sign6(i)=scale(i)*sign6(i)
      do 210 i=lft,llt
  210 epx5(i)=pc(i)
      return
      end
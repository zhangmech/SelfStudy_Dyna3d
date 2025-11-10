      subroutine f3dm11(cm)
c     implicit double precision (a-h,o-z)                                    dp
c
c     steinberg-guinan high strain rate constitutive model
c
      common/bk02/iburn,dt1,dt2,isdo
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux9/vlrho(128),volnew(128)
      common/aux11/p(128)
      common/aux14/
     1 sign1(128),sign2(128),sign3(128),sign4(128),
     2 sign5(128),sign6(128),epx1(128),
     3 epx2(128),epx3(128),epx4(128),epx5(128),aux(128,10),
     4 tmelt(128),sa(128),sb(128),sc(128),scale(128)
      common/aux18/dd(128),df(128)
      common/aux19/sp,sgnf(128),ywh(128),coef(128),pdft(128),
     1 akt(128),gt(128),cc6(128),xmu(128)
      common/aux20/
     & aj2(128),sj2(128),shrm(128),ecold(128),emelt(128),
     & x(128),cc(128),davg(128),g2(128),specen(128),ak(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux35/rho(128),cxxa(128)
      common/aux36/lft,llt
      common/aux39/temp(128)
      common/aux42/elmu,yelc,yb,yc,gamo,ywhmx,au,ye,bu,yp,ayz,tmyz,
     1 gzyz,wyz,varib(8),c0,c1,c2,c3,c4,c5,c6,c7,c8,c9
      common/eosd/pc(128),g(128)
      common/double/iprec,ncpw,unit
c
      dimension  cm(1),a(1),b(1),e4567(1),econ(32)
      equivalence (aj2,a),(sj2,b),(ak,e4567),(elmu,econ)
      data othrd/.33333333333333/,r/.00008314/
      data zero,one/0.0,1.0/
c
      mx=48*(mxt(lft)-1)
      sp=0.0
      do 10 j=1,32
   10 econ(j)=cm(mx+j)
      qh=0.
      rp3=3.0*r*rho(lft)/ayz
      ispall=econ(16)-1.
c
c calculate compression (eta) and check for etamin , etamax .
c
      if (varib(6) .eq. 1.0) then
        etamin = varib(7) - 1.0
        etamax = varib(8) - 1.0
        do 20 i=lft,llt
          x(i) = 1. / min(one,df(i)) - one
 20     continue
      else
        etamin = varib(7)
        etamax = varib(8)
        do 22 i=lft,llt
          x(i) = 1. /min(one,df(i))
 22     continue
      endif
c
      if (etamin .ne. etamax) then
        do 25 i=lft,llt
          x(i) =   max(x(i),etamin)
          x(i) =   min(x(i),etamax)
 25     continue
      endif
c
      do 30 i=lft,llt
   30 e4567(i)=x(i)*(c4+x(i)*(c5+x(i)*(c6+x(i)*(c7+x(i)*(c8+x(i)*c9)))))
      do 40 i=lft,llt
   40 ecold(i)=c0+x(i)*(c1+x(i)*(c2+x(i)*(c3+e4567(i))))
      c1=2.0*(gzyz-wyz-othrd)
      wyz2=2.*wyz
      do 50 i=lft,llt
   50 tmelt(i)=tmyz*exp(wyz2*(one-min(one,df(i))))/(min(one,df(i))**c1)
      do 60 i=lft,llt
      emelt(i)=ecold(i)+rp3*tmelt(i)
      sign1(i)=sign1(i)+p(i)
      sign2(i)=sign2(i)+p(i)
      sign3(i)=sign3(i)+p(i)
   60 specen(i)=df(i)*epx2(i)/volnew(i)
      do 70 i=lft,llt
   70 g2(i)=emelt(i)-specen(i)
      do 80 i=lft,llt
      g(i)=0.0
      ak(i)=0.0
      sgnf(i)=.5*(1.+sign(1.*unit,g2(i)))
   80 temp(i)=(specen(i)-ecold(i))/rp3-300.
      do 90 i=lft,llt
      ywh(i)=yelc*(1.+yb*epx1(i))**yc
      ywh(i)=  min(ywh(i),ywhmx)
      coef(i)=exp(-yp*specen(i)*sgnf(i)/g2(i))
      pdft(i)=p(i)*df(i)**othrd
      akt(i)=ywh(i)*(1.+ye*pdft(i)-bu*temp(i))*coef(i)
      ak(i)=sgnf(i)*  max(akt(i),.5*yelc)
      gt(i)=elmu*(1.+au*pdft(i)-bu*temp(i))*coef(i)
   90 g(i)=sgnf(i)*  max(gt(i),.5*elmu)
      do 100 i=lft,llt
      g2(i)=2.0*dt1*g(i)
      temp(i)=specen(i)
  100 davg(i)=-othrd*(d1(i)+d2(i)+d3(i))
      do 110 i=lft,llt
      sign1(i)=sign1(i)+g2(i)*(d1(i)+davg(i))
      sign2(i)=sign2(i)+g2(i)*(d2(i)+davg(i))
      sign3(i)=sign3(i)+g2(i)*(d3(i)+davg(i))
      sign4(i)=sign4(i)+.50*g2(i)*d4(i)
      sign5(i)=sign5(i)+.50*g2(i)*d5(i)
  110 sign6(i)=sign6(i)+.50*g2(i)*d6(i)
      if (ispall.eq.1) go to 180
      if (ispall.eq.2) go to 130
      do 120 i=lft,llt
  120 pc(i)=epx5(i)
      go to 180
  130 do 140 i=lft,llt
  140 davg(i)=p(i)-epx5(i)
      do 150 i=lft,llt
  150 g2(i)=.50*(1.+sign(1.*unit,davg(i)))
      do 160 i=lft,llt
      pc(i)=g2(i)*epx5(i)
      sign1(i)=g2(i)*sign1(i)
      sign2(i)=g2(i)*sign2(i)
      sign3(i)=g2(i)*sign3(i)
      sign4(i)=g2(i)*sign4(i)
      sign5(i)=g2(i)*sign5(i)
  160 sign6(i)=g2(i)*sign6(i)
      do 170 i=lft,llt
  170 epx5(i)=pc(i)
  180 do 190 i=lft,llt
      aj2(i)=.5*(sign1(i)**2+sign2(i)**2+sign3(i)**2)+sign4(i)**2+sign5
     1 (i)**2+sign6(i)**2
      sj2(i)=sqrt(3.*aj2(i))
  190 sa(i)=ak(i)-sj2(i)
      do 200 i=lft,llt
      sj2(i)=  max(1.e-30*unit,sj2(i))
  200 sc(i)=sign(1.*unit,sa(i))
      do 210 i=lft,llt
  210 sa(i)=(1.-sc(i))*.5*ak(i)/sj2(i)+  max(zero,sc(i))
      do 220 i=lft,llt
      sign1(i)=sa(i)*sign1(i)
      sign2(i)=sa(i)*sign2(i)
      sign3(i)=sa(i)*sign3(i)
      sign4(i)=sa(i)*sign4(i)
      sign5(i)=sa(i)*sign5(i)
      sign6(i)=sa(i)*sign6(i)
  220 epx1(i)=epx1(i)+(1.-sa(i))*sj2(i)/(3.*g(i)+1.e-10)
      if(ispall.ne.1) return
      do 230 i=lft,llt
      aj2(i)=.5*(sign1(i)**2+sign2(i)**2+sign3(i)**2)+sign4(i)**2+sign5
     1 (i)**2+sign6(i)**2+1.e-12
  230 sj2(i)=sign1(i)*sign5(i)**2+sign2(i)*sign6(i)**2+sign3(i)*sign4(i)
     1      **2-sign1(i)*sign2(i)*sign3(i)-2.*sign4(i)*sign5(i)*sign6(i)
      do 240 i=lft,llt
      akt(i)=-sqrt(27./aj2(i))*sj2(i)*0.5/aj2(i)
      akt(i)=sign(  min(abs(akt(i)),one),akt(i))
  240 ywh(i)=acos(akt(i))*othrd
      do 250 i=lft,llt
  250 sj2(i)=2.*sqrt(aj2(i)*othrd)*cos(ywh(i))
      do 260 i=lft,llt
  260 davg(i)=p(i)-sj2(i)-epx5(i)
      do 270 i=lft,llt
  270 g2(i)=.50*(1.+sign(1.*unit,davg(i)))
      do 280 i=lft,llt
      pc(i)   =g2(i)*epx5(i)
      sign1(i)=g2(i)*sign1(i)
      sign2(i)=g2(i)*sign2(i)
      sign3(i)=g2(i)*sign3(i)
      sign4(i)=g2(i)*sign4(i)
      sign5(i)=g2(i)*sign5(i)
  280 sign6(i)=g2(i)*sign6(i)
      do 290 i=lft,llt
  290 epx5(i)=pc(i)
      return
      end
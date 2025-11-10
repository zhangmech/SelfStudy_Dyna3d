      subroutine f3dm5 (cm,bqs,ifail)
c     implicit double precision (a-h,o-z)                                    dp
c
c     soil and crushable foam
c
      common/bk02/iburn,dt1,dt2,isdo
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux11/po(128),
     1 pold(128),p(128),g(128),bulk(128),a0(128),
     2 a1(128),a2(128),n(128),pfrac(128),
     3 gg(128),gg43(128),sv(128),svrt(128),ratio(128),
     4 yield2(128),aj2(128),g0(128)
      common/aux14/
     1 t1(128),t2(128),t3(128),t4(128),
     2 t5(128),t6(128),epx(128)
      common/aux18/dd(128),df(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux35/rhoa(128),cxxa(128),gg0(128),ee(128)
      common/aux36/lft,llt
c
      dimension  cm(*),bqs(*)
      data       third/0.33333333333333/
c
      do 10 i=lft,llt
      mx=48*(mxt(i)-1)
      g(i)=dt1*cm(mx+1)
      gg(i)=dt1*cm(mx+8)
      a0(i)=cm(mx+3)
      a1(i)=cm(mx+4)
      a2(i)=cm(mx+5)
      n(i)=cm(mx+7)
      bulk(i)=cm(mx+2)
      pfrac(i)=cm(mx+6)
   10 gg43(i)=cm(mx+10)
      do 20 i=lft,llt
      sv(i)=log(df(i))
      cxxa(i)=bulk(i)+gg43(i)
      pold(i)=-third*(t1(i)+t2(i)+t3(i))
      svrt(i)=third*(d1(i)+d2(i)+d3(i))
      einc(i)=(d1(i)*t1(i)+d2(i)*t2(i)+d3(i)*t3(i)+d4(i)*t4(i)
     1        +d5(i)*t5(i)+d6(i)*t6(i)+dd(i)*bqs(i))*dt1
   20 continue
c
c     decomposition into spherical and deviatoric parts
c
      do 30 i=lft,llt
      t1(i)=t1(i)+pold(i)
      t2(i)=t2(i)+pold(i)
   30 t3(i)=t3(i)+pold(i)
c
c     volumetric process
c
      do 200 i=lft,llt
      mx=48*(mxt(i)-1)
      if (sv(i).lt.epx(i)) go to 130
      if (epx(i)) 50,40,40
   40 epp=-pfrac(i)/bulk(i)
      go to 110
   50 j=2
   60 if (epx(i)-cm(mx+j+10)) 90,70,80
   70 p(i)=cm(mx+j+20)
      go to 100
c
c     interpolate p
c
   80 p(i)=cm(mx+j+19)+((cm(mx+j+20)-cm(mx+j+19))*(epx(i)-cm(mx+j+9)))/
     1 (cm(mx+j+10)-cm(mx+j+9))
      go to 100
   90 j=j+1
      if (j.le.n(i)) go to 60
c
c     extrapolate p
c
      j=n(i)
      go to 80
  100 epp=epx(i)+(p(i)-pfrac(i))/bulk(i)
  110 if (sv(i).gt.epp) go to 120
c
c     elastic volumetric process
c
      p(i)=pfrac(i)-bulk(i)*(sv(i)-epp)
      go to 200
c
c     tensile failure
c
  120 p(i)=pfrac(i)
      a0(i)=0.
      a1(i)=0.
      a2(i)=0.
      go to 200
c
c     plastic volumetric  process
c
  130 epx(i)=sv(i)
      if (sv(i)-0.0) 150,140,140
  140 if (cm(mx+11).ne.0.0) go to 150
      p(i)=cm(mx+21)
      go to 200
  150 j=2
  160 if (sv(i)-cm(mx+j+10)) 190,170,180
  170 p(i)=cm(mx+j+20)
      go to 200
c
c     interpolate p
c
  180 p(i)=cm(mx+j+19)+((cm(mx+j+20)-cm(mx+j+19))*(sv(i)-cm(mx+j+9)))/
     1 (cm(mx+j+10)-cm(mx+j+9))
      go to 200
  190 j=j+1
      if (j.le.n(i)) go to 160
c
c     extrapolate p
c
      j=n(i)
      go to 180
  200 continue
c
c     deviatoric process
c
      do 210 i=lft,llt
      t1(i)=t1(i)+gg(i)*(d1(i)-svrt(i))
      t2(i)=t2(i)+gg(i)*(d2(i)-svrt(i))
      t3(i)=t3(i)+gg(i)*(d3(i)-svrt(i))
      t4(i)=t4(i)+g(i)*d4(i)
      t5(i)=t5(i)+g(i)*d5(i)
  210 t6(i)=t6(i)+g(i)*d6(i)
      do 220 i=lft,llt
      aj2(i)=.5*(t1(i)**2+t2(i)**2+t3(i)**2)+t4(i)**2+t5(i)**2+t6(i)**2
      g0(i)=a0(i)+a1(i)*p(i)+a2(i)*p(i)*p(i)
  220 yield2(i)=aj2(i)-g0(i)
      do 260 i=lft,llt
      if (yield2(i)) 230,240,250
  230 ratio(i)=1.0
      go to 260
  240 ratio(i)=0.0
      go to 260
  250 ratio(i)=sqrt(g0(i)/(aj2(i)+1.e-10))
  260 continue
c
      do 270 i=lft,llt
      t1(i)=ratio(i)*t1(i)-p(i)
      t2(i)=ratio(i)*t2(i)-p(i)
      t3(i)=ratio(i)*t3(i)-p(i)
      t4(i)=ratio(i)*t4(i)
      t5(i)=ratio(i)*t5(i)
      t6(i)=ratio(i)*t6(i)
  270 continue
      if (ifail.eq.1) return
      do 280 i=lft,llt
      einc(i)=(d1(i)*t1(i)+d2(i)*t2(i)+d3(i)*t3(i)+d4(i)*t4(i)
     1        +d5(i)*t5(i)+d6(i)*t6(i))*dt1+einc(i)
  280 continue
c
      return
c
      end
      subroutine f3dm8 (cm)
c     implicit double precision (a-h,o-z)                                    dp
c
      common/bk02/iburn,dt1,dt2,isdo
      common/bk28/summss,xke,xpe,tt
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 w1df(128),facm(128),pnew(128)
      common/aux9/vlrho(128),volnew(128)
      common/aux11/po(128),
     1 sgv1(128),sgv2(128),sgv3(128),sgv4(128),
     2 sgv5(128),sgv6(128),volold(128),einc(128),e1(128),
     3 p(128),e4(128),e5(128),e6(128),specen(128),dvol(128)
      common/aux14/
     1 sign1(128),sign2(128),sign3(128),sign4(128),
     2 sign5(128),sign6(128),
     3 epx1(128),epx2(128),epx3(128),epx4(128),epx5(128,5),
     4 vr1(128),vr2(128),bfc1(128),bfc2(128)
      common/aux18/dde(128),df(128)
      common/aux19/
     & sp,bfac(128),dr1v(128),dr2v(128),w1,r1v(128),r2v(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux34/xioff(128),dxl(128)
      common/aux35/rhoa(128),cb(128)
      common/aux36/lft,llt
c
      dimension  cm(1)
c
      mx=48*(mxt(lft)-1)
      bhe=cm(mx+1)
      bbn=cm(mx+3)
      sp=cm(mx+30)
c
      if (bbn.eq.1.0) go to 20
      do 10 i=lft,llt
      tb=-epx1(i)
      bffc1=0.0
      if (tt.gt.tb) bffc1=sp*(tt-tb)/1.5/dxl(i)
      bffc2=bhe*(1.-df(i))
      bfac(i)=  max(bffc1,bffc2)
      if (bfac(i).lt.0.0001) bfac(i)=0.0
      if (bfac(i).lt.1.0) go to 10
      bfac(i)=1.0
      epx1(i)=1.0
   10 continue
      go to 70
   20 do 60 i=lft,llt
      bfcod=epx1(i)
      if (bfcod.eq.1.0) go to 40
      bfac(i)=bhe*(1.-df(i))
      if (bfcod.ge.0.0)  go to 30
      if (bfac(i).gt.0.0001) go to 30
      bfac(i)=0.0
      go to 60
   30 if (bfac(i).lt.0.0001) bfac(i)=0.0
      if (bfac(i).gt.0.9500) bfac(i)=1.0
      if (bfac(i).lt.bfcod.and.bfcod.gt.0.05) bfac(i)=1.0
      if (bfac(i).lt.bfcod.and.bfcod.le.0.05) bfac(i)=0.0
      go to 50
   40 bfac(i)=bfcod
   50 epx1(i)=bfac(i)
   60 continue
   70 do 80 i=lft,llt
      sgv1(i)=sign1(i)
      sgv2(i)=sign2(i)
      sgv3(i)=sign3(i)
      sgv4(i)=0.0
      sgv5(i)=0.0
      sgv6(i)=0.0
  80    sign1(i)=0.0
      do 81 i=lft,llt
      sign2(i)=0.0
      sign3(i)=0.0
      sign4(i)=0.0
      sign5(i)=0.0
   81 sign6(i)=0.0
c
      return
c
      end
      subroutine f3dm9(cm)
c     implicit double precision (a-h,o-z)                                    dp
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux14/
     1 sign1(128),sign2(128),sign3(128),sign4(128),
     2 sign5(128),sign6(128),epx1(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux19/sp,bfac(128),dr1v(128),dr2v(128),w1
      common/eosd/pc(128),shrm(128)
      common/aux36/lft,llt
      dimension  cm(*)
      data third/.3333333333333/
      sp=0.0
      mx=48*(mxt(lft)-1)
      xmu=cm(mx+2)
      if (xmu.eq.0.0) then
      do 10 i=lft,llt
      shrm(i)=0.
      pc(i)=cm(mx+1)
      sign1(i)=0.
      sign2(i)=0.
      sign3(i)=0.
      sign4(i)=0.
      sign5(i)=0.
   10 sign6(i)=0.
      else
      do 20 i=lft,llt
      shrm(i)=0.
      pc(i)=cm(mx+1)
      davg=-third*(d1(i)+d2(i)+d3(i))
      sign1(i)=xmu*(d1(i)+davg)
      sign2(i)=xmu*(d2(i)+davg)
      sign3(i)=xmu*(d3(i)+davg)
      sign4(i)=.50*xmu*d4(i)
      sign5(i)=.50*xmu*d5(i)
      sign6(i)=.50*xmu*d6(i)
   20 continue
      endif
      return
      end
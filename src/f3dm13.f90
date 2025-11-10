      subroutine f3dm13 (cm,bqs)
c     implicit double precision (a-h,o-z)                                    dp
c
c     elastic-plastic with failure
c
      common/bk02/iburn,dt1,dt2,isdo
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzz(128),wyy(128),wxx(128),einc(128)
      common/aux11/po(128),
     1 pnew(128),qh(128),qs(128),bulkm(128),sj2(128),
     2 aj2(128),pold(128),ak(128),davg(128),t1(128),
     3 t2(128),t3(128),t4(128),t5(128),t6(128),pf(128),ef(128)
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),epx(128),ax(128,1)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux36/lft,llt
      dimension cm(*),bqs(*)
      call f3dm12 (cm,bqs,1)
      do 5 i=lft,llt
      sig1(i)=sig1(i)-pnew(i)
      sig2(i)=sig2(i)-pnew(i)
      sig3(i)=sig3(i)-pnew(i)
    5 continue
      do 10 i=lft,llt
      mx=48*(mxt(i)-1)
   10 ef(i)=cm(mx+8)
      do 40 i=lft,llt
      if (pnew(i).lt.ax(i,1)) go to 20
      if (epx(i).gt.ef(i)) go to 30
      go to 40
   20 ax(i,1)=0.0
      sig1(i)=0.0
      sig2(i)=0.0
      sig3(i)=0.0
      sig4(i)=0.0
      sig5(i)=0.0
      sig6(i)=0.0
      epx(i)=ef(i)+.0000001
      go to 40
   30 sig1(i)=-pnew(i)
      sig2(i)=-pnew(i)
      sig3(i)=-pnew(i)
      sig4(i)=0.0
      sig5(i)=0.0
      sig6(i)=0.0
      epx(i)=ef(i)+.0000001
   40 einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i))*dt1+einc(i)
      return
      end
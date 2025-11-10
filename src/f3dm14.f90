      subroutine f3dm14 (cm,bqs)
c     implicit double precision (a-h,o-z)                                    dp
c
c     soil and crushable foam with failure model
c         modified 7-30-90 by rgw
c
      common/bk02/iburn,dt1,dt2,isdo
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzz(128),wyy(128),wxx(128),einc(128)
      common/aux11/po(128),
     1 pold(128),p(128),g(128),bulk(128),a0(128),
     2 a1(128),a2(128),n(128),pfrac(128),
     3 gg(128),gg43(128),sv(128),svrt(128),ratio(128),
     4 yield2(128),aj2(128),g0(128)
      common/aux14/
     1 t1(128),t2(128),t3(128),t4(128),
     2 t5(128),t6(128),epx(128),ax(128),faild(128),poe(128),
     3 sp1(128),sp3(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux36/lft,llt
      data third/.3333333333333/
      data thrdpi /2.094395102 /
c
      dimension  cm(*),bqs(*)
c
c.... set pfrac to a large negative value (prevent this failure mode)
c
      mx=48*(mxt(lft)-1)
      iflag=cm(mx+47)
      sigmax=cm(mx+48)
      if (iflag.gt.0) then
      do 10 i=lft,llt
      ax(i)=epx(i)
      epx(i)=faild(i)
      faild(i)=ax(i)
   10 continue
      endif
c
      call f3dm5 (cm,bqs,1)
c
c.... calculate principal stresses
c
      if (iflag.gt.0) then
      do 22 i=lft,llt
      poe(i)=-third*(t1(i)+t2(i)+t3(i))
      aa=t4(i)**2+t5(i)**2+t6(i)**2-t1(i)*t2(i)
     1    -t2(i)*t3(i)-t1(i)*t3(i)
      bb=t1(i)*t5(i)**2+t2(i)*t6(i)**2+t3(i)*t4(i)**2
     1    -t1(i)*t2(i)*t3(i)-2.*t4(i)*t5(i)*t6(i)
c
      sp1(i)=-poe(i)
      sp3(i)=-poe(i)
c
      if (aa.gt.1.e-25) then
      cc=-sqrt(27./aa)*bb*0.5/aa
      theta=acos(cc)/3.
      ej=2.*sqrt(aa/3.)
      sp1(i)=sp1(i)+ej*cos(theta)
      sp3(i)=sp3(i)+ej*cos(theta+thrdpi)
      endif
   22 continue
c
      do 23 i=lft,llt
      if (sp1(i).ge.sigmax) faild(i)=1.
   23 continue
      do 24 i=lft,llt
      if (faild(i).gt.0.5) then
      t1(i)=t1(i)+poe(i)
      t2(i)=t2(i)+poe(i)
      t3(i)=t3(i)+poe(i)
c
      t1(i)=.5*t1(i)
      t2(i)=.5*t2(i)
      t3(i)=.5*t3(i)
      t4(i)=.5*t4(i)
      t5(i)=.5*t5(i)
      t6(i)=.5*t6(i)
      t1(i)=t1(i)-poe(i)
      t2(i)=t2(i)-poe(i)
      t3(i)=t3(i)-poe(i)
      endif
   24 continue
c
      do 25 i=lft,llt
      ax(i)=epx(i)
      epx(i)=faild(i)
      faild(i)=ax(i)
   25 continue
      endif
c
      if (iflag.eq.0) then
      do 40 i=lft,llt
      if (p(i).gt.ax(i)) go to 40
      ax(i)=0.0
      t1(i)=0.0
      t2(i)=0.0
      t3(i)=0.0
      t4(i)=0.0
      t5(i)=0.0
      t6(i)=0.0
   40 continue
      endif
      do 50 i=lft,llt
      einc(i)=(d1(i)*t1(i)+d2(i)*t2(i)+d3(i)*t3(i)+d4(i)*t4(i)
     1        +d5(i)*t5(i)+d6(i)*t6(i))*dt1+einc(i)
   50 continue
      return
      end
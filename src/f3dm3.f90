      subroutine f3dm3 (cm,bqs)
c     implicit double precision (a-h,o-z)                                    dp
c
c     elastic-plastic material with isotropic and kinematic hardening
c
      common/bk02/iburn,dt1,dt2,isdo
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux11/po(128),
     1 da1(128),da2(128),da3(128),deps(128),ak2(128),
     2 aj2(128),depn(128),scle(128),depi(128),
     3 q1(128),q2(128),q3(128),q4(128),q5(128),q6(128),ak(128)
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),ep(128),
     3 epx1(128),epx2(128),epx4(128),epx5(128),epx6(128)
      common/aux18/dd(128),def(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux35/rhoa(128),cb(128),davg(128),p(128)
      common/aux36/lft,llt
      common/aux41/qq1(128),cbb(128),aj1(128)
      common/double/iprec,ncpw,unit
      dimension  cm(*),bqs(*)
      data third/.3333333333333/
c
      mx=48*(mxt(lft)-1)
      qh=cm(mx+26)
      qb=cm(mx+21)
      qs=cm(mx+11)
      ym=cm(mx+1)
      pr=cm(mx+6)
      ss=cm(mx+2)
      g=ym/(1.+pr)
      gdt=dt1*g
      gd2=.5*gdt
      blk=-dt1*ym/((1.-2.*pr))
      qbqh=qb*qh
c
c     compute trial stress
c
      do 10 i=lft,llt
      cb(i)=ss
      davg(i)=third*dd(i)
      p(i)=blk*davg(i)
      po(i)=po(i)-p(i)
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i)+dd(i)*bqs(i))*dt1
   10 continue
      do 30 i=lft,llt
      sig1(i)=sig1(i)+p(i)+gdt*(d1(i)+davg(i))
      sig2(i)=sig2(i)+p(i)+gdt*(d2(i)+davg(i))
      sig3(i)=sig3(i)+p(i)+gdt*(d3(i)+davg(i))
      sig4(i)=sig4(i)+gd2*d4(i)
      sig5(i)=sig5(i)+gd2*d5(i)
      sig6(i)=sig6(i)+gd2*d6(i)
      ak(i)=qs+qbqh*ep(i)
      q1(i)=po(i)+sig1(i)-epx1(i)
      q2(i)=po(i)+sig2(i)-epx2(i)
      q3(i)=po(i)+sig3(i)+epx1(i)+epx2(i)
      q4(i)=sig4(i)-epx4(i)
      q5(i)=sig5(i)-epx5(i)
   30 q6(i)=sig6(i)-epx6(i)
      do 40 i=lft,llt
      aj2(i)=q4(i)*q4(i)+q5(i)*q5(i)+q6(i)*q6(i)-q1(i)*q2(i)-q2(i)*q3(i)
     1      -q1(i)*q3(i)
      ak2(i)=3.0*aj2(i)-ak(i)*ak(i)
   40 scle(i)=.5*(1.0+sign(1.*unit,ak2(i)))
      fac1=1./(1.5*g+qh)
      fac2=1.5*g
      fac3=(1.-qb)*qh
      do 50 i=lft,llt
   50 aj1(i)=sqrt(3.0*abs(aj2(i)))+1.0-scle(i)
      do 60 i=lft,llt
      depi(i)=scle(i)*fac1*(aj1(i)-ak(i))
      ep(i)=ep(i)+depi(i)
      deps(i)=scle(i)*fac2*depi(i)/aj1(i)
   60 depn(i)=scle(i)*fac3*depi(i)/aj1(i)
      do 70 i=lft,llt
      sig1(i)=sig1(i)-deps(i)*q1(i)
      sig2(i)=sig2(i)-deps(i)*q2(i)
      sig3(i)=sig3(i)-deps(i)*q3(i)
      sig4(i)=sig4(i)-deps(i)*q4(i)
      sig5(i)=sig5(i)-deps(i)*q5(i)
      sig6(i)=sig6(i)-deps(i)*q6(i)
      epx1(i)=epx1(i)+depn(i)*q1(i)
      epx2(i)=epx2(i)+depn(i)*q2(i)
      epx4(i)=epx4(i)+depn(i)*q4(i)
      epx5(i)=epx5(i)+depn(i)*q5(i)
      epx6(i)=epx6(i)+depn(i)*q6(i)
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i))*dt1+einc(i)
   70 continue
c
      return
      end
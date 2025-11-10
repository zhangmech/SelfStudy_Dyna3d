      subroutine f3dm18 (cm,bqs)
c     implicit double precision (a-h,o-z)                                    dp
c
c     power law isotropic elastic plastic material
c
      common/bk02/iburn,dt1,dt2,isdo
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux11/po(128),
     1 da1(128),da2(128),da3(128),deps(128),ak2(128),
     2 aj2(128),depn(128),scle(128),depi(128),
     3 t1(128),t2(128),t3(128),t4(128),t5(128),t6(128),ak(128)
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),epx(128),
     3 epx1(128),epx2(128),epx4(128),epx5(128),epx6(128)
      common/aux18/dd(128),def(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux35/rhoa(128),cb(128),davg(128),p(128)
      common/aux36/lft,llt
      common/aux41/qq1(128),cbb(128),aj1(128)
      common/double/iprec,ncpw,unit
      dimension cm(*),bqs(*)
      data third /-.333333333333333/
      data iter /20/
c
      mx =48*(mxt(lft)-1)
      ym=cm(mx+1)
      pr=cm(mx+2)
      qk=cm(mx+3)
      qm=cm(mx+4)
      q1=ym*pr/((1.0+pr)*(1.0-2.0*pr))
      g=ym/(1.+pr)
      ss=q1+g
      blk=-dt1*ym/(1.-2.*pr)
      epi=(ym/qk)**(1./(qm-1.0))
      qmqk=qm*qk
      qm1=qm-1.
      gdt=dt1*g
      gd2=.5*gdt
c
      do 10 i=lft,llt
      cb(i) =ss
      davg(i)=third*(d1(i)+d2(i)+d3(i))
   10 p(i)=blk*davg(i)
      do 20 i=lft,llt
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i)+dd(i)*bqs(i))*dt1
      da1(i)=sig1(i)+p(i)+gdt*(d1(i)+davg(i))
      da2(i)=sig2(i)+p(i)+gdt*(d2(i)+davg(i))
      da3(i)=sig3(i)+p(i)+gdt*(d3(i)+davg(i))
      t4(i) =sig4(i)+gd2*d4(i)
      t5(i) =sig5(i)+gd2*d5(i)
   20 t6(i) =sig6(i)+gd2*d6(i)
      do 30 i=lft,llt
   30 ak(i)=qk*(epi+epx(i))**qm
      do 40 i=lft,llt
      p(i)=third*(da1(i)+da2(i)+da3(i))
      t1(i)=p(i)+da1(i)
      t2(i)=p(i)+da2(i)
   40 t3(i)=p(i)+da3(i)
      do 50 i=lft,llt
      aj2(i)=1.5*(t1(i)**2+t2(i)**2+t3(i)**2)
     &      +3.*(t4(i)*t4(i)+t5(i)*t5(i)+t6(i)*t6(i))
   50 ak2(i)=aj2(i)-ak(i)*ak(i)
      do 60 i=lft,llt
   60 scle(i)=.50+sign(.5*unit,ak2(i))
      fac1=1.5*g
      do 70 i=lft,llt
   70 aj1(i)=sqrt(aj2(i))+1.-scle(i)
      do 90 i=lft,llt
      if (scle(i).eq.0) go to 90
      epix=epi+epx(i)
      depi(i)=(aj1(i)-qk*epix**qm)/(fac1+qmqk*epix**qm1)
      depsav=depi(i)
      do 80 ite=1,iter
      funct=fac1*depi(i)+qk*(epix+depi(i))**qm-aj1(i)
      fntpr=fac1+qmqk*(epix+depi(i))**qm1
      deldp=-funct/fntpr
      depi(i)=depi(i)+deldp
      if (abs(deldp)/depi(i).lt.000.000010) go to 90
   80 continue
      depi(i)=depsav
   90 continue
      do 100 i=lft,llt
      epx(i)=epx(i)+scle(i)*depi(i)
      ak(i)=qk*(epi+epx(i))**qm
      deps(i)=scle(i)*(1.0-ak(i)/aj1(i))
  100 continue
      do 110 i=lft,llt
      sig1(i)=da1(i)-deps(i)*t1(i)
      sig2(i)=da2(i)-deps(i)*t2(i)
      sig3(i)=da3(i)-deps(i)*t3(i)
      sig4(i)= t4(i)-deps(i)*t4(i)
      sig5(i)= t5(i)-deps(i)*t5(i)
      sig6(i)= t6(i)-deps(i)*t6(i)
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i))*dt1+einc(i)
  110 continue
      return
      end
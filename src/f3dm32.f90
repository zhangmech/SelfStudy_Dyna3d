      subroutine f3dm32 (cm,bqs)
c     implicit double precision (a-h,o-z)                                    dp
c
c.... vectorized ramberg-osgood material
c
      parameter(tol=1.0e-3,maxit=100)
      common/bk02/iburn,dt1,dt2,isdo
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux11/po(128),
     1 tem(128),de(128,6),t(128,6)
      common/aux14/
     &sig1(128),sig2(128),sig3(128),sig4(128),sig5(128),sig6(128),
     &ei(128,6),gamma0(128,6),tau0(128,6)
      common/aux18/dd(128),def(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux35/rhoa(128),cxxa(128),g(128),ee(128)
      common/aux36/lft,llt
      dimension cm(*),bqs(*),sig(128,6)
      dimension s(128,6),pres(128),epsvol(128),ein(128,6),
     1 c1(128),c3(128),c5(128),f(128),fp(128),idone(128)
      equivalence (sig,sig1)
c
      data       third/0.33333333333333/
c
      mx=48*(mxt(lft)-1)
      gammay=cm(mx+1)/2.
      tauy=cm(mx+6)
      alfa=cm(mx+11)
      rexp=cm(mx+16)
      bulk=cm(mx+21)
      qg=0.5*tauy/gammay
c
      do 110 i=lft,llt
      pres(i)=(sig1(i)+sig2(i)+sig3(i))/3.
      epsvol(i)=(d1(i)+d2(i)+d3(i))*third
  110 continue
      do 120 i=lft,llt
      de(i,1)=d1(i)-epsvol(i)
      de(i,2)=d2(i)-epsvol(i)
      de(i,3)=d3(i)-epsvol(i)
      de(i,4)=.5*d4(i)
      de(i,5)=.5*d5(i)
      de(i,6)=.5*d6(i)
      s(i,1)=sig1(i)-pres(i)
      s(i,2)=sig2(i)-pres(i)
      s(i,3)=sig3(i)-pres(i)
      s(i,4)=sig4(i)
      s(i,5)=sig5(i)
      s(i,6)=sig6(i)
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i)+dd(i)*bqs(i))*dt1
  120 continue
      do 170 j=1,6
      do 160 i=lft,llt
      ein(i,j)=ei(i,j)
      ei(i,j)=ei(i,j)+de(i,j)*dt1
  160 continue
  170 continue
      do 300 n=1,6
      do 410 i=lft,llt
      idone(i)=1
      if (de(i,n).eq.0.0) idone(i)=0
  410 continue
      do 420 i=lft,llt
      if( (tau0(i,n).eq.0.).and.(gamma0(i,n).eq.0.).and.
     1 ((ein(i,n)-gamma0(i,n))*de(i,n)).ge.0.0 .and. ei(i,n).ge.0) then
      c1(i)=1.0
      c3(i)=1.0
      c5(i)=1.0
      endif
  420 continue
      do 430 i=lft,llt
      if( (tau0(i,n).eq.0.).and.(gamma0(i,n).eq.0.).and.
     1 ((ein(i,n)-gamma0(i,n))*de(i,n)).ge.0.0 .and. ei(i,n).lt.0) then
      c1(i)=1.0
      c3(i)=-1.0
      c5(i)=-1.0
      endif
  430 continue
      do 440 i=lft,llt
      if ((ein(i,n)-gamma0(i,n))*de(i,n) .lt. 0.) then
      gamma0(i,n)=ein(i,n)
      tau0(i,n)=s(i,n)
      endif
  440 continue
      do 450 i=lft,llt
      if (((ei(i,n)-gamma0(i,n)).gt.0.).and.(tau0(i,n).ne.0.0)
     1     .and.(gamma0(i,n).ne.0.0)) then
      c1(i)=2.0
      c3(i)=1.0
      c5(i)=2.0
      endif
  450 continue
      do 460 i=lft,llt
      if (((ei(i,n)-gamma0(i,n)).lt.0.).and.(tau0(i,n).ne.0.0)
     1     .and.(gamma0(i,n).ne.0.0)) then
      c1(i)=2.0
      c3(i)=-1.0
      c5(i)=-2.0
      endif
  460 continue
      iter=0
  500 continue
      iter=iter+1
c
      do 470 i=lft,llt
      f(i)=-(ei(i,n)-gamma0(i,n))/(c1(i)*gammay)
     1     +(s(i,n)-tau0(i,n))/(c1(i)*tauy)
     2     +c3(i)*alfa*( (s(i,n)-tau0(i,n))/(c5(i)*tauy) )**rexp
      fp(i)=1./(c1(i)*tauy) +rexp*c3(i)*alfa/(c5(i)*tauy)
     1     *( (s(i,n)-tau0(i,n))/(c5(i)*tauy))**(rexp-1.)
      s(i,n)=s(i,n)-f(i)/fp(i)
      if ( abs(f(i)).lt.tol ) idone(i)=0
  470 continue
      ifin=0
      do 480 i=lft,llt
      ifin=ifin+idone(i)
  480 continue
      if ((ifin.ne.0).and.(iter.lt.maxit)) then
      go to 500
      elseif(iter.ge.maxit) then
      write(13,9900) ifin,maxit
      write(59,9900) ifin,maxit
 9900 format(//5x,'error in f3dm32,',i8,' points not converged',
     1        /5x,'in',i8,' iterations')
      endif
  300 continue
c
      do 140 i=lft,llt
      pres(i) = pres(i) + 3.*bulk*epsvol(i)*dt1
  140 continue
c
      tcor=(s(i,1)+s(i,2)+s(i,3))/3.
      s(i,1)=s(i,1)-tcor
      s(i,2)=s(i,2)-tcor
      s(i,3)=s(i,3)-tcor
  145 continue
      do 150 i=lft,llt
      sig1(i)=s(i,1) + pres(i)
      sig2(i)=s(i,2) + pres(i)
      sig3(i)=s(i,3) + pres(i)
      sig4(i)=s(i,4)
      sig5(i)=s(i,5)
      sig6(i)=s(i,6)
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i))*dt1+einc(i)
      cxxa(i)=(bulk+4./3.*qg)*def(i)
  150 continue
c
      return
      end
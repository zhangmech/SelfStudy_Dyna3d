      subroutine f3dm12 (cm,bqs,ifail)
c     implicit double precision (a-h,o-z)                                    dp
c
c     elastic - plastic material with isotropic hardening
c
      common/bk02/iburn,dt1,dt2,isdo
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzz(128),wyy(128),wxx(128),einc(128)
      common/aux11/pold(128),
     1 pnew(128),cc(128),scale(128),aj2(128),ak(128),davg(128)
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),epx1(128)
      common/aux18/dd(128),df(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux35/rhoa(128),cxxa(128),sj2(128)
      common/aux36/lft,llt
      common/mat12/g0,qs,qh,ee,xjnk1,xjnk2,bk
      common/double/iprec,ncpw,unit
      dimension cm(*),bqs(*),cmat(7)
      equivalence (g0,cmat)
      data zero/0.0/
c
c     set material constant arrays
c
      mx=48*(mxt(lft)-1)
      do 10 i=1,7
   10 cmat(i)=cm(mx+i)
      g=dt1*g0
      g2=2.0*g
c
c     update elastic stresses
c
      do 20 i=lft,llt
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i)+dd(i)*bqs(i))*dt1
      davg(i)=dd(i)*.33333333333333
      sig1(i)=pold(i)+sig1(i)+g2*(d1(i)+davg(i))
      sig2(i)=pold(i)+sig2(i)+g2*(d2(i)+davg(i))
      sig3(i)=pold(i)+sig3(i)+g2*(d3(i)+davg(i))
      sig4(i)=sig4(i)+g*d4(i)
      sig5(i)=sig5(i)+g*d5(i)
      sig6(i)=sig6(i)+g*d6(i)
   20 continue
c
      bkdt=dt1*bk
      do 30 i=lft,llt
      ak(i)=qh*epx1(i)+qs
      pnew(i)=pold(i)+bkdt*dd(i)
   30 cxxa(i)=ee*df(i)
c
      do 40 i=lft,llt
      aj2(i)=.50*(sig1(i)**2+sig2(i)**2+sig3(i)**2)+sig4(i)**2+sig5(i)**
     1 2+sig6(i)**2
      sj2(i)=sqrt(3.*aj2(i))
   40 scale(i)=ak(i)-sj2(i)
      do 50 i=lft,llt
      sj2(i)=  max(1.e-30*unit,sj2(i))
   50 cc(i)=sign(1.*unit,scale(i))
      do 60 i=lft,llt
   60 scale(i)=(1.-cc(i))*.5*ak(i)/sj2(i)+  max(zero,cc(i))
      check=0.
      do 70 i=lft,llt
   70 check=check+scale(i)
      chk=1.+llt-lft-.000001
      if (check.gt.chk) go to 90
      g3qh=1./(3.*g0+qh)
      do 80 i=lft,llt
      sig1(i)=scale(i)*sig1(i)
      sig2(i)=scale(i)*sig2(i)
      sig3(i)=scale(i)*sig3(i)
      sig4(i)=scale(i)*sig4(i)
      sig5(i)=scale(i)*sig5(i)
      sig6(i)=scale(i)*sig6(i)
   80 epx1(i)=epx1(i)+(1.-scale(i))*sj2(i)*g3qh
   90 if (ifail.eq.1) return
      do 100 i=lft,llt
      sig1(i)=sig1(i)-pnew(i)
      sig2(i)=sig2(i)-pnew(i)
      sig3(i)=sig3(i)-pnew(i)
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i))*dt1+einc(i)
  100 continue
c
      return
      end
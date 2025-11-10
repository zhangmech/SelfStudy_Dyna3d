      subroutine f3dm6 (cm,bqs)
c     implicit double precision (a-h,o-z)                                    dp
c
c.... combined routine  2-14-90
c
c     viscoelastic behavior
c
c            cm(1)=bulk modulus,qk
c            cm(2)=short time shear modulus,qs
c            cm(3)=long time shear modulus,ql
c            cm(4)=decay constant,qb
c
c     l.r.herrmann and f.e.peterson, a numerical procedure for
c     viscoelastic stress analysis,proccmdings of the seventh i.c.r.p.g.
c     mechanical behavior working group mcmting,c.p.i.a.publication
c     no.177,(october 1968).
c
      common/bk02/iburn,dt1,dt2,isdo
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux11/po(128),
     1 tem(128),de(128,6),t(128,6)
      common/aux14/
     &sig1(128),sig2(128),sig3(128),sig4(128),sig5(128),sig6(128),
     &ei(128,6)
      common/aux18/dd(128),def(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux35/rhoa(128),cxxa(128),g(128),ee(128)
      common/aux36/lft,llt
      dimension cm(*),bqs(*),sig(128,6)
      dimension s1(128),s2(128),s3(128),s4(128),s5(128),s6(128),
     1 pres(128),epsvol(128)
      equivalence (sig,sig1)
c
      data       third/0.33333333333333/
c
      mx=48*(mxt(lft)-1)
      ityp=cm(mx+21)
      if (ityp.eq.0) then
c
c.... dyna3d viscoelastic model
c
      qk=cm(mx+1)
      qs=cm(mx+6)
      ql=cm(mx+11)
      qb=cm(mx+16)
      qd=qs-ql
      q1=exp(-qb*dt1)
      q2=(1.0-q1)/qb
      q3=2.*ql*dt1
      q4=(3.*qk-2.*ql)*dt1
      q5=qk+1.34*qs
      q6=ql*dt1
c
      do 10 i=lft,llt
   10 tem(i)=(d1(i)+d2(i)+d3(i))*third
c
      do 20 i=lft,llt
      de(i,1)=d1(i)-tem(i)
      de(i,2)=d2(i)-tem(i)
      de(i,3)=d3(i)-tem(i)
      de(i,4)=.5*d4(i)
      de(i,5)=.5*d5(i)
      de(i,6)=.5*d6(i)
      tem(i)=q4*tem(i)
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i)+dd(i)*bqs(i))*dt1
   20 continue
c
      do 30 j=1,6
      do 30 i=lft,llt
      t(i,j)=ei(i,j)
   30 ei(i,j)=q1*ei(i,j)+q2*de(i,j)
c
c     update stress
c
      do 50 i=lft,llt
      sig1(i)=sig1(i)+tem(i)+q3*d1(i)
      sig2(i)=sig2(i)+tem(i)+q3*d2(i)
      sig3(i)=sig3(i)+tem(i)+q3*d3(i)
      sig4(i)=sig4(i)+q6*d4(i)
      sig5(i)=sig5(i)+q6*d5(i)
      sig6(i)=sig6(i)+q6*d6(i)
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i))*dt1+einc(i)
      cxxa(i)=q5*def(i)
   50 continue
c
      qd=2.*qd
      do 60 j=1,6
      do 60 i=lft,llt
      sig(i,j)=sig(i,j)+qd*(ei(i,j)-t(i,j))
   60 continue
c
      return
      else
c
c
c.... kelvin-voigt 3 element viscoelastic model
c          robert whirley and bruce engelmann
c                 january, 1990
c
      qk=cm(mx+1)
      qg=cm(mx+6)
      qr=cm(mx+11)
      qtau=cm(mx+16)
      do 110 i=lft,llt
      pres(i)=(sig1(i)+sig2(i)+sig3(i))/3.
      epsvol(i)=(d1(i)+d2(i)+d3(i))*third
  110 continue
      do 120 i=lft,llt
      de(i,1)=d1(i)-epsvol(i)
      de(i,2)=d2(i)-epsvol(i)
      de(i,3)=d3(i)-epsvol(i)
      de(i,4)=d4(i)
      de(i,5)=d5(i)
      de(i,6)=d6(i)
      s1(i)=sig1(i)-pres(i)
      s2(i)=sig2(i)-pres(i)
      s3(i)=sig3(i)-pres(i)
      s4(i)=sig4(i)
      s5(i)=sig5(i)
      s6(i)=sig6(i)
c
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i)+dd(i)*bqs(i))*dt1
  120 continue
      c1n=2.*qg
      c1s=qg
      c2n=2.*qr
      c2s=qr
      fac1=exp(-1./qtau*dt1)
      do 130 i=lft,llt
      s1(i) = (s1(i)-qtau*de(i,1)*(c1n-c2n) - c2n*ei(i,1))*fac1
     1 + qtau*de(i,1)*(c1n-c2n) + c2n*(ei(i,1) + de(i,1)*dt1)
      s2(i) = (s2(i)-qtau*de(i,2)*(c1n-c2n) - c2n*ei(i,2))*fac1
     1 + qtau*de(i,2)*(c1n-c2n) + c2n*(ei(i,2) + de(i,2)*dt1)
      s3(i) = (s3(i)-qtau*de(i,3)*(c1n-c2n) - c2n*ei(i,3))*fac1
     1 + qtau*de(i,3)*(c1n-c2n) + c2n*(ei(i,3) + de(i,3)*dt1)
c
      s4(i) = (s4(i)-qtau*de(i,4)*(c1s-c2s) - c2s*ei(i,4))*fac1
     1 + qtau*de(i,4)*(c1s-c2s) + c2s*(ei(i,4) + de(i,4)*dt1)
      s5(i) = (s5(i)-qtau*de(i,5)*(c1s-c2s) - c2s*ei(i,5))*fac1
     1 + qtau*de(i,5)*(c1s-c2s) + c2s*(ei(i,5) + de(i,5)*dt1)
      s6(i) = (s6(i)-qtau*de(i,6)*(c1s-c2s) - c2s*ei(i,6))*fac1
     1 + qtau*de(i,6)*(c1s-c2s) + c2s*(ei(i,6) + de(i,6)*dt1)
c
  130 continue
c
      do 140 i=lft,llt
      pres(i) = pres(i) + 3.*qk*epsvol(i)*dt1
  140 continue
c
      tcor=(s1(i)+s2(i)+s3(i))/3.
      s1(i)=s1(i)-tcor
      s2(i)=s2(i)-tcor
      s3(i)=s3(i)-tcor
  145 continue
      do 150 i=lft,llt
      sig1(i)=s1(i) + pres(i)
      sig2(i)=s2(i) + pres(i)
      sig3(i)=s3(i) + pres(i)
      sig4(i)=s4(i)
      sig5(i)=s5(i)
      sig6(i)=s6(i)
c
      einc(i)=(d1(i)*sig1(i)+d2(i)*sig2(i)+d3(i)*sig3(i)+d4(i)*sig4(i)
     1        +d5(i)*sig5(i)+d6(i)*sig6(i))*dt1+einc(i)
      cxxa(i)=(qk+4./3.*qg)*def(i)
  150 continue
      do 170 j=1,6
      do 160 i=lft,llt
      ei(i,j)=ei(i,j)+de(i,j)*dt1
  160 continue
  170 continue
c
      return
      endif
      end
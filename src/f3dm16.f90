      subroutine f3dm16(cm,npc,plc,eosp,mte,nes,ibq,ener,fval)
c     implicit double precision (a-h,o-z)                                    dp
c
c                  p s e u d o   t e n s o r
c        c o n c r e t e / g e o l o g i c a l   m o d e l
c
      common/bk02/iburn,dt1,dt2
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzzdt(128),wyydt(128),wxxdt(128)
      common/aux9/vlrho(128),volnew(128)
      common/aux11/po(128)
      common/aux14/
     1 sign1(128),sign2(128),sign3(128),sign4(128),
     2 sign5(128),sign6(128),
     3 epx1(128),epx2(128),epx3(128),epx4(128),epx5(128),epx6(128),
     4 dmg(128),vsm(128),d1d(128),d2d(128),d3d(128)
      common/aux15/qp(128),specen(128),dvol(128),volold(128)
      common/aux18/dd(128),def(128)
      common/aux19/sp,bfac(128),dr1v(128),dr2v(128),w1
      common/aux20/aj2(128),sj2(128),scale(128),dscal(128),cc(128),
     1 p(128),pold(128),davg(128),strt(128),speceo(128),ak(128),
     2 akt(128),ywh(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux35/rhoa(128),cb(128)
      common/aux36/lft,llt
      common/aux40/defm(128),defln(128),bulk(128),factor(128),cep(128),
     1 pres(128),puld(128),pnew(128),tec(128),fc(128),fc1(128),fc2(128)
      common/aux43/xm(128)
      common/eosd/pc(128),shrm(128)
      common/sorter/nnc,lczc,
     & ns11,ns12,ns13,ns14,ns15,ns16,ns17,
     & nh11,nh12,nh13,nh14,nh15,nh16,nh17,
     & nt11,nt12,nt13,nt14,nt15,nt16,nt17,
     & nb11,nb12,nb13,nb14,nb15,nb16,nb17
      common /   / a(1)
c
      dimension  cm(*),npc(*),plc(*),eosp(*),ener(*),fval(*)
      logical ppyf
      parameter (third=1./3.)
c
c     parameter giving fracture relaxation time (1/nsteps)
      parameter (frf=1./20.)
      parameter (frf1=2.*frf)
      parameter (frf2=frf*frf)
c
c     zero tolerance
      parameter (zot=1.e-20)
      data zero,one/0.0,1.0/
c
      sp=0.0
c.... obtain material constants
      mx=48*(mxt(lft)-1)
      gm=cm(mx+1)
      sfi=1./cm(mx+2)
      a0=cm(mx+3)
      a1=cm(mx+4)
      a2=cm(mx+5)
      b1=cm(mx+6)
      a0f=cm(mx+7)
      a1f=cm(mx+8)
      npt=cm(mx+16)
      ppyf=a0.ne.0. .or. a1.ne.0.
      if(ppyf) then
           pmin=-a0*a1/(1.+a0*a2)
      endif
      pminf=  max(-a0f*a1f/(1.+a0f*a2),-third*cm(mx+2))
      k1=cm(mx+14)
      if(k1.ne.0) then
           im=npc(k1)
           nm=(npc(k1+1)-im)/2
      endif
      fr=cm(mx+9)
      if(fr.ne.0.) then
           bkr=cm(mx+10)
           gr=cm(mx+11)
           qs=cm(mx+12)
           qh=cm(mx+13)
           k2=cm(mx+15)
           if(k2.ne.0) then
                ir=npc(k2)
                nr=(npc(k2+1)-ir)/2
           endif
      endif
c.... get current values for elastic moduli of principal material
      do 10 i=lft,llt
      pc(i)=  min(pminf,-third*epx5(i))
      shrm(i)=dim(zero,gm)
   10 continue
      call sueos(eosp,mte,nes)
      if(0..lt.gm) then
c.... constant poisson's ratio model
           do 20 i=lft,llt
           shrm(i)=bulk(i)*((1.5-3.*gm)/(1.+gm))
   20      continue
      endif
c.... calculate strain rate and volume change
      do 30 i=lft,llt
      davg(i)=-third*(d1(i)+d2(i)+d3(i))
      d1d(i)=d1(i)+davg(i)
      d2d(i)=d2(i)+davg(i)
      d3d(i)=d3(i)+davg(i)
      dvol(i)=.5*(volnew(i)-epx4(i))
   30 continue
      if(k1.ne.0 .or. k2.ne.0) then
           do 40 i=lft,llt
           strt(i)=2.*(d1d(i)**2+d2d(i)**2+d3d(i)**2
     1            +.5*(d4(i)**2+d5(i)**2+d6(i)**2))/3.
           strt(i)=sqrt(strt(i))
   40      continue
      endif
c.... calculate new pressure in principal material
      do 50 i=lft,llt
      sign1(i)=sign1(i)+po(i)
      sign2(i)=sign2(i)+po(i)
      sign3(i)=sign3(i)+po(i)
      speceo(i)=epx2(i)
      epx2(i)=0.
   50 continue
      call eqos(fval,ener,mte,nes)
      do 60 i=lft,llt
      sign1(i)=sign1(i)+pnew(i)
      sign2(i)=sign2(i)+pnew(i)
      sign3(i)=sign3(i)+pnew(i)
      p(i)=pnew(i)
   60 continue
      cinen=ener(mxt(lft))
      if(fr.ne.0.) then
c.... add partial pressure due to reinforcement and update energy
           if(nes.eq.9) then
                do 64 i=lft,llt
                defln(i)=defm(i)
   64           continue
           elseif(nes.eq.11) then
                do 66 i=lft,llt
                defln(i)=log(def(i))
   66           continue
           endif
           do 70 i=lft,llt
           ywh(i)=fr*(-bkr*defln(i)-p(i))
           pnew(i)=ywh(i)+p(i)
           ywh(i)=ywh(i)*dvol(i)
           epx2(i)=epx2(i)-ywh(i)
   70      continue
           do 80 i=lft,llt
           cinen=cinen-ywh(i)
   80      continue
c.... calculate scaling factor for load sharing
           er=bkr*gr/(3.*bkr+gr)
           do 90 i=lft,llt
           cc(i)=(3.*bulk(i)+shrm(i))/(bulk(i)*shrm(i))
           cc(i)=1./(fr*(er*cc(i)-1.)+1.)
   90      continue
c.... calculate effective bulk modulus and shear modulus
           do 100 i=lft,llt
           bulk(i)=bulk(i)+fr*(bkr-bulk(i))
           shrm(i)=shrm(i)+fr*(gr-shrm(i))
  100      continue
      endif
c.... calculate elastic update to stress deviator
      do 110 i=lft,llt
      sign1(i)=sign1(i)+2.*dt1*shrm(i)*d1d(i)
      sign2(i)=sign2(i)+2.*dt1*shrm(i)*d2d(i)
      sign3(i)=sign3(i)+2.*dt1*shrm(i)*d3d(i)
      sign4(i)=sign4(i)+dt1*shrm(i)*d4(i)
      sign5(i)=sign5(i)+dt1*shrm(i)*d5(i)
      sign6(i)=sign6(i)+dt1*shrm(i)*d6(i)
  110 continue
c.... compute maximum principal stress
      do 112 i=lft,llt
      aj2(i)=.5*(sign1(i)**2+sign2(i)**2+sign3(i)**2)
     1+sign4(i)**2+sign5(i)**2+sign6(i)**2
      sj2(i)=sign1(i)*sign5(i)**2+sign2(i)*sign6(i)**2
     1+sign3(i)*sign4(i)**2-sign1(i)*sign2(i)*sign3(i)
     2-2.*sign4(i)*sign5(i)*sign6(i)
  112 continue
      seps=zot*bulk(lft)
      do 114 i=lft,llt
      akt(i)=2.*sqrt(third*aj2(i))
      sj2(i)=sj2(i)+sign(seps,sj2(i))
      ywh(i)=  min(abs(sj2(i))/(third*aj2(i)*akt(i)+seps),one)
  114 continue
      do 116 i=lft,llt
      ywh(i)=third*acos(sign(ywh(i),-sj2(i)))
      sj2(i)=akt(i)*cos(ywh(i))-pnew(i)
  116 continue
c.... scale max. prin. stress to account for load sharing
      if(fr.ne.0.) then
           do 118 i=lft,llt
           sj2(i)=cc(i)*sj2(i)
  118      continue
      endif
c.... calculate minimum yield stress in principal material
      do 120 i=lft,llt
      fc1(i)=  max(p(i),pminf)
      fc1(i)=a0f+fc1(i)/(a1f+a2*fc1(i))
      akt(i)=0.
  120 continue
c.... calculate yield stress (ak = sigy, akt = dak/depx1)
      if(ppyf) then
c.... yield stress is given as an analytic function of pressure
           do 130 i=lft,llt
      ak(i)=  max(p(i),pmin)
           ak(i)=a0+ak(i)/(a1+a2*ak(i))
  130      continue
           if(npt.gt.0) then
c.... adjust yield stress for damage effects
                call yields(npt,cm(mx+17),cm(mx+33),dmg,fc,akt,lft,llt)
                if(b1.ne.0.) then
                     do 135 i=lft,llt
                     dscal(i)=  max(1.+sfi*p(i),zot)
                     dscal(i)=dscal(i)**(-b1)
                     akt(i)=dscal(i)*akt(i)
  135                continue
                endif
                do 140 i=lft,llt
                ak(i)=ak(i)-fc1(i)
                akt(i)=ak(i)*akt(i)
                ak(i)=fc(i)*ak(i)+fc1(i)
  140           continue
           endif
      else
c.... yield stress is given as a tabular function of pressure
           call yields(npt,cm(mx+17),cm(mx+33),p,ak,cc,lft,llt)
      endif
c.... adjust yield stress and tensile cutoff for rate effects
      if(k1.ne.0) then
           call srscal(nm,plc(im),strt,ywh,lft,llt)
           do 150 i=lft,llt
           ak(i)=ywh(i)*ak(i)
           akt(i)=ywh(i)*akt(i)
           fc1(i)=ywh(i)*fc1(i)
           sj2(i)=sj2(i)/ywh(i)
  150      continue
      endif
c.... adjust yield stress for tensile state in failed material
      do 160 i=lft,llt
      if(epx5(i).lt.sj2(i)) then
           epx6(i)=dim(epx6(i),frf1*sqrt(1.-epx6(i))+frf2)
           epx5(i)=epx6(i)*epx5(i)
           ak(i)=epx6(i)*ak(i)+(1.-epx6(i))*  min(ak(i),fc1(i))
           akt(i)=epx6(i)*akt(i)
      endif
  160 continue
c.... add contribution to yield stress from reinforcement
      if(fr.ne.0.) then
           if(k2.ne.0) then
                call srscal(nr,plc(ir),strt,ywh,lft,llt)
                do 180 i=lft,llt
                ywh(i)=qs*ywh(i)
  180           continue
           else
                do 190 i=lft,llt
                ywh(i)=qs
  190           continue
           endif
           do 200 i=lft,llt
           ak(i)=ak(i)+fr*((ywh(i)+qh*epx1(i))-ak(i))
           akt(i)=akt(i)+fr*(qh-akt(i))
  200      continue
      endif
c.... calculate second invariant of the stress deviator
      do 210 i=lft,llt
      sj2(i)=sqrt(3.*aj2(i))
  210 continue
c.... calculate increment in effective plastic strain & new yield stress
      do 220 i=lft,llt
      scale(i)=third/shrm(i)
      cc(i)=dim(sj2(i),ak(i))/(zot+dim(one,-scale(i)*akt(i)))
      cc(i)=scale(i)*  min(sj2(i),cc(i))
      ak(i)=  max(ak(i)+akt(i)*cc(i),zero)
  220 continue
c.... calculate factor to scale stresses back to yield surface
      do 230 i=lft,llt
      scale(i)=(ak(i)+seps)/(  max(ak(i),sj2(i))+seps)
  230 continue
c.... scale back stress and increment plastic strain
      do 240 i=lft,llt
      sign1(i)=scale(i)*sign1(i)
      sign2(i)=scale(i)*sign2(i)
      sign3(i)=scale(i)*sign3(i)
      sign4(i)=scale(i)*sign4(i)
      sign5(i)=scale(i)*sign5(i)
      sign6(i)=scale(i)*sign6(i)
      epx1(i)=epx1(i)+cc(i)
  240 continue
c.... update damage accumulation
      if(b1.ne.0.) then
           do 250 i=lft,llt
           cc(i)=dscal(i)*cc(i)
  250      continue
      endif
      do 260 i=lft,llt
      dmg(i)=dmg(i)+cc(i)
  260 continue
c.... update bulk viscosity, time step size, internal energy
      do 300 i=lft,llt
      ywh(i)=epx2(i)
      epx2(i)=speceo(i)
      cb(i)=1.33*shrm(i)+bulk(i)
  300 continue
      call bulkq(ibq,a(nh17))
      call hieupd
      do 310 i=lft,llt
      cinen=cinen+epx2(i)
  310 continue
      ener(mxt(lft))=cinen
      do 320 i=lft,llt
      epx2(i)=epx2(i)+ywh(i)
  320 continue
c.... update stress components
      do 330 i=lft,llt
      sign1(i)=sign1(i)-pnew(i)
      sign2(i)=sign2(i)-pnew(i)
      sign3(i)=sign3(i)-pnew(i)
  330 continue
c
c.... fini
      return
c
      end
      subroutine m3dtrn
c     implicit double precision (a-h,o-z)                                    dp
c
c     compute hat quantities, b matrix (eq. 4.3), and strain
c     components outside thru thickness integration loop (eq. 3.9)
c
      common/bk02/iburn,dt1,dt2,isdo
      common/aux5/
     1b1vx(128),b1vy(128),b1vz(128),b2vx(128),b2vy(128),b2vz(128),
     2b1tx(128),b1ty(128),b2tx(128),b2ty(128),bxyv(128),bxyt(128),
     3epyz(128),epzx(128)
      common/aux7/
     1 vx1(128),vx2(128),vx3(128),vx4(128),
     2 vx5(128),vx6(128),vx7(128),vx8(128),
     3 vy1(128),vy2(128),vy3(128),vy4(128),
     4 vy5(128),vy6(128),vy7(128),vy8(128),
     5 vz1(128),vz2(128),vz3(128),vz4(128),
     6 vz5(128),vz6(128),vz7(128),vz8(128)
      common/aux10/area(128),
     1 px1(128),px2(128),px3(128),px4(128),
     & px5(128),px6(128),px7(128),px8(128),
     2 py1(128),py2(128),py3(128),py4(128),
     & py5(128),py6(128),py7(128),py8(128),
     3 pz1(128),pz2(128),pz3(128),pz4(128),
     & pz5(128),pz6(128),pz7(128),pz8(128),
     4 dx1(128),dx2(128),dx3(128),dx4(128),
     5 dx5(128),dx6(128),dx7(128),dx8(128),
     6 dy1(128),dy2(128),dy3(128),dy4(128),
     7 dy5(128),dy6(128),dy7(128),dy8(128),
     8 dz1(128),dz2(128),dz3(128),dz4(128),
     9 dz5(128),dz6(128),dz7(128),dz8(128)
      common/aux11/
     &gm11(128),gm12(128),gm13(128),gm21(128),gm22(128),gm23(128),
     &gm31(128),gm32(128),gm33(128),px1a(128),py1a(128),px2a(128),
     &py2a(128),diag1(128),diag2(128)
      common/aux13/
     &zeta(128),thick(128),fga(128),fgb(128),fgc(128),
     &gl11(128),gl12(128),gl13(128),gl21(128),gl22(128),gl23(128),
     &gl31(128),gl32(128),gl33(128),
     &x1(128),y1(128),z1(128),x2(128),y2(128),z2(128),
     &x3(128),y3(128),z3(128),x4(128),y4(128),z4(128)
      common/aux12/
     1 wxx1(128),wxx2(128),wxx3(128),wxx4(128),
     2 wyy1(128),wyy2(128),wyy3(128),wyy4(128),
     3 wzz1(128),wzz2(128),wzz3(128),wzz4(128),
     4 a13(128),a23(128),a33(128)
      common/aux36/lft,llt
      common/aux40/
     &x31(128),y31(128),z31(128),x42(128),y42(128),z42(128),
     &x21(128),y21(128),z21(128),c1(128),c2(128),c3(128),xl(128),
     &x41(128),y41(128),z41(128)
      common/sound/sndspd,sndsp(128),diagm(128),sarea(128),dxl(128)
      common/sides/sidmn(128)
      common/double/iprec,ncpw,unit
c
      dimension vx13(128),vx24(128),vy13(128),vy24(128),
     1 vz13(128),vz24(128),wxx13(128),wxx24(128),wyy13(128),
     2 wyy24(128),sidem(128)
      equivalence (wxx1,vx13),(wxx2,vx24),(wxx3,vy13),(wxx4,vy24),
     1        (wyy1,wxx13),(wyy2,wxx24),(wyy3,wyy13),(wyy4,wyy24),
     2        (wzz1,vz13),(wzz2,vz24)
c
      do 10 i=lft,llt
      gm11(i)=dt1*gl11(i)
      gm21(i)=dt1*gl21(i)
      gm31(i)=dt1*gl31(i)
      gm12(i)=dt1*gl12(i)
      gm22(i)=dt1*gl22(i)
      gm32(i)=dt1*gl32(i)
      gm13(i)=dt1*gl13(i)
      gm23(i)=dt1*gl23(i)
      gm33(i)=dt1*gl33(i)
      vx1(i)=gm11(i)*dx1(i) +gm21(i)*dy1(i) +gm31(i)*dz1(i)
      vy1(i)=gm12(i)*dx1(i) +gm22(i)*dy1(i) +gm32(i)*dz1(i)
      vz1(i)=gm13(i)*dx1(i) +gm23(i)*dy1(i) +gm33(i)*dz1(i)
      vx2(i)=gm11(i)*dx2(i) +gm21(i)*dy2(i) +gm31(i)*dz2(i)
      vy2(i)=gm12(i)*dx2(i) +gm22(i)*dy2(i) +gm32(i)*dz2(i)
      vz2(i)=gm13(i)*dx2(i) +gm23(i)*dy2(i) +gm33(i)*dz2(i)
      vx3(i)=gm11(i)*dx3(i) +gm21(i)*dy3(i) +gm31(i)*dz3(i)
      vy3(i)=gm12(i)*dx3(i) +gm22(i)*dy3(i) +gm32(i)*dz3(i)
      vz3(i)=gm13(i)*dx3(i) +gm23(i)*dy3(i) +gm33(i)*dz3(i)
      vx4(i)=gm11(i)*dx4(i) +gm21(i)*dy4(i) +gm31(i)*dz4(i)
      vy4(i)=gm12(i)*dx4(i) +gm22(i)*dy4(i) +gm32(i)*dz4(i)
      vz4(i)=gm13(i)*dx4(i) +gm23(i)*dy4(i) +gm33(i)*dz4(i)
      x2(i) =gl11(i)*x21(i) +gl21(i)*y21(i) +gl31(i)*z21(i)
      y2(i) =gl12(i)*x21(i) +gl22(i)*y21(i) +gl32(i)*z21(i)
      x3(i) =gl11(i)*x31(i) +gl21(i)*y31(i) +gl31(i)*z31(i)
      y3(i) =gl12(i)*x31(i) +gl22(i)*y31(i) +gl32(i)*z31(i)
      x4(i) =gl11(i)*x41(i) +gl21(i)*y41(i) +gl31(i)*z41(i)
      y4(i) =gl12(i)*x41(i) +gl22(i)*y41(i) +gl32(i)*z41(i)
   10 continue
c
      do 40 i=lft,llt
      px1(i)  = .5*(y2(i)-y4(i))
      px2(i)  = .5* y3(i)
      py1(i)  =-.5*(x2(i)-x4(i))
      py2(i)  =-.5* x3(i)
      sarea(i)=2.0*(py2(i)*px1(i)-py1(i)*px2(i))
      diag1(i)=x3(i)**2+y3(i)**2
      diag2(i)=4.*(px1(i)*px1(i)+py1(i)*py1(i))
      diagm(i)=  max(diag1(i),diag2(i))
      side1   =x2(i)*x2(i)+y2(i)*y2(i)
      side2   =(x3(i)-x2(i))**2+(y3(i)-y2(i))**2
      side3   =(x4(i)-x3(i))**2+(y4(i)-y3(i))**2-1.e-14
      side4   =x4(i)*x4(i)+y4(i)*y4(i)
      sida3   =side4*(5.-sign(.5*unit,side3))+side3
      sidmn(i)=  min(side1,side2,sida3,side4)
      sidem(i)=  max(side1,side2,side3,side4)*
     1  (.625+sign(.375*unit,side3))
      fgb(i)  =sarea(i)*fgb(i)
      vx13(i) =vx1(i)-vx3(i)
      vx24(i) =vx2(i)-vx4(i)
      vy13(i) =vy1(i)-vy3(i)
      vy24(i) =vy2(i)-vy4(i)
      vz13(i) =vz1(i)-vz3(i)
      vz24(i) =vz2(i)-vz4(i)
      area(i)=1./(sarea(i)+1.e-20)
      px1a(i)=area(i)*px1(i)
      py1a(i)=area(i)*py1(i)
      px2a(i)=area(i)*px2(i)
      py2a(i)=area(i)*py2(i)
      b1vx(i)=px1a(i)*vx13(i) +px2a(i)*vx24(i)
      b1vy(i)=px1a(i)*vy13(i) +px2a(i)*vy24(i)
      b2vx(i)=py1a(i)*vx13(i) +py2a(i)*vx24(i)
      b2vy(i)=py1a(i)*vy13(i) +py2a(i)*vy24(i)
      bxyv(i)=b2vx(i)+b1vy(i)
   40 continue
c
      if (isdo.eq.0.or.isdo.eq.2) then
      do 60 i=lft,llt
   60 diagm(i)=  min(diagm(i),sidem(i))
      return
      else
      return
      endif
      end
      subroutine tshell
c     implicit double precision (a-h,o-z)                                    dp
      common/bk00/numnp,numpc,numlp,neq,ndof,nlcur,numcl,numvc,
     1  ndtpts,nelmd,nmmat,numelh,numelb,numels,numelt,numdp,
     2  grvity,idirgv,nodspc,nspcor
      common/bk05/
     1 nh01,nh02,nh03,nh04,nh05,nh06,nh07,nh08,nh09,nh10,
     2 nb01,nb02,nb03,nb04,nb05,nb06,nb07,nb08,nb09,nb10,
     3 ns01,ns02,ns03,ns04,ns05,ns06,ns07,ns08,ns09,ns10,
     4 nt01,nt02,nt03,nt04,nt05,nt06,nt07,nt08,nt09,nt10
      common/bk07/n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13,n14,n15,
     1 n16,n17,n18,n19,n20,n21,n22,n23,n24,n25,n26,n27,n28,n29,n30,n31,
     2 n32,n33,n34,n35,n36,n37,n38,n39,n40,n41,n42,n43,n44,n45,
     3 n46,n47,n48,n49,n50,n51,n52,n53,n54,n55,n56,n57,n58,n59,n60,n61,
     4 n62,n63,n64,n65,n66,n67,n68,n69,n70,n71,n72,n73,n74,n75,n76,n77,
     5 n78,n79,n80,locend,iname
      common/bk08/n4a,n4b,n4c,n4d,n4e,n4f,n4g,n4h,n7a,n7b,n7c,nusir,
     1 mpusr,mpubr
      common/bk13/lc0,lc1h,lc1b,lc1s,lc1t,lc2,lc3,lc4,lc5,lc6,lc7,lc9,
     1   lc10,lc11,lc12,lc13,lc14,lc15,lc16,lc17,lc18,lb0,lb1,lb2,
     2   lc7a,lc7b
      common/sorter/nnc,lczc,
     & ns11,ns12,ns13,ns14,ns15,ns16,ns17,
     & nh11,nh12,nh13,nh14,nh15,nh16,nh17,
     & nt11,nt12,nt13,nt14,nt15,nt16,nt17,
     & nb11,nb12,nb13,nb14,nb15,nb16,nb17
      common /   / a(1)
c
      lc0n=lc0+numelh
      npmx=(nt11-nt06)/numelt
      call thicks (a(n1),a(n2),a(n3),a(n4f),a(lc0n),a(lc10),a(lc9),
     1 a(lc11),a(n4a),a(n4b),a(n4c),a(n4c+nmmat),a(n4d),a(n4e),
     2 a(nt01),a(nt02),a(nt03),a,a(nt04),a(nt06),a(n4h),mpusr,npmx,
     3 a(nt14),a(nt17),a(lc1t),a(nt11),a(nt12),a(n80),a(n80+nmmat),
     4 a(n80+2*nmmat))
c
      return
      end
      subroutine thicks (mtype,ro,cm,csprop,u,a,v,x,ieost,eosp,
     1 ihgq,hgq,iqtype,bkqs,nsubgv,mtnum,nfegp,b,auxvec,thks,
     2 rule,mpusr,npmx,lochvt,ntshel,ipst,nnct,iblkt,dampk,ym,prv)
c     implicit double precision (a-h,o-z)                                    dp
c
      common/bk00/numnp,numpc,numlp,neq,ndof,nlcur,numcl,numvc,
     1  ndtpts,nelmd,nmmat,numelh,numelb,numels,numelt,numdp,
     2  grvity,idirgv,nodspc,nspcor
      common/bk12/b12,b2,qhg
      common/bk13/lc0,lc1h,lc1b,lc1s,lc1t,lc2,lc3,lc4,lc5,lc6,lc7,lc9,
     1   lc10,lc11,lc12,lc13,lc14,lc15,lc16,lc17,lc18,lb0,lb1,lb2,
     2   lc7a,lc7b
      common/bk19/nconst(60),lenma,ncneos(15)
      common/bk20/numsv,ju,jv,nrtm,nrts,nmn,nsn,nty,nst,mst,noco,n
      common/bk25/iflg,dfavg,detavg,davg,ielmtc,ityptc
      common/aux5/
     1aj11(128),aj12(128),aj13(128),aj21(128),aj22(128),aj23(128),
     2aj31(128),aj32(128),aj33(128),ai11(128),ai12(128),ai13(128),
     3ai21(128),ai22(128),ai23(128),ai31(128),ai32(128),ai33(128),
     4a1111(128),a1113(128),a1115(128),a1117(128),a2111(128),
     5a2113(128),a2115(128),a2117(128),a3111(128),a3113(128),
     6a3115(128),a3117(128),a1221(128),a1222(128),a1225(128),
     7a1226(128),a2221(128),a2222(128),a2225(128),a2226(128),
     8a3221(128),a3222(128),a3225(128),a3226(128),a1331(128),
     9a1332(128),a1333(128),a1334(128),a2331(128),a2332(128),
     &a2333(128),a2334(128),a3331(128),a3332(128),a3333(128),
     &a3334(128),vlinv(128)
      common/aux8/
     & x1(128),x2(128),x3(128),x4(128),
     & x5(128),x6(128),x7(128),x8(128),
     & y1(128),y2(128),y3(128),y4(128),
     & y5(128),y6(128),y7(128),y8(128),
     & z1(128),z2(128),z3(128),z4(128),
     & z5(128),z6(128),z7(128),z8(128)
      common/aux13/
     1 x12(128),x34(128),x56(128),x78(128),y12(128),y34(128),
     2 y56(128),y78(128),z12(128),z34(128),z56(128),z78(128),
     3 x14(128),x23(128),x58(128),x67(128),y14(128),y23(128),
     4 y58(128),y67(128),z14(128),z23(128),z58(128),z67(128),
     6 x15(128),x26(128),x37(128),x48(128),y15(128),y26(128),
     7 y37(128),y48(128),z15(128),z26(128),z37(128),z48(128),
     8 x1234(128),x5678(128),x1423(128),x5867(128),
     9 y1234(128),y5678(128),y1423(128),y5867(128),
     & z1234(128),z5678(128),z1423(128),z5867(128)
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),epx1(128),epx2(128),
     3 epx3(128),epx4(128),epx5(128),epx6(128),aux(128,59)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux35/rhoa(128),cxxa(128),q1a(128),cxa(128)
      common/aux36/lft,llt
      common/presc/centpr(128)
      common/nwixa/nwcon
      common/ssbsis/h(8,5,5),pr(8,5,5),ps(8,5,5),pt(8,5,5),ipt,
     1 nip,wgts(5,5),zeta(5,5)
      common/sound/sndspd,sndsp(128),diagm(128),sarea(128),dxl(128)
      common/tsarry/tslimt,tsarry(128)
      common/sorter/nnc,lczc,
     & ns11,ns12,ns13,ns14,ns15,ns16,ns17,
     & nh11,nh12,nh13,nh14,nh15,nh16,nh17,
     & nt11,nt12,nt13,nt14,nt15,nt16,nt17,
     & nb11,nb12,nb13,nb14,nb15,nb16,nb17
c
      dimension mtype(*),ro(*),cm(48,*),csprop(24,*),u(*),a(*),v(*),
     1  x(*),ieost(*),eosp(48,*),ihgq(*),hgq(*),iqtype(*),bkqs(3,*),
     2  nsubgv(*),mtnum(*),nfegp(*),b(*),auxvec(*),thks(npmx,*),
     3  rule(mpusr,3,*),lochvt(*),ntshel(*),ipst(*),nnct(*),iblkt(*),
     4  dampk(*),ym(*),prv(*)
c
      third=-1./3.
      nelg=numelt/128
      l11=1
      lcz=0
      ic=0
      lczc=0
      if (128*nelg.lt.numelt) nelg=nelg+1
      do 10 i=1,128
   10 tsarry(i)=1.0
      do 410 nn=1,nelg
      noco=nn
      nnm1=128*(nn-1)
      nmel=128
      if (nn.eq.nelg) nmel=numelt-128*(nelg-1)
      call unpkts (ipst(l11),nwcon)
      nsubg=nsubgv(nn)
      do 400 n=1,nsubg
      lcn=lcz+n
      ic =ic+1
      nnc=nnct(ic)
      mxe=mtnum(lcn)
      nip=nint(csprop(2,mxe))
      irl=nint(csprop(4,mxe))
      nrl=iabs(irl)
      if (nip.gt.5.and.irl.eq.0) irl=1
      ipt=1
      if (mxe) 180,390,180
  180 lft=nfegp(lcn)
      llt=nfegp(lcn+1)-1
      lav=lochvt(nnm1+lft)
      mte=mtype(mxe)
      if (mte.eq.20) go to 390
      nes=ieost(mxe)
      ibq=iqtype(mxe)
      ihg=ihgq(mxe)
      qhg=hgq(mxe)
      b12=bkqs(1,mxe)
      b2=bkqs(2,mxe)
      b3=bkqs(3,mxe)
      nmtcon=7+nconst(mte)+ncneos(max0(nes,1))
      mx=mxt(lft)
      rhoa(lft)=ro(mx)
      call gather (x,v)
      sndspd=1.e-20
      do 200 i=lft,llt
      x12(i)=x1(i)-x2(i)
      x34(i)=x3(i)-x4(i)
      x56(i)=x5(i)-x6(i)
      x78(i)=x7(i)-x8(i)
      x14(i)=x1(i)-x4(i)
      x23(i)=x2(i)-x3(i)
      x58(i)=x5(i)-x8(i)
      x67(i)=x6(i)-x7(i)
      x15(i)=x1(i)-x5(i)
      x26(i)=x2(i)-x6(i)
      x37(i)=x3(i)-x7(i)
      x48(i)=x4(i)-x8(i)
      y12(i)=y1(i)-y2(i)
      y34(i)=y3(i)-y4(i)
      y56(i)=y5(i)-y6(i)
      y78(i)=y7(i)-y8(i)
      y14(i)=y1(i)-y4(i)
      y23(i)=y2(i)-y3(i)
      y58(i)=y5(i)-y8(i)
      y67(i)=y6(i)-y7(i)
      y15(i)=y1(i)-y5(i)
      y26(i)=y2(i)-y6(i)
      y37(i)=y3(i)-y7(i)
      y48(i)=y4(i)-y8(i)
      z12(i)=z1(i)-z2(i)
      z34(i)=z3(i)-z4(i)
      z56(i)=z5(i)-z6(i)
      z78(i)=z7(i)-z8(i)
      z14(i)=z1(i)-z4(i)
      z23(i)=z2(i)-z3(i)
      z58(i)=z5(i)-z8(i)
      z67(i)=z6(i)-z7(i)
      z15(i)=z1(i)-z5(i)
      z26(i)=z2(i)-z6(i)
      z37(i)=z3(i)-z7(i)
  200 z48(i)=z4(i)-z8(i)
      do 210 i=lft,llt
      x1234(i)=x12(i)-x34(i)
      y1234(i)=y12(i)-y34(i)
      z1234(i)=z12(i)-z34(i)
      x5678(i)=x56(i)-x78(i)
      y5678(i)=y56(i)-y78(i)
      z5678(i)=z56(i)-z78(i)
      x1423(i)=x14(i)+x23(i)
      y1423(i)=y14(i)+y23(i)
      z1423(i)=z14(i)+z23(i)
      x5867(i)=x58(i)+x67(i)
      y5867(i)=y58(i)+y67(i)
      z5867(i)=z58(i)+z67(i)
      aj31(i)=-.1250*(x15(i)+x26(i)+x37(i)+x48(i))
      aj32(i)=-.1250*(y15(i)+y26(i)+y37(i)+y48(i))
      aj33(i)=-.1250*(z15(i)+z26(i)+z37(i)+z48(i))
  210 continue
      call dfnlts
      do 250 m=1,nip
      ipt=m
      if (irl.eq.0) then
      zta=.5*zeta(m,nip)
      elseif (irl.gt.0) then
      zta=.5*(-1.0+(m-1)*2./(nip-1))
      else
      zta=.5*rule(m,1,nrl)
      mtu=nint(rule(m,3,nrl))
      mtv=mxt(lft)
      if (mtu.ne.0) then
      mxt(lft)=mtu
      endif
      endif
      call strni (u(1+128*(nn-1)),irl,zta)
      call gthks(thks(1,1+128*(nn-1)),ipt,npmx)
      call conmd (nmtcon,auxvec,cm,lav,mte,nip,ipt,csprop(1,mxe),
     1   dampk(mxe),ym(mxe),prv(mxe))
      call srthks(thks(1,1+128*(nn-1)),ipt,npmx)
      if (irl.eq.0) then
      fac=wgts(m,nip)
      elseif (irl.gt.0) then
      fac=2./(nip-1)
      if (m.eq.1.or.m.eq.nip) fac=fac/2.
      else
      fac=rule(m,2,nrl)
      mxt(lft)=mtv
      endif
      call forci (fac,ipt)
  250 continue
      ipt=1
      call strn0 (ihg)
      call felts
      call tsblkq (ntshel)
      if (ihg.eq.2) then
      call tshgfb
      else
      call tshgmd
      endif
      call forc0 (a,iblkt)
  390 lczc=lczc+nnc+1
  400 continue
      l11=l11+nwcon*nmel
      lcz=lcz+nsubg+1
  410 continue
c
      return
      end
      subroutine conmd (nmtcon,auxvec,cm,lav,mte,nip,ipt,capa,
     1 dampk,ym,prv)
c     implicit double precision (a-h,o-z)                                    dp
      common/shlopt/istrn,istupd,ibelyt,miter
      dimension cm(*),auxvec(*)
      ibtsav=ibelyt
      ibelyt=0
      lavloc=(ipt-1)*nmtcon+lav
      call tspc1 (nmtcon,auxvec(lavloc),nip*nmtcon)
      call rttrs
      if (mte.eq.1) then
      call ldsig(ipt)
      call ldstr
      call shl1s (cm,capa)
      elseif (mte.eq.3) then
      call rttrn
      call ldsig(ipt)
      call ldstr
      if (miter.eq.0) then
      call sh3sc (cm,capa)
      elseif (miter.eq.1) then
      call shl3s (cm,capa)
      elseif (miter.eq.2) then
      call sh3si (cm,capa)
      endif
      elseif (mte.eq.30) then
      call rttrn
      call ldsig(ipt)
      call ldstr
      call shl30s(cm,capa)
      elseif (mte.eq.33) then
      call ldsig(ipt)
      call ldstr
      call shl33s (cm,capa)
      elseif (mte.eq.34) then
      call ldsig(ipt)
      call ldstr
      call shl34s (cm,capa)
      elseif (mte.eq.35) then
      call ldsig(ipt)
      call ldstr
      if (miter.eq.0) then
      call shl35s(cm,capa)
      elseif (miter.eq.1) then
      call shl35s(cm,capa)
      elseif (miter.eq.2) then
      call shl35s(cm,capa)
      endif
      endif
      call rydmp2(dampk,ym,prv)
      call gblss
      call tspc2 (nmtcon,auxvec(lavloc),lav,nip*nmtcon,nip,ipt)
      ibelyt=ibtsav
      return
      end
      subroutine dfnlts
c     implicit double precision (a-h,o-z)                                    dp
c
c     lamina coordinate system
c
      common/aux8/
     & x1(128),x2(128),x3(128),x4(128),
     & x5(128),x6(128),x7(128),x8(128),
     & y1(128),y2(128),y3(128),y4(128),
     & y5(128),y6(128),y7(128),y8(128),
     & z1(128),z2(128),z3(128),z4(128),
     & z5(128),z6(128),z7(128),z8(128)
      common/aux40/
     1 a11(128),a12(128),a13(128),a21(128),a22(128),a23(128),
     2 a31(128),a32(128),a33(128),s11(128),s12(128),s13(128),
     3 s21(128),s22(128),s23(128),s31(128),s32(128),s33(128)
      common/aux36/lft,llt
c
      do 10 i=lft,llt
      xc1=.5*(x1(i)+x5(i))
      xc2=.5*(x2(i)+x6(i))
      xc3=.5*(x3(i)+x7(i))
      xc4=.5*(x4(i)+x8(i))
      yc1=.5*(y1(i)+y5(i))
      yc2=.5*(y2(i)+y6(i))
      yc3=.5*(y3(i)+y7(i))
      yc4=.5*(y4(i)+y8(i))
      zc1=.5*(z1(i)+z5(i))
      zc2=.5*(z2(i)+z6(i))
      zc3=.5*(z3(i)+z7(i))
      zc4=.5*(z4(i)+z8(i))
      x21=xc2-xc1
      y21=yc2-yc1
      z21=zc2-zc1
      x31=xc3-xc1
      y31=yc3-yc1
      z31=zc3-zc1
      x41=xc4-xc1
      y41=yc4-yc1
      z41=zc4-zc1
      x42=xc4-xc2
      y42=yc4-yc2
      z42=zc4-zc2
      c1=y31*z42-z31*y42
      c2=z31*x42-x31*z42
      c3=x31*y42-y31*x42
      xl=1./sqrt(c1*c1+c2*c2+c3*c3)
      s31(i)=c1*xl
      s32(i)=c2*xl
      s33(i)=c3*xl
      xl=x21*s31(i)+y21*s32(i)+z21*s33(i)
      c1=x21-s31(i)*xl
      c2=y21-s32(i)*xl
      c3=z21-s33(i)*xl
      xl=1./sqrt(c1*c1+c2*c2+c3*c3)
      s11(i)=c1*xl
      s12(i)=c2*xl
      s13(i)=c3*xl
      s21(i)=s32(i)*s13(i)-s33(i)*s12(i)
      s22(i)=s33(i)*s11(i)-s31(i)*s13(i)
      s23(i)=s31(i)*s12(i)-s32(i)*s11(i)
   10 continue
c
      return
      end
      subroutine ldsig(ipt)
c     implicit double precision (a-h,o-z)                                    dp
      common/aux8/
     & x1(128),x2(128),x3(128),x4(128),
     & x5(128),x6(128),x7(128),x8(128),
     & y1(128),y2(128),y3(128),y4(128),
     & y5(128),y6(128),y7(128),y8(128),
     & z1(128),z2(128),z3(128),z4(128),
     & z5(128),z6(128),z7(128),z8(128)
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),epx1(128),epx2(128),
     3 epx3(128),epx4(128),epx5(128),epx6(128),aux(128,59)
      common/aux36/lft,llt
      common/aux40/
     1 a11(128),a12(128),a13(128),a21(128),a22(128),a23(128),
     2 a31(128),a32(128),a33(128),s11(128),s12(128),s13(128),
     3 s21(128),s22(128),s23(128),s31(128),s32(128),s33(128)
      common/aux5/
     1aj11(128),aj12(128),aj13(128),aj21(128),aj22(128),aj23(128),
     2aj31(128),aj32(128),aj33(128),ai11(128),ai12(128),ai13(128),
     3ai21(128),ai22(128),ai23(128),ai31(128),ai32(128),ai33(128),
     4 a1111(128),a1113(128),a1115(128),a1117(128),a2111(128),
     5 a2113(128),a2115(128),a2117(128),a3111(128),a3113(128),
     6 a3115(128),a3117(128),a1221(128),a1222(128),a1225(128),
     7 a1226(128),a2221(128),a2222(128),a2225(128),a2226(128),
     8 a3221(128),a3222(128),a3225(128),a3226(128),a1331(128),
     9 a1332(128),a1333(128),a1334(128),a2331(128),a2332(128),
     & a2333(128),a2334(128),a3331(128),a3332(128),a3333(128),
     & a3334(128),enrm(128)
c
      do 30 i=lft,llt
      a11(i)=sig1(i)*s11(i)+sig4(i)*s12(i)+sig6(i)*s13(i)
      a12(i)=sig1(i)*s21(i)+sig4(i)*s22(i)+sig6(i)*s23(i)
      a13(i)=sig1(i)*s31(i)+sig4(i)*s32(i)+sig6(i)*s33(i)
      a21(i)=sig4(i)*s11(i)+sig2(i)*s12(i)+sig5(i)*s13(i)
      a22(i)=sig4(i)*s21(i)+sig2(i)*s22(i)+sig5(i)*s23(i)
      a23(i)=sig4(i)*s31(i)+sig2(i)*s32(i)+sig5(i)*s33(i)
      a31(i)=sig6(i)*s11(i)+sig5(i)*s12(i)+sig3(i)*s13(i)
      a32(i)=sig6(i)*s21(i)+sig5(i)*s22(i)+sig3(i)*s23(i)
      a33(i)=sig6(i)*s31(i)+sig5(i)*s32(i)+sig3(i)*s33(i)
   30 continue
      do 40 i=lft,llt
      sig1(i)=s11(i)*a11(i)+s12(i)*a21(i)+s13(i)*a31(i)
      sig2(i)=s21(i)*a12(i)+s22(i)*a22(i)+s23(i)*a32(i)
      sig3(i)=s31(i)*a13(i)+s32(i)*a23(i)+s33(i)*a33(i)
      sig4(i)=s11(i)*a12(i)+s12(i)*a22(i)+s13(i)*a32(i)
      sig5(i)=s21(i)*a13(i)+s22(i)*a23(i)+s23(i)*a33(i)
      sig6(i)=s11(i)*a13(i)+s12(i)*a23(i)+s13(i)*a33(i)
   40 continue
      return
      end
      subroutine ldstr
c     implicit double precision (a-h,o-z)                                    dp
      common/aux2/d1(128),d2(128),d3(128),d4(128),d5(128),d6(128),
     1 wzz(128),wyy(128),wxx(128)
      common/aux8/
     & x1(128),x2(128),x3(128),x4(128),
     & x5(128),x6(128),x7(128),x8(128),
     & y1(128),y2(128),y3(128),y4(128),
     & y5(128),y6(128),y7(128),y8(128),
     & z1(128),z2(128),z3(128),z4(128),
     & z5(128),z6(128),z7(128),z8(128)
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),epx1(128),epx2(128),
     3 epx3(128),epx4(128),epx5(128),epx6(128),aux(128,59)
      common/aux36/lft,llt
      common/aux40/
     1 a11(128),a12(128),a13(128),a21(128),a22(128),a23(128),
     2 a31(128),a32(128),a33(128),s11(128),s12(128),s13(128),
     3 s21(128),s22(128),s23(128),s31(128),s32(128),s33(128)
      common/aux5/
     1aj11(128),aj12(128),aj13(128),aj21(128),aj22(128),aj23(128),
     2aj31(128),aj32(128),aj33(128),ai11(128),ai12(128),ai13(128),
     3ai21(128),ai22(128),ai23(128),ai31(128),ai32(128),ai33(128),
     4 a1111(128),a1113(128),a1115(128),a1117(128),a2111(128),
     5 a2113(128),a2115(128),a2117(128),a3111(128),a3113(128),
     6 a3115(128),a3117(128),a1221(128),a1222(128),a1225(128),
     7 a1226(128),a2221(128),a2222(128),a2225(128),a2226(128),
     8 a3221(128),a3222(128),a3225(128),a3226(128),a1331(128),
     9 a1332(128),a1333(128),a1334(128),a2331(128),a2332(128),
     & a2333(128),a2334(128),a3331(128),a3332(128),a3333(128),
     & a3334(128),enrm(128)
c
      do 10 i=lft,llt
      d4(i)=.5*d4(i)
      d5(i)=.5*d5(i)
   10 d6(i)=.5*d6(i)
      do 30 i=lft,llt
      a11(i)=d1(i)*s11(i)+d4(i)*s12(i)+d6(i)*s13(i)
      a12(i)=d1(i)*s21(i)+d4(i)*s22(i)+d6(i)*s23(i)
      a13(i)=d1(i)*s31(i)+d4(i)*s32(i)+d6(i)*s33(i)
      a21(i)=d4(i)*s11(i)+d2(i)*s12(i)+d5(i)*s13(i)
      a22(i)=d4(i)*s21(i)+d2(i)*s22(i)+d5(i)*s23(i)
      a23(i)=d4(i)*s31(i)+d2(i)*s32(i)+d5(i)*s33(i)
      a31(i)=d6(i)*s11(i)+d5(i)*s12(i)+d3(i)*s13(i)
      a32(i)=d6(i)*s21(i)+d5(i)*s22(i)+d3(i)*s23(i)
      a33(i)=d6(i)*s31(i)+d5(i)*s32(i)+d3(i)*s33(i)
   30 continue
      do 40 i=lft,llt
      d1(i)=    s11(i)*a11(i)+s12(i)*a21(i)+s13(i)*a31(i)
      d2(i)=    s21(i)*a12(i)+s22(i)*a22(i)+s23(i)*a32(i)
      d3(i)=    s31(i)*a13(i)+s32(i)*a23(i)+s33(i)*a33(i)
      d4(i)=2.*(s11(i)*a12(i)+s12(i)*a22(i)+s13(i)*a32(i))
      d5(i)=2.*(s21(i)*a13(i)+s22(i)*a23(i)+s23(i)*a33(i))
      d6(i)=2.*(s11(i)*a13(i)+s12(i)*a23(i)+s13(i)*a33(i))
   40 continue
      return
      end
      subroutine gblss
c     implicit double precision (a-h,o-z)                                    dp
      common/aux8/
     & x1(128),x2(128),x3(128),x4(128),
     & x5(128),x6(128),x7(128),x8(128),
     & y1(128),y2(128),y3(128),y4(128),
     & y5(128),y6(128),y7(128),y8(128),
     & z1(128),z2(128),z3(128),z4(128),
     & z5(128),z6(128),z7(128),z8(128)
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),epx1(128),epx2(128),
     3 epx3(128),epx4(128),epx5(128),epx6(128),aux(128,59)
      common/aux19/
     1 sign0(128),sign1(128),sign2(128),sign3(128),sign4(128),
     2 sign5(128),sign6(128)
      common/aux36/lft,llt
      common/aux40/
     1 a11(128),a12(128),a13(128),a21(128),a22(128),a23(128),
     2 a31(128),a32(128),a33(128),s11(128),s12(128),s13(128),
     3 s21(128),s22(128),s23(128),s31(128),s32(128),s33(128)
      do 10 i=lft,llt
      a11(i)=sig1(i)*s11(i)+sig4(i)*s21(i)+sig6(i)*s31(i)
      a12(i)=sig1(i)*s12(i)+sig4(i)*s22(i)+sig6(i)*s32(i)
      a13(i)=sig1(i)*s13(i)+sig4(i)*s23(i)+sig6(i)*s33(i)
      a21(i)=sig4(i)*s11(i)+sig2(i)*s21(i)+sig5(i)*s31(i)
      a22(i)=sig4(i)*s12(i)+sig2(i)*s22(i)+sig5(i)*s32(i)
      a23(i)=sig4(i)*s13(i)+sig2(i)*s23(i)+sig5(i)*s33(i)
      a31(i)=sig6(i)*s11(i)+sig5(i)*s21(i)
      a32(i)=sig6(i)*s12(i)+sig5(i)*s22(i)
      a33(i)=sig6(i)*s13(i)+sig5(i)*s23(i)
   10 continue
      do 20 i=lft,llt
      sig1(i)=s11(i)*a11(i)+s21(i)*a21(i)+s31(i)*a31(i)
      sig2(i)=s12(i)*a12(i)+s22(i)*a22(i)+s32(i)*a32(i)
      sig3(i)=s13(i)*a13(i)+s23(i)*a23(i)+s33(i)*a33(i)
      sig4(i)=s11(i)*a12(i)+s21(i)*a22(i)+s31(i)*a32(i)
      sig5(i)=s12(i)*a13(i)+s22(i)*a23(i)+s32(i)*a33(i)
      sig6(i)=s11(i)*a13(i)+s21(i)*a23(i)+s31(i)*a33(i)
   20 continue
      do 30 i=lft,llt
      a31(i)=sign3(i)*s31(i)
      a32(i)=sign3(i)*s32(i)
      a33(i)=sign3(i)*s33(i)
   30 continue
      do 40 i=lft,llt
      sign1(i)=s31(i)*a31(i)
      sign2(i)=s32(i)*a32(i)
      sign3(i)=s33(i)*a33(i)
      sign4(i)=s31(i)*a32(i)
      sign5(i)=s32(i)*a33(i)
      sign6(i)=s31(i)*a33(i)
   40 continue
      return
      end
      subroutine unpkts(ixp,nwcon)
c     implicit double precision (a-h,o-z)                                    dp
      common/aux32/kka(128),kkb(128),kkc(128),
     1 kk1(128),kk2(128),kk3(128),dxy(128),
     2 dyx(128),dyz(128),dzy(128),dzx(128),
     3 dxz(128),vx17(128),vx28(128),vx35(128),
     4 vx46(128),vy17(128),vy28(128),
     5 vy35(128),vy46(128),vz17(128),vz28(128),vz35(128),vz46(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      dimension ixp(nwcon,1)
c     data ishft1,imask/ 21,3777777b/                                   cray1
c
c     do 10 i=1,nmel                                                    cray1
c     kka(i)=ixp(1,i)                                                   cray1
c     kkb(i)=ixp(2,i)                                                   cray1
c  10 kkc(i)=ixp(3,i)                                                   cray1
c     do 20 i=1,nmel                                                    cray1
c     mxt(i)=and(kka(i),imask)                                          cray1
c     ix3(i)=and(kkb(i),imask)                                          cray1
c  20 ix6(i)=and(kkc(i),imask)                                          cray1
c     do 30 i=1,nmel                                                    cray1
c     kk1(i)=shiftr(kka(i),ishft1)                                      cray1
c     kk2(i)=shiftr(kkb(i),ishft1)                                      cray1
c  30 kk3(i)=shiftr(kkc(i),ishft1)                                      cray1
c     do 40 i=1,nmel                                                    cray1
c     kka(i)=shiftr(kk1(i),ishft1)                                      cray1
c     kkb(i)=shiftr(kk2(i),ishft1)                                      cray1
c  40 kkc(i)=shiftr(kk3(i),ishft1)                                      cray1
c     do 50 i=1,nmel                                                    cray1
c     ix1(i)=and(kk1(i),imask)                                          cray1
c     ix2(i)=and(kka(i),imask)                                          cray1
c     ix4(i)=and(kk2(i),imask)                                          cray1
c     ix5(i)=and(kkb(i),imask)                                          cray1
c     ix7(i)=and(kk3(i),imask)                                          cray1
c  50 ix8(i)=and(kkc(i),imask)                                          cray1
      do 10 i=1,nmel                                                    vax75
      mxt(i)=ixp(1,i)                                                   vax75
      ix1(i)=ixp(2,i)                                                   vax75
      ix2(i)=ixp(3,i)                                                   vax75
      ix3(i)=ixp(4,i)                                                   vax75
      ix4(i)=ixp(5,i)                                                   vax75
      ix5(i)=ixp(6,i)                                                   vax75
      ix6(i)=ixp(7,i)                                                   vax75
      ix7(i)=ixp(8,i)                                                   vax75
      ix8(i)=ixp(9,i)                                                   vax75
   10 continue                                                          vax75
c
      return
      end
      subroutine tspc1 (nc,aux,ncl)
c     implicit double precision (a-h,o-z)                                    dp
      common/aux14/ax(128,71)
      common/aux36/lft,llt
      dimension aux(ncl,1)
      k=lft-1
      do 20 m=1,nc
      do 10 n=lft,llt
   10 ax(n,m)=aux(m,n-k)
   20 continue
      return
      end
      subroutine tspc2 (nc,aux,lav,ncl,nip,ipt)
c     implicit double precision (a-h,o-z)                                    dp
      common/aux14/ax(128,71)
      common/aux36/lft,llt
      dimension aux(ncl,1)
      k=lft-1
      do 20 m=1,nc
      do 10 n=lft,llt
   10 aux(m,n-k)=ax(n,m)
   20 continue
      if (nip.ne.ipt) return
      lav=lav+(llt-lft+1)*ncl
      return
      end
      subroutine gather(x,v)
c     implicit double precision (a-h,o-z)                                    dp
      common/aux10/
     1 px1(128),px2(128),px3(128),px4(128),
     & px5(128),px6(128),px7(128),px8(128),
     2 py1(128),py2(128),py3(128),py4(128),
     & py5(128),py6(128),py7(128),py8(128),
     3 pz1(128),pz2(128),pz3(128),pz4(128),
     & pz5(128),pz6(128),pz7(128),pz8(128),
     4 vx1(128),vx2(128),vx3(128),vx4(128),
     5 vx5(128),vx6(128),vx7(128),vx8(128),
     6 vy1(128),vy2(128),vy3(128),vy4(128),
     7 vy5(128),vy6(128),vy7(128),vy8(128),
     8 vz1(128),vz2(128),vz3(128),vz4(128),
     9 vz5(128),vz6(128),vz7(128),vz8(128)
      common/aux8/
     & x1(128),x2(128),x3(128),x4(128),
     & x5(128),x6(128),x7(128),x8(128),
     & y1(128),y2(128),y3(128),y4(128),
     & y5(128),y6(128),y7(128),y8(128),
     & z1(128),z2(128),z3(128),z4(128),
     & z5(128),z6(128),z7(128),z8(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux36/lft,llt
c
      dimension x(3,1),v(3,1)
c
      do 10 i=lft,llt
      x1(i)=x(1,ix1(i))
      y1(i)=x(2,ix1(i))
      z1(i)=x(3,ix1(i))
      vx1(i)=v(1,ix1(i))
      vy1(i)=v(2,ix1(i))
      vz1(i)=v(3,ix1(i))
      x2(i)=x(1,ix2(i))
      y2(i)=x(2,ix2(i))
      z2(i)=x(3,ix2(i))
      vx2(i)=v(1,ix2(i))
      vy2(i)=v(2,ix2(i))
      vz2(i)=v(3,ix2(i))
      x3(i)=x(1,ix3(i))
      y3(i)=x(2,ix3(i))
      z3(i)=x(3,ix3(i))
      vx3(i)=v(1,ix3(i))
      vy3(i)=v(2,ix3(i))
      vz3(i)=v(3,ix3(i))
      x4(i)=x(1,ix4(i))
      y4(i)=x(2,ix4(i))
      z4(i)=x(3,ix4(i))
      vx4(i)=v(1,ix4(i))
      vy4(i)=v(2,ix4(i))
      vz4(i)=v(3,ix4(i))
      x5(i)=x(1,ix5(i))
      y5(i)=x(2,ix5(i))
      z5(i)=x(3,ix5(i))
      vx5(i)=v(1,ix5(i))
      vy5(i)=v(2,ix5(i))
      vz5(i)=v(3,ix5(i))
      x6(i)=x(1,ix6(i))
      y6(i)=x(2,ix6(i))
      z6(i)=x(3,ix6(i))
      vx6(i)=v(1,ix6(i))
      vy6(i)=v(2,ix6(i))
      vz6(i)=v(3,ix6(i))
      x7(i)=x(1,ix7(i))
      y7(i)=x(2,ix7(i))
      z7(i)=x(3,ix7(i))
      vx7(i)=v(1,ix7(i))
      vy7(i)=v(2,ix7(i))
      vz7(i)=v(3,ix7(i))
      x8(i)=x(1,ix8(i))
      y8(i)=x(2,ix8(i))
      z8(i)=x(3,ix8(i))
      vx8(i)=v(1,ix8(i))
      vy8(i)=v(2,ix8(i))
   10 vz8(i)=v(3,ix8(i))
      return
      end
      subroutine gthks (thks,ipt,npmx)
c     implicit double precision (a-h,o-z)                                    dp
      common/aux19/
     1 sign0(128),sign1(128),sign2(128),sign3(128),sign4(128),
     2 sign5(128),sign6(128)
      common/aux36/lft,llt
      dimension thks(npmx,1)
      do 10 i=lft,llt
      sign3(i)=thks(ipt,i)
   10 continue
      return
      end
      subroutine srthks (thks,ipt,npmx)
c     implicit double precision (a-h,o-z)                                    dp
      common/aux19/
     1 sign0(128),sign1(128),sign2(128),sign3(128),sign4(128),
     2 sign5(128),sign6(128)
      common/aux36/lft,llt
      dimension thks(npmx,1)
      do 10 i=lft,llt
      thks(ipt,i)=sign0(i)
   10 continue
      return
      end
      subroutine strni (volo,irl,t)
c     implicit double precision (a-h,o-z)                                    dp
c
      common/bk02/iburn,dt1,dt2,isdo
      common/bk61/p11,p12,p13,p14,p15,p16,p17,p18,
     1            p21,p22,p23,p24,p25,p26,p27,p28,
     2            p31,p32,p33,p34,p35,p36,p37,p38
      common/aux2/
     & dxx(128),dyy(128),dzz(128),d1(128),d2(128),d3(128),
     1 wzzdt(128),wyydt(128),wxxdt(128),einc(128)
      common/aux5/
     1aj11(128),aj12(128),aj13(128),aj21(128),aj22(128),aj23(128),
     2aj31(128),aj32(128),aj33(128),ai11(128),ai12(128),ai13(128),
     3ai21(128),ai22(128),ai23(128),ai31(128),ai32(128),ai33(128),
     4 a1111(128),a1113(128),a1115(128),a1117(128),a2111(128),
     5 a2113(128),a2115(128),a2117(128),a3111(128),a3113(128),
     6 a3115(128),a3117(128),a1221(128),a1222(128),a1225(128),
     7 a1226(128),a2221(128),a2222(128),a2225(128),a2226(128),
     8 a3221(128),a3222(128),a3225(128),a3226(128),a1331(128),
     9 a1332(128),a1333(128),a1334(128),a2331(128),a2332(128),
     & a2333(128),a2334(128),a3331(128),a3332(128),a3333(128),
     & a3334(128),vlinv(128)
      common/aux9/vlrho(128),vlinc(128)
      common/aux10/
     1 px1(128),px2(128),px3(128),px4(128),
     & px5(128),px6(128),px7(128),px8(128),
     2 py1(128),py2(128),py3(128),py4(128),
     & py5(128),py6(128),py7(128),py8(128),
     3 pz1(128),pz2(128),pz3(128),pz4(128),
     & pz5(128),pz6(128),pz7(128),pz8(128),
     4 vx1(128),vx2(128),vx3(128),vx4(128),
     5 vx5(128),vx6(128),vx7(128),vx8(128),
     6 vy1(128),vy2(128),vy3(128),vy4(128),
     7 vy5(128),vy6(128),vy7(128),vy8(128),
     8 vz1(128),vz2(128),vz3(128),vz4(128),
     9 vz5(128),vz6(128),vz7(128),vz8(128)
      common/aux13/
     1 x12(128),x34(128),x56(128),x78(128),y12(128),y34(128),
     2 y56(128),y78(128),z12(128),z34(128),z56(128),z78(128),
     3 x14(128),x23(128),x58(128),x67(128),y14(128),y23(128),
     4 y58(128),y67(128),z14(128),z23(128),z58(128),z67(128),
     6 x15(128),x26(128),x37(128),x48(128),y15(128),y26(128),
     7 y37(128),y48(128),z15(128),z26(128),z37(128),z48(128),
     8 x1234(128),x5678(128),x1423(128),x5867(128),
     9 y1234(128),y5678(128),y1423(128),y5867(128),
     & z1234(128),z5678(128),z1423(128),z5867(128)
      common/aux18/dd(128),dfe(128)
      common/aux32/a17(128),a28(128),dett(128),
     1 aj1(128),aj2(128),aj3(128),dxy(128),
     2 dyx(128),dyz(128),dzy(128),dzx(128),
     3 dxz(128),vx17(128),vx28(128),vx35(128),
     4 vx46(128),vy17(128),vy28(128),
     5 vy35(128),vy46(128),vz17(128),vz28(128),vz35(128),vz46(128)
      common/aux36/lft,llt
      common/ssbsis/h(8,5,5),pr(8,5,5),ps(8,5,5),pt(8,5,5),ipt,
     1 nip,wgts(5,5),zeta(5,5)
      dimension volo(1)
c
c     get basis functions for the current integration point
c
      call basisf (p11,p21,p31,irl,t)
c
      do 10 i=lft,llt
      aj11(i)=p11*x1234(i)+p15*x5678(i)
      aj12(i)=p11*y1234(i)+p15*y5678(i)
      aj13(i)=p11*z1234(i)+p15*z5678(i)
      aj21(i)=p21*x1423(i)+p25*x5867(i)
      aj22(i)=p21*y1423(i)+p25*y5867(i)
      aj23(i)=p21*z1423(i)+p25*z5867(i)
   10 continue
c
      do 20 i=lft,llt
      ai11(i)= aj22(i)*aj33(i)-aj23(i)*aj32(i)
      ai21(i)=-aj21(i)*aj33(i)+aj23(i)*aj31(i)
      ai31(i)= aj21(i)*aj32(i)-aj22(i)*aj31(i)
      vlinc(i)=aj11(i)*ai11(i)+aj12(i)*ai21(i)+aj13(i)*ai31(i)
      vlinv(i)=1./vlinc(i)
   20 continue
c
      do 30 i=lft,llt
      ai11(i)=vlinv(i)*ai11(i)
      ai21(i)=vlinv(i)*ai21(i)
      ai31(i)=vlinv(i)*ai31(i)
      ai12(i)=vlinv(i)*(-aj12(i)*aj33(i)+aj13(i)*aj32(i))
      ai22(i)=vlinv(i)*( aj11(i)*aj33(i)-aj13(i)*aj31(i))
      ai32(i)=vlinv(i)*(-aj11(i)*aj32(i)+aj12(i)*aj31(i))
      ai13(i)=vlinv(i)*( aj12(i)*aj23(i)-aj13(i)*aj22(i))
      ai23(i)=vlinv(i)*(-aj11(i)*aj23(i)+aj13(i)*aj21(i))
      ai33(i)=vlinv(i)*( aj11(i)*aj22(i)-aj12(i)*aj21(i))
   30 continue
c
      do 40 i=lft,llt
      a1111(i)=ai11(i)*p11
      a2111(i)=ai21(i)*p11
      a3111(i)=ai31(i)*p11
      a1221(i)=ai12(i)*p21
      a2221(i)=ai22(i)*p21
      a3221(i)=ai32(i)*p21
      a1331(i)=ai13(i)*p31
      a2331(i)=ai23(i)*p31
      a3331(i)=ai33(i)*p31
      a1113(i)=a1331(i)+a1221(i)
      a1117(i)=a1331(i)-a1221(i)
      a2113(i)=a2331(i)+a2221(i)
      a2117(i)=a2331(i)-a2221(i)
      a3113(i)=a3331(i)+a3221(i)
      a3117(i)=a3331(i)-a3221(i)
   40 continue
      do 50 i=lft,llt
      px1(i)= a1111(i)+a1113(i)
      px2(i)=-a1111(i)+a1113(i)
      px3(i)=-a1111(i)+a1117(i)
      px4(i)= a1111(i)+a1117(i)
      py1(i)= a2111(i)+a2113(i)
      py2(i)=-a2111(i)+a2113(i)
      py3(i)=-a2111(i)+a2117(i)
      py4(i)= a2111(i)+a2117(i)
      pz1(i)= a3111(i)+a3113(i)
      pz2(i)=-a3111(i)+a3113(i)
      pz3(i)=-a3111(i)+a3117(i)
      pz4(i)= a3111(i)+a3117(i)
   50 continue
c
      do 90 i=lft,llt
      a1115(i)=ai11(i)*p15
      a2115(i)=ai21(i)*p15
      a3115(i)=ai31(i)*p15
      a1225(i)=ai12(i)*p25
      a2225(i)=ai22(i)*p25
      a3225(i)=ai32(i)*p25
      a1113(i)=a1331(i)-a1225(i)
      a1117(i)=a1331(i)+a1225(i)
      a2113(i)=a2331(i)-a2225(i)
      a2117(i)=a2331(i)+a2225(i)
      a3113(i)=a3331(i)-a3225(i)
      a3117(i)=a3331(i)+a3225(i)
      px5(i)= a1115(i)-a1113(i)
      px6(i)=-a1115(i)-a1113(i)
      px7(i)=-a1115(i)-a1117(i)
      px8(i)= a1115(i)-a1117(i)
      py5(i)= a2115(i)-a2113(i)
      py6(i)=-a2115(i)-a2113(i)
      py7(i)=-a2115(i)-a2117(i)
      py8(i)= a2115(i)-a2117(i)
      pz5(i)= a3115(i)-a3113(i)
      pz6(i)=-a3115(i)-a3113(i)
      pz7(i)=-a3115(i)-a3117(i)
      pz8(i)= a3115(i)-a3117(i)
   90 continue
c
      do 100  i=lft,llt
      dxx(i)= px1(i)*vx1(i)+px2(i)*vx2(i)+px3(i)*vx3(i)+px4(i)*vx4(i)+
     & px5(i)*vx5(i)+px6(i)*vx6(i)+px7(i)*vx7(i)+px8(i)*vx8(i)
      dyy(i)= py1(i)*vy1(i)+py2(i)*vy2(i)+py3(i)*vy3(i)+py4(i)*vy4(i)+
     & py5(i)*vy5(i)+py6(i)*vy6(i)+py7(i)*vy7(i)+py8(i)*vy8(i)
      dzz(i)= pz1(i)*vz1(i)+pz2(i)*vz2(i)+pz3(i)*vz3(i)+pz4(i)*vz4(i)+
     & pz5(i)*vz5(i)+pz6(i)*vz6(i)+pz7(i)*vz7(i)+pz8(i)*vz8(i)
      dxy(i)= py1(i)*vx1(i)+py2(i)*vx2(i)+py3(i)*vx3(i)+py4(i)*vx4(i)+
     & py5(i)*vx5(i)+py6(i)*vx6(i)+py7(i)*vx7(i)+py8(i)*vx8(i)
      dxz(i)= pz1(i)*vx1(i)+pz2(i)*vx2(i)+pz3(i)*vx3(i)+pz4(i)*vx4(i)+
     & pz5(i)*vx5(i)+pz6(i)*vx6(i)+pz7(i)*vx7(i)+pz8(i)*vx8(i)
      dyz(i)= pz1(i)*vy1(i)+pz2(i)*vy2(i)+pz3(i)*vy3(i)+pz4(i)*vy4(i)+
     & pz5(i)*vy5(i)+pz6(i)*vy6(i)+pz7(i)*vy7(i)+pz8(i)*vy8(i)
      dyx(i)= px1(i)*vy1(i)+px2(i)*vy2(i)+px3(i)*vy3(i)+px4(i)*vy4(i)+
     & px5(i)*vy5(i)+px6(i)*vy6(i)+px7(i)*vy7(i)+px8(i)*vy8(i)
      dzx(i)= px1(i)*vz1(i)+px2(i)*vz2(i)+px3(i)*vz3(i)+px4(i)*vz4(i)+
     & px5(i)*vz5(i)+px6(i)*vz6(i)+px7(i)*vz7(i)+px8(i)*vz8(i)
      dzy(i)= py1(i)*vz1(i)+py2(i)*vz2(i)+py3(i)*vz3(i)+py4(i)*vz4(i)+
     & py5(i)*vz5(i)+py6(i)*vz6(i)+py7(i)*vz7(i)+py8(i)*vz8(i)
  100 continue
c
      dt1d2=.5*dt1
c
      do 120 i=lft,llt
      dxx(i)  =dt1*dxx(i)
      dyy(i)  =dt1*dyy(i)
      dzz(i)  =dt1*dzz(i)
      d1(i)   =dt1*(dxy(i)+dyx(i))
      d2(i)   =dt1*(dyz(i)+dzy(i))
      d3(i)   =dt1*(dxz(i)+dzx(i))
      dfe(i)  =8.*vlinc(i)/volo(i)
      wzzdt(i)=dt1d2*(dyx(i)-dxy(i))
      wyydt(i)=dt1d2*(dxz(i)-dzx(i))
  120 wxxdt(i)=dt1d2*(dzy(i)-dyz(i))
c
      return
c
      end
      subroutine strn0 (ihg)
c     implicit double precision (a-h,o-z)                                    dp
      common/bk61/p11,p12,p13,p14,p15,p16,p17,p18,
     1            p21,p22,p23,p24,p25,p26,p27,p28,
     2            p31,p32,p33,p34,p35,p36,p37,p38
      common/aux5/
     1aj11(128),aj12(128),aj13(128),aj21(128),aj22(128),aj23(128),
     2aj31(128),aj32(128),aj33(128),ai11(128),ai12(128),ai13(128),
     3ai21(128),ai22(128),ai23(128),ai31(128),ai32(128),ai33(128),
     4 a1111(128),a1113(128),a1115(128),a1117(128),a2111(128),
     5 a2113(128),a2115(128),a2117(128),a3111(128),a3113(128),
     6 a3115(128),a3117(128),a1221(128),a1222(128),a1225(128),
     7 a1226(128),a2221(128),a2222(128),a2225(128),a2226(128),
     8 a3221(128),a3222(128),a3225(128),a3226(128),a1331(128),
     9 a1332(128),a1333(128),a1334(128),a2331(128),a2332(128),
     & a2333(128),a2334(128),a3331(128),a3332(128),a3333(128),
     & a3334(128),vlinv(128)
      common/aux9/vlrho(128),vlinc(128)
      common/aux10/
     1 px1(128),px2(128),px3(128),px4(128),
     & px5(128),px6(128),px7(128),px8(128),
     2 py1(128),py2(128),py3(128),py4(128),
     & py5(128),py6(128),py7(128),py8(128),
     3 pz1(128),pz2(128),pz3(128),pz4(128),
     & pz5(128),pz6(128),pz7(128),pz8(128),
     4 vx1(128),vx2(128),vx3(128),vx4(128),
     5 vx5(128),vx6(128),vx7(128),vx8(128),
     6 vy1(128),vy2(128),vy3(128),vy4(128),
     7 vy5(128),vy6(128),vy7(128),vy8(128),
     8 vz1(128),vz2(128),vz3(128),vz4(128),
     9 vz5(128),vz6(128),vz7(128),vz8(128)
      common/aux13/
     1 x12(128),x34(128),x56(128),x78(128),y12(128),y34(128),
     2 y56(128),y78(128),z12(128),z34(128),z56(128),z78(128),
     3 x14(128),x23(128),x58(128),x67(128),y14(128),y23(128),
     4 y58(128),y67(128),z14(128),z23(128),z58(128),z67(128),
     6 x15(128),x26(128),x37(128),x48(128),y15(128),y26(128),
     7 y37(128),y48(128),z15(128),z26(128),z37(128),z48(128),
     8 x1234(128),x5678(128),x1423(128),x5867(128),
     9 y1234(128),y5678(128),y1423(128),y5867(128),
     & z1234(128),z5678(128),z1423(128),z5867(128)
      common/aux36/lft,llt
      data zero/0.0/
c
      call basisf (p11,p21,p31,1,zero)
c
      do 10 i=lft,llt
      aj11(i)=p11*x1234(i)+p15*x5678(i)
      aj12(i)=p11*y1234(i)+p15*y5678(i)
      aj13(i)=p11*z1234(i)+p15*z5678(i)
      aj21(i)=p21*x1423(i)+p25*x5867(i)
      aj22(i)=p21*y1423(i)+p25*y5867(i)
      aj23(i)=p21*z1423(i)+p25*z5867(i)
   10 continue
c
      do 20 i=lft,llt
      ai11(i)= aj22(i)*aj33(i)-aj23(i)*aj32(i)
      ai21(i)=-aj21(i)*aj33(i)+aj23(i)*aj31(i)
      ai31(i)= aj21(i)*aj32(i)-aj22(i)*aj31(i)
      vlinc(i)=aj11(i)*ai11(i)+aj12(i)*ai21(i)+aj13(i)*ai31(i)
      vlinv(i)=1./vlinc(i)
   20 continue
      if (ihg.lt.2) return
      do 30 i=lft,llt
      ai11(i)=vlinv(i)*ai11(i)
      ai21(i)=vlinv(i)*ai21(i)
      ai31(i)=vlinv(i)*ai31(i)
      ai12(i)=vlinv(i)*(-aj12(i)*aj33(i)+aj13(i)*aj32(i))
      ai22(i)=vlinv(i)*( aj11(i)*aj33(i)-aj13(i)*aj31(i))
      ai32(i)=vlinv(i)*(-aj11(i)*aj32(i)+aj12(i)*aj31(i))
      ai13(i)=vlinv(i)*( aj12(i)*aj23(i)-aj13(i)*aj22(i))
      ai23(i)=vlinv(i)*(-aj11(i)*aj23(i)+aj13(i)*aj21(i))
      ai33(i)=vlinv(i)*( aj11(i)*aj22(i)-aj12(i)*aj21(i))
   30 continue
c
      do 40 i=lft,llt
      a1111(i)=ai11(i)*p11
      a2111(i)=ai21(i)*p11
      a3111(i)=ai31(i)*p11
      a1221(i)=ai12(i)*p21
      a2221(i)=ai22(i)*p21
      a3221(i)=ai32(i)*p21
      a1331(i)=ai13(i)*p31
      a2331(i)=ai23(i)*p31
      a3331(i)=ai33(i)*p31
      a1113(i)=a1331(i)+a1221(i)
      a1117(i)=a1331(i)-a1221(i)
      a2113(i)=a2331(i)+a2221(i)
      a2117(i)=a2331(i)-a2221(i)
      a3113(i)=a3331(i)+a3221(i)
      a3117(i)=a3331(i)-a3221(i)
   40 continue
      do 50 i=lft,llt
      px1(i)= a1111(i)+a1113(i)
      px2(i)=-a1111(i)+a1113(i)
      px3(i)=-a1111(i)+a1117(i)
      px4(i)= a1111(i)+a1117(i)
      py1(i)= a2111(i)+a2113(i)
      py2(i)=-a2111(i)+a2113(i)
      py3(i)=-a2111(i)+a2117(i)
      py4(i)= a2111(i)+a2117(i)
      pz1(i)= a3111(i)+a3113(i)
      pz2(i)=-a3111(i)+a3113(i)
      pz3(i)=-a3111(i)+a3117(i)
      pz4(i)= a3111(i)+a3117(i)
   50 continue
      do 90 i=lft,llt
      a1115(i)=ai11(i)*p15
      a2115(i)=ai21(i)*p15
      a3115(i)=ai31(i)*p15
      a1225(i)=ai12(i)*p25
      a2225(i)=ai22(i)*p25
      a3225(i)=ai32(i)*p25
      a1113(i)=a1331(i)-a1225(i)
      a1117(i)=a1331(i)+a1225(i)
      a2113(i)=a2331(i)-a2225(i)
      a2117(i)=a2331(i)+a2225(i)
      a3113(i)=a3331(i)-a3225(i)
      a3117(i)=a3331(i)+a3225(i)
      px5(i)= a1115(i)-a1113(i)
      px6(i)=-a1115(i)-a1113(i)
      px7(i)=-a1115(i)-a1117(i)
      px8(i)= a1115(i)-a1117(i)
      py5(i)= a2115(i)-a2113(i)
      py6(i)=-a2115(i)-a2113(i)
      py7(i)=-a2115(i)-a2117(i)
      py8(i)= a2115(i)-a2117(i)
      pz5(i)= a3115(i)-a3113(i)
      pz6(i)=-a3115(i)-a3113(i)
      pz7(i)=-a3115(i)-a3117(i)
      pz8(i)= a3115(i)-a3117(i)
   90 continue
      return
      end
      subroutine basisf(p1,p2,p3,irl,t)
c     implicit double precision (a-h,o-z)                                    dp
      common/ssbsis/h(8,5,5),pr(8,5,5),ps(8,5,5),pt(8,5,5),ipt,
     1 nip,wgts(5,5),zeta(5,5)
      dimension p1(1),p2(1),p3(1)
      if (irl.eq.0) then
      do 10 i=1,8
      p1(i)=pr(i,ipt,nip)
      p2(i)=ps(i,ipt,nip)
   10 p3(i)=pt(i,ipt,nip)
      else
      tp=1.0+t
      tm=1.0-t
      p1(1)=-.125*tm
      p1(2)=-p1(1)
      p1(3)= .125*tm
      p1(4)=-p1(3)
      p1(5)=-.125*tp
      p1(6)=-p1(5)
      p1(7)= .125*tp
      p1(8)=-p1(7)
      p2(1)=-.125*tm
      p2(2)=-.125*tm
      p2(3)=-p2(2)
      p2(4)=-p2(1)
      p2(5)=-.125*tp
      p2(6)=-.125*tp
      p2(7)=-p2(6)
      p2(8)=-p2(5)
      p3(1)=-.125
      p3(2)=-.125
      p3(3)=-.125
      p3(4)=-.125
      p3(5)=-p3(1)
      p3(6)=-p3(2)
      p3(7)=-p3(3)
      p3(8)=-p3(4)
      endif
      return
      end
      subroutine felts
c     implicit double precision (a-h,o-z)                                    dp
c
c     compute largest area for characteristic length calculation
c
      common/aux9/vlrho(128),voln(128)
      common/aux8/
     & x1(128),x2(128),x3(128),x4(128),
     & x5(128),x6(128),x7(128),x8(128),
     & y1(128),y2(128),y3(128),y4(128),
     & y5(128),y6(128),y7(128),y8(128),
     & z1(128),z2(128),z3(128),z4(128),
     & z5(128),z6(128),z7(128),z8(128)
      common/aux32/areal(128),aream(128),at(128)
      common/aux34/xioff(128),dx(128)
      common/aux36/lft,llt
c
      do 10 i=lft,llt
      xioff(i)=1.0
      areal(i)=1.e20
      aream(i)=0.0
      x13=x3(i)-x1(i)
      x24=x4(i)-x2(i)
      y13=y3(i)-y1(i)
      y24=y4(i)-y2(i)
      z13=z3(i)-z1(i)
      z24=z4(i)-z2(i)
      fs1=x13-x24
      ft1=x13+x24
      fs2=y13-y24
      ft2=y13+y24
      fs3=z13-z24
      ft3=z13+z24
      e=fs1*fs1+fs2*fs2+fs3*fs3
      f=fs1*ft1+fs2*ft2+fs3*ft3
      g=ft1*ft1+ft2*ft2+ft3*ft3
      atest=e*g-f*f
      aream(i)=  max(atest,aream(i))
   10 areal(i)=  min(atest,areal(i))
      do 20 i=lft,llt
      x13=x7(i)-x5(i)
      x24=x8(i)-x6(i)
      y13=y7(i)-y5(i)
      y24=y8(i)-y6(i)
      z13=z7(i)-z5(i)
      z24=z8(i)-z6(i)
      fs1=x13-x24
      ft1=x13+x24
      fs2=y13-y24
      ft2=y13+y24
      fs3=z13-z24
      ft3=z13+z24
      e=fs1*fs1+fs2*fs2+fs3*fs3
      f=fs1*ft1+fs2*ft2+fs3*ft3
      g=ft1*ft1+ft2*ft2+ft3*ft3
      atest=e*g-f*f
      aream(i)=  max(atest,aream(i))
   20 areal(i)=  min(atest,areal(i))
      do 30 i=lft,llt
      x13=x6(i)-x1(i)
      x24=x5(i)-x2(i)
      y13=y6(i)-y1(i)
      y24=y5(i)-y2(i)
      z13=z6(i)-z1(i)
      z24=z5(i)-z2(i)
      fs1=x13-x24
      ft1=x13+x24
      fs2=y13-y24
      ft2=y13+y24
      fs3=z13-z24
      ft3=z13+z24
      e=fs1*fs1+fs2*fs2+fs3*fs3
      f=fs1*ft1+fs2*ft2+fs3*ft3
      g=ft1*ft1+ft2*ft2+ft3*ft3
      atest=e*g-f*f
      aream(i)=  max(atest,aream(i))
   30 areal(i)=  min(atest,areal(i))
      do 40 i=lft,llt
      x13=x7(i)-x2(i)
      x24=x6(i)-x3(i)
      y13=y7(i)-y2(i)
      y24=y6(i)-y3(i)
      z13=z7(i)-z2(i)
      z24=z6(i)-z3(i)
      fs1=x13-x24
      ft1=x13+x24
      fs2=y13-y24
      ft2=y13+y24
      fs3=z13-z24
      ft3=z13+z24
      e=fs1*fs1+fs2*fs2+fs3*fs3
      f=fs1*ft1+fs2*ft2+fs3*ft3
      g=ft1*ft1+ft2*ft2+ft3*ft3
      atest=e*g-f*f
      aream(i)=  max(atest,aream(i))
   40 areal(i)=  min(atest,areal(i))
      do 50 i=lft,llt
      x13=x8(i)-x3(i)
      x24=x7(i)-x4(i)
      y13=y8(i)-y3(i)
      y24=y7(i)-y4(i)
      z13=z8(i)-z3(i)
      z24=z7(i)-z4(i)
      fs1=x13-x24
      ft1=x13+x24
      fs2=y13-y24
      ft2=y13+y24
      fs3=z13-z24
      ft3=z13+z24
      e=fs1*fs1+fs2*fs2+fs3*fs3
      f=fs1*ft1+fs2*ft2+fs3*ft3
      g=ft1*ft1+ft2*ft2+ft3*ft3
      atest=e*g-f*f
      aream(i)=  max(atest,aream(i))
   50 areal(i)=  min(atest,areal(i))
      do 60 i=lft,llt
      x13=x5(i)-x4(i)
      x24=x8(i)-x1(i)
      y13=y5(i)-y4(i)
      y24=y8(i)-y1(i)
      z13=z5(i)-z4(i)
      z24=z8(i)-z1(i)
      fs1=x13-x24
      ft1=x13+x24
      fs2=y13-y24
      ft2=y13+y24
      fs3=z13-z24
      ft3=z13+z24
      e=fs1*fs1+fs2*fs2+fs3*fs3
      f=fs1*ft1+fs2*ft2+fs3*ft3
      g=ft1*ft1+ft2*ft2+ft3*ft3
      atest=e*g-f*f
      aream(i)=  max(atest,aream(i))
      areal(i)=  min(atest,areal(i))
      at(i)=.0001*aream(i)
   60 dx(i)=32.*voln(i)/sqrt(aream(i))
      do 80 i=lft,llt
   80 if (areal(i).lt.at(i)) xioff(i)=0.0
c
      return
c
      end
      subroutine tsblkq (ntshel)
c     implicit double precision (a-h,o-z)                                    dp
      common/bk02/iburn,dt1,dt2,isdo
      common/bk12/b12,b2,b3
      common/bk20/idummy(10),ndum
      common/bk25/iflg,dfavg,detavg,davg,ielmtc,ityptc
      common/aux9/vlrho(128),vol(128)
      common/aux15/qp(128),specen(128),dvol(128),volold(128)
      common/aux18/dd(128),df(128)
      common/aux34/xioff(128),dx(128)
      common/aux35/rho(128),cxx(128),q1(128),cx(128)
      common/aux36/lft,llt
      common/aux37/ad(128),vol3rd(128),qx(128),dtx(128)
      common/sound/sndspd,sndsp(128),diagm(128),sarea(128),dxl(128)
      character*4 mess                                                  vax75
      common/aux38/mess
      dimension ntshel(*)
      rhoi=1./rho(lft)
      b12r=b12*rho(lft)
      b2r=b2*rho(lft)
      ss2=rhoi*sndspd
      ss1=sqrt(ss2)
      do 10 i=lft,llt
      q1(i)=ss2
   10 cx(i)=ss1
      do 30 i=lft,llt
      dtx(i)=dx(i)/cx(i)
   30 cxx(i)=xioff(i)*cx(i)
      do 40 i=lft,llt
   40 vol3rd(i)=2.*vol(i)**.33333333333333
      do 60 i=lft,llt
   60 dt2=  min(dtx(i),dt2)
      if (mess.ne.'sw2.') return
      do 70 i=lft,llt
      if (dt2.eq.dtx(i)) then
      ielmtc=128*(ndum-1)+i
      ielmtc=ntshel(ielmtc)
      ityptc=5
      endif
   70 continue
      return
      end
      subroutine forc0(e,iblkt)
c     implicit double precision (a-h,o-z)                                    dp
      common/aux7/
     1 p11(128),p12(128),p13(128),p14(128),
     2 p15(128),p16(128),p17(128),p18(128),
     3 p21(128),p22(128),p23(128),p24(128),
     4 p25(128),p26(128),p27(128),p28(128),
     5 p31(128),p32(128),p33(128),p34(128),
     6 p35(128),p36(128),p37(128),p38(128)
      common/aux01/
     &ep11(128),ep21(128),ep31(128),ep17(128),ep27(128),ep37(128),
     &ep12(128),ep22(128),ep32(128),ep18(128),ep28(128),ep38(128),
     &ep13(128),ep23(128),ep33(128),ep15(128),ep25(128),ep35(128),
     &ep14(128),ep24(128),ep34(128),ep16(128),ep26(128),ep36(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux36/lft,llt
      common/sorter/nnc,lczc,
     & ns11,ns12,ns13,ns14,ns15,ns16,ns17,
     & nh11,nh12,nh13,nh14,nh15,nh16,nh17,
     & nt11,nt12,nt13,nt14,nt15,nt16,nt17,
     & nb11,nb12,nb13,nb14,nb15,nb16,nb17
c
      dimension e(3,1),iblkt(*)
c
      do 30 i=lft,llt
      ep11(i)=ep11(i)+p11(i)
      ep21(i)=ep21(i)+p21(i)
      ep31(i)=ep31(i)+p31(i)
      ep17(i)=ep17(i)+p17(i)
      ep27(i)=ep27(i)+p27(i)
      ep37(i)=ep37(i)+p37(i)
      ep12(i)=ep12(i)+p12(i)
      ep22(i)=ep22(i)+p22(i)
      ep32(i)=ep32(i)+p32(i)
      ep18(i)=ep18(i)+p18(i)
      ep28(i)=ep28(i)+p28(i)
      ep38(i)=ep38(i)+p38(i)
      ep13(i)=ep13(i)+p13(i)
      ep23(i)=ep23(i)+p23(i)
      ep33(i)=ep33(i)+p33(i)
      ep15(i)=ep15(i)+p15(i)
      ep25(i)=ep25(i)+p25(i)
      ep35(i)=ep35(i)+p35(i)
      ep14(i)=ep14(i)+p14(i)
      ep24(i)=ep24(i)+p24(i)
      ep34(i)=ep34(i)+p34(i)
      ep16(i)=ep16(i)+p16(i)
      ep26(i)=ep26(i)+p26(i)
   30 ep36(i)=ep36(i)+p36(i)
      do 180 n=1,nnc
      lcn=lczc+n
      i0 =iblkt(lcn)
      i1 =iblkt(lcn+1)-1
cdir$ ivdep
      do 130 i=i0,i1
      e(1,ix1(i))=e(1,ix1(i))+ep11(i)
      e(2,ix1(i))=e(2,ix1(i))+ep21(i)
      e(3,ix1(i))=e(3,ix1(i))+ep31(i)
      e(1,ix2(i))=e(1,ix2(i))+ep12(i)
      e(2,ix2(i))=e(2,ix2(i))+ep22(i)
      e(3,ix2(i))=e(3,ix2(i))+ep32(i)
      e(1,ix3(i))=e(1,ix3(i))+ep13(i)
      e(2,ix3(i))=e(2,ix3(i))+ep23(i)
      e(3,ix3(i))=e(3,ix3(i))+ep33(i)
      e(1,ix4(i))=e(1,ix4(i))+ep14(i)
      e(2,ix4(i))=e(2,ix4(i))+ep24(i)
      e(3,ix4(i))=e(3,ix4(i))+ep34(i)
      e(1,ix5(i))=e(1,ix5(i))+ep15(i)
      e(2,ix5(i))=e(2,ix5(i))+ep25(i)
      e(3,ix5(i))=e(3,ix5(i))+ep35(i)
      e(1,ix6(i))=e(1,ix6(i))+ep16(i)
      e(2,ix6(i))=e(2,ix6(i))+ep26(i)
      e(3,ix6(i))=e(3,ix6(i))+ep36(i)
      e(1,ix7(i))=e(1,ix7(i))+ep17(i)
      e(2,ix7(i))=e(2,ix7(i))+ep27(i)
      e(3,ix7(i))=e(3,ix7(i))+ep37(i)
      e(1,ix8(i))=e(1,ix8(i))+ep18(i)
      e(2,ix8(i))=e(2,ix8(i))+ep28(i)
      e(3,ix8(i))=e(3,ix8(i))+ep38(i)
  130 continue
  180 continue
      return
      end
      subroutine tshgmd
c     implicit double precision (a-h,o-z)                                    dp
c
      common/bk12/b12,b2,caq
      common/aux9/vlrho(128),vol(128)
      common/aux7/
     1 p11(128),p12(128),p13(128),p14(128),
     2 p15(128),p16(128),p17(128),p18(128),
     3 p21(128),p22(128),p23(128),p24(128),
     4 p25(128),p26(128),p27(128),p28(128),
     5 p31(128),p32(128),p33(128),p34(128),
     6 p35(128),p36(128),p37(128),p38(128)
      common/aux18/fac(128),df(128)
      common/aux32/
     &hxap(128),hxam(128),hxbp(128),hxbm(128),hyap(128),
     &hyam(128),hybp(128),hybm(128),hzap(128),hzam(128),hzbp(128),
     &hzbm(128),hx1(128),hx2(128),hx3(128),hx4(128),hy1(128),
     &hy2(128),hy3(128),hy4(128),hz1(128),hz2(128),hz3(128),
     &hz4(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux35/rho(128),cxx(128),fcl(128),fcq(128)
      common/aux36/lft,llt
      common/aux37/ad(128),vol3rd(128),qx(128),dtx(128)
      data lvct/128/
c
      if (caq.eq.0.0) go to 50
c
      caqp25=.250*caq*rho(lft)
      caq100=100.*caq
      do 10 i=lft,llt
   10 fac(i)=caqp25*vol3rd(i)*vol3rd(i)
      do 20 i=lft,llt
      fcl(i)=fac(i)*cxx(i)
   20 fcq(i)=fac(i)*caq100
c
      call hgxts
c
      do 30 i=lft,llt
      hxap(i)=hx1(i)+hx4(i)
      hxam(i)=hx1(i)-hx4(i)
      hxbp(i)=hx2(i)+hx3(i)
      hxbm(i)=hx2(i)-hx3(i)
      hyap(i)=hy1(i)+hy4(i)
      hyam(i)=hy1(i)-hy4(i)
      hybp(i)=hy2(i)+hy3(i)
      hybm(i)=hy2(i)-hy3(i)
      hzap(i)=hz1(i)+hz4(i)
      hzam(i)=hz1(i)-hz4(i)
      hzbp(i)=hz2(i)+hz3(i)
   30 hzbm(i)=hz2(i)-hz3(i)
      do 40 i=lft,llt
      p11(i)=-hxap(i)-hxbp(i)
      p12(i)=hxap(i)-hxbm(i)
      p13(i)=-hxap(i)+hxbp(i)
      p14(i)=hxap(i)+hxbm(i)
      p15(i)=-hxam(i)+hxbp(i)
      p16(i)=hxam(i)+hxbm(i)
      p17(i)=-hxam(i)-hxbp(i)
      p18(i)=hxam(i)-hxbm(i)
      p21(i)=-hyap(i)-hybp(i)
      p22(i)=hyap(i)-hybm(i)
      p23(i)=-hyap(i)+hybp(i)
      p24(i)=hyap(i)+hybm(i)
      p25(i)=-hyam(i)+hybp(i)
      p26(i)=hyam(i)+hybm(i)
      p27(i)=-hyam(i)-hybp(i)
      p28(i)=hyam(i)-hybm(i)
      p31(i)=-hzap(i)-hzbp(i)
      p32(i)=hzap(i)-hzbm(i)
      p33(i)=-hzap(i)+hzbp(i)
      p34(i)=hzap(i)+hzbm(i)
      p35(i)=-hzam(i)+hzbp(i)
      p36(i)=hzam(i)+hzbm(i)
      p37(i)=-hzam(i)-hzbp(i)
   40 p38(i)=hzam(i)-hzbm(i)
      return
   50 nrng=24*lvct
      do 60 i=1,nrng
   60 p11(i)=0.0
      return
      end
      subroutine hgxts
c     implicit double precision (a-h,o-z)                                    dp
      common/aux10/
     1 px1(128),px2(128),px3(128),px4(128),
     & px5(128),px6(128),px7(128),px8(128),
     2 py1(128),py2(128),py3(128),py4(128),
     & py5(128),py6(128),py7(128),py8(128),
     3 pz1(128),pz2(128),pz3(128),pz4(128),
     & pz5(128),pz6(128),pz7(128),pz8(128),
     4 vx1(128),vx2(128),vx3(128),vx4(128),
     5 vx5(128),vx6(128),vx7(128),vx8(128),
     6 vy1(128),vy2(128),vy3(128),vy4(128),
     7 vy5(128),vy6(128),vy7(128),vy8(128),
     8 vz1(128),vz2(128),vz3(128),vz4(128),
     9 vz5(128),vz6(128),vz7(128),vz8(128)
      common/aux32/
     &hgx1(128),hgx2(128),hgx3(128),hgx4(128),hgy1(128),
     &hgy2(128),hgy3(128),hgy4(128),hgz1(128),hgz2(128),hgz3(128),
     &hgz4(128),hx1(128),hx2(128),hx3(128),hx4(128),hy1(128),
     &hy2(128),hy3(128),hy4(128),hz1(128),hz2(128),hz3(128),
     &hz4(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux35/rho(128),cxx(128),fcl(128),fcq(128)
      common/aux36/lft,llt
c
      dimension vx3478(1),vx2358(1),vx1467(1),vx1256(1),
     1          vy3478(1),vy2358(1),vy1467(1),vy1256(1),
     2          vz3478(1),vz2358(1),vz1467(1),vz1256(1)
c
      equivalence (hx1,vx3478),(hx2,vx2358),(hx3,vx1467),(hx4,vx1256),
     1            (hy1,vy3478),(hy2,vy2358),(hy3,vy1467),(hy4,vy1256),
     2            (hz1,vz3478),(hz2,vz2358),(hz3,vz1467),(hz4,vz1256)
c
      do 10 i=lft,llt
      vx3478(i)=vx3(i)-vx4(i)-vx7(i)+vx8(i)
      vx2358(i)=vx2(i)-vx3(i)-vx5(i)+vx8(i)
      vx1467(i)=vx1(i)-vx4(i)-vx6(i)+vx7(i)
      vx1256(i)=vx1(i)-vx2(i)-vx5(i)+vx6(i)
      vy3478(i)=vy3(i)-vy4(i)-vy7(i)+vy8(i)
      vy2358(i)=vy2(i)-vy3(i)-vy5(i)+vy8(i)
      vy1467(i)=vy1(i)-vy4(i)-vy6(i)+vy7(i)
      vy1256(i)=vy1(i)-vy2(i)-vy5(i)+vy6(i)
      vz3478(i)=vz3(i)-vz4(i)-vz7(i)+vz8(i)
      vz2358(i)=vz2(i)-vz3(i)-vz5(i)+vz8(i)
      vz1467(i)=vz1(i)-vz4(i)-vz6(i)+vz7(i)
   10 vz1256(i)=vz1(i)-vz2(i)-vz5(i)+vz6(i)
      do 20 i=lft,llt
      hgx1(i)=vx1467(i)-vx2358(i)
      hgx2(i)=vx1467(i)+vx2358(i)
      hgx3(i)=vx1256(i)-vx3478(i)
      hgx4(i)=vx1256(i)+vx3478(i)
      hgy1(i)=vy1467(i)-vy2358(i)
      hgy2(i)=vy1467(i)+vy2358(i)
      hgy3(i)=vy1256(i)-vy3478(i)
      hgy4(i)=vy1256(i)+vy3478(i)
      hgz1(i)=vz1467(i)-vz2358(i)
      hgz2(i)=vz1467(i)+vz2358(i)
      hgz3(i)=vz1256(i)-vz3478(i)
   20 hgz4(i)=vz1256(i)+vz3478(i)
      do 30 i=lft,llt
      hx1(i)=hgx1(i)*(fcl(i)+abs(hgx1(i))*fcq(i))
      hx2(i)=hgx2(i)*(fcl(i)+abs(hgx2(i))*fcq(i))
      hx3(i)=hgx3(i)*(fcl(i)+abs(hgx3(i))*fcq(i))
      hx4(i)=hgx4(i)*(fcl(i)+abs(hgx4(i))*fcq(i))
      hy1(i)=hgy1(i)*(fcl(i)+abs(hgy1(i))*fcq(i))
      hy2(i)=hgy2(i)*(fcl(i)+abs(hgy2(i))*fcq(i))
      hy3(i)=hgy3(i)*(fcl(i)+abs(hgy3(i))*fcq(i))
      hy4(i)=hgy4(i)*(fcl(i)+abs(hgy4(i))*fcq(i))
      hz1(i)=hgz1(i)*(fcl(i)+abs(hgz1(i))*fcq(i))
      hz2(i)=hgz2(i)*(fcl(i)+abs(hgz2(i))*fcq(i))
      hz3(i)=hgz3(i)*(fcl(i)+abs(hgz3(i))*fcq(i))
   30 hz4(i)=hgz4(i)*(fcl(i)+abs(hgz4(i))*fcq(i))
      return
      end
      subroutine tshgfb
c     implicit double precision (a-h,o-z)                                    dp
      common/bk12/b12,b2,caq
      common/aux7/
     1 p11(128),p12(128),p13(128),p14(128),
     2 p15(128),p16(128),p17(128),p18(128),
     3 p21(128),p22(128),p23(128),p24(128),
     4 p25(128),p26(128),p27(128),p28(128),
     5 p31(128),p32(128),p33(128),p34(128),
     6 p35(128),p36(128),p37(128),p38(128)
      common/aux8/
     & x1(128),x2(128),x3(128),x4(128),
     & x5(128),x6(128),x7(128),x8(128),
     & y1(128),y2(128),y3(128),y4(128),
     & y5(128),y6(128),y7(128),y8(128),
     & z1(128),z2(128),z3(128),z4(128),
     & z5(128),z6(128),z7(128),z8(128)
      common/aux9/vlrho(128),vol(128)
      common/aux10/
     1 px1(128),px2(128),px3(128),px4(128),
     & px5(128),px6(128),px7(128),px8(128),
     2 py1(128),py2(128),py3(128),py4(128),
     & py5(128),py6(128),py7(128),py8(128),
     3 pz1(128),pz2(128),pz3(128),pz4(128),
     & pz5(128),pz6(128),pz7(128),pz8(128),
     4 vx1(128),vx2(128),vx3(128),vx4(128),
     5 vx5(128),vx6(128),vx7(128),vx8(128),
     6 vy1(128),vy2(128),vy3(128),vy4(128),
     7 vy5(128),vy6(128),vy7(128),vy8(128),
     8 vz1(128),vz2(128),vz3(128),vz4(128),
     9 vz5(128),vz6(128),vz7(128),vz8(128)
      common/aux14/
     & sv11(128),sv21(128),sv31(128),sv41(128),
     & sv51(128),sv61(128),sv71(128),sv81(128),
     & sv12(128),sv22(128),sv32(128),sv42(128),
     & sv52(128),sv62(128),sv72(128),sv82(128),
     & sv13(128),sv23(128),sv33(128),sv43(128),
     & sv53(128),sv63(128),sv73(128),sv83(128),
     & sv14(128),sv24(128),sv34(128),sv44(128),
     & sv54(128),sv64(128),sv74(128),sv84(128)
      common/aux18/dd(128),df(128)
      common/aux32/
     &hgx1(128),hgx2(128),hgx3(128),hgx4(128),hgy1(128),hgy2(128),
     &hgy3(128),hgy4(128),hgz1(128),hgz2(128),hgz3(128),hgz4(128),
     &hx1(128) ,hx2(128) ,hx3(128) ,hx4(128) ,hy1(128) ,hy2(128) ,
     &hy3(128) ,hy4(128) ,hz1(128) ,hz2(128) ,hz3(128) ,hz4(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     &             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux35/rho(128),cxx(128),fcl(128),fac(128)
      common/aux36/lft,llt
      common/aux37/ad(128),vol3rd(128),qx(128),dtx(128)
c
      dimension x3478(1),x2358(1),x1467(1),x1256(1),
     &          y3478(1),y2358(1),y1467(1),y1256(1),
     &          z3478(1),z2358(1),z1467(1),z1256(1)
      equivalence (hx1,x3478),(hx2,x2358),(hx3,x1467),(hx4,x1256),
     &            (hy1,y3478),(hy2,y2358),(hy3,y1467),(hy4,y1256),
     &            (hz1,z3478),(hz2,z2358),(hz3,z1467),(hz4,z1256)
      data lvct/128/
c
c     if hourglass coefficient equals zero, zero p
c
      if(caq.eq.0) go to 120
c
      do 10 i=lft,llt
      x3478(i)=x3(i)-x4(i)-x7(i)+x8(i)
      x2358(i)=x2(i)-x3(i)-x5(i)+x8(i)
      x1467(i)=x1(i)-x4(i)-x6(i)+x7(i)
      x1256(i)=x1(i)-x2(i)-x5(i)+x6(i)
      y3478(i)=y3(i)-y4(i)-y7(i)+y8(i)
      y2358(i)=y2(i)-y3(i)-y5(i)+y8(i)
      y1467(i)=y1(i)-y4(i)-y6(i)+y7(i)
      y1256(i)=y1(i)-y2(i)-y5(i)+y6(i)
      z3478(i)=z3(i)-z4(i)-z7(i)+z8(i)
      z2358(i)=z2(i)-z3(i)-z5(i)+z8(i)
      z1467(i)=z1(i)-z4(i)-z6(i)+z7(i)
   10 z1256(i)=z1(i)-z2(i)-z5(i)+z6(i)
      do 20 i=lft,llt
      hgx1(i)=x1467(i)-x2358(i)
      hgx2(i)=x1467(i)+x2358(i)
      hgx3(i)=x1256(i)-x3478(i)
      hgx4(i)=x1256(i)+x3478(i)
      hgy1(i)=y1467(i)-y2358(i)
      hgy2(i)=y1467(i)+y2358(i)
      hgy3(i)=y1256(i)-y3478(i)
      hgy4(i)=y1256(i)+y3478(i)
      hgz1(i)=z1467(i)-z2358(i)
      hgz2(i)=z1467(i)+z2358(i)
      hgz3(i)=z1256(i)-z3478(i)
   20 hgz4(i)=z1256(i)+z3478(i)
      do 30 i=lft,llt
      sv11(i)= 1.-hgx1(i)*px1(i)-hgy1(i)*py1(i)-hgz1(i)*pz1(i)
      sv21(i)=-1.-hgx1(i)*px2(i)-hgy1(i)*py2(i)-hgz1(i)*pz2(i)
      sv31(i)= 1.-hgx1(i)*px3(i)-hgy1(i)*py3(i)-hgz1(i)*pz3(i)
      sv41(i)=-1.-hgx1(i)*px4(i)-hgy1(i)*py4(i)-hgz1(i)*pz4(i)
      sv51(i)= 2.-sv31(i)
      sv61(i)=-2.-sv41(i)
      sv71(i)= 2.-sv11(i)
      sv81(i)=-2.-sv21(i)
      sv12(i)= 1.-hgx2(i)*px1(i)-hgy2(i)*py1(i)-hgz2(i)*pz1(i)
      sv22(i)= 1.-hgx2(i)*px2(i)-hgy2(i)*py2(i)-hgz2(i)*pz2(i)
      sv32(i)=-1.-hgx2(i)*px3(i)-hgy2(i)*py3(i)-hgz2(i)*pz3(i)
      sv42(i)=-1.-hgx2(i)*px4(i)-hgy2(i)*py4(i)-hgz2(i)*pz4(i)
      sv52(i)=-2.-sv32(i)
      sv62(i)=-2.-sv42(i)
      sv72(i)= 2.-sv12(i)
   30 sv82(i)= 2.-sv22(i)
      do 34 i=lft,llt
      sv13(i)= 1.-hgx3(i)*px1(i)-hgy3(i)*py1(i)-hgz3(i)*pz1(i)
      sv23(i)=-1.-hgx3(i)*px2(i)-hgy3(i)*py2(i)-hgz3(i)*pz2(i)
      sv33(i)=-1.-hgx3(i)*px3(i)-hgy3(i)*py3(i)-hgz3(i)*pz3(i)
      sv43(i)= 1.-hgx3(i)*px4(i)-hgy3(i)*py4(i)-hgz3(i)*pz4(i)
      sv53(i)=-2.-sv33(i)
      sv63(i)= 2.-sv43(i)
      sv73(i)= 2.-sv13(i)
      sv83(i)=-2.-sv23(i)
      sv14(i)= 1.-hgx4(i)*px1(i)-hgy4(i)*py1(i)-hgz4(i)*pz1(i)
      sv24(i)=-1.-hgx4(i)*px2(i)-hgy4(i)*py2(i)-hgz4(i)*pz2(i)
      sv34(i)= 1.-hgx4(i)*px3(i)-hgy4(i)*py3(i)-hgz4(i)*pz3(i)
      sv44(i)=-1.-hgx4(i)*px4(i)-hgy4(i)*py4(i)-hgz4(i)*pz4(i)
      sv54(i)=-sv34(i)
      sv64(i)=-sv44(i)
      sv74(i)=-sv14(i)
   34 sv84(i)=-sv24(i)
      do 40 i=lft,llt
      hx1(i)=vx1(i)*sv11(i)+vx2(i)*sv21(i)+vx3(i)*sv31(i)+vx4(i)*sv41(i)
     &      +vx5(i)*sv51(i)+vx6(i)*sv61(i)+vx7(i)*sv71(i)+vx8(i)*sv81(i)
      hx2(i)=vx1(i)*sv12(i)+vx2(i)*sv22(i)+vx3(i)*sv32(i)+vx4(i)*sv42(i)
     &      +vx5(i)*sv52(i)+vx6(i)*sv62(i)+vx7(i)*sv72(i)+vx8(i)*sv82(i)
      hx3(i)=vx1(i)*sv13(i)+vx2(i)*sv23(i)+vx3(i)*sv33(i)+vx4(i)*sv43(i)
     &      +vx5(i)*sv53(i)+vx6(i)*sv63(i)+vx7(i)*sv73(i)+vx8(i)*sv83(i)
   40 hx4(i)=vx1(i)*sv14(i)+vx2(i)*sv24(i)+vx3(i)*sv34(i)+vx4(i)*sv44(i)
     &      +vx5(i)*sv54(i)+vx6(i)*sv64(i)+vx7(i)*sv74(i)+vx8(i)*sv84(i)
      do 50 i=lft,llt
      hy1(i)=vy1(i)*sv11(i)+vy2(i)*sv21(i)+vy3(i)*sv31(i)+vy4(i)*sv41(i)
     &      +vy5(i)*sv51(i)+vy6(i)*sv61(i)+vy7(i)*sv71(i)+vy8(i)*sv81(i)
      hy2(i)=vy1(i)*sv12(i)+vy2(i)*sv22(i)+vy3(i)*sv32(i)+vy4(i)*sv42(i)
     &      +vy5(i)*sv52(i)+vy6(i)*sv62(i)+vy7(i)*sv72(i)+vy8(i)*sv82(i)
      hy3(i)=vy1(i)*sv13(i)+vy2(i)*sv23(i)+vy3(i)*sv33(i)+vy4(i)*sv43(i)
     &      +vy5(i)*sv53(i)+vy6(i)*sv63(i)+vy7(i)*sv73(i)+vy8(i)*sv83(i)
   50 hy4(i)=vy1(i)*sv14(i)+vy2(i)*sv24(i)+vy3(i)*sv34(i)+vy4(i)*sv44(i)
     &      +vy5(i)*sv54(i)+vy6(i)*sv64(i)+vy7(i)*sv74(i)+vy8(i)*sv84(i)
      do 60 i=lft,llt
      hz1(i)=vz1(i)*sv11(i)+vz2(i)*sv21(i)+vz3(i)*sv31(i)+vz4(i)*sv41(i)
     &      +vz5(i)*sv51(i)+vz6(i)*sv61(i)+vz7(i)*sv71(i)+vz8(i)*sv81(i)
      hz2(i)=vz1(i)*sv12(i)+vz2(i)*sv22(i)+vz3(i)*sv32(i)+vz4(i)*sv42(i)
     &      +vz5(i)*sv52(i)+vz6(i)*sv62(i)+vz7(i)*sv72(i)+vz8(i)*sv82(i)
      hz3(i)=vz1(i)*sv13(i)+vz2(i)*sv23(i)+vz3(i)*sv33(i)+vz4(i)*sv43(i)
     &      +vz5(i)*sv53(i)+vz6(i)*sv63(i)+vz7(i)*sv73(i)+vz8(i)*sv83(i)
   60 hz4(i)=vz1(i)*sv14(i)+vz2(i)*sv24(i)+vz3(i)*sv34(i)+vz4(i)*sv44(i)
     &      +vz5(i)*sv54(i)+vz6(i)*sv64(i)+vz7(i)*sv74(i)+vz8(i)*sv84(i)
      caqp25=-.250*caq*rho(lft)
      do 70 i=lft,llt
   70 fac(i)=cxx(i)*caqp25*vol3rd(i)*vol3rd(i)/df(i)
      do 80 i=lft,llt
      hx1(i)=fac(i)*hx1(i)
      hx2(i)=fac(i)*hx2(i)
      hx3(i)=fac(i)*hx3(i)
      hx4(i)=fac(i)*hx4(i)
      hy1(i)=fac(i)*hy1(i)
      hy2(i)=fac(i)*hy2(i)
      hy3(i)=fac(i)*hy3(i)
      hy4(i)=fac(i)*hy4(i)
      hz1(i)=fac(i)*hz1(i)
      hz2(i)=fac(i)*hz2(i)
      hz3(i)=fac(i)*hz3(i)
   80 hz4(i)=fac(i)*hz4(i)
      do 90 i=lft,llt
      p11(i)=hx1(i)*sv11(i)+hx2(i)*sv12(i)+hx3(i)*sv13(i)+hx4(i)*sv14(i)
      p12(i)=hx1(i)*sv21(i)+hx2(i)*sv22(i)+hx3(i)*sv23(i)+hx4(i)*sv24(i)
      p13(i)=hx1(i)*sv31(i)+hx2(i)*sv32(i)+hx3(i)*sv33(i)+hx4(i)*sv34(i)
      p14(i)=hx1(i)*sv41(i)+hx2(i)*sv42(i)+hx3(i)*sv43(i)+hx4(i)*sv44(i)
      p15(i)=hx1(i)*sv51(i)+hx2(i)*sv52(i)+hx3(i)*sv53(i)+hx4(i)*sv54(i)
      p16(i)=hx1(i)*sv61(i)+hx2(i)*sv62(i)+hx3(i)*sv63(i)+hx4(i)*sv64(i)
      p17(i)=hx1(i)*sv71(i)+hx2(i)*sv72(i)+hx3(i)*sv73(i)+hx4(i)*sv74(i)
   90 p18(i)=hx1(i)*sv81(i)+hx2(i)*sv82(i)+hx3(i)*sv83(i)+hx4(i)*sv84(i)
      do 100 i=lft,llt
      p21(i)=hy1(i)*sv11(i)+hy2(i)*sv12(i)+hy3(i)*sv13(i)+hy4(i)*sv14(i)
      p22(i)=hy1(i)*sv21(i)+hy2(i)*sv22(i)+hy3(i)*sv23(i)+hy4(i)*sv24(i)
      p23(i)=hy1(i)*sv31(i)+hy2(i)*sv32(i)+hy3(i)*sv33(i)+hy4(i)*sv34(i)
      p24(i)=hy1(i)*sv41(i)+hy2(i)*sv42(i)+hy3(i)*sv43(i)+hy4(i)*sv44(i)
      p25(i)=hy1(i)*sv51(i)+hy2(i)*sv52(i)+hy3(i)*sv53(i)+hy4(i)*sv54(i)
      p26(i)=hy1(i)*sv61(i)+hy2(i)*sv62(i)+hy3(i)*sv63(i)+hy4(i)*sv64(i)
      p27(i)=hy1(i)*sv71(i)+hy2(i)*sv72(i)+hy3(i)*sv73(i)+hy4(i)*sv74(i)
  100 p28(i)=hy1(i)*sv81(i)+hy2(i)*sv82(i)+hy3(i)*sv83(i)+hy4(i)*sv84(i)
      do 110 i=lft,llt
      p31(i)=hz1(i)*sv11(i)+hz2(i)*sv12(i)+hz3(i)*sv13(i)+hz4(i)*sv14(i)
      p32(i)=hz1(i)*sv21(i)+hz2(i)*sv22(i)+hz3(i)*sv23(i)+hz4(i)*sv24(i)
      p33(i)=hz1(i)*sv31(i)+hz2(i)*sv32(i)+hz3(i)*sv33(i)+hz4(i)*sv34(i)
      p34(i)=hz1(i)*sv41(i)+hz2(i)*sv42(i)+hz3(i)*sv43(i)+hz4(i)*sv44(i)
      p35(i)=hz1(i)*sv51(i)+hz2(i)*sv52(i)+hz3(i)*sv53(i)+hz4(i)*sv54(i)
      p36(i)=hz1(i)*sv61(i)+hz2(i)*sv62(i)+hz3(i)*sv63(i)+hz4(i)*sv64(i)
      p37(i)=hz1(i)*sv71(i)+hz2(i)*sv72(i)+hz3(i)*sv73(i)+hz4(i)*sv74(i)
  110 p38(i)=hz1(i)*sv81(i)+hz2(i)*sv82(i)+hz3(i)*sv83(i)+hz4(i)*sv84(i)
      return
c
  120 nrng=24*lvct
      do 130 i=1,nrng
  130 p11(i)=0.0
c
      return
      end
      subroutine forci(wgt,ipt)
c     implicit double precision (a-h,o-z)                                    dp
      common/aux9/vlrho(128),vol(128)
      common/aux10/
     & px1(128),px2(128),px3(128),px4(128),
     & px5(128),px6(128),px7(128),px8(128),
     & py1(128),py2(128),py3(128),py4(128),
     & py5(128),py6(128),py7(128),py8(128),
     & pz1(128),pz2(128),pz3(128),pz4(128),
     & pz5(128),pz6(128),pz7(128),pz8(128),
     & p11(128),p12(128),p13(128),p14(128),
     & p15(128),p16(128),p17(128),p18(128),
     & p21(128),p22(128),p23(128),p24(128),
     & p25(128),p26(128),p27(128),p28(128),
     & p31(128),p32(128),p33(128),p34(128),
     & p35(128),p36(128),p37(128),p38(128)
      common/aux11/po(128),
     &sgw1(128),sgw2(128),sgw3(128),sgw4(128),sgw5(128),sgw6(128),
     &sgv1(128),sgv2(128),sgv3(128),sgv4(128),sgv5(128),sgv6(128),
     &e11(128),e21(128),e31(128),e12(128),e22(128),e32(128),
     &e13(128),e23(128),e33(128),e14(128),e24(128),e34(128),
     &e15(128),e25(128),e35(128),e16(128),e26(128),e36(128),
     &e17(128),e27(128),e37(128),e18(128),e28(128),e38(128)
      common/aux14/
     1 sig1(128),sig2(128),sig3(128),sig4(128),
     2 sig5(128),sig6(128),epx1(128),epx2(128),epx3(128),
     3 epx4(128),epx5(128),epx6(128),aux(128,59)
      common/aux19/
     1 sign0(128),sign1(128),sign2(128),sign3(128),sign4(128),
     2 sign5(128),sign6(128)
      common/aux15/qp(128),specen(128),dvol(128),volold(128)
      common/aux01/
     &ep11(128),ep21(128),ep31(128),ep17(128),ep27(128),ep37(128),
     &ep12(128),ep22(128),ep32(128),ep18(128),ep28(128),ep38(128),
     &ep13(128),ep23(128),ep33(128),ep15(128),ep25(128),ep35(128),
     &ep14(128),ep24(128),ep34(128),ep16(128),ep26(128),ep36(128)
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     &             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/aux36/lft,llt
      common/presc/centpr(128)
c
      wgt2=4.*wgt
      third=-1./3.
      do 10 i=lft,llt
      vol(i)=wgt2*vol(i)
      sgv1(i)=(sign1(i)+sig1(i))*vol(i)
      sgv2(i)=(sign2(i)+sig2(i))*vol(i)
      sgv3(i)=(sign3(i)+sig3(i))*vol(i)
      sgv4(i)=(sign4(i)+sig4(i))*vol(i)
      sgv5(i)=(sign5(i)+sig5(i))*vol(i)
   10 sgv6(i)=(sign6(i)+sig6(i))*vol(i)
c
c     stress divergence
c
      do 110 i=lft,llt
      e11(i)=sgv1(i)*px1(i)+sgv4(i)*py1(i)+sgv6(i)*pz1(i)
      e21(i)=sgv2(i)*py1(i)+sgv4(i)*px1(i)+sgv5(i)*pz1(i)
      e31(i)=sgv3(i)*pz1(i)+sgv6(i)*px1(i)+sgv5(i)*py1(i)
      e12(i)=sgv1(i)*px2(i)+sgv4(i)*py2(i)+sgv6(i)*pz2(i)
      e22(i)=sgv2(i)*py2(i)+sgv4(i)*px2(i)+sgv5(i)*pz2(i)
      e32(i)=sgv3(i)*pz2(i)+sgv6(i)*px2(i)+sgv5(i)*py2(i)
      e13(i)=sgv1(i)*px3(i)+sgv4(i)*py3(i)+sgv6(i)*pz3(i)
      e23(i)=sgv2(i)*py3(i)+sgv4(i)*px3(i)+sgv5(i)*pz3(i)
      e33(i)=sgv3(i)*pz3(i)+sgv6(i)*px3(i)+sgv5(i)*py3(i)
      e14(i)=sgv1(i)*px4(i)+sgv4(i)*py4(i)+sgv6(i)*pz4(i)
      e24(i)=sgv2(i)*py4(i)+sgv4(i)*px4(i)+sgv5(i)*pz4(i)
      e34(i)=sgv3(i)*pz4(i)+sgv6(i)*px4(i)+sgv5(i)*py4(i)
      e15(i)=sgv1(i)*px5(i)+sgv4(i)*py5(i)+sgv6(i)*pz5(i)
      e25(i)=sgv2(i)*py5(i)+sgv4(i)*px5(i)+sgv5(i)*pz5(i)
      e35(i)=sgv3(i)*pz5(i)+sgv6(i)*px5(i)+sgv5(i)*py5(i)
      e16(i)=sgv1(i)*px6(i)+sgv4(i)*py6(i)+sgv6(i)*pz6(i)
      e26(i)=sgv2(i)*py6(i)+sgv4(i)*px6(i)+sgv5(i)*pz6(i)
      e36(i)=sgv3(i)*pz6(i)+sgv6(i)*px6(i)+sgv5(i)*py6(i)
      e17(i)=sgv1(i)*px7(i)+sgv4(i)*py7(i)+sgv6(i)*pz7(i)
      e27(i)=sgv2(i)*py7(i)+sgv4(i)*px7(i)+sgv5(i)*pz7(i)
      e37(i)=sgv3(i)*pz7(i)+sgv6(i)*px7(i)+sgv5(i)*py7(i)
      e18(i)=sgv1(i)*px8(i)+sgv4(i)*py8(i)+sgv6(i)*pz8(i)
      e28(i)=sgv2(i)*py8(i)+sgv4(i)*px8(i)+sgv5(i)*pz8(i)
      e38(i)=sgv3(i)*pz8(i)+sgv6(i)*px8(i)+sgv5(i)*py8(i)
  110 continue
      if (ipt.eq.1) then
      do 120 i=lft,llt
      ep11(i)=-e11(i)
      ep21(i)=-e21(i)
      ep31(i)=-e31(i)
      ep12(i)=-e12(i)
      ep22(i)=-e22(i)
      ep32(i)=-e32(i)
      ep13(i)=-e13(i)
      ep23(i)=-e23(i)
      ep33(i)=-e33(i)
      ep14(i)=-e14(i)
      ep24(i)=-e24(i)
      ep34(i)=-e34(i)
      ep15(i)=-e15(i)
      ep25(i)=-e25(i)
      ep35(i)=-e35(i)
      ep16(i)=-e16(i)
      ep26(i)=-e26(i)
      ep36(i)=-e36(i)
      ep17(i)=-e17(i)
      ep27(i)=-e27(i)
      ep37(i)=-e37(i)
      ep18(i)=-e18(i)
      ep28(i)=-e28(i)
      ep38(i)=-e38(i)
  120 continue
      else
      do 130 i=lft,llt
      ep11(i)=ep11(i)-e11(i)
      ep21(i)=ep21(i)-e21(i)
      ep31(i)=ep31(i)-e31(i)
      ep12(i)=ep12(i)-e12(i)
      ep22(i)=ep22(i)-e22(i)
      ep32(i)=ep32(i)-e32(i)
      ep13(i)=ep13(i)-e13(i)
      ep23(i)=ep23(i)-e23(i)
      ep33(i)=ep33(i)-e33(i)
      ep14(i)=ep14(i)-e14(i)
      ep24(i)=ep24(i)-e24(i)
      ep34(i)=ep34(i)-e34(i)
      ep15(i)=ep15(i)-e15(i)
      ep25(i)=ep25(i)-e25(i)
      ep35(i)=ep35(i)-e35(i)
      ep16(i)=ep16(i)-e16(i)
      ep26(i)=ep26(i)-e26(i)
      ep36(i)=ep36(i)-e36(i)
      ep17(i)=ep17(i)-e17(i)
      ep27(i)=ep27(i)-e27(i)
      ep37(i)=ep37(i)-e37(i)
      ep18(i)=ep18(i)-e18(i)
      ep28(i)=ep28(i)-e28(i)
      ep38(i)=ep38(i)-e38(i)
  130 continue
      endif
c
      return
      end













      subroutine gtp19 (p,q,r,s,temp,numlp,v,w,x,y,lft,llt)
c     implicit double precision (a-h,o-z)                                    dp
      common/double/iprec,ncpw,unit
      dimension n(128),p(2,*),q(2,*),r(2,*),s(2,*),v(*),w(*),
     & x(*),y(*),temp(*),factor(128)
      data tol/.000001/
c
      do 4 i=lft,llt
      n(i)=numlp
    4 continue
      do 20 m=2,numlp
      mm=numlp-m+2
      do 6 i=lft,llt
    6 factor(i)=temp(i)-p(1,mm)
      do 10 i=lft,llt
      fac0=nint(.5-sign(.5*unit,factor(i)))
      fac1=nint(1.-fac0)
      n(i)=n(i)*fac1+mm*fac0
   10 continue
   20 continue
      do 24 i=lft,llt
      ratio=(temp(i)-p(1,n(i)-1))/(p(1,n(i))-p(1,n(i)-1))
      v(i)=p(2,n(i)-1)+ratio*(p(2,n(i))-p(2,n(i)-1))
      w(i)=q(2,n(i)-1)+ratio*(q(2,n(i))-q(2,n(i)-1))
      x(i)=r(2,n(i)-1)+ratio*(r(2,n(i))-r(2,n(i)-1))
      y(i)=s(2,n(i)-1)+ratio*(s(2,n(i))-s(2,n(i)-1))
   24 continue
      return
      end



      subroutine itrpo(t,temp,cm,thrml,n)
c     implicit double precision (a-h,o-z)                                    dp
      dimension t(1),cm(48,1),thrml(1)
      do 10 l=2,n
      m=l-1
      if (temp.gt.t(l)) go to 10
      ratio=(temp-t(m))/(t(l)-t(m))
      go to 30
   10 continue
      m=m+1
   20 ratio=(temp-t(m-1))/(t(m)-t(m-1))
      m=m-1
   30 do 40 l=1,12
   40 thrml(l)=cm(m,l)+ratio*(cm(m+1,l)-cm(m,l))
      if (ratio.lt.1.05.and.ratio.gt.-.05) return
      write(13,50)
      write  ( *,50)
      call adios (2)
c
   50 format(/' temperatures out-of-range')
      end



      subroutine gtpcve(p,temp,numlp,v,lft,llt)
c     implicit double precision (a-h,o-z)                                    dp
      common/double/iprec,ncpw,unit
      dimension p(2,*),v(*),temp(*),n(128),factor(128)
c
      do 4 i=lft,llt
      n(i)=numlp
    4 continue
      do 20 m=2,numlp
      mm=numlp-m+2
      do 6 i=lft,llt
    6 factor(i)=temp(i)-p(1,mm)
      do 10 i=lft,llt
      ifac0=nint(.5-sign(.5*unit,factor(i)))
      ifac1=nint(1.-ifac0)
      n(i) =n(i)*ifac1+mm*ifac0
   10 continue
   20 continue
      do 24 i=lft,llt
      ratio=(temp(i)-p(1,n(i)-1))/(p(1,n(i))-p(1,n(i)-1))
      v(i)=p(2,n(i)-1)+ratio*(p(2,n(i))-p(2,n(i)-1))
   24 continue
      return
      end
      subroutine vyield(eps,sg,ep,ak,qh)
c     implicit double precision (a-h,o-z)                                    dp
c
c     vectorized subroutine for interpolating tabulated curve
c
      common/aux36/lft,llt
      common/double/iprec,ncpw,unit
      dimension xmult(128,9),epsj1(128),epsj(128),sgj1(128),
     1 sgj(128),factor(128),qhj1(128),qhj(128)
      dimension eps(1),sg(1),ep(1),ak(1),qh(1)
c
      do 10 i=3,8
      n=i-2
      if (eps(i).eq.0.) go to 20
   10 n=n+1
   20 npoint=n+1
c
      do 40 i=lft,llt
      epsj1(i)=0.
      epsj(i)=0.
      sgj1(i)=0.
      sgj(i)=0.
      xmult(i,1)=0.
   40 xmult(i,n+1)=1.
      do 60 j=2,n
      do 50 i=lft,llt
   50 xmult(i,j)=.5+sign(.5*unit,eps(j)-ep(i))
   60 continue
      do 80 j=1,n
      nn=n-j+2
      mm=n-j+1
      do 70 i=lft,llt
   70 xmult(i,nn)=xmult(i,nn)-xmult(i,mm)
   80 continue
      do 100 j=1,n
      do 90 i=lft,llt
      epsj1(i)=epsj1(i)+eps(j)*xmult(i,j+1)
      epsj(i)=epsj(i)+eps(j+1)*xmult(i,j+1)
      sgj1(i)=sgj1(i)+sg(j)*xmult(i,j+1)
      sgj(i)=sgj(i)+sg(j+1)*xmult(i,j+1)
   90 continue
  100 continue
      do 110 i=lft,llt
      qhj(i)=epsj(i)-epsj1(i)
      qhj1(i)=1./qhj(i)
      factor(i)=(ep(i)-epsj1(i))*qhj1(i)
      qhj(i)=sgj(i)-sgj1(i)
      ak(i)=sgj1(i)+qhj(i)*factor(i)
  110 qh(i)=qhj(i)*qhj1(i)
      return
      end



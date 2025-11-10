      subroutine rstari (nshpnt,nhxpnt,nbmpnt,ntspnt,ipsh,ipss,
     1  ipsb,ipst)
c     implicit double precision (a-h,o-z)                                    dp
      common/bk00/numnp,numpc,numlp,neq,ndof,nlcur,numcl,numvc,
     1  ndtpts,nelmd,nmmat,numelh,numelb,numels,numelt,numdp,
     2  grvity,idirgv,nodspc,nspcor
      common/bk03/ndthl,nsthl,nstsl,nstbl,nsttl,endtim,prtc,pltc,mkthf
      common/bk04/prtout,pltout,dt2old,slsfac,tssfac,ihydro,
     1 ndth,nmst,nsth,nsts,nstb,nstt,ikedit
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
      common/bk14/mx,ix(20),sig(6),epx
      common/bk27/irestr,irdeck,idump,ncbrrf,jdump,istrnt
      common/bk28/summss,xke,xpe,tt
      common/aux33/ix1(128),ix2(128),ix3(128),ix4(128),ix5(128),
     1             ix6(128),ix7(128),ix8(128),mxt(128),nmel
      common/nwixa/nwcon
      common/iobuf/ioerr,iob2(1080),iob3(1080),iob4(1080),iob5(1080),   vaxcs
     &       iob6(1080),iob7(1080),iob8(1080),iob9(1080),iob11(1080),   vaxcs
     &       iob14(1080),iob15(1080),iob16(1080)                        vaxcs
c     common/iobuf/ioerr,iob2,iob3,iob4,iob5,iob6,iob7,iob8,iob9,iob11, ltss
c    1 iob14                                                            ltss
      common/strhx/nmsi,matsi(3,400),mxix(9),xe(3,8),ve(3,8),
     1 hisvar(100)
      common/sorter/nnc,lczc,
     & ns11,ns12,ns13,ns14,ns15,ns16,ns17,
     & nh11,nh12,nh13,nh14,nh15,nh16,nh17,
     & nt11,nt12,nt13,nt14,nt15,nt16,nt17,
     & nb11,nb12,nb13,nb14,nb15,nb16,nb17
      common/double/iprec,ncpw,unit
      common /   / b(1)
      character*5 formts
      logical large
      common/bigprb/large
      logical dltshl,dltbms,dltths,dltbks
c
      dimension title(12),neb(16),nhxpnt(*),nshpnt(*),nbmpnt(*),
     1 ntspnt(*),ipsh(*),ipss(*),ipsb(*),ipst(*)
      character*80 txts,mssg
      data dltshl,dltbms,dltths,dltbks/.false.,.false.,.false.,.false./
c
      izero=0
      zero=0.0
      call gttxsg (txts,lcount)
      mssg=' error reading title card for restart'
      read (unit=txts,fmt=190,err=138) title,formts
      large=.false.
      if (formts.eq.'large') large=.not.large
c
      call gttxsg (txts,lcount)
      mssg=' error reading control card #1 for restart'
      read (unit=txts,fmt=160,err=138)
     1 ti2,tid,pid,nsle,neblkm,neblke,neblkb,neblks,neblkt
      call gttxsg (txts,lcount)
      mssg=' error reading control card #2 for restart'
      read (unit=txts,fmt=165,err=138)
     1 tssf,ncbcc,nmsi,irdck,ncbrf
c
      if (ti2.ne.0.0) endtim=ti2
      if (tid.ne.0.0) then
      prtout=prtout-prtc+tid
      prtout=  max(tt,prtout)
      prtc=tid
      endif
      if (pid.ne.0.0) then
      pltout=pltout-pltc+pid
      pltout=  max(tt,pltout)
      pltc=pid
      endif
      if (irdck.gt.0) then
      irdeck=irdck
      idump =0
      endif
      if (ncbrf.gt.0) then
      ncbrrf=ncbrf
      jdump =0
      endif
c
      tssf=  min(.90*unit,tssf)
      if (tssf.ne.0.0) tssfac=tssf
c
      write(13,200) title,endtim,prtc,pltc,nsle,neblkm,
     1 neblke,neblkb,neblks,neblkt,tssf,ncbcc,nmsi,irdeck,
     2 ncbrrf
c
c     delete sliding interfaces if nsle.gt.0
c
      if (nsle.gt.0) call slelim (b(n30),nsle)
c
c
c     delete elements by material number
c
      if (neblkm.gt.0) then
      nnline=16
      if(large) nnline=10
      nn=neblkm/nnline
      if (nn*nnline.ne.neblkm) nn=nn+1
      write(13,150)
      mssg=' error reading number of material blocks for deletion'
      do 20 i=1,nn
      call gttxsg (txts,lcount)
      if(large) then
      read (unit=txts,fmt=141,err=138) (neb(ii),ii=1,nnline)
      else
      read (unit=txts,fmt=140,err=138) (neb(ii),ii=1,nnline)
      endif
      do 20 j=1,nnline
      mt=neb(j)
      if (mt.eq.0) go to 30
      write(13,180) mt
      if (numelh.gt.0) then
      do 10 m=1,numelh
      k=nhxpnt(m)
      loc=1+nwcon*(k-1)
      call unpk(mx,ix,ipsh(loc),3)
      if (mx.ne.mt) go to 10
      mx=0
      dltbks=.true.
      b(nh15+k-1)=zero
      call pckeri  (mx,ix,ipsh(loc),3)
   10 continue
      go to 20
      endif
      if (numelb.gt.0) then
      do 12 m=1,numelb
      k=nbmpnt(m)
c     loc=1+2*(k-1)                                                     cray1
      loc=1+4*(k-1)                                                     vax75
      call unpk(mx,ix,ipsb(loc),2)
      if (mx.ne.mt) go to 12
      mx=0
      dltbms=.true.
      b(nb15+k-1)=zero
      call pckeri  (mx,ix,ipsb(loc),2)
   12 continue
      go to 20
      endif
      if (numels.gt.0) then
      do 14 m=1,numels
      k=nshpnt(m)
c     loc=1+2*(k-1)                                                     cray1
      loc=1+5*(k-1)                                                     vax75
      call unpk(mx,ix,ipss(loc),2)
      if (mx.ne.mt) go to 14
      mx=0
      dltshl=.true.
      b(ns15+k-1)=zero
      call pckeri  (mx,ix,ipss(loc),2)
   14 continue
      go to 20
      endif
      if (numelt.gt.0) then
      do 16 m=1,numelt
      k=ntspnt(m)
      loc=1+nwcon*(k-1)
      call unpk(mx,ix,ipst(loc),3)
      if (mx.ne.mt) go to 16
      mx=0
      dltths=.true.
      b(nt15+k-1)=zero
      call pckeri  (mx,ix,ipst(loc),3)
   16 continue
      endif
   20 continue
      endif
c
   30 if (neblke.gt.0) then
      nlrg=8
      llrg=16
      if(large) nlrg=4
      if(large) llrg=8
      nn=neblke/nlrg
      if (nn*nlrg.ne.neblke) nn=nn+1
      write(13,150)
      mssg=' error reading # of solid element blocks for deletion'
      do 50 i=1,nn
      call gttxsg (txts,lcount)
      if (large) then
      read (unit=txts,fmt=141,err=138) (neb(ii),ii=1,llrg)
      else
      read (unit=txts,fmt=140,err=138) (neb(ii),ii=1,llrg)
      endif
      dltbks=.true.
      do 50 j=1,nlrg
      kl=neb(2*j-1)
      ku=neb(2*j)
      if (kl.eq.0) go to 60
      nblk=(i-1)*nlrg+j
      write(13,170) nblk,kl,ku
      do 40 m=kl,ku
      k=nhxpnt(m)
      loc=1+nwcon*(k-1)
      call unpk(mx,ix,ipsh(loc),3)
      mx=0
      b(nh15+k-1)=zero
      call pckeri  (mx,ix,ipsh(loc),3)
   40 continue
   50 continue
      endif
c
c     redefine solid element blocks
c
   60 if (dltbks) then
      nelmg=n27-n26
      nsubg=0
      nsubh=0
      call defbrk (b(lc1h),b(n1),b(nh15),nsubg,nsubh,nwcon,numelh)
      n28=n27+nsubg
      call egcryi (b(lc1h),b(n1),b(n26),b(n27),b(n28),nsubg,nelmg,
     1 numelh,nwcon)
      nh12=nh11+nsubh
      call egcryj(b(lc1h),b(nh11),b(nh12),nelmg,numelh,b(nh15),nwcon)
      endif
c
c     delete beam elements by blocks
c
      if (neblkb.gt.0) then
      nlrg=8
      llrg=16
      if(large) nlrg=4
      if(large) llrg=8
      nn=neblkb/nlrg
      if (nn*nlrg.ne.neblkb) nn=nn+1
      write(13,150)
      mssg=' error reading # of beam element blocks for deletion'
      dltbms=.true.
      do 66 i=1,nn
      call gttxsg (txts,lcount)
      if (large) then
      read (unit=txts,fmt=141,err=138) (neb(ii),ii=1,llrg)
      else
      read (unit=txts,fmt=140,err=138) (neb(ii),ii=1,llrg)
      endif
      do 66 j=1,nlrg
      kl=neb(2*j-1)
      ku=neb(2*j)
      if (kl.eq.0) go to 68
      nblk=(i-1)*nlrg+j
      write(13,170) nblk,kl,ku
      do 64 m=kl,ku
      k=nbmpnt(m)
c     loc=1+2*(k-1)                                                     cray1
      loc=1+4*(k-1)                                                     vax75
      call unpk(mx,ix,ipsb(loc),2)
      mx=0
      b(nb15+k-1)=zero
      call pckeri  (mx,ix,b(loc),2)
   64 continue
   66 continue
      endif
c
c     redefine beam element blocks
c
   68 if (dltbms) then
      nelms=nb09-nb08
      nsubb=0
      nsubc=0
c     call defbrk (b(lc1b),b(n1),b(nb15),nsubb,nsubc,2,numelb)          cray1
      call defbrk (b(lc1b),b(n1),b(nb15),nsubb,nsubc,4,numelb)          vax75
      nb10=nb09+nsubb
      nb12=nb11+nsubc
      call egcryi (b(lc1b),b(n1),b(nb08),b(nb09),b(nb10),nsubb,nelms,
c    2 numelb,2)                                                        cray1
     2 numelb,4)                                                        vax75
c     call egcryj(b(lc1b),b(nb11),b(nb12),nelms,numelb,b(nb15),2)       cray1
      call egcryj(b(lc1b),b(nb11),b(nb12),nelms,numelb,b(nb15),4)       vax75
      endif
c
c     delete shell elements by blocks
c
      if (neblks.gt.0) then
      nlrg=8
      llrg=16
      if(large) nlrg=4
      if(large) llrg=8
      nn=neblks/nlrg
      if (nn*nlrg.ne.neblks) nn=nn+1
      write(13,150)
      mssg=' error reading # of shell element blocks for deletion'
      dltshl=.true.
      do 80 i=1,nn
      call gttxsg (txts,lcount)
      if (large) then
      read (unit=txts,fmt=141,err=138) (neb(ii),ii=1,llrg)
      else
      read (unit=txts,fmt=140,err=138) (neb(ii),ii=1,llrg)
      endif
      do 80 j=1,nlrg
      kl=neb(2*j-1)
      ku=neb(2*j)
      if (kl.eq.0) go to 90
      nblk=(i-1)*nlrg+j
      write(13,170) nblk,kl,ku
      do 70 m=kl,ku
      k=nshpnt(m)
c     loc=1+2*(k-1)                                                     cray1
      loc=1+5*(k-1)                                                     vax75
      call unpk(mx,ix,ipss(loc),2)
      if (mx.ne.0) mx=mx+1000
      b(ns15+k-1)=zero
      call pckeri  (mx,ix,ipss(loc),2)
   70 continue
   80 continue
      endif
c
c     redefine shell element blocks
c
   90 if (dltshl) then
      nelms=ns09-ns08
      nsubs=0
      nsubt=0
c     call defbrk (b(lc1s),b(n1),b(ns15),nsubs,nsubt,2,numels)          cray1
      call defbrk (b(lc1s),b(n1),b(ns15),nsubs,nsubt,5,numels)          vax75
      ns10=ns09+nsubs
      call egcryi (b(lc1s),b(n1),b(ns08),b(ns09),b(ns10),nsubs,nelms,
c    2 numels,2)                                                        cray1
     2 numels,5)                                                        vax75
      ns12=ns11+nsubt
c     call egcryj(b(lc1s),b(ns11),b(ns12),nelms,numels,b(ns15),2)       cray1
      call egcryj(b(lc1s),b(ns11),b(ns12),nelms,numels,b(ns15),5)       vax75
      endif
c
c
c     delete thick shell elements by blocks
c
      if (neblkt.gt.0) then
      nlrg=8
      llrg=16
      if(large) nlrg=4
      if(large) llrg=8
      nn=neblkt/nlrg
      if (nn*nlrg.ne.neblkt) nn=nn+1
      write(13,150)
      mssg=' error reading # of shell element blocks for deletion'
      dltths=.true.
      do 100 i=1,nn
      call gttxsg (txts,lcount)
      if (large) then
      read (unit=txts,fmt=141,err=138) (neb(ii),ii=1,llrg)
      else
      read (unit=txts,fmt=140,err=138) (neb(ii),ii=1,llrg)
      endif
      do 100 j=1,nlrg
      kl=neb(2*j-1)
      ku=neb(2*j)
      if (kl.eq.0) go to 110
      nblk=(i-1)*nlrg+j
      write(13,170) nblk,kl,ku
      do 95 m=kl,ku
      k=ntspnt(m)
      loc=1+nwcon*(k-1)
      call unpk(mx,ix,ipst(loc),2)
      if (mx.ne.0) mx=mx+1000
      b(nt15+k-1)=zero
      call pckeri  (mx,ix,ipst(loc),2)
   95 continue
  100 continue
      endif
c
c     redefine thick shell element blocks
c
  110 if (dltths) then
      nelms=nt02-nt01
      nsubs=0
      nsubt=0
      call defbrk (b(lc1t),b(n1),b(nt15),nsubs,nsubt,nwcon,numelt)
      nt03=nt02+nsubs
      call egcryi (b(lc1t),b(n1),b(nt01),b(nt02),b(nt03),nsubs,
     2 nelms,numelt,nwcon)
      nt12=nt11+nsubt
      call egcryj(b(lc1t),b(nt11),b(nt12),nelms,numelt,b(nt15),nwcon)
      endif
c
  120 if (ncbcc.ne.0) then
      nn=(ncbcc-1)/16+1
      write(13,220)
      mssg=' error reading number of changed boundary cond. codes'
      do 130 i=1,ncbcc
      call gttxsg (txts,lcount)
      if(large) then
      read(unit=txts,fmt=215,err=138)  node,tcoden
      else
      read(unit=txts,fmt=210,err=138)  node,tcoden
      endif
      write(13,230) node,tcoden
      call fxnode(node,tcoden,b(lc7),b(lc9),b(n7))
  130 continue
      endif
c
      if (nmsi.ne.0) then
      do 134 i=1,nmmat
      matsi(1,i)=0
      matsi(2,i)=0
      matsi(3,i)=0
  134 continue
      if (nmsi.gt.0) then
      write(13,240)
      mssg='error reading number of materials for stress initialization'
      do 135 i=1,nmsi
      call gttxsg (txts,lcount)
      read (unit=txts,fmt=140,err=138) matold,matnew
      write(13,250) matold,matnew
      matsi(1,matnew)=matold
  135 continue
      else
      nmsi=nmmat
      do 137 i=1,nmsi
      matsi(1,i)=i
  137 continue
      endif
      call wrtsif (b,b(lc11),b(lc9),b(n1),b(n4a),b(ns01),b(ns03),
     1 b(ns05),b(ns06),b(n4f),b(ns07),b(nb03),b(nb05),b(nb06),
     2 b(nt04),b(nt05),ipsh,ipss,ipsb,ipst)
      endif
c
      return
c
  138 call termin (txts,mssg,lcount,1)
  140 format(16i5)
  141 format(10i8)
  150 format('1',//' e l i m i n a t e d   e l e m e n t s')
  160 format(3e10.0,6i5)
  165 format(e10.0,4i5)
  170 format(//'  block ' ,i2,//
     1  4x,'first element in this block....................',i4//
     2  4x,'last  element in this block....................',i4/)
  180 format(//' all material',i4,' elements eliminated'/)
  190 format(12a6,3x,a5)
  200 format(///12a6//
     $  4x,'termination time...............................',e10.2//
     $  4x,'time step between dumps of time history data...',e10.2//
     $  4x,'time step between dumps of complete state data.',e10.2//
     $  4x,'number of slide-lines to be eliminated.........',   i5//
     $  4x,'number of materials to be eliminated...........',   i5//
     $  4x,'# of solid element blocks to be eliminated.....',   i5//
     $  4x,'# of beam element blocks to be eliminated......',   i5//
     $  4x,'# of shell element blocks to be eliminated.....',   i5//
     $  4x,'# of thick shell blocks to be eliminated.......',   i5//
     $  4x,'time step scale factor.........................',e10.2//
     $  4x,'# of changed boundary condition tcodes..........',  i5//
     $  4x,'# of materials to be initialized (all=-1).......',  i5//
     $  4x,'# of time steps between restart files...........',  i7//
     $  4x,'# of time steps between running restart dumps...',  i7/)
  210 format(i5,f5.0)
  215 format(i8,f5.0)
  220 format(//'c h a n g e d   b o u n d a r y   c o n d i t i o n s'/)
  230 format('     node number',i6,' has new boundary tcode',f8.0)
  240 format(///' m a t e r i a l   i n i t i a l i z a t i o n',/)
  250 format(/'     material',i3,' in restart file initializes',/,
     1        '     material',i3,' in new input.'/)
      end
      subroutine wrtsif(b,x,v,mtype,ieost,strain,yhtns,fibls,
     1 auxvcs,csprop,xies,yhtnb,fiblb,auxvcb,auxvct,thks,
     2 ipsh,ipss,ipsb,ipst)
c     implicit double precision (a-h,o-z)                                    dp
c
c     stress initialization data packed on disk
c
      common/bk00/numnp,numpc,numlp,neq,ndof,nlcur,numcl,numvc,
     1  ndtpts,nelmd,nmmat,numelh,numelb,numels,numelt,numdp,
     2  grvity,idirgv,nodspc,nspcor
      common/bk13/lc0,lc1h,lc1b,lc1s,lc1t,lc2,lc3,lc4,lc5,lc6,lc7,lc9,
     1   lc10,lc11,lc12,lc13,lc14,lc15,lc16,lc17,lc18,lb0,lb1,lb2,
     2   lc7a,lc7b
      common/bk19/nconst(60),lenma,ncneos(15)
      common/nwixa/nwcon
      common/strhx/nmsi,matsi(3,400),mx,ix(8),xe(3,8),ve(3,8),
     1 hisvar(100)
      common/strsh/my,iy(5),xs(6,4),vs(6,4),yhat(12),fibs(9),strns(12),
     1 xiess,hisv(1000)
      common/strbm/mxb,ixb(3),xb(6,2),vb(6,2),yhtb(12),fibb(5),
     1 hisvbm(200)
      common/strts/mxt,ixt(8),xt(3,8),vt(3,8),thk(5),hisvts(120)
      common/shlopt/istrn,istupd,ibelyt,miter
      common/iobuf/ioerr,iob2(1080),iob3(1080),iob4(1080),iob5(1080),   vax75
     &       iob6(1080),iob7(1080),iob8(1080),iob9(1080),iob11(1080),   vax75
     &       iob14(1080),iob15(1080),iob16(1080)                        vax75
c     common/iobuf/ioerr,iob2,iob3,iob4,iob5,iob6,iob7,iob8,iob9,iob11, ltss
c    1 iob14                                                            ltss
      common/double/iprec,ncpw,unit
      dimension b(*),x(3,*),v(3,*),mtype(*),ieost(*),strain(12,*),
     1 yhtns(12,*),fibls(9,*),auxvcs(*),csprop(24,*),xies(*),
     2 fiblb(5,*),auxvcb(*),ni2a(6),auxvct(*),thks(5,*),ipsh(*),ipss(*),
     3 ipsb(*),ipst(*),yhtnb(12,*)
      data ni2a/1,4,9,9,16,25/
c
c     solid elements
c
      if (numelh.ne.0) then
      do 10 nn=1,numelh
      l11=1+nwcon*(nn-1)
      call unpk(mx,ix,ipsh(l11),3)
      if (mx.eq.0) go to 10
      mtyp=mtype(mx)
      nes=ieost(mx)
      ncon=7+nconst(mtyp)+ncneos(max0(nes,1))
      if (mtyp.eq.20) ncon=0
      matsi(3,mx+1)=matsi(3,mx+1)+ncon+57
   10 continue
      endif
c
c     shell elements
c
      if (numels.ne.0) then
      do 20 nn=1,numels
c     l11=1+2*(nn-1)                                                    cray1
      l11=1+5*(nn-1)                                                    vax75
      call unpk(mx,ix,ipss(l11),2)
      if (mx.eq.0) go to 20
      nip=nint(csprop(2,mx))
      mtyp=mtype(mx)
      nes=ieost(mx)
      ncon=7+nconst(mtyp)+ncneos(max0(nes,1))
      if (mtyp.eq.20) ncon=0
      matsi(3,mx+1)=matsi(3,mx+1)+nip*ncon+88
   20 continue
      endif
c
c     beam elements
c
      if (numelb.ne.0) then
      do 30 nn=1,numelb
c     l11=1+2*(nn-1)                                                    cray1
      l11=1+4*(nn-1)                                                    vax75
      call unpk(mx,ix,ipsb(l11),2)
      if (mx.eq.0) go to 30
      nip=nint(csprop(2,mx))
      mtyp=mtype(mx)
      nes=ieost(mx)
      if (csprop(4,mx).ge.0.0) then
      npt=ni2a(nip)
      else
      npt=nip
      endif
      ncon=7+nconst(mtyp)+ncneos(max0(nes,1))
      if (mtyp.eq.20) ncon=0
      matsi(3,mx+1)=matsi(3,mx+1)+npt*ncon+45
   30 continue
      endif
c
c     thick shell elements
c
      if (numelt.ne.0) then
      do 35 nn=1,numelt
      l11=1+nwcon*(nn-1)
      call unpk(mx,ix,ipst(l11),3)
      if (mx.eq.0) go to 35
      mtyp=mtype(mx)
      nes=ieost(mx)
      nip=nint(csprop(2,mx))
      ncon=7+nconst(mtyp)+ncneos(max0(nes,1))
      if (mtyp.eq.20) ncon=0
      matsi(3,mx+1)=matsi(3,mx+1)+nip*ncon+62
   35 continue
      endif
c
c     compute starting disk address
c
      do 40 i=1,nmmat
      matsi(3,i+1)=matsi(3,i)+matsi(3,i+1)
   40 matsi(2,i+1)=matsi(3,i+1)
c
      if (numelh.ne.0) then
      lavold=lc15
      do 60 nn=1,numelh
      l11=1+nwcon*(nn-1)
      call unpk(mx,ix,ipsh(l11),3)
      if (mx.eq.0) go to 60
      do 50 i=1,8
      ve(1,i)=v(1,ix(i))
      ve(2,i)=v(2,ix(i))
      ve(3,i)=v(3,ix(i))
      xe(1,i)=x(1,ix(i))
      xe(2,i)=x(2,ix(i))
      xe(3,i)=x(3,ix(i))
   50 continue
      mtyp=mtype(mx)
      nes=ieost(mx)
      ncon=7+nconst(mtyp)+ncneos(max0(nes,1))
      if (mtyp.eq.20) then
      ncon=0
      else
      call blkcpy(b(lavold),hisvar,ncon)
      lavold=lavold+ncon
      endif
      ncon=ncon*iprec+9+48*iprec
      call wrabsf(iob8,mx,ncon,matsi(2,mx))
      call riosta (iob8)
      matsi(2,mx)=matsi(2,mx)+ncon
   60 continue
      endif
c
      if (numels.ne.0) then
      lavold=1
      do 80 nn=1,numels
c     l11=1+2*(nn-1)                                                    cray1
      l11=1+5*(nn-1)                                                    vax75
      call unpk(my,iy,ipss(l11),2)
      if (my.eq.0) go to 80
      do 70 i=1,4
      vs(1,i)=v(1,iy(i))
      vs(2,i)=v(2,iy(i))
      vs(3,i)=v(3,iy(i))
      vs(4,i)=v(1,iy(i)+numnp)
      vs(5,i)=v(2,iy(i)+numnp)
      vs(6,i)=v(3,iy(i)+numnp)
      xs(1,i)=x(1,iy(i))
      xs(2,i)=x(2,iy(i))
      xs(3,i)=x(3,iy(i))
      xs(4,i)=x(1,iy(i)+numnp)
      xs(5,i)=x(2,iy(i)+numnp)
      xs(6,i)=x(3,iy(i)+numnp)
   70 continue
      mtyp=mtype(my)
      nes=ieost(my)
      nip=nint(csprop(2,my))
      ncon=nip*(7+nconst(mtyp)+ncneos(max0(nes,1)))
      if (mtyp.eq.20) then
      ncon=0
      else
      call blkcpy(auxvcs(lavold),hisv,ncon)
      lavold=lavold+ncon
      endif
      call blkcpy(strain(1,nn),strns,12)
      call blkcpy(yhtns(1,nn),yhat,12)
      call blkcpy(fibls(1,nn),fibs,9)
      xiess=xies(nn)
      ncon=ncon*iprec+7+81*iprec
      call wrabsf(iob8,my,ncon,matsi(2,my))
      call riosta (iob8)
      matsi(2,my)=matsi(2,my)+ncon
   80 continue
      endif
      if (numelb.ne.0) then
      lavold=1
      do 100 nn=1,numelb
c     l11=1+2*(nn-1)                                                    cray1
      l11=1+4*(nn-1)                                                    vax75
      call unpk(mxb,ixb,ipsb(l11),2)
      if (mxb.eq.0) go to 100
      do 90 i=1,2
      vb(1,i)=v(1,ixb(i))
      vb(2,i)=v(2,ixb(i))
      vb(3,i)=v(3,ixb(i))
      vb(4,i)=v(1,ixb(i)+numnp)
      vb(5,i)=v(2,ixb(i)+numnp)
      vb(6,i)=v(3,ixb(i)+numnp)
      xb(1,i)=x(1,ixb(i))
      xb(2,i)=x(2,ixb(i))
      xb(3,i)=x(3,ixb(i))
      xb(4,i)=x(1,ixb(i)+numnp)
      xb(5,i)=x(2,ixb(i)+numnp)
      xb(6,i)=x(3,ixb(i)+numnp)
   90 continue
      mtyp=mtype(mxb)
      nes=ieost(mxb)
      nip=nint(csprop(2,mxb))
      if (csprop(4,mxb).ge.0.0) then
      npt=ni2a(nip)
      else
      npt=nip
      endif
      ncon=npt*(7+nconst(mtyp)+ncneos(max0(nes,1)))
      if (mtyp.eq.20) then
      ncon=0
      else
      call blkcpy(auxvcb(lavold),hisvbm,ncon)
      lavold=lavold+ncon
      endif
      call blkcpy(yhtnb(1,nn),yhtb,12)
      call blkcpy(fiblb(1,nn),fibb,5)
      ncon=4+41*iprec+iprec*ncon
      call wrabsf(iob8,mxb,ncon,matsi(2,mxb))
      call riosta (iob8)
      matsi(2,mxb)=matsi(2,mxb)+ncon
  100 continue
      endif
c
      if (numelt.ne.0) then
      lavold=1
      do 120 nn=1,numelt
      l11=1+nwcon*(nn-1)
      call unpk(mxt,ixt,ipst(l11),3)
      if (mxt.eq.0) go to 120
      do 110 i=1,8
      vt(1,i)=v(1,ixt(i))
      vt(2,i)=v(2,ixt(i))
      vt(3,i)=v(3,ixt(i))
      xt(1,i)=x(1,ixt(i))
      xt(2,i)=x(2,ixt(i))
      xt(3,i)=x(3,ixt(i))
  110 continue
      mtyp=mtype(mxt)
      nes=ieost(mxt)
      nip=nint(csprop(2,mxt))
      ncon=nip*(7+nconst(mtyp)+ncneos(max0(nes,1)))
      if (mtyp.eq.20) then
      ncon=0
      else
      call blkcpy(auxvct(lavold),hisvts,ncon)
      lavold=lavold+ncon
      endif
      call blkcpy(thks(1,nn),thk,5)
      ncon=9+iprec*53+iprec*ncon
      call wrabsf(iob8,mxt,ncon,matsi(2,mxt))
      call riosta (iob8)
      matsi(2,mxt)=matsi(2,mxt)+ncon
  120 continue
      endif
c
      do 130 i=1,nmmat
  130 matsi(2,i)=matsi(3,i)
      return
      end
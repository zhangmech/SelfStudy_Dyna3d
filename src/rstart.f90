      subroutine rstart
c     implicit double precision (a-h,o-z)                                    dp
c***********************************************************************
c                                                                      *
c  ******   *******   ******  *******    ***    ******   *******       *
c   *    *  *        *           *      *   *    *    *     *          *
c   *    *  *        *           *     *     *   *    *     *          *
c   *****   ****      *****      *     *******   *****      *          *
c   *  *    *              *     *     *     *   *  *       *          *
c   *   *   *              *     *     *     *   *   *      *          *
c   *    *  *******  ******      *     *     *   *    *     *          *
c                                                                      *
c***********************************************************************
c
c     restart from last dump
c
      common/bk00/numnp(1),numpc,numlp,neq,ndof,nlcur,numcl,numvc,
     1  ndtpts,nelmd,nmmat,numelh,numelb,numels,numelt,numdp,
     2  grvity,idirgv,nodspc,nspcor
      common/bk01/itherm(1),itemp,ntmp0,ntmp1
      common/bk02/iburn(1),dt1,dt2,isdo
      common/bk03/ndthl,nsthl,nstsl,nstbl,nsttl,endtim,prtc,pltc,mkthf
      common/bk04/prtout(1),pltout,dt2old,slsfac,tssfac,ihydro,
     1 ndth,nmst,nsth,nsts,nstb,nstt,ikedit
      common/bk05/
     1 nh01(1),nh02,nh03,nh04,nh05,nh06,nh07,nh08,nh09,nh10,
     2 nb01,nb02,nb03,nb04,nb05,nb06,nb07,nb08,nb09,nb10,
     3 ns01,ns02,ns03,ns04,ns05,ns06,ns07,ns08,ns09,ns10,
     4 nt01,nt02,nt03,nt04,nt05,nt06,nt07,nt08,nt09,nt10
      real*8 head                                                       vax75
      common/bk06/idmmy,iaddp(1),ifil,maxsiz,head(12),ncycle,time(2,8)
      common/bk07/n1(1),n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13,n14,n15,
     1 n16,n17,n18,n19,n20,n21,n22,n23,n24,n25,n26,n27,n28,n29,n30,n31,
     2 n32,n33,n34,n35,n36,n37,n38,n39,n40,n41,n42,n43,n44,n45,
     3 n46,n47,n48,n49,n50,n51,n52,n53,n54,n55,n56,n57,n58,n59,n60,n61,
     4 n62,n63,n64,n65,n66,n67,n68,n69,n70,n71,n72,n73,n74,n75,n76,n77,
     5 n78,n79,n80,locend,iname,lendf
      common/bk08/n4a(1),n4b,n4c,n4d,n4e,n4f,n4g,n4h,n7a,n7b,n7c,nusir,
     1 mpusr,mpubr
      common/b10a/inpsd(1),nmmtde,nmelde,nmmass
      common/b10b/ld01(1),ld02,ld03,ld04,ld05,ld06,ld07,ld08,ld09
      common/bk13/lc0,lc1h,lc1b,lc1s,lc1t,lc2,lc3,lc4,lc5,lc6,lc7,lc9,
     1   lc10,lc11,lc12,lc13,lc14,lc15,lc16,lc17,lc18,lb0,lb1,lb2,
     2   lc7a,lc7b
      common/bk16/numcc(1),numrc,numrw,nnrbs,lrb1,lrb2,lrb3,lrb4
      common/bk19/nconst(60),lenma,ncneos(15)
      common/bk20/numsv(1),ju,jv,nrtm,nrts,nmn,nsn,nty,nst,mst,noco,n
      common/bk26/nint(1)
      common/bk27/irestr(1),irdeck,idump,ncbrrf,jdump,istrnt
      common/bk28/summss(1),xke,xpe,tt
      common/bk76/nthpx(1),nthpy,nthpz,nthsx,nthsy,nthsz
      common/bk77/gax(1),gay,gaz,slx,sly,slz
      common/bk78/njoydf(1),nwdadd,numsnc,n6a,n6b,n6c,n6d
      common/thfl/madd(1),ifth,maddbg
      common/bttn/ntnwf(1),ixa(10)
      common/bktb/ntbsl(1),nods,nodm,ips,ipm,ipa,ipb,ipc,ipd,
     1            ipe,ipf,ipg,iph,ipi,ipj,ipk
      common/sbc0/yield(1),hob,xb0,yb0,zb0,tb0,lctoa,lcyld,bunits(3)
      common/sbc1/scal(1),shob,range(64),stoa(64),pkp(64)
      common/iobuf/ioerr,iob2(1080),iob3(1080),iob4(1080),iob5(1080),   vaxcs
     &       iob6(1080),iob7(1080),iob8(1080),iob9(1080),iob11(1080),   vaxcs
     &       iob14(1080),iob15(1080),iob16(1080)                        vaxcs
c     common/iobuf/ioerr,iob2,iob3,iob4,iob5,iob6,iob7,iob8,iob9,iob11, ltss
c    1 iob14                                                            ltss
      common/beam/ pid4(1),xi,gw,eta(5,16,2),zeta(5,16,2),weight(5,16,2)
      common/rn/irnxx(1)
      common/tsbsis/h(8,5,5),pr(8,5,5),ps(8,5,5),pt(8,5,5),ipt,
     1 nip,wgts(5,5),szeta(5,5)
      common/ssbsis/sh(8,5,5),spr(8,5,5),sps(8,5,5),spt(8,5,5),ipts,
     1 nips,swgts(5,5),sszeta(5,5)
      common/rigidb/ nodtot(1), ncflag,numrbi
      common/shlopt/istrn(1),istupd,ibelyt,miter
      common/strhx/nmsi(1),matsi(3,400),mx,ix(8),xe(3,8),ve(3,8),
     1 hisvar(100)
      common/csforc/ncs1(1),ncs2,ncs3,ncs4,ncs5,ncs6,ncs7,ncs8,ncs9,
     1 numcsd,csdinc,csdout,output,slnew,future(8)
      logical ffifp
      common/slfl/nadd(1),numsls,ffifp
      common/tmstp/tsmin(1),hmax,lctm
      common/tint/itsc(1),itbs,itlc
      common/tbsysp/numrcf(1),n6e,n6f,n6g
      common/bmsc/numsl(20)
      common/raydmp/dampm,ndamp
      common/linkin/ilink,opifs,opnext,nsnifs,numifs,nif1,nif2,nif3,
     1 nif4,nif5,nif6,nif7,ilk16,nextra,iextra
      common/extwrk/locaxa,exwork,iewflg
      common/tsarry/tslimt,tsarry(144)
      common/sorter/nnc,lczc,
     & ns11,ns12,ns13,ns14,ns15,ns16,ns17,
     & nh11,nh12,nh13,nh14,nh15,nh16,nh17,
     & nt11,nt12,nt13,nt14,nt15,nt16,nt17,
     & nb11,nb12,nb13,nb14,nb15,nb16,nb17
      common/sdopts/n30a,n30b,n30c,n30d,n30e,n30f,n30g
      common/fixnod/numfx1,numfx2,numfx3,numfx4,numfx5,numfx6
     1 ,numfx7,numfx8,numfx9,numfx10,numfx11,numfx12
      common/double/iprec,ncpw,unit
      character*8 namef,rname,keep                                      vax75
c
      common /   / b(1)
c
c     set restart flag
c
      irestr(1)=1
c
c     write restart file name to keep user happy
c
      call getnam  (3,namef)
      write ( *,30) namef
c
      call famnum(namef,ifam,rname)                                     vax75
c
      iadd=ifam*maxsiz                                                  vax75
      keep='keep'                                                       vax75
      call rwabsf (iob3,keep,0,0,0)                                     vax75
      ifsiz=2621440                                                     unics
c     ifsiz=262144                                                      wkstn
c     ifsiz=262144                                                      vms
      call rwabsf(iob3, rname, 3, 512, ifsiz)                           vax75
c
c     read common block data
c
c     iadd=0                                                            ltss
      iaddsv=iadd
      len=19+1*iprec
      call rdabsf(iob3,numnp,len,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+len
      call rdabsf(iob3,itherm,4,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+4
      len=2+2*iprec
      call rdabsf(iob3,iburn,len,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+len
      len=6+3*iprec
      call rdabsf(iob3,ndthl,len,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+len
      len=8+5*iprec
      call rdabsf(iob3,prtout,len,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+len
      call rdabsf(iob3,nh01,40,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+40
c     len=32                                                            cray1
      len=28+16*iprec                                                   vax75
      call rdabsf(iob3,iaddp,len,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+len
      call rdabsf(iob3,n1,83,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+83
      call rdabsf(iob3,n4a,14,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+14
      call rdabsf(iob3,lc0,26,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+26
      call rdabsf(iob3,numcc,8,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+8
      call rdabsf(iob3,nconst,76,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+76
      call rdabsf(iob3,numsv,10,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+10
      call rdabsf(iob3,nint,1,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+1
      call rdabsf(iob3,irestr,6,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+6
      len=4*iprec
      call rdabsf(iob3,summss,len,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+len
      call rdabsf(iob3,nthpx,6,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+6
      len=6*iprec
      call rdabsf(iob3,gax,len,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+len
      call rdabsf(iob3,njoydf,7,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+7
      call rdabsf(iob3,madd,2,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+2
      len=2+9*iprec
      call rdabsf(iob3,yield,len,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+len
      len=194*iprec
      call rdabsf(iob3,scal,len,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+len
      len=483*iprec
      call rdabsf(iob3,pid4,len,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+len
      len=2+850*iprec
      call rdabsf(iob3,h,len,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+len
      len=2+850*iprec
      call rdabsf(iob3,sh,len,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+len
      call rdabsf(iob3,nodtot,2,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+2
      call rdabsf(iob3,inpsd,4,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+4
      call rdabsf(iob3,ld01,9,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+9
      call rdabsf(iob3,istrn,4,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+4
      call rdabsf(iob3,ntnwf,11,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+11
      call rdabsf(iob3,ntbsl,16,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+16
      call rdabsf(iob3,irnxx,1,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+1
      len=1+2*iprec
      call rdabsf(iob3,tsmin,len,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+len
      call rdabsf(iob3,nadd,3,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+3
      call rdabsf(iob3,itsc,3,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+3
      call rdabsf(iob3,numrcf,4,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+4
      call rdabsf(iob3,numsl,20,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+20
      len=1+iprec
      call rdabsf(iob3,dampm,len,iadd,ioerr)
      call riosta(iob3)
      iadd=iadd+len
      len=10+12*iprec
      call rdabsf(iob3,ncs1,len,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+len
      len=13+2*iprec
      call rdabsf(iob3,ilink,len,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+len
      call rdabsf(iob3,nnc,30,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+30
      len=145*iprec
      call rdabsf(iob3,tslimt,len,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+len
      len=2+1*iprec
      call rdabsf(iob3,locaxa,len,iadd,ioerr)
      call riosta(iob3)
      iadd=iadd+len
      call rdabsf(iob3,n30a,7,iadd,ioerr)
      call riosta(iob3)
      iadd=iadd+7
      call rdabsf(iob3,numfx1,12,iadd,ioerr)
      call riosta(iob3)
      iadd=iadd+12
c
c     set correct family size for dumpfile
c
      call famsiz(iob2,lendf)
      call famsiz(iob3,lendf)
c
c     expand large core memory
c
      call expndm (locend+20)
c
c     read blank common
c
      len=locend*iprec
      call rdabsf (iob3,b(1),len,iadd,ioerr)
      call riosta (iob3)
      iadd=iadd+len
c
      write( *,70) iadd-iaddsv
      call getnam  (1,namef)
c
c     if input file name, namef, equals default file name
c     no input file for restarting is expected
c
      if (namef.ne.'xyz123') then
      call rstari(b(ns13),b(nh13),b(nb13),b(nt13),b(lc1h),b(lc1s),
     1  b(lc1b),b(lc1t))
      endif
c
c
c     if restart with stress initialization contract memory
c
      if (nmsi(1).ne.0) then
      call expndm(1)
      nadd(1) =0
      madd(1) =0
      iaddp(1)=0
      endif
c
      return
c
c
   30 format (' restart file',1x,a8,' opened')
   70 format('     ',i8,' words read')
      end
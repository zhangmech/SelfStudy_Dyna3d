      program dyna3d
c     implicit double precision (a-h,o-z)                                    dp
c
c***********************************************************************
c                                                                      *
c          ******   *     *  *     *    ***     *****   ******         *
c           *    *   *   *   **    *   *   *   *     *   *    *        *
c           *    *    * *    * *   *  *     *        *   *    *        *
c           *    *     *     *  *  *  *******     ***    *    *        *
c           *    *     *     *   * *  *     *        *   *    *        *
c           *    *     *     *    **  *     *  *     *   *    *        *
c          ******      *     *     *  *     *   *****   ******         *
c                                                                      *
c***********************************************************************
c                                                                      *
c     an explicit finite element code for dynamic analysis             *
c     in three dimensions                                              *
c                                                                      *
c     reference: r. g. whirley and j. o. hallquist, 'dyna3d: a         *
c                nonlinear, explicit, three-dimensional finite         *
c                element code for solid and structural mechanics,      *
c                user manual', university of california,               *
c                lawrence livermore national laboratory,               *
c                ucrl report, may, 1991                                *
c                                                                      *
c                                                                      *
c     copyright by j. o. hallquist  (1984)  all rights reserved        *
c     copyright by j. o. hallquist, d. j. benson  (1985)               *
c     copyright by j. o. hallquist, r. g. whirley  (1989)              *
c     copyright by r. g. whirley, j. o hallquist   (1991)              *
c                          all rights reserved                         *
c                                                                      *
c***********************************************************************
c                                                                      *
c                          p l e a s e   n o t e                       *
c                                                                      *
c                                                                      *
c             recipients of dyna3d are asked not to distribute         *
c             their source to other facilities.  rather, request for   *
c             the source should be directed to:                        *
c                                                                      *
c                 robert g. whirley                                    *
c                 methods development group, l-122                     *
c                 lawrence livermore national laboratory               *
c                 p. o. box 808                                        *
c                 livermore, california 94550                          *
c                                                                      *
c             phone: 415-423-0907                                      *
c                                                                      *
c                                                                      *
c***********************************************************************
c                                                                      *
c                          l e g a l   n o t i c e                     *
c                                                                      *
c                                                                      *
c             this computer code material was prepared as an account   *
c             of work sponsored by the united states government.       *
c             neither the united states nor the united states          *
c             department of energy, nor any of their employees,        *
c             nor any of their contractors, subcontractors, or their   *
c             employees, makes any warranty, express or implied, or    *
c             assumes any legal liability or responsibility for the    *
c             accuracy, completeness or usefulness of any information, *
c             apparatus, produce or process disclosed, or represents   *
c             that its use would not infringe privately-owned rights   *
c                                                                      *
c***********************************************************************
      character*8 vs                                                    vax75
      character*8 execut,date,namef                                     vax75
      logical large
      common/bigprb/large
      common/bk00/numnp,numpc,numlp,neq,ndof,nlcur,numcl,numvc,
     1  ndtpts,nelmd,nmmat,numelh,numelb,numels,numelt,numdp,
     2  grvity,idirgv,nodspc,nspcor
      common/bk01/itherm,itemp,ntmp0,ntmp1
      common/bk03/ndthl,nsthl,nstsl,nstbl,nsttl,endtim,prtc,pltc,mkthf
      common/bk04/prtout,pltout,dt2old,slsfac,tssfac,ihydro,
     1 ndth,nmst,nsth,nsts,nstb,nstt,ikedit
      common/bk05/
     1 nh01,nh02,nh03,nh04,nh05,nh06,nh07,nh08,nh09,nh10,
     2 nb01,nb02,nb03,nb04,nb05,nb06,nb07,nb08,nb09,nb10,
     3 ns01,ns02,ns03,ns04,ns05,ns06,ns07,ns08,ns09,ns10,
     4 nt01,nt02,nt03,nt04,nt05,nt06,nt07,nt08,nt09,nt10
      real*8 head                                                       vax75
      common/bk06/idmmy,iadd,ifil,maxsiz,head(12),ncycle,time(2,8)
      common/bk07/n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13,n14,n15,
     1 n16,n17,n18,n19,n20,n21,n22,n23,n24,n25,n26,n27,n28,n29,n30,n31,
     2 n32,n33,n34,n35,n36,n37,n38,n39,n40,n41,n42,n43,n44,n45,
     3 n46,n47,n48,n49,n50,n51,n52,n53,n54,n55,n56,n57,n58,n59,n60,n61,
     4 n62,n63,n64,n65,n66,n67,n68,n69,n70,n71,n72,n73,n74,n75,n76,n77,
     5 n78,n79,n80,locend,iname,lendf
      common/bk08/n4a,n4b,n4c,n4d,n4e,n4f,n4g,n4h,n7a,n7b,n7c,nusir,
     1 mpusr,mpubr
      common/bk13/lc0,lc1h,lc1b,lc1s,lc1t,lc2,lc3,lc4,lc5,lc6,lc7,lc9,
     1   lc10,lc11,lc12,lc13,lc14,lc15,lc16,lc17,lc18,lb0,lb1,lb2,
     2   lc7a,lc7b
      common/bk16/numcc,numrc,numrw,nnrbs,lrb1,lrb2,lrb3,lrb4
      common/bk19/nconst(60),lenma,ncneos(15)
      common/bk20/numsv,ju,jv,nrtm,nrts,nmn,nsn,nty,nst,mst,noco,n
      common/bk26/nint
      common/bk27/irestr,irdeck,idump,ncbrrf,jdump,istrnt
      common/bk28/summss,xke,xpe,tt
      common/bk76/nthpx,nthpy,nthpz,nthsx,nthsy,nthsz
      common/bk77/gax,gay,gaz,slx,sly,slz
      common/bk78/njoydf,nwdadd,numsnc,n6a,n6b,n6c,n6d
      common/bktb/ntbsl,nods,nodm,ips,ipm,ipa,ipb,ipc,ipd,
     1            ipe,ipf,ipg,iph,ipi,ipj,ipk
      common/thfl/madd,ifth,maddbg
      common/rigidb/ nodtot, ncflag,numrbi
      common/sbc0/yield,hob,xb0,yb0,zb0,tb0,lctoa,lcyld,bunits(3)
      common/sbc1/scal,shob,range(64),stoa(64),pkp(64)
      common/effort/number
      common/rn/irnxx
      common/vsnum/vs,date
      common/beam/ pid4,xi,gw,eta(5,16,2),zeta(5,16,2),weight(5,16,2)
      common/tsbsis/h(8,5,5),pr(8,5,5),ps(8,5,5),pt(8,5,5),ipt,
     1 nip,wgts(5,5),szeta(5,5)
      common/ssbsis/sh(8,5,5),spr(8,5,5),sps(8,5,5),spt(8,5,5),ipts,
     1 nips,swgts(5,5),sszeta(5,5)
      common/shlopt/istrn,istupd,ibelyt,miter
      common/zname/execut(17)                                           vax75
      common/tmstp/tsmin,hmax,lctm
c     common/zname/execut(218)                                          cray1
      common/sinit/idrflg,idvkx,idvkv,drtol,nrcyck,drfctr,tssfdr
c     integer*4 tt_chan,sys$assign                                      vms
c     common/ttchn/tt_chan                                              vms
c     common /aux2/   ax2zz(128,10)                                     cos
c     common /aux5/   ax5zz(128,55)                                     cos
c     common /aux00/  ax00zz(128,11)                                    cos
c     common /aux10/  ax10zz(128,50)                                    cos
c     common /aux11/  ax11zz(128,38)                                    cos
c     common /aux12/  ax12zz(128,27)                                    cos
c     common /aux13/  ax13zz(128,50)                                    cos
c     common /aux14/  ax14zz(128,96)                                    cos
c     common /aux15/  ax15zz(128,9)                                     cos
c     common /aux19/  ax19zz(128,12)                                    cos
c     common /aux20/  ax20zz(128,13)                                    cos
c     common /aux33/  ax33zz(128,12)                                    cos
c     common /aux40/  ax40zz(128,18)                                    cos
c     common /aux41/  ax41zz(128,5)                                     cos
c     common /aux43/  ax43zz(128,5)                                     cos
c     common /bk61/  bk61zz(24)                                         cos
      common/ortho/orthoc(50)
      common/auxstr/aux(700)
      common/auxjn/fctr(128,18)
      common/bmsc/numsl(20)
      common/drelax/ladd,idrint
      character*63 logo
      common/clogo/logo(10)
c
c     common /   / a(1)                                                 cray1
      common /   / a(1024000)                                           unics
c     common /   / a(500000)                                            vms
c     common /   / a(500000)                                            wkstn
      common /mesage/ nsym,mes1,mes2,mes3
c
c     define a 'heap' for the file buffers (minimum length = sum of
c     buffer lengths + 2*(number of buffers) +2).
c     note: 'hloc=heap' must be included in the input to ldr.
c
c     common/heap/bufrs(25100b)                                         cray1
c     common/stack/bozos(16100)                                         ltss
c
c     common/iobuf/ioerr,iob2,iob3,iob4,iob5,iob6,iob7,iob8,iob9,iob11, ltss
c    1 iob14,iob15,iob16                                                ltss
      common/iobuf/ioerr,iob2(1080),iob3(1080),iob4(1080),iob5(1080),   vaxcs
     &       iob6(1080),iob7(1080),iob8(1080),iob9(1080),iob11(1080),   vaxcs
     &       iob14(1080),iob15(1080),iob16(1080)                        vaxcs
      character*80 lnkarg                                               unix
      common/args/lnkarg,numargs                                        unix
      common/strhx/nmsi,matsi(3,400),mxix(9),xe(3,8),ve(3,8),
     1 hisvar(100)
      common/double/iprec,ncpw,unit
      dimension itbuf(512)
c
      character*8 thfile
c
c     call link(execut,1,bufrs)                                         ltss
      call rdarg                                                        unix
      call link(execut)                                                 vaxcs
c     call idtous('print',6)                                            ltss
c     call q8ebm                                                        ltss
c
c     istat =sys$assign('tt',tt_chan,,)                                 vms
c     if (.not.istat) call lib$stop(%val(istat))                        vms
c     call enable_ctrlc                                                 vms
      call getnam(17,namef)                                             unix
      if (namef.eq.'xyzlgg') then                                       unix
c      call enablc                                                       unix
      endif                                                             unix
c
c     call chef                                                         ltss
c
      call timing (1)
c
      write(*,30) (logo(i),i=1,10),vs,date
      write ( *,40)                                                     vax75
      if (iprec.eq.2) write( *,35)
c
c     call timer(13,'ti      ',itbuf,512,'dyna3d  ',1)                  ltss
      call getnam  (4,thfile)
      if (thfile.eq.'hsp') then
           mkthf=0
      else
           mkthf=1
      endif
      call getnam  (3,namef)
      if (namef.eq.'rstxyz') go to 10
c
      nmsi=0
      call overly  (1)
      if (nmsi.ne.0) go to 10
c
      irestr=1
c
      go to 20
c
c     i n p u t    p h a s e
c
   10 call overly  (2)
c
      call timing (1)
c
c     i n i t i a l i z a t i o n   p h a s e
c
      call overly  (3)
c
c     f i n i t e   e l e m e n t
c
   20 call overly  (4)
c
      call timing (5)
c
      call adios (1)
c
   30 format(//,1x,70('*'),//,10(5x,a63,/),
     1   /10x,'dyna3d (version ',a8,')  compiled ',a8)
   35 format('  ** llnl double precision version **  ')
   40 format(//' on cray, sun, and vax computers note the following:'/, vax75
     &/,' ctrl-c interrupts dyna3d and prompts for a sense  ',          vax75
     &'switch.',/,' type the desired sense switch: sw1., sw2., etc.',   vax75
     &' to continue',/,' the execution.  dyna3d will respond as',       vax75
     &' explained in the users manual'//                                vax75
     & 3x,' type                      response'/                        vax75
     & 3x,'-----   ------------------------------------------------'    vax75
     &   ,'------------'/                                               vax75
     & 3x,'sw1.    a restart file is written and dyna3d terminates.'/   vax75
     & 3x,'sw2.    dyna3d responds with time and time step numbers.'/   vax75
     & 3x,'sw3.    a restart file is written and dyna3d continues '     vax75
     &   ,'calculations.'/                                              vax75
     & 3x,'sw4.    a plot state is written and dyna3d continues '       vax75
     &   ,'calculations.'///)                                           vax75
      end
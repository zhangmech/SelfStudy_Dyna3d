      subroutine itrpm(t,ym,temp,cm,thrml)
c     implicit double precision (a-h,o-z)                                    dp
      dimension t(*),ym(*),cm(8,*),thrml(*)
      do 10 l=2,8
      m=l-1
      if (ym(l).eq.0.0) go to 20
      if (temp.gt.t(l)) go to 10
      ratio=(temp-t(m))/(t(l)-t(m))
      go to 30
   10 continue
      m=m+1
   20 ratio=(temp-t(m-1))/(t(m)-t(m-1))
      m=m-1
   30 do 40 l=1,5
   40 thrml(l)=cm(m,l)+ratio*(cm(m+1,l)-cm(m,l))
      if (ratio.lt.1.05.and.ratio.gt.-.05) return
      write(13,50)
      write ( *,50)
      call adios (2)
c
   50 format(/' temperatures out-of-range')
      end
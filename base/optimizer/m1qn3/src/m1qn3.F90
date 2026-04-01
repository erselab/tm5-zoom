module m1qn3_core

implicit none

private

public :: m1qn3, euclid, ctcabe, ctonbe

contains

      subroutine m1qn3 (simul,prosca,ctonb,ctcab,n,x,f,g,dxmin,df1,   &
                        epsg,imode,omode,iz,dz,ndz,   &
                        indic)!,izs,rzs,dzs)
!----
!
!     M1QN3, Version 3.1, June 2006
!     Jean Charles Gilbert, Claude Lemarechal, INRIA.
!
!     M1qn3 has two running modes: the SID (Scalar Initial Scaling) mode
!     and the DIS (Diagonal Initial Scaling) mode. Both do not require
!     the same amount of storage, the same subroutines, ...
!     In the description below, items that differ in the DIS mode with
!     respect to the SIS mode are given in brakets.
!
!     Use the following subroutines:
!         M1QN3A
!         DDD, DDDS
!         NLIS0 + DCUBE (Dec 88)
!         MUPDTS, DYSTBL.
!
!     The following routines are proposed to the user in case the
!     Euclidean scalar product is used:
!         DUCLID, DTONBE, DTCABE.
!
!     La sous-routine M1QN3 est une interface entre le programme
!     appelant et la sous-routine M1QN3A, le minimiseur proprement dit.
!
!     Le module PROSCA est sense realiser le produit scalaire de deux
!     vecteurs de Rn; le module DTONB est sense realiser le changement
!     de coordonnees correspondant au changement de bases: base
!     euclidienne -> base orthonormale (pour le produit scalaire
!     PROSCA); le module CTBAB fait la transformation inverse: base
!     orthonormale -> base euclidienne.
!
!     Iz is an integer working zone for M1QN3A, its dimension is 5.
!     It is formed of 5 scalars that are set by the optimizer:
!         - the dimension of the problem,
!         - an identifier of the scaling mode,
!         - the number of updates,
!         - two pointers.
!
!     Dz est la zone de travail pour M1QN3A, de dimension ndz.
!     Elle est subdivisee en
!         3 [ou 4] vecteurs de dimension n: d,gg,[diag,]aux
!         m scalaires: alpha
!         m vecteurs de dimension n: ybar
!         m vecteurs de dimension n: sbar
!
!     m est alors le plus grand entier tel que
!         m*(2*n+1)+3*n .le. ndz [m*(2*n+1)+4*n .le. ndz)]
!     soit m := (ndz-3*n) / (2*n+1) [m := (ndz-4*n) / (2*n+1)].
!     Il faut avoir m >= 1, donc ndz >= 5n+1 [ndz >= 6n+1].
!
!     A chaque iteration la metrique est formee a partir d un multiple
!     de l'identite [d'une matrice diagonale] D qui est mise a jour m
!     fois par la formule de BFGS en utilisant les m couples {y,s} les
!     plus recents.
!
!     Reverse communication is monitored by the logical variables
!     reverse and indic.
!
!     reverse (logical, input)
!       .true.  : reverse communication
!       .false. : direct communication
!     indic (integer, input-output) has only a meaning in reverse
!       communication
!       (on entry)  = 0 stop
!                   = 1 first call
!                   = 2-4 function-gradient normally computed
!                   < 0 function-gradient could not be computed
!       (on return) > 0 please compute function-gradient
!                   = 0 m1qn3 has finished.
!
!----
!
      use m1qn3_interface,  only : iter_convergence, iter_max, sim_max, impres, io, reverse

      implicit none
!
!         arguments
!
      integer n,imode(2),omode,iz(5),ndz,indic
      real x(n),f,g(n),dxmin,df1,epsg,dz(ndz)
      external simul,prosca,ctonb,ctcab
!
!         variables locales
!
      logical inmemo,sscale
      integer ntravu,id,igg,idiag,iaux,ialpha,iybar,isbar,m,mmemo
      real d1,d2,ps
      save inmemo,sscale,ntravu,id,igg,idiag,iaux,ialpha,iybar,isbar,m,mmemo,d1,d2,ps

! --- skip if reverse (in all the subroutines, the label 9999 is used
!     for reverse communication skipping)
!
      if (reverse .and. indic.ne.1) goto 9999
!
!---- impressions initiales et controle des arguments
!
      if (impres.ge.1) then
          write (io,900) n,dxmin,df1,epsg,iter_max,sim_max,impres
          if (reverse) then
              write (io,'(5x,a)') "reverse communication"
          else
              write (io,'(5x,a)') "direct communication"
          endif
      endif
900   format (/" M1QN3 (Version 3.1, June 2006): entry point"/   &
         5x,"dimension of the problem (n):",i14/   &
         5x,"absolute precision on x (dxmin):",9x,1pd9.2/   &
         5x,"expected decrease for f (df1):",11x,1pd9.2/   &
         5x,"relative precision on g (epsg):",10x,1pd9.2/   &
         5x,"maximal number of iterations (niter):",i6/   &
         5x,"maximal number of simulations (nsim):",i6/   &
         5x,"printing level (impres):",15x,i4)
      if (n .le. 0 .or. iter_max .le. 0 .or. sim_max .le. 0 .or. dxmin .le. 0.d+0 .or. epsg .le. 0.d+0 .or. epsg .gt. 1.d+0) then
          write(io,*) 'This line is run'
          omode=2
          write(io,*) 'As is this line'
          if (reverse) indic = 0
          if (impres.ge.1) write (io,901)
901       format (/" >>> m1qn3: inconsistent call")
          return
          write(io,*) 'This line is not'
      endif
!
!---- what method
!
      if (imode(1).eq.0) then
          if (impres.ge.1) write (io,920)
  920     format (/" m1qn3: Diagonal Initial Scaling mode")
          sscale=.false.
      else
          if (impres.ge.1) write (io,921)
  921     format (/" m1qn3: Scalar Initial Scaling mode")
          sscale=.true.
      endif
!
      if ((ndz.lt.5*n+1).or.((.not.sscale).and.(ndz.lt.6*n+1))) then
          omode=2
          if (reverse) indic = 0
          if (impres.ge.1) write (io,902)
902       format (/" >>> m1qn3: not enough memory allocated")
          return
      endif
!
!---- Compute m
!
      call mupdts (sscale,inmemo,n,m,ndz)
!
!     --- Check the value of m (if (y,s) pairs in core, m will be >= 1)
!
      if (m.lt.1) then
          omode=2
          if (reverse) indic = 0
          if (impres.ge.1) write (io,9020)
 9020     format (/" >>> m1qn3: m is set too small in mupdts")
          return
      endif
!
!     --- mmemo = number of (y,s) pairs in core memory
!
      mmemo=1
      if (inmemo) mmemo=m
!
      ntravu=2*(2+mmemo)*n+m
      if (sscale) ntravu=ntravu-n
      if (impres.ge.1) write (io,903) ndz,ntravu,m
903   format (/5x,"allocated memory (ndz) :",i9/   &
               5x,"used memory :           ",i9/   &
               5x,"number of updates :     ",i9)
      if (ndz.lt.ntravu) then
          omode=2
          if (reverse) indic = 0
          if (impres.ge.1) write (io,902)
          return
      endif
!
      if (impres.ge.1) then
          if (inmemo) then
              write (io,907)
          else
              write (io,908)
          endif
      endif
907   format (5x,"(y,s) pairs are stored in core memory")
908   format (5x,"(y,s) pairs are stored by the user")
!
!---- cold start or warm restart ?
!     check iz: iz(1)=n, iz(2)=(0 if DIS, 1 if SIS),
!               iz(3)=m, iz(4)=jmin, iz(5)=jmax
!
      if (imode(2).eq.0) then
          if (impres.ge.1) write (io,922)
      else
          iaux=0
          if (sscale) iaux=1
          if (iz(1).ne.n.or.iz(2).ne.iaux.or.iz(3).ne.m.or.iz(4).lt.1.or.iz(5).lt.1.or.iz(4).gt.iz(3).or.iz(5).gt.iz(3)) then
              omode=2
              if (reverse) indic = 0
              if (impres.ge.1) write (io,923)
              return
          endif
          if (impres.ge.1) write (io,924)
      endif
  922 format (/" m1qn3: cold start"/ 1x)
  923 format (/" >>> m1qn3: inconsistent iz for a warm restart")
  924 format (/" m1qn3: warm restart"/ 1x)
      iz(1)=n
      iz(2)=0
      if (sscale) iz(2)=1
      iz(3)=m
!
!---- split the working zone dz
!
      idiag=1
      iybar=idiag+n
      if (sscale) iybar=1
      isbar=iybar+n*mmemo
      id=isbar+n*mmemo
      igg=id+n
      iaux=igg+n
      ialpha=iaux+n
!
!---- call the optimization code
!
 9999 continue
      call m1qn3a (simul,prosca,ctonb,ctcab,n,x,f,g,dxmin,df1,epsg,   &
                   imode,omode,inmemo,iz(3),iz(4),   &
                   iz(5),dz(id),dz(igg),dz(idiag),dz(iaux),dz(ialpha),   &
                   dz(iybar),dz(isbar),indic) !,izs,rzs,dzs)
      if (reverse .and. indic.ne.0) return
!
!---- impressions finales
!
      if (impres.ge.1) write (io,905) omode,iter_max,sim_max,epsg
905   format (/1x,79("-")/   &
              /" m1qn3: output mode is ",i2   &
              /5x,"number of iterations: ",i14   &
              /5x,"number of simulations: ",i13   &
              /5x,"realized relative precision on g: ",1pd9.2)
      call prosca (n,x,x,ps)!,izs,rzs,dzs)
      d1=sqrt(ps)
      call prosca (n,g,g,ps) !,izs,rzs,dzs)
      d2=sqrt(ps)
      if (impres.ge.1) write (io,906) d1,f,d2
906   format (5x,"norm of x = ",1pd15.8   &
             /5x,"f         = ",1pd15.8   &
             /5x,"norm of g = ",1pd15.8)
      write(io,*) '  m1qn3: optimized state found => stop'
      ! Note, for this point, J and dJ are already computed, but
      ! in the communication file, we should set congrad_finished to a different number.
      return
      end subroutine m1qn3
!
!-----------------------------------------------------------------------
!
      subroutine m1qn3a (simul,prosca,ctonb,ctcab,n,x,f,g,dxmin,df1,   &
                         epsg,imode,omode,inmemo,m,   &
                         jmin,jmax,d,gg,diag,aux,alpha,ybar,sbar,   &
                         indic)!,izs,rzs,dzs)
!----
!
!     Code d'optimisation proprement dit.
!
!----
     use m1qn3_interface,  only : iter_convergence, iter_max, sim_max, impres, io, reverse

      implicit none
!
!         arguments
!
      logical inmemo
      integer n,imode(2),omode,m,jmin,jmax,indic!,izs(*)
!      real rzs(*)
      real x(n),f,g(n),dxmin,df1,epsg,d(n),gg(n),diag(n),aux(n),alpha(m),ybar(n,1),sbar(n,1)!,dzs(*)
      external simul,prosca,ctonb,ctcab
!
!         variables locales
!
      logical sscale,cold,warm
      integer i,moderl,isim,jcour,niter
      real d1,t,tmin,tmax,gnorm,eps1,ff,preco,precos,ys,den,dk,dk1,ps,ps2,hp0
      save sscale,cold,warm,i,moderl,isim,jcour,d1,t,tmin,tmax,gnorm,eps1,ff,preco,precos,ys,den,dk,dk1,ps,ps2,hp0
!
!         parametres
!
      real rm1,rm2
      parameter (rm1=0.0001d+0,rm2=0.99d+0)
      real pi
      parameter (pi=3.1415927d+0)
      real rmin

      character(80) :: s_file, y_file
!
! --- skip if reverse
!
      if (reverse .and. indic.ne.1) goto 9999
!
!---- initialisation
!
      rmin=1.d-20
!
      sscale=.true.
      if (imode(1).eq.0) sscale=.false.
!
      warm=.false.
      if (imode(2).eq.1) warm=.true.
      cold=.not.warm
!
      niter=0
      isim=1
      eps1=1.d+0
!
      call prosca (n,g,g,ps)!,izs,rzs,dzs)
      gnorm=sqrt(ps)
      if (impres.ge.1) write (io,900) f,gnorm
  900 format (5x,"f         = ",1pd15.8   &
             /5x,"norm of g = ",1pd15.8)
      if (gnorm.lt.rmin) then
          omode=2
          if (impres.ge.1) write (io,901)
          goto 1000
      endif
  901 format (/" >>> m1qn3a: initial gradient is too small")
!
!     --- initialisation pour dd
!
      if (cold) then
          jmin=1
          jmax=0
      endif
      jcour=1
      if (inmemo) jcour=jmax
!
!     --- mise a l'echelle de la premiere direction de descente
!
      if (cold) then
!
!         --- use Fletcher's scaling and initialize diag to 1.
!
          precos=2.d+0*df1/gnorm**2
          do 10 i=1,n
              d(i)=-g(i)*precos
              diag(i)=1.d+0
   10     continue
          if (impres.ge.5) write(io,902) precos
          if (impres.ge.5) write(io,*) " df1: the thing that can be different = ", df1
          if (impres.ge.5) write(io,*) " gnorm: but to be really, really sure = ", gnorm
          !if (impres.ge.5) write(io,*) " Fletcher scaling of gradient : d = ",d
          !write(io,*) 'quit m1qn3 manually in m1qn3__m1qn3.F90 line 357'
          !stop
  902     format (/" m1qn3a: descent direction -g: precon = ",d10.3)
      else
!
!         --- use the matrix stored in [diag and] the (y,s) pairs
!
          if (sscale) then
              call prosca (n,ybar(1,jcour),ybar(1,jcour),ps)!,izs,rzs,dzs)
              precos=1.d+0/ps
          endif
          do 11 i=1,n
              d(i)=-g(i)
  11      continue
          if (inmemo) then
              call dd  (prosca,ctonb,ctcab,n,sscale,m,d,aux,jmin,jmax, &
                        precos,diag,alpha,ybar,sbar)!,izs,rzs,dzs)
          else
              call dds (prosca,ctonb,ctcab,n,sscale,m,d,aux,jmin,jmax, &
                        precos,diag,alpha,ybar,sbar)!,izs,rzs,dzs)
          endif
      endif
!
      if (impres.eq.3) then
          write(io,903)
          write(io,904)
      endif
      if (impres.eq.4) write(io,903)
  903 format (/1x,79("-"))
  904 format (1x)
!
!     --- initialisation pour mlis3
!
      tmax=1.d+20
      call prosca (n,d,g,hp0)!,izs,rzs,dzs)
      if (hp0.ge.0.d+0) then
          omode=7
          if (impres.ge.1) write (io,905) niter,hp0
          goto 1000
      endif
  905 format (/" >>> m1qn3 (iteration ",i2,"): "   &
              /5x," the search direction d is not a ",   &
               "descent direction: (g,d) = ",d12.5)
!
!     --- compute the angle (-g,d)
!
      if (warm.and.impres.ge.5) then
          call prosca (n,g,g,ps)!,izs,rzs,dzs)
          ps=sqrt(ps)
          call prosca (n,d,d,ps2)!,izs,rzs,dzs)
          ps2=sqrt(ps2)
          ps=hp0/ps/ps2
          ps=min(-ps,1.0)
          ps=acos(ps)
          d1=ps*180.d+0/pi
          write (io,906) d1
      endif
  906 format (/" m1qn3: descent direction d: ",   &
              "angle(-g,d) = ",f5.1," degrees")
!
!---- Debut de l'iteration. on cherche x(k+1) de la forme x(k) + t*d,
!     avec t > 0. On connait d.
!
!         Debut de la boucle: etiquette 100,
!         Sortie de la boucle: goto 1000.
!
100   niter=niter+1

      if (.not.reverse .and. impres.lt.0) then
          if (mod(niter,-impres).eq.0) then
              indic=1
              call simul (indic,n,x,f,g,1)!,izs,rzs,dzs,1)
          endif
      endif
      if (impres.ge.5) write(io,903)
      if (impres.ge.4) write(io,904)
      if (impres.ge.3) write(io,910) niter,isim,f,hp0
  910 format (" m1qn3: iter ",i3,", simul ",i3,", f=",1pd15.8,", h'(0)=",d12.5)
      do 101 i=1,n
          gg(i)=g(i)
101   continue
      ff=f
!
!     --- recherche lineaire et nouveau point x(k+1)
!
      if (impres.ge.5) write (io,911)
  911 format (/" m1qn3: line search")
!
!         --- calcul de tmin
!
      tmin=0.d+0
      do 200 i=1,n
          tmin=max(tmin,abs(d(i)))
200   continue
      tmin=dxmin/tmin
      t=1.d+0
      d1=hp0
!
 9999 continue

      call mlis3 (n,simul,prosca,x,f,d1,t,tmin,tmax,d,g,rm2,rm1,   &
                  moderl,isim,sim_max,aux,   &
                  indic)!,izs,rzs,dzs)
!      write(io,*) 'output of mlis3: moderl: ',moderl, ' indic: ',indic

      if (reverse .and. indic.ne.1) return
!
!         --- mlis3 renvoie les nouvelles valeurs de x, f et g
!
      if (moderl.ne.0) then
          if (moderl.lt.0) then
!
!             --- calcul impossible
!                 t, g: ou les calculs sont impossibles
!                 x, f: ceux du t_gauche (donc f <= ff)
!
              omode=moderl
          elseif (moderl.eq.1) then
!
!             --- descente bloquee sur tmax
!                 [sortie rare (!!) d'apres le code de mlis3]
!
              omode=3
              if (impres.ge.1) write(io,912) niter
  912         format (/" >>> m1qn3 (iteration ",i3,   &
                      "): line search blocked on tmax: ",   &
                      "decrease the scaling")
          elseif (moderl.eq.4) then
!
!             --- nsim atteint
!                 x, f: ceux du t_gauche (donc f <= ff)
!
              omode=5
          elseif (moderl.eq.5) then
!
!             --- arret demande par l'utilisateur (indic = 0)
!                 x, f: ceux en sortie du simulateur
!
              omode=0
          elseif (moderl.eq.6) then
!
!             --- arret sur dxmin ou appel incoherent
!                 x, f: ceux du t_gauche (donc f <= ff)
!
              omode=6
          endif
          goto 1000
      endif
!
! NOTE: stopping tests are now done after having updated the matrix, so
! that update information can be stored in case of a later warm restart
!
!     --- mise a jour de la matrice
!
      if (m.gt.0) then
!
!         --- mise a jour des pointeurs
!
          jmax=jmax+1
          if (jmax.gt.m) jmax=jmax-m
          if ((cold .and. niter .gt. m) .or. (warm .and. jmin .eq. jmax)) then
              jmin=jmin+1
              if (jmin.gt.m) jmin=jmin-m
          endif
          if (inmemo) jcour=jmax
!
!         --- y, s et (y,s)
!
          do 400 i=1,n
              sbar(i,jcour)=t*d(i)
              ybar(i,jcour)=g(i)-gg(i)
400       continue
          if (impres.ge.5) then
              call prosca (n,sbar(1,jcour),sbar(1,jcour),ps)!,izs,rzs,dzs)
              dk1=sqrt(ps)
              if (niter.gt.1) write (io,930) dk1/dk
  930         format (/" m1qn3: convergence rate, s(k)/s(k-1) = ",1pd12.5)
              dk=dk1
          endif
          call prosca (n,ybar(1,jcour),sbar(1,jcour),ys)!,izs,rzs,dzs)
          if (ys.le.0.d+0) then
              omode=7
              if (impres.ge.1) write (io,931) niter,ys
  931         format (/" >>> m1qn3 (iteration ",i2,   &
                      "): the scalar product (y,s) = ",d12.5   &
                      /27x,"is not positive")
              goto 1000
          endif
!
!         --- ybar et sbar
!
          d1=sqrt(1.d+0/ys)
          do 410 i=1,n
              sbar(i,jcour)=d1*sbar(i,jcour)
              ybar(i,jcour)=d1*ybar(i,jcour)
  410     continue
          if (.not.inmemo) call ystbl (.true.,ybar,sbar,n,jmax)
!
!         --- compute the scalar or diagonal preconditioner
!
          if (impres.ge.5) write(io,932)
  932     format (/" m1qn3: matrix update:")
!
!             --- Here is the Oren-Spedicato factor, for scalar scaling
!
          if (sscale) then
              call prosca (n,ybar(1,jcour),ybar(1,jcour),ps)!,izs,rzs,dzs)
              precos=1.d+0/ps
!
              if (impres.ge.5) write (io,933) precos
  933         format (5x,"Oren-Spedicato factor = ",d10.3)
!
!             --- Scale the diagonal to Rayleigh's ellipsoid.
!                 Initially (niter.eq.1) and for a cold start, this is
!                 equivalent to an Oren-Spedicato scaling of the
!                 identity matrix.
!
          else
              call ctonb (n,ybar(1,jcour),aux)!,izs,rzs,dzs)
              ps=0.d0
              do 420 i=1,n
                  ps=ps+diag(i)*aux(i)*aux(i)
  420         continue
              d1=1.d0/ps
              if (impres.ge.5) then
                  write (io,934) d1
  934             format(5x,"fitting the ellipsoid: factor = ",1pd10.3)
              endif
              do 421 i=1,n
                  diag(i)=diag(i)*d1
  421         continue
!
!             --- update the diagonal
!                 (gg is used as an auxiliary vector)
!
              call ctonb (n,sbar(1,jcour),gg)!,izs,rzs,dzs)
              ps=0.d0
              do 430 i=1,n
                  ps=ps+gg(i)*gg(i)/diag(i)
  430         continue
              den=ps
              do 431 i=1,n
                  diag(i)=1.d0/(1.d0/diag(i)+aux(i)**2-(gg(i)/diag(i))**2/den)
                  if (diag(i).le.0.d0) then
                      if (impres.ge.5) write (io,935) i,diag(i),rmin
                      diag(i)=rmin
                  endif
  431         continue
  935         format (/" >>> m1qn3-WARNING: diagonal element ",i8,   &
                       " is negative (",d10.3,"), reset to ",d10.3)
!
              if (impres.ge.5) then
                  ps=0.d0
                  do 440 i=1,n
                      ps=ps+diag(i)
  440             continue
                  ps=ps/n
                  preco=ps
!
                  ps2=0.d0
                  do 441 i=1,n
                      ps2=ps2+(diag(i)-ps)**2
  441             continue
                  ps2=sqrt(ps2/n)
                  write (io,936) preco,ps2
  936             format (5x,"updated diagonal: average value = ",   &
                          1pd10.3,", sqrt(variance) = ",d10.3)
              endif
          endif
      endif

!
!     --- tests d'arret
!
      call prosca(n,g,g,ps)!,izs,rzs,dzs)
      eps1=ps
      write(io,'("Compared to initial grad norm of ", es12.5,", current grad norm = ", es12.5, " (reduction ", es9.2, ")")') &
        gnorm, sqrt(eps1), gnorm/sqrt(eps1)
      eps1=sqrt(eps1)/gnorm
!
      if (impres .ge. 5) write (io,940) eps1
  940 format (/" m1qn3: stopping criterion on g: ",1pd12.5)
      if (eps1.lt.epsg) then
          omode=1 ! gradient norm below a certain threshold
          goto 1000
      endif
      if (niter .eq. iter_max) then
          omode=4 ! maximum iterations reached
          if (impres.ge.1) write (io,941) niter
  941     format (/" >>> m1qn3 (iteration ",i3,   &
                  "): maximal number of iterations")
          goto 1000
      endif
      if (isim .gt. sim_max) then
          omode=5 ! maximum iterations (of some other sort) reached
          if (impres.ge.1) write (io,942) niter,isim
  942     format (/" >>> m1qn3 (iteration ",i3,"): ",i6,   &
                 " simulations (maximal number reached)")
          goto 1000
      endif
      if (niter .ge. iter_convergence) then
          omode = 1 ! number of iterations required for convergence reached
          goto 1000
      end if
!
!     --- calcul de la nouvelle direction de descente d = - H.g
!
      if (m.eq.0) then
          preco=2.d0*(ff-f)/(eps1*gnorm)**2
          do 500 i=1,n
              d(i)=-g(i)*preco
  500     continue
      else
          do 510 i=1,n
              d(i)=-g(i)
  510     continue
          if (inmemo) then
              call dd (prosca,ctonb,ctcab,n,sscale,m,d,aux,jmin,jmax,   &
                        precos,diag,alpha,ybar,sbar)!,izs,rzs,dzs)
          else
              call dds (prosca,ctonb,ctcab,n,sscale,m,d,aux,jmin,jmax,   &
                         precos,diag,alpha,ybar,sbar)!,izs,rzs,dzs)
          endif
      endif
!
!         --- test: la direction d est-elle de descente ?
!             hp0 sera utilise par mlis3
!
      call prosca (n,d,g,hp0)!,izs,rzs,dzs)
      if (hp0.ge.0.d+0) then
          omode=7
          if (impres.ge.1) write (io,905) niter,hp0
          goto 1000
      endif
      if (impres.ge.5) then
          call prosca (n,g,g,ps)!,izs,rzs,dzs)
          ps=sqrt(ps)
          call prosca (n,d,d,ps2)!,izs,rzs,dzs)
          ps2=sqrt(ps2)
          ps=hp0/ps/ps2
          ps=min(-ps,1.0)
          ps=acos(ps)
          d1=ps
          d1=d1*180.d0/pi
          write (io,906) d1
      endif
!
!---- on poursuit les iterations
!
      goto 100
!
!---- retour
!
 1000 continue
!     --- n1qn3 has finished for ever: hence indic = 0
      indic=0
      epsg=eps1
      return
      end subroutine m1qn3a
!
!-----------------------------------------------------------------------
!
      subroutine dd (prosca,ctonb,ctcab,n,sscale,nm,depl,aux,jmin,jmax,   &
                     precos,diag,alpha,ybar,sbar)!,izs,rzs,dzs)
!----
!
!     calcule le produit H.g ou
!         . H est une matrice construite par la formule de bfgs inverse
!           a nm memoires a partir de la matrice diagonale diag
!           dans un espace hilbertien dont le produit scalaire
!           est donne par prosca
!           (cf. J. Nocedal, Math. of Comp. 35/151 (1980) 773-782)
!         . g est un vecteur de dimension n (en general le gradient)
!
!     la matrice diag apparait donc comme un preconditionneur diagonal
!
!     depl = g (en entree), = H g (en sortie)
!
!     la matrice H est memorisee par les vecteurs des tableaux
!     ybar, sbar et les pointeurs jmin, jmax
!
!     alpha(nm) est une zone de travail
!
!     izs(*),rzs(*),dzs(*) sont des zones de travail pour prosca
!
!----
!
      implicit none
!
!         arguments
!
      logical sscale
      integer n,nm,jmin,jmax!,izs(*)
!      real rzs(*)
      real depl(n),precos,diag(n),alpha(nm),ybar(n,1),sbar(n,1),aux(n)!,dzs(*)
      external prosca,ctonb,ctcab
!
!         variables locales
!
      integer jfin,i,j,jp
      real r,ps
!
      jfin=jmax
      if (jfin.lt.jmin) jfin=jmax+nm
!
!         phase de descente
!
      do 100 j=jfin,jmin,-1
          jp=j
          if (jp.gt.nm) jp=jp-nm
          call prosca (n,depl,sbar(1,jp),ps)!,izs,rzs,dzs)
          r=ps
          alpha(jp)=r
          do 20 i=1,n
              depl(i)=depl(i)-r*ybar(i,jp)
20        continue
100   continue
!
!         preconditionnement
!
      if (sscale) then
          do 150 i=1,n
              depl(i)=depl(i)*precos
  150     continue
      else
          call ctonb (n,depl,aux)!,izs,rzs,dzs)
          do 151 i=1,n
              aux(i)=aux(i)*diag(i)
  151     continue
          call ctcab (n,aux,depl)!,izs,rzs,dzs)
      endif
!
!         remontee
!
      do 200 j=jmin,jfin
          jp=j
          if (jp.gt.nm) jp=jp-nm
          call prosca (n,depl,ybar(1,jp),ps)!,izs,rzs,dzs)
          r=alpha(jp)-ps
          do 120 i=1,n
              depl(i)=depl(i)+r*sbar(i,jp)
120       continue
200   continue
      return
      end subroutine dd
!
!-----------------------------------------------------------------------
!
      subroutine dds (prosca,ctonb,ctcab,n,sscale,nm,depl,aux,jmin,   &
                       jmax,precos,diag,alpha,ybar,sbar)!,izs,rzs,dzs)
!----
!
!     This subroutine has the same role as dd (computation of the
!     product H.g). It supposes however that the (y,s) pairs are not
!     stored in core memory, but on a devise chosen by the user.
!     The access to this devise is performed via the subroutine ystbl.
!
!----
!
      implicit none
!
!         arguments
!
      logical sscale
      integer n,nm,jmin,jmax!,izs(*)
!      real rzs(*)
      real depl(n),precos,diag(n),alpha(nm),ybar(n),sbar(n),aux(n)!,dzs(*)
      external prosca,ctonb,ctcab
!
!         variables locales
!
      integer jfin,i,j,jp
      real r,ps
!
      jfin=jmax
      if (jfin.lt.jmin) jfin=jmax+nm
!
!         phase de descente
!
      do 100 j=jfin,jmin,-1
          jp=j
          if (jp.gt.nm) jp=jp-nm
          call ystbl (.false.,ybar,sbar,n,jp)
          call prosca (n,depl,sbar,ps)!,izs,rzs,dzs)
          r=ps
          alpha(jp)=r
          do 20 i=1,n
              depl(i)=depl(i)-r*ybar(i)
20        continue
100   continue
!
!         preconditionnement
!
      if (sscale) then
          do 150 i=1,n
              depl(i)=depl(i)*precos
  150     continue
      else
          call ctonb (n,depl,aux)!,izs,rzs,dzs)
          do 151 i=1,n
              aux(i)=aux(i)*diag(i)
  151     continue
          call ctcab (n,aux,depl)!,izs,rzs,dzs)
      endif
!
!         remontee
!
      do 200 j=jmin,jfin
          jp=j
          if (jp.gt.nm) jp=jp-nm
          call ystbl (.false.,ybar,sbar,n,jp)
          call prosca (n,depl,ybar(1),ps)!,izs,rzs,dzs)
          r=alpha(jp)-ps
          do 120 i=1,n
              depl(i)=depl(i)+r*sbar(i)
120       continue
200   continue
      return
      end subroutine dds
!
!-----------------------------------------------------------------------
!
      subroutine mlis3 (n,simul,prosca,x,f,fpn,t,tmin,tmax,d,g,   &
                        amd,amf,logic,nap,napmax,xn,   &
                        indic)!,izs,rzs,dzs)
! ----
!
!     mlis3 + minuscules + commentaires
!     + version amelioree (XII 88): interpolation cubique systematique
!       et anti-overflows
!     + declaration variables (II/89, JCG).
!     + barr is also progressively decreased (12/93, CL & JChG).
!       barmul is set to 5.
!
!     ----------------------------------------------------------------
!
!        en sortie logic =
!
!        0          descente serieuse
!        1          descente bloquee sur tmax
!        4          nap > napmax
!        5          retour a l'utilisateur
!        6          fonction et gradient pas d'accord
!        < 0        contrainte implicite active
!
!        en sortie indic =
!        1           mlis3 a termine
!        4           calcul fonction-gradient
!
! ----
!
      use m1qn3_interface,  only : impres, io, reverse
      implicit none
!
! --- arguments
!
      integer n,logic,nap,napmax,indic!,izs(*)
!      real rzs(*)
      real x(n),f,fpn,t,tmin,tmax,d(n),g(n),amd,amf,xn(n)!,dzs(*)
      external simul,prosca
!
! --- variables locales
!
      logical t_increased
      integer i,indica,indicd
      real tesf,tesd,tg,fg,fpg,td,ta,fa,fpa,d2,fn,fp,ffn,fd,   &
           fpd,z,test,barmin,barmul,barmax,barr,gauche,droite,taa,ps
      save t_increased,i,indica,indicd,tesf,tesd,tg,fg,fpg,td,ta,fa,   &
          fpa,d2,fn,fp,ffn,fd,fpd,z,test,barmin,barmul,barmax,barr,   &
          gauche,droite,taa,ps
!
 1000 format (/4x," mlis3   ",4x,"fpn=",1pd10.3," d2=",d9.2,   &
       "  tmin=",d9.2," tmax=",d9.2)
 1001 format (/4x," mlis3",3x,"stop on tmin",8x,   &
         "step",11x,"functions",5x,"derivatives")
 1002 format (4x," mlis3",37x,1pd10.3,2d11.3)
 1003 format (4x," mlis3",1pd14.3,2d11.3)
 1004 format (4x," mlis3",37x,1pd10.3," indic=",i3)
 1005 format (4x," mlis3",14x,1pd18.8,d18.8,d11.3)
 1006 format (4x," mlis3",14x,1pd18.8,"      indic=",i3)
 1007 format (/4x," mlis3",10x,"tmin forced to tmax")
 1008 format (/4x," mlis3",10x,"inconsistent call")
!
! --- skip if reverse
!
      if (reverse .and. indic.ne.1) goto 9999
!
      if (n.gt.0 .and. fpn.lt.0.d0 .and. t.gt.0.d0   &
       .and. tmax.gt.0.d0 .and. amf.gt.0.d0   &
       .and. amd.gt.amf .and. amd.lt.1.d0) go to 5
      logic=6
      go to 999
    5 tesf=amf*fpn
      tesd=amd*fpn
      barmin=0.01d0
      barmul=5.d0
      barmax=0.3d0
      barr=barmin
      td=0.d0
      tg=0.d0
      fn=f
      fg=fn
      fpg=fpn
      ta=0.d0
      fa=fn
      fpa=fpn
      call prosca (n,d,d,ps)!,izs,rzs,dzs)
      d2=ps
!
!               elimination d'un t initial ridiculement petit
!
!<
!     if (t.gt.tmin) go to 20
!     t=tmin
!     if (t.le.tmax) go to 20
!     if (imp.gt.0) write (io,1007)
!     tmin=tmax
!  20 if (fn+t*fpn.lt.fn+0.9d0*t*fpn) go to 30
!     t=2.d0*t
!     go to 20
! changed into
      if (t.lt.tmin) then
          t=tmin
          if (impres .ge. 4) write (io,'(a)') ' mlis3: initial step-size increased to tmin'
          if (t.gt.tmax) then
              if (impres .gt. 0) write (io,1007)
              tmin=tmax
          endif
      endif
      t_increased = .false.
      do while (fn+t*fpn.ge.fn+0.9d0*t*fpn)
          t_increased = .true.
          t = 2.d0*t
      enddo
      if (t_increased .and. (impres .ge. 4)) write (io,'(a,1pd10.3)')   &
          ' mlis3: initial step-size increased to ',t

      !print*,'  mlis3: incoming state: ',x

!>
   30 indica=1
      logic=0
      if (t.gt.tmax) then
          t=tmax
          logic=1
      endif
      if (impres .ge. 4) write (io,1000) fpn,d2,tmin,tmax
!
!     --- nouveau x
!         initialize xn to the current iterate
!         use x as the trial iterate
!
      do i=1,n
          xn(i)=x(i)
          x(i)=xn(i)+t*d(i)
      enddo

      !print*,'  mlis3: new state x+t*d: ',x
!      print*,'  mlis3: t-step:          ',t
      !print*,'  mlis3: direction d:     ',d

!
! --- boucle
!
  100 nap=nap+1
      if(nap.gt.napmax) then
          logic=4
          fn=fg
          do i=1,n
              xn(i)=xn(i)+tg*d(i)
          enddo
          go to 999
      endif
!
!     --- appel simulateur
!
      indic=4
      if (reverse) then
          return
      else
          !print*, '  mlis3: call simul with state: ',x
          call simul(indic,n,x,f,g,0)!,izs,rzs,dzs, 0)
          !print*, '  mlis3: result from simul, Jtot:  ',f
          !print*, '  mlis3: result from simul, g:     ',g
          !print*, '  mlis3: indic from simul:         ',indic
      endif
 9999 continue
      if (indic.eq.0) then
!
!         --- arret demande par l'utilisateur
!
          logic=5
          fn=f
          do 170 i=1,n
              xn(i)=x(i)
  170     continue
          go to 999
      endif
      if(indic.lt.0) then
!
!         --- les calculs n'ont pas pu etre effectues par le simulateur
!
          td=t
          indicd=indic
          logic=0
          if (impres .ge. 4) write (io,1004) t,indic
          t=tg+0.1d0*(td-tg)
          go to 905
      endif
!
!     --- les tests elementaires sont faits, on y va
!
      call prosca (n,d,g,ps)!,izs,rzs,dzs)
      fp=ps
!
!     --- premier test de Wolfe
!
      ffn=f-fn
      if(ffn.gt.t*tesf) then
          td=t
          fd=f
          fpd=fp
          indicd=indic
          logic=0
          if(impres .ge. 4) write (io,1002) t,ffn,fp
          go to 500
      endif

      !print*,'111111111111111111111111111111'
      !print*,'1 First test de Wolfe passed 1'
      !print*,'111111111111111111111111111111'

!
!     --- test 1 ok, donc deuxieme test de Wolfe
!
      if(impres .ge. 4) write (io,1003) t,ffn,fp
      if(fp.gt.tesd) then
          logic=0
          go to 320
      endif
      if (logic.eq.0) go to 350

      !print*,'2222222222222222222222222222222'
      !print*,'2 Second test de Wolfe passed 2'
      !print*,'2222222222222222222222222222222'

!
!     --- test 2 ok, donc pas serieux, on sort
!
  320 fn=f
      do 330 i=1,n
          xn(i)=x(i)
  330 continue
      go to 999
!
!
!
  350 tg=t
      fg=f
      fpg=fp
      if(td.ne.0.d0) go to 500
!
!              extrapolation
!
      taa=t
      gauche=(1.d0+barmin)*t
      droite=10.d0*t
      call ecube (t,f,fp,ta,fa,fpa,gauche,droite)
      ta=taa
      if(t.lt.tmax) go to 900
      logic=1
      t=tmax
      go to 900
!
!              interpolation
!
  500 if(indica.le.0) then
          ta=t
          t=0.9d0*tg+0.1d0*td
          go to 900
      endif
      test=barr*(td-tg)
      gauche=tg+test
      droite=td-test
      taa=t
      call ecube (t,f,fp,ta,fa,fpa,gauche,droite)
      ta=taa
      if (t.gt.gauche .and. t.lt.droite) then
          barr=max(barmin,barr/barmul)
!         barr=barmin
        else
          barr=min(barmul*barr,barmax)
      endif
!
! --- fin de boucle
!     - t peut etre bloque sur tmax
!       (venant de l'extrapolation avec logic=1)
!
  900 fa=f
      fpa=fp
  905 indica=indic
!
! --- faut-il continuer ?
!
      if (td.eq.0.d0) go to 950
      if (td-tg.lt.tmin) go to 920
!
!     --- limite de precision machine (arret de secours) ?
!
      do 910 i=1,n
          z=xn(i)+t*d(i)
          if (z.ne.xn(i).and.z.ne.x(i)) go to 950
  910 continue
!
! --- arret sur dxmin ou de secours
!
  920 logic=6
!
!     si indicd<0, derniers calculs non faits par simul
!
      if (indicd.lt.0) logic=indicd
!
!     si tg=0, xn = xn_depart,
!     sinon on prend xn=x_gauche qui fait decroitre f
!
      if (tg.eq.0.d0) go to 940
      fn=fg
      do 930 i=1,n
  930 xn(i)=xn(i)+tg*d(i)
  940 if (impres .le. 0) go to 999
      write (io,1001)
      write (io,1005) tg,fg,fpg
      if (logic.eq.6) write (io,1005) td,fd,fpd
      if (logic.eq.7) write (io,1006) td,indicd
      go to 999
!
!               recopiage de x et boucle
!
  950 do 960 i=1,n
  960 x(i)=xn(i)+t*d(i)
      go to 100
!     --- linesearch finished, no skip at next entry in mlis3
  999 indic=1
      return
      end subroutine mlis3
!
!
!-----------------------------------------------------------------------
!
      subroutine ecube (t,f,fp,ta,fa,fpa,tlower,tupper)
!
      implicit none
!
! --- arguments
!
      real sign,den,anum,t,f,fp,ta,fa,fpa,tlower,tupper
!
! --- variables locales
!
      real z1,b,discri
!
!           Using f and fp at t and ta, computes new t by cubic formula
!           safeguarded inside [tlower,tupper].
!
      z1=fp+fpa-3.d0*(fa-f)/(ta-t)
      b=z1+fp
!
!              first compute the discriminant (without overflow)
!
      if (abs(z1).le.1.d0) then
          discri=z1*z1-fp*fpa
        else
          discri=fp/z1
          discri=discri*fpa
          discri=z1-discri
          if (z1.ge.0.d0 .and. discri.ge.0.d0) then
              discri=sqrt(z1)*sqrt(discri)
              go to 120
          endif
          if (z1.le.0.d0 .and. discri.le.0.d0) then
              discri=sqrt(-z1)*sqrt(-discri)
              go to 120
          endif
          discri=-1.d0
      endif
      if (discri.lt.0.d0) then
          if (fp.lt.0.d0) t=tupper
          if (fp.ge.0.d0) t=tlower
          go to 900
      endif
!
!  discriminant nonnegative, compute solution (without overflow)
!
      discri=sqrt(discri)
  120 if (t-ta.lt.0.d0) discri=-discri
      sign=(t-ta)/abs(t-ta)
      if (b*sign.gt.0.d+0) then
          t=t+fp*(ta-t)/(b+discri)
        else
          den=z1+b+fpa
          anum=b-discri
          if (abs((t-ta)*anum).lt.(tupper-tlower)*abs(den)) then
              t=t+anum*(ta-t)/den
            else
              t=tupper
          endif
      endif
  900 t=max(t,tlower)
      t=min(t,tupper)
      return
      end subroutine ecube
!
!-----------------------------------------------------------------------
!
      subroutine mupdts (sscale,inmemo,n,m,nrz)
!
      implicit none
!
!         arguments
!
      logical sscale,inmemo
      integer n,m,nrz
!----
!
!     On entry:
!       sscale: .true. if scalar initial scaling,
!               .false. if diagonal initial scaling
!       n:      number of variables
!
!     This routine has to return:
!       m:      the number of updates to form the approximate Hessien H,
!       inmemo: .true., if the vectors y and s used to form H are stored
!                  in core memory,
!               .false. otherwise (storage of y and s on disk, for
!                  instance).
!     When inmemo=.false., the routine "ystbl", which stores and
!     restores (y,s) pairs, has to be rewritten.
!
!----
!
      if (sscale) then
          m=(nrz-3*n)/(2*n+1)
      else
          m=(nrz-4*n)/(2*n+1)
      endif
      inmemo=.true.
      return
      end subroutine mupdts
!
!-----------------------------------------------------------------------
!
      subroutine ystbl (store,ybar,sbar,n,j)
!----
!
!     This subroutine should store (if store = .true.) or restore
!     (if store = .false.) a pair (ybar,sbar) at or from position
!     j in memory. Be sure to have 1 <= j <= m, where m in the number
!     of updates specified by subroutine mupdts.
!
!     The subroutine is used only when the (y,s) pairs are not
!     stored in core memory in the arrays ybar(.,.) and sbar(.,.).
!     In this case, the subroutine has to be written by the user.
!
!----
!
      implicit none
!
!         arguments
!
      logical store
      integer n,j
      real ybar(n),sbar(n)
!
      return
      end subroutine ystbl
!
!-----------------------------------------------------------------------
!
      subroutine ctonbe (n,u,v)!,izs,rzs,dzs)
!
      implicit none
      integer n!,izs(*)
!      real rzs(*)
      real u(1),v(1)!,dzs(*)
!
      integer i
!
      do i=1,n
          v(i)=u(i)
      enddo
      return
      end subroutine ctonbe
!
!-----------------------------------------------------------------------
!
      subroutine ctcabe (n,u,v)!,izs,rzs,dzs)
!
      implicit none
      integer n!,izs(*)
!      real rzs(*)
      real u(1),v(1)!,dzs(*)
!
      integer i
!
      do i=1,n
          v(i)=u(i)
      enddo
      return
      end subroutine ctcabe
!
!-----------------------------------------------------------------------
!
      subroutine euclid (n,x,y,ps)!,izs,rzs,dzs)
!
      implicit none
      integer n!,izs(*)
!      real rzs(*)
      real x(n),y(n),ps!,dzs(*)
!
      integer i
!
      ps=0.d0
      do i=1,n
          ps=ps+x(i)*y(i)
      enddo
      return
      end subroutine euclid
!
!-----------------------------------------------------------------------
!
      subroutine simul_rc (indic,n,x,f,g)!,izs,rzs,dzs)
!
      implicit none
      integer indic,n!,izs(*)
!      real rzs(*)
      real x(n),f,g(n)!,dzs(*)
!
      return
      end subroutine simul_rc

end module m1qn3_core

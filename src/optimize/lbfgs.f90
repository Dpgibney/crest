!================================================================================!
! This file is part of crest.
!
! Copyright (C) 2023 Philipp Pracht
!
! crest is free software: you can redistribute it and/or modify it under
! the terms of the GNU Lesser General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! crest is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU Lesser General Public License for more details.
!
! You should have received a copy of the GNU Lesser General Public License
! along with crest.  If not, see <https://www.gnu.org/licenses/>.
!================================================================================!

!> This module implements a quasi-Newton optimizer in Cartesian coordinates that
!> follows the ANCOPT algorithm (model Hessian, BFGS update, rational function
!> step) without generating approximate normal coordinates.
!>
!> ANCOPT diagonalizes the model Hessian H0 every few steps, uses its eigenvectors
!> as coordinates and starts the BFGS update from diag(eigenvalues + damp), where
!> damp lifts the lowest eigenvalue to hlow. In Cartesian coordinates this start
!> Hessian is P = H0 + damp*1 (on the space without translations and rotations).
!> Here P is Cholesky factorized instead (n^3/3 instead of a full
!> diagonalization) and the BFGS-updated Hessian B is never formed:
!>  * B^-1 v : L-BFGS two-loop recursion over all steps since the last
!>             factorization, with P^-1 from the Cholesky factor;
!>  * B v    : P v plus the rank-two terms of the same steps.
!> The rational function (RF) step, the lowest eigenvector of [[B,g],[g,0]], is
!> determined in the subspace spanned by g, B^-1 g and B^-1 applied to the
!> residuals of the step (a few vectors), which contains the steepest descent
!> and the Newton direction, the two limits of the RF step.

module lbfgs_module
  use iso_fortran_env,only:wp => real64,sp => real32
  use crest_calculator
  use axis_module
  use strucrd
  use optimize_maths
  use modelhessian_module
  use optimize_utils
  use ancopt_module,only:ancopt
  use lbfgs_build,only:qn_single
  implicit none
  private

  public :: lbfgsopt
  public :: lbfgs_available

  !> The subspace of the RF step grows until the residual of the step is below
  !> rftol*|g| or it has kmaxdim vectors
  integer,parameter :: kmaxdim = 4
  real(wp),parameter :: rftol = 0.1_wp
  !> Torsion terms of the model Hessian with a force constant below this are skipped
  !> (ANCOPT: 1e-18). The Hessian changes by ~2e-7 Eh/a0^2 at most (its largest
  !> elements are ~1.5), which is irrelevant here, and it is built ~40% faster.
  real(wp),parameter :: mh_tthr = 1.0e-8_wp

  !> data of one optimization
  type :: qndata
    integer :: n3 = 0
    integer :: nmem = 0                 !> BFGS pairs since the last factorization
    real(wp) :: damp = 0.0_wp           !> P = H0 + damp
    real(wp) :: elow = 0.0_wp           !> lowest eigenvalue of H0 (estimate of the last factorization)
    logical :: first = .true.
    real(wp),allocatable :: hess(:)     !> packed model Hessian H0 (trans./rot. projected)
    !> Cholesky factor of P (upper triangle), in single precision: P^-1 only has to be
    !> a good start for the BFGS recursion, and the factor is half as large
    real(sp),allocatable :: chol(:,:)
    real(wp),allocatable :: tr(:,:)     !> orthonormal translations and rotations
    real(wp),allocatable :: s(:,:)      !> steps
    real(wp),allocatable :: y(:,:)      !> gradient changes
    real(wp),allocatable :: bs(:,:)     !> B_(i-1) s_i
    real(wp),allocatable :: rho(:)      !> 1/(y_i s_i)
    real(wp),allocatable :: sbs(:)      !> s_i B_(i-1) s_i
    real(wp),allocatable :: w(:,:)      !> vectors of the RF subspace
    real(wp),allocatable :: bw(:,:)     !> B w
  end type qndata

!========================================================================================!
!========================================================================================!
contains  !> MODULE PROCEDURES START HERE
!========================================================================================!
!========================================================================================!

  function lbfgs_available(calc) result(yes)
!*************************************************************************
!> Settings this engine does not implement: frozen atoms, the exact RF
!> solver and Hessian updates other than BFGS. lbfgsopt passes such
!> optimizations (and linear molecules) on to ANCOPT.
!*************************************************************************
    implicit none
    type(calcdata),intent(in) :: calc
    logical :: yes
    yes = (calc%nfreeze .le. 0).and.(calc%iupdat == 0).and.(.not.calc%exact_rf)
  end function lbfgs_available

!========================================================================================!

  subroutine lbfgsopt(mol,calc,etot,grd,pr,wr,iostatus)
!*************************************************************************
!> subroutine lbfgsopt
!> Quasi-Newton optimizer following ANCOPT, without ANC (see above).
!>
!> Input/Output:
!>      mol  - object containing the molecule,
!>             Cartesian coordinates in Bohrs.
!>             will be overwritten on output
!>     calc  - object containing calculation settings
!>     etot  - on input the energy of the input structure,
!>             on output final energy
!>      grd  - on input the Cartesian gradient of the input structure
!>             (it is used for the first step), on output the final one
!>       pr  - printout bool
!>       wr  - logfile (crestopt.log) bool
!>  iostatus - return status of the routine
!>             (success=0, error<0, not converged>0)
!!***********************************************************************
    implicit none
    !> INPUT/OUTPUT
    type(coord),intent(inout) :: mol
    type(calcdata),intent(in) :: calc
    real(wp),intent(inout) :: etot
    real(wp),intent(inout) :: grd(3,mol%nat)
    logical,intent(in) :: pr
    logical,intent(in) :: wr
    integer,intent(out) :: iostatus
    !> LOCAL
    type(coord) :: molopt
    type(mhparam) :: mhset
    type(qndata) :: qn
    integer :: tight,nat,n3,iter,maxcycle,maxmicro,micro0,since,mmax,ilog,nk
    real(wp) :: ethr,gthr,hlow,maxdispl,energy,eold,echng,gnorm,alp,maxd,dsnrm
    real(wp) :: rot(3),dumi,lambda,estart,ys,sbs,depred
    real(wp),allocatable :: g(:),gold(:),displ(:),bdispl(:),ydiff(:)
    logical :: linear,converged,econverged,gconverged,lowered,rebuild,fail
    real(wp),parameter :: thrs = 1.0e-12_wp
    real(wp),external :: ddot

    iostatus = 0
    converged = .false.
    nat = mol%nat
    if (nat .eq. 1) return

!>--- cases not covered here are passed on to ANCOPT
    call axis(mol%nat,mol%at,mol%xyz,rot,dumi)
    linear = (rot(3) .lt. 1.d-10).or.(mol%nat == 2)
    if (linear.or.nat .lt. 3.or..not.lbfgs_available(calc)) then
      if (pr) write (*,'(1x,a)') 'L-BFGS engine not available here (linear molecule, frozen atoms, '// &
      &  'exact_rf or a Hessian update other than BFGS): using ANCOPT'
      call ancopt(mol,calc,etot,grd,pr,wr,iostatus)
      return
    end if

!>--- settings, as in ANCOPT
    tight = calc%optlev
    call get_optthr(mol%nat,tight,calc,ethr,gthr)
    hlow = calc%hlow_opt
    maxdispl = calc%maxdispl_opt
    micro0 = calc%micro_opt
    maxcycle = calc%maxcycle
    maxmicro = micro0
    if (maxcycle .lt. maxmicro) maxmicro = maxcycle
    n3 = 3*nat
    mmax = max(2*micro0,1)

    if (pr) then
      call print_optsummary(calc,tight,n3,maxcycle,maxmicro, &
      &                       ethr,gthr,.false.,wr,eng=1)
      write (*,'(/,1x,a)') 'Quasi-Newton optimization in Cartesian coordinates (ANCOPT without ANC)'
    end if

    !$omp critical
    allocate (g(n3),gold(n3),displ(n3),bdispl(n3),ydiff(n3),source=0.0_wp)
    allocate (qn%hess(n3*(n3+1)/2),qn%chol(n3,n3),qn%tr(n3,6))
    allocate (qn%s(n3,mmax),qn%y(n3,mmax),qn%bs(n3,mmax),qn%rho(mmax),qn%sbs(mmax))
    allocate (qn%w(n3,kmaxdim),qn%bw(n3,kmaxdim))
    allocate (molopt%at(nat),molopt%xyz(3,nat))
    !$omp end critical
    qn%n3 = n3
    qn%nmem = 0
    mhset%tthr = mh_tthr

    molopt%nat = mol%nat
    molopt%at = mol%at
    molopt%xyz = mol%xyz
    estart = etot
    energy = etot

    ilog = 942
    if (wr) then
      open (newunit=ilog,file='crestopt.log')
      call molopt%appendlog(ilog,energy)
    end if

    iter = 0
    since = 0
    rebuild = .true.
    eold = energy
    gnorm = 0.0_wp
    depred = 0.0_wp
    fail = .false.

!>======================================================================
    QN_iter: do
!>======================================================================
!>--- energy and gradient of the current structure are known here
      g = reshape(grd, [n3])
      if (rebuild) then
        !> translations and rotations of the structure of the new model Hessian
        call qn_trbasis(qn,molopt,fail)
        if (fail) then
          iostatus = -1
          exit QN_iter
        end if
      end if
      call project_tr(qn,g)
      gnorm = norm2(g)
      if (gnorm .gt. 500.0_wp) then
        if (pr) write (*,*) '|grad| > 500, something is totally wrong!'
        iostatus = -1
        exit QN_iter
      end if

      echng = energy-eold
      econverged = abs(echng) .lt. ethr
      gconverged = gnorm .lt. gthr
      lowered = echng .lt. 0.0_wp
      if (pr) then
        call print_optiter(iter)
        write (*,'(" * total energy  :",f14.7,1x,"Eh")',advance='no') energy
        write (*,'(5x,"change ΔE",e18.7,1x,"Eh")') echng
        write (*,'(3x,"gradient norm :",f14.7,1x,"Eh/α")',advance='no') gnorm
        write (*,'(3x,"predicted",e18.7)') depred
        call print_convd(econverged,gconverged)
      end if
      if (econverged.and.gconverged.and.lowered) then
        converged = .true.
        exit QN_iter
      end if
      if (iter .ge. maxcycle) exit QN_iter

!>--- model Hessian and its factorization, or the BFGS pair of the last step
      if (rebuild) then
        if (pr) write (*,'(/,''generating and factorizing the model Hessian ...'')')
        call qn_new(qn,calc,mhset,molopt,hlow,pr,fail)
        if (fail) then
          iostatus = -1
          exit QN_iter
        end if
        since = 0
        rebuild = .false.
      else
        !> as in ANCOPT, with the step before its scaling by alp
        ydiff = g-gold
        ys = ddot(n3,ydiff,1,displ,1)
        sbs = ddot(n3,displ,1,bdispl,1)
        if (ys .gt. thrs.and.sbs .gt. thrs.and.qn%nmem .lt. mmax) then
          qn%nmem = qn%nmem+1
          qn%s(:,qn%nmem) = displ
          qn%y(:,qn%nmem) = ydiff
          qn%bs(:,qn%nmem) = bdispl
          qn%rho(qn%nmem) = 1.0_wp/ys
          qn%sbs(qn%nmem) = sbs
        end if
      end if

      !> step scaling of ANCOPT
      alp = 1.0_wp
      if (gnorm .lt. 0.002_wp) alp = 1.5_wp
      if (gnorm .lt. 0.0006_wp) alp = 2.0_wp
      if (gnorm .lt. 0.0003_wp) alp = 3.0_wp

!>--- rational function step
      call qn_rfstep(qn,g,displ,bdispl,lambda,nk,fail)
      if (fail) then
        if (pr) write (*,*) "internal rational function error"
        iostatus = -1
        exit QN_iter
      end if

!>--- rescale displacement if necessary
      maxd = alp*norm2(displ)
      if (maxd > maxdispl) then
        if (pr) write (*,'(" * rescaling step by",f14.7)') maxdispl/maxd
        displ = maxdispl*displ/maxd
        bdispl = maxdispl*bdispl/maxd
      end if
      dsnrm = norm2(displ)
      !> predicted energy change of the step
      depred = alp*ddot(n3,g,1,displ,1)+0.5_wp*alp*alp*ddot(n3,displ,1,bdispl,1)
      if (pr) then
        write (*,'(3x,"displ. norm   :",f14.7,1x,"α")',advance='no') dsnrm*alp
        write (*,'(6x,"lambda   ",e18.7)') lambda
        write (*,'(3x,"RF subspace   :",i14)') nk
      end if

!>--- new coordinates, energy and gradient
      gold = g
      eold = energy
      molopt%xyz = molopt%xyz+alp*reshape(displ, [3,nat])
      iter = iter+1
      since = since+1
      grd = 0.0_wp
      call engrad(molopt,calc,energy,grd,iostatus)
      if (iostatus .ne. 0) then
        exit QN_iter
      end if
      if (wr) then
        call molopt%appendlog(ilog,energy)
      end if

!>--- a new model Hessian after maxmicro steps, their number grows as in ANCOPT
      if (since .ge. maxmicro) then
        rebuild = .true.
        maxmicro = min(int(float(maxmicro)*1.1_wp),2*micro0)
      end if
!>======================================================================
    end do QN_iter
!>======================================================================

    if (wr) then
      close (ilog)
    end if

    if (converged) then
      iostatus = 0
      if (pr) then
        write (*,'(/,3x,"***",1x,a,1x,i0,1x,a,1x,"***",/)') &
          "GEOMETRY OPTIMIZATION CONVERGED AFTER",iter,"ITERATIONS"
        write (*,'(72("-"))')
        write (*,'(1x,"total energy gain   :",F18.7,1x,"Eh",F14.4,1x,"kcal/mol")') &
          energy-estart, (energy-estart)*autokcal
        write (*,'(72("-"))')
      end if
    else if (iostatus .ne. 0) then
      if (pr) then
        write (*,'(/,3x,"***",1x,a,1x,"***",/)') &
          "GEOMETRY RELAXATION FAILED"
      end if
    else
!>--- not converging in the given cycles is considered a FAILURE
      iostatus = max(iter,1)
      if (pr) then
        write (*,'(/,3x,"***",1x,a,1x,i0,1x,a,1x,"***",/)') &
          "FAILED TO CONVERGE GEOMETRY OPTIMIZATION IN",iter,"ITERATIONS"
      end if
    end if

!>--- overwrite input structure with the last one (its energy and gradient are returned)
    etot = energy
    mol%nat = molopt%nat
    mol%at = molopt%at
    mol%xyz = molopt%xyz

    !$omp critical
    deallocate (g,gold,displ,bdispl,ydiff)
    deallocate (qn%hess,qn%chol,qn%tr,qn%s,qn%y,qn%bs,qn%rho,qn%sbs,qn%w,qn%bw)
    deallocate (molopt%at,molopt%xyz)
    !$omp end critical

    return
  end subroutine lbfgsopt

!========================================================================================!

  subroutine qn_new(qn,calc,mhset,mol,hlow,pr,fail)
!*********************************************************************
!* Model Hessian H0 of the structure (translations and rotations
!* projected out), P = H0 + damp with damp = max(hlow - elow, 0) for
!* the lowest eigenvalue elow of H0 as in ANCOPT, and the Cholesky
!* factor of P. elow is estimated by a few Lanczos steps with the
!* inverse of a first factorization (shift hlow, or that of the last
!* model Hessian); P is factorized again only if the shift changes
!* noticeably. The BFGS memory is reset. qn%tr has to belong to the
!* structure (qn_trbasis).
!*********************************************************************
    implicit none
    type(qndata),intent(inout) :: qn
    type(calcdata),intent(in) :: calc
    type(mhparam),intent(in) :: mhset
    type(coord),intent(in) :: mol
    real(wp),intent(in) :: hlow
    logical,intent(in) :: pr
    logical,intent(out) :: fail
    integer :: n3,nat,i,j,info,itry,it,nl
    real(wp) :: sigma,mu,pmin,elow,damp,vn
    real(wp),allocatable :: pmode(:,:),v(:),u(:),q(:,:)
    integer,parameter :: nlan = 8
    real(wp) :: al(nlan),be(nlan),dl(nlan),el(nlan)
    real(wp),external :: ddot
    external :: dsterf

    fail = .true.
    n3 = qn%n3
    nat = mol%nat
    qn%nmem = 0
    allocate (pmode(n3,1),v(n3),u(n3),q(n3,nlan))

    call modhes(calc,mhset,nat,mol%xyz,mol%at,qn%hess,pr)
    call trproj(nat,n3,mol%xyz,qn%hess,.false.,0,pmode,1)

!>--- first factorization, with the shift of the previous model Hessian if there is one
    sigma = hlow
    if (.not.qn%first) sigma = max(hlow-qn%elow,0.25_wp*hlow)
    do itry = 1,8
      call qn_factor(qn,sigma,info)
      if (info == 0) exit
      sigma = max(4.0_wp*sigma,hlow)
    end do
    if (info /= 0) return

!>--- lowest eigenvalue of P without translations and rotations: largest Ritz value of
!>    P^-1 from a few Lanczos steps (with full reorthogonalization)
    do i = 1,n3
      v(i) = 1.0_wp+0.5_wp*sin(1.7_wp*real(i,wp))
    end do
    call project_tr(qn,v)
    v = v/norm2(v)
    nl = 0
    do it = 1,nlan
      q(:,it) = v
      u = v
      call qn_solve(qn,u)
      call project_tr(qn,u)
      al(it) = ddot(n3,v,1,u,1)
      nl = it
      do j = 1,it
        u = u-ddot(n3,q(:,j),1,u,1)*q(:,j)
      end do
      vn = norm2(u)
      if (it == nlan.or.vn .lt. 1.0e-12_wp*abs(al(1))) exit
      be(it) = vn
      v = u/vn
    end do
    dl(1:nl) = al(1:nl)
    el(1:max(nl-1,1)) = be(1:max(nl-1,1))
    call dsterf(nl,dl,el,info)
    if (info /= 0) return
    mu = dl(nl)
    if (.not. (mu .gt. 0.0_wp)) return
    pmin = 1.0_wp/mu
    elow = pmin-sigma
    damp = max(hlow-elow,0.0_wp)

!>--- the shift of ANCOPT; factorized again if it differs noticeably
    if (abs(damp-sigma) .gt. 0.02_wp*hlow) then
      do itry = 1,8
        call qn_factor(qn,damp,info)
        if (info == 0) exit
        damp = damp+0.25_wp*hlow
      end do
      if (info /= 0) return
      sigma = damp
    end if
    qn%elow = elow
    qn%first = .false.
    qn%damp = sigma
    if (pr) then
      write (*,*) 'Shifting diagonal of input Hessian by ',qn%damp
      write (*,*) 'Lowest eigenvalue of input Hessian (estimate) ',elow
    end if
    fail = .false.
    deallocate (pmode,v,u,q)
  end subroutine qn_new

!========================================================================================!

  subroutine qn_trbasis(qn,mol,fail)
!***************************************************
!* orthonormal translations and rotations (unit
!* masses) of the structure, as projected from H0
!***************************************************
    implicit none
    type(qndata),intent(inout) :: qn
    type(coord),intent(in) :: mol
    logical,intent(out) :: fail
    integer :: i,j,k,n3,nat
    real(wp) :: xm(3),vn
    real(wp),external :: ddot
    fail = .true.
    n3 = qn%n3
    nat = mol%nat
    xm(1) = sum(mol%xyz(1,:))/real(nat,wp)
    xm(2) = sum(mol%xyz(2,:))/real(nat,wp)
    xm(3) = sum(mol%xyz(3,:))/real(nat,wp)
    qn%tr = 0.0_wp
    do i = 1,nat
      k = 3*(i-1)
      qn%tr(k+1,1) = 1.0_wp
      qn%tr(k+2,2) = 1.0_wp
      qn%tr(k+3,3) = 1.0_wp
      qn%tr(k+2,4) = -(mol%xyz(3,i)-xm(3))
      qn%tr(k+3,4) = mol%xyz(2,i)-xm(2)
      qn%tr(k+1,5) = mol%xyz(3,i)-xm(3)
      qn%tr(k+3,5) = -(mol%xyz(1,i)-xm(1))
      qn%tr(k+1,6) = -(mol%xyz(2,i)-xm(2))
      qn%tr(k+2,6) = mol%xyz(1,i)-xm(1)
    end do
    do i = 1,6
      do j = 1,i-1
        qn%tr(:,i) = qn%tr(:,i)-ddot(n3,qn%tr(:,j),1,qn%tr(:,i),1)*qn%tr(:,j)
      end do
      vn = norm2(qn%tr(:,i))
      if (vn .lt. 1.0e-8_wp) return
      qn%tr(:,i) = qn%tr(:,i)/vn
    end do
    fail = .false.
  end subroutine qn_trbasis

!========================================================================================!

  subroutine qn_factor(qn,sigma,info)
!***************************************************
!* Cholesky factor (upper) of P = H0 + sigma
!***************************************************
    implicit none
    type(qndata),intent(inout) :: qn
    real(wp),intent(in) :: sigma
    integer,intent(out) :: info
    integer :: i,j,k
    external :: spotrf
    k = 0
    do i = 1,qn%n3
      do j = 1,i
        k = k+1
        qn%chol(j,i) = real(qn%hess(k),sp)
      end do
      qn%chol(i,i) = real(qn%hess(k)+sigma,sp)
    end do
    call spotrf('U',qn%n3,qn%chol,qn%n3,info)
  end subroutine qn_factor

!========================================================================================!

  subroutine qn_solve(qn,v)
!***************************************************
!* v = P^-1 v with the Cholesky factor P = U^T U
!***************************************************
    implicit none
    type(qndata),intent(in) :: qn
    real(wp),intent(inout) :: v(qn%n3)
    real(sp) :: vs(qn%n3)
    external :: strsv
    vs = real(v,sp)
    call strsv('U','T','N',qn%n3,qn%chol,qn%n3,vs,1)
    call strsv('U','N','N',qn%n3,qn%chol,qn%n3,vs,1)
    v = real(vs,wp)
  end subroutine qn_solve

!========================================================================================!

  subroutine project_tr(qn,v)
!***************************************************
!* remove translations and rotations from v
!***************************************************
    implicit none
    type(qndata),intent(in) :: qn
    real(wp),intent(inout) :: v(qn%n3)
    integer :: i
    real(wp),external :: ddot
    do i = 1,6
      v = v-ddot(qn%n3,qn%tr(:,i),1,v,1)*qn%tr(:,i)
    end do
  end subroutine project_tr

!========================================================================================!

  subroutine qn_bmul(qn,v,bv)
!***************************************************
!* bv = B v with the BFGS-updated Hessian B
!***************************************************
    implicit none
    type(qndata),intent(in) :: qn
    real(wp),intent(in) :: v(qn%n3)
    real(wp),intent(out) :: bv(qn%n3)
    integer :: i
    real(wp),external :: ddot
    external :: dspmv
    if (qn_single) then
      call qn_pmul_single(qn,v,bv)
    else
      call dspmv('U',qn%n3,1.0_wp,qn%hess,v,1,0.0_wp,bv,1)
      bv = bv+qn%damp*v
    end if
    do i = 1,qn%nmem
      bv = bv+(qn%rho(i)*ddot(qn%n3,qn%y(:,i),1,v,1))*qn%y(:,i) &
      &      -(ddot(qn%n3,qn%bs(:,i),1,v,1)/qn%sbs(i))*qn%bs(:,i)
    end do
  end subroutine qn_bmul

!========================================================================================!

  subroutine qn_pmul_single(qn,v,pv)
!***************************************************
!* pv = P v from the Cholesky factor, P = U^T U, in
!* single precision (see lbfgs_build)
!***************************************************
    implicit none
    type(qndata),intent(in) :: qn
    real(wp),intent(in) :: v(qn%n3)
    real(wp),intent(out) :: pv(qn%n3)
    real(sp) :: vs(qn%n3)
    external :: strmv
    vs = real(v,sp)
    call strmv('U','N','N',qn%n3,qn%chol,qn%n3,vs,1)
    call strmv('U','T','N',qn%n3,qn%chol,qn%n3,vs,1)
    pv = real(vs,wp)
  end subroutine qn_pmul_single

!========================================================================================!

  subroutine qn_binv(qn,v,hv)
!***************************************************
!* hv = B^-1 v (L-BFGS two-loop recursion with P^-1)
!***************************************************
    implicit none
    type(qndata),intent(in) :: qn
    real(wp),intent(in) :: v(qn%n3)
    real(wp),intent(out) :: hv(qn%n3)
    integer :: i
    real(wp) :: a(max(qn%nmem,1)),b
    real(wp),external :: ddot
    hv = v
    do i = qn%nmem,1,-1
      a(i) = qn%rho(i)*ddot(qn%n3,qn%s(:,i),1,hv,1)
      hv = hv-a(i)*qn%y(:,i)
    end do
    call qn_solve(qn,hv)
    do i = 1,qn%nmem
      b = qn%rho(i)*ddot(qn%n3,qn%y(:,i),1,hv,1)
      hv = hv+(a(i)-b)*qn%s(:,i)
    end do
    call project_tr(qn,hv)
  end subroutine qn_binv

!========================================================================================!

  subroutine qn_rfstep(qn,g,displ,bdispl,lambda,nk,fail)
!*********************************************************************
!* Rational function step: lowest eigenpair of
!*    ⎛ B  g ⎞ ⎛ dx ⎞     ⎛ dx ⎞
!*    ⎝ g  0 ⎠ ⎝  1 ⎠ = λ ⎝  1 ⎠
!* in a growing subspace: w1 = B^-1 g (the Newton direction), w2 = g,
!* wj = B^-1 r(j-1) for j > 2, where r = (B - λ) dx + g is the residual
!* of the step of the smaller subspace. B wj is known for all of them
!* except g, for which it is computed. The subspace grows until
!* |r| <= rftol*|g| or it has kmaxdim vectors. Close to a minimum,
!* where λ -> 0, the Newton direction alone is enough.
!* Output: displ = dx, bdispl = B dx, lambda, nk = vectors used
!*********************************************************************
    implicit none
    type(qndata),intent(inout),target :: qn
    real(wp),intent(in) :: g(qn%n3)
    real(wp),intent(out) :: displ(qn%n3),bdispl(qn%n3)
    real(wp),intent(out) :: lambda
    integer,intent(out) :: nk
    logical,intent(out) :: fail
    integer :: n3,i,j,info,nd
    real(wp),pointer :: w(:,:),bw(:,:)
    real(wp),allocatable :: r(:)
    real(wp) :: a(kmaxdim+1,kmaxdim+1),m(kmaxdim+1,kmaxdim+1),ev(kmaxdim+1),work(40*(kmaxdim+1))
    real(wp) :: c(kmaxdim),vn,gn
    real(wp),external :: ddot
    external :: dsygv

    fail = .true.
    n3 = qn%n3
    w => qn%w
    bw => qn%bw
    allocate (r(n3))
    displ = 0.0_wp
    bdispl = 0.0_wp
    lambda = 0.0_wp
    nk = 0
    gn = norm2(g)
    if (.not. (gn .gt. 0.0_wp)) then
      fail = .false.   !> zero gradient, zero step
      return
    end if

    !> w1 = B^-1 g
    call qn_binv(qn,g,w(:,1))
    vn = norm2(w(:,1))
    if (.not. (vn .gt. 0.0_wp)) return
    w(:,1) = w(:,1)/vn
    bw(:,1) = g/vn

    nd = 1
    do
      !> projected problem of dimension nd+1
      a = 0.0_wp
      m = 0.0_wp
      do j = 1,nd
        do i = 1,j
          a(i,j) = 0.5_wp*(ddot(n3,w(:,i),1,bw(:,j),1)+ddot(n3,w(:,j),1,bw(:,i),1))
          m(i,j) = ddot(n3,w(:,i),1,w(:,j),1)
        end do
        a(j,nd+1) = ddot(n3,w(:,j),1,g,1)
      end do
      m(nd+1,nd+1) = 1.0_wp
      call dsygv(1,'V','U',nd+1,a,kmaxdim+1,m,kmaxdim+1,ev,work,size(work),info)
      if (info /= 0.or.abs(a(nd+1,1)) .lt. 1.0e-10_wp) then
        !> (nearly) dependent vectors: keep the step of the smaller subspace
        if (nk == 0) return
        exit
      end if
      nk = nd
      lambda = ev(1)
      c(1:nd) = a(1:nd,1)/a(nd+1,1)
      if (nd .ge. kmaxdim) exit
      !> residual r = (B - λ) dx + g
      r = g
      do j = 1,nd
        r = r+c(j)*(bw(:,j)-lambda*w(:,j))
      end do
      vn = norm2(r)
      if (vn .le. rftol*gn.or..not. (vn .gt. 0.0_wp)) exit
      nd = nd+1
      if (nd == 2) then
        !> w2 = g
        w(:,2) = g/gn
        call qn_bmul(qn,w(:,2),bw(:,2))
      else
        r = r/vn
        bw(:,nd) = r
        call qn_binv(qn,r,w(:,nd))
        vn = norm2(w(:,nd))
        if (.not. (vn .gt. 0.0_wp)) exit
        w(:,nd) = w(:,nd)/vn
        bw(:,nd) = bw(:,nd)/vn
      end if
    end do

    do j = 1,nk
      displ = displ+c(j)*w(:,j)
      bdispl = bdispl+c(j)*bw(:,j)
    end do
    fail = .false.
  end subroutine qn_rfstep

!========================================================================================!
!========================================================================================!
end module lbfgs_module

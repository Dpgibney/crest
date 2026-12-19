!================================================================================!
! This file is part of crest.
!
! Copyright (C) 2021 - 2022 Philipp Pracht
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
!
! Routines were adapted from the xtb code (github.com/grimme-lab/xtb)
! under the Open-source software LGPL-3.0 Licencse.
!================================================================================!
module modelhessian_module
  use iso_fortran_env,only:wp => real64
  use crest_calculator,only:calcdata,constrhess
  implicit none

!> a modelhessian type to save settings
  type :: mhparam
    integer :: model = 0       !> model hessian selection
    real(wp) :: s6 = 20.0_wp   !> dispersion scaling
    real(wp) :: rcut = 70.0_wp !> cutoff parameter
    !> torsion terms with a smaller force constant are skipped. With the default
    !> their sum is below the rounding error of the largest Hessian elements.
    real(wp) :: tthr = 1.0e-18_wp
    !> force constants
    real(wp) :: kr = 0.4000_wp
    real(wp) :: kf = 0.1300_wp
    real(wp) :: kt = 0.0075_wp
    real(wp) :: ko = 0.0000_wp
    real(wp) :: kd = 0.0000_wp
    real(wp) :: kq = 0.0000_wp
  end type mhparam

!> Parameters & constants
  real(wp),parameter :: bohr = 0.52917726_wp
  real(wp),parameter :: pi = 3.141592653589793_wp
  real(wp),parameter :: Zero = 0.0_wp
  real(wp),parameter :: One = 1.0_wp
  real(wp),parameter :: Two = 2.0_wp
  real(wp),parameter :: Three = 3.0_wp
  real(wp),parameter :: Four = 4.0_wp
  real(wp),parameter :: Five = 5.0_wp
  real(wp),parameter :: Six = 6.0_wp
  real(wp),parameter :: Seven = 7.0_wp
  real(wp),parameter :: Eight = 8.0_wp
  real(wp),parameter :: RNine = 9.0_wp
  real(wp),parameter :: Ten = 10.0_wp
  real(wp),parameter :: Half = 0.5_wp
  real(wp),parameter :: SqrtP2 = 0.8862269254527579_wp
  real(wp),parameter :: TwoP34 = 0.2519794355383808_wp
  real(wp),parameter :: TwoP54 = 5.914967172795612_wp
  real(wp),parameter :: One2C2 = 0.2662567690426443D-04

  !>  van-der-Waals radii used in the D2 model (NOTE: here not in a.u.)
  real(wp),parameter :: vander(86) = (/ &
  & 0.91_wp,0.92_wp, & ! H, He
  & 0.75_wp,1.28_wp,1.35_wp,1.32_wp,1.27_wp,1.22_wp,1.17_wp,1.13_wp, & ! Li-Ne
  & 1.04_wp,1.24_wp,1.49_wp,1.56_wp,1.55_wp,1.53_wp,1.49_wp,1.45_wp, & ! Na-Ar
  & 1.35_wp,1.34_wp, & ! K, Ca
  & 1.42_wp,1.42_wp,1.42_wp,1.42_wp,1.42_wp, & ! Sc-Zn
  & 1.42_wp,1.42_wp,1.42_wp,1.42_wp,1.42_wp, &
  & 1.50_wp,1.57_wp,1.60_wp,1.61_wp,1.59_wp,1.57_wp, & ! Ga-Kr
  & 1.48_wp,1.46_wp, & ! Rb, Sr
  & 1.49_wp,1.49_wp,1.49_wp,1.49_wp,1.49_wp, & ! Y-Cd
  & 1.49_wp,1.49_wp,1.49_wp,1.49_wp,1.49_wp, &
  & 1.52_wp,1.64_wp,1.71_wp,1.72_wp,1.72_wp,1.71_wp, & ! In-Xe
  & 2.00_wp,2.00_wp, &
  & 2.00_wp,2.00_wp,2.00_wp,2.00_wp,2.00_wp,2.00_wp,2.00_wp, & ! La-Yb
  & 2.00_wp,2.00_wp,2.00_wp,2.00_wp,2.00_wp,2.00_wp,2.00_wp, &
  & 2.00_wp,2.00_wp,2.00_wp,2.00_wp,2.00_wp, & ! Lu-Hg
  & 2.00_wp,2.00_wp,2.00_wp,2.00_wp,2.00_wp, &
  & 2.00_wp,2.00_wp,2.00_wp,2.00_wp,2.00_wp,2.00_wp/) ! Tl-Rn
  !>  C6 coefficients used in the D2 model
  real(wp),parameter :: c6(86) = (/ &
  & 0.14_wp,0.08_wp, & ! H,He
  & 1.61_wp,1.61_wp,3.13_wp,1.75_wp,1.23_wp,0.70_wp,0.75_wp,0.63_wp, &
  & 5.71_wp,5.71_wp,10.79_wp,9.23_wp,7.84_wp,5.57_wp,5.07_wp,4.61_wp, &
  & 10.80_wp,10.80_wp, & ! K,Ca
  & 10.80_wp,10.80_wp,10.80_wp,10.80_wp,10.80_wp, & ! Sc-Zn
  & 10.80_wp,10.80_wp,10.80_wp,10.80_wp,10.80_wp, &
  & 16.99_wp,17.10_wp,16.37_wp,12.64_wp,12.47_wp,12.01_wp, & ! Ga-Kr
  & 24.67_wp,24.67_wp, & ! Rb,Sr
  & 24.67_wp,24.67_wp,24.67_wp,24.67_wp,24.67_wp, & ! Y-Cd
  & 24.67_wp,24.67_wp,24.67_wp,24.67_wp,24.67_wp, &
  & 37.32_wp,38.71_wp,38.44_wp,31.74_wp,31.50_wp,29.99_wp, & ! In-Xe
  & 50.00_wp,50.00_wp, & ! Cs,Ba
  & 50.00_wp,50.00_wp,50.00_wp,50.00_wp,50.00_wp,50.00_wp,50.00_wp, & ! La-Yb
  & 50.00_wp,50.00_wp,50.00_wp,50.00_wp,50.00_wp,50.00_wp,50.00_wp, &
  & 50.00_wp,50.00_wp,50.00_wp,50.00_wp,50.00_wp, & ! Lu-Hg
  & 50.00_wp,50.00_wp,50.00_wp,50.00_wp,50.00_wp, &
  & 50.00_wp,50.00_wp,50.00_wp,50.00_wp,50.00_wp,50.00_wp/) ! Tl-Rn

  public :: modhes

  !> The model Hessian of ddvopt computed by vector code with the same result bit
  !> for bit (modelhessian_kernels.c). crest_mh_level: 0 = not available (the loops
  !> of ddvopt are used), 1 = x86-64 baseline, 2 = AVX2, 3 = AVX-512.
  !> crest_mh_set_level is for tests. crest_mh_build returns 0 if it has built the
  !> Hessian.
  interface
    function crest_mh_level() bind(C,name="crest_mh_level") result(level)
      use iso_c_binding,only:c_int
      integer(c_int) :: level
    end function crest_mh_level
    subroutine crest_mh_set_level(level) bind(C,name="crest_mh_set_level")
      use iso_c_binding,only:c_int
      integer(c_int),value :: level
    end subroutine crest_mh_set_level
    function crest_mh_build(n,cart,hess,irow,c6at,vdwat,rav,aav,gamt,par) &
        & bind(C,name="crest_mh_build") result(stat)
      use iso_c_binding,only:c_int,c_double
      integer(c_int),value :: n
      real(c_double),intent(in) :: cart(3,*)
      real(c_double),intent(inout) :: hess(*)
      integer(c_int),intent(in) :: irow(*)
      real(c_double),intent(in) :: c6at(*),vdwat(*),rav(3,3),aav(3,3),gamt(3,3),par(*)
      integer(c_int) :: stat
    end function crest_mh_build
  end interface
  public :: crest_mh_level,crest_mh_set_level

contains
!========================================================================================!
!> subroutine modhes
!> create a model Hessian for a given molecule
!>
!> Input:
!>     natoms - number of atoms
!>       xyz  - Cartesian coordinates
!>        at  - atom types as integers
!>      modh  - model Hessian settings (see above)
!>      calc  - calculation settings (for constraints)
!>        pr  - printout selection
!>
!> Output:
!>      Hess  - the (packed) model Hessian
!>--------------------------------------------------------
  subroutine modhes(calc,modh,natoms,xyz,at,Hess,pr)
    implicit none
    type(calcdata),intent(in) :: calc
    type(mhparam),intent(in) :: modh
    logical,intent(in) :: pr
    integer :: i
    integer :: nhess
    integer,intent(in) :: natoms
    real(wp),intent(in) :: xyz(3,natoms)
    real(wp),intent(out) :: hess((natoms * 3) * ((natoms * 3) + 1) / 2)
    integer,intent(in) :: at(natoms)

!>  initialize (ddvopt sets every element of the Hessian)
    nhess = 3 * natoms

    select case (modh%model)
    case default  !case (p_modh_old)
      if (pr) write (*,'(a)') "Using Lindh-Hessian (1995)"
      call ddvopt(xyz,natoms,Hess,at,modh)
!> other model hessians currently not implemented
      !case (p_modh_lindh_d2)
      !  if (pr) write (*,'(a)') "Using Lindh-Hessian"
      !  call mh_lindh_d2(xyz,natoms,Hess,at,modh)
      !case (p_modh_lindh)
      !  if (pr) write (*,'(a)') "Using Lindh-Hessian (2007)"
      !  call mh_lindh(xyz,natoms,Hess,at,modh)
      !case (p_modh_swart)
      !  if (pr) write (*,'(a)') "Using Swart-Hessian"
      !  call mh_swart(xyz,natoms,Hess,at,modh)
    end select

!> add user-set constraint contributions to modelhessian
    call constrhess(natoms,at,xyz,calc,Hess)

    return
  end subroutine modhes

!========================================================================================!
!> subroutine ddvopt
!> generates a Lindh Model Hessian
!> Chem. Phys. Let. 241(1995) 423-428
!>
!> Input:
!>     Cart  - cartesian coordinates
!>    nAtoms - number of atoms
!>     iANr  - atom types as integers
!>    mhset  - model Hessian parameters
!>
!> Output:
!>     Hess  - the (packed) model Hessian
!>------------------------------------------------------
  subroutine ddvopt(Cart,nAtoms,Hess,iANr,mhset)
    Implicit Integer(i - n)
    Implicit Real(wp) (a - h,o - z)
    type(mhparam) :: mhset

    real(wp) :: s6
    real(wp) :: rcut
    !> pair cutoff table and neighbour lists, built once per call (see below)
    logical,allocatable :: far(:,:)
    integer,allocatable :: nnb(:),nb(:,:)
    integer :: iin,jin,kin,lin
    real(wp),allocatable :: pex(:,:)
    real(wp) :: dv(3),fv(3),gv(3),hv(3),av(3),bv(3)
    real(wp) :: f2,g2,h2,a2,b2,gn,fg,hg,ci,cfa,ei,ti
    real(wp) :: tsj(3),tsk(3),vj(3),vk(3),hjj(3,3),hkk(3,3),hjk(3,3),lexpmax
    real(wp) :: tthr !> torsion terms with a smaller force constant are skipped (mhset%tthr)
    integer :: nl,ip,ib,c1
    integer,allocatable :: ioff(:),lpos(:),llst(:)
    !> pair tables for the bending and torsion terms (pairs within the cutoff):
    !> squared distance, distance and exp(pex)
    real(wp),allocatable :: d2t(:,:),d1t(:,:),expp(:,:)
    real(wp) :: gamt(3,3),hst(3,3),fvdw,gvdw,hf,emi,rmii,rmji,fi,fj,ui(3),uj(3),wm(3),wi(3)
    real(wp),allocatable :: lrhn(:)
    real(wp) :: cmax2
    real(wp),allocatable :: lhn(:),lchb(:),lexp(:),lt(:),lbv(:,:),lsl(:,:),lsj(:,:),lsk(:,:)
    !> for the kernels in C
    integer,allocatable :: mhrow(:)
    real(wp),allocatable :: mhc6(:),mhvdw(:)
    real(wp) :: mhpar(7)

    Real(wp) :: Cart(3,nAtoms),rij(3),rjk(3),rkl(3), &
   &       Hess((3 * nAtoms) * (3 * nAtoms + 1) / 2),si(3),sj(3),sk(3), &
   &       sl(3),sm(3),x(2),y(2),z(2), &
   &       xyz(3,4),C(3,4),Dum(3,4,3,4)
    Integer iANr(nAtoms)

! include  "common/ddvdt.inc" (molpro 2002.6)
    Real(wp) :: rAV(3,3),aAV(3,3), &
   &       B_Str(6),A_Bend(2),A_Trsn(2),A_StrH(2), &
   &       rkr,rkf,A_Str,RF_Const, &
   &       wthr

    Data rAv/1.3500d+00,2.1000d+00,2.5300d+00, &
   &         2.1000d+00,2.8700d+00,3.4000d+00, &
   &         2.5300d+00,3.4000d+00,3.4000d+00/
    Data aAv/1.0000d+00,0.3949d+00,0.3949d+00, &
   &         0.3949d+00,0.2800d+00,0.2800d+00, &
   &         0.3949d+00,0.2800d+00,0.2800d+00/
!org  Data rkr,rkf,rkt/0.4500D+00,0.1500D+00,0.5000D-02/
    Data rkr,rkf,rkt/0.4000D+00,0.1300D+00,0.7500D-02/
    Data A_Str/1.734d0/
    Data B_Str/-.244d0,0.352d0,1.085d0,0.660d0,1.522d0,2.068d0/
    Data A_Bend/0.160d0,0.250d0/
    Data A_Trsn/0.0023d0,0.07d0/
    Data A_StrH/0.3601d0,1.944d0/
    Data RF_Const/1.0D-2/
    Data wthr/0.2/

!cc VDWx-Parameters (Grimme) used for vdw-correction of model hessian
    real(wp) :: alphavdw,damp,c6k,c6l,c66,vdw(3,3),dr(3)
    integer :: kxyz,lxyz
!cc End: VDWx ccccccccccccccccc

    !> BLAS
    external :: dcopy

    s6 = mhset%s6
    rcut = mhset%rcut
    tthr = mhset%tthr

    do kr = 1,3
      do lr = 1,3
        gamt(kr,lr) = rkr * Exp(aAv(kr,lr) * rAv(kr,lr)**2)
      end do
    end do
    CosFi_Max = Cos((35.0D0 / 180.D0) * Pi)
    cmax2 = CosFi_Max**2

    !> The same Hessian from the kernels in C, where they exist: each number by the
    !> same operations and each element with the same contributions in the same order
    !> as in the loops below, several times as fast (modelhessian_kernels.c).
    if (crest_mh_level() > 0) then
      if (minval(iANr(1:nAtoms)) >= 1 .and. maxval(iANr(1:nAtoms)) <= size(c6)) then
        allocate (mhrow(nAtoms),mhc6(nAtoms),mhvdw(nAtoms))
        do kAtom = 1,nAtoms
          mhrow(kAtom) = iTabRow(iANr(kAtom))
          mhc6(kAtom) = c6(iANr(kAtom))
          mhvdw(kAtom) = vander(iANr(kAtom))
        end do
        mhpar(1) = rkf
        mhpar(2) = rkt
        mhpar(3) = s6
        mhpar(4) = rcut
        mhpar(5) = tthr
        mhpar(6) = bohr
        mhpar(7) = cmax2
        if (crest_mh_build(nAtoms,Cart,Hess,mhrow,mhc6,mhvdw,rAv,aAv,gamt,mhpar) == 0) return
        deallocate (mhrow,mhc6,mhvdw)
      end if
    end if

    !> The bending and torsion terms below only use atom pairs closer than the cutoff.
    !> Instead of testing every pair, triple and quadruple with rcutoff(), tabulate the
    !> test once and loop over each atom's neighbours in ascending order: the same terms
    !> are added in the same order as before, so the Hessian is bit-for-bit unchanged.
    allocate (far(nAtoms,nAtoms),nnb(nAtoms),nb(nAtoms,nAtoms))
    do lAtom = 1,nAtoms
      do kAtom = 1,nAtoms
        far(kAtom,lAtom) = rcutoff(cart,kAtom,lAtom,rcut)
      end do
    end do
    do kAtom = 1,nAtoms
      nnb(kAtom) = 0
      do lAtom = 1,nAtoms
        if (lAtom .ne. kAtom .and. .not.far(kAtom,lAtom)) then
          nnb(kAtom) = nnb(kAtom)+1
          nb(nnb(kAtom),kAtom) = lAtom
        end if
      end do
    end do

!
!------- Statement functions
!
!      ixyz(i,iAtom) = (iAtom-1)*3 + i
!      Jnd(i,j) = i*(i-1)/2 +j
!      Ind(i,iAtom,j,jAtom)=Jnd(Max(ixyz(i,iAtom),ixyz(j,jAtom)), &
!     &                         Min(ixyz(i,iAtom),ixyz(j,jAtom)))
!end

    Fact = One
!hjw threshold reduced
    rZero = 1.0d-10
    n3 = 3 * nAtoms
    Hess = 0.0d0

!
!     Hessian for tension
!
!     The vdW correction of a pair is the Hessian of a function of the distance,
!     fvdw * r r^T + gvdw * 1 (getvdwfg), so it is evaluated once per pair instead of
!     element by element (getvdwxx, getvdwxy: six calls with one exponential each).
!     exp(alpha*r0**2) only depends on the rows of the two atoms.
    allocate (ioff(3 * nAtoms))
    do i = 1,3 * nAtoms
      ioff(i) = i * (i - 1) / 2
    end do
    Do kAtom = 1,nAtoms
      kr = iTabRow(iANr(kAtom))

      Do lAtom = 1,kAtom - 1
        lr = iTabRow(iANr(lAtom))
        xkl = Cart(1,kAtom) - Cart(1,lAtom)
        ykl = Cart(2,kAtom) - Cart(2,lAtom)
        zkl = Cart(3,kAtom) - Cart(3,lAtom)
        rkl2 = xkl**2 + ykl**2 + zkl**2
        alpha = aAv(kr,lr)

        c6k = c6(iANr(katom))
        c6l = c6(iANr(latom))
        c66 = sqrt(c6k * c6l)
        Rv = (vander(iANr(katom)) + vander(iANr(latom))) / bohr
        call getvdwfg(rkl2,c66,s6,Rv,fvdw,gvdw)

        gmm = gamt(kr,lr) * Exp(-alpha * rkl2)
        hf = gmm / rkl2 - fvdw
        hst(1,1) = hf * xkl * xkl - gvdw
        hst(2,1) = hf * xkl * ykl
        hst(3,1) = hf * xkl * zkl
        hst(2,2) = hf * ykl * ykl - gvdw
        hst(3,2) = hf * ykl * zkl
        hst(3,3) = hf * zkl * zkl - gvdw
        hst(1,2) = hst(2,1)
        hst(1,3) = hst(3,1)
        hst(2,3) = hst(3,2)
        call addsym(kAtom,hst)
        call addouter3(kAtom,lAtom,-hst)       !> kAtom > lAtom
        call addsym(lAtom,hst)
      End Do
    End Do

!     Squared distance, distance and exp(alpha*(r0**2 - r**2)) of all pairs within the
!     cutoff, used by the bending and torsion terms below.
    allocate (pex(nAtoms,nAtoms),d2t(nAtoms,nAtoms),d1t(nAtoms,nAtoms),expp(nAtoms,nAtoms))
    Do jAtom = 1,nAtoms
      jr = iTabRow(iANr(jAtom))
      Do kin = 1,nnb(jAtom)
        kAtom = nb(kin,jAtom)
        kr = iTabRow(iANr(kAtom))
        dv(1:3) = Cart(1:3,jAtom) - Cart(1:3,kAtom)
        d2t(kAtom,jAtom) = dv(1)**2 + dv(2)**2 + dv(3)**2
        d1t(kAtom,jAtom) = sqrt(d2t(kAtom,jAtom))
        pex(kAtom,jAtom) = aAv(jr,kr) * (rAv(jr,kr)**2 - d2t(kAtom,jAtom))
        expp(kAtom,jAtom) = exp(pex(kAtom,jAtom))
      End Do
    End Do

!
!     Hessian for bending
!
!     The force constant of the triple is rkf*exp(p_mi)*exp(p_mj) with the pair
!     exponentials tabulated above (was one exponential per triple), the distances come
!     from the tables as well, and the blocks of gij*s s^T are added with their packed
!     offsets instead of one Ind() per element.
    Do mAtom = 1,nAtoms
      Do iin = 1,nnb(mAtom)        !> iAtom /= mAtom within the cutoff of mAtom
        iAtom = nb(iin,mAtom)
        xmi = (Cart(1,iAtom) - Cart(1,mAtom))
        ymi = (Cart(2,iAtom) - Cart(2,mAtom))
        zmi = (Cart(3,iAtom) - Cart(3,mAtom))
        rmi2 = d2t(iAtom,mAtom)
        rmi = d1t(iAtom,mAtom)
        emi = rkf * expp(iAtom,mAtom)
        Do jin = 1,nnb(iAtom)       !> jAtom < iAtom within the cutoff of iAtom
          jAtom = nb(jin,iAtom)
          if (jAtom .ge. iAtom) exit
          If (jAtom .eq. mAtom) Go To 40
          if (far(jatom,matom)) cycle
!
          xmj = (Cart(1,jAtom) - Cart(1,mAtom))
          ymj = (Cart(2,jAtom) - Cart(2,mAtom))
          zmj = (Cart(3,jAtom) - Cart(3,mAtom))
          rmj2 = d2t(jAtom,mAtom)
          rmj = d1t(jAtom,mAtom)
!
!---------- Test if zero angle
!
          rmidotrmj = xmi * xmj + ymi * ymj + zmi * zmj
          Test = rmidotrmj / (rmi * rmj)
          If (Test .eq. One) Go To 40
!
          rrij = d1t(jAtom,iAtom)
          gij = emi * expp(jAtom,mAtom)
          rL2 = (ymi * zmj - zmi * ymj)**2 + (zmi * xmj - xmi * zmj)**2 + &
   &         (xmi * ymj - ymi * xmj)**2
!hjw modified
          if (rL2 .lt. 1.d-14) then
            rL = 0
          else
            rL = sqrt(rL2)
          end if
!
          if ((rmj .gt. rZero) .and. (rmi .gt. rZero) .and. &
   &                                (rrij .gt. rZero)) Then
            SinPhi = rL / (rmj * rmi)
            CosPhi = Test
!
!-------------None linear case
!
            If (SinPhi .gt. rZero) Then
              rmii = One / rmi
              rmji = One / rmj
              ui(1) = xmi * rmii
              ui(2) = ymi * rmii
              ui(3) = zmi * rmii
              uj(1) = xmj * rmji
              uj(2) = ymj * rmji
              uj(3) = zmj * rmji
              fi = rmii / sinphi
              fj = rmji / sinphi
              si(1:3) = (ui(1:3) * cosphi - uj(1:3)) * fi
              sj(1:3) = (cosphi * uj(1:3) - ui(1:3)) * fj
              sm(1:3) = -si(1:3) - sj(1:3)
              wm(1:3) = gij * sm(1:3)
              wi(1:3) = gij * si(1:3)
              call addouter(mAtom,iAtom,wm,si)
              call addouter(mAtom,jAtom,wm,sj)
              call addouter(iAtom,jAtom,wi,sj)
              call adddiag(iAtom,gij,si)
              call adddiag(mAtom,gij,sm)
              call adddiag(jAtom,gij,sj)
            Else
!
!----------------Linear case
!
              if ((abs(ymi) .gt. rZero) .or. &
&                 (abs(xmi) .gt. rZero)) Then
                x(1) = -ymi
                y(1) = xmi
                z(1) = Zero
                x(2) = -xmi * zmi
                y(2) = -ymi * zmi
                z(2) = xmi * xmi + ymi * ymi
              Else
                x(1) = One
                y(1) = Zero
                z(1) = Zero
                x(2) = Zero
                y(2) = One
                z(2) = Zero
              End If
              Do i = 1,2
                r1 = sqrt(x(i)**2 + y(i)**2 + z(i)**2)
                cosThetax = x(i) / r1
                cosThetay = y(i) / r1
                cosThetaz = z(i) / r1
                si(1) = -cosThetax / rmi
                si(2) = -cosThetay / rmi
                si(3) = -cosThetaz / rmi
                sj(1) = -cosThetax / rmj
                sj(2) = -cosThetay / rmj
                sj(3) = -cosThetaz / rmj
                sm(1) = -(si(1) + sj(1))
                sm(2) = -(si(2) + sj(2))
                sm(3) = -(si(3) + sj(3))
!
                Do icoor = 1,3
                  Do jCoor = 1,3
                    If (mAtom .gt. iAtom) Then
                      Hess(Ind(icoor,mAtom,jcoor,iAtom)) = &
 &                        Hess(Ind(icoor,mAtom,jcoor,iAtom)) &
 &                         + gij * sm(icoor) * si(jcoor)
                    else
                      Hess(Ind(icoor,iAtom,jcoor,mAtom)) = &
&                        Hess(Ind(icoor,iAtom,jcoor,mAtom)) &
&                         + gij * si(icoor) * sm(jcoor)
                    End If
                    If (mAtom .gt. jAtom) Then
                      Hess(Ind(icoor,mAtom,jcoor,jAtom)) = &
 &                        Hess(Ind(icoor,mAtom,jcoor,jAtom)) &
 &                         + gij * sm(icoor) * sj(jcoor)
                    else
                      Hess(Ind(icoor,jAtom,jcoor,mAtom)) = &
 &                        Hess(Ind(icoor,jAtom,jcoor,mAtom)) &
 &                         + gij * sj(icoor) * sm(jcoor)
                    End If
                    If (iAtom .gt. jAtom) Then
                      Hess(Ind(icoor,iAtom,jcoor,jAtom)) = &
&                        Hess(Ind(icoor,iAtom,jcoor,jAtom)) &
&                         + gij * si(icoor) * sj(jcoor)
                    else
                      Hess(Ind(icoor,jAtom,jcoor,iAtom)) = &
&                        Hess(Ind(icoor,jAtom,jcoor,iAtom)) &
&                         + gij * sj(icoor) * si(jcoor)
                    End If
                  End Do
                End Do
                Do icoor = 1,3
                  Do jCoor = 1,icoor
                    Hess(Ind(icoor,iAtom,jcoor,iAtom)) = &
&                        Hess(Ind(icoor,iAtom,jcoor,iAtom)) &
&                         + gij * si(icoor) * si(jcoor)
                    Hess(Ind(icoor,mAtom,jcoor,mAtom)) = &
&                        Hess(Ind(icoor,mAtom,jcoor,mAtom)) &
&                         + gij * sm(icoor) * sm(jcoor)
                    Hess(Ind(icoor,jAtom,jcoor,jAtom)) = &
&                         Hess(Ind(icoor,jAtom,jcoor,jAtom)) &
&                         + gij * sj(icoor) * sj(jcoor)
                  End Do
                End Do
              End Do
            End If
          End If
!
40        Continue
        End Do
30      Continue
      End Do
20    Continue
    End Do
!
!     Hessian for torsion
!
!     Each term needs one exponential, tij = rkt*exp(p_ij + p_jk + p_kl), from the pair
!     exponents p_ab = alpha_ab*(r0_ab**2 - r_ab**2) tabulated once below, and its
!     B-vectors in closed form rather than from Trsn(). With F = r_i-r_j, G = r_j-r_k,
!     H = r_l-r_k, A = FxG, B = HxG, the exact torsion derivatives (Blondel & Karplus,
!     J. Comput. Chem. 17, 1132 (1996)) are
!       s_i = -|G|/A.A A,  s_l = |G|/B.B B,
!       s_j = (|G| + F.G/|G|)/A.A A - H.G/(B.B |G|) B,  s_k = -(s_i + s_j + s_l).
!     Trsn() does not return exactly these: its internal Bend() stores the bond lengths
!     of each angle in the host variables Rij1 and Rjk1 (host association), so after the
!     second angle they hold |G| and |H|, and Wilson's formulas are evaluated with them.
!     That amounts to replacing |G| by |F| in s_i and by |H| in the last two terms of s_j:
!       s_i = -|F|/A.A A,  s_l = |G|/B.B B,
!       s_j = (|F| + F.G/|H|)/A.A A - H.G/(B.B |H|) B,  s_k = -(s_i + s_j + s_l),
!     which is what is used here, so that the model Hessian stays as it was.
!     (Only products of two B-vectors enter the Hessian, so their common sign is irrelevant.)
!     Both bond angles are kept within 35-145 deg, away from the singular geometries.
!     The Hessian is the same as before up to floating-point rounding.
!     For a central bond j-k, s_i depends only on iAtom and s_l only on lAtom, so most
!     blocks of t*s s^T can be summed before they are added to the packed Hessian:
!     (i,i), (i,j), (i,k) over lAtom; (l,l), (j,l), (k,l) over iAtom; (j,j), (k,k), (j,k)
!     over both. Only the (i,l) block is added term by term. The quantities that depend
!     only on lAtom (including exp(p_kl), with t = rkt*exp(p_ij+p_jk)*exp(p_kl)) are
!     tabulated once per central bond. The terms are those of before, summed in a
!     different order, except that terms with t < tthr = 1e-18 are skipped: with both
!     bond angles within 35-145 deg, |s|**2 stays below ~4, so each skipped term adds
!     less than ~4e-18 to any element. For a 52-atom peptide this skips ~40% of the
!     terms, which together change the Hessian by ~1e-16, less than the rounding of its
!     largest elements (~1).
    allocate (lpos(nAtoms),llst(nAtoms),lhn(nAtoms),lchb(nAtoms),lrhn(nAtoms), &
   &          lexp(nAtoms),lt(nAtoms),lbv(3,nAtoms),lsl(3,nAtoms),lsj(3,nAtoms),lsk(3,nAtoms))
    lpos = 0
    Do jAtom = 1,nAtoms
      Do kin = 1,nnb(jAtom)              !> central bond j-k, each once (kAtom < jAtom)
        kAtom = nb(kin,jAtom)
        if (kAtom .gt. jAtom) cycle
        gv(1:3) = Cart(1:3,jAtom) - Cart(1:3,kAtom)
        g2 = d2t(kAtom,jAtom)
        gn = d1t(kAtom,jAtom)
        !> lAtom candidates: within the cutoff of kAtom and jAtom, angle j-k-l in range
        nl = 0
        Do lin = 1,nnb(kAtom)
          lAtom = nb(lin,kAtom)
          If (lAtom .eq. jAtom) cycle
          if (far(lAtom,jAtom)) cycle
          hv(1:3) = Cart(1:3,lAtom) - Cart(1:3,kAtom)
          h2 = d2t(lAtom,kAtom)
          hg = hv(1) * gv(1) + hv(2) * gv(2) + hv(3) * gv(3)
          If (hg * hg .gt. cmax2 * (h2 * g2)) cycle     !> angle j-k-l (|cos| > CosFi_Max)
          nl = nl + 1
          llst(nl) = lAtom
          lpos(lAtom) = nl
          bv(1) = hv(2) * gv(3) - hv(3) * gv(2)
          bv(2) = hv(3) * gv(1) - hv(1) * gv(3)
          bv(3) = hv(1) * gv(2) - hv(2) * gv(1)
          b2 = bv(1)**2 + bv(2)**2 + bv(3)**2
          lbv(1:3,nl) = bv(1:3)
          lhn(nl) = d1t(lAtom,kAtom)
          lrhn(nl) = 1.0_wp / lhn(nl)
          lchb(nl) = hg / (b2 * lhn(nl))
          lsl(1:3,nl) = (gn / b2) * bv(1:3)
          lexp(nl) = expp(kAtom,lAtom)
          lt(nl) = 0.0_wp
          lsj(1:3,nl) = 0.0_wp
          lsk(1:3,nl) = 0.0_wp
        End Do
        if (nl .eq. 0) cycle
        lexpmax = maxval(lexp(1:nl))
        hjj = 0.0_wp
        hkk = 0.0_wp
        hjk = 0.0_wp
        Do iin = 1,nnb(kAtom)            !> iAtom within the cutoff of kAtom and jAtom
          iAtom = nb(iin,kAtom)
          If (iAtom .eq. jAtom) cycle
          if (far(iAtom,jAtom)) cycle
          ei = rkt * expp(iAtom,jAtom) * expp(jAtom,kAtom)
          if (ei * lexpmax .lt. tthr) cycle   !> all terms of this iAtom below tthr
          fv(1:3) = Cart(1:3,iAtom) - Cart(1:3,jAtom)
          f2 = d2t(iAtom,jAtom)
          fg = fv(1) * gv(1) + fv(2) * gv(2) + fv(3) * gv(3)
          If (fg * fg .gt. cmax2 * (f2 * g2)) cycle     !> angle i-j-k (|cos| > CosFi_Max)
          av(1) = fv(2) * gv(3) - fv(3) * gv(2)
          av(2) = fv(3) * gv(1) - fv(1) * gv(3)
          av(3) = fv(1) * gv(2) - fv(2) * gv(1)
          a2 = av(1)**2 + av(2)**2 + av(3)**2
          ci = d1t(iAtom,jAtom) / a2
          cfa = fg / a2
          si(1:3) = -ci * av(1:3)
          ti = 0.0_wp
          tsj(1:3) = 0.0_wp
          tsk(1:3) = 0.0_wp
          Do lin = 1,nnb(iAtom)          !> lAtom within the cutoff of iAtom, from the list
            lAtom = nb(lin,iAtom)
            ip = lpos(lAtom)
            if (ip .eq. 0) cycle
            tij = ei * lexp(ip)
            if (tij .lt. tthr) cycle
            sl(1:3) = lsl(1:3,ip)
            sj(1:3) = (ci + cfa * lrhn(ip)) * av(1:3) - lchb(ip) * lbv(1:3,ip)
            sk(1:3) = -(si(1:3) + sj(1:3) + sl(1:3))
            !> (i,l) block
            if (iAtom .gt. lAtom) then
              do c1 = 1,3
                ib = ioff(3 * (iAtom - 1) + c1) + 3 * (lAtom - 1)
                Hess(ib + 1:ib + 3) = Hess(ib + 1:ib + 3) + (tij * si(c1)) * sl(1:3)
              end do
            else
              do c1 = 1,3
                ib = ioff(3 * (lAtom - 1) + c1) + 3 * (iAtom - 1)
                Hess(ib + 1:ib + 3) = Hess(ib + 1:ib + 3) + (tij * sl(c1)) * si(1:3)
              end do
            end if
            vj(1:3) = tij * sj(1:3)
            vk(1:3) = tij * sk(1:3)
            ti = ti + tij
            tsj(1:3) = tsj(1:3) + vj(1:3)
            tsk(1:3) = tsk(1:3) + vk(1:3)
            lt(ip) = lt(ip) + tij
            lsj(1:3,ip) = lsj(1:3,ip) + vj(1:3)
            lsk(1:3,ip) = lsk(1:3,ip) + vk(1:3)
            do c1 = 1,3
              hjj(1:3,c1) = hjj(1:3,c1) + vj(1:3) * sj(c1)
              hkk(1:3,c1) = hkk(1:3,c1) + vk(1:3) * sk(c1)
              hjk(1:3,c1) = hjk(1:3,c1) + vj(1:3) * sk(c1)
            end do
          End Do
          if (ti .ne. 0.0_wp) then
            call adddiag(iAtom,ti,si)
            call addouter(iAtom,jAtom,si,tsj)
            call addouter(iAtom,kAtom,si,tsk)
          end if
        End Do
        call addsym(jAtom,hjj)
        call addsym(kAtom,hkk)
        call addouter3(jAtom,kAtom,hjk)            !> jAtom > kAtom
        Do ip = 1,nl
          lAtom = llst(ip)
          lpos(lAtom) = 0
          if (lt(ip) .eq. 0.0_wp) cycle
          sl(1:3) = lsl(1:3,ip)
          call adddiag(lAtom,lt(ip),sl)
          call addouter(jAtom,lAtom,lsj(1:3,ip),sl)
          call addouter(kAtom,lAtom,lsk(1:3,ip),sl)
        End Do
      End Do
    End Do
    Return

  contains
    subroutine addouter(ka,kb,u,v)
      !> Hess(block ka, block kb) += u v^T for atoms ka /= kb, in packed storage
      integer,intent(in) :: ka,kb
      real(wp),intent(in) :: u(3),v(3)
      integer :: c1,base
      if (ka .gt. kb) then
        do c1 = 1,3
          base = ioff(3 * (ka - 1) + c1) + 3 * (kb - 1)
          Hess(base + 1:base + 3) = Hess(base + 1:base + 3) + u(c1) * v(1:3)
        end do
      else
        do c1 = 1,3
          base = ioff(3 * (kb - 1) + c1) + 3 * (ka - 1)
          Hess(base + 1:base + 3) = Hess(base + 1:base + 3) + v(c1) * u(1:3)
        end do
      end if
    end subroutine addouter
    subroutine addouter3(ka,kb,m)
      !> Hess(block ka, block kb) += m for atoms ka > kb, in packed storage
      integer,intent(in) :: ka,kb
      real(wp),intent(in) :: m(3,3)
      integer :: c1,base
      do c1 = 1,3
        base = ioff(3 * (ka - 1) + c1) + 3 * (kb - 1)
        Hess(base + 1:base + 3) = Hess(base + 1:base + 3) + m(c1,1:3)
      end do
    end subroutine addouter3
    subroutine addsym(ka,m)
      !> lower triangle of Hess(block ka, block ka) += m (symmetric), in packed storage
      integer,intent(in) :: ka
      real(wp),intent(in) :: m(3,3)
      integer :: c1,base
      do c1 = 1,3
        base = ioff(3 * (ka - 1) + c1) + 3 * (ka - 1)
        Hess(base + 1:base + c1) = Hess(base + 1:base + c1) + m(c1,1:c1)
      end do
    end subroutine addsym
    subroutine adddiag(ka,t,u)
      !> lower triangle of Hess(block ka, block ka) += t * u u^T, in packed storage
      integer,intent(in) :: ka
      real(wp),intent(in) :: t,u(3)
      integer :: c1,c2,p,base
      do c1 = 1,3
        p = 3 * (ka - 1) + c1
        base = p * (p - 1) / 2 + 3 * (ka - 1)
        do c2 = 1,c1
          Hess(base + c2) = Hess(base + c2) + t * u(c1) * u(c2)
        end do
      end do
    end subroutine adddiag
    function ixyz(i,iatom)
      integer :: ixyz
      integer,intent(in) :: i,iatom
      ixyz = (iatom - 1) * 3 + i
    end function ixyz
    function jnd(i,j)
      integer :: jnd
      integer,intent(in) :: i,j
      jnd = i * (i - 1) / 2 + j
    end function jnd
    function ind(i,iatom,j,jatom)
      integer :: ind
      integer,intent(in) :: i,iatom,j,jatom
      ind = jnd(max(ixyz(i,iatom),ixyz(j,jatom)),min(ixyz(i,iatom),ixyz(j,jatom)))
    end function ind
  end subroutine ddvopt

!========================================================================================!
  logical function rcutoff(cart,katom,latom,rcut)
    implicit none
    Real(wp) :: Cart(3,*),xkl,ykl,zkl,rkl2
    real(wp) :: rcut
    integer :: katom,latom
    rcutoff = .false.
    xkl = Cart(1,kAtom) - Cart(1,lAtom)
    ykl = Cart(2,kAtom) - Cart(2,lAtom)
    zkl = Cart(3,kAtom) - Cart(3,lAtom)
    rkl2 = xkl**2 + ykl**2 + zkl**2
    if (rkl2 .gt. rcut) rcutoff = .true.
  end function

  function itabrow(i)
    integer :: itabrow
    integer,intent(in) :: i

    itabrow = 0
    if (i .gt. 0 .and. i .le. 2) then
      itabrow = 1
    else if (i .gt. 2 .and. i .le. 10) then
      itabrow = 2
    else if (i .gt. 10 .and. i .le. 18) then
      itabrow = 3
    else if (i .gt. 18 .and. i .le. 36) then
      itabrow = 3
    else if (i .gt. 36 .and. i .le. 54) then
      itabrow = 3
    else if (i .gt. 54 .and. i .le. 86) then
      itabrow = 3
    else if (i .gt. 86) then
      itabrow = 3
    end if

    return
  end function itabrow

  pure subroutine getvdwfg(r2,c66,s6,r0,f,g)
    !> Hessian of the vdW correction of a pair with squared distance r2:
    !> f * r r^T + g * 1, the same function as getvdwxx (f*rx*rx + g) and
    !> getvdwxy (f*rx*ry) evaluate element by element
    real(wp),intent(in) :: r2,c66,s6,r0
    real(wp),intent(out) :: f,g
    real(wp),parameter :: avdw = 20.0_wp
    real(wp) :: t1,i5,i6,i7,ir,ri0,e,i17,i25,a43
    t1 = s6 * c66
    i5 = 1.0_wp / r2
    i6 = i5 * i5
    i7 = i6 * i6
    ir = sqrt(i5)
    ri0 = 1.0_wp / r0
    e = exp(-avdw * (r2 * ir * ri0 - 1.0_wp))
    i17 = 1.0_wp / (1.0_wp + e)
    i25 = i17 * i17
    a43 = (avdw * ri0)**2
    f = t1 * i7 * (-48.0_wp * i5 * i17 + 13.0_wp * avdw * ri0 * e * ir * i25 &
      &            - 2.0_wp * a43 * e * e * i25 * i17 + a43 * e * i25)
    g = t1 * (6.0_wp * i7 * i17 - avdw * ri0 * e * ir * i5 * i6 * i25)
  end subroutine getvdwfg

  subroutine getvdwxy(rx,ry,rz,c66,s6,r0,vdw)
    !cc Ableitung nach rx und ry
    Implicit Real * 8(a - h,o - z)
    integer k,l
    !    write(*,*) 's6:', s6
    avdw = 20.0
    t1 = s6 * C66
    t2 = rx**2
    t3 = ry**2
    t4 = rz**2
    t5 = t2 + t3 + t4
    t6 = t5**2
    t7 = t6**2
    t11 = sqrt(t5)
    t12 = 0.1D1 / r0
    t16 = exp(-avdw * (t11 * t12 - 0.1D1))
    t17 = 0.1D1 + t16
    t25 = t17**2
    t26 = 0.1D1 / t25
    t35 = 0.1D1 / t7
    t40 = avdw**2
    t41 = r0**2
    t43 = t40 / t41
    t44 = t16**2
    t56 = -0.48D2 * t1 / t7 / t5 / t17 * rx * ry + 0.13D2 * t1 / t11 /&
       & t7 * t26 * rx * avdw * t12 * ry * t16 - 0.2D1 * t1 * t35 / t25 /&
       &t17 * t43 * rx * t44 * ry + t1 * t35 * t26 * t43 * rx * ry * t16
    vdw = t56
    return
  end subroutine getvdwxy

  subroutine getvdwxx(rx,ry,rz,c66,s6,r0,vdw)
    !cc Ableitung nach rx und rx
    Implicit Real * 8(a - h,o - z)
    avdw = 20.0
    !      write(*,*) 's6:', s6
    t1 = s6 * C66
    t2 = rx**2
    t3 = ry**2
    t4 = rz**2
    t5 = t2 + t3 + t4
    t6 = t5**2
    t7 = t6**2
    t10 = sqrt(t5)
    t11 = 0.1D1 / r0
    t15 = exp(-avdw * (t10 * t11 - 0.1D1))
    t16 = 0.1D1 + t15
    t17 = 0.1D1 / t16
    t24 = t16**2
    t25 = 0.1D1 / t24
    t29 = t11 * t15
    t33 = 0.1D1 / t7
    t41 = avdw**2
    t42 = r0**2
    t44 = t41 / t42
    t45 = t15**2
    t62 = -0.48D2 * t1 / t7 / t5 * t17 * t2 + 0.13D2 * t1 / t10 / t7 *&
       & t25 * t2 * avdw * t29 + 0.6D1 * t1 * t33 * t17 - 0.2D1 * t1 * t33&
       & / t24 / t16 * t44 * t2 * t45 - t1 / t10 / t6 / t5 * t25 * avdw *&
       &t29 + t1 * t33 * t25 * t44 * t2 * t15
    vdw = t62
  end subroutine getvdwxx

  pure subroutine trsn2(xyz,tau,bt)
    implicit none
    real(wp),intent(out) :: bt(3,4)
    real(wp),intent(out) :: tau
    real(wp),intent(in)  :: xyz(3,4)
    real(wp) :: rij(3),rij1,brij(3,2)
    real(wp) :: rjk(3),rjk1,brjk(3,2)
    real(wp) :: rkl(3),rkl1,brkl(3,2)
    real(wp) :: bf2(3,3),fi2,sinfi2,cosfi2
    real(wp) :: bf3(3,3),fi3,sinfi3,cosfi3
    real(wp) :: costau,sintau
    integer  :: ix,iy,iz
    call strtch2(xyz(1,1),rij1,brij)
    call strtch2(xyz(1,2),rjk1,brjk)
    call strtch2(xyz(1,3),rkl1,brkl)
    call bend2(xyz(1,1),fi2,bf2)
    sinfi2 = sin(fi2)
    cosfi2 = cos(fi2)
    call bend2(xyz(1,2),fi3,bf3)
    sinfi3 = sin(fi3)
    cosfi3 = cos(fi3)
    costau = ((brij(2,1) * brjk(3,2) - brij(3,1) * brjk(2,2)) * &
              (brjk(2,1) * brkl(3,2) - brjk(3,1) * brkl(2,2)) + &
              (brij(3,1) * brjk(1,2) - brij(1,1) * brjk(3,2)) * &
              (brjk(3,1) * brkl(1,2) - brjk(1,1) * brkl(3,2)) + &
              (brij(1,1) * brjk(2,2) - brij(2,1) * brjk(1,2)) * &
              (brjk(1,1) * brkl(2,2) - brjk(2,1) * brkl(1,2))) &
             / (sinfi2 * sinfi3)
    sintau = (brij(1,2) * (brjk(2,1) * brkl(3,2) - brjk(3,1) * brkl(2,2)) &
              + brij(2,2) * (brjk(3,1) * brkl(1,2) - brjk(1,1) * brkl(3,2)) &
              + brij(3,2) * (brjk(1,1) * brkl(2,2) - brjk(2,1) * brkl(1,2))) &
             / (sinfi2 * sinfi3)
    tau = atan2(sintau,costau)
    if (abs(tau) .eq. pi) tau = pi
    do ix = 1,3
      iy = ix + 1
      if (iy .gt. 3) iy = iy - 3
      iz = iy + 1
      if (iz .gt. 3) iz = iz - 3
      bt(ix,1) = (brij(iy,2) * brjk(iz,2) - brij(iz,2) * brjk(iy,2)) &
         &           / (rij1 * sinfi2**2)
      bt(ix,4) = (brkl(iy,1) * brjk(iz,1) - brkl(iz,1) * brjk(iy,1)) &
         &           / (rkl1 * sinfi3**2)
      bt(ix,2) = -((rjk1 - rij1 * cosfi2) * bt(ix,1) &
         &             + rkl1 * cosfi3 * bt(ix,4)) / rjk1
      bt(ix,3) = -(bt(ix,1) + bt(ix,2) + bt(ix,4))
    end do
  contains
    pure subroutine strtch2(xyz,avst,b)
      implicit none
      real(wp),intent(out) :: b(3,2)
      real(wp),intent(in)  :: xyz(3,2)
      real(wp) :: r(3)
      real(wp) :: rr
      real(wp),intent(out) :: avst
      r = xyz(:,2) - xyz(:,1)
      rr = norm2(r)
      avst = rr
      b(:,1) = -r / rr
      b(:,2) = -b(:,1)
    end subroutine strtch2
    pure subroutine bend2(xyz,fir,bf)
      implicit none
      real(wp),intent(out) :: bf(3,3)
      real(wp),intent(in)  :: xyz(3,3)
      real(wp) :: brij(3,2)
      real(wp) :: brjk(3,2)
      real(wp) :: co,crap
      real(wp),intent(out) :: fir
      real(wp) :: si
      real(wp) :: rij1,rjk1
      integer  :: i
      call strtch2(xyz(1,1),rij1,brij)
      call strtch2(xyz(1,2),rjk1,brjk)
      co = 0.0_wp
      crap = 0.0_wp
      do i = 1,3
        co = co + brij(i,1) * brjk(i,2)
        crap = crap + (brjk(i,2) + brij(i,1))**2
      end do
      if (sqrt(crap) .lt. 1.0d-6) then
        fir = pi - asin(sqrt(crap))
        si = sqrt(crap)
      else
        fir = acos(co)
        si = sqrt(1.0_wp - co**2)
      end if
      if (abs(fir - pi) .lt. 1.0d-13) then
        fir = pi
        return
      end if
      do i = 1,3
        bf(i,1) = (co * brij(i,1) - brjk(i,2)) / (si * rij1)
        bf(i,3) = (co * brjk(i,2) - brij(i,1)) / (si * rjk1)
        bf(i,2) = -(bf(i,1) + bf(i,3))
      end do
    end subroutine bend2
  end subroutine trsn2

  Subroutine Trsn(xyz,nCent,Tau,Bt,lWrite,lWarn,Label,dBt,ldB)
    !***********************************************************************
    !                                                                      *
    ! Reference: Molecular Vibrations, E. Bright Wilson, Jr, J. C. Decicius*
    !             nd Paul C. Cross, Sec. 4-1, Eq. 20-24                    *
    !                                                                      *
    ! R.Lindh May-June '96                                                 *
    !***********************************************************************
    Implicit Real(wp) (a - h,o - z)

    integer :: nCent,mCent,i,j,ix,iy,iz,jx,jy,jz
    Real(wp) Bt(3,nCent),xyz(3,nCent),Rij(3),Eij(3),Rjk(3),Ejk(3),&
       &       Rkl(3),Ekl(3),Rijk(3),Eijk(3),dBt(3,nCent,3,nCent),&
       &       BRij(3,2),dBRij(3,2,3,2),BRjk(3,2),dBRjk(3,2,3,2),&
       &       BRkl(3,2),dBRkl(3,2,3,2),Bf2(3,3),dum(3,4,3,4),&
       &       Bf3(3,3)
    Logical :: lWrite,lWarn,ldB
    Character(len=8) :: Label
    !
    !     Call qEnter('Trsn')
    mCent = 2
    Call Strtch(xyz(1,1),mCent,Rij1,BRij,.False.,Label,dBRij,ldB)
    Call Strtch(xyz(1,2),mCent,Rjk1,BRjk,.False.,Label,dBRjk,ldB)
    Call Strtch(xyz(1,3),mCent,Rkl1,BRkl,.False.,Label,dBRkl,ldB)
    mCent = 3
    Call Bend(xyz(1,1),mCent,Fi2,Bf2,.False.,.False.,Label,Dum,&
       &          .False.)
    SinFi2 = Sin(Fi2)
    CosFi2 = Cos(Fi2)
    Call Bend(xyz(1,2),mCent,Fi3,Bf3,.False.,.False.,Label,Dum,&
       &          .False.)
    SinFi3 = Sin(Fi3)
    CosFi3 = Cos(Fi3)
    !
    !     Get the angle between the two planes, i.e. the
    !     angle between the normal vectors.
    !
    !     r123 * r234 = CosTau
    !
    CosTau = ((BRij(2,1) * BRjk(3,2) - BRij(3,1) * BRjk(2,2)) *&
       &           (BRjk(2,1) * BRkl(3,2) - BRjk(3,1) * BRkl(2,2)) +&
       &           (BRij(3,1) * BRjk(1,2) - BRij(1,1) * BRjk(3,2)) *&
       &           (BRjk(3,1) * BRkl(1,2) - BRjk(1,1) * BRkl(3,2)) +&
       &           (BRij(1,1) * BRjk(2,2) - BRij(2,1) * BRjk(1,2)) *&
       &           (BRjk(1,1) * BRkl(2,2) - BRjk(2,1) * BRkl(1,2)))&
       &         / (SinFi2 * SinFi3)
    !
    !     For the vector product of the two vectors. This
    !     will give a vector parallell to e23. The direction
    !     relative to e23 defines the sign.
    !
    !     e123 X e234 = SinTau * e23
    !
    SinTau = (BRij(1,2) * (BRjk(2,1) * BRkl(3,2) - BRjk(3,1) * BRkl(2,2))&
       &         + BRij(2,2) * (BRjk(3,1) * BRkl(1,2) - BRjk(1,1) * BRkl(3,2))&
       &         + BRij(3,2) * (BRjk(1,1) * BRkl(2,2) - BRjk(2,1) * BRkl(1,2)))&
       &         / (SinFi2 * SinFi3)
    !
    !     (-Pi < Tau <= Pi)
    !
    Tau = ATan2(SinTau,CosTau)
    If (Abs(Tau) .eq. Pi) Tau = Pi
    !
    dTau = 180.0D+00 * Tau / Pi
    dFi2 = 180.0D+00 * Fi2 / Pi
    dFi3 = 180.0D+00 * Fi3 / Pi
    If (lWarn) Then
      If (dTau .gt. 177.5 .or. dTau .lt. -177.5) Then
        Write (*,*) ' Warning: dihedral angle close to'&
           &         //' end of range'
      End If
      If (dFi2 .gt. 177.5 .or. dFi2 .lt. 2.5) Then
        Write (*,*) ' Warning: bond angle close to'&
           &         //' end of range'
      End If
      If (dFi3 .gt. 177.5 .or. dFi3 .lt. 2.5) Then
        Write (*,*) ' Warning: bond angle close to'&
           &         //' end of range'
      End If
    End If
    If (LWRITE) Write (*,1) Label,dTau,Tau
1   FORMAT(1X,A,' : Dihedral Angle=',F10.4,&
       & '/degree,',F10.4,'/rad')
    !
    !---- Compute the WDC matrix.
    !
    Do ix = 1,3
      iy = ix + 1
      If (iy .gt. 3) iy = iy - 3
      iz = iy + 1
      If (iz .gt. 3) iz = iz - 3
      Bt(ix,1) = (BRij(iy,2) * BRjk(iz,2) - BRij(iz,2) * BRjk(iy,2))&
         &           / (Rij1 * SinFi2**2)
      Bt(ix,4) = (BRkl(iy,1) * BRjk(iz,1) - BRkl(iz,1) * BRjk(iy,1))&
         &           / (Rkl1 * SinFi3**2)
      Bt(ix,2) = -((Rjk1 - Rij1 * CosFi2) * Bt(ix,1)&
         &             + Rkl1 * CosFi3 * Bt(ix,4)) / Rjk1
      Bt(ix,3) = -(Bt(ix,1) + Bt(ix,2) + Bt(ix,4))
    End Do
    !
    If (ldB) Then
      !
      !------- Compute the derivative of the WDC matrix.
      !
      Do ix = 1,3
        iy = ix + 1
        If (iy .gt. 3) iy = iy - 3
        iz = iy + 1
        If (iz .gt. 3) iz = iz - 3
        Do jx = 1,ix
          jy = jx + 1
          If (jy .gt. 3) jy = jy - 3
          jz = jy + 1
          If (jz .gt. 3) jz = jz - 3
          !
          dBt(ix,1,jx,1) = (dBRij(ix,1,jy,2) * BRjk(jz,2)&
             &                       - dBRij(ix,1,jz,2) * BRjk(jy,2)&
             &                       - Bt(jx,1) * (BRij(ix,1) * SinFi2**2&
             &                       + Rij1 * Two * SinFi2 * CosFi2 * Bf2(ix,1)))&
             &                       / (Rij1 * SinFi2**2)
          dBt(ix,1,jx,2) = -((-BRij(ix,1) * CosFi2&
             &                         + Rij1 * SinFi2 * Bf2(ix,1)) * Bt(jx,1)&
             &                         + (Rjk1 - Rij1 * CosFi2) * dBt(ix,1,jx,1))&
             &                       / Rjk1
          dBt(jx,2,ix,1) = dBt(ix,1,jx,2)
          dBt(ix,1,jx,4) = Zero
          dBt(jx,4,ix,1) = dBt(ix,1,jx,4)
          dBt(ix,1,jx,3) = -(dBt(ix,1,jx,1) + dBt(ix,1,jx,2))
          dBt(jx,3,ix,1) = dBt(ix,1,jx,3)
          dBt(ix,4,jx,4) = (dBRkl(ix,2,jy,1) * BRjk(jz,1)&
             &                       - dBRkl(ix,2,jz,1) * BRjk(jy,1)&
             &                       - Bt(jx,4) * (BRkl(ix,2) * SinFi3**2&
             &                       + Rkl1 * Two * SinFi3 * CosFi3 * Bf3(ix,3)))&
             &                       / (Rkl1 * SinFi3**2)
          dBt(ix,4,jx,3) = -((-BRkl(ix,2) * CosFi3&
             &                         + Rkl1 * SinFi3 * Bf3(ix,3)) * Bt(jx,4)&
             &                         + (Rjk1 - Rkl1 * CosFi3) * dBt(ix,4,jx,4))&
             &                       / Rjk1
          dBt(jx,3,ix,4) = dBt(ix,4,jx,3)
          dBt(ix,4,jx,2) = -(dBt(ix,4,jx,4) + dBt(ix,4,jx,3))
          dBt(jx,2,ix,4) = dBt(ix,4,jx,2)
          If (ix .ne. jx) Then
            dBt(jx,1,ix,1) = dBt(ix,1,jx,1)
            dBt(ix,4,jx,1) = Zero
            dBt(jx,4,ix,4) = dBt(ix,4,jx,4)
            dBt(jx,1,ix,4) = dBt(ix,4,jx,1)
            dBt(jx,1,ix,2) = -((-BRij(jx,1) * CosFi2&
               &                            + Rij1 * SinFi2 * Bf2(jx,1)) * Bt(ix,1)&
               &                            + (Rjk1 - Rij1 * CosFi2) * dBt(jx,1,ix,1))&
               &                          / Rjk1
            dBt(ix,2,jx,1) = dBt(jx,1,ix,2)
            dBt(ix,3,jx,1) = -(dBt(ix,1,jx,1) + dBt(ix,2,jx,1)&
               &                          + dBt(ix,4,jx,1))
            dBt(jx,1,ix,3) = dBt(ix,3,jx,1)
            dBt(jx,4,ix,3) = -((-BRkl(jx,2) * CosFi3&
               &                            + Rkl1 * SinFi3 * Bf3(jx,3)) * Bt(ix,4)&
               &                            + (Rjk1 - Rkl1 * CosFi3) * dBt(jx,4,ix,4))&
               &                          / Rjk1
            dBt(ix,3,jx,4) = dBt(jx,4,ix,3)
            dBt(ix,2,jx,4) = -(dBt(ix,4,jx,4) + dBt(ix,3,jx,4))
            dBt(jx,4,ix,2) = dBt(ix,2,jx,4)
          End If
          dBt(ix,2,jx,3) = -((BRjk(ix,1)&
             &                           + Rkl1 * SinFi3 * Bf3(ix,1)) * Bt(jx,4)&
             &                         + (Rjk1 - Rkl1 * CosFi3) * dBt(ix,2,jx,4)&
             &                         + (BRij(ix,2) * CosFi2&
             &                           - Rij1 * SinFi2 * Bf2(ix,2)) * Bt(jx,1)&
             &                         + Rij1 * CosFi2 * dBt(ix,2,jx,1)&
             &                         + Bt(jx,3) * BRjk(ix,1)) / Rjk1
          dBt(jx,3,ix,2) = dBt(ix,2,jx,3)
          dBt(ix,2,jx,2) = -(dBt(ix,2,jx,1) + dBt(ix,2,jx,4)&
             &                         + dBt(ix,2,jx,3))
          dBt(ix,3,jx,3) = -(dBt(ix,2,jx,3) + dBt(ix,1,jx,3)&
             &                         + dBt(ix,4,jx,3))
          If (ix .ne. jx) Then
            dBt(ix,3,jx,2) = -(dBt(ix,2,jx,2) + dBt(ix,1,jx,2)&
               &                            + dBt(ix,4,jx,2))
            dBt(jx,2,ix,3) = dBt(ix,3,jx,2)
            dBt(jx,2,ix,2) = dBt(ix,2,jx,2)
            dBt(jx,3,ix,3) = dBt(ix,3,jx,3)
          End If
          !
        End Do
      End Do
      !
    End If
    !     Call qExit('Trsn')
    Return
  contains
    Subroutine Strtch(xyz,nCent,Avst,B,lWrite,Label,dB,ldB)
      Implicit Real(wp) (a - h,o - z)
      !      include "common/real.inc"
      !comdeck real.inc $Revision: 2002.3 $
      Real(wp) :: Zero,One,Two,Three,Four,Five,Six,Seven,&
         &       Eight,RNine,Ten,Half,Pi,SqrtP2,TwoP34,&
         &       TwoP54,One2C2
      Parameter(Zero=0.0D0,One=1.0D0,Two=2.0D0,Three=3.0D0,&
         &          Four=4.0D0,Five=5.0D0,Six=6.0D0,Seven=7.0D0,&
         &          Eight=8.0D0,rNine=9.0D0,Ten=1.0D1,Half=0.5D0,&
         &          Pi=3.141592653589793D0,&
         &          SqrtP2=0.8862269254527579D0,&
         &          TwoP34=0.2519794355383808D0,&
         &          TwoP54=5.914967172795612D0,&
         &          One2C2=0.2662567690426443D-04)

      integer :: nCent
      Real(wp) :: B(3,nCent),xyz(3,nCent),dB(3,nCent,3,nCent),R(3)
      Logical :: lWrite,ldB
      Character(len=8) :: Label
      !      include "common/angstr.inc"
      !comdeck angstr.inc $Revision: 2002.3 $
      !
      !     Conversion factor angstrom to bohr from the IUPAC
      !     publication
      !     .529177249(24) angstrom / bohr
      !     "Quantities, Units and Symbols in Physical Chemistry"
      !     I. Mills, T. Cvitas, K. Homann, N. Kallay and
      !     K. Kuchitsu, Blackwell Scientific Publications,
      !     Oxford, 1988.
      !
      Data Angstr/0.529177249D+00/
      !
      R(1) = xyz(1,2) - xyz(1,1)
      R(2) = xyz(2,2) - xyz(2,1)
      R(3) = xyz(3,2) - xyz(3,1)
      R2 = R(1)**2 + R(2)**2 + R(3)**2
      RR = Sqrt(R2)
      Avst = RR
      !
      aRR = RR * Angstr
      If (lWrite) Write (*,'(1X,A,A,2(F10.6,A))') Label,&
         &      ' : Bond Length=',aRR,' / Angstrom',RR,' / bohr'
      !
      !---- Compute the WDC B-matrix.
      !
      B(1,1) = -R(1) / RR
      B(2,1) = -R(2) / RR
      B(3,1) = -R(3) / RR
      !.... Utilize translational invariance.
      B(1,2) = -B(1,1)
      B(2,2) = -B(2,1)
      B(3,2) = -B(3,1)
      !
      !---- Compute the cartesian derivative of the B-matrix.
      !
      If (ldB) Then
        !
        Do i = 1,3
          Do j = 1,i
            If (i .eq. j) Then
              dB(i,1,j,1) = (One - B(j,1) * B(i,1)) / RR
            Else
              dB(i,1,j,1) = (-B(j,1) * B(i,1)) / RR
            End If
            dB(j,1,i,1) = dB(i,1,j,1)
            !
            dB(i,2,j,1) = -dB(i,1,j,1)
            dB(j,1,i,2) = dB(i,2,j,1)
            !
            dB(i,1,j,2) = -dB(i,1,j,1)
            dB(j,2,i,1) = dB(i,1,j,2)
            !
            dB(i,2,j,2) = -dB(i,2,j,1)
            dB(j,2,i,2) = dB(i,2,j,2)
          End Do
        End Do
        !
      End If
      !     Call qExit('Strtch')
      !     Call GetMem('Exit Strtch','Chec','Real',ipMass,2*msAtom)
      Return
    End subroutine strtch
    Subroutine Bend(xyz,nCent,Fir,Bf,lWrite,lWarn,Label,dBf,ldB)
      Implicit Real(wp) (a - h,o - z)

      integer :: nCent
      !Real(wp) ::   Bf(3,nCent),xyz(3,nCent),dBf(3,nCent,3,nCent),&
      Real(wp) ::   Bf(3,3),xyz(3,nCent),dBf(3,nCent,3,nCent),&
         &        BRij(3,2),dBRij(3,2,3,2),&
         &        BRjk(3,2),dBRjk(3,2,3,2)
      Logical lWrite,ldB,lWarn
      Character(len=8) :: Label
      !
      !     Call QEnter('Bend')
      !
      mCent = 2
      Call Strtch(xyz(1,1),mCent,Rij1,BRij,.False.,Label,dBRij,ldB)
      Call Strtch(xyz(1,2),mCent,Rjk1,BRjk,.False.,Label,dBRjk,ldB)
      Co = Zero
      Crap = Zero
      Do i = 1,3
        Co = Co + BRij(i,1) * BRjk(i,2)
        Crap = Crap + (BRjk(i,2) + BRij(i,1))**2
      End Do
      !
      !.... Special care for cases close to linearity
      !
      If (Sqrt(Crap) .lt. 1.0D-6) Then
        Fir = Pi - ArSin(Sqrt(Crap))
        Si = Sqrt(Crap)
      Else
        Fir = ArCos(Co)
        Si = Sqrt(One - Co**2)
      End If
      !
      If (Abs(Fir - Pi) .lt. 1.0d-13) Then
        Fir = Pi
        Return
      End If
      dFir = 180.0D0 * Fir / Pi
      If ((Abs(dFir) .gt. 177.5 .or. Abs(dFir) .lt. 2.5) .and. lWarn)&
         &   Write (*,*) ' Valence angle close to end in '//&
         &               'range of definition'
      If (lWrite) Write (*,'(1X,A,A,F10.4,A,F10.6,A)') Label,&
         &            ' : Angle=',dFir,'/degree, ',Fir,'/rad'
      !
      !---- Compute the WDC B-matrix
      !
      !     Bf=-11.1111
      Do i = 1,3
        Bf(i,1) = (Co * BRij(i,1) - BRjk(i,2)) / (Si * Rij1)
        Bf(i,3) = (Co * BRjk(i,2) - BRij(i,1)) / (Si * Rjk1)
        !....... Utilize translational invariance.
        Bf(i,2) = -(Bf(i,1) + Bf(i,3))
      End Do
      !     Call RecPrt('Bf',' ',Bf,9,1)
      !
      !---- Compute the cartesian derivative of the B-Matrix.
      !
      If (ldB) Then
        !
        !        dBf=-11.11111
        Do i = 1,3
          Do j = 1,i
            dBf(i,1,j,1) = (-Si * Bf(i,1) * BRij(j,1)&
               &                        + Co * dBRij(i,1,j,1)&
               &                        - Bf(j,1) * (Co * Bf(i,1) * Rij1&
               &                        + Si * BRij(i,1))) / (Si * Rij1)
            dBf(i,1,j,3) = (-Si * Bf(i,1) * BRjk(j,2)&
               &                       + dBRij(i,1,j,2)&
               &                       - Bf(j,3) * Co * Bf(i,1) * Rjk1)&
               &                       / (Si * Rjk1)
            !              Write (*,*) '13',dBf(i,1,j,3), i, j
            dBf(i,3,j,1) = (-Si * Bf(i,3) * BRij(j,1)&
               &                       + dBRjk(i,2,j,1)&
               &                       - Bf(j,1) * Co * Bf(i,3) * Rij1)&
               &                       / (Si * Rij1)
            dBf(i,3,j,3) = (-Si * Bf(i,3) * BRjk(j,2)&
               &                        + Co * dBRjk(i,2,j,2)&
               &                        - Bf(j,3) * (Co * Bf(i,3) * Rjk1&
               &                        + Si * BRjk(i,2))) / (Si * Rjk1)
            !
            dBf(j,1,i,1) = dBf(i,1,j,1)
            dBf(j,3,i,1) = dBf(i,1,j,3)
            dBf(j,1,i,3) = dBf(i,3,j,1)
            dBf(j,3,i,3) = dBf(i,3,j,3)
            !
            dBf(i,1,j,2) = -(dBf(i,1,j,1) + dBf(i,1,j,3))
            dBf(j,2,i,1) = dBf(i,1,j,2)
            dBf(j,1,i,2) = -(dBf(j,1,i,1) + dBf(j,1,i,3))
            dBf(i,2,j,1) = dBf(j,1,i,2)
            dBf(i,3,j,2) = -(dBf(i,3,j,1) + dBf(i,3,j,3))
            dBf(j,2,i,3) = dBf(i,3,j,2)
            dBf(j,3,i,2) = -(dBf(j,3,i,1) + dBf(j,3,i,3))
            dBf(i,2,j,3) = dBf(j,3,i,2)
            !
            dBf(i,2,j,2) = -(dBf(i,2,j,1) + dBf(i,2,j,3))
            dBf(j,2,i,2) = dBf(i,2,j,2)
            !
          End Do
        End Do
        !        Call RecPrt('dBf','(9F9.1)',dBf,9,9)
        !
      End If
      !
      !     Call QExit('Bend')
      Return
    End subroutine bend
    Function arSin(Arg)
      Implicit Real * 8(a - h,o - z)
      Real * 8 ArSin

      A = Arg
      IF (ABS(A) .GT. One) Then
        PRINT 3,A
3       FORMAT(1X,'Warning argument of aSin= ',1F21.18)
        A = Sign(One,A)
      End If
      !
      ArSin = ASin(A)
      Return
    End function arSin
    Function arCos(Arg)
      Implicit Real(wp) (a - h,o - z)
      Real(wp) :: ArCos
      A = Arg
      IF (ABS(A) .GT. One) Then
        A = Sign(One,A)
      End If
      ArCos = ACos(A)
      Return
    End function arCos
  End subroutine trsn

!========================================================================================!
end module modelhessian_module

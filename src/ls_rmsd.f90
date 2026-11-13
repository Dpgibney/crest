!----------------------------------------------------------------------
!----------------------------------------------------------------------
! Copyright (C) 2004, 2005 Chaok Seok, Evangelos Coutsias and Ken Dill
!      UCSF, Univeristy of New Mexico, Seoul National University
! Witten by Chaok Seok and Evangelos Coutsias 2004.

! This library is free software; you can redistribute it and/or
! modify it under the terms of the GNU Lesser General Public
! License as published by the Free Software Foundation; either
! version 2.1 of the License, or (at your option) any later version.
!

! This library is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
! Lesser General Public License for more details.
!

! You should have received a copy of the GNU Lesser General Public
! License along with this library; if not, write to the Free Software
! Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
!
! Modified for CREST, P.Pracht 2020
!
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
MODULE ls_rmsd
!-----------------------------------------------------------------------
!  use iso_fortran_env, only: dp =>  real32, wp => real64
  use iso_fortran_env,only:dp => real64,wp => real64
  implicit none
  !integer, parameter :: dp = kind(1.d0)

!-----------------------------------------------------------------------
CONTAINS
!-----------------------------------------------------------------------
! typecast wrapper  ("dp" has to be made real32 above)
  subroutine rmsd_sp(n,coord1,coord2,option,U,x_center,y_center, &
                     error,calc_g,g)

    integer,intent(in) :: n,option
    real(wp),dimension(:,:),intent(in) :: coord1,coord2
    real(wp),dimension(:,:),intent(out) :: U
    real(wp),dimension(3),intent(out) :: x_center,y_center
    real(wp),intent(out) :: error ! = the RMSD
    logical,intent(in) :: calc_g
    real(wp),intent(out) :: g(:,:)

    real(dp),dimension(3,n) :: c1dum,c2dum,gdum
    real(dp),dimension(3,3) :: Udum
    real(dp),dimension(3) :: xdum,ydum
    real(dp) :: edum

    c1dum = coord1
    c2dum = coord2

    call rmsd(n,c1dum,c2dum,option,Udum,xdum,ydum,edum,calc_g,gdum)

    U = Udum
    x_center = xdum
    y_center = ydum
    error = edum
    if (calc_g) then
      g = gdum
    end if

    return
  end subroutine rmsd_sp

!-----------------------------------------------------------------------
  subroutine rmsd(n,coord1,coord2,option,U,x_center,y_center, &
                  error,calc_g,g)
!-----------------------------------------------------------------------
!  This subroutine calculates the least square rmsd of two coordinate
!  sets coord1(3,n) and coord2(3,n) using a method based on quaternion.
!  If option=1, then the rotation matrix U and the centers of coord are
!  returned.
!-----------------------------------------------------------------------
! if calc_g == .true., derivative of RMSD with respect to coord1
! is returned
!-----------------------------------------------------------------------
! (split into rmsd_center and rmsd_centered, so that callers comparing
!  one structure with many can center each structure only once)
!-----------------------------------------------------------------------

    integer,intent(in) :: n,option
    real(dp),dimension(:,:),intent(in) :: coord1,coord2
    real(dp),dimension(:,:),intent(out) :: U
    real(dp),dimension(3),intent(out) :: x_center,y_center
    real(dp),intent(out) :: error
    logical,intent(in) :: calc_g
    real(dp),intent(out) :: g(:,:)
    real(dp),dimension(3,n) :: x,y
    real(dp) :: x_norm,y_norm

    call rmsd_center(n,coord1,x,x_center,x_norm)
    call rmsd_center(n,coord2,y,y_center,y_norm)
    call rmsd_centered(n,x,y,x_norm,y_norm,option,U,error,calc_g,g)
  end subroutine rmsd

  subroutine rmsd_center(n,coord,x,x_center,x_norm)
!-----------------------------------------------------------------------
!  coord(3,n) moved to its center: x(3,n), the center x_center(3) and
!  x_norm = sum of the squared centered coordinates (as used by rmsd)
!-----------------------------------------------------------------------
    integer,intent(in) :: n
    real(dp),dimension(:,:),intent(in) :: coord
    real(dp),intent(out) :: x(3,n)
    real(dp),dimension(3),intent(out) :: x_center
    real(dp),intent(out) :: x_norm
    real(dp),dimension(n) :: xi
    integer :: i
    x(:,1:n) = coord(:,1:n)
    x_norm = 0.0_dp
    do i = 1,3
      xi(:) = x(i,:)
      x_center(i) = sum(xi(1:n)) / dble(n)
      xi(:) = xi(:) - x_center(i)
      x(i,:) = xi(:)
      x_norm = x_norm + dot_product(xi,xi)
    end do
  end subroutine rmsd_center

  subroutine rmsd_centered(n,x,y,x_norm,y_norm,option,U,error,calc_g,g)
!-----------------------------------------------------------------------
!  rmsd for two centered coordinate sets x(3,n), y(3,n) with their
!  norms (from rmsd_center); U, error and g as in rmsd
!-----------------------------------------------------------------------
    integer,intent(in) :: n,option
    real(dp),intent(in) :: x(3,n),y(3,n)
    real(dp),intent(in) :: x_norm,y_norm
    real(dp),dimension(:,:),intent(out) :: U
    real(dp),intent(out) :: error
    logical,intent(in) :: calc_g
    real(dp),intent(out) :: g(:,:)
    integer :: i,j,k
    real(dp) :: lambda
    real(dp),dimension(3,3) :: Rmatrix
    real(dp),dimension(4,4) :: S
    real(dp),dimension(4) :: q
    real(dp) :: tmp(3)
    real(dp) :: r11,r21,r31,r12,r22,r32,r13,r23,r33
    integer :: io
    logical :: ok

    !> Rmatrix(i,j) = dot_product(x(i,:),y(j,:)), accumulated in one pass over the
    !> atoms (each element summed in the same order as by dot_product). The nine
    !> sums are scalars so that they stay in registers.
    r11 = 0.0_dp; r21 = 0.0_dp; r31 = 0.0_dp
    r12 = 0.0_dp; r22 = 0.0_dp; r32 = 0.0_dp
    r13 = 0.0_dp; r23 = 0.0_dp; r33 = 0.0_dp
    do k = 1,n
      r11 = r11 + x(1,k)*y(1,k)
      r21 = r21 + x(2,k)*y(1,k)
      r31 = r31 + x(3,k)*y(1,k)
      r12 = r12 + x(1,k)*y(2,k)
      r22 = r22 + x(2,k)*y(2,k)
      r32 = r32 + x(3,k)*y(2,k)
      r13 = r13 + x(1,k)*y(3,k)
      r23 = r23 + x(2,k)*y(3,k)
      r33 = r33 + x(3,k)*y(3,k)
    end do
    Rmatrix(1,1) = r11; Rmatrix(2,1) = r21; Rmatrix(3,1) = r31
    Rmatrix(1,2) = r12; Rmatrix(2,2) = r22; Rmatrix(3,2) = r32
    Rmatrix(1,3) = r13; Rmatrix(2,3) = r23; Rmatrix(3,3) = r33

    ! S matrix
    S(1,1) = Rmatrix(1,1) + Rmatrix(2,2) + Rmatrix(3,3)
    S(2,1) = Rmatrix(2,3) - Rmatrix(3,2)
    S(3,1) = Rmatrix(3,1) - Rmatrix(1,3)
    S(4,1) = Rmatrix(1,2) - Rmatrix(2,1)

    S(1,2) = S(2,1)
    S(2,2) = Rmatrix(1,1) - Rmatrix(2,2) - Rmatrix(3,3)
    S(3,2) = Rmatrix(1,2) + Rmatrix(2,1)
    S(4,2) = Rmatrix(1,3) + Rmatrix(3,1)

    S(1,3) = S(3,1)
    S(2,3) = S(3,2)
    S(3,3) = -Rmatrix(1,1) + Rmatrix(2,2) - Rmatrix(3,3)
    S(4,3) = Rmatrix(2,3) + Rmatrix(3,2)

    S(1,4) = S(4,1)
    S(2,4) = S(4,2)
    S(3,4) = S(4,3)
    S(4,4) = -Rmatrix(1,1) - Rmatrix(2,2) + Rmatrix(3,3)

    ! Calculate eigenvalues and eigenvectors, and
    ! take the maximum eigenvalue lambda and the corresponding eigenvector q.
    ! (x_norm+y_norm)/2 is an upper bound of lambda, since the squared rmsd is >= 0
    call eig4max(S,0.5_dp*(x_norm+y_norm),lambda,q,ok)
    if (.not.ok) then
      call dstmev(S,lambda,q,io)
      if (io /= 0) then
        error = -1.0_wp
        if (calc_g) g(:,1:n) = 0.0_dp
        return
      end if
    end if

    if (option == 1) then
      ! convert quaternion q to rotation matrix U
      call rotation_matrix(q,U)
    end if

    ! RMS Deviation
    error = sqrt(max(0.0_dp, ((x_norm + y_norm) - 2.0_dp * lambda)) / dble(n))

    if (calc_g) then
      do i = 1,n
        !> tmp = matmul(transpose(U),y(:,i)), written out (no library call per atom)
        tmp(1) = U(1,1)*y(1,i)+U(2,1)*y(2,i)+U(3,1)*y(3,i)
        tmp(2) = U(1,2)*y(1,i)+U(2,2)*y(2,i)+U(3,2)*y(3,i)
        tmp(3) = U(1,3)*y(1,i)+U(2,3)*y(2,i)+U(3,3)*y(3,i)
        do j = 1,3
          g(j,i) = (x(j,i) - tmp(j)) / (error * dble(n))
        end do
      end do
    end if

  end subroutine rmsd_centered
!-----------------------------------------------------------------------
  subroutine rmsd_addgrad(n,x,y,U,c,g)
!-----------------------------------------------------------------------
!  g(:,i) = g(:,i) + c*(x(:,i) - matmul(transpose(U),y(:,i)))
!  for the centered coordinates x and y and the rotation U of
!  rmsd_centered. With c = f/(n*rmsd) this adds f times the derivative
!  of the rmsd with respect to x (as returned by rmsd_centered with
!  calc_g), without a division per element and without a work array.
!-----------------------------------------------------------------------
    integer,intent(in) :: n
    real(dp),intent(in) :: x(3,n),y(3,n)
    real(dp),intent(in) :: U(3,3)
    real(dp),intent(in) :: c
    real(dp),intent(inout) :: g(3,n)
    integer :: i
    real(dp) :: u11,u21,u31,u12,u22,u32,u13,u23,u33,t1,t2,t3

    u11 = U(1,1); u21 = U(2,1); u31 = U(3,1)
    u12 = U(1,2); u22 = U(2,2); u32 = U(3,2)
    u13 = U(1,3); u23 = U(2,3); u33 = U(3,3)
    do i = 1,n
      t1 = u11*y(1,i)+u21*y(2,i)+u31*y(3,i)
      t2 = u12*y(1,i)+u22*y(2,i)+u32*y(3,i)
      t3 = u13*y(1,i)+u23*y(2,i)+u33*y(3,i)
      g(1,i) = g(1,i)+c*(x(1,i)-t1)
      g(2,i) = g(2,i)+c*(x(2,i)-t2)
      g(3,i) = g(3,i)+c*(x(3,i)-t3)
    end do

  end subroutine rmsd_addgrad
!-----------------------------------------------------------------------
  subroutine rotation_matrix(q,U)
!-----------------------------------------------------------------------
! This subroutine constructs rotation matrix U from quaternion q.
!-----------------------------------------------------------------------

    real(dp),dimension(:),intent(in) :: q
    real(dp),dimension(:,:),intent(out) :: U
    real(dp) :: q0,q1,q2,q3,b0,b1,b2,b3,q00,q01,q02,q03,q11,q12,q13,q22,q23,q33

    q0 = q(1)
    q1 = q(2)
    q2 = q(3)
    q3 = q(4)

    b0 = 2.0_dp * q0
    b1 = 2.0_dp * q1
    b2 = 2.0_dp * q2
    b3 = 2.0_dp * q3

    q00 = b0 * q0 - 1.0_dp
    q01 = b0 * q1
    q02 = b0 * q2
    q03 = b0 * q3

    q11 = b1 * q1
    q12 = b1 * q2
    q13 = b1 * q3

    q22 = b2 * q2
    q23 = b2 * q3

    q33 = b3 * q3

    U(1,1) = q00 + q11
    U(1,2) = q12 - q03
    U(1,3) = q13 + q02

    U(2,1) = q12 + q03
    U(2,2) = q00 + q22
    U(2,3) = q23 - q01

    U(3,1) = q13 - q02
    U(3,2) = q23 + q01
    U(3,3) = q00 + q33

  end subroutine rotation_matrix
!-----------------------------------------------------------------------
  subroutine eig4max(S,ub,lambda,evec,ok)
!-----------------------------------------------------------------------
! Largest eigenvalue lambda and its eigenvector evec of a symmetric,
! traceless 4x4 matrix S, without a full decomposition:
! (1) Newton iteration on the characteristic polynomial
!        P(x) = x**4 + p2*x**2 + p1*x + p0
!     started at an upper bound of the largest root. All roots of P are
!     real, so from above the iteration decreases monotonically to the
!     largest one. ub is an upper bound supplied by the caller; the
!     bound sqrt(3/4*sum(S**2)) holds for any symmetric traceless S.
! (2) The eigenvector is a column of adj(S - lambda*I) (which is the
!     projector on the eigenvector times the product of the three
!     eigenvalue gaps) and the eigenvalue its Rayleigh quotient. Done
!     twice, the result is as accurate as a full decomposition of S.
! ok = .false. is returned if the largest eigenvalue is not well
! separated from the second one, if ub was not an upper bound, or if the
! result fails the residual check; the caller then has to use dstmev.
!-----------------------------------------------------------------------
    real(dp),intent(in) :: S(4,4)
    real(dp),intent(in) :: ub
    real(dp),intent(out) :: lambda
    real(dp),intent(out) :: evec(4)
    logical,intent(out) :: ok
    !> smallest accepted P'(lambda)/lambda**3: the relative gap to the second
    !> eigenvalue is then at least ~1e-4
    real(dp),parameter :: septhr = 1.0e-3_dp
    !> largest accepted residual |S*evec - lambda*evec|/lambda
    real(dp),parameter :: resthr = 1.0e-13_dp
    !> largest accepted relative change of lambda by the Rayleigh quotients
    real(dp),parameter :: rootthr = 1.0e-8_dp
    integer,parameter :: maxit = 60
    real(dp) :: B(4,4),w(4)
    real(dp) :: p0,p1,p2,x,x2,pa,pb,px,dpx,d,xtol,rnorm
    integer :: it,j,pass

    ok = .false.
    lambda = 0.0_dp
    evec = 0.0_dp

    !> coefficients of the characteristic polynomial (the trace is zero)
    p2 = -(0.5_dp*(S(1,1)*S(1,1)+S(2,2)*S(2,2)+S(3,3)*S(3,3)+S(4,4)*S(4,4)) &
      &   +S(2,1)*S(2,1)+S(3,1)*S(3,1)+S(4,1)*S(4,1) &
      &   +S(3,2)*S(3,2)+S(4,2)*S(4,2)+S(4,3)*S(4,3))
    call adjsym4(S,0.0_dp,B,p0)
    p1 = -(B(1,1)+B(2,2)+B(3,3)+B(4,4))

    !> Newton iteration from above
    x = min(ub,sqrt(-1.5_dp*p2))
    if (.not. (x > 0.0_dp)) return
    xtol = 4.0_dp*epsilon(1.0_dp)
    dpx = 0.0_dp
    do it = 1,maxit
      x2 = x*x
      pb = (x2+p2)*x
      pa = pb+p1
      px = pa*x+p0                !> P(x)
      dpx = 2.0_dp*x2*x+pb+pa     !> P'(x)
      if (.not. (dpx > 0.0_dp)) return
      d = px/dpx
      if (.not. (d > xtol*x)) exit
      x = x-d
    end do
    if (it > maxit) return
    !> x is the largest root if it lies above the largest roots of P'' and P'
    !> (6*x**2+p2 > 0 and P'(x) > 0); P'(x) is also the product of the three gaps
    if (.not. (6.0_dp*x*x+p2 > 0.0_dp)) return
    if (.not. (dpx > septhr*x*x*x)) return

    !> eigenvector and Rayleigh quotient, twice
    lambda = x
    do pass = 1,2
      call adjsym4(S,lambda,B,d)
      j = 1
      if (abs(B(2,2)) > abs(B(j,j))) j = 2
      if (abs(B(3,3)) > abs(B(j,j))) j = 3
      if (abs(B(4,4)) > abs(B(j,j))) j = 4
      rnorm = sqrt(B(1,j)*B(1,j)+B(2,j)*B(2,j)+B(3,j)*B(3,j)+B(4,j)*B(4,j))
      if (.not. (rnorm > 0.0_dp)) return
      rnorm = 1.0_dp/rnorm
      evec(1) = B(1,j)*rnorm
      evec(2) = B(2,j)*rnorm
      evec(3) = B(3,j)*rnorm
      evec(4) = B(4,j)*rnorm
      w(1) = S(1,1)*evec(1)+S(2,1)*evec(2)+S(3,1)*evec(3)+S(4,1)*evec(4)
      w(2) = S(2,1)*evec(1)+S(2,2)*evec(2)+S(3,2)*evec(3)+S(4,2)*evec(4)
      w(3) = S(3,1)*evec(1)+S(3,2)*evec(2)+S(3,3)*evec(3)+S(4,3)*evec(4)
      w(4) = S(4,1)*evec(1)+S(4,2)*evec(2)+S(4,3)*evec(3)+S(4,4)*evec(4)
      lambda = evec(1)*w(1)+evec(2)*w(2)+evec(3)*w(3)+evec(4)*w(4)
    end do

    !> residual check; lambda must also still be the root found by the iteration
    d = max(abs(w(1)-lambda*evec(1)),abs(w(2)-lambda*evec(2)), &
      &     abs(w(3)-lambda*evec(3)),abs(w(4)-lambda*evec(4)))
    ok = (d <= resthr*x) .and. (abs(lambda-x) <= rootthr*x)

  end subroutine eig4max
!-----------------------------------------------------------------------
  pure subroutine adjsym4(S,x,B,det)
!-----------------------------------------------------------------------
! B = adjugate (transposed cofactor matrix) and det = determinant of the
! symmetric 4x4 matrix S - x*I, from the 2x2 minors of its upper and lower
! two rows. Only the lower triangle of S is used.
!-----------------------------------------------------------------------
    real(dp),intent(in) :: S(4,4)
    real(dp),intent(in) :: x
    real(dp),intent(out) :: B(4,4)
    real(dp),intent(out) :: det
    real(dp) :: a11,a21,a31,a41,a22,a32,a42,a33,a43,a44
    real(dp) :: s0,s1,s2,s3,s4,s5,c0,c1,c2,c3,c4,c5

    a11 = S(1,1)-x; a21 = S(2,1); a31 = S(3,1); a41 = S(4,1)
    a22 = S(2,2)-x; a32 = S(3,2); a42 = S(4,2)
    a33 = S(3,3)-x; a43 = S(4,3)
    a44 = S(4,4)-x

    !> minors of rows 1,2 (columns 12,13,14,23,24,34)
    s0 = a11*a22-a21*a21
    s1 = a11*a32-a21*a31
    s2 = a11*a42-a21*a41
    s3 = a21*a32-a22*a31
    s4 = a21*a42-a22*a41
    s5 = a31*a42-a32*a41
    !> minors of rows 3,4 (columns 12,13,14,23,24,34)
    c0 = s5
    c1 = a31*a43-a41*a33
    c2 = a31*a44-a41*a43
    c3 = a32*a43-a42*a33
    c4 = a32*a44-a42*a43
    c5 = a33*a44-a43*a43

    det = s0*c5-s1*c4+s2*c3+s3*c2-s4*c1+s5*c0

    B(1,1) = a22*c5-a32*c4+a42*c3
    B(2,1) = -a21*c5+a32*c2-a42*c1
    B(3,1) = a21*c4-a22*c2+a42*c0
    B(4,1) = -a21*c3+a22*c1-a32*c0
    B(2,2) = a11*c5-a31*c2+a41*c1
    B(3,2) = -a11*c4+a21*c2-a41*c0
    B(4,2) = a11*c3-a21*c1+a31*c0
    B(3,3) = a41*s4-a42*s2+a44*s0
    B(4,3) = -a41*s3+a42*s1-a43*s0
    B(4,4) = a31*s3-a32*s1+a33*s0
    B(1,2) = B(2,1)
    B(1,3) = B(3,1)
    B(1,4) = B(4,1)
    B(2,3) = B(3,2)
    B(2,4) = B(4,2)
    B(3,4) = B(4,3)

  end subroutine adjsym4
!-----------------------------------------------------------------------
  subroutine DSTMEV(A,lambda,evec,io)
!-----------------------------------------------------------------------
! a simple subroutine to compute the leading eigenvalue and eigenvector
! of a symmetric, traceless 4x4 matrix A by an inverse power iteration:
! (1) the matrix is converted to tridiagonal form by 3 Givens
! rotations;  V*A*V' = T
! (2) Gershgorin's theorem is used to estimate a lower
! bound for the leading negative eigenvalue:
! lambda_1 > g=min(T11-t12,-t21+T22-t23,-t32+T33-t34,-t43+T44)
!          =
! where tij=abs(Tij)
! (3) Form the positive definite matrix
!     B = T-gI
! (4) Use svd (algorithm svdcmp from "Numerical Recipes")
!     to compute eigenvalues and eigenvectors for SPD matrix B
! (5) Shift spectrum back and keep leading singular vector
!     and largest eigenvalue.
! (6) Convert eigenvector to original matrix A, through
!     multiplication by V'.
!-----------------------------------------------------------------------
    real(dp),dimension(4,4) :: A,T,V,SV
    integer :: i
    integer,dimension(1) :: max_loc ! must be an array
    real(dp),dimension(4) :: evec,SW
    real(dp),dimension(8) :: rv1
    real(dp) :: lambda
    integer :: io

    !-----------------------------------------------------------------------
    !(I).   Convert to tridiagonal form, keeping similarity transform
    ! (a product of 3 Givens rotations)
    call givens4(A,T,V)

    !-----------------------------------------------------------------------
    !(II)Estimate lower bound of smallest eigenvalue by Gershgorin's theorem
    lambda = min(T(1,1) - abs(T(1,2)),-abs(T(2,1)) + T(2,2) - abs(T(2,3)), &
                 -abs(T(3,2)) + T(3,3) - abs(T(3,4)),-abs(T(4,3)) + T(4,4))
    !-----------------------------------------------------------------------
    !(III). Form positive definite matrix     T <== lambda*I - T
    do i = 1,4
      T(i,i) = T(i,i) - lambda
    end do
    !-----------------------------------------------------------------------
    !(IV). Compute singular values/vectors of SPD matrix B
    call svdcmp(4,T,4,4,SW,SV,rv1,io)
    if (io /= 0) return
    !-----------------------------------------------------------------------
    !(V). Shift spectrum back
    max_loc = maxloc(SW)
    lambda = SW(max_loc(1)) + lambda
    !lambda = SW(1) + lambda
    !-----------------------------------------------------------------------
    !(VI). Convert eigenvector to original coordinates: (V is transposed!)
    evec = matmul(V,SV(:,max_loc(1)))
    !write(*,*)'-----------------------------------------------------------'
    !write(*,*) 'lambda = ', lambda,'  eigenvector:  '
    !write(*,99) evec
    !write(*,*)'-----------------------------------------------------------'
    !-----------------------------------------------------------------------
    !99 format(1x,4(d19.13,1x))

  end subroutine dstmev
!-----------------------------------------------------------------------
  subroutine givens4(S,T,V)
!-----------------------------------------------------------------------
    real(dp),dimension(4,4),intent(in) :: S
    real(dp),dimension(4,4),intent(out) :: T,V
    real(dp) :: c1,c2,c3,s1,s2,s3,r1,r2,r3,c1c2,s1c2
    !double precision :: pythag
    ! external        pythag
    !performs givens rotations to reduce symmetric 4x4 matrix to tridiagonal
    T = S; V = 0._dp
    !-----------------------------------------------------------------------
    !Zero out entries T(4,1) and T(1,4)
    ! compute cos and sin of rotation angle in the 3-4 plane
    r1 = pythag(T(3,1),T(4,1))
    if (r1 .ne. 0._dp) then
      c1 = T(3,1) / r1; s1 = T(4,1) / r1
      V(3,3) = c1; V(3,4) = s1
      V(4,3) = -s1; V(4,4) = c1
      T(3,1) = r1; T(4,1) = 0._dp
      T(3:4,2:4) = matmul(V(3:4,3:4),T(3:4,2:4))
      T(1:2,3:4) = transpose(T(3:4,1:2))
      T(3:4,3:4) = matmul(T(3:4,3:4),transpose(V(3:4,3:4)))
    else
      c1 = 1._dp; s1 = 0._dp
    end if
    !-----------------------------------------------------------------------
    !Zero out entries T(3,1) and T(1,3)
    ! compute cos and sin of rotation angle in the 2-3 plane
    r2 = pythag(T(3,1),T(2,1))
    if (r2 .ne. 0._dp) then
      c2 = T(2,1) / r2; s2 = T(3,1) / r2
      V(2,2) = c2; V(2,3) = s2
      V(3,2) = -s2; V(3,3) = c2
      T(2,1) = r2; T(3,1) = 0._dp
      T(2:3,2:4) = matmul(V(2:3,2:3),T(2:3,2:4))
      T(1,2:3) = T(2:3,1); T(4,2:3) = T(2:3,4)
      T(2:3,2:3) = matmul(T(2:3,2:3),transpose(V(2:3,2:3)))
    else
      c2 = 1._dp; s2 = 0._dp
    end if
    !-----------------------------------------------------------------------
    !Zero out entries T(4,2) and T(2,4)
    ! compute cos and sin of rotation angle in the 3-4 plane
    r3 = pythag(T(4,2),T(3,2))
    if (r3 .ne. 0._dp) then
      c3 = T(3,2) / r3; s3 = T(4,2) / r3
      V(3,3) = c3; V(3,4) = s3
      V(4,3) = -s3; V(4,4) = c3
      T(3,2) = r3; T(4,2) = 0._dp
      T(3:4,3:4) = matmul(V(3:4,3:4),T(3:4,3:4))
      T(1:2,3:4) = transpose(T(3:4,1:2))
      T(3:4,3:4) = matmul(T(3:4,3:4),transpose(V(3:4,3:4)))
    else
      c3 = 1._dp; s3 = 0._dp
    end if
    !-----------------------------------------------------------------------
    !Compute net rotation matrix (accumulate similarity for evec. computation)
    ! To save transposing later, This is the transpose!
    V(1,1) = 1._dp; V(1,2:4) = 0._dp; V(2:4,1) = 0._dp
    V(2,2) = c2; V(3,2) = c1 * s2; V(4,2) = s1 * s2; c1c2 = c1 * c2; s1c2 = s1 * c2
    V(2,3) = -s2 * c3; V(3,3) = c1c2 * c3 - s1 * s3; V(4,3) = s1c2 * c3 + c1 * s3
    V(2,4) = s2 * s3; V(3,4) = -c1c2 * s3 - s1 * c3; V(4,4) = -s1c2 * s3 + c1 * c3
    !-----------------------------------------------------------------------
    !write(*,*) (V(1:4,i) - W(1:4,i),i=1,4)
  end subroutine givens4
!-----------------------------------------------------------------------
  SUBROUTINE svdcmp(mmax,a,m,n,w,v,rv1,iostatus)
!-----------------------------------------------------------------------
    integer :: mmax
    INTEGER :: m,n
    real(dp) :: a(mmax,*),v(mmax,*),w(*),rv1(*)
    INTEGER :: i,its,j,jj,k,l,nm
    real(dp) :: anorm,c,f,g,h,s,scale,x,y,z !,pythag
    integer,intent(out) :: iostatus

    iostatus = 0

    g = 0.0_dp
    scale = 0.0_dp
    anorm = 0.0_dp
    do i = 1,n
      l = i + 1
      rv1(i) = scale * g
      g = 0.0_dp
      s = 0.0_dp
      scale = 0.0_dp
      if (i .le. m) then
        do k = i,m
          scale = scale + abs(a(k,i))
        end do
        if (scale .ne. 0.0_dp) then
          do k = i,m
            a(k,i) = a(k,i) / scale
            s = s + a(k,i) * a(k,i)
          end do
          f = a(i,i)
          g = -sign(sqrt(s),f)
          h = f * g - s
          a(i,i) = f - g
          do j = l,n
            s = 0.0_dp
            do k = i,m
              s = s + a(k,i) * a(k,j)
            end do
            f = s / h
            do k = i,m
              a(k,j) = a(k,j) + f * a(k,i)
            end do
          end do
          do k = i,m
            a(k,i) = scale * a(k,i)
          end do
        end if
      end if
      w(i) = scale * g
      g = 0.0_dp
      s = 0.0_dp
      scale = 0.0_dp
      if ((i .le. m) .and. (i .ne. n)) then
        do k = l,n
          scale = scale + abs(a(i,k))
        end do
        if (scale .ne. 0.0_dp) then
          do k = l,n
            a(i,k) = a(i,k) / scale
            s = s + a(i,k) * a(i,k)
          end do
          f = a(i,l)
          g = -sign(sqrt(s),f)
          h = f * g - s
          a(i,l) = f - g
          do k = l,n
            rv1(k) = a(i,k) / h
          end do
          do j = l,m
            s = 0.0_dp
            do k = l,n
              s = s + a(j,k) * a(i,k)
            end do
            do k = l,n
              a(j,k) = a(j,k) + s * rv1(k)
            end do
          end do
          do k = l,n
            a(i,k) = scale * a(i,k)
          end do
        end if
      end if
      anorm = max(anorm, (abs(w(i)) + abs(rv1(i))))
    end do

    do i = n,1,-1
      if (i .lt. n) then
        if (g .ne. 0.0_dp) then
          do j = l,n
            v(j,i) = (a(i,j) / a(i,l)) / g
          end do
          do j = l,n
            s = 0.0_dp
            do k = l,n
              s = s + a(i,k) * v(k,j)
            end do
            do k = l,n
              v(k,j) = v(k,j) + s * v(k,i)
            end do
          end do
        end if
        do j = l,n
          v(i,j) = 0.0_dp
          v(j,i) = 0.0_dp
        end do
      end if
      v(i,i) = 1.0_dp
      g = rv1(i)
      l = i
    end do
!-----------------------------------------------------------------------
    do i = min(m,n),1,-1
      l = i + 1
      g = w(i)
      do j = l,n
        a(i,j) = 0.0_dp
      end do
      if (g .ne. 0.0_dp) then
        g = 1.0_dp / g
        do j = l,n
          s = 0.0_dp
          do k = l,m
            s = s + a(k,i) * a(k,j)
          end do
          f = (s / a(i,i)) * g
          do k = i,m
            a(k,j) = a(k,j) + f * a(k,i)
          end do
        end do
        do j = i,m
          a(j,i) = a(j,i) * g
        end do
      else
        do j = i,m
          a(j,i) = 0.0_dp
        end do
      end if
      a(i,i) = a(i,i) + 1.0_dp
    end do
!-----------------------------------------------------------------------
    do k = n,1,-1
      do its = 1,30
        do l = k,1,-1
          nm = l - 1
          if ((abs(rv1(l)) + anorm) .eq. anorm) goto 2
          if ((abs(w(nm)) + anorm) .eq. anorm) goto 1
        end do
1       c = 0.0_dp
        s = 1.0_dp
        do i = l,k
          f = s * rv1(i)
          rv1(i) = c * rv1(i)
          if ((abs(f) + anorm) .eq. anorm) goto 2
          g = w(i)
          h = pythag(f,g)
          w(i) = h
          h = 1.0_dp / h
          c = (g * h)
          s = -(f * h)
          do j = 1,m
            y = a(j,nm)
            z = a(j,i)
            a(j,nm) = (y * c) + (z * s)
            a(j,i) = -(y * s) + (z * c)
          end do
        end do
2       z = w(k)
        if (l .eq. k) then
          if (z .lt. 0.0_dp) then
            w(k) = -z
            do j = 1,n
              v(j,k) = -v(j,k)
            end do
          end if
          goto 3
        end if
        if (its .eq. 30) then
          !write(*,*) 'no convergence in svdcmp'
          iostatus = -1
          return
        end if
        x = w(l)
        nm = k - 1
        y = w(nm)
        g = rv1(nm)
        h = rv1(k)
        f = ((y - z) * (y + z) + (g - h) * (g + h)) / (2.0_dp * h * y)
        g = pythag(f,1.0_dp)
        f = ((x - z) * (x + z) + h * ((y / (f + sign(g,f))) - h)) / x
        c = 1.0_dp
        s = 1.0_dp
        do j = l,nm
          i = j + 1
          g = rv1(i)
          y = w(i)
          h = s * g
          g = c * g
          z = pythag(f,h)
          rv1(j) = z
          c = f / z
          s = h / z
          f = (x * c) + (g * s)
          g = -(x * s) + (g * c)
          h = y * s
          y = y * c
          do jj = 1,n
            x = v(jj,j)
            z = v(jj,i)
            v(jj,j) = (x * c) + (z * s)
            v(jj,i) = -(x * s) + (z * c)
          end do
          z = pythag(f,h)
          w(j) = z
          if (z .ne. 0.0_dp) then
            z = 1.0_dp / z
            c = f * z
            s = h * z
          end if
          f = (c * g) + (s * y)
          x = -(s * g) + (c * y)
          do jj = 1,m
            y = a(jj,j)
            z = a(jj,i)
            a(jj,j) = (y * c) + (z * s)
            a(jj,i) = -(y * s) + (z * c)
          end do
        end do
        rv1(l) = 0.0_dp
        rv1(k) = f
        w(k) = x
      end do
3     continue
    end do
!-----------------------------------------------------------------------

  END subroutine svdcmp
!-----------------------------------------------------------------------
  FUNCTION pythag(a,b)
!-----------------------------------------------------------------------

    real(dp) :: pythag,a,b
    real(dp) :: absa,absb

    absa = abs(a)
    absb = abs(b)
    if (absa .gt. absb) then
      pythag = absa * sqrt(1.0_dp + (absb / absa)**2)
    else
      if (absb .eq. 0.0_dp) then
        pythag = 0.0_dp
      else
        pythag = absb * sqrt(1.0_dp + (absa / absb)**2)
      end if
    end if

  END function pythag
!-----------------------------------------------------------------------
END MODULE ls_rmsd
!-----------------------------------------------------------------------

!================================================================================!
! This file is part of crest.
!
! Copyright (C) 2026 crest developers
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

!> Build-time settings of the quasi-Newton engine (lbfgs.f90).
!>
!> CREST_QN_SINGLE (meson: -Dqn_single=true, CMake: -DWITH_QN_SINGLE=ON)
!>   The product of the model Hessian with a vector, which the rational function
!>   step needs for one vector in about six of ten steps, is formed from the
!>   single-precision Cholesky factor that the solves use anyway, P v = U^T (U v),
!>   and not from the packed double-precision Hessian. The Hessian is then not
!>   read at all between two of its rebuilds, which matters when many
!>   optimizations run side by side and share the cache (196 atoms, eight
!>   threads: about a tenth less time). The product is accurate to single
!>   precision, like every solve with that factor: results change at the level
!>   of rounding differences, so this is off unless asked for.

module lbfgs_build
  implicit none
  public
#ifdef CREST_QN_SINGLE
  logical,parameter :: qn_single = .true.
#else
  logical,parameter :: qn_single = .false.
#endif
end module lbfgs_build

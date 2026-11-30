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

!> This module wrapps the different optimization algorithms, 
!> i.e., this is what can be called for geometry opt.

module optimize_module
  use iso_fortran_env,only:wp => real64
  use crest_parameters
  use crest_calculator
  use strucrd
  use ancopt_module
  use lbfgs_module
  use gradientdescent_module
  use rfo_module
  use optimize_utils
  implicit none
  private

  public :: optimize_geometry
  public :: print_opt_data

!========================================================================================!
!========================================================================================!
contains  !> MODULE PROCEDURES START HERE
!========================================================================================!
!========================================================================================!

  subroutine optimize_geometry(mol,molnew,calc,etot,grd,pr,wr,iostatus)
    implicit none
    !> Input
    type(coord)    :: mol
    type(calcdata) :: calc
    logical,intent(in)        :: pr
    logical,intent(in)        :: wr
    !> Output
    type(coord)   :: molnew
    integer,intent(out)       :: iostatus
    real(wp),intent(inout)    :: etot
    real(wp),intent(inout)    :: grd(3,mol%nat)

    iostatus = -1
    !> do NOT overwrite original geometry
    !$omp critical
    molnew%at = mol%at
    molnew%xyz = mol%xyz
    molnew%nat = mol%nat
    !$omp end critical

    !> Check for optimization-individual calculation setup
    if(calc%optnewinit)then
      !$omp critical
      call calc%dealloc_params()
      !$omp end critical
    endif

    !> the structure is unrelated to the last one this calculator has seen
    call calc%new_structure()

    !> initial singlepoint
    call engrad(molnew,calc,etot,grd,iostatus)

    !> optimization
    select case (calc%engine())
    case ( 0)
       !> etot and grd of the singlepoint above are used for the first step,
       !> unless that calculation failed (then ANCOPT repeats it, as before)
       call ancopt(molnew,calc,etot,grd,pr,wr,iostatus,known=(iostatus == 0))
    case ( 1)
       !> quasi-Newton in Cartesian coordinates (ANCOPT without ANC)
       call lbfgsopt(molnew,calc,etot,grd,pr,wr,iostatus)
    case ( 2)
       !> rfo goes here
       call rfopt(molnew,calc,etot,grd,pr,wr,iostatus)
    case (-1)
      call gradientdescent(molnew,calc,etot,grd,pr,wr,iostatus)
    case default
      write(stdout,'(a)') 'Unknown optimization engine!'
      stop
    end select
    molnew%energy = etot   
    return
  end subroutine optimize_geometry

!========================================================================================!

  subroutine print_opt_data(calc,ich,nat)
    implicit none
    type(calcdata) :: calc
    integer,intent(in) :: ich
    integer,intent(in),optional :: nat !> number of atoms, for the cycle limit
    integer :: tight,n,maxcycle_set
    real(wp) :: ethr,gthr

    write (ich,'(1x,a)',advance='no') 'Optimization engine: '
    select case (calc%engine())
    case ( 0)
      write (ich,'(a)') 'ANCOPT'
    case ( 1)
      write (ich,'(a)') 'L-BFGS'
      if (.not.lbfgs_available(calc)) then
        write (ich,'(1x,a)') '(not available with frozen atoms, exact_rf or a Hessian update '// &
        &  'other than BFGS: ANCOPT is used instead)'
      end if
    case ( 2)
      write (ich,'(a)') 'RFO'
    case (-1)
      write (ich,'(a)') 'Gradient Descent'
    case default
      write(ich,'(a)') 'Unknown'
    end select
    if (calc%engine() >= 0) then
      write (ich,'(1x,a)',advance='no') 'Hessian update type: '
      select case (calc%iupdat)
      case (0)
        write (ich,'(a)') 'BFGS'
      case (1)
        write (ich,'(a)') 'Powell'
      case (2)
        write (ich,'(a)') 'SR1'
      case (3)
        write (ich,'(a)') 'Bofill'
      case (4)
        write (ich,'(a)') 'Farkas-Schlegel'
      end select
    end if

    tight = calc%optlev
    !> get_optthr puts the cycle limit for n atoms and this level into calc if calc has
    !> none. That is for the optimizers; from here, where the settings are only printed,
    !> it must not stay in calc: this routine used to call it for zero atoms, which left
    !> the minimum of 200 cycles in calc for every level and every size of molecule.
    n = 0
    if (present(nat)) n = nat
    maxcycle_set = calc%maxcycle
    call get_optthr(n,tight,calc,ethr,gthr)
    write (ich,'(1x,a,e10.3,a,e10.3,a)') 'E/G convergence criteria: ',&
    & ethr,' Eh,',gthr,' Eh/a0'

    if (present(nat).or.maxcycle_set > 0) then
      write (ich,'(1x,a,i0)') 'maximum optimization steps: ',calc%maxcycle
    end if
    calc%maxcycle = maxcycle_set
     
  end subroutine print_opt_data

!========================================================================================!
!========================================================================================!
end module optimize_module

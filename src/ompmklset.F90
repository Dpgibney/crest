!================================================================================!
! This file is part of crest.
!
! Copyright (C) 2018-2020 Philipp Pracht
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

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc!
!c OMP and MKL parallelization settings
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc!

subroutine ompmklset(threads)
  use omp_lib
  implicit none
  integer,intent(in) :: threads

  call OMP_Set_Num_Threads(threads)
#ifdef WITH_MKL
  call MKL_Set_Num_Threads(threads)
  call mkl_set_dynamic(0)
#endif
! call openblasset(threads)
end subroutine ompmklset

subroutine openblasset(threads)
  implicit none
  integer,intent(in) :: threads
#ifdef WITH_OPENBLAS
  call openblas_set_num_threads(threads)
#endif
  return
end subroutine openblasset

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc!
!c OMP and MKL parallelization settings (short routine)
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc!

subroutine ompenvset(omp)
  use iomod
  implicit none
  integer,intent(in) :: omp
  integer :: io

  io = setenv('OMP_NUM_THREADS',omp)
  io = setenv('MKL_NUM_THREADS',omp)
  io = setenv('OPENBLAS_NUM_THREADS',omp) 

end subroutine ompenvset

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc!
!c OMP and MKL autoset switchcase routine
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc!

subroutine new_ompautoset(env,modus,maxjobs,parallel_jobs,cores_per_job)
  use omp_lib
  use crest_data
  use crest_parameters,only:wp
  use calc_type,only:jobtype
  implicit none
  type(systemdata),intent(inout) :: env
  character(len=*),intent(in)    :: modus
  integer,intent(in)  :: maxjobs
  integer,intent(out) :: parallel_jobs
  integer,intent(out) :: cores_per_job
  integer :: T,Tdiff
  real(wp) :: Tfrac,Tfloor

  !> The default, all threads allocated to CREST
  T = env%threads
  parallel_jobs = max(1,T)
  cores_per_job = 1
  !> More settings, nested parallelization reset
  call omp_set_max_active_levels(1)

  select case (modus)
  case ('auto','auto_nested')
    !> distribute jobs automatically:
    !> if more cores are available than maxjobs, try to distribute remaining
    !> threads EVENLY for each job
    if (maxjobs > 0.and.T > maxjobs) then
      parallel_jobs = maxjobs
      Tfrac = real(T)/real(maxjobs)
      Tfloor = floor(Tfrac)
      cores_per_job = max(nint(Tfloor),1)
    end if
    !> No nested threads for GFN-FF jobs run through the API ('auto_nested' is the mode of
    !> the parallel loops over optimizations, MDs and singlepoints): the loops inside the
    !> force field are far too short to gain from threads of their own, and the OpenMP
    !> runtime (libgomp) creates the threads of a nested parallel region anew every time,
    !> each with a stack of OMP_STACKSIZE, for about ten regions per energy call. The
    !> spare threads stay idle instead.
    if (index(modus,'_nested') .ne. 0.and.cores_per_job > 1) then
      if (gfnff_jobs()) cores_per_job = 1
    end if
    if (index(modus,'_nested') .ne. 0 .and. cores_per_job > 1) then
      if (env%omp_allow_nested) then
        !> We should never need more than two active nested layers
        call omp_set_max_active_levels(2)
      endif
    else
#ifdef WITH_MKL
      !call mkl_free_buffers()
      call mkl_set_dynamic(0)
#endif
    end if
    call openblasset(1)

  case ('max')
    !> Both intern and environment variable threads to max
    parallel_jobs = T
    cores_per_job = T

  case ('job')
    !> All threads for one calculation that runs on its own - except for GFN-FF through the
    !> API. There the threads do not help (0 to 5% per energy call at 196 to 784 atoms,
    !> slower for small molecules), and with more than one the result depends on thread
    !> timing: OpenMP adds up the threads' parts of the energy and gradient in the order in
    !> which they finish, so the last bits vary from run to run.
    parallel_jobs = T
    cores_per_job = T
    if (gfnff_jobs()) then
      parallel_jobs = 1
      cores_per_job = 1
    end if

  case ('min','serial')
    !> Both intern and environment variable threads to one (like a serial program)
    parallel_jobs = 1
    cores_per_job = 1

  case ('subprocess','la-focus')
    !> CREST itself uses one thread, and but the environment variable is set to max
    !> which is useful when driving a single subprocess/systemcall
    parallel_jobs = 1
    cores_per_job = T 

    !> the setting may also be used for linear-algebra focused runs, in which case 
    !> nested parallelism should be active
    if (env%omp_allow_nested) then
      !> We should never need more than two active nested layers
      call omp_set_max_active_levels(2)
    endif

  end select

  !> apply the calculated settings
  call ompmklset(parallel_jobs)
  call ompenvset(cores_per_job)
#ifdef WITH_OPENBLAS
!  if(modus.ne.'auto'.and.modus.ne.'auto_nested')then
!      call openblasset(cores_per_job)
!  endif
   call openblasset(1)
#endif
contains
  function gfnff_jobs() result(yes)
    !> are all calculations of the current stage GFN-FF calculations?
    logical :: yes
    integer :: i,n
    yes = .false.
    n = 0
    do i = 1,env%calc%ncalculations
      if (env%calc%calcs(i)%refine_lvl /= env%calc%refine_stage) cycle
      if (.not.env%calc%calcs(i)%active) cycle
      if (env%calc%calcs(i)%id /= jobtype%gfnff) return
      n = n+1
    end do
    yes = n > 0
  end function gfnff_jobs
end subroutine new_ompautoset

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc!
!c get omp/mkl automatically from the global variables
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc!

subroutine ompgetauto(threads,omp,maxrun)
  use omp_lib
  use iomod
  implicit none
  integer,intent(inout) :: threads,omp,maxrun
  integer :: nproc
  integer :: r
  character(len=256) :: val

  call getenv('OMP_NUM_THREADS',val)
  read (val,*,iostat=r) nproc
  if (r .ne. 0) then
    nproc = 1
  end if
  threads = nproc
  maxrun = 1
  omp = nproc

end subroutine ompgetauto

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc!
!c print omp/mkl threads that are used at the moment
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc!
subroutine ompprint_intern()
  use omp_lib
  implicit none
  integer :: nproc,TID

!$OMP PARALLEL PRIVATE(TID)
  TID = OMP_GET_THREAD_NUM()
  IF (TID .EQ. 0) THEN
    nproc = OMP_GET_NUM_THREADS()
    write (*,*) '============================='
    write (*,*) ' # threads =',nproc
    write (*,*) '============================='
  END IF
!$OMP END PARALLEL
end subroutine ompprint_intern


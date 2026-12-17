! Copyright (c) 2026, The Neko Authors
! All rights reserved.
!
! Redistribution and use in source and binary forms, with or without
! modification, are permitted provided that the following conditions
! are met:
!
!   * Redistributions of source code must retain the above copyright
!     notice, this list of conditions and the following disclaimer.
!
!   * Redistributions in binary form must reproduce the above
!     copyright notice, this list of conditions and the following
!     disclaimer in the documentation and/or other materials provided
!     with the distribution.
!
!   * Neither the name of the authors nor the names of its
!     contributors may be used to endorse or promote products derived
!     from this software without specific prior written permission.
!
! THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
! "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
! LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
! FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
! COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
! INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
! BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
! LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
! CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
! LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
! ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
! POSSIBILITY OF SUCH DAMAGE.
!
!> Process control
!! @details Operating system settings of the running process, each
!! requested through its own environment variable. The settings are
!! defined in `prctl.c`.
module procctrl
  use, intrinsic :: iso_c_binding
  use utils, only : neko_warning
  use mpi_f08, only : MPI_Allreduce, MPI_IN_PLACE, MPI_INTEGER, MPI_SUM
  use comm, only : pe_rank, pe_size, NEKO_COMM
  use logger, only : neko_log, LOG_SIZE, NEKO_LOG_QUIET
  implicit none
  private

  interface
     !> Interface to a C function applying the settings requested through
     !! the environment.
     subroutine procctrl_init() &
          bind(c, name = 'procctrl_init')
     end subroutine procctrl_init

     !> Interface to a C function returning the number of known settings.
     function procctrl_size() result(n) &
          bind(c, name = 'procctrl_size')
       use, intrinsic :: iso_c_binding
       integer(c_int) :: n
     end function procctrl_size

     !> Interface to a C function to retrieve a setting.
     !! @param i Index of the setting (zero based).
     !! @param env Stores the name of the environment variable requesting
     !! the setting. Should be a `character` of length `len` and `c_char`
     !! kind.
     !! @param descr Stores the description of the setting, same type as
     !! `env`.
     !! @param detail Stores the detail of the outcome on the calling rank,
     !! same type as `env`.
     !! @param len The maximum anticipated length of the retrieved strings.
     function procctrl_get(i, env, descr, detail, len) result(status) &
          bind(c, name = 'procctrl_get')
       use, intrinsic :: iso_c_binding
       integer(c_int), value :: i
       type(c_ptr), value :: env, descr, detail
       integer(c_size_t), value :: len
       integer(c_int) :: status
     end function procctrl_get
  end interface

  !> Outcome of a setting, keep in sync with prctl.c
  integer, public, parameter :: PROCCTRL_UNSET = 0, PROCCTRL_APPLIED = 1, &
       PROCCTRL_UNSUPPORTED = 2, PROCCTRL_FAILED = 3

  public :: procctrl_init, procctrl_report, procctrl_size, procctrl_setting

contains

  !> Log the outcome of the settings requested through the environment
  !! @details The outcome is reduced over all ranks, the detail given is
  !! that of the first rank.
  !! @note Collective, has to be called on all ranks.
  subroutine procctrl_report()
    character(len=2*LOG_SIZE) :: line
    character(len=80) :: env, descr, detail
    integer, allocatable :: counts(:,:)
    integer :: i, n, status, ierr

    ! Number of ranks with each outcome, per setting
    n = procctrl_size()
    allocate(counts(PROCCTRL_APPLIED:PROCCTRL_FAILED, n))
    counts = 0
    do i = 1, n
       status = procctrl_setting(i, env, descr, detail)
       if (status .ge. PROCCTRL_APPLIED .and. status .le. PROCCTRL_FAILED) then
          counts(status, i) = 1
       end if
    end do
    call MPI_Allreduce(MPI_IN_PLACE, counts, size(counts), MPI_INTEGER, &
         MPI_SUM, NEKO_COMM, ierr)

    if (pe_rank .eq. 0) then
       do i = 1, n
          status = procctrl_setting(i, env, descr, detail)

          if (counts(PROCCTRL_APPLIED, i) .gt. 0) then
             line = 'Process   : ' // trim(descr) // ', ' // &
                  trim(ranks_str(counts(PROCCTRL_APPLIED, i)))
             if (status .eq. PROCCTRL_APPLIED .and. &
                  len_trim(detail) .gt. 0) then
                detail = '(rank 0: ' // trim(detail) // ')'
                if (len_trim(line) + 1 + len_trim(detail) .gt. LOG_SIZE) then
                   ! Too long for one line, continue under the description
                   call neko_log%message(trim(line), NEKO_LOG_QUIET)
                   line = repeat(' ', 12) // trim(detail)
                else
                   line = trim(line) // ' ' // trim(detail)
                end if
             end if
             call neko_log%message(trim(line), NEKO_LOG_QUIET)
          end if

          if (counts(PROCCTRL_UNSUPPORTED, i) .eq. pe_size) then
             call neko_warning(trim(env) // ' is not supported on this system')
          else if (counts(PROCCTRL_UNSUPPORTED, i) .gt. 0) then
             call neko_warning(trim(env) // ' is not supported on ' // &
                  trim(ranks_str(counts(PROCCTRL_UNSUPPORTED, i))))
          end if

          if (counts(PROCCTRL_FAILED, i) .eq. pe_size) then
             call neko_warning(trim(env) // ' could not be applied')
          else if (counts(PROCCTRL_FAILED, i) .gt. 0) then
             call neko_warning(trim(env) // ' could not be applied on ' // &
                  trim(ranks_str(counts(PROCCTRL_FAILED, i))))
          end if
       end do
    end if

    deallocate(counts)

  contains

    !> A number of ranks out of all ranks, as "3 of 8 ranks"
    function ranks_str(nranks) result(str)
      integer, intent(in) :: nranks
      character(len=40) :: str

      if (pe_size .eq. 1) then
         write(str, '(i0,a)') nranks, ' of 1 rank'
      else
         write(str, '(i0,a,i0,a)') nranks, ' of ', pe_size, ' ranks'
      end if
    end function ranks_str

  end subroutine procctrl_report

  !> Retrieve the outcome of a setting on the calling rank
  !! @param i Index of the setting, from 1 to `procctrl_size()`.
  !! @param env Stores the name of the environment variable requesting
  !! the setting.
  !! @param descr Stores the description of the setting.
  !! @param detail Stores the detail of the outcome, if any.
  function procctrl_setting(i, env, descr, detail) result(status)
    integer, intent(in) :: i
    character(len=*), intent(inout) :: env
    character(len=*), intent(inout) :: descr
    character(len=*), intent(inout) :: detail
    integer :: status
    character(kind=c_char, len=80), target :: c_env, c_descr, c_detail
    integer(c_size_t), parameter :: c_len = 80

    c_env = C_NULL_CHAR
    c_descr = C_NULL_CHAR
    c_detail = C_NULL_CHAR
    status = procctrl_get(int(i - 1, c_int), c_loc(c_env), &
         c_loc(c_descr), c_loc(c_detail), c_len)

    env = c_env(1:scan(c_env, C_NULL_CHAR) - 1)
    descr = c_descr(1:scan(c_descr, C_NULL_CHAR) - 1)
    detail = c_detail(1:scan(c_detail, C_NULL_CHAR) - 1)
  end function procctrl_setting

end module procctrl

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
  use comm, only : pe_rank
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
     !! @param len The maximum anticipated length of the retrieved strings.
     function procctrl_get(i, env, descr, len) result(status) &
          bind(c, name = 'procctrl_get')
       use, intrinsic :: iso_c_binding
       integer(c_int), value :: i
       type(c_ptr), value :: env, descr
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
  !! @note Reports the outcome on the calling rank, in practice rank 0.
  subroutine procctrl_report()
    character(len=LOG_SIZE) :: log_buf
    character(len=80) :: env, descr
    integer :: i

    do i = 1, procctrl_size()
       select case (procctrl_setting(i, env, descr))
       case (PROCCTRL_APPLIED)
          log_buf = 'Process   : ' // trim(descr) // ' (' // trim(env) // ')'
          call neko_log%message(log_buf, NEKO_LOG_QUIET)
       case (PROCCTRL_UNSUPPORTED)
          if (pe_rank .eq. 0) then
             call neko_warning(trim(env) // ' is not supported on this system')
          end if
       case (PROCCTRL_FAILED)
          if (pe_rank .eq. 0) then
             call neko_warning(trim(env) // ' could not be applied')
          end if
       end select
    end do
  end subroutine procctrl_report

  !> Retrieve the outcome of a setting
  !! @param i Index of the setting, from 1 to `procctrl_size()`.
  !! @param env Stores the name of the environment variable requesting
  !! the setting.
  !! @param descr Stores the description of the setting.
  function procctrl_setting(i, env, descr) result(status)
    integer, intent(in) :: i
    character(len=*), intent(inout) :: env
    character(len=*), intent(inout) :: descr
    integer :: status
    character(kind=c_char, len=80), target :: c_env, c_descr
    integer :: end_pos
    integer(c_size_t), parameter :: c_len = 80

    c_env = C_NULL_CHAR
    c_descr = C_NULL_CHAR
    status = procctrl_get(int(i - 1, c_int), c_loc(c_env), &
         c_loc(c_descr), c_len)

    env = ''
    end_pos = scan(c_env, C_NULL_CHAR)
    if (end_pos .ge. 2) then
       env = c_env(1:end_pos-1)
    end if

    descr = ''
    end_pos = scan(c_descr, C_NULL_CHAR)
    if (end_pos .ge. 2) then
       descr = c_descr(1:end_pos-1)
    end if
  end function procctrl_setting

end module procctrl

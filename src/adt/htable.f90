! Copyright (c) 2019-2026, The Neko Authors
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
!> Implements a hash table ADT
!! @details A hash table storing tuples @a (key, data), with fixed
!! data-type @a key but with arbitrary typed @a data
!! Public types:
!!   htable_i4_t         | hash table keyed by 32-bit ints
!!   htable_i8_t         | hash table keyed by 64-bit ints
!!   htable_r4_t         | hash table keyed by 32-bit real values
!!   htable_r8_t         | hash table keyed by 64-bit real values
!!   htable_pt_t         | hash table keyed by point_t
!!   htable_i4t2_t       | hash table keyed by tuple_i4_t
!!   htable_i4t4_t       | hash table keyed by tuple4_i4_t
!!   htable_cptr_t       | hash table keyed by C pointers
!!   htable_iter_i4_t    | iterator for 32-bit integer hash tables
!!   htable_iter_i8_t    | iterator for 64-bit integer hash tables
!!   htable_iter_r4_t    | iterator for 32-bit real hash tables
!!   htable_iter_r8_t    | iterator for 64-bit real hash tables
!!   htable_iter_pt_t    | iterator for point_t hash tables
!!   htable_iter_i4t2_t  | iterator for tuple_i4_t hash tables
!!   htable_iter_i4t4_t  | iterator for tuple4_i4_t hash tables
!!   htable_iter_cptr_t  | iterator for C pointer hash tables
!!   h_cptr_t            | wrapper for C pointers used as hash keys
module htable
  use num_types, only: sp, dp, i4, i8
  use utils, only: neko_error
  use point, only : point_t
  use tuple, only : tuple_i4_t, tuple4_i4_t
  use math, only : NEKO_M_LN2
  use, intrinsic :: iso_c_binding, only : c_ptr, c_associated
  implicit none
  private

  !
  ! Type wrappers
  !
  type, public :: h_cptr_t
     type(c_ptr) :: ptr
  end type h_cptr_t

  ! Types of entry storage
  integer, parameter :: HT_NONE = 0
  integer, parameter :: HT_I4 = 1, HT_I8 = 2
  integer, parameter :: HT_R4 = 3, HT_R8 = 4
  integer, parameter :: HT_PT = 5, HT_CPTR = 6
  integer, parameter :: HT_I4T2 = 7, HT_I4T4 = 8

  !> Typed, contiguous storage for the keys or the data of a hash table
  !! @details Only the array selected by @a tid is allocated. The storage
  !! is not polymorphic, an entry is accessed without a select type
  !! construct on the table (avoids issues with CCE)
  type :: h_store_t
     integer :: tid = HT_NONE
     integer, allocatable :: v_i4(:)
     integer(kind=i8), allocatable :: v_i8(:)
     real(kind=sp), allocatable :: v_r4(:)
     real(kind=dp), allocatable :: v_r8(:)
     type(point_t), allocatable :: v_pt(:)
     type(tuple_i4_t), allocatable :: v_i4t2(:)
     type(tuple4_i4_t), allocatable :: v_i4t4(:)
     type(h_cptr_t), allocatable :: v_cptr(:)
  end type h_store_t

  !> Base type for a hash table
  !! @details Entries are stored contiguously, in insertion order, in
  !! @a key and @a data. The slot table only holds entry indices.
  type, public, abstract :: htable_t
     integer, private :: size = 0 !< Number of slots (a power of two)
     integer, private :: entries = 0 !< Number of live entries
     integer, private :: n = 0 !< Used part of the entry arrays
     integer, private :: cap = 0 !< Capacity of the entry arrays
     integer, private :: ntomb = 0 !< Number of deleted slots
     integer, private :: max_probe = 0 !< Probe limit for the current size
     !> Slot table, 0 = empty, -1 = deleted, > 0 = entry index
     integer, private, allocatable :: slot(:)
     type(h_store_t), private :: key !< Keys of the entries
     type(h_store_t), private :: data !< Data of the entries
     logical, private, allocatable :: live(:)
   contains
     procedure(htable_hash), pass(this), deferred :: hash
     procedure, public, pass(this) :: clear => htable_clear
     procedure, public, pass(this) :: free => htable_free
     procedure, public, pass(this) :: num_entries => htable_num_entries
     procedure, public, pass(this) :: get_size => htable_size
  end type htable_t

  abstract interface
     pure function htable_hash(this, k, c) result(hash)
       import htable_t
       class(htable_t), intent(in) :: this
       class(*), intent(in) :: k
       integer, value :: c
       integer :: hash
     end function htable_hash
  end interface

  !
  ! Implementations
  !

  !> Integer based hash table
  type, public, extends(htable_t) :: htable_i4_t
   contains
     procedure, pass(this) :: init => htable_i4_init
     procedure, pass(this) :: set => htable_i4_set
     procedure, pass(this) :: get => htable_i4_get
     procedure, pass(this) :: hash => htable_i4_hash
     procedure, pass(this) :: remove => htable_i4_remove
  end type htable_i4_t

  !> Integer*8 based hash table
  type, public, extends(htable_t) :: htable_i8_t
   contains
     procedure, pass(this) :: init => htable_i8_init
     procedure, pass(this) :: set => htable_i8_set
     procedure, pass(this) :: get => htable_i8_get
     procedure, pass(this) :: hash => htable_i8_hash
     procedure, pass(this) :: remove => htable_i8_remove
  end type htable_i8_t

  !> Single precision based hash table
  type, public, extends(htable_t) :: htable_r4_t
   contains
     procedure, pass(this) :: init => htable_r4_init
     procedure, pass(this) :: set => htable_r4_set
     procedure, pass(this) :: get => htable_r4_get
     procedure, pass(this) :: hash => htable_r4_hash
     procedure, pass(this) :: remove => htable_r4_remove
  end type htable_r4_t

  !> Double precision based hash table
  type, public, extends(htable_t) :: htable_r8_t
   contains
     procedure, pass(this) :: init => htable_r8_init
     procedure, pass(this) :: set => htable_r8_set
     procedure, pass(this) :: get => htable_r8_get
     procedure, pass(this) :: hash => htable_r8_hash
     procedure, pass(this) :: remove => htable_r8_remove
  end type htable_r8_t

  !> Point based hash table
  type, public, extends(htable_t) :: htable_pt_t
   contains
     procedure, pass(this) :: init => htable_pt_init
     procedure, pass(this) :: set => htable_pt_set
     procedure, pass(this) :: get => htable_pt_get
     procedure, pass(this) :: hash => htable_pt_hash
     procedure, pass(this) :: remove => htable_pt_remove
  end type htable_pt_t

  !> Integer 2-tuple based hash table
  type, public, extends(htable_t) :: htable_i4t2_t
   contains
     procedure, pass(this) :: init => htable_i4t2_init
     procedure, pass(this) :: set => htable_i4t2_set
     procedure, pass(this) :: get => htable_i4t2_get
     procedure, pass(this) :: hash => htable_i4t2_hash
     procedure, pass(this) :: remove => htable_i4t2_remove
  end type htable_i4t2_t

  !> Integer 4-tuple based hash table
  type, public, extends(htable_t) :: htable_i4t4_t
   contains
     procedure, pass(this) :: init => htable_i4t4_init
     procedure, pass(this) :: set => htable_i4t4_set
     procedure, pass(this) :: get => htable_i4t4_get
     procedure, pass(this) :: hash => htable_i4t4_hash
     procedure, pass(this) :: remove => htable_i4t4_remove
  end type htable_i4t4_t

  !> C pointer based hash table
  type, public, extends(htable_t) :: htable_cptr_t
   contains
     procedure, pass(this) :: init => htable_cptr_init
     procedure, pass(this) :: set => htable_cptr_set
     procedure, pass(this) :: get => htable_cptr_get
     procedure, pass(this) :: hash => htable_cptr_hash
     procedure, pass(this) :: remove => htable_cptr_remove
  end type htable_cptr_t

  !
  ! Iterators
  !

  !> Base type for a hash table iterator
  type, public, abstract :: htable_iter_t
     class(htable_t), pointer :: t
     integer :: n = 0
   contains
     procedure, public, pass(this) :: next => htable_iter_next
     procedure, public, pass(this) :: reset => htable_iter_reset
     procedure, public, pass(this) :: data => htable_iter_data
  end type htable_iter_t

  !> Iterator for an integer based hash table
  type, public, extends(htable_iter_t) :: htable_iter_i4_t
   contains
     procedure, pass(this) :: init => htable_iter_i4_init
     procedure, pass(this) :: value => htable_iter_i4_value
     procedure, pass(this) :: key => htable_iter_i4_key
     final :: htable_iter_i4_free
  end type htable_iter_i4_t

  !> Iterator for an integer*8 based hash table
  type, public, extends(htable_iter_t) :: htable_iter_i8_t
   contains
     procedure, pass(this) :: init => htable_iter_i8_init
     procedure, pass(this) :: value => htable_iter_i8_value
     procedure, pass(this) :: key => htable_iter_i8_key
     final :: htable_iter_i8_free
  end type htable_iter_i8_t

  !> Iterator for a single precision based hash table
  type, public, extends(htable_iter_t) :: htable_iter_r4_t
   contains
     procedure, pass(this) :: init => htable_iter_r4_init
     procedure, pass(this) :: value => htable_iter_r4_value
     procedure, pass(this) :: key => htable_iter_r4_key
     final :: htable_iter_r4_free
  end type htable_iter_r4_t

  !> Iterator for a double precision based hash table
  type, public, extends(htable_iter_t) :: htable_iter_r8_t
   contains
     procedure, pass(this) :: init => htable_iter_r8_init
     procedure, pass(this) :: value => htable_iter_r8_value
     procedure, pass(this) :: key => htable_iter_r8_key
     final :: htable_iter_r8_free
  end type htable_iter_r8_t

  !> Iterator for a point based hash table
  type, public, extends(htable_iter_t) :: htable_iter_pt_t
   contains
     procedure, pass(this) :: init => htable_iter_pt_init
     procedure, pass(this) :: value => htable_iter_pt_value
     procedure, pass(this) :: key => htable_iter_pt_key
     final :: htable_iter_pt_free
  end type htable_iter_pt_t

  !> Iterator for an integer based 2-tuple hash table
  type, public, extends(htable_iter_t) :: htable_iter_i4t2_t
   contains
     procedure, pass(this) :: init => htable_iter_i4t2_init
     procedure, pass(this) :: value => htable_iter_i4t2_value
     procedure, pass(this) :: key => htable_iter_i4t2_key
     final :: htable_iter_i4t2_free
  end type htable_iter_i4t2_t

  !> Iterator for an integer based 4-tuple hash table
  type, public, extends(htable_iter_t) :: htable_iter_i4t4_t
   contains
     procedure, pass(this) :: init => htable_iter_i4t4_init
     procedure, pass(this) :: value => htable_iter_i4t4_value
     procedure, pass(this) :: key => htable_iter_i4t4_key
     final :: htable_iter_i4t4_free
  end type htable_iter_i4t4_t

  !> Iterator for a C pointer based hash table
  type, public, extends(htable_iter_t) :: htable_iter_cptr_t
   contains
     procedure, pass(this) :: init => htable_iter_cptr_init
     procedure, pass(this) :: value => htable_iter_cptr_value
     procedure, pass(this) :: key => htable_iter_cptr_key
     final :: htable_iter_cptr_free
  end type htable_iter_cptr_t

contains

  !> Initialize a hash table of type @a data
  subroutine htable_init(this, size, key, data)
    class(htable_t), intent(inout) :: this
    integer, value :: size !< Initial size of the table
    class(*), target, intent(in) :: key !< Type of key
    class(*), target, intent(in), optional :: data !< Type of data
    class(*), pointer :: data_ptr

    call htable_free(this)

    if (size .lt. 4) then
       size = 4
    end if

    size = ishft(1, ceiling(log(dble(size)) / NEKO_M_LN2))

    data_ptr => key
    if (present(data)) then
       data_ptr => data
    end if

    this%size = size
    this%max_probe = int(log(1.0/size)/log(0.6))
    this%cap = max(size / 4, 4)

    allocate(this%slot(0:size - 1))
    this%slot = 0
    call h_store_init(this%key, this%cap, key)
    call h_store_init(this%data, this%cap, data_ptr)
    allocate(this%live(this%cap))

  end subroutine htable_init

  !> Destroy a hash table
  subroutine htable_free(this)
    class(htable_t), intent(inout) :: this

    if (allocated(this%slot)) deallocate(this%slot)
    call h_store_free(this%key)
    call h_store_free(this%data)
    if (allocated(this%live)) deallocate(this%live)

    this%size = 0
    this%entries = 0
    this%n = 0
    this%cap = 0
    this%ntomb = 0
    this%max_probe = 0

  end subroutine htable_free

  !> Clear all entries in a hash table
  subroutine htable_clear(this)
    class(htable_t), intent(inout) :: this

    if (allocated(this%slot)) then
       this%slot = 0
       this%entries = 0
       this%n = 0
       this%ntomb = 0
    else
       call neko_error("Hash table not allocated")
    end if

  end subroutine htable_clear

  !> Return number of entries in the table
  pure function htable_num_entries(this) result(entries)
    class(htable_t), intent(in) :: this
    integer :: entries
    entries = this%entries
  end function htable_num_entries

  !> Return total size of htable
  pure function htable_size(this) result(size)
    class(htable_t), intent(in) :: this
    integer :: size
    size = this%size
  end function htable_size

  !> Insert tuple @a (key, value) into the hash table
  subroutine htable_set(this, key, data)
    class(htable_t), intent(inout) :: this
    class(*), intent(inout) :: key !< Table key
    class(*), intent(inout) :: data !< Data associated with @a key
    integer :: idx, c, h, mask, free_idx, d

    ! A table that has not been initialised is created on first use
    if (this%size .le. 0) call htable_init(this, 4, key, data)

    ! Make room for one more entry before probing, since making room
    ! can renumber the entries
    if (this%n .eq. this%cap) then
       if (this%entries .le. this%n / 2) then
          call htable_rebuild(this, this%size)
       else
          call htable_grow(this)
       end if
    end if

    do
       h = this%hash(key, 0)
       if (h .lt. 0) then
          call neko_error("Invalid hash generated")
       end if
       mask = this%size - 1
       free_idx = -1

       do c = 0, this%max_probe
          idx = iand(h + c * c, mask)
          d = this%slot(idx)
          if (d .gt. 0) then
             if (htable_eq_key(this, d, key)) then
                call htable_set_data(this, d, data)
                return
             end if
          else
             if (free_idx .lt. 0) free_idx = idx
             ! A slot that never held an entry terminates the probe sequence
             if (d .eq. 0) exit
          end if
       end do

       if (free_idx .ge. 0) exit

       ! Probe sequence exhausted, grow the slot table and retry
       call htable_rebuild(this, 2 * this%size)
    end do

    if (this%slot(free_idx) .lt. 0) this%ntomb = this%ntomb - 1
    d = this%n + 1
    call htable_set_key(this, d, key)
    call htable_set_data(this, d, data)
    this%live(d) = .true.
    this%slot(free_idx) = d
    this%n = d
    this%entries = this%entries + 1

  end subroutine htable_set

  !> Retrieve data associated with @a key into the hash table
  function htable_get(this, key, data) result(rcode)
    class(htable_t), intent(inout) :: this
    class(*), intent(inout) :: key !< Key to retrieve
    class(*), intent(inout) :: data !< Retrieved data
    integer :: rcode
    integer :: idx, c, h, mask, d

    ! There is nothing to find in a table that has not been initialised
    rcode = 1
    if (this%size .le. 0) return

    h = this%hash(key, 0)
    if (h .lt. 0) then
       call neko_error("Invalid hash generated")
    end if
    mask = this%size - 1

    do c = 0, this%max_probe
       idx = iand(h + c * c, mask)
       d = this%slot(idx)
       if (d .gt. 0) then
          if (htable_eq_key(this, d, key)) then
             call htable_get_data(this, d, data)
             rcode = 0
             return
          end if
       else if (d .eq. 0) then
          exit
       end if
    end do
    rcode = 1
  end function htable_get

  !> Remove a @a key from the hash table
  subroutine htable_remove(this, key)
    class(htable_t), intent(inout) :: this
    class(*), intent(inout) :: key !< Key to remove
    integer :: idx, c, h, mask, d

    if (this%size .le. 0) return

    h = this%hash(key, 0)
    if (h .lt. 0) then
       call neko_error("Invalid hash generated")
    end if
    mask = this%size - 1

    do c = 0, this%max_probe
       idx = iand(h + c * c, mask)
       d = this%slot(idx)
       if (d .gt. 0) then
          if (htable_eq_key(this, d, key)) then
             this%slot(idx) = -1
             this%ntomb = this%ntomb + 1
             this%live(d) = .false.
             this%entries = this%entries - 1
             if (d .eq. this%n) this%n = this%n - 1
             ! Too many deleted slots make unsuccessful lookups slow
             if (this%ntomb .gt. this%size / 4) then
                call htable_rebuild(this, this%size)
             end if
             return
          end if
       else if (d .eq. 0) then
          return
       end if
    end do
  end subroutine htable_remove

  !> Rebuild the slot table with (at least) @a size slots, squeezing
  !! out removed entries. Entries keep their insertion order.
  subroutine htable_rebuild(this, size)
    class(htable_t), intent(inout) :: this
    integer, value :: size
    integer :: i, j, c, h, idx, mask
    logical :: placed
    character(len=160) :: msg

    if (this%entries .lt. this%n) then
       j = 0
       do i = 1, this%n
          if (this%live(i)) then
             j = j + 1
             if (j .ne. i) call htable_copy_entry(this, i, j)
          end if
       end do
       this%n = j
       this%live(1:j) = .true.
    end if

    rebuild: do
       if (size .le. 0) then
          write(msg, '(a,6(a,i0),a)') 'Hash table too large', &
               ' (size=', this%size, ' new=', size, &
               ' entries=', this%entries, ' n=', this%n, &
               ' cap=', this%cap, ' max_probe=', this%max_probe, ')'
          call neko_error(trim(msg))
       end if
       if (size .ne. this%size) then
          deallocate(this%slot)
          allocate(this%slot(0:size - 1))
          this%size = size
          this%max_probe = int(log(1.0/size)/log(0.6))
       end if
       this%slot = 0
       this%ntomb = 0
       mask = size - 1

       do i = 1, this%n
          h = htable_hash_entry(this, i)
          placed = .false.
          do c = 0, this%max_probe
             idx = iand(h + c * c, mask)
             if (this%slot(idx) .eq. 0) then
                this%slot(idx) = i
                placed = .true.
                exit
             end if
          end do
          if (.not. placed) then
             size = 2 * size
             cycle rebuild
          end if
       end do
       exit rebuild
    end do rebuild

  end subroutine htable_rebuild

  !> Double the capacity of the entry arrays
  subroutine htable_grow(this)
    class(htable_t), intent(inout) :: this
    logical, allocatable :: tmp_live(:)
    character(len=160) :: msg
    integer :: cap

    ! Checked before doubling, an overflowed capacity is not guaranteed
    ! to be detectable afterwards
    if (this%cap .gt. huge(this%cap) - this%cap) then
       write(msg, '(a,4(a,i0),a)') 'Hash table too large', &
            ' (size=', this%size, ' entries=', this%entries, &
            ' n=', this%n, ' cap=', this%cap, ')'
       call neko_error(trim(msg))
    end if
    cap = 2 * this%cap

    call h_store_grow(this%key, this%n, cap)
    call h_store_grow(this%data, this%n, cap)

    allocate(tmp_live(cap))
    tmp_live(1:this%n) = this%live(1:this%n)
    call move_alloc(tmp_live, this%live)

    this%cap = cap

  end subroutine htable_grow

  !> Allocate storage for @a cap entries of the type of @a mold
  subroutine h_store_init(s, cap, mold)
    type(h_store_t), intent(inout) :: s
    integer, intent(in) :: cap
    class(*), intent(in) :: mold

    call h_store_free(s)

    select type (mold)
    type is (integer)
       s%tid = HT_I4
       allocate(s%v_i4(cap))
    type is (integer(i8))
       s%tid = HT_I8
       allocate(s%v_i8(cap))
    type is (real(sp))
       s%tid = HT_R4
       allocate(s%v_r4(cap))
    type is (double precision)
       s%tid = HT_R8
       allocate(s%v_r8(cap))
    type is (point_t)
       s%tid = HT_PT
       allocate(s%v_pt(cap))
    type is (tuple_i4_t)
       s%tid = HT_I4T2
       allocate(s%v_i4t2(cap))
    type is (tuple4_i4_t)
       s%tid = HT_I4T4
       allocate(s%v_i4t4(cap))
    type is (h_cptr_t)
       s%tid = HT_CPTR
       allocate(s%v_cptr(cap))
    class default
       call neko_error('Invalid htable type (init)')
    end select

  end subroutine h_store_init

  !> Deallocate entry storage
  subroutine h_store_free(s)
    type(h_store_t), intent(inout) :: s

    if (allocated(s%v_i4)) deallocate(s%v_i4)
    if (allocated(s%v_i8)) deallocate(s%v_i8)
    if (allocated(s%v_r4)) deallocate(s%v_r4)
    if (allocated(s%v_r8)) deallocate(s%v_r8)
    if (allocated(s%v_pt)) deallocate(s%v_pt)
    if (allocated(s%v_i4t2)) deallocate(s%v_i4t2)
    if (allocated(s%v_i4t4)) deallocate(s%v_i4t4)
    if (allocated(s%v_cptr)) deallocate(s%v_cptr)
    s%tid = HT_NONE

  end subroutine h_store_free

  !> Grow entry storage to hold @a cap entries, keeping the first @a n
  subroutine h_store_grow(s, n, cap)
    type(h_store_t), intent(inout) :: s
    integer, intent(in) :: n, cap
    integer, allocatable :: t_i4(:)
    integer(kind=i8), allocatable :: t_i8(:)
    real(kind=sp), allocatable :: t_r4(:)
    real(kind=dp), allocatable :: t_r8(:)
    type(point_t), allocatable :: t_pt(:)
    type(tuple_i4_t), allocatable :: t_i4t2(:)
    type(tuple4_i4_t), allocatable :: t_i4t4(:)
    type(h_cptr_t), allocatable :: t_cptr(:)
    integer :: i

    if (cap .lt. n) call neko_error('Invalid htable capacity (grow)')

    select case (s%tid)
    case (HT_I4)
       allocate(t_i4(cap))
       do i = 1, n
          t_i4(i) = s%v_i4(i)
       end do
       call move_alloc(t_i4, s%v_i4)
    case (HT_I8)
       allocate(t_i8(cap))
       do i = 1, n
          t_i8(i) = s%v_i8(i)
       end do
       call move_alloc(t_i8, s%v_i8)
    case (HT_R4)
       allocate(t_r4(cap))
       do i = 1, n
          t_r4(i) = s%v_r4(i)
       end do
       call move_alloc(t_r4, s%v_r4)
    case (HT_R8)
       allocate(t_r8(cap))
       do i = 1, n
          t_r8(i) = s%v_r8(i)
       end do
       call move_alloc(t_r8, s%v_r8)
    case (HT_PT)
       allocate(t_pt(cap))
       do i = 1, n
          t_pt(i) = s%v_pt(i)
       end do
       call move_alloc(t_pt, s%v_pt)
    case (HT_I4T2)
       allocate(t_i4t2(cap))
       do i = 1, n
          t_i4t2(i) = s%v_i4t2(i)
       end do
       call move_alloc(t_i4t2, s%v_i4t2)
    case (HT_I4T4)
       allocate(t_i4t4(cap))
       do i = 1, n
          t_i4t4(i) = s%v_i4t4(i)
       end do
       call move_alloc(t_i4t4, s%v_i4t4)
    case (HT_CPTR)
       allocate(t_cptr(cap))
       do i = 1, n
          t_cptr(i) = s%v_cptr(i)
       end do
       call move_alloc(t_cptr, s%v_cptr)
    case default
       call neko_error('Invalid htable type (grow)')
    end select

  end subroutine h_store_grow

  !> Copy the entry at @a from to position @a to
  subroutine h_store_copy(s, from, to)
    type(h_store_t), intent(inout) :: s
    integer, intent(in) :: from, to

    select case (s%tid)
    case (HT_I4)
       s%v_i4(to) = s%v_i4(from)
    case (HT_I8)
       s%v_i8(to) = s%v_i8(from)
    case (HT_R4)
       s%v_r4(to) = s%v_r4(from)
    case (HT_R8)
       s%v_r8(to) = s%v_r8(from)
    case (HT_PT)
       s%v_pt(to) = s%v_pt(from)
    case (HT_I4T2)
       s%v_i4t2(to) = s%v_i4t2(from)
    case (HT_I4T4)
       s%v_i4t4(to) = s%v_i4t4(from)
    case (HT_CPTR)
       s%v_cptr(to) = s%v_cptr(from)
    case default
       call neko_error('Invalid htable type (copy)')
    end select

  end subroutine h_store_copy

  !> Store @a val at position @a idx
  !! @details A value of another type than the storage is not stored.
  subroutine h_store_set(s, idx, val)
    type(h_store_t), intent(inout) :: s
    integer, intent(in) :: idx
    class(*), intent(in) :: val

    select type (val)
    type is (integer)
       if (s%tid .eq. HT_I4) s%v_i4(idx) = val
    type is (integer(i8))
       if (s%tid .eq. HT_I8) s%v_i8(idx) = val
    type is (real(sp))
       if (s%tid .eq. HT_R4) s%v_r4(idx) = val
    type is (double precision)
       if (s%tid .eq. HT_R8) s%v_r8(idx) = val
    type is (point_t)
       if (s%tid .eq. HT_PT) s%v_pt(idx) = val
    type is (tuple_i4_t)
       if (s%tid .eq. HT_I4T2) s%v_i4t2(idx) = val
    type is (tuple4_i4_t)
       if (s%tid .eq. HT_I4T4) s%v_i4t4(idx) = val
    type is (h_cptr_t)
       if (s%tid .eq. HT_CPTR) s%v_cptr(idx) = val
    class default
       call neko_error('Invalid htable type (set)')
    end select

  end subroutine h_store_set

  !> Retrieve the value at position @a idx in @a val
  !! @details A value of another type than the storage is left untouched.
  subroutine h_store_get(s, idx, val)
    type(h_store_t), intent(in) :: s
    integer, intent(in) :: idx
    class(*), intent(inout) :: val

    select type (val)
    type is (integer)
       if (s%tid .eq. HT_I4) val = s%v_i4(idx)
    type is (integer(i8))
       if (s%tid .eq. HT_I8) val = s%v_i8(idx)
    type is (real(sp))
       if (s%tid .eq. HT_R4) val = s%v_r4(idx)
    type is (double precision)
       if (s%tid .eq. HT_R8) val = s%v_r8(idx)
    type is (point_t)
       if (s%tid .eq. HT_PT) val = s%v_pt(idx)
    type is (tuple_i4_t)
       if (s%tid .eq. HT_I4T2) val = s%v_i4t2(idx)
    type is (tuple4_i4_t)
       if (s%tid .eq. HT_I4T4) val = s%v_i4t4(idx)
    type is (h_cptr_t)
       if (s%tid .eq. HT_CPTR) val = s%v_cptr(idx)
    class default
       call neko_error('Invalid htable type (get)')
    end select

  end subroutine h_store_get

  !> Copy entry @a from to position @a to
  subroutine htable_copy_entry(this, from, to)
    class(htable_t), intent(inout) :: this
    integer, intent(in) :: from, to

    call h_store_copy(this%key, from, to)
    call h_store_copy(this%data, from, to)

  end subroutine htable_copy_entry

  !> Hash of the key of entry @a idx
  function htable_hash_entry(this, idx) result(h)
    class(htable_t), intent(in) :: this
    integer, intent(in) :: idx
    integer :: h

    h = -1
    select case (this%key%tid)
    case (HT_I4)
       h = this%hash(this%key%v_i4(idx), 0)
    case (HT_I8)
       h = this%hash(this%key%v_i8(idx), 0)
    case (HT_R4)
       h = this%hash(this%key%v_r4(idx), 0)
    case (HT_R8)
       h = this%hash(this%key%v_r8(idx), 0)
    case (HT_PT)
       h = this%hash(this%key%v_pt(idx), 0)
    case (HT_I4T2)
       h = this%hash(this%key%v_i4t2(idx), 0)
    case (HT_I4T4)
       h = this%hash(this%key%v_i4t4(idx), 0)
    case (HT_CPTR)
       h = this%hash(this%key%v_cptr(idx), 0)
    end select
    if (h .lt. 0) call neko_error("Invalid hash generated")
  end function htable_hash_entry

  !> Set data at @a idx to @a value
  subroutine htable_set_data(this, idx, data)
    class(htable_t), intent(inout) :: this
    integer, intent(in) :: idx !< Entry index
    class(*), intent(in) :: data !< Data to set at @a idx

    call h_store_set(this%data, idx, data)

  end subroutine htable_set_data

  !> Return data at @a idx in @a value
  subroutine htable_get_data(this, idx, data)
    class(htable_t), intent(in) :: this
    integer, intent(in) :: idx !< Entry index
    class(*), intent(inout) :: data !< Data to retrieve

    call h_store_get(this%data, idx, data)

  end subroutine htable_get_data

  !> Compare key at @a idx to @a key
  pure function htable_eq_key(this, idx, key) result(res)
    class(htable_t), intent(in) :: this
    integer, intent(in) :: idx !< Entry index
    class(*), intent(in) :: key !< Key to compare against the key at @a idx
    logical :: res

    ! The type of the key always matches the key storage of the table
    res = .true.
    select type (key)
    type is (integer)
       res = (this%key%v_i4(idx) .eq. key)
    type is (integer(i8))
       res = (this%key%v_i8(idx) .eq. key)
    type is (real(sp))
       res = abs(this%key%v_r4(idx) - key) .lt. epsilon(1.0_sp)
    type is (double precision)
       res = abs(this%key%v_r8(idx) - key) .lt. epsilon(1.0_dp)
    type is (point_t)
       res = (this%key%v_pt(idx) .eq. key)
    type is (tuple_i4_t)
       res = (key .eq. this%key%v_i4t2(idx))
    type is (tuple4_i4_t)
       res = (key .eq. this%key%v_i4t4(idx))
    type is (h_cptr_t)
       res = c_associated(this%key%v_cptr(idx)%ptr, key%ptr)
    end select
  end function htable_eq_key

  !> Set key at @a idx to @a key
  subroutine htable_set_key(this, idx, key)
    class(htable_t), intent(inout) :: this
    integer, intent(in) :: idx !< Entry index
    class(*), intent(in) :: key !< Key to set at @a idx

    call h_store_set(this%key, idx, key)

  end subroutine htable_set_key

  !> Advance the iterator to the next valid table entry
  function htable_iter_next(this) result(valid)
    class(htable_iter_t), intent(inout) :: this
    logical :: valid

    do
       this%n = this%n + 1
       if (this%n .gt. this%t%n) then
          this%n = 0
          valid = .false.
          return
       end if
       if (this%t%live(this%n)) then
          valid = .true.
          return
       end if
    end do

  end function htable_iter_next

  !> Reset an iterator
  subroutine htable_iter_reset(this)
    class(htable_iter_t), intent(inout) :: this
    this%n = 0
  end subroutine htable_iter_reset

  !> Return the data at the current iterator position
  !! @attention this will make a deep copy of the data...
  subroutine htable_iter_data(this, data)
    class(htable_iter_t), intent(inout) :: this
    class(*), intent(inout) :: data !< Data to retrieve

    call htable_get_data(this%t, this%n, data)

  end subroutine htable_iter_data

  !
  ! Integer based implementation
  !
  !> Initialize an integer based hash table
  subroutine htable_i4_init(this, size, data)
    class(htable_i4_t), intent(inout) :: this
    integer, value :: size !< Initial size of the table
    class(*), intent(inout), optional :: data !< Data to associate with @a key
    integer :: key

    if (present(data)) then
       call htable_init(this, size, key, data)
    else
       call htable_init(this, size, key)
    end if

  end subroutine htable_i4_init

  !> Insert an integer into the hash table
  subroutine htable_i4_set(this, key, data)
    class(htable_i4_t), intent(inout) :: this
    integer, intent(inout) :: key !< Table key
    class(*), intent(inout) :: data !< Data associated with @a key

    call htable_set(this, key, data)

  end subroutine htable_i4_set

  !> Retrive an integer with key @a key from the hash table
  function htable_i4_get(this, key, data) result(rcode)
    class(htable_i4_t), intent(inout) :: this
    integer, intent(inout) :: key !< Key to retrieve
    class(*), intent(inout) :: data !< Retrieved data
    integer :: rcode

    rcode = htable_get(this, key, data)

  end function htable_i4_get

  !> Hash function for an integer based hash table
  pure function htable_i4_hash(this, k, c) result(hash)
    class(htable_i4_t), intent(in) :: this
    class(*), intent(in) :: k
    integer, value :: c
    integer :: hash
    integer(kind=i8) :: tmp
    integer(kind=i8), parameter :: M1 = int(Z'7ed55d15', i8)
    integer(kind=i8), parameter :: M2 = int(Z'c761c23c', i8)
    integer(kind=i8), parameter :: M3 = int(Z'165667b1', i8)
    integer(kind=i8), parameter :: M4 = int(Z'd3a2646c', i8)
    integer(kind=i8), parameter :: M5 = int(Z'fd7046c5', i8)
    integer(kind=i8), parameter :: M6 = int(Z'b55a4f09', i8)

    select type(k)
    type is (integer)
       tmp = (k + M1) + ishft(k, 12)
       tmp = ieor(ieor(tmp, M2), ishft(tmp, -19))
       tmp = (tmp + M3) + ishft(tmp, 5)
       tmp = ieor((tmp + M4), ishft(tmp, 9))
       tmp = (tmp + M5) + ishft(tmp, 3)
       tmp = ieor(ieor(tmp, M6), ishft(tmp, -16))
       hash = int(iand(tmp + int(c, i8), int(this%size - 1, i8)), i4)
    class default
       hash = -1
    end select
  end function htable_i4_hash

  !> Remove an integer with key @a key from the hash table
  subroutine htable_i4_remove(this, key)
    class(htable_i4_t), intent(inout) :: this
    integer, intent(inout) :: key !< Table key

    call htable_remove(this, key)

  end subroutine htable_i4_remove

  !> Initialize an integer based hash table iterator
  subroutine htable_iter_i4_init(this, t)
    class(htable_iter_i4_t), intent(inout) :: this
    type(htable_i4_t), target, intent(inout) :: t

    this%t => t
    this%n = 0

  end subroutine htable_iter_i4_init

  !> Destroy an integer based hash table iterator
  subroutine htable_iter_i4_free(this)
    type(htable_iter_i4_t), intent(inout) :: this
    nullify(this%t)
    this%n = 0
  end subroutine htable_iter_i4_free

  !> Return the current value of the integer based hash table iterator
  function htable_iter_i4_value(this) result(value)
    class(htable_iter_i4_t), target, intent(inout) :: this
    integer, pointer :: value

    value => null()
    if (this%t%data%tid .eq. HT_I4) then
       value => this%t%data%v_i4(this%n)
    else
       call neko_error('Key and data of different kind (i4)')
    end if

  end function htable_iter_i4_value

  !> Return the current key of the integer based hash table iterator
  function htable_iter_i4_key(this) result(key)
    class(htable_iter_i4_t), target, intent(inout) :: this
    integer, pointer :: key

    key => null()
    if (this%t%key%tid .eq. HT_I4) then
       key => this%t%key%v_i4(this%n)
    else
       call neko_error('Invalid key (i4)')
    end if

  end function htable_iter_i4_key

  !
  ! Integer*8 based implementation
  !
  !> Initialize an integer*8 based hash table
  subroutine htable_i8_init(this, size, data)
    class(htable_i8_t), intent(inout) :: this
    integer, value :: size !< Initial size of the table
    class(*), intent(inout), optional :: data !< Data to associate with @a key
    integer(kind=i8) :: key

    if (present(data)) then
       call htable_init(this, size, key, data)
    else
       call htable_init(this, size, key)
    end if

  end subroutine htable_i8_init

  !> Insert an integer*8 into the hash table
  subroutine htable_i8_set(this, key, data)
    class(htable_i8_t), intent(inout) :: this
    integer(kind=i8), intent(inout) :: key !< Table key
    class(*), intent(inout) :: data !< Data associated with @a key

    call htable_set(this, key, data)

  end subroutine htable_i8_set

  !> Retrive an integer*8 with key @a key from the hash table
  function htable_i8_get(this, key, data) result(rcode)
    class(htable_i8_t), intent(inout) :: this
    integer(kind=i8), intent(inout) :: key !< Key to retrieve
    class(*), intent(inout) :: data !< Retrieved data
    integer :: rcode

    rcode = htable_get(this, key, data)

  end function htable_i8_get

  !> Hash function for an integer*8 based hash table
  pure function htable_i8_hash(this, k, c) result(hash)
    class(htable_i8_t), intent(in) :: this
    class(*), intent(in) :: k
    integer, value :: c
    integer :: hash
    integer(kind=i8) :: tmp
    integer(kind=i8), parameter :: M1 = int(Z'7ed55d15', i8)
    integer(kind=i8), parameter :: M2 = int(Z'c761c23c', i8)
    integer(kind=i8), parameter :: M3 = int(Z'165667b1', i8)
    integer(kind=i8), parameter :: M4 = int(Z'd3a2646c', i8)
    integer(kind=i8), parameter :: M5 = int(Z'fd7046c5', i8)
    integer(kind=i8), parameter :: M6 = int(Z'b55a4f09', i8)

    select type(k)
    type is (integer(i8))
       hash = int(iand((k * 2654435761_i8) + int(c, i8), &
            int(this%size - 1, i8)), i4)
    class default
       hash = -1
    end select
  end function htable_i8_hash

  !> Remove an integer*8 with key @a key from the hash table
  subroutine htable_i8_remove(this, key)
    class(htable_i8_t), intent(inout) :: this
    integer(kind=i8), intent(inout) :: key !< Table key

    call htable_remove(this, key)

  end subroutine htable_i8_remove

  !> Initialize an integer*8 based hash table iterator
  subroutine htable_iter_i8_init(this, t)
    class(htable_iter_i8_t), intent(inout) :: this
    type(htable_i8_t), target, intent(inout) :: t

    this%t => t
    this%n = 0

  end subroutine htable_iter_i8_init

  !> Destroy an integer*8 based hash table iterator
  subroutine htable_iter_i8_free(this)
    type(htable_iter_i8_t), intent(inout) :: this
    nullify(this%t)
    this%n = 0
  end subroutine htable_iter_i8_free

  !> Return the current value of the integer*8 based hash table iterator
  function htable_iter_i8_value(this) result(value)
    class(htable_iter_i8_t), target, intent(inout) :: this
    integer(kind=i8), pointer :: value

    value => null()
    if (this%t%data%tid .eq. HT_I8) then
       value => this%t%data%v_i8(this%n)
    else
       call neko_error('Key and data of different kind (i8)')
    end if

  end function htable_iter_i8_value

  !> Return the current key of the integer*8 based hash table iterator
  function htable_iter_i8_key(this) result(key)
    class(htable_iter_i8_t), target, intent(inout) :: this
    integer(kind=i8), pointer :: key

    ! We should not need this extra select block, and it works great
    ! without it for GNU, Intel and NEC, but breaks horribly on Cray
    ! (>11.0.x) when using high opt. levels.
    select type(hti => this)
    type is(htable_iter_i8_t)
       key => null()
       if (hti%t%key%tid .eq. HT_I8) then
          key => hti%t%key%v_i8(hti%n)
       else
          call neko_error('Invalid key (i8)')
       end if
    class default
       call neko_error('Corrupt htable iter. (i8)')
    end select

  end function htable_iter_i8_key


  !
  ! Single precision based implementation
  !
  !> Initialize a single precision based hash table
  subroutine htable_r4_init(this, size, data)
    class(htable_r4_t), intent(inout) :: this
    integer, value :: size !< Initial size of the table
    class(*), intent(inout), optional :: data !< Data to associate with @a key
    real(kind=sp) :: key

    if (present(data)) then
       call htable_init(this, size, key, data)
    else
       call htable_init(this, size, key)
    end if

  end subroutine htable_r4_init

  !> Insert a single precision @a key (with @a data) into the hash table
  subroutine htable_r4_set(this, key, data)
    class(htable_r4_t), intent(inout) :: this
    real(kind=sp), intent(inout) :: key !< Table key
    class(*), intent(inout) :: data !< Data associated with @a key

    call htable_set(this, key, data)

  end subroutine htable_r4_set

  !> Retrive a single precision float with key @a key from the hash table
  function htable_r4_get(this, key, data) result(rcode)
    class(htable_r4_t), intent(inout) :: this
    real(kind=sp), intent(inout) :: key !< Key to retrieve
    class(*), intent(inout) :: data !< Retrieved data
    integer :: rcode

    rcode = htable_get(this, key, data)

  end function htable_r4_get

  !> Hash function for a single precision based hash table
  pure function htable_r4_hash(this, k, c) result(hash)
    class(htable_r4_t), intent(in) :: this
    class(*), intent(in) :: k
    integer, value :: c
    integer :: hash
    integer(kind=i4) :: bits
    integer(kind=i8) :: tmp
    select type(k)
    type is (real(sp))
       ! Zero extended bit pattern of the key, mixed as for an r8 key
       bits = transfer(k, bits)
       tmp = iand(int(bits, i8), int(Z'ffffffff', i8))
       tmp = tmp * 2685821657736338717_i8
       tmp = ieor(tmp, ishft(tmp, -32))
       hash = int(iand(tmp + int(c, i8), int(this%size - 1, i8)), i4)
    class default
       hash = -1
    end select
  end function htable_r4_hash

  !> Remove a single precision key @a key from the hash table
  subroutine htable_r4_remove(this, key)
    class(htable_r4_t), intent(inout) :: this
    real(kind=sp), intent(inout) :: key !< Table key

    call htable_remove(this, key)

  end subroutine htable_r4_remove


  !> Initialize a single precision based hash table iterator
  subroutine htable_iter_r4_init(this, t)
    class(htable_iter_r4_t), intent(inout) :: this
    type(htable_r4_t), target, intent(inout) :: t

    this%t => t
    this%n = 0

  end subroutine htable_iter_r4_init

  !> Destroy a single precision based hash table iterator
  subroutine htable_iter_r4_free(this)
    type(htable_iter_r4_t), intent(inout) :: this
    nullify(this%t)
    this%n = 0
  end subroutine htable_iter_r4_free

  !> Return the current value of the single precision based hash table iterator
  function htable_iter_r4_value(this) result(value)
    class(htable_iter_r4_t), target, intent(inout) :: this
    real(kind=sp), pointer :: value

    value => null()
    if (this%t%data%tid .eq. HT_R4) then
       value => this%t%data%v_r4(this%n)
    else
       call neko_error('Key and data of different kind (r4)')
    end if

  end function htable_iter_r4_value

  !> Return the current key of the single precision based hash table iterator
  function htable_iter_r4_key(this) result(key)
    class(htable_iter_r4_t), target, intent(inout) :: this
    real(kind=sp), pointer :: key

    key => null()
    if (this%t%key%tid .eq. HT_R4) then
       key => this%t%key%v_r4(this%n)
    else
       call neko_error('Invalid key (r4)')
    end if

  end function htable_iter_r4_key

  !
  ! Double precision based implementation
  !
  !> Initialize a double precision based hash table
  subroutine htable_r8_init(this, size, data)
    class(htable_r8_t), intent(inout) :: this
    integer, value :: size !< Initial size of the table
    class(*), intent(inout), optional :: data !< Data to associate with @a key
    real(kind=dp) :: key

    if (present(data)) then
       call htable_init(this, size, key, data)
    else
       call htable_init(this, size, key)
    end if

  end subroutine htable_r8_init

  !> Insert a double precision @a key (with @a data) into the hash table
  subroutine htable_r8_set(this, key, data)
    class(htable_r8_t), intent(inout) :: this
    real(kind=dp), intent(inout) :: key !< Table key
    class(*), intent(inout) :: data !< Data associated with @a key

    call htable_set(this, key, data)

  end subroutine htable_r8_set

  !> Retrive a double precision float with key @a key from the hash table
  function htable_r8_get(this, key, data) result(rcode)
    class(htable_r8_t), intent(inout) :: this
    real(kind=dp), intent(inout) :: key !< Key to retrieve
    class(*), intent(inout) :: data !< Retrieved data
    integer :: rcode

    rcode = htable_get(this, key, data)

  end function htable_r8_get

  !> Hash function for a double precision based hash table
  pure function htable_r8_hash(this, k, c) result(hash)
    class(htable_r8_t), intent(in) :: this
    class(*), intent(in) :: k
    integer, value :: c
    integer :: hash
    integer(kind=i8) :: tmp
    select type(k)
    type is (double precision)
       tmp = transfer(k, tmp)
       tmp = ieor(tmp, ishft(tmp, -32))
       tmp = tmp * 2685821657736338717_i8
       tmp = ieor(tmp, ishft(tmp, -32))
       hash = int(iand(tmp + int(c, i8), int(this%size - 1, i8)), i4)
    class default
       hash = -1
    end select
  end function htable_r8_hash

  !> Remove a double precision key @a key from the hash table
  subroutine htable_r8_remove(this, key)
    class(htable_r8_t), intent(inout) :: this
    real(kind=dp), intent(inout) :: key !< Table key

    call htable_remove(this, key)

  end subroutine htable_r8_remove


  !> Initialize a double precision based hash table iterator
  subroutine htable_iter_r8_init(this, t)
    class(htable_iter_r8_t), intent(inout) :: this
    type(htable_r8_t), target, intent(inout) :: t

    this%t => t
    this%n = 0

  end subroutine htable_iter_r8_init

  !> Destroy a double precision based hash table iterator
  subroutine htable_iter_r8_free(this)
    type(htable_iter_r8_t), intent(inout) :: this
    nullify(this%t)
    this%n = 0
  end subroutine htable_iter_r8_free

  !> Return the current value of the double precision based hash table iterator
  function htable_iter_r8_value(this) result(value)
    class(htable_iter_r8_t), target, intent(inout) :: this
    real(kind=dp), pointer :: value

    value => null()
    if (this%t%data%tid .eq. HT_R8) then
       value => this%t%data%v_r8(this%n)
    else
       call neko_error('Key and data of different kind (r8)')
    end if

  end function htable_iter_r8_value

  !> Return the current key of the double precision based hash table iterator
  function htable_iter_r8_key(this) result(key)
    class(htable_iter_r8_t), target, intent(inout) :: this
    real(kind=dp), pointer :: key

    key => null()
    if (this%t%key%tid .eq. HT_R8) then
       key => this%t%key%v_r8(this%n)
    else
       call neko_error('Invalid key (r8)')
    end if

  end function htable_iter_r8_key

  !
  ! Point based implementation
  !
  !> Initialize a point based hash table
  subroutine htable_pt_init(this, size, data)
    class(htable_pt_t), intent(inout) :: this
    integer, value :: size !< Initial size of the table
    class(*), intent(inout), optional :: data !< Data to associate with @a key
    type(point_t) :: key

    if (present(data)) then
       call htable_init(this, size, key, data)
    else
       call htable_init(this, size, key)
    end if

  end subroutine htable_pt_init

  !> Insert a point @a key (with @a data) into the hash table
  subroutine htable_pt_set(this, key, data)
    class(htable_pt_t), intent(inout) :: this
    type(point_t), intent(inout) :: key !< Table key
    class(*), intent(inout) :: data !< Data associated with @a key

    call htable_set(this, key, data)

  end subroutine htable_pt_set

  !> Retrive a point with key @a key from the hash table
  function htable_pt_get(this, key, data) result(rcode)
    class(htable_pt_t), intent(inout) :: this
    type(point_t), intent(inout) :: key !< Key to retrieve
    class(*), intent(inout) :: data !< Retrieved data
    integer :: rcode

    rcode = htable_get(this, key, data)

  end function htable_pt_get

  !> Hash function for a point based hash table
  pure function htable_pt_hash(this, k, c) result(hash)
    class(htable_pt_t), intent(in) :: this
    class(*), intent(in) :: k
    integer, value :: c
    integer :: hash, i
    integer(kind=i8) :: hash2, tmp, mult
    integer(kind=i8), parameter :: M1 = int(Z'7ed55d15', i8)
    integer(kind=i8), parameter :: M2 = int(Z'c761c23c', i8)
    integer(kind=i8), parameter :: M3 = int(Z'165667b1', i8)
    integer(kind=i8), parameter :: M4 = int(Z'd3a2646c', i8)
    integer(kind=i8), parameter :: M5 = int(Z'fd7046c5', i8)
    integer(kind=i8), parameter :: M6 = int(Z'b55a4f09', i8)

    select type(k)
    type is (point_t)
       mult = 1000003
       hash2 = int(Z'345678')
       do i = 1, 3
          tmp = transfer(k%x(i), tmp)
          tmp = (tmp + M1) + ishft(tmp, 12)
          tmp = ieor(ieor(tmp, M2), ishft(tmp, -19))
          tmp = (tmp + M3) + ishft(tmp, 5)
          tmp = ieor((tmp + M4), ishft(tmp, 9))
          tmp = (tmp + M5) + ishft(tmp, 3)
          tmp = ieor(ieor(tmp, M6), ishft(tmp, -16))
          hash2 = ieor(hash2, tmp) * mult
          mult = mult + 82520 + 8
       end do
       hash2 = hash2 + 97531
       hash = int(iand(hash2 + int(c, i8), int(this%size - 1, i8)), i4)
    class default
       hash = -1
    end select

  end function htable_pt_hash

  !> Remove a point with key @a key from the hash table
  subroutine htable_pt_remove(this, key)
    class(htable_pt_t), intent(inout) :: this
    type(point_t), intent(inout) :: key !< Table key

    call htable_remove(this, key)

  end subroutine htable_pt_remove


  !> Initialize a point based hash table iterator
  subroutine htable_iter_pt_init(this, t)
    class(htable_iter_pt_t), intent(inout) :: this
    type(htable_pt_t), target, intent(inout) :: t

    this%t => t
    this%n = 0

  end subroutine htable_iter_pt_init

  !> Destroy a point based hash table iterator
  subroutine htable_iter_pt_free(this)
    type(htable_iter_pt_t), intent(inout) :: this
    nullify(this%t)
    this%n = 0
  end subroutine htable_iter_pt_free

  !> Return the current value of the point based hash table iterator
  function htable_iter_pt_value(this) result(value)
    class(htable_iter_pt_t), target, intent(inout) :: this
    type(point_t), pointer :: value

    value => null()
    if (this%t%data%tid .eq. HT_PT) then
       value => this%t%data%v_pt(this%n)
    else
       call neko_error('Key and data of different kind (pt)')
    end if

  end function htable_iter_pt_value

  !> Return the current key of the point based hash table iterator
  function htable_iter_pt_key(this) result(key)
    class(htable_iter_pt_t), target, intent(inout) :: this
    type(point_t), pointer :: key

    key => null()
    if (this%t%key%tid .eq. HT_PT) then
       key => this%t%key%v_pt(this%n)
    else
       call neko_error('Invalid key (pt)')
    end if

  end function htable_iter_pt_key

  !
  ! Integer 2-tuple based implementation
  !
  !> Initialize an integer 2-tuple hash table
  subroutine htable_i4t2_init(this, size, data)
    class(htable_i4t2_t), intent(inout) :: this
    integer, value :: size !< Initial size of the table
    class(*), intent(inout), optional :: data !< Data to associate with @a key
    type(tuple_i4_t) :: key

    if (present(data)) then
       call htable_init(this, size, key, data)
    else
       call htable_init(this, size, key)
    end if

  end subroutine htable_i4t2_init

  !> Insert an integer 2-tuple into the hash table
  subroutine htable_i4t2_set(this, key, data)
    class(htable_i4t2_t), intent(inout) :: this
    type(tuple_i4_t), intent(inout) :: key !< Table key
    class(*), intent(inout) :: data !< Data associated with @a key

    call htable_set(this, key, data)

  end subroutine htable_i4t2_set

  !> Retrive an integer 2-tuple with key @a key from the hash table
  function htable_i4t2_get(this, key, data) result(rcode)
    class(htable_i4t2_t), intent(inout) :: this
    type(tuple_i4_t), intent(inout) :: key !< Key to retrieve
    class(*), intent(inout) :: data !< Retrieved data
    integer :: rcode

    rcode = htable_get(this, key, data)

  end function htable_i4t2_get

  !> Hash function for an integer 2-tuple hash table
  pure function htable_i4t2_hash(this, k, c) result(hash)
    class(htable_i4t2_t), intent(in) :: this
    class(*), intent(in) :: k
    integer, value :: c
    integer :: i, hash
    integer(kind=i8) :: tmp, hash2, mult
    integer(kind=i8), parameter :: M1 = int(Z'7ed55d15', i8)
    integer(kind=i8), parameter :: M2 = int(Z'c761c23c', i8)
    integer(kind=i8), parameter :: M3 = int(Z'165667b1', i8)
    integer(kind=i8), parameter :: M4 = int(Z'd3a2646c', i8)
    integer(kind=i8), parameter :: M5 = int(Z'fd7046c5', i8)
    integer(kind=i8), parameter :: M6 = int(Z'b55a4f09', i8)

    select type(k)
    type is (tuple_i4_t)
       mult = int(1000003, i8)
       hash2 = int(Z'345678', i8)
       do i = 1, 2
          tmp = int(k%x(i), i8)
          tmp = (tmp + M1) + ishft(tmp, 12)
          tmp = ieor(ieor(tmp, M2), ishft(tmp, -19))
          tmp = (tmp + M3) + ishft(tmp, 5)
          tmp = ieor((tmp + M4), ishft(tmp, 9))
          tmp = (tmp + M5) + ishft(tmp, 3)
          tmp = ieor(ieor(tmp, M6), ishft(tmp, -16))
          hash2 = ieor(hash2, tmp) * mult
          mult = mult + 82520_i8 + 4_i8
       end do
       hash2 = hash2 + 97531_i8
       hash = int(iand(hash2 + int(c, i8), int(this%size - 1, i8)), i4)
    class default
       hash = -1
    end select
  end function htable_i4t2_hash

  !> Remove an integer 2-tuple with key @a key from the hash table
  subroutine htable_i4t2_remove(this, key)
    class(htable_i4t2_t), intent(inout) :: this
    type(tuple_i4_t), intent(inout) :: key !< Table key

    call htable_remove(this, key)

  end subroutine htable_i4t2_remove

  !> Initialize an integer 2-tuple based hash table iterator
  subroutine htable_iter_i4t2_init(this, t)
    class(htable_iter_i4t2_t), intent(inout) :: this
    type(htable_i4t2_t), target, intent(inout) :: t

    this%t => t
    this%n = 0

  end subroutine htable_iter_i4t2_init

  !> Destroy an integer 2-tuple based  hash table iterator
  subroutine htable_iter_i4t2_free(this)
    type(htable_iter_i4t2_t), intent(inout) :: this
    nullify(this%t)
    this%n = 0
  end subroutine htable_iter_i4t2_free

  !> Return the current value of integer based 2-tuple hash table iterator
  function htable_iter_i4t2_value(this) result(value)
    class(htable_iter_i4t2_t), intent(inout) :: this
    type(tuple_i4_t), pointer :: value

    value => null()
    if (this%t%data%tid .eq. HT_I4T2) then
       value => this%t%data%v_i4t2(this%n)
    else
       call neko_error('Key and data of different kind (i4t2)')
    end if

  end function htable_iter_i4t2_value

  !> Return the current key of integer based 2-tuple hash table iterator
  function htable_iter_i4t2_key(this) result(key)
    class(htable_iter_i4t2_t), intent(inout) :: this
    type(tuple_i4_t), pointer :: key

    key => null()
    if (this%t%key%tid .eq. HT_I4T2) then
       key => this%t%key%v_i4t2(this%n)
    else
       call neko_error('Invalid key (i4t2)')
    end if

  end function htable_iter_i4t2_key

  !
  ! Integer 4-tuple based implementation
  !
  !> Initialize an integer 4-tuple  hash table
  subroutine htable_i4t4_init(this, size, data)
    class(htable_i4t4_t), intent(inout) :: this
    integer, value :: size !< Initial size of the table
    class(*), intent(inout), optional :: data !< Data to associate with @a key
    type(tuple4_i4_t) :: key

    if (present(data)) then
       call htable_init(this, size, key, data)
    else
       call htable_init(this, size, key)
    end if

  end subroutine htable_i4t4_init

  !> Insert an integer 4-tuple into the hash table
  subroutine htable_i4t4_set(this, key, data)
    class(htable_i4t4_t), intent(inout) :: this
    type(tuple4_i4_t), intent(inout) :: key !< Table key
    class(*), intent(inout) :: data !< Data associated with @a key

    call htable_set(this, key, data)

  end subroutine htable_i4t4_set

  !> Retrive an integer 4-tuple with key @a key from the hash table
  function htable_i4t4_get(this, key, data) result(rcode)
    class(htable_i4t4_t), intent(inout) :: this
    type(tuple4_i4_t), intent(inout) :: key !< Key to retrieve
    class(*), intent(inout) :: data !< Retrieved data
    integer :: rcode

    rcode = htable_get(this, key, data)

  end function htable_i4t4_get

  !> Hash function for an integer 4-tuple hash table
  pure function htable_i4t4_hash(this, k, c) result(hash)
    class(htable_i4t4_t), intent(in) :: this
    class(*), intent(in) :: k
    integer, value :: c
    integer :: i, hash
    integer(kind=i8) :: tmp, hash2, mult
    integer(kind=i8), parameter :: M1 = int(Z'7ed55d15', i8)
    integer(kind=i8), parameter :: M2 = int(Z'c761c23c', i8)
    integer(kind=i8), parameter :: M3 = int(Z'165667b1', i8)
    integer(kind=i8), parameter :: M4 = int(Z'd3a2646c', i8)
    integer(kind=i8), parameter :: M5 = int(Z'fd7046c5', i8)
    integer(kind=i8), parameter :: M6 = int(Z'b55a4f09', i8)

    select type(k)
    type is (tuple4_i4_t)
       mult = int(1000003, i8)
       hash2 = int(Z'345678', i8)
       do i = 1, 4
          tmp = int(k%x(i), i8)
          tmp = (tmp + M1) + ishft(tmp, 12)
          tmp = ieor(ieor(tmp, M2), ishft(tmp, -19))
          tmp = (tmp + M3) + ishft(tmp, 5)
          tmp = ieor((tmp + M4), ishft(tmp, 9))
          tmp = (tmp + M5) + ishft(tmp, 3)
          tmp = ieor(ieor(tmp, M6), ishft(tmp, -16))
          hash2 = ieor(hash2, tmp) * mult
          mult = mult + 82520_i8 + 8_i8
       end do
       hash2 = hash2 + 97531_i8
       hash = int(iand(hash2 + int(c, i8), int(this%size - 1, i8)), i4)
    class default
       hash = -1
    end select
  end function htable_i4t4_hash

  !> Remove an integer 4-tuple with key @a key from the hash table
  subroutine htable_i4t4_remove(this, key)
    class(htable_i4t4_t), intent(inout) :: this
    type(tuple4_i4_t), intent(inout) :: key !< Table key

    call htable_remove(this, key)

  end subroutine htable_i4t4_remove

  !> Initialize an integer 4-tuple based hash table iterator
  subroutine htable_iter_i4t4_init(this, t)
    class(htable_iter_i4t4_t), intent(inout) :: this
    type(htable_i4t4_t), target, intent(inout) :: t

    this%t => t
    this%n = 0

  end subroutine htable_iter_i4t4_init

  !> Destroy an integer 4-tuple based  hash table iterator
  subroutine htable_iter_i4t4_free(this)
    type(htable_iter_i4t4_t), intent(inout) :: this
    nullify(this%t)
    this%n = 0
  end subroutine htable_iter_i4t4_free

  !> Return the current value of integer based 4-tuple hash table iterator
  function htable_iter_i4t4_value(this) result(value)
    class(htable_iter_i4t4_t), target, intent(inout) :: this
    type(tuple4_i4_t), pointer :: value

    value => null()
    if (this%t%data%tid .eq. HT_I4T4) then
       value => this%t%data%v_i4t4(this%n)
    else
       call neko_error('Key and data of different kind (i4t4)')
    end if

  end function htable_iter_i4t4_value

  !> Return the current key of integer based 4-tuple hash table iterator
  function htable_iter_i4t4_key(this) result(key)
    class(htable_iter_i4t4_t), target, intent(inout) :: this
    type(tuple4_i4_t), pointer :: key

    ! We should not need this extra select block, and it works great
    ! without it for GNU, Intel and NEC, but breaks horribly on Cray
    ! (>11.0.x) when using high opt. levels.
    select type(hti => this)
    type is(htable_iter_i4t4_t)
       key => null()
       if (hti%t%key%tid .eq. HT_I4T4) then
          key => hti%t%key%v_i4t4(hti%n)
       else
          call neko_error('Invalid key (i4t4)')
       end if
    class default
       call neko_error('Corrupt htable iter. (i4t4)')
    end select

  end function htable_iter_i4t4_key

  !
  ! C pointer based implementation
  !
  !> Initialize a C pointer based  hash table
  subroutine htable_cptr_init(this, size, data)
    class(htable_cptr_t), intent(inout) :: this
    integer, value :: size !< Initial size of the table
    class(*), intent(inout), optional :: data !< Data to associate with @a key
    type(h_cptr_t) :: key

    if (present(data)) then
       call htable_init(this, size, key, data)
    else
       call htable_init(this, size, key)
    end if

  end subroutine htable_cptr_init

  !> Insert a C pointer into the hash table
  subroutine htable_cptr_set(this, key, data)
    class(htable_cptr_t), target, intent(inout) :: this
    type(h_cptr_t), intent(inout) :: key !< Table key
    class(*), intent(inout) :: data !< Data associated with @a key

    call htable_set(this, key, data)

  end subroutine htable_cptr_set

  !> Retrive a C pointer with key @a key from the hash table
  function htable_cptr_get(this, key, data) result(rcode)
    class(htable_cptr_t), target, intent(inout) :: this
    type(h_cptr_t), intent(inout) :: key !< Key to retrieve
    class(*), intent(inout) :: data !< Retrieved data
    integer :: rcode

    rcode = htable_get(this, key, data)

  end function htable_cptr_get

  !> Hash function for an integer 4-tuple hash table
  pure function htable_cptr_hash(this, k, c) result(hash)
    class(htable_cptr_t), intent(in) :: this
    class(*), intent(in) :: k
    integer, value :: c
    integer :: hash
    integer(kind=i8) :: k_int

    select type(k)
    type is (h_cptr_t)
       k_int = transfer(k%ptr, k_int)
       ! Pointers are aligned, so the low bits of the product carry no
       ! information; mix (xorshift, multiply, xorshift) before masking
       k_int = ieor(k_int, ishft(k_int, -32))
       k_int = k_int * 2685821657736338717_i8
       k_int = ieor(k_int, ishft(k_int, -32))
       hash = int(iand(k_int + int(c, i8), int(this%size - 1, i8)), i4)
    class default
       hash = -1
    end select
  end function htable_cptr_hash

  !> Remove a C pointer with key @a key from the hash table
  subroutine htable_cptr_remove(this, key)
    class(htable_cptr_t), target, intent(inout) :: this
    type(h_cptr_t), intent(inout) :: key !< Table key

    call htable_remove(this, key)

  end subroutine htable_cptr_remove

  !> Initialize a C pointer based hash table iterator
  subroutine htable_iter_cptr_init(this, t)
    class(htable_iter_cptr_t), intent(inout) :: this
    type(htable_cptr_t), target, intent(inout) :: t

    this%t => t
    this%n = 0

  end subroutine htable_iter_cptr_init

  !> Destroy a C pointer based  hash table iterator
  subroutine htable_iter_cptr_free(this)
    type(htable_iter_cptr_t), intent(inout) :: this
    nullify(this%t)
    this%n = 0
  end subroutine htable_iter_cptr_free

  !> Return the current value of C pointer based hash table iterator
  function htable_iter_cptr_value(this) result(value)
    class(htable_iter_cptr_t), target, intent(inout) :: this
    type(h_cptr_t), pointer :: value

    value => null()
    if (this%t%data%tid .eq. HT_CPTR) then
       value => this%t%data%v_cptr(this%n)
    else
       call neko_error('Key and data of different kind (cptr)')
    end if

  end function htable_iter_cptr_value

  !> Return the current key of a C pointer based hash table iterator
  function htable_iter_cptr_key(this) result(key)
    class(htable_iter_cptr_t), target, intent(inout) :: this
    type(h_cptr_t), pointer :: key

    key => null()
    if (this%t%key%tid .eq. HT_CPTR) then
       key => this%t%key%v_cptr(this%n)
    else
       call neko_error('Invalid key (cptr)')
    end if

  end function htable_iter_cptr_key

end module htable

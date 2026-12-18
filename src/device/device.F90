! Copyright (c) 2021-2026, The Neko Authors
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
!> Device abstraction, common interface for various accelerators
module device
  use num_types, only : i8
  use opencl_intf
  use cuda_intf
  use hip_intf
  use metal_intf
  use neko_config, only : NEKO_BCKND_DEVICE
  use htable, only : htable_cptr_t, h_cptr_t
  use utils, only : neko_error
  use opencl_prgm_lib
  use, intrinsic :: iso_c_binding
  implicit none
  private

  integer, public, parameter :: HOST_TO_DEVICE = 1, DEVICE_TO_HOST = 2, &
       DEVICE_TO_DEVICE = 3

  !> Global command queue
  type(c_ptr), public, bind(c) :: glb_cmd_queue = C_NULL_PTR

  !> Aux command queue
  type(c_ptr), public, bind(c) :: aux_cmd_queue = C_NULL_PTR

#ifdef HAVE_OPENCL
  !> Profiling command queue
  type(c_ptr), public, bind(c) :: prf_cmd_queue = C_NULL_PTR
#endif

  !> Event for the global command queue
  type(c_ptr), public, bind(c) :: glb_cmd_event

  !> High priority stream setting
  integer, public :: STRM_HIGH_PRIO

  !> Low priority stream setting
  integer, public :: STRM_LOW_PRIO

  !> Copy data between host and device (or device and device)
  interface device_memcpy
     module procedure device_memcpy_r1, device_memcpy_r2, &
          device_memcpy_r3, device_memcpy_r4, device_memcpy_cptr
  end interface device_memcpy

  !> Map a Fortran array to a device (allocate and associate)
  !! @note On unified memory backends the device pointer may alias the
  !! host array (zero-copy) and host-device copies of the pair become
  !! no-ops. The host side must then not be written while device work
  !! touching the array may be in flight; call device_sync before
  !! host-side writes to a mapped array.
  interface device_map
     module procedure device_map_r1, device_map_r2, &
          device_map_r3, device_map_r4
  end interface device_map

  !> Unmap a Fortran array from a device (deassociate and free)
  interface device_unmap
     module procedure device_unmap_r1, device_unmap_r2, &
          device_unmap_r3, device_unmap_r4
  end interface device_unmap

  !> Associate a Fortran array to a (allocated) device pointer
  interface device_associate
     module procedure device_associate_r1, device_associate_r2, &
          device_associate_r3, device_associate_r4
  end interface device_associate

  !> Check if a Fortran array is assoicated with a device pointer
  interface device_associated
     module procedure device_associated_r1, device_associated_r2, &
          device_associated_r3, device_associated_r4
  end interface device_associated

  !> Deassociate a Fortran array from a device pointer
  interface device_deassociate
     module procedure device_deassociate_r1, device_deassociate_r2, &
          device_deassociate_r3, device_deassociate_r4
  end interface device_deassociate

  !> Return the device pointer for an associated Fortran array
  interface device_get_ptr
     module procedure device_get_ptr_r1, device_get_ptr_r2, &
          device_get_ptr_r3, device_get_ptr_r4
  end interface device_get_ptr

  !> Synchronize a device or stream
  interface device_sync
     module procedure device_sync_device, device_sync_stream
  end interface device_sync

  !> Table of host to device address mappings
  type(htable_cptr_t) :: device_addrtbl

  public :: device_memcpy, device_map, device_unmap, device_associate, &
       device_associated, device_deassociate, device_get_ptr, device_sync, &
       device_free, device_sync_stream, device_stream_create, &
       device_stream_destroy, device_profiler_start, device_profiler_stop, &
       device_alloc, device_init, device_name, device_mp_count, &
       device_total_mem, device_event_create, &
       device_event_destroy, device_event_record, device_event_sync, &
       device_finalize, device_stream_wait_event, device_count, &
       device_memset, device_stream_create_with_priority

contains

  subroutine device_init
#if defined(HAVE_HIP) || defined(HAVE_CUDA) || \
    defined(HAVE_OPENCL) || defined(HAVE_METAL)
    call device_addrtbl%init(64)

#ifdef HAVE_HIP
    call hip_init(glb_cmd_queue, aux_cmd_queue, STRM_HIGH_PRIO, STRM_LOW_PRIO)
#elif HAVE_CUDA
    call cuda_init(glb_cmd_queue, aux_cmd_queue, STRM_HIGH_PRIO, STRM_LOW_PRIO)
#elif HAVE_OPENCL
    call opencl_init(glb_cmd_queue, aux_cmd_queue, prf_cmd_queue)
#elif HAVE_METAL
    call metal_init(glb_cmd_queue, aux_cmd_queue)
#endif
    call device_event_create(glb_cmd_event, 2)
#endif

    ! Check the device count against the number of MPI ranks
    if (NEKO_BCKND_DEVICE .eq. 1) then
       if (device_count() .ne. 1) then
          call neko_error('Only one device is supported per MPI rank')
       end if
    end if
  end subroutine device_init

  subroutine device_finalize
#if defined(HAVE_HIP) || defined(HAVE_CUDA) || \
    defined(HAVE_OPENCL) || defined(HAVE_METAL)
    call device_addrtbl%free()
    call device_event_destroy(glb_cmd_event)

#ifdef HAVE_HIP
    call hip_finalize(glb_cmd_queue, aux_cmd_queue)
#elif HAVE_CUDA
    call cuda_finalize(glb_cmd_queue, aux_cmd_queue)
#elif HAVE_OPENCL
    call opencl_prgm_lib_release
    call opencl_finalize(glb_cmd_queue, aux_cmd_queue, prf_cmd_queue)
#elif HAVE_METAL
    call metal_finalize(glb_cmd_queue, aux_cmd_queue)
#endif
#endif
  end subroutine device_finalize

  subroutine device_name(name)
    character(len=*), intent(inout) :: name

#ifdef HAVE_HIP
    call hip_device_name(name)
#elif HAVE_CUDA
    call cuda_device_name(name)
#elif HAVE_OPENCL
    call opencl_device_name(name)
#elif HAVE_METAL
    call metal_device_name(name)
#endif
  end subroutine device_name

  !> Return the number of available devices
  integer function device_count()
#ifdef HAVE_HIP
    device_count = hip_device_count()
#elif HAVE_CUDA
    device_count = cuda_device_count()
#elif HAVE_OPENCL
    device_count = opencl_device_count()
#elif HAVE_METAL
    device_count = metal_device_count()
#else
    device_count = 0
#endif
  end function device_count

  !> Return the number of multiprocessors (SMs on NVIDIA, CUs on AMD,
  !! compute units on OpenCL, GPU cores on Apple Silicon) of the current
  !! device, or 0 if the backend cannot tell.
  !! @note Used to size work decompositions so that every launch fills
  !! the device with complete waves of blocks.
  integer function device_mp_count()
#ifdef HAVE_HIP
    device_mp_count = hip_device_mp_count()
#elif HAVE_CUDA
    device_mp_count = cuda_device_mp_count()
#elif HAVE_OPENCL
    device_mp_count = opencl_device_mp_count()
#elif HAVE_METAL
    device_mp_count = metal_device_mp_count()
#else
    device_mp_count = 0
#endif
  end function device_mp_count

  !> Return the total memory of the current device in bytes, or 0 if the
  !! backend cannot tell.
  !! @note On Metal (unified memory) this is the recommended maximum
  !! working set rather than physical memory.
  integer(kind=i8) function device_total_mem()
#ifdef HAVE_HIP
    device_total_mem = int(hip_device_total_mem(), i8)
#elif HAVE_CUDA
    device_total_mem = int(cuda_device_total_mem(), i8)
#elif HAVE_OPENCL
    device_total_mem = opencl_device_total_mem()
#elif HAVE_METAL
    device_total_mem = int(metal_device_total_mem(), i8)
#else
    device_total_mem = 0_i8
#endif
  end function device_total_mem

  !> Allocate memory on the device
  subroutine device_alloc(x_d, s)
    type(c_ptr), intent(inout) :: x_d
    integer(c_size_t) :: s
    integer :: ierr

    if (s .eq. 0) then
       call device_sync()
       x_d = c_null_ptr
       return
    end if
#ifdef HAVE_HIP
    if (hipMalloc(x_d, s) .ne. hipSuccess) then
       call neko_error('Memory allocation on device failed')
    end if
#elif HAVE_CUDA
    if (cudamalloc(x_d, s) .ne. cudaSuccess) then
       call neko_error('Memory allocation on device failed')
    end if
#elif HAVE_OPENCL
    x_d = clCreateBuffer(glb_ctx, CL_MEM_READ_WRITE, s, C_NULL_PTR, ierr)
    if (ierr .ne. CL_SUCCESS) then
       call neko_error('Memory allocation on device failed')
    end if
#elif HAVE_METAL
    if (metalAlloc(x_d, s) .ne. metalSuccess) then
       call neko_error('Memory allocation on device failed')
    end if
#endif
  end subroutine device_alloc

  !> Deallocate memory on the device
  subroutine device_free(x_d)
    type(c_ptr), intent(inout) :: x_d
#ifdef HAVE_HIP
    ! Free via the mapping layer, which leaves zero-copy pointers
    ! aliasing host memory untouched (unified memory architectures)
    if (hipMapFree(x_d) .ne. hipSuccess) then
       call neko_error('Memory deallocation on device failed')
    end if
#elif HAVE_CUDA
    if (cudafree(x_d) .ne. cudaSuccess) then
       call neko_error('Memory deallocation on device failed')
    end if
#elif HAVE_OPENCL
    if (clReleaseMemObject(x_d) .ne. CL_SUCCESS) then
       call neko_error('Memory deallocation on device failed')
    end if
#elif HAVE_METAL
    if (metalFree(x_d) .ne. metalSuccess) then
       call neko_error('Memory deallocation on device failed')
    end if
#endif
    x_d = C_NULL_PTR
  end subroutine device_free

  !> Set memory on the device to a value
  subroutine device_memset(x_d, v, s, sync, strm)
    type(c_ptr), intent(inout) :: x_d
    integer(c_int), target, value :: v
    integer(c_size_t), intent(in) :: s
    logical, optional :: sync
    type(c_ptr), optional :: strm
    type(c_ptr) :: stream
    logical :: sync_device
#ifdef HAVE_OPENCL
    type(c_ptr), target :: fill_event
#endif

    if (present(sync)) then
       sync_device = sync
    else
       sync_device = .false.
    end if

    if (present(strm)) then
       stream = strm
    else
       stream = glb_cmd_queue
    end if

#ifdef HAVE_HIP
    ! Memset via the mapping layer, which handles zero-copy pointers
    ! aliasing host memory (unified memory architectures)
    if (hipMapMemset(x_d, v, s, stream) .ne. hipSuccess) then
       call neko_error('Device memset async failed')
    end if
#elif HAVE_CUDA
    if (cudaMemsetAsync(x_d, v, s, stream) .ne. cudaSuccess) then
       call neko_error('Device memset async failed')
    end if
#elif HAVE_OPENCL
    if (clEnqueueFillBuffer(stream, x_d, c_loc(v), c_sizeof(v), 0_i8, &
         s, 0, C_NULL_PTR, c_loc(fill_event)) .ne. CL_SUCCESS) then
       call neko_error('Device memset async failed')
    end if
    if (clWaitForEvents(1, c_loc(fill_event)) .ne. CL_SUCCESS) then
       call neko_error('Device memset wait failed')
    end if
    if (clReleaseEvent(fill_event) .ne. CL_SUCCESS) then
       call neko_error('Device memset event release failed')
    end if
#elif HAVE_METAL
    if (metalMemset(x_d, v, s) .ne. metalSuccess) then
       call neko_error('Device memset failed')
    end if
#endif

    if (sync_device) then
       call device_sync_stream(stream)
    end if

  end subroutine device_memset

  !> Copy data between host and device (rank 1 arrays)
  subroutine device_memcpy_r1(x, x_d, n, dir, sync, strm)
    integer, intent(in) :: n
    class(*), intent(inout), target :: x(:)
    type(c_ptr), intent(inout) :: x_d
    integer, intent(in), value :: dir
    logical :: sync
    type(c_ptr), optional :: strm
    type(c_ptr) :: ptr_h, copy_stream
    integer(c_size_t) :: s

    if (present(strm)) then
       copy_stream = strm
    else
       copy_stream = glb_cmd_queue
    end if

    ! Nothing to copy from an empty array; c_loc needs a nonzero size
    if (n .eq. 0) then
       if (sync) call device_sync_stream(copy_stream)
       return
    end if

    select type (x)
    type is (integer)
       s = n * int(4, c_size_t)
       ptr_h = c_loc(x)
    type is (integer(i8))
       s = n * int(8, c_size_t)
       ptr_h = c_loc(x)
    type is (real)
       s = n * int(4, c_size_t)
       ptr_h = c_loc(x)
    type is (double precision)
       s = n * int(8, c_size_t)
       ptr_h = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    call device_memcpy_common(ptr_h, x_d, s, dir, sync, copy_stream)

  end subroutine device_memcpy_r1

  !> Copy data between host and device (rank 2 arrays)
  subroutine device_memcpy_r2(x, x_d, n, dir, sync, strm)
    integer, intent(in) :: n
    class(*), intent(inout), target :: x(:,:)
    type(c_ptr), intent(inout) :: x_d
    integer, intent(in), value :: dir
    logical :: sync
    type(c_ptr), optional :: strm
    type(c_ptr) :: ptr_h, copy_stream
    integer(c_size_t) :: s

    if (present(strm)) then
       copy_stream = strm
    else
       copy_stream = glb_cmd_queue
    end if

    ! Nothing to copy from an empty array; c_loc needs a nonzero size
    if (n .eq. 0) then
       if (sync) call device_sync_stream(copy_stream)
       return
    end if

    select type (x)
    type is (integer)
       s = n * int(4, c_size_t)
       ptr_h = c_loc(x)
    type is (integer(i8))
       s = n * int(8, c_size_t)
       ptr_h = c_loc(x)
    type is (real)
       s = n * int(4, c_size_t)
       ptr_h = c_loc(x)
    type is (double precision)
       s = n * int(8, c_size_t)
       ptr_h = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    call device_memcpy_common(ptr_h, x_d, s, dir, sync, copy_stream)

  end subroutine device_memcpy_r2

  !> Copy data between host and device (rank 3 arrays)
  subroutine device_memcpy_r3(x, x_d, n, dir, sync, strm)
    integer, intent(in) :: n
    class(*), intent(inout), target :: x(:,:,:)
    type(c_ptr), intent(inout) :: x_d
    integer, intent(in), value :: dir
    logical :: sync
    type(c_ptr), optional :: strm
    type(c_ptr) :: ptr_h, copy_stream
    integer(c_size_t) :: s

    if (present(strm)) then
       copy_stream = strm
    else
       copy_stream = glb_cmd_queue
    end if

    ! Nothing to copy from an empty array; c_loc needs a nonzero size
    if (n .eq. 0) then
       if (sync) call device_sync_stream(copy_stream)
       return
    end if

    select type (x)
    type is (integer)
       s = n * int(4, c_size_t)
       ptr_h = c_loc(x)
    type is (integer(i8))
       s = n * int(8, c_size_t)
       ptr_h = c_loc(x)
    type is (real)
       s = n * int(4, c_size_t)
       ptr_h = c_loc(x)
    type is (double precision)
       s = n * int(8, c_size_t)
       ptr_h = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    call device_memcpy_common(ptr_h, x_d, s, dir, sync, copy_stream)

  end subroutine device_memcpy_r3

  !> Copy data between host and device (rank 4 arrays)
  subroutine device_memcpy_r4(x, x_d, n, dir, sync, strm)
    integer, intent(in) :: n
    class(*), intent(inout), target :: x(:,:,:,:)
    type(c_ptr), intent(inout) :: x_d
    integer, intent(in), value :: dir
    logical :: sync
    type(c_ptr), optional :: strm
    type(c_ptr) :: ptr_h, copy_stream
    integer(c_size_t) :: s

    if (present(strm)) then
       copy_stream = strm
    else
       copy_stream = glb_cmd_queue
    end if

    ! Nothing to copy from an empty array; c_loc needs a nonzero size
    if (n .eq. 0) then
       if (sync) call device_sync_stream(copy_stream)
       return
    end if

    select type (x)
    type is (integer)
       s = n * int(4, c_size_t)
       ptr_h = c_loc(x)
    type is (integer(i8))
       s = n * int(8, c_size_t)
       ptr_h = c_loc(x)
    type is (real)
       s = n * int(4, c_size_t)
       ptr_h = c_loc(x)
    type is (double precision)
       s = n * int(8, c_size_t)
       ptr_h = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    call device_memcpy_common(ptr_h, x_d, s, dir, sync, copy_stream)

  end subroutine device_memcpy_r4

  !> Copy data between host and device (or device and device) (c-pointers)
  !! @note For host-device copies @a dst is the host pointer and @a src is the
  !! device pointer (regardless of @a dir)
  subroutine device_memcpy_cptr(dst, src, s, dir, sync, strm)
    type(c_ptr), intent(inout) :: dst
    type(c_ptr), intent(inout) :: src
    integer(c_size_t), intent(in) :: s
    integer, intent(in), value :: dir
    logical, optional :: sync
    type(c_ptr), optional :: strm
    type(c_ptr) :: copy_stream
    logical :: sync_device

    if (present(sync)) then
       sync_device = sync
    else
       sync_device = .false.
    end if

    if (present(strm)) then
       copy_stream = strm
    else
       copy_stream = glb_cmd_queue
    end if

    call device_memcpy_common(dst, src, s, dir, sync_device, copy_stream)

  end subroutine device_memcpy_cptr

  !> Copy data between host and device
  !! @note For device to device copies, @a ptr_h is assumed
  !! to be the dst device pointer
  subroutine device_memcpy_common(ptr_h, x_d, s, dir, sync_device, stream)
    type(c_ptr), intent(inout) :: ptr_h
    type(c_ptr), intent(inout) :: x_d
    integer(c_size_t), intent(in) :: s
    integer, intent(in), value :: dir
    logical, intent(in) :: sync_device
    type(c_ptr), intent(inout) :: stream

    if (s .eq. 0) then
       if (sync_device) then
          call device_sync_stream(stream)
       end if
       return
    end if

#ifdef HAVE_HIP
    ! Copies where the device pointer aliases the host pointer
    ! (zero-copy mappings on unified memory) are skipped; a
    ! requested sync still synchronizes the stream below. Other
    ! copies go via the mapping layer, which handles zero-copy
    ! pointers aliasing pageable host memory
    if (dir .eq. HOST_TO_DEVICE) then
       if (.not. c_associated(x_d, ptr_h)) then
          if (hipMapMemcpy(x_d, ptr_h, s, &
               hipMemcpyHostToDevice, stream) .ne. hipSuccess) then
             call neko_error('Device memcpy async (host-to-device) failed')
          end if
       end if
    else if (dir .eq. DEVICE_TO_HOST) then
       if (.not. c_associated(ptr_h, x_d)) then
          if (hipMapMemcpy(ptr_h, x_d, s, &
               hipMemcpyDeviceToHost, stream) .ne. hipSuccess) then
             call neko_error('Device memcpy async (device-to-host) failed')
          end if
       end if
    else if (dir .eq. DEVICE_TO_DEVICE) then
       if (.not. c_associated(ptr_h, x_d)) then
          if (hipMapMemcpy(ptr_h, x_d, s, hipMemcpyDeviceToDevice, stream) &
               .ne. hipSuccess) then
             call neko_error('Device memcpy async (device-to-device) failed')
          end if
       end if
    else
       call neko_error('Device memcpy failed (invalid direction')
    end if
    if (sync_device) then
       call device_sync_stream(stream)
    end if
#elif HAVE_CUDA
    if (dir .eq. HOST_TO_DEVICE) then
       if (cudaMemcpyAsync(x_d, ptr_h, s, cudaMemcpyHostToDevice, stream) &
            .ne. cudaSuccess) then
          call neko_error('Device memcpy async (host-to-device) failed')
       end if
    else if (dir .eq. DEVICE_TO_HOST) then
       if (cudaMemcpyAsync(ptr_h, x_d, s, cudaMemcpyDeviceToHost, stream) &
            .ne. cudaSuccess) then
          call neko_error('Device memcpy async (device-to-host) failed')
       end if
    else if (dir .eq. DEVICE_TO_DEVICE) then
       if (cudaMemcpyAsync(ptr_h, x_d, s, cudaMemcpyDeviceToDevice, stream) &
            .ne. cudaSuccess) then
          call neko_error('Device memcpy async (device-to-device) failed')
       end if
    else
       call neko_error('Device memcpy failed (invalid direction')
    end if
    if (sync_device) then
       call device_sync_stream(stream)
    end if
#elif HAVE_OPENCL
    if (sync_device) then
       if (dir .eq. HOST_TO_DEVICE) then
          if (clEnqueueWriteBuffer(stream, x_d, CL_TRUE, 0_i8, s, &
               ptr_h, 0, C_NULL_PTR, C_NULL_PTR) &
               .ne. CL_SUCCESS) then
             call neko_error('Device memcpy (host-to-device) failed')
          end if
       else if (dir .eq. DEVICE_TO_HOST) then
          if (clEnqueueReadBuffer(stream, x_d, CL_TRUE, 0_i8, s, ptr_h, &
               0, C_NULL_PTR, C_NULL_PTR) &
               .ne. CL_SUCCESS) then
             call neko_error('Device memcpy (device-to-host) failed')
          end if
       else if (dir .eq. DEVICE_TO_DEVICE) then
          if (clEnqueueCopyBuffer(stream, x_d, ptr_h, 0_i8, 0_i8, s, &
               0, C_NULL_PTR, C_NULL_PTR) &
               .ne. CL_SUCCESS) then
             call neko_error('Device memcpy (device-to-device) failed')
          end if
       else
          call neko_error('Device memcpy failed (invalid direction')
       end if
    else
       if (dir .eq. HOST_TO_DEVICE) then
          if (clEnqueueWriteBuffer(stream, x_d, CL_FALSE, 0_i8, s, &
               ptr_h, 0, C_NULL_PTR, C_NULL_PTR) &
               .ne. CL_SUCCESS) then
             call neko_error('Device memcpy (host-to-device) failed')
          end if
       else if (dir .eq. DEVICE_TO_HOST) then
          if (clEnqueueReadBuffer(stream, x_d, CL_FALSE, 0_i8, s, ptr_h,&
               0, C_NULL_PTR, C_NULL_PTR) &
               .ne. CL_SUCCESS) then
             call neko_error('Device memcpy (device-to-host) failed')
          end if
       else if (dir .eq. DEVICE_TO_DEVICE) then
          if (clEnqueueCopyBuffer(stream, x_d, ptr_h, 0_i8, 0_i8, s, &
               0, C_NULL_PTR, C_NULL_PTR) &
               .ne. CL_SUCCESS) then
             call neko_error('Device memcpy (device-to-device) failed')
          end if
       else
          call neko_error('Device memcpy failed (invalid direction')
       end if
    end if
#elif HAVE_METAL
    ! Copies are synchronous on unified memory, the @a sync_device
    ! and @a stream arguments have no effect
    if (dir .eq. HOST_TO_DEVICE) then
       if (metalMemcpyHtoD(x_d, ptr_h, s) .ne. metalSuccess) then
          call neko_error('Device memcpy (host-to-device) failed')
       end if
    else if (dir .eq. DEVICE_TO_HOST) then
       if (metalMemcpyDtoH(ptr_h, x_d, s) .ne. metalSuccess) then
          call neko_error('Device memcpy (device-to-host) failed')
       end if
    else if (dir .eq. DEVICE_TO_DEVICE) then
       if (metalMemcpyDtoD(ptr_h, x_d, s) .ne. metalSuccess) then
          call neko_error('Device memcpy (device-to-device) failed')
       end if
    else
       call neko_error('Device memcpy failed (invalid direction')
    end if
#endif
  end subroutine device_memcpy_common

  !> Associate a Fortran rank 1 array to a (allocated) device pointer
  subroutine device_associate_r1(x, x_d, n)
    class(*), intent(inout), target :: x(:)
    type(c_ptr), intent(inout) :: x_d
    integer, intent(in), optional :: n
    type(h_cptr_t) :: htbl_ptr_h, htbl_ptr_d
    integer :: n_

    if (present(n)) then
       n_ = n
    else
       n_ = size(x)
    end if

    if (n_ .eq. 0) return
    if (.not. c_associated(x_d)) call neko_error('Attempting to associate' // &
         ' to a null device pointer for a non-empty array')

    select type (x)
    type is (integer)
       htbl_ptr_h%ptr = c_loc(x)
    type is (integer(i8))
       htbl_ptr_h%ptr = c_loc(x)
    type is (real)
       htbl_ptr_h%ptr = c_loc(x)
    type is (double precision)
       htbl_ptr_h%ptr = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    htbl_ptr_d%ptr = x_d

    call device_addrtbl%set(htbl_ptr_h, htbl_ptr_d)

  end subroutine device_associate_r1

  !> Associate a Fortran rank 2 array to a (allocated) device pointer
  subroutine device_associate_r2(x, x_d, n)
    class(*), intent(inout), target :: x(:,:)
    type(c_ptr), intent(inout) :: x_d
    integer, intent(in), optional :: n
    type(h_cptr_t) :: htbl_ptr_h, htbl_ptr_d
    integer :: n_

    if (present(n)) then
       n_ = n
    else
       n_ = size(x)
    end if

    if (n_ .eq. 0) return
    if (.not. c_associated(x_d)) call neko_error('Attempting to associate' // &
         ' to a null device pointer for a non-empty array')

    select type (x)
    type is (integer)
       htbl_ptr_h%ptr = c_loc(x)
    type is (integer(i8))
       htbl_ptr_h%ptr = c_loc(x)
    type is (real)
       htbl_ptr_h%ptr = c_loc(x)
    type is (double precision)
       htbl_ptr_h%ptr = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    htbl_ptr_d%ptr = x_d

    call device_addrtbl%set(htbl_ptr_h, htbl_ptr_d)

  end subroutine device_associate_r2

  !> Associate a Fortran rank 3 array to a (allocated) device pointer
  subroutine device_associate_r3(x, x_d, n)
    class(*), intent(inout), target :: x(:,:,:)
    type(c_ptr), intent(inout) :: x_d
    integer, intent(in), optional :: n
    type(h_cptr_t) :: htbl_ptr_h, htbl_ptr_d
    integer :: n_

    if (present(n)) then
       n_ = n
    else
       n_ = size(x)
    end if

    if (n_ .eq. 0) return
    if (.not. c_associated(x_d)) call neko_error('Attempting to associate' // &
         ' to a null device pointer for a non-empty array')
    select type (x)
    type is (integer)
       htbl_ptr_h%ptr = c_loc(x)
    type is (integer(i8))
       htbl_ptr_h%ptr = c_loc(x)
    type is (real)
       htbl_ptr_h%ptr = c_loc(x)
    type is (double precision)
       htbl_ptr_h%ptr = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    htbl_ptr_d%ptr = x_d

    call device_addrtbl%set(htbl_ptr_h, htbl_ptr_d)

  end subroutine device_associate_r3

  !> Associate a Fortran rank 4 array to a (allocated) device pointer
  subroutine device_associate_r4(x, x_d, n)
    class(*), intent(inout), target :: x(:,:,:,:)
    type(c_ptr), intent(inout) :: x_d
    integer, intent(in), optional :: n
    type(h_cptr_t) :: htbl_ptr_h, htbl_ptr_d
    integer :: n_

    if (present(n)) then
       n_ = n
    else
       n_ = size(x)
    end if

    if (n_ .eq. 0) return
    if (.not. c_associated(x_d)) call neko_error('Attempting to associate' // &
         ' to a null device pointer for a non-empty array')

    select type (x)
    type is (integer)
       htbl_ptr_h%ptr = c_loc(x)
    type is (integer(i8))
       htbl_ptr_h%ptr = c_loc(x)
    type is (real)
       htbl_ptr_h%ptr = c_loc(x)
    type is (double precision)
       htbl_ptr_h%ptr = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    htbl_ptr_d%ptr = x_d

    call device_addrtbl%set(htbl_ptr_h, htbl_ptr_d)

  end subroutine device_associate_r4

  !> Deassociate a Fortran rank 1 array from a device pointer
  subroutine device_deassociate_r1(x)
    class(*), intent(inout), target :: x(:)
    type(h_cptr_t) :: htbl_ptr_h, htbl_ptr_d

    ! Empty arrays are never associated; c_loc needs a nonzero size
    if (size(x) .eq. 0) return

    select type (x)
    type is (integer)
       htbl_ptr_h%ptr = c_loc(x)
    type is (integer(i8))
       htbl_ptr_h%ptr = c_loc(x)
    type is (real)
       htbl_ptr_h%ptr = c_loc(x)
    type is (double precision)
       htbl_ptr_h%ptr = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    if (device_addrtbl%get(htbl_ptr_h, htbl_ptr_d) .eq. 0) then
       call device_addrtbl%remove(htbl_ptr_h)
    end if

  end subroutine device_deassociate_r1

  !> Deassociate a Fortran rank 2 array from a device pointer
  subroutine device_deassociate_r2(x)
    class(*), intent(inout), target :: x(:,:)
    type(h_cptr_t) :: htbl_ptr_h, htbl_ptr_d

    ! Empty arrays are never associated; c_loc needs a nonzero size
    if (size(x) .eq. 0) return

    select type (x)
    type is (integer)
       htbl_ptr_h%ptr = c_loc(x)
    type is (integer(i8))
       htbl_ptr_h%ptr = c_loc(x)
    type is (real)
       htbl_ptr_h%ptr = c_loc(x)
    type is (double precision)
       htbl_ptr_h%ptr = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    if (device_addrtbl%get(htbl_ptr_h, htbl_ptr_d) .eq. 0) then
       call device_addrtbl%remove(htbl_ptr_h)
    end if

  end subroutine device_deassociate_r2

  !> Deassociate a Fortran rank 3 array from a device pointer
  subroutine device_deassociate_r3(x)
    class(*), intent(inout), target :: x(:,:,:)
    type(h_cptr_t) :: htbl_ptr_h, htbl_ptr_d

    ! Empty arrays are never associated; c_loc needs a nonzero size
    if (size(x) .eq. 0) return

    select type (x)
    type is (integer)
       htbl_ptr_h%ptr = c_loc(x)
    type is (integer(i8))
       htbl_ptr_h%ptr = c_loc(x)
    type is (real)
       htbl_ptr_h%ptr = c_loc(x)
    type is (double precision)
       htbl_ptr_h%ptr = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    if (device_addrtbl%get(htbl_ptr_h, htbl_ptr_d) .eq. 0) then
       call device_addrtbl%remove(htbl_ptr_h)
    end if

  end subroutine device_deassociate_r3

  !> Deassociate a Fortran rank 4 array from a device pointer
  subroutine device_deassociate_r4(x)
    class(*), intent(inout), target :: x(:,:,:,:)
    type(h_cptr_t) :: htbl_ptr_h, htbl_ptr_d

    ! Empty arrays are never associated; c_loc needs a nonzero size
    if (size(x) .eq. 0) return

    select type (x)
    type is (integer)
       htbl_ptr_h%ptr = c_loc(x)
    type is (integer(i8))
       htbl_ptr_h%ptr = c_loc(x)
    type is (real)
       htbl_ptr_h%ptr = c_loc(x)
    type is (double precision)
       htbl_ptr_h%ptr = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    if (device_addrtbl%get(htbl_ptr_h, htbl_ptr_d) .eq. 0) then
       call device_addrtbl%remove(htbl_ptr_h)
    end if

  end subroutine device_deassociate_r4

  !> Allocate device memory backing a mapped host array
  !! @note On unified memory architectures (Metal) the device pointer
  !! aliases the host array whenever possible, such that host and
  !! device share a single allocation instead of replicating data
  subroutine device_map_common(ptr_h, x_d, s)
    type(c_ptr), intent(in) :: ptr_h
    type(c_ptr), intent(inout) :: x_d
    integer(c_size_t), intent(in) :: s

#ifdef HAVE_METAL
    if (s .eq. 0) then
       call device_sync()
       x_d = C_NULL_PTR
       return
    end if

    if (metalMap(x_d, ptr_h, s) .ne. metalSuccess) then
       call neko_error('Memory map on device failed')
    end if
#elif HAVE_HIP
    if (s .eq. 0) then
       call device_sync()
       x_d = C_NULL_PTR
       return
    end if

    if (hipMap(x_d, ptr_h, s) .ne. hipSuccess) then
       call neko_error('Memory map on device failed')
    end if
#else
    call device_alloc(x_d, s)
#endif

  end subroutine device_map_common

  !> Map a Fortran rank 1 array to a device (allocate and associate)
  subroutine device_map_r1(x, x_d, n)
    integer, intent(in) :: n
    class(*), intent(inout), target :: x(:)
    type(c_ptr), intent(inout) :: x_d
    type(c_ptr) :: ptr_h
    integer(c_size_t) :: s

    if (c_associated(x_d)) then
       call neko_error('Device pointer already associated')
    end if

    ! x_d stays null for an empty array; c_loc needs a nonzero size
    if (n .eq. 0) then
       call device_sync()
       return
    end if

    select type (x)
    type is (integer)
       s = n * int(4, c_size_t)
       ptr_h = c_loc(x)
    type is (integer(i8))
       s = n * int(8, c_size_t)
       ptr_h = c_loc(x)
    type is (real)
       s = n * int(4, c_size_t)
       ptr_h = c_loc(x)
    type is (double precision)
       s = n * int(8, c_size_t)
       ptr_h = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    call device_map_common(ptr_h, x_d, s)
    call device_associate(x, x_d, n)

  end subroutine device_map_r1

  !> Map a Fortran rank 2 array to a device (allocate and associate)
  subroutine device_map_r2(x, x_d, n)
    integer, intent(in) :: n
    class(*), intent(inout), target :: x(:,:)
    type(c_ptr), intent(inout) :: x_d
    type(c_ptr) :: ptr_h
    integer(c_size_t) :: s

    if (c_associated(x_d)) then
       call neko_error('Device pointer already associated')
    end if

    ! x_d stays null for an empty array; c_loc needs a nonzero size
    if (n .eq. 0) then
       call device_sync()
       return
    end if

    select type (x)
    type is (integer)
       s = n * int(4, c_size_t)
       ptr_h = c_loc(x)
    type is (integer(i8))
       s = n * int(8, c_size_t)
       ptr_h = c_loc(x)
    type is (real)
       s = n * int(4, c_size_t)
       ptr_h = c_loc(x)
    type is (double precision)
       s = n * int(8, c_size_t)
       ptr_h = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    call device_map_common(ptr_h, x_d, s)
    call device_associate(x, x_d, n)

  end subroutine device_map_r2

  !> Map a Fortran rank 3 array to a device (allocate and associate)
  subroutine device_map_r3(x, x_d, n)
    integer, intent(in) :: n
    class(*), intent(inout), target :: x(:,:,:)
    type(c_ptr), intent(inout) :: x_d
    type(c_ptr) :: ptr_h
    integer(c_size_t) :: s

    if (c_associated(x_d)) then
       call neko_error('Device pointer already associated')
    end if

    ! x_d stays null for an empty array; c_loc needs a nonzero size
    if (n .eq. 0) then
       call device_sync()
       return
    end if

    select type (x)
    type is (integer)
       s = n * int(4, c_size_t)
       ptr_h = c_loc(x)
    type is (integer(i8))
       s = n * int(8, c_size_t)
       ptr_h = c_loc(x)
    type is (real)
       s = n * int(4, c_size_t)
       ptr_h = c_loc(x)
    type is (double precision)
       s = n * int(8, c_size_t)
       ptr_h = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    call device_map_common(ptr_h, x_d, s)
    call device_associate(x, x_d, n)

  end subroutine device_map_r3

  !> Map a Fortran rank 4 array to a device (allocate and associate)
  subroutine device_map_r4(x, x_d, n)
    integer, intent(in) :: n
    class(*), intent(inout), target :: x(:,:,:,:)
    type(c_ptr), intent(inout) :: x_d
    type(c_ptr) :: ptr_h
    integer(c_size_t) :: s

    if (c_associated(x_d)) then
       call neko_error('Device pointer already associated')
    end if

    ! x_d stays null for an empty array; c_loc needs a nonzero size
    if (n .eq. 0) then
       call device_sync()
       return
    end if

    select type (x)
    type is (integer)
       s = n * int(4, c_size_t)
       ptr_h = c_loc(x)
    type is (integer(i8))
       s = n * int(8, c_size_t)
       ptr_h = c_loc(x)
    type is (real)
       s = n * int(4, c_size_t)
       ptr_h = c_loc(x)
    type is (double precision)
       s = n * int(8, c_size_t)
       ptr_h = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    call device_map_common(ptr_h, x_d, s)
    call device_associate(x, x_d, n)

  end subroutine device_map_r4

  !> Unmap a Fortran rank 1 array from a device (deassociate and free)
  subroutine device_unmap_r1(x, x_d)
    class(*), intent(inout), target :: x(:)
    type(c_ptr), intent(inout) :: x_d
    type(c_ptr) :: dev
    logical :: mapped

    ! Whether dev has a non-null address, meaning that x is mapped.
    mapped = device_associated(x)

    ! Repeated calls to this routine do nothing
    if ((.not. mapped) .and. (.not. c_associated(x_d))) then
       return
    end if

    ! Device pointer associated with x, should be same as x_d if mapped
    if (mapped) then
       dev = device_get_ptr(x)
    else
       dev = c_null_ptr
    end if

    ! Error if:
    ! 1) x is not mapped to a device pointer, but x_d is not null.
    ! 2) x_d is not a valid pointer, but x is mapped to some pointer.
    ! 3) x is mapped to a device pointer that is not x_d.
    if ((.not. mapped) .or. (.not. c_associated(x_d)) .or. &
         (.not. c_associated(dev, x_d))) then
       call neko_error('Inconsistent host/device mapping state in ' // &
            'device_unmap')
    end if

    call device_deassociate(x)
    call device_free(x_d)

  end subroutine device_unmap_r1

  !> Unmap a Fortran rank 2 array from a device (deassociate and free)
  subroutine device_unmap_r2(x, x_d)
    class(*), intent(inout), target :: x(:,:)
    type(c_ptr), intent(inout) :: x_d
    type(c_ptr) :: dev
    logical :: mapped

    ! Whether dev has a non-null address, meaning that x is mapped.
    mapped = device_associated(x)

    ! Repeated calls to this routine do nothing
    if ((.not. mapped) .and. (.not. c_associated(x_d))) then
       return
    end if

    ! Device pointer associated with x, should be same as x_d if mapped
    if (mapped) then
       dev = device_get_ptr(x)
    else
       dev = c_null_ptr
    end if

    ! Error if:
    ! 1) x is not mapped to a device pointer, but x_d is not null.
    ! 2) x_d is not a valid pointer, but x is mapped to some pointer.
    ! 3) x is mapped to a device pointer that is not x_d.
    if ((.not. mapped) .or. (.not. c_associated(x_d)) .or. &
         (.not. c_associated(dev, x_d))) then
       call neko_error('Inconsistent host/device mapping state in ' // &
            'device_unmap')
    end if

    call device_deassociate(x)
    call device_free(x_d)

  end subroutine device_unmap_r2

  !> Unmap a Fortran rank 3 array from a device (deassociate and free)
  subroutine device_unmap_r3(x, x_d)
    class(*), intent(inout), target :: x(:,:,:)
    type(c_ptr), intent(inout) :: x_d
    type(c_ptr) :: dev
    logical :: mapped

    ! Whether dev has a non-null address, meaning that x is mapped.
    mapped = device_associated(x)

    ! Repeated calls to this routine do nothing
    if ((.not. mapped) .and. (.not. c_associated(x_d))) then
       return
    end if

    ! Device pointer associated with x, should be same as x_d if mapped
    if (mapped) then
       dev = device_get_ptr(x)
    else
       dev = c_null_ptr
    end if

    ! Error if:
    ! 1) x is not mapped to a device pointer, but x_d is not null.
    ! 2) x_d is not a valid pointer, but x is mapped to some pointer.
    ! 3) x is mapped to a device pointer that is not x_d.
    if ((.not. mapped) .or. (.not. c_associated(x_d)) .or. &
         (.not. c_associated(dev, x_d))) then
       call neko_error('Inconsistent host/device mapping state in ' // &
            'device_unmap')
    end if

    call device_deassociate(x)
    call device_free(x_d)

  end subroutine device_unmap_r3

  !> Unmap a Fortran rank 4 array from a device (deassociate and free)
  subroutine device_unmap_r4(x, x_d)
    class(*), intent(inout), target :: x(:,:,:,:)
    type(c_ptr), intent(inout) :: x_d
    type(c_ptr) :: dev
    logical :: mapped

    ! Whether dev has a non-null address, meaning that x is mapped.
    mapped = device_associated(x)

    ! Repeated calls to this routine do nothing
    if ((.not. mapped) .and. (.not. c_associated(x_d))) then
       return
    end if

    ! Device pointer associated with x, should be same as x_d if mapped
    if (mapped) then
       dev = device_get_ptr(x)
    else
       dev = c_null_ptr
    end if

    ! Error if:
    ! 1) x is not mapped to a device pointer, but x_d is not null.
    ! 2) x_d is not a valid pointer, but x is mapped to some pointer.
    ! 3) x is mapped to a device pointer that is not x_d.
    if ((.not. mapped) .or. (.not. c_associated(x_d)) .or. &
         (.not. c_associated(dev, x_d))) then
       call neko_error('Inconsistent host/device mapping state in ' // &
            'device_unmap')
    end if

    call device_deassociate(x)
    call device_free(x_d)

  end subroutine device_unmap_r4

  !> Check if a Fortran rank 1 array is assoicated with a device pointer
  function device_associated_r1(x) result(assoc)
    class(*), intent(inout), target :: x(:)
    type(h_cptr_t) :: htbl_ptr_h, htbl_ptr_d
    logical :: assoc

    ! Empty arrays are never associated; c_loc needs a nonzero size
    if (size(x) .eq. 0) then
       assoc = .false.
       return
    end if

    select type (x)
    type is (integer)
       htbl_ptr_h%ptr = c_loc(x)
    type is (integer(i8))
       htbl_ptr_h%ptr = c_loc(x)
    type is (real)
       htbl_ptr_h%ptr = c_loc(x)
    type is (double precision)
       htbl_ptr_h%ptr = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    if (device_addrtbl%get(htbl_ptr_h, htbl_ptr_d) .eq. 0) then
       assoc = .true.
    else
       assoc = .false.
    end if

  end function device_associated_r1

  !> Check if a Fortran rank 2 array is assoicated with a device pointer
  function device_associated_r2(x) result(assoc)
    class(*), intent(inout), target :: x(:,:)
    type(h_cptr_t) :: htbl_ptr_h, htbl_ptr_d
    logical :: assoc

    ! Empty arrays are never associated; c_loc needs a nonzero size
    if (size(x) .eq. 0) then
       assoc = .false.
       return
    end if

    select type (x)
    type is (integer)
       htbl_ptr_h%ptr = c_loc(x)
    type is (integer(i8))
       htbl_ptr_h%ptr = c_loc(x)
    type is (real)
       htbl_ptr_h%ptr = c_loc(x)
    type is (double precision)
       htbl_ptr_h%ptr = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    if (device_addrtbl%get(htbl_ptr_h, htbl_ptr_d) .eq. 0) then
       assoc = .true.
    else
       assoc = .false.
    end if

  end function device_associated_r2

  !> Check if a Fortran rank 3 array is assoicated with a device pointer
  function device_associated_r3(x) result(assoc)
    class(*), intent(inout), target :: x(:,:,:)
    type(h_cptr_t) :: htbl_ptr_h, htbl_ptr_d
    logical :: assoc

    ! Empty arrays are never associated; c_loc needs a nonzero size
    if (size(x) .eq. 0) then
       assoc = .false.
       return
    end if

    select type (x)
    type is (integer)
       htbl_ptr_h%ptr = c_loc(x)
    type is (integer(i8))
       htbl_ptr_h%ptr = c_loc(x)
    type is (real)
       htbl_ptr_h%ptr = c_loc(x)
    type is (double precision)
       htbl_ptr_h%ptr = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    if (device_addrtbl%get(htbl_ptr_h, htbl_ptr_d) .eq. 0) then
       assoc = .true.
    else
       assoc = .false.
    end if

  end function device_associated_r3

  !> Check if a Fortran rank 4 array is assoicated with a device pointer
  function device_associated_r4(x) result(assoc)
    class(*), intent(inout), target :: x(:,:,:,:)
    type(h_cptr_t) :: htbl_ptr_h, htbl_ptr_d
    logical :: assoc

    ! Empty arrays are never associated; c_loc needs a nonzero size
    if (size(x) .eq. 0) then
       assoc = .false.
       return
    end if

    select type (x)
    type is (integer)
       htbl_ptr_h%ptr = c_loc(x)
    type is (integer(i8))
       htbl_ptr_h%ptr = c_loc(x)
    type is (real)
       htbl_ptr_h%ptr = c_loc(x)
    type is (double precision)
       htbl_ptr_h%ptr = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    if (device_addrtbl%get(htbl_ptr_h, htbl_ptr_d) .eq. 0) then
       assoc = .true.
    else
       assoc = .false.
    end if

  end function device_associated_r4

  !> Return the device pointer for an associated Fortran rank 1 array
  function device_get_ptr_r1(x)
    class(*), intent(in), target :: x(:)
    type(h_cptr_t) :: htbl_ptr_h, htbl_ptr_d
    type(c_ptr) :: device_get_ptr_r1

    device_get_ptr_r1 = C_NULL_PTR

    ! Empty arrays map to a null pointer; c_loc needs a nonzero size
    if (size(x) .eq. 0) return

    select type (x)
    type is (integer)
       htbl_ptr_h%ptr = c_loc(x)
    type is (integer(i8))
       htbl_ptr_h%ptr = c_loc(x)
    type is (real)
       htbl_ptr_h%ptr = c_loc(x)
    type is (double precision)
       htbl_ptr_h%ptr = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    if (device_addrtbl%get(htbl_ptr_h, htbl_ptr_d) .eq. 0) then
       device_get_ptr_r1 = htbl_ptr_d%ptr
    else
       call neko_error('Array not associated with device')
    end if
  end function device_get_ptr_r1

  !> Return the device pointer for an associated Fortran rank 2 array
  function device_get_ptr_r2(x)
    class(*), intent(in), target :: x(:,:)
    type(h_cptr_t) :: htbl_ptr_h, htbl_ptr_d
    type(c_ptr) :: device_get_ptr_r2

    device_get_ptr_r2 = C_NULL_PTR

    ! Empty arrays map to a null pointer; c_loc needs a nonzero size
    if (size(x) .eq. 0) return

    select type (x)
    type is (integer)
       htbl_ptr_h%ptr = c_loc(x)
    type is (integer(i8))
       htbl_ptr_h%ptr = c_loc(x)
    type is (real)
       htbl_ptr_h%ptr = c_loc(x)
    type is (double precision)
       htbl_ptr_h%ptr = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    if (device_addrtbl%get(htbl_ptr_h, htbl_ptr_d) .eq. 0) then
       device_get_ptr_r2 = htbl_ptr_d%ptr
    else
       call neko_error('Array not associated with device')
    end if
  end function device_get_ptr_r2

  !> Return the device pointer for an associated Fortran rank 3 array
  function device_get_ptr_r3(x)
    class(*), intent(in), target :: x(:,:,:)
    type(h_cptr_t) :: htbl_ptr_h, htbl_ptr_d
    type(c_ptr) :: device_get_ptr_r3

    device_get_ptr_r3 = C_NULL_PTR

    ! Empty arrays map to a null pointer; c_loc needs a nonzero size
    if (size(x) .eq. 0) return

    select type (x)
    type is (integer)
       htbl_ptr_h%ptr = c_loc(x)
    type is (integer(i8))
       htbl_ptr_h%ptr = c_loc(x)
    type is (real)
       htbl_ptr_h%ptr = c_loc(x)
    type is (double precision)
       htbl_ptr_h%ptr = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    if (device_addrtbl%get(htbl_ptr_h, htbl_ptr_d) .eq. 0) then
       device_get_ptr_r3 = htbl_ptr_d%ptr
    else
       call neko_error('Array not associated with device')
    end if
  end function device_get_ptr_r3

  !> Return the device pointer for an associated Fortran rank 4 array
  function device_get_ptr_r4(x)
    class(*), intent(in), target :: x(:,:,:,:)
    type(h_cptr_t) :: htbl_ptr_h, htbl_ptr_d
    type(c_ptr) :: device_get_ptr_r4

    device_get_ptr_r4 = C_NULL_PTR

    ! Empty arrays map to a null pointer; c_loc needs a nonzero size
    if (size(x) .eq. 0) return

    select type (x)
    type is (integer)
       htbl_ptr_h%ptr = c_loc(x)
    type is (integer(i8))
       htbl_ptr_h%ptr = c_loc(x)
    type is (real)
       htbl_ptr_h%ptr = c_loc(x)
    type is (double precision)
       htbl_ptr_h%ptr = c_loc(x)
    class default
       call neko_error('Unknown Fortran type')
    end select

    if (device_addrtbl%get(htbl_ptr_h, htbl_ptr_d) .eq. 0) then
       device_get_ptr_r4 = htbl_ptr_d%ptr
    else
       call neko_error('Array not associated with device')
    end if
  end function device_get_ptr_r4

  !> Synchronize the device
  subroutine device_sync_device()
#ifdef HAVE_HIP
    if (hipDeviceSynchronize() .ne. hipSuccess) then
       call neko_error('Error during device sync')
    end if
#elif HAVE_CUDA
    if (cudaDeviceSynchronize() .ne. cudaSuccess) then
       call neko_error('Error during device sync')
    end if
#elif HAVE_OPENCL
    if (clFinish(glb_cmd_queue) .ne. CL_SUCCESS) then
       call neko_error('Error during device sync')
    end if
#elif HAVE_METAL
    if (metalDeviceSynchronize() .ne. metalSuccess) then
       call neko_error('Error during device sync')
    end if
#endif
  end subroutine device_sync_device

  !> Synchronize a device stream
  subroutine device_sync_stream(stream)
    type(c_ptr), intent(in) :: stream
#ifdef HAVE_HIP
    if (hipStreamSynchronize(stream) .ne. hipSuccess) then
       call neko_error('Error during stream sync')
    end if
#elif HAVE_CUDA
    if (cudaStreamSynchronize(stream) .ne. cudaSuccess) then
       call neko_error('Error during stream sync')
    end if
#elif HAVE_OPENCL
    if (clFinish(stream) .ne. CL_SUCCESS) then
       call neko_error('Error during stream sync')
    end if
#elif HAVE_METAL
    if (metalStreamSynchronize(stream) .ne. metalSuccess) then
       call neko_error('Error during stream sync')
    end if
#endif
  end subroutine device_sync_stream

  !> Create a device stream/command queue
  subroutine device_stream_create(stream, flags)
    type(c_ptr), intent(inout) :: stream
    integer, optional :: flags
    integer :: ierr
#ifdef HAVE_HIP
    if (present(flags)) then
       if (hipStreamCreateWithFlags(stream, flags) .ne. hipSuccess) then
          call neko_error('Error during stream create (w. flags)')
       end if
    else
       if (hipStreamCreate(stream) .ne. hipSuccess) then
          call neko_error('Error during stream create')
       end if
    end if
#elif HAVE_CUDA
    if (present(flags)) then
       if (cudaStreamCreateWithFlags(stream, flags) .ne. cudaSuccess) then
          call neko_error('Error during stream create (w. flags)')
       end if
    else
       if (cudaStreamCreate(stream) .ne. cudaSuccess) then
          call neko_error('Error during stream create')
       end if
    end if
#elif HAVE_OPENCL
    stream = clCreateCommandQueue(glb_ctx, glb_device_id, 0_i8, ierr)
    if (ierr .ne. CL_SUCCESS) then
       call neko_error('Error during stream create')
    end if
#elif HAVE_METAL
    if (metalStreamCreate(stream) .ne. metalSuccess) then
       call neko_error('Error during stream create')
    end if
#endif
  end subroutine device_stream_create

  !> Create a device stream/command queue with priority
  subroutine device_stream_create_with_priority(stream, flags, prio)
    type(c_ptr), intent(inout) :: stream
    integer, intent(in) :: flags, prio
#ifdef HAVE_HIP
    if (hipStreamCreateWithPriority(stream, flags, prio) .ne. hipSuccess) then
       call neko_error('Error during stream create (w. priority)')
    end if
#elif HAVE_CUDA
    if (cudaStreamCreateWithPriority(stream, flags, prio) .ne. cudaSuccess) then
       call neko_error('Error during stream create (w. priority)')
    end if
#elif HAVE_OPENCL
    call neko_error('Not implemented yet')
#elif HAVE_METAL
    ! Metal command queues have no priority, create a plain queue
    if (metalStreamCreate(stream) .ne. metalSuccess) then
       call neko_error('Error during stream create (w. priority)')
    end if
#endif
  end subroutine device_stream_create_with_priority

  !> Destroy a device stream/command queue
  subroutine device_stream_destroy(stream)
    type(c_ptr), intent(inout) :: stream
#ifdef HAVE_HIP
    if (hipStreamDestroy(stream) .ne. hipSuccess) then
       call neko_error('Error during stream destroy')
    end if
#elif HAVE_CUDA
    if (cudaStreamDestroy(stream) .ne. cudaSuccess) then
       call neko_error('Error during stream destroy')
    end if
#elif HAVE_OPENCL
    if (clReleaseCommandQueue(stream) .ne. CL_SUCCESS) then
       call neko_error('Error during stream destroy')
    end if
#elif HAVE_METAL
    if (metalStreamDestroy(stream) .ne. metalSuccess) then
       call neko_error('Error during stream destroy')
    end if
#endif
  end subroutine device_stream_destroy

  !> Synchronize a device stream with an event
  subroutine device_stream_wait_event(stream, event, flags)
    type(c_ptr), intent(in) :: stream
    type(c_ptr), target, intent(in) :: event
    integer :: flags
#ifdef HAVE_HIP
    if (hipStreamWaitEvent(stream, event, flags) .ne. hipSuccess) then
       call neko_error('Error during stream sync')
    end if
#elif HAVE_CUDA
    if (cudaStreamWaitEvent(stream, event, flags) .ne. cudaSuccess) then
       call neko_error('Error during stream sync')
    end if
#elif HAVE_OPENCL
    if (clEnqueueBarrier(stream) .ne. CL_SUCCESS) then
       call neko_error('Error during barrier')
    end if
    if (clEnqueueWaitForEvents(stream, 1, c_loc(event)) .ne. CL_SUCCESS) then
       call neko_error('Error during stream sync')
    end if
#elif HAVE_METAL
    if (metalStreamWaitEvent(stream, event) .ne. metalSuccess) then
       call neko_error('Error during stream sync')
    end if
#endif
  end subroutine device_stream_wait_event

  !> Start device profiling
  subroutine device_profiler_start()
#if HAVE_CUDA
    if (cudaProfilerStart() .ne. cudaSuccess) then
       call neko_error('Error starting profiler')
    end if
#endif
  end subroutine device_profiler_start

  !> Stop device profiling
  subroutine device_profiler_stop()
#if HAVE_CUDA
    if (cudaProfilerStop() .ne. cudaSuccess) then
       call neko_error('Error stopping profiler')
    end if
#endif
  end subroutine device_profiler_stop

  !> Create a device event queue
  subroutine device_event_create(event, flags)
    type(c_ptr), intent(inout) :: event
    integer, optional :: flags
    integer :: ierr
#ifdef HAVE_HIP
    if (present(flags)) then
       if (hipEventCreateWithFlags(event, flags) .ne. hipSuccess) then
          call neko_error('Error during event create (w. flags)')
       end if
    else
       if (hipEventCreate(event) .ne. hipSuccess) then
          call neko_error('Error during event create')
       end if
    end if
#elif HAVE_CUDA
    if (present(flags)) then
       if (cudaEventCreateWithFlags(event, flags) .ne. cudaSuccess) then
          call neko_error('Error during event create (w. flags)')
       end if
    else
       if (cudaEventCreate(event) .ne. cudaSuccess) then
          call neko_error('Error during event create')
       end if
    end if
#elif HAVE_OPENCL
    event = C_NULL_PTR
#elif HAVE_METAL
    if (metalEventCreate(event) .ne. metalSuccess) then
       call neko_error('Error during event create')
    end if
#endif
  end subroutine device_event_create

  !> Destroy a device event
  subroutine device_event_destroy(event)
    type(c_ptr), intent(inout) :: event
#ifdef HAVE_HIP
    if (hipEventDestroy(event) .ne. hipSuccess) then
       call neko_error('Error during event destroy')
    end if
#elif HAVE_CUDA
    if (cudaEventDestroy(event) .ne. cudaSuccess) then
       call neko_error('Error during event destroy')
    end if
#elif HAVE_OPENCL
    event = C_NULL_PTR
#elif HAVE_METAL
    if (metalEventDestroy(event) .ne. metalSuccess) then
       call neko_error('Error during event destroy')
    end if
    event = C_NULL_PTR
#endif
  end subroutine device_event_destroy

  !> Record a device event
  subroutine device_event_record(event, stream)
    type(c_ptr), target, intent(in) :: event
    type(c_ptr), intent(in) :: stream
#ifdef HAVE_HIP
    if (hipEventRecord(event, stream) .ne. hipSuccess) then
       call neko_error('Error recording an event')
    end if
#elif HAVE_CUDA
    if (cudaEventRecord(event, stream) .ne. cudaSuccess) then
       call neko_error('Error recording an event')
    end if
#elif HAVE_OPENCL
    if (clEnqueueMarker(stream, c_loc(event)) .ne. CL_SUCCESS) then
       call neko_error('Error recording an event')
    end if
#elif HAVE_METAL
    if (metalEventRecord(event, stream) .ne. metalSuccess) then
       call neko_error('Error recording an event')
    end if
#endif
  end subroutine device_event_record

  !> Synchronize an event
  subroutine device_event_sync(event)
    type(c_ptr), target, intent(in) :: event
#ifdef HAVE_HIP
    if (hipEventSynchronize(event) .ne. hipSuccess) then
       call neko_error('Error during event sync')
    end if
#elif HAVE_CUDA
    if (cudaEventSynchronize(event) .ne. cudaSuccess) then
       call neko_error('Error during event sync')
    end if
#elif HAVE_OPENCL
    if (c_associated(event)) then
       if (clWaitForEvents(1, c_loc(event)) .ne. CL_SUCCESS) then
          call neko_error('Error during event sync')
       end if
    end if
#elif HAVE_METAL
    if (c_associated(event)) then
       if (metalEventSynchronize(event) .ne. metalSuccess) then
          call neko_error('Error during event sync')
       end if
    end if
#endif
  end subroutine device_event_sync

end module device

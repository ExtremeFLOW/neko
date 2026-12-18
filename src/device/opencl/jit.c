/*
 Copyright (c) 2021-2024, The Neko Authors
 All rights reserved.

 Redistribution and use in source and binary forms, with or without
 modification, are permitted provided that the following conditions
 are met:

   * Redistributions of source code must retain the above copyright
     notice, this list of conditions and the following disclaimer.

   * Redistributions in binary form must reproduce the above
     copyright notice, this list of conditions and the following
     disclaimer in the documentation and/or other materials provided
     with the distribution.

   * Neither the name of the authors nor the names of its
     contributors may be used to endorse or promote products derived
     from this software without specific prior written permission.

 THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
 "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
 LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
 FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
 COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
 INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
 BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
 LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
 CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
 LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
 ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
 POSSIBILITY OF SUCH DAMAGE.
*/

#ifdef __APPLE__
#include <OpenCL/cl.h>
#else
#include <CL/cl.h>
#endif

#include <stdio.h>
#include <stdlib.h>
#include <device/device_config.h>
#include <device/opencl/check.h>


/**
 * JIT compile OpenCL kernels
 */
void opencl_kernel_jit(const char *kernel, cl_program *program)
{
  cl_int err;
  cl_ulong local_mem;
  char options[64];

  (*program) = clCreateProgramWithSource((cl_context) glb_ctx, 1,
                                           &kernel, NULL, &err);
  CL_CHECK(err);

  /* Kernels that keep a whole element in work-group local memory are
     left out of the build at orders where they would not fit on the
     device, see the instantiation lists in the kernel sources. */
  CL_CHECK(clGetDeviceInfo((cl_device_id) glb_device_id,
                           CL_DEVICE_LOCAL_MEM_SIZE, sizeof(cl_ulong),
                           &local_mem, NULL));
  snprintf(options, sizeof(options), "-D NEKO_LOCAL_MEM_REALS=%lu",
           (unsigned long) (local_mem / sizeof(real)));

  err = clBuildProgram((*program), 1, (cl_device_id *) &glb_device_id,
                       options, NULL, NULL);

  if (err == CL_BUILD_PROGRAM_FAILURE) {
    size_t log_size;
    clGetProgramBuildInfo((*program), glb_device_id,
                          CL_PROGRAM_BUILD_LOG, 0, NULL, &log_size);

    char *log = (char *) malloc(log_size);

    clGetProgramBuildInfo((*program), glb_device_id,
                          CL_PROGRAM_BUILD_LOG, log_size, log, NULL);

    fprintf(stderr, "%s\n", log);
    free(log);

  }
  
}

/**
 * Check if a kernel is part of a program
 * @note A kernel is missing if it was left out of the build for needing
 * more work-group local memory than the device provides.
 */
int opencl_kernel_exists(cl_program program, const char *name)
{
  cl_int err;
  cl_kernel kernel = clCreateKernel(program, name, &err);

  if (err == CL_INVALID_KERNEL_NAME)
    return 0;

  CL_CHECK(err);
  CL_CHECK(clReleaseKernel(kernel));
  return 1;
}

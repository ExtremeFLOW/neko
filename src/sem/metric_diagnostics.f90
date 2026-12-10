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
!> Implements `metric_diagnostics_t`.
module metric_diagnostics
  use comm, only : NEKO_COMM
  use logger, only : neko_log, LOG_SIZE
  use math, only : glmax, NEKO_EPS, NEKO_EPS_SP, eig_sym2, eig_sym3
  use mpi_f08, only : MPI_Allreduce, MPI_INTEGER, MPI_SUM
  use num_types, only : rp, sp, dp
  implicit none
  private

  !> Largest metric condition number for which single precision *arithmetic*
  !! on the geometric factors \f$ G_{ij} \f$ is considered safe, i.e. an
  !! \a rp = \a sp build.
  !!
  !! The hard limit is \f$ 1/\epsilon_{sp} \approx 1.7\times 10^{7} \f$, past
  !! which the smallest eigendirection of the metric is lost in the quadratic
  !! form and the element operator can lose positive definiteness. This keeps
  !! three orders of margin, which accepts isotropic, graded and channel
  !! interior meshes and rejects wall resolved ones; at the threshold itself
  !! the element operator already carries a relative error of order
  !! \f$ \epsilon_{sp}\kappa(G) \sim 10^{-3} \f$.
  !!
  !! This threshold is about definiteness margin and is used only for the
  !! warning in compute(). Whether reduced precision is
  !! *accurate* enough on a given mesh is a separate question, answered by
  !! NEKO_METRIC_PERTURB_MAX and sp_safe.
  real(kind=rp), public, parameter :: NEKO_METRIC_COND_SP = 1.0e4_rp

  !> Largest predicted relative perturbation of the element Helmholtz
  !! operator, in its own energy norm, for which single precision geometric
  !! factors are considered safe.
  !!
  !! The two metric condition numbers do not compete for a single threshold:
  !! they are multiplied by different unit roundoffs. Rounding
  !! \f$ G_{ij} \f$ for *storage* is a componentwise relative perturbation,
  !! and once the diagonal scaling in \f$ G = \Delta C \Delta \f$ cancels it
  !! contributes \f$ \epsilon_{store}\kappa(C) \f$ -- element skew only.
  !! *Accumulating* \f$ D^T G D \f$ loses the smallest eigendirection of the
  !! metric and contributes \f$ \epsilon_{accum}\kappa(G) \f$ -- aspect ratio
  !! squared. So the estimate is additive,
  !!
  !! \f[ \delta \approx \epsilon_{store}\kappa(C)
  !!                  + \epsilon_{accum}\kappa(G), \f]
  !!
  !! which needs no test on the build: an all double build is limited by
  !! neither term until \f$ \kappa(G) \sim 10^{13} \f$, a double build
  !! holding \f$ G_{ij} \f$ in single is limited by skew, and an
  !! \a rp = \a sp build is limited by aspect ratio, as it should be.
  !!
  !! At \f$ 10^{-5} \f$ the storage term alone admits \f$ \kappa(C) \f$ up to
  !! about 84, i.e. element edges down to roughly \f$ 12^\circ \f$ apart,
  !! which is every mesh that is not close to degenerate. A well resolved
  !! double precision run whose discretisation error is smaller than this may
  !! want it tighter; compute() logs the estimate itself every
  !! run, so the value on a given mesh can be read rather than guessed, and
  !! reports when it is exceeded.
  !!
  !! @note The storage term is a genuine bound. The accumulation term is a
  !! bound up to a modest \f$ O(l_x) \f$ constant -- measured about 4 at
  !! \f$ l_x = 6 \f$ -- so leave margin.
  real(kind=rp), public, parameter :: NEKO_METRIC_PERTURB_MAX = 1.0e-5_rp

  !> Conditioning diagnostics of the geometric factors \f$ G_{ij} \f$ of a
  !! mesh. Set by compute().
  type, public :: metric_diagnostics_t
     !> Largest condition number of the metric tensor over the mesh, global
     !! across ranks. Zero until compute() has been called.
     !! Governs single precision arithmetic, see NEKO_METRIC_COND_SP.
     real(kind=rp) :: cond = 0.0_rp
     !> Largest condition number of the Jacobi scaled metric tensor
     !! \f$ C_{ij} = G_{ij}/\sqrt{G_{ii}G_{jj}} \f$ over the mesh, global
     !! across ranks. Zero until compute() has been called.
     !! Unlike cond this is independent of the element aspect ratio,
     !! and it is the term that governs single precision *storage*; it enters
     !! perturb weighted by the storage roundoff.
     real(kind=rp) :: scaled_cond = 0.0_rp
     !> Quadrature points whose metric tensor is not positive definite, i.e.
     !! degenerate or inverted elements. Global across ranks.
     integer :: degenerate = 0
     !> Predicted relative perturbation of the element Helmholtz operator, in
     !! its own energy norm, from holding \f$ G_{ij} \f$ in single precision
     !! and accumulating in \a rp, i.e.
     !! \f$ \epsilon_{sp}\kappa(C) + \epsilon_{rp}\kappa(G) \f$. Zero until
     !! compute() has been called. See NEKO_METRIC_PERTURB_MAX.
     real(kind=rp) :: perturb = 0.0_rp
     !> Whether single precision geometric factors are safe on this mesh,
     !! i.e. perturb <= NEKO_METRIC_PERTURB_MAX and no degenerate
     !! points. Because perturb carries the accumulation term as well
     !! as the storage term, this is correct on an \a rp = \a sp build as
     !! well as on a double precision build holding \f$ G_{ij} \f$ in single.
     !! A reduced precision storage path should gate on this flag and report
     !! its own decision. compute() logs the flag every run
     !! beside the two condition numbers and the estimate that produce it, and
     !! warns separately -- on definiteness grounds -- when a single precision
     !! build trips NEKO_METRIC_COND_SP.
     logical :: sp_safe = .false.
   contains
     !> Compute the diagnostics from the geometric factors and log them.
     procedure, pass(this) :: compute => metric_diagnostics_compute
  end type metric_diagnostics_t

contains

  !> Compute the metric tensor condition numbers over the mesh
  !!
  !! The stored geometric factors are \f$ G = w_3 J M \f$, where \f$ M \f$ is
  !! the metric matrix at a quadrature point. Both \f$ w_3 \f$ and the Jacobian
  !! are scalar multipliers, so \f$ \kappa(G) = \kappa(M) \f$ and the condition
  !! number of the stored \f$ G_{ij} \f$ is a pure property of the element
  !! geometry.
  !!
  !! Two numbers are computed, because reduced precision *arithmetic* and
  !! reduced precision *storage* are limited by different properties of the
  !! element.
  !!
  !! cond is \f$ \kappa(G) \f$ and it governs the arithmetic. Applying
  !! \f$ D^T G D \f$ in precision \f$ \epsilon \f$ accumulates a quadratic
  !! form whose smallest eigendirection contributes a term of relative size
  !! \f$ 1/\kappa(G) \f$, which is lost once
  !! \f$ \kappa(G) \gtrsim 1/\epsilon \f$: about \f$ 1.7\times 10^{7} \f$ in
  !! single precision against \f$ 9\times 10^{15} \f$ in double. Below that
  !! the error grows as \f$ \epsilon\kappa(G) \f$; past it the local operator
  !! can turn indefinite and a Krylov solve breaks down rather than
  !! degrading. \f$ \kappa(G) \f$ grows as the square of the element aspect
  !! ratio, so a wall resolved boundary layer can approach the single
  !! precision limit while remaining ten orders clear of the double precision
  !! one. The single precision warning below is keyed on it.
  !!
  !! scaled_cond is \f$ \kappa(C) \f$ for the Jacobi scaled metric
  !! \f$ C_{ij} = G_{ij}/\sqrt{G_{ii}G_{jj}} \f$, the matrix of cosines
  !! between the contravariant basis vectors, and it governs storage.
  !! Rounding \f$ G_{ij} \f$ to a lower precision is a componentwise
  !! *relative* perturbation, so writing \f$ G = \Delta C \Delta \f$ with
  !! \f$ \Delta = \mathrm{diag}(\sqrt{G_{ii}}) \f$ the diagonal scaling
  !! passes through the rounding unchanged and cancels in every quadratic
  !! form. What remains bounds the relative perturbation of the element
  !! operator in its own energy norm by \f$ \epsilon\kappa(C) \f$,
  !! independent of the aspect ratio, of \f$ \kappa(G) \f$, of h and of the
  !! polynomial order: element stretching is invisible to storage rounding
  !! and only skew matters. Definiteness survives while
  !! \f$ \lambda_{min}(C) > 3\epsilon \f$, which in two dimensions means
  !! element edges more than about \f$ 0.02^\circ \f$ from parallel, so for
  !! storage this is a degenerate element test rather than an aspect ratio
  !! limit.
  !!
  !! The two combine *additively* rather than as a pair of thresholds,
  !! because they are multiplied by different unit roundoffs -- that of the
  !! precision \f$ G_{ij} \f$ is held in, and that of the precision the
  !! contraction accumulates in. perturb reports
  !! \f$ \epsilon_{sp}\kappa(C) + \epsilon_{rp}\kappa(G) \f$, the predicted
  !! relative perturbation of the element operator were the factors held in
  !! single precision, and sp_safe thresholds that against
  !! NEKO_METRIC_PERTURB_MAX. Gating on \f$ \kappa(G) \f$ alone is
  !! conservative by the square of the aspect ratio on a double precision
  !! build; gating on \f$ \kappa(C) \f$ alone would call an \a rp = \a sp
  !! build safe on a wall resolved mesh, which it is not.
  !! @param G11 Geometric factors \f$ G_{11} \f$, on the host.
  !! @param G22 Geometric factors \f$ G_{22} \f$, on the host.
  !! @param G33 Geometric factors \f$ G_{33} \f$, on the host.
  !! @param G12 Geometric factors \f$ G_{12} \f$, on the host.
  !! @param G13 Geometric factors \f$ G_{13} \f$, on the host.
  !! @param G23 Geometric factors \f$ G_{23} \f$, on the host.
  !! @param gdim Geometric dimension of the mesh.
  subroutine metric_diagnostics_compute(this, G11, G22, G33, G12, G13, G23, &
       gdim)
    class(metric_diagnostics_t), intent(inout) :: this
    real(kind=rp), intent(in) :: G11(:,:,:,:), G22(:,:,:,:), G33(:,:,:,:)
    real(kind=rp), intent(in) :: G12(:,:,:,:), G13(:,:,:,:), G23(:,:,:,:)
    integer, intent(in) :: gdim
    real(kind=dp) :: e1, e2, e3, scal
    real(kind=dp) :: c1, c2, c3, c12, c13, c23
    real(kind=rp) :: kmax, kcmax, tmp(1)
    integer :: i, j, k, e, ndeg, ndeg_glb, ierr
    character(len=LOG_SIZE) :: log_buf

    kmax = 0.0_rp
    kcmax = 0.0_rp
    ndeg = 0

    do e = 1, size(G11, 4)
       do k = 1, size(G11, 3)
          do j = 1, size(G11, 2)
             do i = 1, size(G11, 1)

                ! Scale out the magnitude before the eigenvalue solve; the
                ! condition number is invariant under it and w3*J spans a
                ! wide range within an element
                scal = max(abs(real(G11(i,j,k,e), dp)), &
                     abs(real(G22(i,j,k,e), dp)))
                scal = max(scal, abs(real(G33(i,j,k,e), dp)))
                scal = max(scal, abs(real(G12(i,j,k,e), dp)))
                scal = max(scal, abs(real(G13(i,j,k,e), dp)))
                scal = max(scal, abs(real(G23(i,j,k,e), dp)))

                if (scal .le. 0.0_dp) then
                   ndeg = ndeg + 1
                   cycle
                end if

                if (gdim .eq. 2) then
                   call eig_sym2(real(G11(i,j,k,e), dp) / scal, &
                        real(G22(i,j,k,e), dp) / scal, &
                        real(G12(i,j,k,e), dp) / scal, e1, e3)
                else
                   call eig_sym3(real(G11(i,j,k,e), dp) / scal, &
                        real(G22(i,j,k,e), dp) / scal, &
                        real(G33(i,j,k,e), dp) / scal, &
                        real(G12(i,j,k,e), dp) / scal, &
                        real(G13(i,j,k,e), dp) / scal, &
                        real(G23(i,j,k,e), dp) / scal, e1, e2, e3)
                end if

                if (e3 .le. 0.0_dp) then
                   ndeg = ndeg + 1
                else
                   kmax = max(kmax, real(e1 / e3, rp))

                   ! Jacobi scale the metric: C_ij = G_ij/sqrt(G_ii G_jj).
                   ! kappa(C) is what bounds the effect of rounding G to a
                   ! lower precision, and unlike kappa(G) it is independent
                   ! of the element aspect ratio. The point is positive
                   ! definite here, so the diagonal is strictly positive and
                   ! the square roots are safe. An orthogonal element gives
                   ! the identity, which eig_sym3 returns exactly through
                   ! its isotropic branch.
                   c12 = real(G12(i,j,k,e), dp) &
                        / sqrt(real(G11(i,j,k,e), dp) &
                        * real(G22(i,j,k,e), dp))

                   if (gdim .eq. 2) then
                      call eig_sym2(1.0_dp, 1.0_dp, c12, c1, c3)
                   else
                      c13 = real(G13(i,j,k,e), dp) &
                           / sqrt(real(G11(i,j,k,e), dp) &
                           * real(G33(i,j,k,e), dp))
                      c23 = real(G23(i,j,k,e), dp) &
                           / sqrt(real(G22(i,j,k,e), dp) &
                           * real(G33(i,j,k,e), dp))
                      call eig_sym3(1.0_dp, 1.0_dp, 1.0_dp, &
                           c12, c13, c23, c1, c2, c3)
                   end if

                   if (c3 .gt. 0.0_dp) then
                      kcmax = max(kcmax, real(c1 / c3, rp))
                   else
                      ! C is a positive diagonal congruence of a metric
                      ! already found definite, so this is unreachable
                      ! analytically. Fail safe rather than underreport.
                      kcmax = huge(0.0_rp)
                   end if
                end if

             end do
          end do
       end do
    end do

    tmp(1) = kmax
    this%cond = glmax(tmp, 1)

    tmp(1) = kcmax
    this%scaled_cond = glmax(tmp, 1)

    call MPI_Allreduce(ndeg, ndeg_glb, 1, MPI_INTEGER, MPI_SUM, &
         NEKO_COMM, ierr)
    this%degenerate = ndeg_glb

    ! The two condition numbers enter through different unit roundoffs, so
    ! the estimate is additive: storage rounding of G contributes
    ! eps_sp*kappa(C) and accumulation in rp contributes eps_rp*kappa(G).
    ! On a double build the second term all but vanishes and skew decides; on
    ! an rp = sp build it dominates and aspect ratio decides. No test on the
    ! build is needed, which is the point of writing it this way.
    this%perturb = real(NEKO_EPS_SP, rp) * this%scaled_cond &
         + NEKO_EPS * this%cond

    this%sp_safe = (this%degenerate .eq. 0) .and. &
         (this%perturb .le. NEKO_METRIC_PERTURB_MAX)

    write(log_buf, '(A,ES12.5)') 'Metric condition : ', this%cond
    call neko_log%message(log_buf)
    write(log_buf, '(A,ES12.5)') 'Metric skew cond : ', &
         this%scaled_cond
    call neko_log%message(log_buf)
    write(log_buf, '(A,ES12.5)') 'Metric perturb   : ', this%perturb
    call neko_log%message(log_buf)
    write(log_buf, '(A,L1)') 'Metric fp32 safe : ', this%sp_safe
    call neko_log%message(log_buf)

    ! Three independent questions, reported independently: can the solve
    ! break down, how far wrong is the operator, and is the mesh valid at
    ! all. They are not grades of one thing, so none suppresses another -- a
    ! wall resolved boundary layer in a single precision build trips the
    ! first two at once, and both are worth saying, because the definiteness
    ! limit is a possibility while the perturbation is a certainty.

    ! Past the arithmetic limit the local operator can lose positive
    ! definiteness and a Krylov solve can break down rather than degrade,
    ! which is only reachable when rp is sp. Reported rather than fatal: the
    ! threshold keeps three orders of margin below 1/eps_sp, so crossing it
    ! makes breakdown possible, not certain, and the run may well be fine.
    if (rp .eq. sp .and. this%cond .gt. NEKO_METRIC_COND_SP) then
       write(log_buf, '(A,ES12.5)') &
            'Metric too ill conditioned for single precision, limit ', &
            NEKO_METRIC_COND_SP
       call neko_log%warning(log_buf)
       call neko_log%message('Geometric factors may lose positive ' // &
            'definiteness, consider a double precision build')
    end if

    ! How much the single precision factors actually perturb the operator,
    ! regardless of whether the definiteness limit above was also crossed.
    ! On a single precision build that error is being incurred now, so it
    ! warrants a warning; on a double precision build it describes a storage
    ! path that may not be in use, so it is recorded without one. Which of
    ! the two terms dominates is the actionable part: skew is a meshing
    ! problem, aspect ratio is a precision problem, and they have different
    ! remedies.
    if (this%perturb .gt. NEKO_METRIC_PERTURB_MAX) then
       if (rp .eq. sp) then
          write(log_buf, '(A,ES12.5,A,ES12.5)') &
               'Single precision metric error ', this%perturb, &
               ', tolerance ', NEKO_METRIC_PERTURB_MAX
          call neko_log%warning(log_buf)
       else
          call neko_log%message('Single precision storage of the ' // &
               'geometric factors would exceed the error tolerance')
       end if

       if (real(NEKO_EPS_SP, rp) * this%scaled_cond .ge. &
            NEKO_EPS * this%cond) then
          call neko_log%message('Dominated by element skew')
       else
          call neko_log%message('Dominated by element aspect ratio')
       end if
    end if

    ! A metric that is not positive definite is a degenerate or inverted
    ! element, which is a mesh problem in any precision. Reported rather than
    ! fatal, since this is a diagnostic and the rest of the setup may still
    ! want to run
    if (this%degenerate .gt. 0) then
       write(log_buf, '(A,I0)') &
            'Non positive definite metric at points: ', this%degenerate
       call neko_log%error(log_buf)
    end if

  end subroutine metric_diagnostics_compute

end module metric_diagnostics

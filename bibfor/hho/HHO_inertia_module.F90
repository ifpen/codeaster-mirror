! --------------------------------------------------------------------
! Copyright (C) 1991 - 2026 - EDF - www.code-aster.org
! This file is part of code_aster.
!
! code_aster is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! code_aster is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with code_aster.  If not, see <http://www.gnu.org/licenses/>.
! --------------------------------------------------------------------
!
module HHO_inertia_module
!
    use HHO_type
    use HHO_quadrature_module
    use HHO_geometry_module
    use compensated_ops_module, only: norm2, dot_product
!
    implicit none
!
    private
#include "asterf_types.h"
#include "asterf_debug.h"
#include "asterfort/assert.h"
#include "asterfort/HHO_size_module.h"
#include "blas/dsyev.h"
!
! Relative tolerance used to detect clusters of nearly equal eigenvalues.
! The criterion is relative to the spectral radius of the inertia tensor.
    real(kind=8), parameter :: HHO_EIGEN_CLUSTER_TOL = 1.d-8
!
! Threshold used when accepting projected Cartesian directions.
    real(kind=8), parameter :: HHO_PROJECTION_TOL = 100.d0*epsilon(1.d0)
!
! --------------------------------------------------------------------------------------------------
!
! HHO - utilitaries
!
! Some common utilitaries
!
! --------------------------------------------------------------------------------------------------
    public :: hhoLocalAxesCell, hhoLocalAxesFace
    private :: canonicalizeEigenvectors
!
contains
!
!===================================================================================================
!
!===================================================================================================
!
    subroutine canonicalizeEigenvectors(evalues, evectors, n)
!
        implicit none
!
        integer(kind=8), intent(in) :: n
        real(kind=8), intent(in) :: evalues(3)
        real(kind=8), intent(inout) :: evectors(3, 3)
!
! --------------------------------------------------------------------------------------------------
!   HHO - inertial
!
!   Build a deterministic orthonormal basis in each eigenspace associated
!   with equal or nearly equal eigenvalues.
!
!   LAPACK may return different orthonormal bases for a multiple eigenspace
!   after small round-off perturbations. For each eigenvalue cluster, this
!   routine builds the invariant orthogonal projector and projects the
!   Cartesian directions ex, ey and ez in a fixed order. A twice-applied
!   modified Gram-Schmidt procedure then provides a deterministic basis.
!
!   For a cluster of size one, the same construction fixes the sign of the
!   corresponding eigenvector.
!
!   In evalues   : eigenvalues in ascending order
!   IO evectors  : eigenvectors stored columnwise
!   In n         : number of eigenpairs to process
!
! --------------------------------------------------------------------------------------------------
!
        integer(kind=8) :: ibeg, iend, i, j, k, nbuilt, cluster_size
        real(kind=8) :: lambda_scale, cluster_tol, projection_tol
        real(kind=8) :: projector(3, 3), canonical_vectors(3, 3)
        real(kind=8) :: candidate(3), candidate_norm, alpha
!
        ASSERT(n >= 1 .and. n <= 3)
!
! ----- Use a genuinely relative criterion. The fallback avoids a zero
!       tolerance for a null inertia tensor.
        lambda_scale = max(maxval(abs(evalues(1:n))), tiny(1.d0))
        cluster_tol = HHO_EIGEN_CLUSTER_TOL*lambda_scale
        projection_tol = HHO_PROJECTION_TOL
!
        ibeg = 1
        do while (ibeg <= n)
!
! --------- Identify a cluster of consecutive, nearly equal eigenvalues.
            iend = ibeg
            do while (iend < n)
                if (abs(evalues(iend+1)-evalues(iend)) > cluster_tol) exit
                iend = iend+1
            end do
            cluster_size = iend-ibeg+1
!
! --------- Build the invariant orthogonal projector onto the eigenspace.
            projector = 0.d0
            do k = ibeg, iend
                do i = 1, 3
                    do j = 1, 3
                        projector(i, j) = projector(i, j)+ &
                                          evectors(i, k)*evectors(j, k)
                    end do
                end do
            end do
!
! --------- Project ex, ey and ez in fixed order and orthonormalize.
            canonical_vectors = 0.d0
            nbuilt = 0
            do k = 1, 3
                candidate = projector(:, k)
!
! ------------- First modified Gram-Schmidt pass.
                do j = 1, nbuilt
                    alpha = dot_product(candidate, canonical_vectors(:, j))
                    candidate = candidate-alpha*canonical_vectors(:, j)
                end do
!
! ------------- Reorthogonalization pass.
                do j = 1, nbuilt
                    alpha = dot_product(candidate, canonical_vectors(:, j))
                    candidate = candidate-alpha*canonical_vectors(:, j)
                end do
!
                candidate_norm = norm2(candidate)
                if (candidate_norm > projection_tol) then
                    nbuilt = nbuilt+1
                    canonical_vectors(:, nbuilt) = candidate/candidate_norm
                end if
!
                if (nbuilt == cluster_size) exit
            end do
!
! --------- The projected Cartesian directions must span the eigenspace.
            ASSERT(nbuilt == cluster_size)
!
! --------- Replace the LAPACK basis with the deterministic basis.
            evectors(:, ibeg:iend) = canonical_vectors(:, 1:cluster_size)
!
            ibeg = iend+1
        end do
!
    end subroutine canonicalizeEigenvectors
!
!===================================================================================================
!
!===================================================================================================
!
    function hhoLocalAxesCell(hhoCell) result(axes)
!
        implicit none
!
        type(HHO_Cell), intent(in) :: hhoCell
        real(kind=8) :: axes(3, 3)
!
! ---------------------------------------------------------------------------------
!  HHO - inertial
!  Compute inertia axes
!
!   In hhoCell     : the current HHO Cell
! ---------------------------------------------------------------------------------
!
        type(HHO_quadrature) :: hhoQuad
        integer(kind=8) :: ipg, idim
        real(kind=8) :: coor(3), evalues(3), work(50), qp_coor(3)
        blas_int :: b_lda, b_lwork, b_n, info
!
        axes = 0.d0
!
! ----- get quadrature
        ! need approximate quadrature
        call hhoQuad%GetQuadCell(hhoCell, 2, split=ASTER_FALSE)
!
! ----- Loop on quadrature point
        do ipg = 1, hhoQuad%nbQuadPoints
            coor = hhoCell%barycenter-hhoQuad%points(1:3, ipg)
            qp_coor = hhoQuad%weights(ipg)*coor
            axes(1, 1) = axes(1, 1)+qp_coor(1)*coor(1)
            axes(1, 2) = axes(1, 2)+qp_coor(1)*coor(2)
            axes(1, 3) = axes(1, 3)+qp_coor(1)*coor(3)
            axes(2, 2) = axes(2, 2)+qp_coor(2)*coor(2)
            axes(2, 3) = axes(2, 3)+qp_coor(2)*coor(3)
            axes(3, 3) = axes(3, 3)+qp_coor(3)*coor(3)
        end do
!
! ----- Compute eigenvectors
        evalues = 0.d0
        b_n = to_blas_int(hhoCell%ndim)
        b_lda = to_blas_int(3)
        b_lwork = to_blas_int(50)
        call dsyev('V', 'U', b_n, axes, b_lda, &
                   evalues, work, b_lwork, info)
        ASSERT(info == 0)
!
! ----- Canonicalize multiple eigenspaces and fix isolated eigenvector signs.
        call canonicalizeEigenvectors(evalues, axes, hhoCell%ndim)
!
        do idim = 1, hhoCell%ndim
            axes(1:3, idim) = axes(1:3, idim)/norm2(axes(1:3, idim))
        end do
!
    end function hhoLocalAxesCell
!
!===================================================================================================
!
!===================================================================================================
!
    function hhoLocalAxesFace(hhoFace) result(axes)
!
        implicit none
!
        type(HHO_Face), intent(in) :: hhoFace
        real(kind=8) :: axes(3, 2)
!
! ---------------------------------------------------------------------------------
!  HHO - inertial
!  Compute inertia axes
!
!   In hhoFace     : the current HHO Face
! ---------------------------------------------------------------------------------
!
        type(HHO_quadrature) :: hhoQuad
        integer(kind=8) :: ipg
        real(kind=8) :: evalues(3), work(50), axes_3d(3, 3), coor(3), qp_coor(3)
        blas_int, parameter :: b_lda = to_blas_int(3), b_lwork = to_blas_int(50)
        blas_int, parameter :: b_n = to_blas_int(3)
        blas_int :: info
!
        axes = 0.d0
!
        if (hhoFace%ndim == 1) then
            coor = hhoFace%coorno(1:3, 2)-hhoFace%coorno(1:3, 1)
            axes(1:3, 1) = coor/norm2(coor)
        else
!
! ----- get quadrature
            call hhoQuad%GetQuadFace(hhoFace, 2)
!
! ----- Loop on quadrature point
            axes_3d = 0.d0
            do ipg = 1, hhoQuad%nbQuadPoints
                coor = hhoFace%barycenter-hhoQuad%points(1:3, ipg)
                qp_coor = hhoQuad%weights(ipg)*coor
                axes_3d(1, 1) = axes_3d(1, 1)+qp_coor(1)*coor(1)
                axes_3d(1, 2) = axes_3d(1, 2)+qp_coor(1)*coor(2)
                axes_3d(1, 3) = axes_3d(1, 3)+qp_coor(1)*coor(3)
                axes_3d(2, 2) = axes_3d(2, 2)+qp_coor(2)*coor(2)
                axes_3d(2, 3) = axes_3d(2, 3)+qp_coor(2)*coor(3)
                axes_3d(3, 3) = axes_3d(3, 3)+qp_coor(3)*coor(3)
            end do
!
! ----- Compute eigenvectors
            call dsyev('V', 'U', b_n, axes_3d, b_lda, &
                       evalues, work, b_lwork, info)
            ASSERT(info == 0)
            ASSERT(minloc(evalues(1:hhoFace%ndim+1), dim=1) == 1)
!
! ----- Canonicalize the normal eigenspace and the tangent eigenspace.
!       For a face with equal tangential eigenvalues, the tangent basis is
!       reconstructed by projecting ex, ey and ez onto the tangent plane.
            call canonicalizeEigenvectors(evalues, axes_3d, 3)
!
            axes = axes_3d(:, 2:3)
        end if
!
    end function hhoLocalAxesFace
!
end module HHO_inertia_module

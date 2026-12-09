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
! --------------------------------------------------------------------------------------------------
!
! HHO - utilitaries
!
! Some common utilitaries
!
! --------------------------------------------------------------------------------------------------
    public :: hhoLocalAxesCell, hhoLocalAxesFace
    private :: hhoCanonicalAxes
!
contains
!
!===================================================================================================
!
!===================================================================================================
!
    subroutine hhoCanonicalAxes(axes, evalues, nvec)
!
        implicit none
!
        integer(kind=8), intent(in) :: nvec
        real(kind=8), intent(inout) :: axes(3, nvec)
        real(kind=8), intent(in) :: evalues(nvec)
!
! ---------------------------------------------------------------------------------
!  HHO - inertial
!  Make the inertia axes returned by dsyev independent of rounding noise
!
!  When eigenvalues are (nearly) equal - square/cubic cells, square faces - the
!  eigenvectors of the cluster are only defined up to a rotation inside their
!  eigenspace, and dsyev returns a direction fixed by rounding noise. They are
!  replaced by a canonical basis of the eigenspace: the cartesian axes projected
!  on it, taken greedily (largest projection first, lowest index on ties) and
!  orthonormalized. Then each axis gets a sign convention: positive projection on
!  a fixed generic direction (a flipped axis changes the sign of odd monomials).
!
!  The eigenvalues are in ascending order (dsyev), the axes are orthonormal.
!  There remains an ambiguity zone around the thresholds: two computations that
!  fall on both sides of a threshold can still give different axes.
!
!   IO axes     : the eigenvectors (one per column)
!   In evalues  : the eigenvalues (ascending)
!   In nvec     : number of axes
! ---------------------------------------------------------------------------------
!
        real(kind=8), parameter :: tol_eig = 1.d-8, tol_comp = 1.d-8
        real(kind=8), parameter :: wsign(3) = (/0.95424771154848d0, 0.19969359414054d0, &
                                                0.22256184188608d0/)
        real(kind=8) :: lmax, proj(3, 3), w(3), wbest(3), nrm, best
        integer(kind=8) :: i, j, k, c, q
!
        lmax = maxval(abs(evalues(1:nvec)))
        if (lmax > 0.d0) then
!
! ----- Loop on clusters of eigenvalues
            i = 1
            do while (i <= nvec)
                j = i
                do while (j < nvec)
                    if (abs(evalues(j+1)-evalues(i)) > tol_eig*lmax) exit
                    j = j+1
                end do
!
                if (j > i) then
! --------- Projector on the eigenspace
                    proj = matmul(axes(1:3, i:j), transpose(axes(1:3, i:j)))
! --------- Canonical basis: cartesian axes projected, greedy choice
                    do k = i, j
                        best = -1.d0
                        wbest = 0.d0
                        do c = 1, 3
                            w = proj(1:3, c)
                            do q = i, k-1
                                w = w-dot_product(w, axes(1:3, q))*axes(1:3, q)
                            end do
                            nrm = norm2(w)
                            if (nrm > best+tol_comp) then
                                best = nrm
                                wbest = w
                            end if
                        end do
                        ASSERT(best > 0.d0)
                        axes(1:3, k) = wbest/best
                    end do
                end if
                i = j+1
            end do
        end if
!
! ----- Sign convention: positive projection on a fixed generic direction.
!       This direction is far (|cos| > 0.015) from every direction (n1,n2,n3)/|n| with
!       integer |ni| <= 4: axes aligned with usual meshes, including their slightly
!       tilted versions, never get an ambiguous sign.
        do k = 1, nvec
            if (dot_product(axes(1:3, k), wsign) < 0.d0) then
                axes(1:3, k) = -axes(1:3, k)
            end if
        end do
!
    end subroutine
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
! ----- Make the axes independent of rounding noise (degenerate eigenvalues, sign)
        call hhoCanonicalAxes(axes, evalues, hhoCell%ndim)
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
            axes = axes_3d(:, 2:3)
!
! ----- Make the tangent axes independent of rounding noise (degenerate eigenvalues, sign)
            call hhoCanonicalAxes(axes, evalues(2:3), 2)
        end if
!
    end function hhoLocalAxesFace
!
end module HHO_inertia_module

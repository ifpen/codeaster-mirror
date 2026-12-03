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

module lcdp_module

    implicit none

    private
    public :: dp_material, f_b, f_ecro, f_fhat

#include "asterfort/assert.h"

    type dp_material
        real(kind=8) :: lambda, deuxmu, troismu, troisk, Eyoung
        real(kind=8) :: sy, h, kau, a, b0, troisa, syultm, bultm, kac
        integer(kind=8) :: type_dp
    end type dp_material

contains

! These functions do not use host association: they can be passed as actual
! arguments without requiring a trampoline (executable stack).

    real(kind=8) function f_b(ka, param)
        real(kind=8), intent(in)::ka, param(*)
        real(kind=8) :: b0_, bultm_, kac_, kau_, type_dp_
!
        b0_ = param(7)
        bultm_ = param(8)
        kac_ = param(9)
        kau_ = param(10)
        type_dp_ = param(11)
        !Ecrouissage exponentiel pour b
        if (abs(type_dp_-3.0) < 1.d-5) then
            f_b = (b0_-bultm_)*exp(-ka/kac_)+bultm_
            !Ecrouissage lineaire pour b
        else
            f_b = b0_*max(0.d0, 1-ka/kau_)
        end if
    end function f_b

    real(kind=8) function f_ecro(ka, param)
        real(kind=8), intent(in)::ka, param(*)
        real(kind=8):: P2, P1
        real(kind=8) :: type_dp_, kau_, sy_, h_, kac_, syultm_
!
        kac_ = param(9)
        kau_ = param(10)
        type_dp_ = param(11)
        sy_ = param(12)
        h_ = param(13)
        syultm_ = param(14)
        !Ecrouissage lineaire pour R
        if (abs(type_dp_-1.d0) < 1.d-5) then
            f_ecro = sy_+h_*min(ka, kau_)
            !Ecrouissage parabolique pour R
        else if (abs(type_dp_-2.d0) < 1.d-5) then
            if (ka .le. kau_) then
                P2 = -1/kau_*(syultm_-sy_)/kau_
                P1 = 2*(syultm_-sy_)/kau_
                f_ecro = P2*ka**2+P1*ka+sy_
            else
                f_ecro = syultm_
            end if
            !Ecrouissage exponentiel pour R
        else if (abs(type_dp_-3.d0) < 1.d-5) then
            f_ecro = (sy_-syultm_)*exp(-ka/kac_)+syultm_
        else
            ASSERT(.false.)
        end if
    end function f_ecro

    real(kind=8) function f_fhat(ka, param)
        real(kind=8), intent(in)::ka, param(*)
        real(kind=8)::lbd_, kam_, selq_, selh_, troisa_, troismu_, troisk_
        kam_ = param(1)
        selq_ = param(2)
        selh_ = param(3)
        troisa_ = param(4)
        troismu_ = param(5)
        troisk_ = param(6)
        lbd_ = ka-kam_

        f_fhat = selq_+troisa_*selh_-f_ecro(ka, param)-troismu_*lbd_ &
                 -troisa_*troisk_*f_b(ka, param)*lbd_
    end function f_fhat

end module lcdp_module

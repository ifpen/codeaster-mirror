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
module HHO_precalc_module
!
!
    implicit none
!
    private
#include "asterf_types.h"
#include "asterfort/asmpi_info.h"
#include "asterfort/assert.h"
#include "asterfort/calcul.h"
#include "asterfort/detrsd.h"
#include "asterfort/dismoi.h"
#include "asterfort/inical.h"
#include "asterfort/isParallelMesh.h"
#include "asterfort/megeom.h"
#include "asterfort/celces.h"
#include "asterfort/cescns.h"
#include "asterfort/cesexi.h"
#include "asterfort/cnscno_wrap.h"
#include "asterfort/jedetr.h"
#include "asterfort/jeveuo.h"
#include "asterfort/jexatr.h"
#include "asterfort/wkvect.h"
#include "asterfort/vector_update_ghost_values.h"
#include "jeveux.h"
!
! --------------------------------------------------------------------------------------------------
!
! HHO - generic
!
! Specific routines for precomputation
!
! --------------------------------------------------------------------------------------------------
!
!
    public :: hhoPreCalcOp, hhoPreCalc, hhoAddInputField, hhoPreCalcBase
    private :: hhoBaseOneOwner
!
! --------------------------------------------------------------------------------------------------
!
contains
!
!===================================================================================================
!
!===================================================================================================
!
    subroutine hhoPreCalc(model)
!
        implicit none
!
        character(len=8), intent(in) :: model
!
! --------------------------------------------------------------------------------------------------
!
! HHO - generic
!
! Precomputation of the operators and basis
!
! --------------------------------------------------------------------------------------------------
!
! In  model            : name of model
!
! --------------------------------------------------------------------------------------------------
!
! --- Precompute basis
!
        call hhoPreCalcBase(model)
!
! --- Precompute Operators
!
        call hhoPreCalcOp(model)
!
    end subroutine
!
!===================================================================================================
!
!===================================================================================================
!
    subroutine hhoPreCalcOp(model)
!
        implicit none
!
        character(len=8), intent(in) :: model
!
! --------------------------------------------------------------------------------------------------
!
! HHO - generic
!
! Precomputation of the operators
!
! --------------------------------------------------------------------------------------------------
!
! In  model            : name of model
!
! --------------------------------------------------------------------------------------------------
!
        integer(kind=8), parameter :: nbin = 2
        integer(kind=8), parameter :: nbout = 2
        character(len=8)  :: lpain(nbin), lpaout(nbout)
        character(len=19) :: lchin(nbin), lchout(nbout)
        character(len=19) :: ligrel_model
        character(len=16) :: option
        character(len=1)  :: base
        character(len=24) :: chgeom
!
! --------------------------------------------------------------------------------------------------
!
        base = 'G'
        option = 'HHO_PRECALC_OP'
        call dismoi('NOM_LIGREL', model, 'MODELE', repk=ligrel_model)
!
! --- Init fields
!
        call inical(nbin, lpain, lchin, nbout, lpaout, lchout)
!
! --- Geometry field
!
        call megeom(model, chgeom)
!
! --- Input fields
!
        lpain(1) = 'PGEOMER'
        lchin(1) = chgeom(1:19)
        lpain(2) = 'PCHHOBS'
        lchin(2) = model(1:8)//'.HHO.BASE'
!
! --- Output fields
!
        lpaout(1) = 'PCHHOGT'
        lchout(1) = model(1:8)//'.HHO.GRAD'
        lpaout(2) = 'PCHHOST'
        lchout(2) = model(1:8)//'.HHO.STAB'
!
! - Compute
!
        call calcul('S', option, ligrel_model, nbin, lchin, &
                    lpain, nbout, lchout, lpaout, base, &
                    'OUI')
!
    end subroutine
!
!===================================================================================================
!
!===================================================================================================
!
    subroutine hhoPreCalcBase(model)
!
        implicit none
!
        character(len=8), intent(in) :: model
!
! --------------------------------------------------------------------------------------------------
!
! HHO - generic
!
! Precomputation of the operators
!
! --------------------------------------------------------------------------------------------------
!
! In  model            : name of model
!
! --------------------------------------------------------------------------------------------------
!
        integer(kind=8), parameter :: nbin = 1
        integer(kind=8), parameter :: nbout = 1
        character(len=8)  :: lpain(nbin), lpaout(nbout)
        character(len=19) :: lchin(nbin), lchout(nbout)
        character(len=19) :: ligrel_model, chbase, chelno
        character(len=16) :: option
        character(len=1)  :: base
        character(len=24) :: chgeom
!
! --------------------------------------------------------------------------------------------------
!
        base = 'G'
        option = 'HHO_PRECALC_BS'
        call dismoi('NOM_LIGREL', model, 'MODELE', repk=ligrel_model)
        chelno = model(1:8)//'.HHO.TMP'
        chbase = model(1:8)//'.HHO.BASE'
!
! --- Init fields
!
        call inical(nbin, lpain, lchin, nbout, lpaout, lchout)
!
! --- Geometry field
!
        call megeom(model, chgeom)
!
! --- Input fields
!
        lpain(1) = 'PGEOMER'
        lchin(1) = chgeom(1:19)
!
! --- Output fields
!
        lpaout(1) = 'PCHHOBO'
        lchout(1) = chelno
!
! - Compute
!
        call calcul('S', option, ligrel_model, nbin, lchin, &
                    lpain, nbout, lchout, lpaout, base, 'OUI')
!
! - ELNO -> NOEU: one contributor per node (no average, see hhoBaseOneOwner)
!
        call hhoBaseOneOwner(chelno, base, chbase)
        call detrsd("CHAM_ELEM", chelno)
!
    end subroutine
!
!===================================================================================================
!
!===================================================================================================
!
    subroutine hhoAddInputField(model, mxchin, lchin, lpain, nchin)
!
        implicit none
!
        integer(kind=8), intent(in) :: mxchin
        character(len=*), intent(in) :: model
        character(len=*), intent(inout) :: lpain(mxchin)
        character(len=*), intent(inout) :: lchin(mxchin)
        integer(kind=8), intent(inout) :: nchin
!
! --------------------------------------------------------------------------------------------------
!
! HHO - generic
!
! Add input field for CALCUL.F90
!
! --------------------------------------------------------------------------------------------------
!
! In  model  : name of model
! In  mxchin : maximum number of input fields
! IO  lpain  : list of parameters
! IO  lchin  : list of fields
! IO  nbin   : number of input fields
!
! --------------------------------------------------------------------------------------------------
        character(len=16) :: repk
!
        call dismoi('EXI_HHO', model(1:8)//".MODELE", 'LIGREL', repk=repk)

        if (repk == "OUI") then
!
! --- Output fields
!
            ASSERT(nchin+3 .le. mxchin)
            lpain(nchin+1) = 'PCHHOGT'
            lchin(nchin+1) = model(1:8)//'.HHO.GRAD'
            lpain(nchin+2) = 'PCHHOST'
            lchin(nchin+2) = model(1:8)//'.HHO.STAB'
            lpain(nchin+3) = 'PCHHOBS'
            lchin(nchin+3) = model(1:8)//'.HHO.BASE'
            nchin = nchin+3
        end if
!
    end subroutine
!
!===================================================================================================
!
!===================================================================================================
!
    subroutine hhoBaseOneOwner(chelno, base, chbase)
!
        implicit none
!
        character(len=19), intent(in) :: chelno, chbase
        character(len=1), intent(in) :: base
!
! --------------------------------------------------------------------------------------------------
!
! HHO - generic
!
! Convert the ELNO basis field into the NOEU field, taking the value of ONE cell per node
!
! A face node is shared by two cells. Each one computes the face basis (coefficients and local
! frame). The usual conversion averages the two contributions: this is exact only if both are
! identical bit for bit. The mean of two different local frames (opposite signs, axes swapped on
! a square face) is not a frame, and does not match the mean of the coefficients. Here the
! node takes the values of the first cell (in mesh order) that contributes to it, so that the
! coefficients and the frame always come from the same computation.
!
! --------------------------------------------------------------------------------------------------
!
! In  chelno           : ELNO field computed by HHO_PRECALC_BS
! In  base             : base of the output field
! In  chbase           : NOEU field (model.HHO.BASE)
!
! --------------------------------------------------------------------------------------------------
!
        character(len=19), parameter :: ces = '&&HHOBASE.CES', cns = '&&HHOBASE.CNS'
        character(len=19) :: nume_equa
        integer(kind=8) :: jcesd, jcesl, ilcnx1, iret, jcnsd
        integer(kind=8) :: nbma, nbnot, ncmp, ima, ino, nbno, nuno, icmp, iad, rank
        character(len=8) :: ma
        mpi_int :: mrank
        aster_logical :: isHPC
        integer(kind=8), pointer :: connex(:) => null()
        aster_logical, pointer :: keep(:) => null()
        real(kind=8), pointer :: vale(:) => null()
        real(kind=8), pointer :: cnsv(:) => null()
        real(kind=8), pointer :: cesv(:) => null()
        integer(kind=8), pointer :: noex(:) => null()
!
        call celces(chelno, 'V', ces)
! ----- Average conversion: builds the NOEU structure (and the values for single owners)
        call cescns(ces, ' ', 'V', cns, ' ', iret)
        ASSERT(iret == 0)
!
        call jeveuo(ces//'.CESD', 'L', jcesd)
        call jeveuo(ces//'.CESL', 'L', jcesl)
        call jeveuo(ces//'.CESV', 'L', vr=cesv)
        call jeveuo(cns//'.CNSV', 'E', vr=cnsv)
        call jeveuo(cns//'.CNSD', 'L', jcnsd)
        ncmp = zi(jcnsd-1+2)
        call dismoi('NOM_MAILLA', ces, 'CHAM_ELEM_S', repk=ma)
        call dismoi('NB_MA_MAILLA', ma, 'MAILLAGE', repi=nbma)
        call dismoi('NB_NO_MAILLA', ma, 'MAILLAGE', repi=nbnot)
        call jeveuo(ma//'.CONNEX', 'L', vi=connex)
        call jeveuo(jexatr(ma//'.CONNEX', 'LONCUM'), 'L', ilcnx1)
        call wkvect('&&HHOBASE.OWNER', 'V V L', nbnot, vl=keep)
        isHPC = isParallelMesh(ma)

        if (isHPC) then
            call jeveuo(ma//'.NOEX', 'L', vi=noex)
            call asmpi_info(rank=mrank)
            rank = to_aster_int(mrank)
        end if
!
        keep = ASTER_TRUE
!
! ----- Overwrite each node with the values of its first contributing cell
        do ima = 1, nbma
            nbno = zi(ilcnx1+ima)-zi(ilcnx1-1+ima)
            do ino = 1, nbno
                nuno = connex(1+zi(ilcnx1-1+ima)-2+ino)
                if (keep(nuno)) then
                    if (isHPC) then
                        if (noex(nuno) .ne. rank) cycle
                    end if
                    do icmp = 1, ncmp
                        call cesexi('C', jcesd, jcesl, ima, ino, 1, icmp, iad)
                        if (iad .le. 0) cycle
                        keep(nuno) = ASTER_FALSE
                        cnsv((nuno-1)*ncmp+icmp) = cesv(iad)
                    end do
                end if
            end do
        end do
!
        call cnscno_wrap(cns, ' ', 'NON', base, chbase, 'F', iret)
        ASSERT(iret == 0)
!
        if (isHPC) then
            call jeveuo(chbase//'.VALE', 'E', vr=vale)
            call dismoi('NUME_EQUA', chbase, 'CHAM_NO', repk=nume_equa)
            call vector_update_ghost_values(vale, nume_equa, "SEND")
        end if
!
        call detrsd('CHAM_NO_S', cns)
        call detrsd('CHAM_ELEM_S', ces)
        call jedetr('&&HHOBASE.OWNER')
!
    end subroutine
!
!
end module

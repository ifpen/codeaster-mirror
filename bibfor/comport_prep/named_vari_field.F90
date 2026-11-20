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
subroutine named_vari_field(result, nume_store, field_type, field_in, ligrel, &
                            lfichUniq, base, field_out, label, codret)
!
    use MGIS_module
    implicit none
!
#include "jeveux.h"
#include "asterfort/assert.h"
#include "asterfort/celces.h"
#include "asterfort/cescel.h"
#include "asterfort/cescrm.h"
#include "asterfort/cesexi.h"
#include "asterfort/codent.h"
#include "asterfort/comp_meca_pvar.h"
#include "asterfort/comp_meca_uvar.h"
#include "asterfort/comp_meta_pvar.h"
#include "asterfort/detrsd.h"
#include "asterfort/dismoi.h"
#include "asterfort/impres_component_hpc.h"
#include "asterfort/jedema.h"
#include "asterfort/jedetc.h"
#include "asterfort/jedetr.h"
#include "asterfort/jelira.h"
#include "asterfort/jemarq.h"
#include "asterfort/jeveuo.h"
#include "asterfort/jexatr.h"
#include "asterfort/jexnum.h"
#include "asterfort/rsexch.h"
#include "asterfort/utmess.h"
#include "asterfort/wkvect.h"
!
    character(len=8), intent(in) :: result
    integer(kind=8), intent(in) :: nume_store
    character(len=16), intent(in) :: field_type
    character(len=19), intent(in) :: field_in
    character(len=19), intent(in) :: ligrel
    aster_logical, intent(in) :: lfichUniq
    character(len=1), intent(in) :: base
    character(len=19), intent(in) :: field_out
    character(len=19), intent(in) :: label
    integer(kind=8), intent(out) :: codret
!
! --------------------------------------------------------------------------------------------------
!
! Field of internal variables (VARI_ELGA) or of metallurgical variables (META_ELNO) with
! the components regrouped by name (as printed with IMPR_NOM_VARI='OUI')
!
! --------------------------------------------------------------------------------------------------
!
! In  result           : name of the result
! In  nume_store       : storage index
! In  field_type       : VARI_ELGA or META_ELNO
! In  field_in         : field of the result
! In  ligrel           : finite elements of the field
! In  lfichUniq        : .true. for a single MED file in parallel
! In  base             : JEVEUX base of the created field
! In  field_out        : created field (CHAM_ELEM, components V1, V2...)
! In  label            : created vector (on 'V', K16): pairs (Vxx, name of the variable)
! Out codret           : 0 if the field is created
!                        200 or 300 if there is no internal variable
!                        400 if the behaviour of metallurgy is missing
!
! --------------------------------------------------------------------------------------------------
!
    integer(kind=8) :: iMapZone, iCell, i_pt, i_vari, i_vari_redu, i_spt
    integer(kind=8) :: nb_vari, nb_pt, nb_spt, nb_vari_zone
    integer(kind=8) :: nb_vari_redu, nbMapZone, nbCell, nbCellMesh, nb_elem_zone
    integer(kind=8) :: nt_vari, codret_dummy
    integer(kind=8) :: posit, iret, affe_type, affe_indx, nume_elem
    integer(kind=8) :: jv_in_cesd, jv_in_cesl, jv_out_cesd, jv_out_cesl, jv_in, jv_out
    integer(kind=8) :: ncmpvl, jicmp, poscmp, iCmp
    aster_logical :: l_meta
    character(len=7) :: saux07
    character(len=8) :: saux08, field_loca
    character(len=8), parameter :: base_name = '&&NMVARI'
    character(len=19) :: compor
    character(len=19), parameter :: field_in_s = '&&NMVARI.FIELD_IN_S'
    character(len=19), parameter :: field_out_s = '&&NMVARI.FIELDOUT_S'
    character(len=19) :: vari_link
    character(len=19), parameter :: vari_redu = '&&NMVARI.VARIREDU'
    character(len=19), parameter :: label_vxx = '&&NMVARI.LABELVXX'
    character(len=19), parameter :: comporInfo = '&&NMVARI.INFO'
    character(len=24), parameter :: indcmp = '&&NMVARI.CMPINDIR'
    character(len=32) :: nomgd
    integer(kind=8), pointer :: v_vari_link(:) => null()
    character(len=16), pointer :: v_vari_redu(:) => null()
    character(len=8), pointer :: v_label_vxx(:) => null()
    character(len=16), pointer :: v_label(:) => null()
    real(kind=8), pointer :: v_out_cesv(:) => null()
    real(kind=8), pointer :: v_in_cesv(:) => null()
    integer(kind=8), pointer :: v_compor_desc(:) => null()
    integer(kind=8), pointer :: v_compor_lima(:) => null()
    integer(kind=8), pointer :: v_compor_lima_lc(:) => null()
    integer(kind=8), pointer :: comporInfoInfo(:) => null()
    integer(kind=8), pointer :: comporInfoZone(:) => null()
!
! --------------------------------------------------------------------------------------------------
!
    call jemarq()
    codret = 0
    nbMapZone = 0
    l_meta = field_type .eq. 'META_ELNO'
    if (l_meta) then
        field_loca = 'ELNO'
        call rsexch(' ', result, 'COMPORMETA', nume_store, compor, iret)
        if (iret .ne. 0) then
            codret = 400
            goto 999
        end if
        call comp_meta_pvar(ligrel, compor, comporInfo)
    else
        ASSERT(field_type .eq. 'VARI_ELGA')
        field_loca = 'ELGA'
        call rsexch('F', result, 'COMPORTEMENT', nume_store, compor, iret)
        if (iret .ne. 0) then
            call utmess('F', 'RESULT1_5')
        end if
        if (hasMFront(compor)) then
            call utmess('F', "COMPOR6_7")
        end if
        call comp_meca_pvar(ligrel, compor, comporInfo)
    end if
!
    call jeveuo(comporInfo(1:19)//'.INFO', 'L', vi=comporInfoInfo)
    nbCellMesh = comporInfoInfo(1)
    nbMapZone = comporInfoInfo(2)
    nt_vari = comporInfoInfo(4)
    if (.not. l_meta .and. nt_vari .eq. 0) then
        codret = 300
        goto 999
    end if
    call jeveuo(comporInfo(1:19)//'.ZONE', 'L', vi=comporInfoZone)
    call celces(field_in, 'V', field_in_s)
    call jeveuo(field_in_s//'.CESD', 'L', jv_in_cesd)
    call jeveuo(field_in_s//'.CESL', 'L', jv_in_cesl)
    call jeveuo(field_in_s//'.CESV', 'L', vr=v_in_cesv)
    call comp_meca_uvar(comporInfo, base_name, vari_redu, nb_vari_redu, codret)
!
! - Position of each variable in the created field. In parallel with a single file, the
!   components are exchanged between the processes (collective call): it must be done by all
!   of them, before any early exit
!
    if (lfichUniq .and. .not. l_meta) then
        call dismoi('NOM_GD', field_in_s, 'CHAMP', repk=nomgd)
        call impres_component_hpc(nomgd, vari_redu, ncmpvl, nb_vari_redu, indcmp)
    else if (nb_vari_redu .gt. 0) then
        call wkvect(indcmp, 'V V I', nb_vari_redu, jicmp)
        do iCmp = 1, nb_vari_redu
            zi(jicmp+iCmp-1) = iCmp
        end do
    end if
!
! - Behaviours that cannot give the names of their variables, only elastic behaviours
!
    if (codret .eq. 200) then
        goto 999
    end if
    if (nb_vari_redu .eq. 0) then
        codret = 300
        goto 999
    end if
    call jeveuo(vari_redu, 'L', vk16=v_vari_redu)
    call jeveuo(indcmp, 'L', jicmp)
!
! - Names of the components
!
    call wkvect(label_vxx, 'V V K8', nb_vari_redu, vk8=v_label_vxx)
    call wkvect(label, 'V V K16', 2*nb_vari_redu, vk16=v_label)
    do i_vari_redu = 1, nb_vari_redu
        call codent(i_vari_redu, 'G', saux07)
        v_label_vxx(i_vari_redu) = 'V'//saux07
        v_label(2*(i_vari_redu-1)+1) = 'V'//saux07
        v_label(2*(i_vari_redu-1)+2) = v_vari_redu(i_vari_redu)
    end do
    call cescrm('V', field_out_s, field_loca, 'VARI_R', nb_vari_redu, &
                v_label_vxx, field_in_s)
    call jeveuo(field_out_s//'.CESD', 'L', jv_out_cesd)
    call jeveuo(field_out_s//'.CESL', 'L', jv_out_cesl)
    call jeveuo(field_out_s//'.CESV', 'L', vr=v_out_cesv)
!
! - Copy of the values
!
    call jeveuo(compor//'.DESC', 'L', vi=v_compor_desc)
    call jeveuo(jexnum(compor//'.LIMA', 1), 'L', vi=v_compor_lima)
    call jeveuo(jexatr(compor//'.LIMA', 'LONCUM'), 'L', vi=v_compor_lima_lc)
    do iMapZone = 1, nbMapZone
        nb_elem_zone = comporInfoZone(iMapZone)
        if (nb_elem_zone .ne. 0) then
            call codent(iMapZone, 'G', saux08)
            vari_link = base_name//saux08
            call jeveuo(vari_link, 'L', vi=v_vari_link)
            nbCell = 0
            posit = 0
            affe_type = v_compor_desc(1+3+(iMapZone-1)*2)
            affe_indx = v_compor_desc(1+4+(iMapZone-1)*2)
            if (affe_type .eq. 3) then
                nbCell = v_compor_lima_lc(1+affe_indx)-v_compor_lima_lc(affe_indx)
                posit = v_compor_lima_lc(affe_indx)
            else if (affe_type .eq. 1) then
                nbCell = nbCellMesh
                posit = 0
            else
                ASSERT(.false.)
            end if
            call jelira(jexnum(comporInfo(1:19)//'.VARI', iMapZone), 'LONMAX', nb_vari_zone)
            do iCell = 1, nbCell
                if (affe_type .eq. 3) then
                    nume_elem = v_compor_lima(posit+iCell-1)
                else
                    nume_elem = iCell
                end if
                nb_pt = zi(jv_in_cesd-1+5+4*(nume_elem-1)+1)
                nb_spt = zi(jv_in_cesd-1+5+4*(nume_elem-1)+2)
                nb_vari = zi(jv_in_cesd-1+5+4*(nume_elem-1)+3)
                do i_pt = 1, nb_pt
                    do i_spt = 1, nb_spt
                        do i_vari = 1, nb_vari
                            call cesexi('C', jv_in_cesd, jv_in_cesl, nume_elem, i_pt, &
                                        i_spt, i_vari, jv_in)
                            if (jv_in .gt. 0 .and. i_vari .le. nb_vari_zone) then
                                i_vari_redu = v_vari_link(i_vari)
                                if (i_vari_redu .ne. 0) then
                                    poscmp = zi(jicmp+i_vari_redu-1)
                                    if (poscmp .eq. 0) cycle
                                    call cesexi('C', jv_out_cesd, jv_out_cesl, nume_elem, i_pt, &
                                                i_spt, poscmp, jv_out)
                                    ASSERT(jv_out .ne. 0)
                                    jv_out = abs(jv_out)
                                    v_out_cesv(jv_out) = v_in_cesv(jv_in)
                                    zl(jv_out_cesl-1+jv_out) = .true.
                                end if
                            end if
                        end do
                    end do
                end do
            end do
        end if
    end do
    call cescel(field_out_s, ligrel, ' ', ' ', 'OUI', &
                nume_elem, base, field_out, 'F', codret_dummy)
!
999 continue
    call detrsd('CHAM_ELEM_S', field_in_s)
    call detrsd('CHAM_ELEM_S', field_out_s)
    call jedetr(comporInfo(1:19)//'.ZONE')
    call jedetr(comporInfo(1:19)//'.INFO')
    call jedetr(comporInfo(1:19)//'.ELEM')
    call jedetr(comporInfo(1:19)//'.RELA')
    call jedetc('V', comporInfo(1:19)//'.VARI', 1)
    call jedetc('V', comporInfo(1:19)//'.PHAS', 1)
    call jedetr(vari_redu)
    call jedetr(label_vxx)
    call jedetr(indcmp)
    do iMapZone = 1, nbMapZone
        call codent(iMapZone, 'G', saux08)
        vari_link = base_name//saux08
        call jedetr(vari_link)
    end do
    call jedema()
end subroutine

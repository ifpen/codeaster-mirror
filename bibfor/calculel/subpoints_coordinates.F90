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

subroutine subpoints_coordinates(modelZ, ligrelZ, caraElemZ, locZ, chsZ)
!
    implicit none
!
#include "asterf_types.h"
#include "asterfort/assert.h"
#include "asterfort/calc_coor_elga.h"
#include "asterfort/celces.h"
#include "asterfort/celfpg.h"
#include "asterfort/cesces.h"
#include "asterfort/copisd.h"
#include "asterfort/detrsd.h"
#include "asterfort/dismoi.h"
#include "asterfort/jedema.h"
#include "asterfort/jedetr.h"
#include "asterfort/jemarq.h"
#include "asterfort/jeveuo.h"
!
    character(len=*), intent(in) :: modelZ, ligrelZ, caraElemZ, locZ, chsZ
!
! --------------------------------------------------------------------------------------------------
!
! Positions des points et des sous-points des éléments d'un ligrel, en base globale
! (composantes X, Y, Z, W)
!
! ELGA : points de Gauss et sous-points (option COOR_ELGA, tous les éléments du ligrel doivent
!        savoir la calculer) ; les sous-points tiennent compte des caractéristiques élémentaires
!        (épaisseur, excentrement et orientation des coques, fibres, couches et secteurs)
! ELNO : sous-points aux noeuds, extrapolés des points de Gauss sous-point par sous-point avec
!        la matrice de passage de l'élément, comme les champs ELNO (W n'a pas de sens)
!
! In  modelZ    : modèle
! In  ligrelZ   : ligrel du modèle (restreint par exemple aux mailles d'un champ)
! In  caraElemZ : caractéristiques élémentaires (sous-points, orientation)
! In  locZ      : localisation des points : 'ELGA' ou 'ELNO'
! In  chsZ      : nom du CHAM_ELEM_S à créer (base globale)
!
! --------------------------------------------------------------------------------------------------
!
    character(len=8) :: mesh
    character(len=4) :: loc
    character(len=19) :: ligrel, chgeom, chelem, chsElga, chsOut
    character(len=24) :: fpg
    character(len=8), pointer :: lgrf(:) => null()
    integer(kind=8) :: iret
!
! --------------------------------------------------------------------------------------------------
!
    call jemarq()
! - copie sans partition : positions des seules mailles demandées, calculées par chaque processus
!   sans communication (un seul processus peut les demander)
    ligrel = '&&SUBPCOOR.LIGREL'
    call copisd('LIGREL', 'V', ligrelZ, ligrel)
    call jeveuo(ligrel//'.LGRF', 'E', vk8=lgrf)
    lgrf(2) = ' '
    loc = locZ
    chsOut = chsZ
    ASSERT(loc .eq. 'ELGA' .or. loc .eq. 'ELNO')
    call dismoi('NOM_MAILLA', ligrel, 'LIGREL', repk=mesh)
    chgeom = mesh//'.COORDO'
    chelem = '&&SUBPCOOR.CHELGA'
    chsElga = '&&SUBPCOOR.CHSELGA'
    fpg = '&&SUBPCOOR.CELFPG'
    call calc_coor_elga(modelZ, ligrel, chgeom, chelem, caraElemZ, 'V', ASTER_TRUE)
    if (loc .eq. 'ELGA') then
        call celces(chelem, 'G', chsOut)
    else
        call celces(chelem, 'V', chsElga)
        call celfpg(chelem, fpg, iret)
        ASSERT(iret .eq. 0)
        call cesces(chsElga, 'ELNO', ' ', ' ', fpg, 'G', chsOut)
        call detrsd('CHAM_ELEM_S', chsElga)
        call jedetr(fpg)
    end if
    call detrsd('CHAM_ELEM', chelem)
    call detrsd('LIGREL', ligrel)
!   sous-points des éléments (DCEL de cesvar), au nom du champ
    call detrsd('CHAM_ELEM_S', chelem)
    call jedema()
end subroutine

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
subroutine cesmax(cesz, vmax)
!
    implicit none
!
#include "jeveux.h"
#include "asterfort/assert.h"
#include "asterfort/cesexi.h"
#include "asterfort/dismoi.h"
#include "asterfort/jedema.h"
#include "asterfort/jemarq.h"
#include "asterfort/jeveuo.h"
!
    character(len=*), intent(in) :: cesz
    real(kind=8), intent(out) :: vmax(*)
!
! ------------------------------------------------------------------
! BUT : VALEUR ABSOLUE MAXIMALE DE CHAQUE COMPOSANTE D'UN CHAM_ELEM_S
! ------------------------------------------------------------------
!     ARGUMENTS:
! CESZ   IN   K19 : CHAM_ELEM_S NUMERIQUE (REEL, COMPLEXE OU ENTIER)
! VMAX   OUT  R   : VMAX(ICMP) = MAXIMUM DE |VALEUR| DE LA COMPOSANTE
!                   ICMP (0 SI ELLE N'EST PORTEE PAR AUCUN POINT)
!                   DIMENSION : NOMBRE DE COMPOSANTES DU CHAMP
! ------------------------------------------------------------------
!
    character(len=19) :: ces
    character(len=3) :: tsca
    integer(kind=8) :: jcesk, jcesd, jcesl, jcesv, ncmp, ima, ipt, isp, icmp, iad
!
!     ------------------------------------------------------------------
!
    call jemarq()
    ces = cesz
    call jeveuo(ces//'.CESK', 'L', jcesk)
    call jeveuo(ces//'.CESD', 'L', jcesd)
    call jeveuo(ces//'.CESL', 'L', jcesl)
    call jeveuo(ces//'.CESV', 'L', jcesv)
    call dismoi('TYPE_SCA', zk8(jcesk-1+2), 'GRANDEUR', repk=tsca)
!     -- PAS DE VALEUR ABSOLUE POUR UN CHAMP NON NUMERIQUE (K8, K16, K24, L)
    ASSERT(tsca .eq. 'R' .or. tsca .eq. 'C' .or. tsca .eq. 'I')
    ncmp = zi(jcesd-1+2)
!
    vmax(1:ncmp) = 0.d0
    do ima = 1, zi(jcesd-1+1)
        do ipt = 1, zi(jcesd-1+5+4*(ima-1)+1)
            do isp = 1, zi(jcesd-1+5+4*(ima-1)+2)
                do icmp = 1, ncmp
                    call cesexi('C', jcesd, jcesl, ima, ipt, isp, icmp, iad)
                    if (iad .le. 0) cycle
                    select case (tsca)
                    case ('R')
                        vmax(icmp) = max(vmax(icmp), abs(zr(jcesv-1+iad)))
                    case ('C')
                        vmax(icmp) = max(vmax(icmp), abs(zc(jcesv-1+iad)))
                    case ('I')
                        vmax(icmp) = max(vmax(icmp), dble(abs(zi(jcesv-1+iad))))
                    end select
                end do
            end do
        end do
    end do
!
    call jedema()
!
end subroutine

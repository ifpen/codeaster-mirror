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
subroutine pjelam(corres, ces1, ces2, nbamb, ecamax)
!
    implicit none
!
#include "asterf_types.h"
#include "jeveux.h"
#include "asterfort/as_allocate.h"
#include "asterfort/as_deallocate.h"
#include "asterfort/assert.h"
#include "asterfort/cesexi.h"
#include "asterfort/cesmax.h"
#include "asterfort/cncinv.h"
#include "asterfort/dismoi.h"
#include "asterfort/indiis.h"
#include "asterfort/jedema.h"
#include "asterfort/jedetr.h"
#include "asterfort/jemarq.h"
#include "asterfort/jenuno.h"
#include "asterfort/jeveuo.h"
#include "asterfort/jexatr.h"
#include "asterfort/jexnum.h"
#include "MeshTypes_type.h"
!
    character(len=16), intent(in) :: corres
    character(len=19), intent(in) :: ces1, ces2
    integer(kind=8), intent(out) :: nbamb
    real(kind=8), intent(out) :: ecamax
!
! ------------------------------------------------------------------
! BUT : COMPTER LES NOEUDS DE MA2 SITUES SUR UNE FRONTIERE COMMUNE A
!       PLUSIEURS MAILLES DE MA1 OU LA VALEUR PROJETEE DEPEND DE LA
!       MAILLE ASSOCIEE (CHOIX ARBITRAIRE, CF. U4.72.05)
! ------------------------------------------------------------------
!     ARGUMENTS:
! CORRES IN   K16 : NOM DE LA SD CORRESP_2_MAILLA
! CES1   IN   K19 : CHAM_ELEM_S ELNO A PROJETER (R OU C)
! CES2   IN   K19 : CHAM_ELEM_S ELNO PROJETE
! NBAMB  OUT  I   : NOMBRE DE NOEUDS DE MA2 CONCERNES
! ECAMAX OUT  R   : ECART RELATIF MAXIMAL ENTRE LES VALEURS POSSIBLES
!                   (RAPPORTE AU MAXIMUM DE LA COMPOSANTE)
! ------------------------------------------------------------------
!
    real(kind=8), parameter :: prec = 1.d-6
    character(len=24), parameter :: coninv = '&&PJELAM.CONINV'
    character(len=8) :: ma1, ma2, nomtyp
    character(len=3) :: tsca
    integer(kind=8) :: ilcnx1, ilcnx2, jinv1, jinv2, nuno2, ima, ima2, ino2, idecal, nbno1
    integer(kind=8) :: ino1, k, nbsign, ic, n1, ncand, dimc, dimmax, ityp, maxinv, nbnoma
    integer(kind=8) :: jce1k, jce1d, jce1l, jce1v, jce2k, jce2d, ncmp
    integer(kind=8) :: lnosig(MT_NNOMAX), dimtyp(MT_NTYMAX)
    real(kind=8) :: lcfsig(MT_NNOMAX), cfmax, ecart
    aster_logical :: lcommun
    integer(kind=8), pointer :: pjef_nb(:) => null()
    integer(kind=8), pointer :: pjef_nu(:) => null()
    integer(kind=8), pointer :: pjef_ma(:) => null()
    real(kind=8), pointer :: pjef_cf(:) => null()
    integer(kind=8), pointer :: connex1(:) => null()
    integer(kind=8), pointer :: connex2(:) => null()
    integer(kind=8), pointer :: typmail(:) => null()
    integer(kind=8), pointer :: cand(:) => null()
    integer(kind=8), pointer :: videcal(:) => null()
    real(kind=8), pointer :: cmpmax(:) => null()
    aster_logical, pointer :: lnode2(:) => null()
!
!     ------------------------------------------------------------------
!
    call jemarq()
    nbamb = 0
    ecamax = 0.d0
!
    call jeveuo(corres//'.PJEF_NB', 'L', vi=pjef_nb)
    call jeveuo(corres//'.PJEF_NU', 'L', vi=pjef_nu)
    call jeveuo(corres//'.PJEF_CF', 'L', vr=pjef_cf)
    call jeveuo(corres//'.PJEF_MA', 'L', vi=pjef_ma)
    call jeveuo(ces1//'.CESK', 'L', jce1k)
    call jeveuo(ces1//'.CESD', 'L', jce1d)
    call jeveuo(ces1//'.CESL', 'L', jce1l)
    call jeveuo(ces1//'.CESV', 'L', jce1v)
    call jeveuo(ces2//'.CESK', 'L', jce2k)
    call jeveuo(ces2//'.CESD', 'L', jce2d)
    ASSERT(zk8(jce1k-1+3) .eq. 'ELNO')
    ma1 = zk8(jce1k-1+1)
    ma2 = zk8(jce2k-1+1)
    call dismoi('TYPE_SCA', zk8(jce1k-1+2), 'GRANDEUR', repk=tsca)
    ASSERT(tsca .eq. 'R' .or. tsca .eq. 'C')
    ncmp = zi(jce1d-1+2)
    call jeveuo(ma1//'.CONNEX', 'L', vi=connex1)
    call jeveuo(jexatr(ma1//'.CONNEX', 'LONCUM'), 'L', ilcnx1)
    call jeveuo(ma1//'.TYPMAIL', 'L', vi=typmail)
    call jeveuo(ma2//'.CONNEX', 'L', vi=connex2)
    call jeveuo(jexatr(ma2//'.CONNEX', 'LONCUM'), 'L', ilcnx2)
    dimtyp(:) = -1
!
!     -- NOEUDS DE MA2 PORTANT LE CHAMP PROJETE ET DECALAGES DANS .PJEF_NU
    AS_ALLOCATE(vl=lnode2, size=size(pjef_nb))
    do ima2 = 1, zi(jce2d-1+1)
        do ino2 = 1, zi(jce2d-1+5+4*(ima2-1)+1)
            lnode2(connex2(zi(ilcnx2-1+ima2)-1+ino2)) = ASTER_TRUE
        end do
    end do
    AS_ALLOCATE(vi=videcal, size=size(pjef_nb))
    do nuno2 = 2, size(pjef_nb)
        videcal(nuno2) = videcal(nuno2-1)+pjef_nb(nuno2-1)
    end do
!
!     -- CONNECTIVITE INVERSE DE MA1 ET NOMBRE MAXIMAL DE MAILLES PAR NOEUD
    call cncinv(ma1, [0_8], 0_8, 'V', coninv)
    call jeveuo(jexnum(coninv, 1), 'L', jinv1)
    call jeveuo(jexatr(coninv, 'LONCUM'), 'L', jinv2)
    call dismoi('NB_NO_MAILLA', ma1, 'MAILLAGE', repi=nbnoma)
    maxinv = 1
    do k = 1, nbnoma
        maxinv = max(maxinv, zi(jinv2-1+k+1)-zi(jinv2-1+k))
    end do
    AS_ALLOCATE(vi=cand, size=maxinv)
!
!     -- VALEUR MAXIMALE DE CHAQUE COMPOSANTE DU CHAMP A PROJETER
    AS_ALLOCATE(vr=cmpmax, size=ncmp)
    call cesmax(ces1, cmpmax)
!
    do nuno2 = 1, size(pjef_nb)
        nbno1 = pjef_nb(nuno2)
        if (.not. lnode2(nuno2) .or. nbno1 .eq. 0) cycle
        idecal = videcal(nuno2)
!
!       -- NOEUDS DE LA MAILLE ASSOCIEE DE COEFFICIENT NON NUL
        ASSERT(nbno1 .le. MT_NNOMAX)
        cfmax = maxval(abs(pjef_cf(idecal+1:idecal+nbno1)))
        nbsign = 0
        do ino1 = 1, nbno1
            if (abs(pjef_cf(idecal+ino1)) .gt. 1.d-10*cfmax) then
                nbsign = nbsign+1
                lnosig(nbsign) = pjef_nu(idecal+ino1)
                lcfsig(nbsign) = pjef_cf(idecal+ino1)
            end if
        end do
        if (nbsign .eq. 0) cycle
!
!       -- MAILLES CANDIDATES : MAILLES DE LA PROJECTION PORTANT LE CHAMP ET
!          CONTENANT CES NOEUDS (DIMENSION MAXIMALE SEULEMENT : PAS LA PEAU)
        ncand = 0
        dimmax = -1
        n1 = lnosig(1)
        do ic = zi(jinv2-1+n1), zi(jinv2-1+n1+1)-1
            ima = zi(jinv1-1+ic)
            if (ima .eq. 0) cycle
            if (pjef_ma(ima) .eq. 0 .or. zi(jce1d-1+5+4*(ima-1)+1) .eq. 0) cycle
            lcommun = ASTER_TRUE
            do k = 2, nbsign
                if (indiis(connex1(zi(ilcnx1-1+ima):zi(ilcnx1+ima)-1), &
                           lnosig(k), 1_8, zi(ilcnx1+ima)-zi(ilcnx1-1+ima)) .eq. 0) then
                    lcommun = ASTER_FALSE
                    exit
                end if
            end do
            if (.not. lcommun) cycle
            ityp = typmail(ima)
            if (dimtyp(ityp) .lt. 0) then
                call jenuno(jexnum('&CATA.TM.NOMTM', ityp), nomtyp)
                call dismoi('DIM_TOPO', nomtyp, 'TYPE_MAILLE', repi=dimtyp(ityp))
            end if
            dimc = dimtyp(ityp)
            if (dimc .gt. dimmax) then
                dimmax = dimc
                ncand = 0
            end if
            if (dimc .eq. dimmax) then
                ncand = ncand+1
                cand(ncand) = ima
            end if
        end do
!
!       -- LE CHOIX DE LA MAILLE CHANGE-T-IL LA VALEUR PROJETEE ?
        if (ncand .lt. 2) cycle
        ecart = ecarel()
        if (ecart .gt. prec) then
            nbamb = nbamb+1
            ecamax = max(ecamax, ecart)
        end if
    end do
!
    AS_DEALLOCATE(vl=lnode2)
    AS_DEALLOCATE(vi=videcal)
    AS_DEALLOCATE(vi=cand)
    AS_DEALLOCATE(vr=cmpmax)
    call jedetr(coninv)
    call jedema()
!
contains
!
!   -- ECART RELATIF MAXIMAL ENTRE LES VALEURS INTERPOLEES DANS LES MAILLES CANDIDATES
    function ecarel() result(ecr)
        real(kind=8) :: ecr
        integer(kind=8) :: jc, kn, ip, iadr, nbval, kcmp
        complex(kind=8) :: vcand, vref
        aster_logical :: lcomp
        ecr = 0.d0
        do kcmp = 1, ncmp
            if (cmpmax(kcmp) .le. 0.d0) cycle
            nbval = 0
            do jc = 1, ncand
                vcand = dcmplx(0.d0, 0.d0)
                lcomp = ASTER_TRUE
                do kn = 1, nbsign
                    ip = indiis(connex1(zi(ilcnx1-1+cand(jc)):zi(ilcnx1+cand(jc))-1), &
                                lnosig(kn), 1_8, zi(ilcnx1+cand(jc))-zi(ilcnx1-1+cand(jc)))
                    ASSERT(ip .gt. 0)
                    call cesexi('C', jce1d, jce1l, cand(jc), ip, 1, kcmp, iadr)
                    if (iadr .le. 0) then
                        lcomp = ASTER_FALSE
                        exit
                    end if
                    if (tsca .eq. 'R') then
                        vcand = vcand+lcfsig(kn)*dcmplx(zr(jce1v-1+iadr), 0.d0)
                    else
                        vcand = vcand+lcfsig(kn)*zc(jce1v-1+iadr)
                    end if
                end do
                if (.not. lcomp) cycle
                nbval = nbval+1
                if (nbval .eq. 1) then
                    vref = vcand
                else
                    ecr = max(ecr, abs(vcand-vref)/cmpmax(kcmp))
                end if
            end do
        end do
    end function ecarel
!
end subroutine

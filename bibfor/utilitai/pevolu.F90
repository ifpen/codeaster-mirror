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

subroutine pevolu(resu, modele, carele, nbocc)
!
    use postElem_module, only: PostElemRows, createRows, deleteRows, getStores
    implicit none
!
#include "asterf_types.h"
#include "jeveux.h"
#include "asterc/indik8.h"
#include "asterfort/as_allocate.h"
#include "asterfort/as_deallocate.h"
#include "asterfort/asmpi_comm_vect.h"
#include "asterfort/asmpi_info.h"
#include "asterfort/assert.h"
#include "asterfort/celces.h"
#include "asterfort/chpond.h"
#include "asterfort/convertFieldNodeToNeutElem.h"
#include "asterfort/detrsd.h"
#include "asterfort/dismoi.h"
#include "asterfort/exlim1.h"
#include "asterfort/getvid.h"
#include "asterfort/getvis.h"
#include "asterfort/getvr8.h"
#include "asterfort/getvtx.h"
#include "asterfort/jedema.h"
#include "asterfort/jedetr.h"
#include "asterfort/jemarq.h"
#include "asterfort/jeveuo.h"
#include "asterfort/pebpct.h"
#include "asterfort/rsexch.h"
#include "asterfort/tbajli.h"
#include "asterfort/tbajpa.h"
#include "asterfort/tbcrsd.h"
#include "asterfort/utflm2.h"
#include "asterfort/utmess.h"
!
    integer(kind=8) :: nbocc
    character(len=8) :: modele, carele
    character(len=19) :: resu
!
!     OPERATEUR :  POST_ELEM
!     TRAITEMENT DU MOT CLE-FACTEUR : "VOLUMOGRAMME"
!     ------------------------------------------------------------------
!
    character(len=12), parameter :: motfac = 'VOLUMOGRAMME'
    integer(kind=8), parameter :: nbpar = 11, nbpar_gd = 8
    character(len=16), parameter :: nompar(nbpar) = (/ &
                                    'RESULTAT        ', 'NOM_CHAM        ', 'NUME_ORDRE      ', &
                                    'INST            ', 'NOM_CMP         ', 'GROUP_MA        ', &
                                    'RESTRICTION     ', 'INTERVALLE      ', 'BORNE_INF       ', &
                                    'BORNE_SUP       ', 'DISTRIBUTION    '/)
    character(len=8), parameter :: typpar(nbpar) = (/'K8 ', 'K16', 'I  ', 'R  ', 'K8 ', 'K24', &
                                                     'K8 ', 'I  ', 'R  ', 'R  ', 'R  '/)
    character(len=16), parameter :: nompar_gd(nbpar_gd) = (/ &
                                    'CHAM_GD         ', 'NOM_CMP         ', 'GROUP_MA        ', &
                                    'RESTRICTION     ', 'INTERVALLE      ', 'BORNE_INF       ', &
                                    'BORNE_SUP       ', 'DISTRIBUTION    '/)
    character(len=8), parameter :: typpar_gd(nbpar_gd) = (/'K8 ', 'K8 ', 'K24', 'K8 ', &
                                                           'I  ', 'R  ', 'R  ', 'R  '/)
    character(len=19), parameter :: ligrel_red = '&&PEVOLU.LIGREL', cespoi = '&&PEVOLU_POIDS'
    character(len=19), parameter :: champ_neut = '&&PEVOLU.CHAM', champ_s = '&&PEVOLU.CHAM_EL_S'
    character(len=19), parameter :: ponder = '&&PEVOLU.PONDERE'
    complex(kind=8), parameter :: c16b = (0.d0, 0.d0)
!
    integer(kind=8) :: nr, nd, iret, iocc, iRow, iStore, iCell, ii, jadr, rank
    integer(kind=8) :: nbStore, nbma, nbmaf, nbcmp, nucmp, ncmpm, nbint, nb_vale, vali(2)
    real(kind=8) :: seuil, borne(2), valr(4)
    mpi_int :: mrank
    character(len=4) :: tych
    character(len=8) :: mailla, resuco, chamg, nomgd, infoma, norme, nomcmp
    character(len=16) :: nomcha, nomcha_prec, nomcha_poids
    character(len=19) :: cham, cham2, chams, ligrel, ligrmo
    character(len=24) :: valk(5)
    aster_logical :: toneut, lbornes, lseuil, lComplex
    type(PostElemRows) :: rows
    integer(kind=8), pointer :: listStore(:) => null(), maex(:) => null(), repe(:) => null()
    integer(kind=8), pointer :: cells(:) => null(), list_ma(:) => null(), list_filtre(:) => null()
    integer(kind=8), pointer :: nb_interv(:) => null(), adr(:) => null()
    real(kind=8), pointer :: listTime(:) => null()
    real(kind=8), pointer :: borpct(:) => null(), voltot(:) => null()
    aster_logical, pointer :: calcule(:) => null()
    character(len=8), pointer :: cmp1(:) => null(), cmp2(:) => null()
!     ------------------------------------------------------------------
!
    call jemarq()
!
    call dismoi('NOM_MAILLA', modele, 'MODELE', repk=mailla)
    call dismoi('NB_MA_MAILLA', mailla, 'MAILLAGE', repi=nbma)
!
! --- CHAMP OU RESULTAT, INSTANTS ET TABLE
    call getvid(' ', 'RESULTAT', scal=resuco, nbret=nr)
    call getvid(' ', 'CHAM_GD', scal=chamg, nbret=nd)
    if (nr .eq. 0) resuco = ' '
    call getStores(resuco, ' ', 1, 0.d0, nbStore, listStore, listTime, &
                   lUserOrder=ASTER_TRUE)
    call tbcrsd(resu, 'G')
    if (nr .ne. 0) then
        call tbajpa(resu, nbpar, nompar, typpar)
    else
        call tbajpa(resu, nbpar_gd, nompar_gd, typpar_gd)
    end if
!
! --- MAILLES DE CHAQUE OCCURRENCE : ON MET A ZERO CELLES QUI SONT HORS DU MODELE, D'UNE AUTRE
!     DIMENSION QUE TYPE_MAILLE OU D'UN AUTRE SOUS-DOMAINE
    call createRows(mailla, motfac, 1, nbocc, ASTER_FALSE, rows)
    call dismoi('NOM_LIGREL', modele, 'MODELE', repk=ligrmo)
    call jeveuo(ligrmo//'.REPE', 'L', vi=repe)
    if (rows%lParallelMesh) then
        call jeveuo(mailla//'.MAEX', 'L', vi=maex)
        call asmpi_info(rank=mrank)
        rank = to_aster_int(mrank)
    end if
    AS_ALLOCATE(vi=list_ma, size=nbma)
    AS_ALLOCATE(vi=nb_interv, size=max(1, rows%nbRow))
    AS_ALLOCATE(vi=adr, size=max(1, rows%nbRow))
    nb_vale = 0
    do iRow = 1, rows%nbRow
        iocc = rows%iocc(iRow)
        cells => rows%cell(rows%first(iRow):rows%first(iRow)+rows%nbCell(iRow)-1)
        call getvtx(motfac, 'TYPE_MAILLE', iocc=iocc, scal=infoma, nbret=iret)
        if (iret .ne. 0 .and. cells(1) .ne. 0) then
            AS_ALLOCATE(vi=list_filtre, size=size(cells, kind=8))
            call utflm2(mailla, cells, size(cells, kind=8), merge(2, 3, infoma .eq. '2D'), &
                        ' ', nbmaf, list_filtre)
            cells(:) = 0
            cells(1:nbmaf) = list_filtre(1:nbmaf)
            AS_DEALLOCATE(vi=list_filtre)
        end if
        do iCell = 1, size(cells, kind=8)
            if (cells(iCell) .eq. 0) cycle
            if (repe(2*(cells(iCell)-1)+1) .eq. 0) then
                cells(iCell) = 0
            else if (rows%lParallelMesh) then
                if (maex(cells(iCell)) .ne. rank) cells(iCell) = 0
            end if
            if (cells(iCell) .ne. 0) list_ma(cells(iCell)) = cells(iCell)
        end do
        nbmaf = count(cells .ne. 0)
        if (rows%lParallelMesh) call asmpi_comm_vect('MPI_SUM', 'I', sci=nbmaf)
        if (nbmaf .eq. 0) call utmess('F', 'PREPOST2_6')
!
        call getvis(motfac, 'NB_INTERV', iocc=iocc, scal=nbint, nbret=iret)
        if (iret .eq. 0) nbint = 2
        nb_interv(iRow) = nbint
        adr(iRow) = nb_vale
        nb_vale = nb_vale+3*nbint
    end do
!
! --- LIGREL DE TOUTES LES MAILLES A CONSIDERER
    ligrel = ' '
    nbmaf = 0
    do iCell = 1, nbma
        if (list_ma(iCell) .eq. 0) cycle
        nbmaf = nbmaf+1
        list_ma(nbmaf) = iCell
    end do
    if (nbmaf .gt. 0) then
        ligrel = ligrel_red
        call exlim1(list_ma, nbmaf, modele, 'V', ligrel)
    end if
    AS_DEALLOCATE(vi=list_ma)
!
! --- CALCUL DE LA DISTRIBUTION : LE CHAMP N'EST CONVERTI QU'UNE FOIS PAR INSTANT POUR LES
!     OCCURRENCES SUCCESSIVES DE MEME NOM_CHAM
    AS_ALLOCATE(vr=borpct, size=max(1, nb_vale*nbStore))
    AS_ALLOCATE(vr=voltot, size=max(1, rows%nbRow*nbStore))
    AS_ALLOCATE(vl=calcule, size=max(1, rows%nbRow*nbStore))
    nomcha_poids = ' '
    toneut = ASTER_FALSE
    do iStore = 1, nbStore
        nomcha_prec = ' '
        do iRow = 1, rows%nbRow
            iocc = rows%iocc(iRow)
            nomcha = chamg
            if (nr .ne. 0) then
                call getvtx(motfac, 'NOM_CHAM', iocc=iocc, scal=nomcha, nbret=iret)
                if (iret .eq. 0) call utmess('F', 'POSTELEM_4')
            end if
!
            if (nomcha .ne. nomcha_prec) then
                nomcha_prec = nomcha
                call detrsd('CHAM_ELEM_S', champ_s)
                if (toneut) then
                    AS_DEALLOCATE(vk8=cmp1)
                    AS_DEALLOCATE(vk8=cmp2)
                end if
                toneut = ASTER_FALSE
                cham2 = chamg
                if (nr .ne. 0) call rsexch('F', resuco, nomcha, listStore(iStore), cham2, iret)
                call dismoi('TYPE_CHAMP', cham2, 'CHAMP', repk=tych, arret='C', ier=iret)
                call dismoi('NOM_GD', cham2, 'CHAMP', repk=nomgd, arret='C', ier=iret)
                lComplex = nomgd(6:6) .eq. 'C'
                if (lComplex) cycle
!
                cham = cham2
                toneut = tych(1:2) .ne. 'EL'
                if (toneut) then
                    cham = champ_neut
                    call convertFieldNodeToNeutElem(modele, ligrel, cham2, cham, ncmpm, cmp1, cmp2)
                    tych = 'ELGA'
                end if
                chams = ' '
                if (ligrel .ne. ' ') then
                    chams = champ_s
                    call celces(cham, 'V', chams)
                    if (nomcha .ne. nomcha_poids) then
                        call detrsd('CHAM_ELEM_S', cespoi)
                        call jedetr(cespoi//'.PDSM')
                        call chpond(tych, 'NON ', cham, ponder, cespoi, ligrel, carele)
                        call detrsd('CHAM_ELEM_S', ponder)
                        nomcha_poids = nomcha
                    end if
                    if (toneut) call detrsd('CHAMP', cham)
                end if
            end if
            if (lComplex) cycle
!
            call getvtx(motfac, 'NOM_CMP', iocc=iocc, scal=nomcmp, nbret=nbcmp)
            if (toneut) then
                nucmp = indik8(cmp1, nomcmp, 1, ncmpm)
                if (nucmp .gt. 0) nomcmp = cmp2(nucmp)
            end if
            call getvr8(motfac, 'SEUIL', iocc=iocc, scal=seuil, nbret=iret)
            lseuil = iret .ne. 0
            call getvtx(motfac, 'NORME', iocc=iocc, scal=norme, nbret=iret)
            call getvr8(motfac, 'BORNES', iocc=iocc, nbval=2, vect=borne, nbret=iret)
            lbornes = iret .ne. 0
            if (lbornes) then
                ASSERT(borne(1) .lt. borne(2))
            end if
            ii = (iStore-1)*rows%nbRow+iRow
            jadr = (iStore-1)*nb_vale+adr(iRow)
            call pebpct(rows, iRow, chams, tych, cespoi, nomcmp, nb_interv(iRow), &
                        lbornes, borne, norme, lseuil, seuil, &
                        borpct(jadr+1:), voltot(ii))
            calcule(ii) = ASTER_TRUE
        end do
    end do
!
! --- REMPLISSAGE DE LA TABLE
    do iRow = 1, rows%nbRow
        iocc = rows%iocc(iRow)
        nomcha = chamg
        if (nr .ne. 0) call getvtx(motfac, 'NOM_CHAM', iocc=iocc, scal=nomcha, nbret=iret)
        call getvtx(motfac, 'NOM_CMP', iocc=iocc, scal=nomcmp, nbret=nbcmp)
        call getvtx(motfac, 'TYPE_MAILLE', iocc=iocc, scal=infoma, nbret=iret)
        if (iret .eq. 0) infoma = '-'
        valk(1) = resuco
        valk(2) = nomcha
        valk(3) = nomcmp
        valk(4) = rows%name(iRow)
        if (rows%entity(iRow) .eq. 'TOUT') valk(4) = '-'
        valk(5) = infoma
        do iStore = 1, nbStore
            if (.not. calcule((iStore-1)*rows%nbRow+iRow)) cycle
            valr(1) = listTime(iStore)
            vali(1) = listStore(iStore)
            do ii = 1, nb_interv(iRow)
                jadr = (iStore-1)*nb_vale+adr(iRow)+3*(ii-1)
                valr(2:4) = borpct(jadr+1:jadr+3)
                vali(2) = ii
                if (nr .ne. 0) then
                    call tbajli(resu, nbpar, nompar, vali, valr, [c16b], valk, 0)
                else
                    call tbajli(resu, nbpar_gd, nompar_gd, vali(2), valr(2), [c16b], valk(2), 0)
                end if
            end do
!           VOLUME TOTAL CONCERNE PAR LE CALCUL (DANS LES BORNES SI ELLES SONT FOURNIES)
            vali = [iocc, iStore]
            call utmess('I', 'UTILITAI7_14', ni=2, vali=vali, &
                        sr=voltot((iStore-1)*rows%nbRow+iRow))
        end do
    end do
!
    call deleteRows(rows)
    AS_DEALLOCATE(vi=nb_interv)
    AS_DEALLOCATE(vi=adr)
    AS_DEALLOCATE(vr=borpct)
    AS_DEALLOCATE(vr=voltot)
    AS_DEALLOCATE(vl=calcule)
    if (toneut) then
        AS_DEALLOCATE(vk8=cmp1)
        AS_DEALLOCATE(vk8=cmp2)
    end if
    call detrsd('CHAM_ELEM_S', champ_s)
    call detrsd('CHAM_ELEM_S', cespoi)
    call jedetr(cespoi//'.PDSM')
    if (ligrel .ne. ' ') call detrsd('LIGREL', ligrel)
!
    call jedema()
!
end subroutine

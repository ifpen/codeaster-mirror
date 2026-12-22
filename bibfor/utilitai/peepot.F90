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
subroutine peepot(tablOutZ, &
                  modelZ, materFieldZ, materCodeZ, caraElemZ, &
                  numeHarm, nbFactorKeyword)
!
    use postElem_module, only: PostElemRows, addEnergy, createRows, deleteRows, getStores
    implicit none
!
#include "asterc/r8vide.h"
#include "asterf_types.h"
#include "asterfort/assert.h"
#include "asterfort/chpve2.h"
#include "asterfort/compEnergyPotential.h"
#include "asterfort/dismoi.h"
#include "asterfort/exlim3.h"
#include "asterfort/gettco.h"
#include "asterfort/getvid.h"
#include "asterfort/getvr8.h"
#include "asterfort/jedema.h"
#include "asterfort/jedetr.h"
#include "asterfort/jemarq.h"
#include "asterfort/jerecu.h"
#include "asterfort/mecham.h"
#include "asterfort/mechti.h"
#include "asterfort/meharm.h"
#include "asterfort/rsadpa.h"
#include "asterfort/rsexch.h"
#include "asterfort/tbajpa.h"
#include "asterfort/tbcrsd.h"
#include "asterfort/utmess.h"
#include "asterfort/vrcins.h"
#include "asterfort/vrcref.h"
#include "jeveux.h"
!
    character(len=*), intent(in) :: tablOutZ, modelZ, materFieldZ, materCodeZ, caraElemZ
    integer(kind=8), intent(in) :: numeHarm, nbFactorKeyword
!
! --------------------------------------------------------------------------------------------------
!     OPERATEUR   POST_ELEM
!     TRAITEMENT DU MOT CLE-FACTEUR "ENER_POT"
! --------------------------------------------------------------------------------------------------
!
    character(len=16), parameter :: option = 'ENER_POT'
    integer(kind=8) :: iret, nbStore, iStore, numeStore
    integer(kind=8) :: ire1, ire2, nbret
    integer(kind=8) :: icheml, ier, jnmo, cellExtra
    real(kind=8) :: inst, rundf
    character(len=1), parameter :: jvBase = "V"
    character(len=2) :: codret
    character(len=8) :: mesh, result
    character(len=8) :: physQuanName
    character(len=16) :: resultType, optio2
    character(len=19) :: epotElem, ligrel
    character(len=19) :: field, epotElemUser
    character(len=24) :: chtime, fieldType, chgeom, chtemp, chharm, chdisp
    character(len=24) :: compor
    aster_logical :: l_temp
    character(len=19), parameter :: chvarc = '&&PEECIN.VARC', chvref = '&&PEEPOT.VARC_REF'
    integer(kind=8), pointer :: listStore(:) => null()
    real(kind=8), pointer :: listTime(:) => null()
    type(PostElemRows) :: rows
    aster_logical :: lFieldUser, lResultUser, lHasTime, lTime
    integer(kind=8), parameter :: nbParaResu = 6, nbParaField = 4
    character(len=16) :: tablRParaName(nbParaResu)
    character(len=8), parameter :: tablRParaType(nbParaResu) = &
                                   (/'I  ', 'R  ', &
                                     'K24', 'K8 ', 'R  ', 'R  '/)
    character(len=16), parameter :: tablFParaName(nbParaField) = &
                                    (/'LIEU      ', 'ENTITE    ', 'TOTALE    ', 'POUR_CENT '/)
    character(len=8), parameter :: tablFParaType(nbParaField) = &
                                   (/'K24', 'K8 ', 'R  ', 'R  '/)
    character(len=16), parameter :: fieldTypePara(3) = &
                                    (/'NOEU#DEPL_R', 'NOEU#TEMP_R', 'ELEM#ENER_R'/)
!
! --------------------------------------------------------------------------------------------------
!
    call jemarq()

! - Initialisations
    rundf = r8vide()
    inst = 0.d0
    chtemp = ' '
    chdisp = ' '
    resultType = ' '

! - Get field from user
    call getvid(' ', 'CHAM_GD', scal=field, nbret=nbret)
    lFieldUser = nbret .ne. 0
    if (lFieldUser) then
        call chpve2(field, 3, fieldTypePara, ier)
        call dismoi('TYPE_SUPERVIS', field, 'CHAMP', repk=fieldType)
        call dismoi('NOM_GD', field, 'CHAMP', repk=physQuanName)
    end if

! - Get parameters
    call getvr8(' ', 'INST', scal=inst, nbret=nbRet)
    lHasTime = nbRet .ne. 0
    call getvid(' ', 'RESULTAT', scal=result, nbret=nbRet)
    lResultUser = nbret .ne. 0

! - Parameters in output table
    tablRParaName(1) = 'NUME_ORDRE'
    tablRParaName(3) = 'LIEU      '
    tablRParaName(4) = 'ENTITE    '
    tablRParaName(5) = 'TOTALE    '
    tablRParaName(6) = 'POUR_CENT '
    if (lResultUser) then
        call gettco(result, resultType)
        if (resultType(1:9) .eq. 'MODE_MECA') then
            tablRParaName(2) = 'FREQ'
        else if (resultType(1:9) .eq. 'EVOL_THER' .or. resultType(1:9) .eq. 'EVOL_ELAS' .or. &
                 resultType(1:9) .eq. 'MULT_ELAS' .or. resultType(1:9) .eq. 'EVOL_NOLI' .or. &
                 resultType(1:10) .eq. 'DYNA_TRANS') then
            tablRParaName(2) = 'INST'
        else
            ASSERT(ASTER_FALSE)
        end if
    end if

! - Prepare input fields
    call mecham(option, modelZ, numeHarm, &
                chgeom, chharm, iret)
    if (iret .ne. 0) goto 90
    mesh = chgeom(1:8)
!
    call exlim3(option, 'V', modelZ, ligrel, cellExtra)
!
    if (.not. lResultUser) result = ' '
    call getStores(result, ' ', 1, inst, nbStore, listStore, listTime, lTime)
    if (nbStore .eq. 0) goto 90
    lHasTime = lHasTime .or. lTime
    call tbcrsd(tablOutZ, 'G')
    if (lFieldUser) then
        call tbajpa(tablOutZ, nbParaField, tablFParaName, tablFParaType)
    else
        ASSERT(lResultUser)
        call tbajpa(tablOutZ, nbParaResu, tablRParaName, tablRParaType)
    end if

! - Get rows of the table
    call createRows(mesh, option, 1, nbFactorKeyword, ASTER_FALSE, rows)

!-----------------------------------------------------------------------------
! BOUCLE PRINCIPALE SUR LES PAS DE TEMPS / MODES
!-----------------------------------------------------------------------------
    do iStore = 1, nbStore
        call jemarq()
        call jerecu('V')
        icheml = 0
        numeStore = listStore(iStore)
        inst = listTime(iStore)

        if (resultType .eq. 'FOURIER_ELAS') then
            call rsadpa(result, 'L', 1, 'NUME_MODE', numeStore, 0, sjv=jnmo)
            call meharm(modelZ, zi(jnmo), chharm)
        end if

        chtime = ' '
        if (lHasTime) then
            call mechti(mesh, inst, rundf, rundf, chtime)
        end if
!
        if (lResultUser) then
            call rsexch(' ', result, 'EPOT_ELEM', numeStore, epotElemUser, iret)
            if (iret .gt. 0) then
                call rsexch(' ', result, 'DEPL', numeStore, field, ire1)
                if (ire1 .gt. 0) then
                    call rsexch(' ', result, 'TEMP', numeStore, field, ire2)
                    if (ire2 .gt. 0) goto 72
                    call dismoi('NOM_GD', field, 'CHAMP', repk=physQuanName)
                    call dismoi('TYPE_SUPERVIS', field, 'CHAMP', repk=fieldType)
                else
                    call dismoi('NOM_GD', field, 'CHAMP', repk=physQuanName)
                    call dismoi('TYPE_SUPERVIS', field, 'CHAMP', repk=fieldType)
                end if
            else
                call dismoi('TYPE_SUPERVIS', epotElemUser, 'CHAMP', repk=fieldType)
                call dismoi('NOM_GD', epotElemUser, 'CHAMP', repk=physQuanName)
            end if
        end if
!
        if (fieldType(1:7) .eq. 'CHAM_NO') then
            call vrcins(modelZ, materFieldZ, caraElemZ, inst, chvarc, codret)
            call vrcref(modelZ(1:8), materFieldZ(1:8), caraElemZ(1:8), chvref(1:19))
            if (physQuanName(1:4) .eq. 'DEPL') then
                optio2 = 'EPOT_ELEM'
                l_temp = ASTER_FALSE
            else if (physQuanName(1:4) .eq. 'TEMP') then
                optio2 = 'ETHE_ELEM'
                l_temp = ASTER_TRUE
            else
                call utmess('F', 'UTILITAI3_73')
            end if

        else if (fieldType(1:9) .eq. 'CHAM_ELEM') then
            if (physQuanName(1:4) .eq. 'ENER') then
                epotElem = epotElemUser
                goto 30
            else
                call utmess('F', 'UTILITAI3_73')
            end if
        else
            call utmess('F', 'UTILITAI3_73')
        end if

        icheml = 1
        epotElem = '&&PEEPOT.CHAM_ELEM'
        compor = materFieldZ(1:8)//'.COMPOR'
        if (l_temp) then
            chtemp = field
            chdisp = ' '
        else
            chdisp = field
            chtemp = ' '
        end if

        call compEnergyPotential(optio2, &
                                 modelZ, materFieldZ, materCodeZ, caraElemZ, compor, &
                                 chdisp, chharm, chgeom, &
                                 chtime, chvarc, chvref, &
                                 l_temp, chtemp, &
                                 ligrel, jvBase, epotElem, &
                                 iret)
30      continue
!
! ----- Energy of each row (a field given by the user is on the whole model: nothing to exclude)
        call addEnergy(tablOutZ, tablRParaName, lResultUser, numeStore, inst, epotElem, rows, &
                       merge(0, cellExtra, fieldType(1:9) .eq. 'CHAM_ELEM'))
        call jedetr('&&PEEPOT.PAR')
        if (icheml .ne. 0) call jedetr(epotElem)
72      continue
        call jedema()
    end do
!
    call deleteRows(rows)
!
90  continue
    call jedema()
end subroutine peepot

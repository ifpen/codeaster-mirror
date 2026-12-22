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
subroutine pemain(tablOutZ, &
                  modelZ, materFieldZ, materCodeZ, caraElemZ, numeHarm, &
                  nbFactorKeyword, deformZ)
!
    use coorSyst_module, only: setOrieFields
    use postElem_module, only: PostElemRows, createRows, deleteRows
    implicit none
!
#include "asterfort/as_allocate.h"
#include "asterfort/as_deallocate.h"
#include "asterfort/calcul.h"
#include "asterfort/detrsd.h"
#include "asterfort/exlim3.h"
#include "asterfort/getvr8.h"
#include "asterfort/infniv.h"
#include "asterfort/jedema.h"
#include "asterfort/jemarq.h"
#include "asterfort/mecham.h"
#include "asterfort/pemica.h"
#include "asterfort/setStructFields.h"
#include "asterfort/tbajli.h"
#include "asterfort/tbajpa.h"
#include "asterfort/tbcrsd.h"
#include "asterfort/vtgpld.h"
#include "jeveux.h"
!
    character(len=*), intent(in) :: tablOutZ
    character(len=*), intent(in) :: modelZ, materFieldZ, materCodeZ, caraElemZ
    integer(kind=8), intent(in) :: numeHarm, nbFactorKeyword
    character(len=*), intent(in) :: deformZ
!
! --------------------------------------------------------------------------------------------------
!
! POST_ELEM
!
! TRAITEMENT DU MOT CLE-FACTEUR "MASS_INER"
!
! --------------------------------------------------------------------------------------------------
!
    character(len=16), parameter :: option = "MASS_INER"
    integer(kind=8), parameter :: nbFieldInMax = 100, nbFieldOut = 1
    character(len=8) :: lpain(nbFieldInMax), lpaout(nbFieldOut)
    character(len=19) :: lchin(nbFieldInMax), lchout(nbFieldOut)
!
    integer(kind=8) :: nbFieldIn, cellExtra
    integer(kind=8) :: ibid, iret, iFactorKeyword, nr
    integer(kind=8) :: ifm, niv
    integer(kind=8), parameter :: nbValeR1 = 16, nbValeR2 = 25
    integer(kind=8) :: nbValeR
    real(kind=8) :: orig(3), pg(3)
    character(len=8) :: mesh
    character(len=19), parameter :: chelem = '&&PEMAIN.MASS_INER'
    character(len=24), parameter :: chgeo2 = '&&PEMAIN.CH_GEOMER'
    character(len=19) :: chdef
    character(len=24) :: valk(2)
    character(len=24) :: chgeom, chharm, ligrel
    complex(kind=8) :: c16b
    real(kind=8), pointer :: vale(:) => null(), vr(:) => null()
    type(PostElemRows) :: rows
    integer(kind=8) :: iRow
!
    integer(kind=8), parameter :: nbParaResu1 = 18, nbParaResu2 = 27
    integer(kind=8) :: nbParaResu
    integer(kind=8), parameter :: nbParaResuMax = 27
    character(len=16), parameter :: tablParaName(nbParaResuMax) = &
                                    (/'LIEU     ', 'ENTITE   ', 'MASSE    ', 'CDG_X    ', &
                                      'CDG_Y    ', 'CDG_Z    ', 'IX_G     ', 'IY_G     ', &
                                      'IZ_G     ', 'IXY_G    ', 'IXZ_G    ', 'IYZ_G    ', &
                                      'IX_PRIN_G', 'IY_PRIN_G', 'IZ_PRIN_G', 'ALPHA    ', &
                                      'BETA     ', 'GAMMA    ', 'X_P      ', 'Y_P      ', &
                                      'Z_P      ', 'IX_P     ', 'IY_P     ', 'IZ_P     ', &
                                      'IXY_P    ', 'IXZ_P    ', 'IYZ_P    '/)
    character(len=8), parameter :: tablParaType(nbParaResuMax) = &
                                   (/'K24', 'K8 ', 'R  ', 'R  ', &
                                     'R  ', 'R  ', 'R  ', 'R  ', &
                                     'R  ', 'R  ', 'R  ', 'R  ', &
                                     'R  ', 'R  ', 'R  ', 'R  ', &
                                     'R  ', 'R  ', 'R  ', 'R  ', &
                                     'R  ', 'R  ', 'R  ', 'R  ', &
                                     'R  ', 'R  ', 'R  '/)
!
! --------------------------------------------------------------------------------------------------
!
    call jemarq()
    call infniv(ifm, niv)

! - Initializations
    ibid = 0
    c16b = (0.d0, 0.d0)
    chdef = deformZ
    lpain = ' '
    lchin = ' '
    lpaout = ' '
    lchout = ' '

! - Check and prepare input fields
    call mecham(option, modelZ, numeHarm, &
                chgeom, chharm, iret)

    if (iret .ne. 0) goto 60
    mesh = chgeom(1:8)
!
    call exlim3(option, 'V', modelZ, ligrel, cellExtra)

! - Add input fields
    lpain(1) = 'PGEOMER'
    if (chdef .ne. ' ') then
        call vtgpld('CUMU', 1.d0, chgeom, chdef, 'V', chgeo2)
        lchin(1) = chgeo2(1:19)
    else
        lchin(1) = chgeom(1:19)
    end if
    lpain(2) = 'PMATERC'
    lchin(2) = materCodeZ
    lpain(3) = 'PCOMPOR'
    lchin(3) = materFieldZ(1:8)//'.COMPOR'
    nbFieldIn = 3

! - Add fields for structural elements
    call setStructFields(caraElemZ, nbFieldInMax, lchin, lpain, nbFieldIn)

! - Add fields for orientation
    call setOrieFields(nbFieldInMax, lpain, lchin, &
                       nbFieldIn, caraElemZ, materFieldZ)

! - Set output field
    lpaout(1) = 'PMASSINE'
    lchout(1) = chelem
!
    call calcul('S', option, ligrel, &
                nbFieldIn, lchin, lpain, &
                nbFieldOut, lchout, lpaout, &
                'V', 'OUI')

! - Prepare list of parameters in table
    nbValeR = nbValeR1
    nbParaResu = nbParaResu1
    do iFactorKeyword = 1, nbFactorKeyword
        call getvr8(option, 'ORIG_INER', iocc=iFactorKeyword, nbval=0, nbret=nr)
        if (nr .ne. 0) then
            nbValeR = nbValeR2
            nbParaResu = nbParaResu2
            exit
        end if
    end do

! - Create output table
    call tbcrsd(tablOutZ, 'G')
    call tbajpa(tablOutZ, nbParaResu, tablParaName, tablParaType)
!
! - Mass, center of gravity and inertia of each row
    call createRows(mesh, option, 1, nbFactorKeyword, ASTER_TRUE, rows)
    AS_ALLOCATE(vr=vale, size=max(1, nbValeR*rows%nbRow))
    call pemica(chelem, rows, nbValeR, 0, vale)
!
    do iRow = 1, rows%nbRow
        vr => vale(nbValeR*(iRow-1)+1:nbValeR*iRow)
! ----- Inertia at point P given by user
        call getvr8(option, 'ORIG_INER', iocc=rows%iocc(iRow), nbval=3, vect=orig, nbret=nr)
        if (nr .ne. 0) then
            pg = vr(2:4)-orig
            vr(17:19) = orig
            vr(20) = vr(5)+vr(1)*(pg(2)*pg(2)+pg(3)*pg(3))
            vr(21) = vr(6)+vr(1)*(pg(1)*pg(1)+pg(3)*pg(3))
            vr(22) = vr(7)+vr(1)*(pg(1)*pg(1)+pg(2)*pg(2))
            vr(23) = vr(8)+vr(1)*pg(1)*pg(2)
            vr(24) = vr(9)+vr(1)*pg(1)*pg(3)
            vr(25) = vr(10)+vr(1)*pg(2)*pg(3)
        end if
        valk(1) = rows%name(iRow)
        valk(2) = rows%entity(iRow)
        call tbajli(tablOutZ, nbParaResu, tablParaName, [ibid], vr, [c16b], valk, 0)
    end do
    call deleteRows(rows)

! - MENAGE
    call detrsd('CHAM_ELEM', chelem)
    call detrsd('CHAMP_GD', chgeo2)
    AS_DEALLOCATE(vr=vale)
!
60  continue
!
    call jedema()
end subroutine

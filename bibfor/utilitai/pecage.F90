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

subroutine pecage(resu, modele, nbocc)
    use postElem_module, only: PostElemRows, createRows, deleteRows
    implicit none
#include "asterf_types.h"
#include "jeveux.h"
#include "asterc/r8vide.h"
#include "asterfort/calcul.h"
#include "asterfort/detrsd.h"
#include "asterfort/dismoi.h"
#include "asterfort/exlim3.h"
#include "asterfort/getvr8.h"
#include "asterfort/getvtx.h"
#include "asterfort/infniv.h"
#include "asterfort/jedema.h"
#include "asterfort/jemarq.h"
#include "asterfort/megeom.h"
#include "asterfort/pecag2.h"
#include "asterfort/pecag3.h"
#include "asterfort/pemica.h"
#include "asterfort/tbajli.h"
#include "asterfort/tbajpa.h"
#include "asterfort/tbcrsd.h"
#include "asterfort/utmess.h"
#include "asterfort/as_deallocate.h"
#include "asterfort/as_allocate.h"
!
    integer(kind=8) :: nbocc
    character(len=*) :: resu, modele
!     OPERATEUR   POST_ELEM
!     TRAITEMENT DU MOT CLE-FACTEUR "CARA_GEOM"
!     ------------------------------------------------------------------
!
    integer(kind=8) :: mxvale, nbparr, ibid, cellExtra
    integer(kind=8) :: ndim, ns1, ns2, nbparc
    integer(kind=8) :: np, ifm, niv
    parameter(mxvale=29, nbparr=48)
    real(kind=8) :: valpar(nbparr), r8b, xyp(2)
    character(len=3) :: symex, symey
    character(len=8) :: k8b, noma, lpain(15), lpaout(5)
    character(len=24) :: valk(3)
    character(len=16) :: option
    character(len=19) :: chelem
    character(len=24) :: lchin(15), lchout(1), ligrel
    character(len=24) :: chgeom
    complex(kind=8) :: c16b
    aster_logical :: nsymx, nsymy
    type(PostElemRows) :: rows
    integer(kind=8) :: iRow
    real(kind=8), pointer :: vale(:) => null()
!     ------------------------------------------------------------------
    character(len=16), parameter :: noparr(nbparr) = &
                                    (/'LIEU            ', 'ENTITE          ', 'A_M             ', &
                                      'CDG_Y_M         ', 'CDG_Z_M         ', 'IY_G_M          ', &
                                      'IZ_G_M          ', 'IYZ_G_M         ', 'Y_MAX           ', &
                                      'Z_MAX           ', 'Y_MIN           ', 'Z_MIN           ', &
                                      'R_MAX           ', 'A               ', 'CDG_Y           ', &
                                      'CDG_Z           ', 'IY_G            ', 'IZ_G            ', &
                                      'IYZ_G           ', 'IY              ', 'IZ              ', &
                                      'ALPHA           ', 'Y_P             ', 'Z_P             ', &
                                      'IY_P            ', 'IZ_P            ', 'IYZ_P           ', &
                                      'JX              ', 'AY              ', 'AZ              ', &
                                      'EY              ', 'EZ              ', 'PCTY            ', &
                                      'PCTZ            ', 'JG              ', 'KY              ', &
                                      'KZ              ', 'IYR2_G          ', 'IZR2_G          ', &
                                      'IYR2            ', 'IZR2            ', 'IYR2_P          ', &
                                      'IZR2_P          ', 'RY              ', 'RZ              ', &
                                      'NOM_OBJET       ', 'TYPE_OBJET      ', 'NOM_SD          '/)
    character(len=3), parameter :: typarr(nbparr) = &
                                   (/'K24', 'K8 ', 'R  ', 'R  ', 'R  ', 'R  ', 'R  ', &
                                     'R  ', 'R  ', 'R  ', 'R  ', 'R  ', 'R  ', 'R  ', &
                                     'R  ', 'R  ', 'R  ', 'R  ', 'R  ', 'R  ', 'R  ', &
                                     'R  ', 'R  ', 'R  ', 'R  ', 'R  ', 'R  ', 'R  ', &
                                     'R  ', 'R  ', 'R  ', 'R  ', 'R  ', 'R  ', 'R  ', &
                                     'R  ', 'R  ', 'R  ', 'R  ', 'R  ', 'R  ', 'R  ', &
                                     'R  ', 'R  ', 'R  ', 'K16', 'K16', 'K8 '/)
!     ------------------------------------------------------------------
!
    call jemarq()
    ibid = 0
    c16b = (0.d0, 0.d0)
    r8b = 0.d0
!
! --- RECUPERATION DU NIVEAU D'IMPRESSION
    call infniv(ifm, niv)
!
    option = 'CARA_GEOM'
!      CALL MECHAM ( OPTION, MODELE, NCHAR, LCHAR, CARA, NH,
!     &                              CHGEOM, CHCARA, CHHARM, IRET )
!      IF ( IRET .NE. 0 ) GOTO 9999
    call megeom(modele, chgeom)
    noma = chgeom(1:8)
    ndim = 3
    call dismoi('Z_CST', modele, 'MODELE', repk=k8b)
    if (k8b(1:3) .eq. 'OUI') ndim = 2
!
    call exlim3('CARA_GEOM', 'V', modele, ligrel, cellExtra)
!     --- CALCUL DE L'OPTION ---
    chelem = '&&PECAGE.CARA_GEOM'
    lpain(1) = 'PGEOMER'
    lchin(1) = chgeom
    lpaout(1) = 'PCARAGE'
    lchout(1) = chelem
!
    call calcul('S', option, ligrel, 1, lchin, &
                lpain, 1, lchout, lpaout, 'V', &
                'OUI')
!
    nsymx = .false.
    nsymy = .false.
    call getvtx('CARA_GEOM', 'SYME_X', iocc=1, scal=symex, nbret=ns1)
    call getvtx('CARA_GEOM', 'SYME_Y', iocc=1, scal=symey, nbret=ns2)
    if (symex .eq. 'OUI') nsymx = .true.
    if (symey .eq. 'OUI') nsymy = .true.
    call getvr8('CARA_GEOM', 'ORIG_INER', iocc=1, nbval=2, vect=xyp, &
                nbret=np)
!
!     --- CREATION DE LA TABLE ---
!
    if (ndim .eq. 2) then
        call tbcrsd(resu, 'G')
        call tbajpa(resu, nbparr, noparr, typarr)
    else
        call utmess('F', 'UTILITAI3_48')
    end if
    nbparc = nbparr-3
    valk(1) = noma
    valk(2) = 'MAILLAGE'
    valk(3) = noma
    call tbajli(resu, 3, noparr(nbparr-2:nbparr), [ibid], [r8b], &
                [c16b], valk, 0)
!
    call createRows(noma, option, 1, nbocc, ASTER_FALSE, rows)
    AS_ALLOCATE(vr=vale, size=max(1, mxvale*rows%nbRow))
    call pemica(chelem, rows, mxvale, 1, vale)
    do iRow = 1, rows%nbRow
        valpar(:) = r8vide()
        call pecag2(ndim, nsymx, nsymy, np, xyp, &
                    vale(mxvale*(iRow-1)+1:mxvale*iRow), valpar)
        call pecag3(ndim, nsymx, nsymy, noma, rows%entity(iRow), &
                    1, rows%name(iRow), valpar)
        valk(1) = rows%name(iRow)
        valk(2) = rows%entity(iRow)
        call tbajli(resu, nbparc, noparr, [ibid], valpar, &
                    [c16b], valk, 0)
    end do
    call deleteRows(rows)
!
    call detrsd('CHAM_ELEM', '&&PECAGE.CARA_GEOM')
    AS_DEALLOCATE(vr=vale)
!
    call jedema()
end subroutine

# coding=utf-8
# --------------------------------------------------------------------
# Copyright (C) 1991 - 2026 - EDF - www.code-aster.org
# This file is part of code_aster.
#
# code_aster is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# code_aster is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with code_aster.  If not, see <http://www.gnu.org/licenses/>.
# --------------------------------------------------------------------

"""
This module defines objects for the testing feature.
"""

import re
from glob import glob

from libaster import aster

from ..Messages import UTMESS
from ..Utilities import force_list

_trans = str.maketrans("e", "E")


def _fortran(srepr):
    """for fortran look"""
    return srepr.translate(_trans)


class TestResult:
    """This class provides the feature to print the testcase results.
    A singleton object is created to avoid to repeat some global tasks.
    """

    _isVerif = None

    @classmethod
    def isVerif(cls):
        """Tell if the testcase is a verification one"""
        if cls._isVerif is None:
            cls._isVerif = cls._checkVerif()
        return cls._isVerif

    @staticmethod
    def _printLine(text):
        aster.affiche("RESULTAT", text)

    @classmethod
    def write(cls, width, *args):
        """shortcut to print in the RESULTAT file"""
        fmtval = "%%-%ds" % width
        fmtcols = ["%-4s ", "%-16s", "%-16s", fmtval, fmtval, "%-16s", "%-16s"]
        assert len(args) <= 7, args
        fmt = " ".join(fmtcols[: len(args)])
        line = fmt % args
        cls._printLine(line)
        return line

    @classmethod
    def showResult(cls, type_ref, legend, label, skip, relative, tole, ref, val, compare=1.0):
        """Print a table for TEST_RESU

        type_ref : ANALYTIQUE, NON_REGRESSION, AUTRE_ASTER...
        legend : component name or XXXX
        label : boolean to print or not the labels
        skip : boolean to skip the test and print an empty line
        relative : boolean, True if for relative, False for absolute comparison
        tole : maximum error tolerated
        ref : reference value (integer, real or complex)
        val : computed value (same type as ref)
        compare : order of magnitude
        """
        lines = ["pass in showResult"]
        # compute
        diag = "SKIP"
        error = "-"
        if not skip:
            error = abs(1.0 * ref - val)
            tole = 1.0 * tole
            if relative:
                ok = error <= abs((tole * ref))
                tole = tole * 100.0
                if ref != 0.0:
                    error = error / abs(ref) * 100.0
                elif ok:
                    error = 0.0
                else:
                    error = 999.999999
            else:
                tole = abs(tole * compare)
                ok = error <= tole
            diag = " OK " if ok else "NOOK"
        else:
            UTMESS("I", "TEST0_12")
        # formatting
        sref = "%s" % ref
        sval = "%s" % val
        width = max([16, len(sref), len(sval)]) + 2
        serr = "%s" % error
        if len(serr) > 15:
            serr = "%13.6e" % error
        stol = "%s" % tole
        if relative:
            serr += "%"
            stol += "%"
        sref, sval, serr, stol = [_fortran(i) for i in [sref, sval, serr, stol]]
        if diag == "SKIP":
            legend = sref = sval = serr = stol = "-"
        # printing
        if compare != 1.0:
            lines.append(cls.write(width, " ", "ORDRE DE GRANDEUR :", compare))
        if label:
            lines.append(
                cls.write(
                    width, " ", "REFERENCE", "LEGENDE", "VALE_REFE", "VALE_CALC", "ERREUR", "TOLE"
                )
            )
        lines.append(cls.write(width, diag, type_ref, legend, sref, sval, serr, stol))
        return lines

    @staticmethod
    def _checkVerif():
        """Check if the current execution is for a verification testcase
        (and not a validation one)."""
        exports = glob("*.export")
        if not exports:
            # export file not found, return "verification" that is more strict!
            return True
        with open(exports[0], "r") as f:
            text = f.read()
        expr = re.compile("^P +testlist.*verification", re.M)
        isVerif = expr.search(text) is not None
        return isVerif


def testresu_print(type_ref, legend, label, skip, relative, tole, ref, val, compare=1.0):
    """Print a table for TEST_RESU

    type_ref : ANALYTIQUE, NON_REGRESSION, AUTRE_ASTER...
    legend : component name or XXXX
    label : boolean to print or not the labels
    skip : boolean to skip the test and print an empty line
    relative : boolean, True if for relative, False for absolute comparison
    tole : maximum error tolerated
    ref : reference value (integer, real or complex)
    val : computed value (same type as ref)
    compare : order of magnitude
    """
    lines = TestResult.showResult(type_ref, legend, label, skip, relative, tole, ref, val, compare)
    return lines


def check_vale_calc(command_name, keywords, factor_keywords=None):
    """Check the use of the VALE_CALC* keywords by the TEST_xxx commands:
    they are required for verification testcases and forbidden for validation
    testcases.

    The syntax checking can not do it because it depends on the testcase type.

    Arguments:
        command_name (str): Name of the command.
        keywords (dict): Keywords arguments of user's keywords.
        factor_keywords (list[str], optional): Factor keywords that contain
            the VALE_CALC* keywords. If not provided, the keywords are
            searched at the top level.
    """
    if not factor_keywords:
        occurrences = [(command_name, 1, keywords)]
    else:
        occurrences = []
        for factkw in factor_keywords:
            for iocc, occ in enumerate(force_list(keywords.get(factkw, [])), start=1):
                occurrences.append((f"{command_name} / {factkw}", iocc, occ))
    is_verif = TestResult.isVerif()
    for where, iocc, occ in occurrences:
        has_calc = any(
            key.startswith("VALE_CALC") and value is not None for key, value in occ.items()
        )
        if is_verif and not has_calc:
            UTMESS("F", "TEST0_22", valk=where, vali=iocc)
        if not is_verif and has_calc:
            UTMESS("F", "TEST0_23", valk=where, vali=iocc)
        if not has_calc:
            occ.pop("TOLE_MACHINE", None)


if __name__ == "__main__":
    testresu_print("NON_REGRESSION", "DX", True, False, False, 1.0e-6, 1.123e-6, 0.0, compare=275.0)
    testresu_print("AUTRE_ASTER", "DX", False, False, False, 1.0e-6, 1.123e-6, 0.0)
    print()

    testresu_print("NON_REGRESSION", "DX", True, True, False, 1.0e-6, 1.123e-6, 0.0)
    testresu_print(
        "NON_REGRESSION", "XXXXX", True, False, False, 1.0e-6, 1.123e-3, 0.0, compare=275.0
    )
    print()

    testresu_print("NON_REGRESSION", "XXXXX", True, False, True, 1.0e-6, 1.123e-2, 0.0)
    print()

    testresu_print("NON_REGRESSION", "XXXXX", True, False, True, 0.02, 456, 458)
    print()

    testresu_print("ANALYTIQUE", "DEPL_C", True, False, True, 1.0e-4, 1.0 + 1.0j, -0.5 + 0.99j)
    print()

# coding: utf-8

# Copyright (C) 1991 - 2026  EDF www.code-aster.org
#
# This file is part of Code_Aster.
#
# Code_Aster is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# Code_Aster is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with Code_Aster.  If not, see <http://www.gnu.org/licenses/>.


from ..Supervis import ExecuteCommand
from ..Supervis.TestResult import check_vale_calc


class TestResu(ExecuteCommand):
    """Command TEST_RESU"""

    command_name = "TEST_RESU"

    def adapt_syntax(self, keywords):
        """Check that VALE_CALC* is present for verification testcases
        and absent for validation testcases.

        Arguments:
            keywords (dict): Keywords arguments of user's keywords.
        """
        check_vale_calc(
            self.command_name,
            keywords,
            ("CHAM_NO", "CHAM_ELEM", "CARTE", "RESU", "GENE", "OBJET", "MAILLAGE"),
        )


TEST_RESU = TestResu.run

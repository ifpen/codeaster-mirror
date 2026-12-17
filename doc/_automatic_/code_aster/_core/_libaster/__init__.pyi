from __future__ import annotations
import collections.abc
import numpy
import numpy.typing
import os
import typing
from . import aster
from . import aster_core
from . import aster_fonctions
__all__: list[str] = ['AXIS_FLUIDE', 'AXIS_FLUI_ABSO', 'AXIS_FLUI_STRU', 'AXIS_FOURIER', 'AXIS_GRAD_INCO', 'AXIS_GRAD_VARI', 'AXIS_HH2D', 'AXIS_HH2MD', 'AXIS_HH2MS', 'AXIS_HH2S', 'AXIS_HHD', 'AXIS_HHM', 'AXIS_HHMD', 'AXIS_HHMS', 'AXIS_HHS', 'AXIS_HM', 'AXIS_HMD', 'AXIS_HMS', 'AXIS_INCO_UP', 'AXIS_INCO_UPG', 'AXIS_INCO_UPO', 'AXIS_INTERFACE', 'AXIS_INTERFACE_S', 'AXIS_JHMS', 'AXIS_JOINT', 'AXIS_SECH', 'AXIS_SECH_DIAG', 'AXIS_SI', 'AXIS_THH2D', 'AXIS_THH2MD', 'AXIS_THH2MS', 'AXIS_THH2S', 'AXIS_THHD', 'AXIS_THHMD', 'AXIS_THHMS', 'AXIS_THHS', 'AXIS_THM', 'AXIS_THMD', 'AXIS_THMS', 'AXIS_THVD', 'AXIS_THVS', 'Acoustic', 'AcousticDirichletBC', 'AcousticLoadComplex', 'AcousticModeResult', 'AllMeshEntities', 'AllMeshEntitiesType', 'Analytical', 'AssemblyMatrixDisplacementComplex', 'AssemblyMatrixDisplacementReal', 'AssemblyMatrixEliminatedReal', 'AssemblyMatrixPressureComplex', 'AssemblyMatrixPressureReal', 'AssemblyMatrixTemperatureComplex', 'AssemblyMatrixTemperatureReal', 'AsterError', 'AsterToMedWriter', 'Axisymmetrical', 'BARRE', 'BARRE_2D_NL', 'BARRE_3D_NL', 'BaseAssemblyMatrix', 'BaseDOFNumbering', 'BaseElementaryMatrix', 'BaseElementaryVector', 'BaseFunction', 'BaseMesh', 'BehaviourDefinition', 'BehaviourProperty', 'Bilateral', 'BrutForce', 'BucklingModeResult', 'CABLE', 'CABLE_GAINE', 'CABLE_POULIE', 'COQUE_3D', 'COQUE_AXIS', 'COQUE_SOLIDE', 'C_PLAN_SI', 'CellType', 'Centralized', 'Classic', 'CodedMaterial', 'CombinedFourierResult', 'CommGraph', 'ConcreteDrying', 'ConcreteHydration', 'ConnectionMesh', 'ConstantFieldOnCellsChar16', 'ConstantFieldOnCellsLong', 'ConstantFieldOnCellsReal', 'ConstantFieldValuesReal', 'Contact', 'ContactAlgo', 'ContactComputation', 'ContactError', 'ContactNew', 'ContactPairing', 'ContactParameter', 'ContactType', 'ContactVariant', 'ContactZone', 'ConvergenceError', 'CoordinatesSpace', 'Corrosion', 'Coulomb', 'CouplingMethod', 'CouplingPairing', 'CouplingPairingData', 'CouplingZonePairing', 'Crack', 'CrackShape', 'CraigBampton', 'CyclicSymmetryMode', 'DIL_3D', 'DIS_T', 'DIS_TR', 'DIS_TR_2D', 'DIS_T_2D', 'DKT', 'DKTG', 'DOFNumbering', 'DST', 'D_PLAN_2DG', 'D_PLAN_ABSO', 'D_PLAN_ABSO_HM', 'D_PLAN_DIL', 'D_PLAN_GRAD_HHO', 'D_PLAN_GRAD_INCO', 'D_PLAN_GRAD_SIGM', 'D_PLAN_GRAD_VARI', 'D_PLAN_HH2D', 'D_PLAN_HH2MD', 'D_PLAN_HH2MS', 'D_PLAN_HH2MS_DIL', 'D_PLAN_HH2M_SI', 'D_PLAN_HH2S', 'D_PLAN_HH2SUDA', 'D_PLAN_HHD', 'D_PLAN_HHM', 'D_PLAN_HHMD', 'D_PLAN_HHMS', 'D_PLAN_HHO', 'D_PLAN_HHS', 'D_PLAN_HM', 'D_PLAN_HMD', 'D_PLAN_HMS', 'D_PLAN_HMS_DIL', 'D_PLAN_HM_SI', 'D_PLAN_HM_SI_DIL', 'D_PLAN_HS', 'D_PLAN_INCO_UP', 'D_PLAN_INCO_UPG', 'D_PLAN_INCO_UPO', 'D_PLAN_MIX_STA', 'D_PLAN_SI', 'D_PLAN_THH2D', 'D_PLAN_THH2MD', 'D_PLAN_THH2MS', 'D_PLAN_THH2S', 'D_PLAN_THHD', 'D_PLAN_THHMD', 'D_PLAN_THHMS', 'D_PLAN_THHS', 'D_PLAN_THM', 'D_PLAN_THMD', 'D_PLAN_THMS', 'D_PLAN_THMS_DIL', 'D_PLAN_THVD', 'D_PLAN_THVS', 'DataField', 'DataStructure', 'Dil', 'DilInco', 'DirichletBC', 'DiscreteComputation', 'DisplacementReal', 'DistributedHeatFluxReal', 'DistributedHydraulicFluxReal', 'DistributedPressure', 'DistributedPressureReal', 'Drx', 'Dry', 'DryingResult', 'Drz', 'Dx', 'Dy', 'DynamicMacroElement', 'Dz', 'ElasticFourierResult', 'ElasticResult', 'Elembased', 'ElementaryCharacteristics', 'ElementaryMatrixDisplacementComplex', 'ElementaryMatrixDisplacementReal', 'ElementaryMatrixPressureComplex', 'ElementaryMatrixTemperatureReal', 'ElementaryTermComplex', 'ElementaryTermReal', 'ElementaryVectorComplex', 'ElementaryVectorDisplacementReal', 'ElementaryVectorPressureComplex', 'ElementaryVectorReal', 'ElementaryVectorTemperatureReal', 'EmpiricalModeResult', 'Empty', 'EntityType', 'EquationNumbering', 'EvolutionParameter', 'ExternalStateVariable', 'ExternalStateVariablesResult', 'ExternalVariableTraits', 'F1', 'F2', 'F3', 'FAISCEAU_3D', 'FALSE', 'FLUIDE_2D', 'FLUIDE_3D', 'FLUI_ABSO_2D', 'FLUI_ABSO_3D', 'FLUI_PESA_2D', 'FLUI_STRU', 'FLUI_STRU_2D', 'Fast', 'FiberGeometry', 'FieldCharacteristics', 'FieldOnCellsChar8', 'FieldOnCellsComplex', 'FieldOnCellsLong', 'FieldOnCellsReal', 'FieldOnNodesChar8', 'FieldOnNodesComplex', 'FieldOnNodesLong', 'FieldOnNodesReal', 'FiniteElementDescriptor', 'FluidStructureInteraction', 'FluidStructureModalBasis', 'Flun', 'FlunHydr1', 'FlunHydr2', 'ForceOnBeam', 'ForceOnEdge', 'ForceOnEdgeReal', 'ForceOnFace', 'ForceOnFaceReal', 'ForceOnShell', 'ForceReal', 'Formula', 'Formulation', 'FrictionAlgo', 'FrictionNew', 'FrictionParameter', 'FrictionType', 'FullHarmonicAcousticResult', 'FullHarmonicResult', 'FullResult', 'FullTransientResult', 'Function', 'Function2D', 'FunctionComplex', 'Fx', 'Fy', 'Fz', 'GRAD_HHO_3D', 'GRAD_INCO_3D', 'GRAD_VARI_3D', 'GRILLE_EXCENTRE', 'GRILLE_MEMBRANE', 'GcpcSolver', 'GeneralizedAssemblyMatrix', 'GeneralizedAssemblyMatrixComplex', 'GeneralizedAssemblyMatrixReal', 'GeneralizedAssemblyVector', 'GeneralizedAssemblyVectorComplex', 'GeneralizedAssemblyVectorReal', 'GeneralizedDOFNumbering', 'GeneralizedLoad', 'GeneralizedModeResult', 'GeneralizedModel', 'GeneralizedResultComplex', 'GeneralizedResultReal', 'GenericFunction', 'GenericModalBasis', 'Geometry', 'Global', 'Glossary', 'GraphPartitioner', 'Grid', 'GroupOfCells', 'GroupOfCellsType', 'GroupOfNodesType', 'HH2D_3D', 'HH2MD_3D', 'HH2MS_3D', 'HH2MS_DIL_3D', 'HH2M_SI_3D', 'HH2SUDA_3D', 'HH2S_3D', 'HHD_3D', 'HHMD_3D', 'HHMS_3D', 'HHM_3D', 'HHO', 'HHO_3D', 'HHS_3D', 'HMD_3D', 'HMS_3D', 'HMS_DIL_3D', 'HM_3D', 'HM_SI_3D', 'HM_SI_DIL_3D', 'HS_3D', 'HarmoGeneralizedResult', 'HarmonicCraigBampton', 'HeatFluxReal', 'HydraulicFluxReal', 'INCO_UPG_3D', 'INCO_UPO_3D', 'INCO_UP_3D', 'INTERFACE_3D', 'INTERFACE_S_3D', 'Impe', 'ImpedanceReal', 'ImposedDisplacementReal', 'ImposedDoF', 'ImposedPressureReal', 'IncompleteMesh', 'InitialState', 'IntegrationError', 'IntegrationType', 'InterfaceType', 'InternalForce', 'InternalForceReal', 'Interpenetrated', 'InterspectralMatrix', 'Irradiation', 'IrreversibleStrain', 'JOINT_3D', 'JOINT_HYME_3D', 'JacobianType', 'Lagrangian', 'LdltSolver', 'Legacy', 'Linear', 'LinearSolver', 'LineicForce', 'LineicForceReal', 'ListOfFloats', 'ListOfIntegers', 'ListOfLoads', 'LoadResult', 'Loads', 'LocalBeamForceReal', 'LocalForceOnBeamReal', 'LocalForceOnShellReal', 'LocalShellForceReal', 'MEMBRANE', 'MGISBehaviour', 'MIX_STA_3D', 'MacNeal', 'Material', 'MaterialField', 'MatrixStorage', 'MechanicalDirichletBC', 'MechanicalLoadComplex', 'MechanicalLoadDescriptionReal', 'MechanicalLoadFunction', 'MechanicalLoadReal', 'Mechanics', 'MedCreate', 'MedFamily', 'MedField', 'MedFileAccessType', 'MedFileReader', 'MedMesh', 'MedReadOnly', 'MedReadWrite', 'MedToAsterReader', 'MedVector', 'Mesh', 'MeshBalancer', 'MeshConnectionGraph', 'MeshCoordinatesField', 'MeshEntity', 'MeshPairing', 'MeshesMapping', 'Metis', 'Mf1', 'Mf2', 'Mfy', 'Mfz', 'MiddleTemp', 'ModeResult', 'ModeResultComplex', 'Model', 'ModelSplitingMethod', 'Modelings', 'MorseStorage', 'Mortar', 'Mt', 'MultFrontSolver', 'MultipleElasticResult', 'MumpsSolver', 'Mx', 'My', 'Mz', 'N', 'NONE', 'Neutral1', 'Neutral2', 'Neutral3', 'Nitsche', 'No', 'NoFormulation', 'NoType', 'NodalForce', 'NodalForceReal', 'NodalStructuralForceReal', 'Node', 'NodeType', 'NonLinearResult', 'NormalSpeedOnFace', 'NormalSpeedOnFaceReal', 'NormalSpeedReal', 'NumberOfExternVarTypes', 'ObjectBalancer', 'PLAN_INTERFACE', 'PLAN_INTERFACE_S', 'PLAN_JHMS', 'PLAN_JOINT', 'PLAN_JOINT_HYME', 'PLAQ_MITC', 'POU_D_E', 'POU_D_EM', 'POU_D_SQUE', 'POU_D_T', 'POU_D_TG', 'POU_D_TGM', 'POU_D_T_GD', 'POU_FLUI_STRU', 'PairingAlgo', 'PairingMethod', 'PairingParameter', 'ParMetisPartitioner', 'ParallelContactFEDescriptor', 'ParallelContactNew', 'ParallelContactPairing', 'ParallelDOFNumbering', 'ParallelEquationNumbering', 'ParallelFiniteElementDescriptor', 'ParallelFrictionNew', 'ParallelMechanicalLoadFunction', 'ParallelMechanicalLoadReal', 'ParallelMesh', 'ParallelThermalLoadFunction', 'ParallelThermalLoadReal', 'PartOfMaterialField', 'Penalization', 'Perturbation', 'PetscSolver', 'PhysicalProblem', 'PhysicalQuantityComponent', 'PhysicalQuantityManager', 'PhysicalSolutionRestitutor', 'Physics', 'Planar', 'PlanarBar', 'PlaneStrain', 'PlaneStress', 'PostProcessing', 'Pres', 'PressureOnPipe', 'PressureOnPipeReal', 'PressureOnShellReal', 'PressureReal', 'PrestressingCable', 'PtScotchPartitioner', 'PythonBool', 'Q4G', 'Q4GG', 'Quadratic', 'Result', 'ResultManager', 'ResultNaming', 'RitzBasis', 'Robust', 'SECH_3D', 'SECH_3D_DIAG', 'SI_3D', 'Scotch', 'Segbased', 'SimpleFieldOnCellsComplex', 'SimpleFieldOnCellsReal', 'SimpleFieldOnNodesComplex', 'SimpleFieldOnNodesReal', 'Skeleton', 'Slave', 'SolverError', 'Sta', 'StaInco', 'StandardModalBasis', 'StaticMacroElement', 'SteelPhases', 'SteelTemperPhases', 'Stick', 'StructuralForceOnBeamReal', 'StructuralForceOnEdgeReal', 'StructuralForceOnShellReal', 'StructuralForceReal', 'StructureInterface', 'SubDomain', 'SuperMesh', 'Symetric', 'SyntaxSaver', 'THH2D_3D', 'THH2MD_3D', 'THH2MS_3D', 'THH2S_3D', 'THHD_3D', 'THHMD_3D', 'THHMS_3D', 'THHM_3D', 'THHS_3D', 'THMD_3D', 'THMFlux', 'THMS_3D', 'THMS_DIL_3D', 'THM_3D', 'THVD_3D', 'THVS_3D', 'TRUE', 'TUYAU_3M', 'TUYAU_6M', 'Table', 'TableContainer', 'TableOfFunctions', 'Temp', 'Temperature', 'Thermal', 'ThermalDirichletBC', 'ThermalFourierResult', 'ThermalLoadDescriptionReal', 'ThermalLoadFunction', 'ThermalLoadReal', 'ThermalResult', 'TimeLimitError', 'TimesList', 'TotalFluidPressure', 'TransientGeneralizedResult', 'TransientResult', 'Tresca', 'Tridimensional', 'TridimensionalAbsorbingBoundary', 'TurbulentSpectrum', 'UP', 'UPPhi', 'UPsi', 'Undefined', 'Unilateral', 'Unknown', 'Unset', 'Vnor', 'VolumetricStrain', 'Vy', 'Vz', 'WavePressureOnFace', 'WavePressureOnFaceReal', 'Without', 'XfemCrack', 'Yes', 'ZircaloyPhases', 'affich', 'applyBalancingStrategy', 'applyFactorOnSubBlocks', 'asmpi_free', 'asmpi_get', 'asmpi_info', 'asmpi_set', 'asmpi_split', 'assemblyMatrixToPetsc', 'aster', 'aster_core', 'aster_fonctions', 'call_oper', 'call_oper_init', 'cmd_ctxt_enter', 'cmd_ctxt_exit', 'createEnthalpy', 'debugJeveuxContent', 'debugJeveuxExists', 'deleteCachedObjects', 'deleteTemporaryObjects', 'externVarEnumInt', 'fe_invalid', 'getAsterToMedConnectivity', 'getAsterToMedTypes', 'getCellTypeName', 'getGlossary', 'getMedToAsterConnectivity', 'getMedToAsterTypes', 'getModelings', 'getNamedVariablesField', 'getQuadratureDict', 'getSubPointsCoordinates', 'jeveux_delete', 'jeveux_finalize', 'jeveux_init', 'jeveux_status', 'matfpe', 'onFatalError', 'petscFinalize', 'petscInitialize', 'projectionAlongDirection', 'raiseAsterError', 'redistributePetscMat', 'resetFortranLoggingLevel', 'reset_tpmax', 'setFortranLoggingLevel', 'use_count', 'write']
class AsterError(Exception):
    pass
class ConvergenceError(AsterError):
    pass
class IntegrationError(AsterError):
    pass
class SolverError(AsterError):
    pass
class ContactError(AsterError):
    pass
class TimeLimitError(AsterError):
    pass
class PythonBool:
    """
    Enumeration that represents an extended boolean.
        
    """
    FALSE: typing.ClassVar[PythonBool]
    NONE: typing.ClassVar[PythonBool]
    TRUE: typing.ClassVar[PythonBool]
    __members__: typing.ClassVar[dict[str, PythonBool]]
    @typing.overload
    def __eq__(self, other: PythonBool) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.SupportsInt | typing.SupportsIndex) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: PythonBool) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.SupportsInt | typing.SupportsIndex) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class DataStructure:
    _ptr_cache: typing.Any
    _ptr_sdj: typing.Any
    def addDependency(self, ds: DataStructure) -> None:
        """
        Add a dependency to a *DataStructure*.
        
        Arguments:
            ds (*DataStructure*): Parent *DataStructure* to depend on.
        """
    def build(self) -> bool:
        """
        Update the *DataStructure* attributes from the *Jeveux* objects.
        *Only use internally after calling fortran subroutines*.
        
        Returns:
            bool: *True* if all went ok, *False* otherwise.
        """
    def debugPrint(self, unit: typing.SupportsInt | typing.SupportsIndex = 6, synchro: bool = True) -> None:
        """
        Print the raw content of a *DataStructure* on the selected file.
        
        Args:
            unit (int): File number (default: 6, means stdout).
            synchro (bool): To synchronize prints between processors (default: True).
        """
    def getDependencies(self) -> list[DataStructure]:
        """
        Return the explicit dependencies.
        
        Returns:
            list[*DataStructure*]: List of parents (dependencies) *DataStructure*.
        """
    def getName(self) -> str:
        """
        Return the internal (*Jeveux*) name of the *DataStructure*.
        
        Returns:
            str: Internal/*Jeveux* name.
        """
    def getTitle(self) -> str:
        """
        Return the tile of the *DataStructure* .
        
        Returns:
            str: Title of the *DataStructure*.
        """
    def getType(self) -> str:
        """
        Return the name of the *DataStructure* type.
        
        Returns:
            str: Name of the *DataStructure* type.
        """
    def id(self) -> int:
        """
        Return the identity of the object.
        
        Returns:
            int: Identifier (address as int).
        """
    def removeDependency(self, ds: DataStructure) -> None:
        """
        Remove a dependency to a *DataStructure*.
        
        Arguments:
            ds (*DataStructure*): Parent *DataStructure* to be removed from
                dependencies.
        """
    def resetDependencies(self) -> None:
        """
        Clear the list of explicit dependencies.
        """
    def setTitle(self, title: str) -> None:
        """
        Set the tile of the *DataStructure* .
        
        Arguments:
            title [str]: Title of the *DataStructure*.
        """
    @property
    def userName(self) -> str:
        """
        str: Name of the user variable that holds this object.
        """
    @userName.setter
    def userName(self, arg1: str) -> None:
        ...
class PhysicalQuantityManager:
    @staticmethod
    def getAllPhysicalQuantityNames() -> list[str]:
        ...
    @staticmethod
    def getComponentNames(arg0: typing.SupportsInt | typing.SupportsIndex) -> list[str]:
        ...
    @staticmethod
    def getNumberOfEncodedInteger(arg0: typing.SupportsInt | typing.SupportsIndex) -> int:
        ...
    @staticmethod
    @typing.overload
    def getPhysicalQuantityId(arg0: str) -> int:
        ...
    @staticmethod
    @typing.overload
    def getPhysicalQuantityId(arg0: str, arg1: str) -> int:
        ...
    @staticmethod
    @typing.overload
    def getPhysicalQuantityName(arg0: typing.SupportsInt | typing.SupportsIndex) -> str:
        ...
    @staticmethod
    @typing.overload
    def getPhysicalQuantityName(arg0: str, arg1: str) -> str:
        ...
    @staticmethod
    def hasQuantityOfName(arg0: str) -> bool:
        ...
class Node:
    def __getitem__(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> float:
        ...
    def __getstate__(self) -> tuple:
        ...
    def __setitem__(self, arg0: typing.SupportsInt | typing.SupportsIndex, arg1: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def getId(self) -> int:
        """
        Return the Id of the node.
        
        Returns:
            int: local id of the node.
        """
    def getValues(self) -> typing.Annotated[list[float], "FixedSize(3)"]:
        """
        Return coordinates as (x,y,z.)
        
        Returns:
            list[float]: (x,y,z).
        """
    def x(self) -> float:
        """
        Return coordinate x.
        
        Returns:
            float: x.
        """
    def y(self) -> float:
        """
        Return coordinate y.
        
        Returns:
            float: y.
        """
    def z(self) -> float:
        """
        Return coordinate z.
        
        Returns:
            float: z.
        """
class EntityType:
    """
    Enumeration for entity type.
        
    """
    AllMeshEntitiesType: typing.ClassVar[EntityType]
    CellType: typing.ClassVar[EntityType]
    GroupOfCellsType: typing.ClassVar[EntityType]
    GroupOfNodesType: typing.ClassVar[EntityType]
    NoType: typing.ClassVar[EntityType]
    NodeType: typing.ClassVar[EntityType]
    __members__: typing.ClassVar[dict[str, EntityType]]
    @typing.overload
    def __eq__(self, other: EntityType) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.SupportsInt | typing.SupportsIndex) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: EntityType) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.SupportsInt | typing.SupportsIndex) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class MeshEntity:
    def __getstate__(self) -> tuple:
        ...
    def __init__(self, arg0: str, arg1: EntityType) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def getNames(self) -> list[str]:
        ...
    def getType(self) -> EntityType:
        ...
class AllMeshEntities(MeshEntity):
    pass
class BaseMesh(DataStructure):
    def _addGroupsOfCells(self, names: collections.abc.Sequence[str], groupsOfCells: collections.abc.Sequence[collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]]) -> None:
        """
        Add groups of cells (*for internal use only*).
        
        Arguments:
            name (str): Groups names.
            groupsOfCells (list[list[int]]): List of cells indexes for each group.
        """
    def _addGroupsOfNodes(self, names: collections.abc.Sequence[str], groupsOfNodes: collections.abc.Sequence[collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]]) -> None:
        """
        Add groups of nodes (*for internal use only*).
        
        Arguments:
            names (str): Groups names.
            groupsOfNodes (list[list[int]]): List of nodes indexes for each group.
        """
    def _endDefinition(self) -> None:
        """
        Terminate the mesh creation (*for internal use only*).
        """
    def build(self) -> bool:
        """
        Build list of Tables based on the mesh
        
        Returns:
            bool: true if building is ok
        """
    def check(self, tolerance: typing.SupportsFloat | typing.SupportsIndex) -> None:
        """
        Check some properties of the mesh.
        
        Arguments:
            tolerance (float): Tolerance used to detect flat cells.
        """
    def getCellType(self, index: typing.SupportsInt | typing.SupportsIndex) -> int:
        """
        Return the type of the given cell
        
        Arguments:
            index (int) : index of the cell (0-based)
        
        Returns:
            int : the cell type
        """
    def getCellTypeName(self, index: typing.SupportsInt | typing.SupportsIndex) -> str:
        """
        Return the type name of the given cell
        
        Arguments:
            index (int) : index of the cell (0-based)
        
        Returns:
            str : name of the cell type (stripped)
        """
    def getCellsType(self) -> JeveuxVector:
        """
        Return the Aster type of each cell.
        
        Returns:
            list[int]: List of Aster types.
        """
    def getConnectivity(self) -> list[list[int]]:
        """
        Return the connectivity of the mesh as Python lists.
        
        Returns:
            list[list[int]]: List of, for each cell, a list of the nodes indexes.
        """
    def getCoordinates(self) -> MeshCoordinatesField:
        """
        Return the coordinates of the mesh.
        
        Returns:
            MeshCoordinatesField: Field of the coordinates.
        """
    def getDimension(self) -> int:
        """
        Return the dimension of the mesh.
        
        Returns:
            int: 2 or 3
        """
    def getLocalToGlobalCellIds(self) -> JeveuxVector:
        """
        Returns local to global IDs mapping for cells
        
        Returns:
            list[int]: local to global IDs mapping.
        """
    def getLocalToGlobalNodeIds(self) -> JeveuxVector:
        """
        Returns local to global node Ids mapping
        
        Returns:
            list[int]: local to global IDs mapping.
        """
    def getMedCellsTypes(self) -> JeveuxVector:
        """
        Return the Med type of each cell.
        
        Returns:
            list[int]: List of Med types.
        """
    def getMedConnectivity(self) -> list[list[int]]:
        """
        Return the connectivity of the mesh as Python lists following the Med IDs.
        
        Returns:
            list[list[int]]: List of, for each cell, a list of the nodes indexes.
        """
    def getMinMaxEdgeSizes(self, arg0: str) -> tuple[float, float]:
        """
        Get minimum and maximum length of edges in group of cells
        
        Returns:
            tuple(real): values of min and max edges
        """
    def getNumberOfCells(self) -> int:
        """
        Return the number of cells of the mesh.
        
        Returns:
            int: Number of cells.
        """
    def getNumberOfNodes(self) -> int:
        """
        Return the number of nodes of the mesh.
        
        Returns:
            int: Number of nodes.
        """
    def getOriginalToRestrictedCellsIds(self) -> dict[int, int]:
        """
        If the mesh is created as restriction of an initial mesh,
        It returns a dict between the cell id of the initial mesh and the current cell id.
        
        Returns:
            dict[int]: a dict between the cell id of the initial mesh and the current cell id.
        """
    def getOriginalToRestrictedNodesIds(self) -> dict[int, int]:
        """
        If the mesh is created as a restriction of an initial mesh,
        It returns a dict betweenn the node id of the initial mesh and the current node id.
        
        Returns:
            dict[int]: a dict betweenn the node id of the initial mesh and the current node id.
        """
    def getRestrictedToOriginalCellsIds(self) -> list[int]:
        """
        If the mesh is created as restriction of an initial mesh,
        It returns for each cells, the cell id of the initial mesh.
        
        Returns:
            list[int]: for each cells, the cell id of the initial mesh.
        """
    def getRestrictedToOriginalNodesIds(self) -> list[int]:
        """
        If the mesh is created as a restriction of an initial mesh,
        It returns for each nodes, the node id of the initial mesh.
        
        Returns:
            list[int]: for each nodes, the node id of the initial mesh.
        """
    def getTable(self, identifier: str) -> Table:
        """
        Extract a Table from the datastructure.
        
        Arguments:
            identifier (str): Table identifier.
        
        Returns:
            Table: Table stored with the given identifier.
        """
    def hasCellsOfType(self, type: str) -> bool:
        """
        Return True if mesh contains at least one cell of given type
        
        Arguments:
            type (str) : cell type
        
        Returns:
            bool : *True* if mesh contains at least one cell of given type, else *False*
        """
    def isConnection(self) -> bool:
        """
        Function to know if a mesh is a ConnectionMesh
        """
    def isIncomplete(self) -> bool:
        """
        Tell if the mesh is complete on parallel instances.
        
        Returns:
            bool: *False* for a centralized or parallel mesh, *True* for an incomplete mesh.
        """
    def isParallel(self) -> bool:
        """
        Tell if the mesh is distributed on parallel instances.
        
        Returns:
            bool: *False* for a centralized mesh, *True* for a parallel mesh.
        """
    def printMedFile(self, fileName: os.PathLike | str | bytes, local: bool = True, version: typing.Annotated[collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], "FixedSize(3)"] = [0, 0, 0], mode: str = 'a') -> bool:
        """
        Print the mesh in the MED format
        
        Arguments:
            filename (Path|str): Name of the file
            local (bool=True) : print local values only (relevant for a ParallelMesh only)
            version (list): list of size 3 ([major, minor, release])
            mode (str): 'a' or 'w' ('w' to overwrite file)
        
        Returns:
            Bool: True if of
        """
    def show(self, verbosity: typing.SupportsInt | typing.SupportsIndex = 1) -> None:
        """
        Show mesh informations.
        
        Arguments:
            verbosity (int): Verbosity level (default: 1)
        """
    def updateInternalState(self) -> bool:
        """
        Update the internal state of the datastructure.
        
        Returns:
            bool: *True* in case of success, *False* otherwise.
        """
class Mesh(BaseMesh):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def _getNodes(self, group_name: collections.abc.Sequence[str] = [], localNumbering: bool = False, same_rank: typing.SupportsInt | typing.SupportsIndex = ...) -> list[int]:
        """
        Return the list of the indexes of the nodes that belong to groups of nodes.
        * For internal use only *
        
        Arguments:
            group_name (list[str]): Name of groups (default: "").
            localNumbering (bool): not used (for compatibilty with ParallelMesh)
            same_rank (bool): not used (for compatibilty with ParallelMesh)
        
        Returns:
            list[int]: Indexes of the nodes of groups.
        """
    def _getNodesFromCells(self, group_name: collections.abc.Sequence[str], localNumbering: bool = False, same_rank: typing.SupportsInt | typing.SupportsIndex = ...) -> list[int]:
        """
        Returns the nodes indexes of a group of cells.
        For developpers only.
        
        Arguments:
            group_name (str): name of the group of cells.
            localNumbering (bool): not used (for compatibilty with ParallelMesh)
            same_rank (bool): not used (for compatibilty with ParallelMesh)
        
        Returns:
            list[int]: indexes of the nodes.
        """
    def addCellLabels(self, cell_labels: collections.abc.Sequence[str]) -> None:
        """
              Add cell labels.
        
              Arguments:
                  cell_labels (list) : Cell labels.
        """
    def addNodeLabels(self, node_labels: collections.abc.Sequence[str]) -> None:
        """
              Add node labels.
        
              Arguments:
                  node_labels (list) : Node labels.
        """
    def convertToBiQuadratic(self, info: typing.SupportsInt | typing.SupportsIndex = 1) -> Mesh:
        """
        Convert the mesh to a bi-quadratic one.
        For cells that have no bi-quadratic version, the quadratic version is used.
        
        Arguments:
            info (int) : verbosity mode (1 or 2). Default 1.
        
        Returns:
            Mesh: the bi-quadratic mesh.
        """
    def convertToCubic(self, info: typing.SupportsInt | typing.SupportsIndex = 1) -> Mesh:
        """
        Convert the mesh to a cubic one.
        
        Arguments:
            info (int) : verbosity mode (1 or 2). Default 1.
        
        Returns:
            Mesh: the cubic mesh.
        """
    def convertToLinear(self, info: typing.SupportsInt | typing.SupportsIndex = 1) -> Mesh:
        """
        Convert the mesh to a linear one.
        
        Arguments:
            info (int) : verbosity mode (1 or 2). Default 1.
        
        Returns:
            Mesh: the linearized mesh.
        """
    def convertToQuadratic(self, info: typing.SupportsInt | typing.SupportsIndex = 1) -> Mesh:
        """
        Convert the mesh to a quadratic one.
        
        Arguments:
            info (int) : verbosity mode (1 or 2). Default 1.
        
        Returns:
            Mesh: the quadratic mesh.
        """
    def fix(self, remove_orphan: bool = True, positive_measure: bool = True, outward_normal: bool = True, double_nodes: bool = True, double_cells: bool = True, tole: typing.SupportsFloat | typing.SupportsIndex = 1e-07, info: typing.SupportsInt | typing.SupportsIndex = 1) -> Mesh:
        """
        Fix potential problems.
        
        Arguments:
            remove_orphan (bool) : remove orphelan nodes.
            positive_measure (bool) : reorder nodes to have a positive measure of cells.
            outward_normal (bool) : reorder nodes to have an outward normal for boundary faces.
            double_nodes (bool) : merge double nodes with almost same coordinates.
            double_cells (bool) : merge double cells with same nodes.
            tole (float) : tolerance for double nodes
            info (int) : verbosity mode (0 or 1 or 2).
        
        Returns:
            Mesh: fixed mesh
        """
    @typing.overload
    def getCells(self, group_name: str) -> list[int]:
        """
        Return the list of the indexes of the cells that belong to a group of cells.
        
        Arguments:
            group_name (str): Name of the local group.
        
        Returns:
            list[int]: Indexes of the cells of the local group.
        """
    @typing.overload
    def getCells(self, groups_name: collections.abc.Sequence[str] = []) -> list[int]:
        """
        Return the list of the indexes of the cells that belong to the groups of cells.
        
        Arguments:
            groups_name (str): Name of the local groups.
        
        Returns:
            list[int]: Indexes of the cells of the local groups.
        """
    def getGroupsOfCells(self, local: bool = False) -> list[str]:
        """
        Return the list of the existing groups of cells.
        
        Returns:
            list[str]: List of groups names (stripped).
        """
    def getGroupsOfNodes(self, local: bool = False) -> list[str]:
        """
        Return the list of the existing groups of nodes.
        
        Arguments:
            local (bool): not used (for compatibilty with ParallelMesh)
        
        Returns:
            list[str]: List of groups names (stripped).
        """
    def getInnerNodes(self) -> list[int]:
        """
        Return the list of the indexes of the nodes in the mesh
        
        Returns:
            list[int]: Indexes of the nodes.
        """
    def getOctreeMesh(self, nb_max_pt: typing.SupportsInt | typing.SupportsIndex = 1, nb_max_level: typing.SupportsInt | typing.SupportsIndex = 20) -> Mesh:
        """
        Get the octree mesh.
        
        Arguments:
            nb_max_pt (int) : maximum number of points for the last level.
            nb_max_level (int) : maximum number of level.
        
        Returns:
            Mesh: octree mesh.
        """
    def hasGroupOfCells(self, group_name: str, local: bool = False) -> bool:
        """
        The group exists in the mesh
        
        Arguments:
            group_name (str): Name of the group.
            local (bool): not used (for compatibilty with ParallelMesh)
        
        Returns:
            bool: *True* if exists, *False* otherwise.
        """
    def hasGroupOfNodes(self, group_name: str, local: bool = False) -> bool:
        """
        The group exists in the mesh
        
        Arguments:
            group_name (str): Name of the group.
            local (bool): not used (for compatibilty with ParallelMesh)
        
        Returns:
            bool: *True* if exists, *False* otherwise.
        """
    def isQuadratic(self, local: bool = False) -> bool:
        """
        Tells if the mesh contains quadratic cells.
        
        Arguments:
            local (bool): not used (for compatibilty with ParallelMesh)
        
        Returns:
            bool: *True* if the mesh contains quadratic cells, *False* otherwise.
        """
    def printMedFile(self, fileName: os.PathLike | str | bytes, local: bool = True, version: typing.Annotated[collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], "FixedSize(3)"] = [0, 0, 0], mode: str = 'a') -> bool:
        """
        Print the mesh in the MED format
        
        Arguments:
            filename (Path|str): Name of the file
            local (bool=True) : print local values only (relevant for a ParallelMesh only)
            version (list): list of size 3 ([major, minor, release])
            mode (str): 'a' or 'w' ('w' to overwrite file)
        
        Returns:
            Bool: True if of
        """
    def readAsterFile(self, filename: os.PathLike | str | bytes) -> bool:
        """
        Read a mesh file from ASTER format.
        
        Arguments:
            filename (Path|str): Path to the file to be read.
        
        Returns:
            bool: *True* if succeeds, *False* otherwise.
        """
    def readGibiFile(self, filename: os.PathLike | str | bytes) -> bool:
        """
        Read a mesh file from GIBI format.
        
        Arguments:
            filename (Path|str): Path to the file to be read.
        
        Returns:
            bool: *True* if succeeds, *False* otherwise.
        """
    def readGmshFile(self, filename: os.PathLike | str | bytes) -> bool:
        """
        Read a mesh file from GMSH format.
        
        Arguments:
            filename (Path|str): Path to the file to be read.
        
        Returns:
            bool: *True* if succeeds, *False* otherwise.
        """
    def setGroupOfCells(self, group_name: str, cell_ids: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> None:
        """
        Set new group of cells in the mesh
        
        Arguments:
            group_name (str): Name of the new group.
            cell_ids (list[int]) : cell ids which are in the group
        """
    def setGroupOfNodes(self, group_name: str, node_ids: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], localNumbering: bool = False) -> None:
        """
        Set new group of nodes in the mesh
        
        Arguments:
            group_name (str): Name of the new group.
            node_ids (list[int]) : node ids which are in the group
            localNumbering=false (bool): not used (for compatibilty with ParallelMesh)
        """
class DiscreteComputation:
    @staticmethod
    def getHystereticStiffnessMatrix(*args, **kwargs) -> ...:
        """
                    Return the elementary matrices for viscoelastic Stiffness matrix.
                    Option RIGI_MECA_HYST.
        
                    Arguments:
                        stiffnessMatrix : elementary stiffness matrix
                        varc_curr (FieldOnCellsReal): external state variables at current time
                        groupOfCells (list[str]): compute matrices on given groups of cells.
                            If it empty, the full model is used
                    Returns:
                        ElementaryMatrixComplex: elementary viscoelastic rigidity matrix
        """
    @staticmethod
    def getMechanicalDampingMatrix(*args, **kwargs) -> ...:
        """
                    Return the elementary matrices for damping matrix.
                    Option AMOR_MECA.
        
                    Arguments:
                        getMechanicalMassMatrix : elementary mass matrix
                        stiffnessMatrix : elementary stiffness matrix
                        varc_curr (FieldOnCellsReal): external state variables at current time
                        groupOfCells (list[str]): compute matrices on given groups of cells.
                            If it empty, the full model is used
                        flui_int (int): integer to activate damping impedance fluid matrix
                        onde_flui (int): integer to indicate if we have an outgoing or incoming wave
                    Returns:
                        ElementaryMatrixReal: elementary damping matrix
        """
    def __getstate__(self) -> tuple:
        ...
    def __init__(self, arg0: PhysicalProblem) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def getAcousticDirichletBC(self, time_curr: typing.SupportsFloat | typing.SupportsIndex = 0.0) -> ...:
        """
                    Return the imposed acoustic vector used to remove imposed DDL
                    *for internal use - prefer to use getDirichletBC*
        
                    Arguments:
                          time_curr (float): Current time (default 0.0)
        
                    Returns:
                          FieldOnNodesComplex: imposed accoustic vector
        """
    def getAcousticImposedDualBC(self, assembly: bool = True) -> ... | ...:
        """
              Return the acoustic imposed nodal BC elementary vector
        
              Arguments:
                    assembly (bool) : if True return assembled vector (default: True)
        
              Returns:
                    ElementaryVectorPressureComplex: imposed dual vector
        """
    def getAcousticNeumannForces(self, assembly: bool = True) -> ... | ...:
        """
              Return the elementary acoustic Neumann forces vector
        
              Arguments:
                    assembly (bool) : if True return assembled vector (default: True)
        
              Returns:
                    ElementaryVectorPressureComplex: elementary Neumann forces vector
        """
    def getAcousticVolumetricForces(self, assembly: bool = True) -> ... | ...:
        """
              Return the elementary acoustic volumetric forces vector
        
              Arguments:
                    assembly (bool) : if True return assembled vector (default: True)
        
              Returns:
                    ElementaryVectorPressureComplex: elementary volumetric forces vector
        """
    def getCompressibilityMatrix(self, groupOfCells: collections.abc.Sequence[str] = []) -> ...:
        """
                    Return the elementary matrices for compressibility acoustic matrix.
                    Option MASS_ACOU.
        
                    Arguments:
                        groupOfCells (list[str]): compute matrices on given groups of cells.
                            If it empty, the full model is used
                    Returns:
                        ElementaryMatrix: elementary mass matrix
        """
    def getContactForces(self, geom: MeshCoordinatesField, displ_prev: ..., displ_step: ..., time_prev: typing.SupportsFloat | typing.SupportsIndex, time_step: typing.SupportsFloat | typing.SupportsIndex, data: ..., coef_cont: ..., coef_frot: ...) -> ...:
        """
                    Compute contact and friction forces
        
                    Arguments:
                        geom (MeshCoordinatesField): coordinates of mesh used to compute normal
                        displ_prev (FieldOnNodes): displacement field at begin of current time
                        displ_step (FieldOnNodes): field of increment of displacement
                        time_prev (float): time at begin of the step
                        time_curr (float): delta time between begin and end of the step
                        data (FieldOnCellsReal): contact data
                        coef_cont (FieldOnNodesReal) : contact coefficient
                        coef_frot (FieldOnNodesReal) : friction coefficient
        
                    Returns:
                        FieldOnNodesReal: contact and friction forces
        """
    def getContactMatrix(self, geom: MeshCoordinatesField, displ_prev: ..., displ_step: ..., time_prev: typing.SupportsFloat | typing.SupportsIndex, time_step: typing.SupportsFloat | typing.SupportsIndex, data: ..., coef_cont: ..., coef_frot: ...) -> ...:
        """
                    Compute contact matrix
        
                    Arguments:
                        geom (MeshCoordinatesField): coordinates of mesh used to compute normal
                        displ_prev (FieldOnNodes): displacement field at begin of current time
                        displ_step (FieldOnNodes): field of increment of displacement
                        time_prev (float): time at begin of the step
                        time_curr (float): delta time between begin and end of the step
                        data (FieldOnCellsReal): contact data
                        coef_cont (FieldOnNodesReal) : contact coefficient
                        coef_frot (FieldOnNodesReal) : friction coefficient
        
                    Returns:
                        ElementaryMatrixDisplacementReal: contact and friction elementary matrix
        """
    def getDualElasticStiffnessMatrix(self) -> ...:
        """
                    Return elementary matrices for dual mechanical BC
        
                    Returns:
                        ElementaryMatrix: elementary matrices
        """
    def getDualForces(self, U: ...) -> ...:
        """
              Return the imposed displacement assembled vector
        
              Arguments:
                    U (FieldOnNodes): current displacement vector
        
              Returns:
                    FieldOnNodes: dual reaction vector (B^T*lambda)
        """
    def getDualLinearConductivityMatrix(self) -> ...:
        """
                    Return elementary matrices for dual thermal BC
        
                    Returns:
                        ElementaryMatrix: elementary matrices
        """
    def getDualLinearMobilityMatrix(self) -> ...:
        """
                    Return elementary matrices for dual acoustic BC
        
                    Returns:
                        ElementaryMatrix: elementary matrices
        """
    def getDualPrimal(self, U: ..., scaling: typing.SupportsFloat | typing.SupportsIndex = 1.0) -> ...:
        """
              Return the Dirichlet load vector
        
              Arguments:
                    U (FieldOnNodes): current displacement vector
        
              Returns:
                    FieldOnNodes: Dirichlet load vector
        """
    def getElasticStiffnessMatrix(self, time_curr: typing.SupportsFloat | typing.SupportsIndex = 0.0, fourierMode: typing.SupportsInt | typing.SupportsIndex = -1, varc_curr: ... = None, groupOfCells: collections.abc.Sequence[str] = [], with_dual: bool = True) -> ...:
        """
                    Return the elementary matrices for elastic Stiffness matrix.
                    Option RIGI_MECA.
        
                    Arguments:
                          time_curr (float): Current time for external state variable
                            evaluation (default: 0.0)
                          fourierMode (int): Fourier mode (default: -1)
                          varc_curr (FieldOnCellsReal): external state variables at current time
                          groupOfCells (list[str]): compute matrices on given groups of cells.
                              If it empty, the full model is used
                          with_dual (bool): compute dual terms or not (default: True)
                    Returns:
                          ElementaryMatrix: elementary elastic Stiffness matrix
        """
    def getExternalStateVariablesForces(self, time_curr: typing.SupportsFloat | typing.SupportsIndex, varc_curr: ..., varc_prev: ... = None, vari_curr: ... = None, stress_prev: ... = None, mode: typing.SupportsInt | typing.SupportsIndex = 0, assembly: bool = True, mask: ... = None) -> ... | ...:
        """
                    Compute load from external state variables
        
                    Arguments:
                          time_curr (float): Current time
                          varc_curr (FieldOnCellsReal): external state variables at current time
                          varc_prev (FieldOnCells): external state variables at begin of current time
                          vari_curr (FieldOnCellsReal): internal state variables at current time
                          stress_prev (FieldOnCellsReal): stress at begin of current time
                          mode (int): fourier mode
                          assembly (bool) : assemble or not
                          mask (FieldOnCellsLongPtr): mask to assemble
        
                    Returns:
                          FieldOnNodes: load from external state variables
        """
    def getFluidStructureMassMatrix(self, varc_curr: ... = None, groupOfCells: collections.abc.Sequence[str] = []) -> ...:
        """
                    Return the elementary matrices for fluid-structure mass matrix.
                    Option MASS_FLUI_STRUC.
        
                    Arguments:
                          varc_curr (FieldOnCellsReal): external state variables at current time
                          groupOfCells (list[str]): compute matrices on given groups of cells.
                              If it empty, the full model is used
                    Returns:
                          ElementaryMatrixReal: elementary fluid-structure mass matrix
        """
    def getFluidStructureStiffnessMatrix(self, fourierMode: typing.SupportsInt | typing.SupportsIndex = -1, varc_curr: ... = None, groupOfCells: collections.abc.Sequence[str] = []) -> ...:
        """
                    Return the elementary matrices for fluid-structure stiffness matrix.
                    Option RIGI_FLUI_STRUC.
        
                    Arguments:
                          fourierMode (int): Fourier mode (default: -1)
                          varc_curr (FieldOnCells): internal state variables at current time
                          groupOfCells (list[str]): compute matrices on given groups of cells.
                              If it empty, the full model is used
                    Returns:
                          ElementaryMatrixReal: elementary fluid-structure Stiffness matrix
        """
    def getGeometricStiffnessMatrix(self, sief_elga: ..., strx_elga: ... = None, displ: ... = None, modeFourier: typing.SupportsInt | typing.SupportsIndex = -1, groupOfCells: collections.abc.Sequence[str] = []) -> ...:
        """
                    Return the elementary matrices for geometric Stiffness matrix.
                    Option RIGI_MECA_HYST.
        
                    Arguments:
                        sief_elga (FieldOnCellsReal) : stress at Gauss points
                        strx_elga (FieldOnCellsReal) : stress at Gauss points for structural element
                        displ (FieldOnNodesReal) : displacement field
                        groupOfCells (list[str]): compute matrices on given groups of cells.
                            If it empty, the full model is used
                    Returns:
                        ElementaryMatrixComplex: elementary geometric rigidity matrix
        """
    def getGyroscopicDampingMatrix(self, groupOfCells: collections.abc.Sequence[str] = []) -> ...:
        """
                    Return the elementary matrices for gyroscopic damping matrix.
                    Option MECA_GYRO.
        
                    Arguments:
                        groupOfCells (list[str]): compute matrices on given groups of cells.
                            If it empty, the full model is used
                    Returns:
                        ElementaryMatrixReal: elementary gyroscopic damping matrix
        """
    def getGyroscopicStiffnessMatrix(self, groupOfCells: collections.abc.Sequence[str] = []) -> ...:
        """
                    Return the elementary matrices for gyroscopic Stiffness matrix.
                    Option RIGI_GYRO.
        
                    Arguments:
                        groupOfCells (list[str]): compute matrices on given groups of cells.
                            If it empty, the full model is used
                    Returns:
                        ElementaryMatrixReal: elementary gyroscopic rigidity matrix
        """
    def getImpedanceBoundaryMatrix(self, groupOfCells: collections.abc.Sequence[str] = [], onde_flui: typing.SupportsInt | typing.SupportsIndex = 1) -> ...:
        """
                    Return the elementary matrices for impedance (mechanical) matrix.
                    Option IMPE_MECA.
        
                    Arguments:
                        groupOfCells (list[str]): compute matrices on given groups of cells.
                            If it empty, the full model is used
                        onde_flui (int): integer to indicate if we have an outgoing or incoming wave
                    Returns:
                        ElementaryMatrixReal: impedance mechanical matrix
        """
    def getImpedanceMatrix(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> ...:
        """
                    Return the elementary matrices for impedance (acoustic) damping matrix.
                    Option AMOR_ACOU.
        
                    Returns:
                        ElementaryMatrixReal: elementary damping matrix
        """
    def getImpedanceWaveMatrix(self, groupOfCells: collections.abc.Sequence[str] = []) -> ...:
        """
                    Return the elementary matrices for impedance (mechanical) matrix
                    from an harmonic wave.
                    Option ONDE_FLUI.
        
                    Returns:
                        ElementaryMatrixReal: impedance wave matrix
        """
    def getIncrementalDirichletBC(self, time_curr: typing.SupportsFloat | typing.SupportsIndex, disp: ...) -> ...:
        """
                    Return the incremental imposed displacement vector used to remove imposed DDL
                    for incremental resolution.
        
                    incr_disp = getDirichletBC(time_curr) - disp, with 0.0 for DDL not imposed
        
                    Arguments:
                          time_curr (float): Current time
                          disp (FieldOnNodes): displacement field at current time
        
                    Returns:
                          FieldOnNodes: incremental imposed displacement vector
        """
    def getInternalMechanicalForces(self, displ_prev: ..., displ_step: ..., stress: ..., internVar: ..., internVarIter: ..., time_prev: typing.SupportsFloat | typing.SupportsIndex, time_step: typing.SupportsFloat | typing.SupportsIndex, varc_prev: ... = None, varc_curr: ... = None, groupOfCells: collections.abc.Sequence[str] = []) -> tuple[..., int, ..., ..., ...]:
        """
                    Compute internal forces (integration of behaviour)
        
                    Arguments:
                        displ_prev (FieldOnNodes): displacement field at begin of current time
                        displ_step (FieldOnNodes): field of increment of displacement
                        stress (FieldOnCells): field of stress at begin of current time
                        internVar (FieldOnCells): field of internal state variables at begin of current time
                        internVarIter (FieldOnCells): field of internal state variables at begin of
                                                      current newton iteration
                        time_prev (float): time at begin of the step
                        time_step (float): delta time between begin and end of the step
                        varc_prev (FieldOnCells): external state variables at begin of current time
                        varc_curr (FieldOnCellsReal): external state variables at current time
                        groupOfCells (list[str]): compute matrices on given groups of cells.
        
                    Returns:
                        tuple (tuple): return code error (FieldOnCells),
                        error code flag (int),
                        internal state variables VARI_ELGA (FieldOnCells),
                        Cauchy stress SIEF_ELGA (FieldOnCells),
                        field of internal forces (FieldOnNodesReal),
        """
    def getInternalThermalForces(self, temp_prev: ..., temp_step: ..., varc_curr: ... = None, groupOfCells: collections.abc.Sequence[str] = []) -> tuple[int, ..., ...]:
        """
                    Compute internal thermal forces (integration of behaviour)
                    Option RAPH_THER.
        
                    Arguments:
                        temp_prev (FieldOnNodes): thermal field at begin of current time
                        temp_step (FieldOnNodes): field of increment of temperature
                        varc_curr (FieldOnCellsReal): external state variables at current time
                        groupOfCells (list[str]): compute matrices on given groups of cells.
                            If it empty, the full model is used
        
                    Returns:
                        tuple (tuple):
                        error code flag (int),
                        fluxes FLUX_ELGA (FieldOnCellsReal),
                        internal forces (FieldOnNodesReal),
        """
    def getLinearCapacityMatrix(self, time_curr: typing.SupportsFloat | typing.SupportsIndex, varc_curr: ... = None, groupOfCells: collections.abc.Sequence[str] = []) -> ...:
        """
                    Return the elementary matrices for linear Capacity matrix in thermal computation.
                    Option MASS_THER.
        
                    Arguments:
                        time_curr (float): current time to evaluate rho_cp
                        varc_curr (FieldOnCellsReal): external state variables at current time
                        groupOfCells (list[str]): compute matrices on given groups of cells.
                            If it empty, the full model is used
                    Returns:
                        ElementaryMatrix: elementary mass matrix
        """
    def getLinearConductivityMatrix(self, time_curr: typing.SupportsFloat | typing.SupportsIndex, fourierMode: typing.SupportsInt | typing.SupportsIndex = 0, varc_curr: ... = None, groupOfCells: collections.abc.Sequence[str] = [], with_dual: bool = True) -> ...:
        """
                    Return the elementary matices for linear thermal matrix.
                    Option RIGI_THER.
        
                    Arguments:
                          time_curr (float): Current time
                          fourierMode (int): Fourier mode (default: -1)
                          varc_curr (FieldOnCellsReal): external state variables at current time
                          groupOfCells (list[str]): compute matrices on given groups of cells.
                            If it empty, the full model is used
                          with_dual (bool): compute dual terms or not (default: True)
                    Returns:
                          ElementaryMatrix: elementary linear thermal matrices
        """
    def getLinearMobilityMatrix(self, groupOfCells: collections.abc.Sequence[str] = [], with_dual: bool = True) -> ...:
        """
                    Return the elementary matices for linear mobility acoustic matrix
                    Option RIGI_ACOU.
        
                    Arguments:
                        groupOfCells (list[str]): compute matrices on given groups of cells.
                        with_dual (bool): compute dual terms or not (default: True)
        
                    Returns:
                        ElementaryMatrix: elementary linear acoustic matrices
        """
    def getMechanicalCouplingForces(self, displ_prev: ..., displ_step: ..., time_prev: typing.SupportsFloat | typing.SupportsIndex, time_step: typing.SupportsFloat | typing.SupportsIndex) -> ...:
        """
                    Compute coupling load for LIAISON_MASSIF.
        
                    Arguments:
                        displ_prev (FieldOnNodes): displacement field at begin of current time
                        displ_step (FieldOnNodes): field of increment of displacement
                        time_prev (float): time at begin of the step
                        time_curr (float): delta time between begin and end of the step
        
                    Returns:
                        FieldOnNodesReal: coupling forces
        """
    def getMechanicalCouplingMatrix(self, displ_prev: ..., displ_step: ..., time_prev: typing.SupportsFloat | typing.SupportsIndex, time_step: typing.SupportsFloat | typing.SupportsIndex) -> ...:
        """
                    Compute coupling matrix for LIAISON_MASSIF.
        
                    Arguments:
                        displ_prev (FieldOnNodes): displacement field at begin of current time
                        displ_step (FieldOnNodes): field of increment of displacement
                        time_prev (float): time at begin of the step
                        time_curr (float): delta time between begin and end of the step
        
                    Returns:
                        ElementaryMatrixDisplacementReal: coupling elementary matrix.
        """
    def getMechanicalDirichletBC(self, time_curr: typing.SupportsFloat | typing.SupportsIndex = 0.0) -> ...:
        """
                    Return the imposed displacement vector used to remove imposed DDL
                    *for internal use - prefer to use getDirichletBC*
        
                    Arguments:
                          time_curr (float): Current time (default 0.0)
        
                    Returns:
                          FieldOnNodesReal: imposed displacement vector
        """
    def getMechanicalForces(self, time_curr: typing.SupportsFloat | typing.SupportsIndex = 0.0, time_step: typing.SupportsFloat | typing.SupportsIndex = 0.0, theta: typing.SupportsFloat | typing.SupportsIndex = 1.0, modeFourier: typing.SupportsInt | typing.SupportsIndex = 0, varc_curr: ... = None) -> ...:
        """
              Return the total mechanical Neumann forces vector
        
              Arguments:
                    time_curr (float): Current time
                    time_step (float): Time increment
                    theta (float): Theta parameter for time-integration
                    modeFourier (int) : fourier mode
                    varc_curr (FieldOnCellsReal): external state variables at current time
        
              Returns:
                    FieldOnNodesReal: forces vector
        """
    def getMechanicalImposedDualBC(self, time_curr: typing.SupportsFloat | typing.SupportsIndex = 0.0, assembly: bool = True) -> ... | ...:
        """
              Return the mechanical imposed nodal BC elementary vector
        
              Arguments:
                    time_curr (float): Current time (default: 0.0)
                    assembly (bool) : if True return assembled vector (default: True)
        
              Returns:
                    ElementaryVectorDisplacementReal: imposed dual vector
        """
    def getMechanicalLinearCouplingMatrix(self, varc_curr: ... = None) -> ...:
        """
                    Compute coupling matrix for LIAISON_MASSIF.
        
              Arguments:
                    varc_curr (FieldOnCellsReal): external state variables for Nitsche method.
        
              Returns:
                    ElementaryMatrixDisplacementReal: coupling elementary matrix.
        """
    def getMechanicalMassMatrix(self, diagonal: bool, varc_curr: ... = None, groupOfCells: collections.abc.Sequence[str] = []) -> ...:
        """
                    Return the elementary matrices for mechanical mass matrix
                    Option MASS_MECA.
        
                    Arguments:
                        diagonal (bool) : True for diagonal mass matrix else False.
                        varc_curr (FieldOnCellsReal): external state variables at current time
                        groupOfCells (list[str]): compute matrices on given groups of cells.
                            If it empty, the full model is used
                    Returns:
                        ElementaryMatrix: elementary mass matrix
        """
    def getMechanicalNeumannForces(self, time_curr: typing.SupportsFloat | typing.SupportsIndex = 0.0, time_step: typing.SupportsFloat | typing.SupportsIndex = 0.0, theta: typing.SupportsFloat | typing.SupportsIndex = 1.0, mode: typing.SupportsInt | typing.SupportsIndex = 0, varc_curr: ... = None, assembly: bool = True) -> ... | ...:
        """
              Return the elementary mechanical Neumann forces vector
        
              Arguments:
                    time_curr (float): Current time
                    time_step (float): Time increment
                    theta (float): Theta parameter for time-integration
                    mode (int) : fourier mode
                    varc_curr (FieldOnCellsReal): external state variables at current time
                    assembly (bool) : if True return assembled vector (default: True)
        
              Returns:
                    ElementaryVectorDisplacementReal: elementary Neumann forces vector
        """
    def getMechanicalNodalForces(self, stress: ..., disp: ... = None, modeFourier: typing.SupportsInt | typing.SupportsIndex = 0, varc_curr: ... = None, behaviourMap: ... = None, groupOfCells: collections.abc.Sequence[str] = [], assembly: bool = True) -> ... | ...:
        """
              Return the elementary mechanical nodal forces vector
        
              Arguments:
                    stress (FieldOnCells): field of stresses
                    disp (FieldOnNodes): displacement field (required for large strains hypothesis)
                    modeFourier (int) : fourier mode
                    varc_curr (FieldOnCellsReal): external state variables
                    behaviourMap (FieldOnCellsReal): map for non-linear behaviour
                    groupOfCells (list[str]): compute vector on given groups of cells.
                    assembly (bool) : if True return assembled vector (default: True)
        
              Returns:
                    ElementaryVectorDisplacementReal: elementary Neumann forces vector
        """
    def getMechanicalReactionForces(self, disp: ..., stress: ..., time_prev: typing.SupportsFloat | typing.SupportsIndex = 0.0, time_curr: typing.SupportsFloat | typing.SupportsIndex = 0.0, theta: typing.SupportsFloat | typing.SupportsIndex = 1.0, modeFourier: typing.SupportsInt | typing.SupportsIndex = 0, varc_curr: ... = None, behaviourMap: ... = None) -> ...:
        """
              Return the reaction forces
        
              Arguments:
                    stress (FieldOnCells): field of stresses
                    disp (FieldOnNodes): displacement field (required for large strains hypothesis)
                    time_prev (float): time at begin of the step
                    time_curr (float): time at end of the step
                    theta (float): Theta parameter for time-integration
                    modeFourier (int) : fourier mode
                    varc_curr (FieldOnCellsReal): external state variables at current time
                    behaviourMap (FieldOnCellsReal): map for non-linear behaviour
        
              Returns:
                    FieldOnNodesReal: forces vector
        """
    def getMechanicalVolumetricForces(self, time_curr: typing.SupportsFloat | typing.SupportsIndex = 0.0, time_step: typing.SupportsFloat | typing.SupportsIndex = 0.0, theta: typing.SupportsFloat | typing.SupportsIndex = 1.0, mode: typing.SupportsInt | typing.SupportsIndex = 0, varc_curr: ... = None, assembly: bool = True) -> ... | ...:
        """
              Return the elementary mechanical Volumetric forces vector
        
              Arguments:
                    time_curr (float): Current time
                    time_step (float): Time increment
                    theta (float): Theta parameter for time-integration
                    mode (int) : fourier mode
                    varc_curr (FieldOnCellsReal): external state variables at current time
                    assembly (bool) : if True return assembled vector (default: True)
        
              Returns:
                    ElementaryVectorDisplacementReal: elementary Volumetric forces vector
        """
    def getNonLinearCapacityForces(self, temp_prev: ..., temp_step: ..., varc_curr: ... = None, groupOfCells: collections.abc.Sequence[str] = []) -> ...:
        """
                    Compute internal thermal forces (integration of behaviour)
                    Option MASS_THER_RESI.
        
                    Arguments:
                        temp_prev (FieldOnNodes): thermal field at begin of current time
                        temp_step (FieldOnNodes): field of increment of temperature
                        varc_curr (FieldOnCellsReal): external state variables at current time
                        groupOfCells (list[str]): compute matrices on given groups of cells.
                            If it empty, the full model is used
                    Returns:
                        ElementaryMatrix: elementary mass matrix
        """
    def getPhysicalProblem(self) -> PhysicalProblem:
        """
                    Get physical probelm
        
                    Returns:
                          PhysicalProblem: physical problem
        """
    def getPredictionTangentStiffnessMatrix(self, displ_prev: ..., displ_step: ..., stress: ..., internVar: ..., time_prev: typing.SupportsFloat | typing.SupportsIndex, time_step: typing.SupportsFloat | typing.SupportsIndex, varc_prev: ... = None, varc_curr: ... = None, groupOfCells: collections.abc.Sequence[str] = []) -> tuple[..., int, ElementaryMatrix<double, ...]:
        """
                    Compute jacobian matrix for Newton algorithm, Euler prediction
        
                    Arguments:
                        displ_prev (FieldOnNodes): displacement field at begin of current time
                        displ_step (FieldOnNodes): field of increment of displacement
                        stress (FieldOnCells): field of stress at begin of current time
                        internVar (FieldOnCells): internal state variables at begin of current time
                        time_prev (float): time at begin of the step
                        time_curr (float): delta time between begin and end of the step
                        varc_prev (FieldOnCellsReal): external state variables at begin of current time
                        varc_curr (FieldOnCellsReal): external state variables at current time
                        groupOfCells (list[str]): compute matrices on given groups of cells.
        
                    Returns:
                        tuple (tuple): return code error (FieldOnCellsLong),
                        error code flag (int),
                        elementary tangent matrix (ElementaryMatrixDisplacementReal)
        """
    def getResidualReference(self, arg0: collections.abc.Mapping[str, typing.SupportsFloat | typing.SupportsIndex]) -> ...:
        """
              Return the residual reference (for RESI_REFE_RELA)
        
              Arguments:
                    vale_by_name : dict :
                                   keys are component names
                                   values are the given reference value corresponding to component name
        
              Returns:
                    FieldOnNodesReal: residual reference forces vector
        """
    def getRotationalStiffnessMatrix(self, groupOfCells: collections.abc.Sequence[str] = []) -> ...:
        """
                    Return the elementary matrices for rotational Stiffness matrix.
                    Option RIGI_ROTA.
        
                    Arguments:
                        groupOfCells (list[str]): compute matrices on given groups of cells.
                            If it empty, the full model is used
                    Returns:
                        ElementaryMatrixReal: elementary rotational rigidity matrix
        """
    def getTangentCapacityMatrix(self, temp_prev: ..., temp_step: ..., varc_curr: ... = None, groupOfCells: collections.abc.Sequence[str] = []) -> ...:
        """
                    Return the elementary matrices for nonlinear Capacity matrix in thermal computation.
                    Option MASS_THER_TANG.
        
                    Arguments:
                        temp_prev (FieldOnNodes): thermal field at begin of current time
                        temp_step (FieldOnNodes): field of increment of temperature
                        varc_curr (FieldOnCellsReal): external state variables at current time
                        groupOfCells (list[str]): compute matrices on given groups of cells.
                            If it empty, the full model is used
                    Returns:
                        ElementaryMatrix: elementary mass matrix
        """
    def getTangentConductivityMatrix(self, temp_prev: ..., temp_step: ..., varc_curr: ... = None, groupOfCells: collections.abc.Sequence[str] = [], with_dual: bool = True) -> ...:
        """
                    Return the elementary matrices for tangent conductivity.
                    Option MASS_THER_TANG.
        
                    Arguments:
                        temp_prev (FieldOnNodes): thermal field at begin of current time
                        temp_step (FieldOnNodes): field of increment of temperature
                        varc_curr (FieldOnCellsReal): external state variables at current time
                        groupOfCells (list[str]): compute matrices on given groups of cells.
                            If it empty, the full model is used
                        with_dual (bool): compute dual terms or not (default: True)
                    Returns:
                        ElementaryMatrix: elementary mass matrix
        """
    def getTangentStiffnessMatrix(self, displ_prev: ..., displ_step: ..., stress: ..., internVar: ..., internVarIter: ..., time_prev: typing.SupportsFloat | typing.SupportsIndex, time_step: typing.SupportsFloat | typing.SupportsIndex, varc_prev: ... = None, varc_curr: ... = None, groupOfCells: collections.abc.Sequence[str] = []) -> tuple[..., int, ElementaryMatrix<double, ...]:
        """
                    Compute jacobian matrix for Newton algorithm
        
                    Arguments:
                        displ_prev (FieldOnNodes): displacement field at begin of current time
                        displ_step (FieldOnNodes): field of increment of displacement
                        stress (FieldOnCells): field of stress at begin of current time
                        internVar (FieldOnCells): internal state variables at begin of current time
                        internVarIter (FieldOnCells): field of internal state variables
                                                      at begin of current newton iteration
                        time_prev (float): time at begin of the step
                        time_curr (float): delta time between begin and end of the step
                        varc_prev (FieldOnCellsReal): external state variables at begin of current time
                        varc_curr (FieldOnCellsReal): external state variables at current time
                        groupOfCells (list[str]): compute matrices on given groups of cells.
        
                    Returns:
                        tuple (tuple): return code error (FieldOnCellsLong),
                        error code flag (int),
                        elementary tangent matrix (ElementaryMatrixDisplacementReal)
        """
    def getThermalCouplingForces(self, temp_curr: ..., time_curr: typing.SupportsFloat | typing.SupportsIndex) -> ...:
        """
                    Compute coupling load for LIAISON_MASSIF.
        
                    Arguments:
                        temp_curr (FieldOnNodesReal): thermal field at current time
                        time_curr (float): current time
        
                    Returns:
                        FieldOnNodesReal: coupling forces
        """
    def getThermalCouplingMatrix(self, temp_curr: ..., time_curr: typing.SupportsFloat | typing.SupportsIndex) -> ...:
        """
                    Compute coupling matrix for LIAISON_MASSIF.
        
                    Arguments:
                        temp_curr (FieldOnNodesReal): thermal field at current time
                        time_curr (float): current time
        
                    Returns:
                        ElementaryMatrixThermalReal: coupling elementary matrix.
        """
    def getThermalDirichletBC(self, time_curr: typing.SupportsFloat | typing.SupportsIndex = 0.0) -> ...:
        """
                    Return the imposed thermal vector used to remove imposed DDL
                    *for internal use - prefer to use getDirichletBC*
        
                    Arguments:
                          time_curr (float): Current time (default 0.0)
        
                    Returns:
                          FieldOnNodesReal: imposed thermal vector
        """
    def getThermalExchangeForces(self, temp_curr: ..., time_curr: typing.SupportsFloat | typing.SupportsIndex = 0.0, assembly: bool = True) -> ... | ...:
        """
              Return the elementary thermal Exchange forces vector
        
              Arguments:
                    temp_curr (FieldOnNodesReal): thermal field at current time
                    time_curr (float): Current time
                    assembly (bool) : if True return assembled vector (default: True)
        
              Returns:
                    ElementaryVectorThermalReal: elementary Exchange forces vector
        """
    def getThermalExchangeMatrix(self, time_curr: typing.SupportsFloat | typing.SupportsIndex) -> ...:
        """
                    Return the elementary matices for exhange thermal matrix.
        
                    Arguments:
                        time_curr (float): Current time
                    Returns:
                        ElementaryMatrix: elementary exchange thermal matrices
        """
    def getThermalImposedDualBC(self, time_curr: typing.SupportsFloat | typing.SupportsIndex = 0.0, assembly: bool = True) -> ... | ...:
        """
              Return the thermal imposed nodal BC elementary vector
        
              Arguments:
                    time_curr (float): Current time (default: 0.0)
                    assembly (bool) : if True return assembled vector (default: True)
        
              Returns:
                    ElementaryVectorThermalReal: imposed dual vector
        """
    def getThermalLinearCouplingMatrix(self, varc_curr: ... = None) -> ...:
        """
                    Compute coupling matrix for LIAISON_MASSIF.
        
              Arguments:
                    varc_curr (FieldOnCellsReal): external state variables for Nitsche method.
        
              Returns:
                    ElementaryMatrixThermalReal: coupling elementary matrix.
        """
    def getThermalNeumannForces(self, time_curr: typing.SupportsFloat | typing.SupportsIndex = 0.0, assembly: bool = True) -> ... | ...:
        """
              Return the elementary thermal Neumann forces vector
        
              Arguments:
                    time_curr (float): Current time (default: 0.0)
                    assembly (bool) : if True return assembled vector (default: True)
        
              Returns:
                    ElementaryVectorThermalReal: elementary Neumann forces vector
        """
    def getThermalNonLinearNeumannForces(self, temp_curr: ..., time_curr: typing.SupportsFloat | typing.SupportsIndex, assembly: bool = True) -> ... | ...:
        """
                    Return the elementary field for nonlinear neuamnn forces.
                    Option CHAR_THER_FLUTNL, CHAR_THER_RAYO_F, CHAR_THER_RAYO_R.
        
                    Arguments:
                        temp_curr (FieldOnNodesReal): thermal field at end of current time
                        time_curr (float): Current time
                        assembly (bool): assemble or not the field
                    Returns:
                        ElementaryVector: elementary field
        """
    def getThermalNonLinearVolumetricForces(self, temp_curr: ..., time_curr: typing.SupportsFloat | typing.SupportsIndex, assembly: bool = True) -> ... | ...:
        """
                    Return the elementary field for nonlinear volumetric forces.
                    Option CHAR_THER_SOURNL.
        
                    Arguments:
                        temp_curr (FieldOnNodesReal): thermal field at end of current time
                        time_curr (float): Current time
                        assembly (bool): assemble or not the field
                    Returns:
                        ElementaryVector: elementary field
        """
    def getThermalTangentNonLinearNeumannMatrix(self, temp_curr: ..., time_curr: typing.SupportsFloat | typing.SupportsIndex, varc_curr: ... = None) -> ...:
        """
                    Return the elementary matrices for tangent nonlinear neumann forces.
                    Option MTAN_THER_FLUXNL, MTAN_THER_RAYO_R, MTAN_THER_RAYO_F.
        
                    Arguments:
                        temp_curr (FieldOnNodesReal): thermal field at end of current time
                        time_curr (float): Current time
                        varc_curr (FieldOnCellsReal): external state variables at current time
        
                    Returns:
                        ElementaryMatrix: elementary matrix
        """
    def getThermalTangentNonLinearVolumetricMatrix(self, temp_curr: ..., time_curr: typing.SupportsFloat | typing.SupportsIndex) -> ...:
        """
                    Return the elementary matrices for tangent nonlinear volumetric forces.
                    Option MTAN_THER_SOURNL.
        
                    Arguments:
                        temp_curr (FieldOnNodesReal): thermal field at end of current time
                        time_curr (float): Current time
        
                    Returns:
                        ElementaryMatrix: elementary matrix
        """
    def getThermalVolumetricForces(self, time_curr: typing.SupportsFloat | typing.SupportsIndex = 0.0, varc_curr: ... = None, assembly: bool = True) -> ... | ...:
        """
              Return the elementary thermal Volumetric forces vector
        
              Arguments:
                    time_curr (float): Current time
                    varc_curr (FieldOnCellsReal): external state variables at current time
                    assembly (bool) : if True return assembled vector (default: True)
        
              Returns:
                    ElementaryVectorThermalReal: elementary Volumetric forces vector
        """
    @typing.overload
    def getTransientThermalForces(self, time_curr: typing.SupportsFloat | typing.SupportsIndex, time_step: typing.SupportsFloat | typing.SupportsIndex, theta: typing.SupportsFloat | typing.SupportsIndex, varc_curr: ... = None, previousPrimalField: ... = None) -> ...:
        """
                    Compute Transient Thermal Load
        
                    Arguments:
                          time_curr (float): Current time
                          time_step (float): Time increment
                          theta (float): Theta parameter for integration
                          varc_curr (FieldOnCellsReal): external state variables at current time
                          previousPrimalField (fieldOnNodesReal): solution field at previous time
        
                    Returns:
                          FieldOnNodes: load
        """
    @typing.overload
    def getTransientThermalForces(self, time_curr: typing.SupportsFloat | typing.SupportsIndex, time_step: typing.SupportsFloat | typing.SupportsIndex, theta: typing.SupportsFloat | typing.SupportsIndex, previousPrimalField: ..., varc_curr: ... = None) -> ...:
        """
                    Compute Transient Thermal forces due to time scheme
                    Option CHAR_THER_EVOL
        
                    Arguments:
                          time_curr (float): Current time
                          time_step (float): Time increment
                          theta (float): Theta parameter for integration
                          previousPrimalField (fieldOnNodesReal): solution field at previous time
                          varc_curr (FieldOnCellsReal): external state variables at current time
        
                    Returns:
                          FieldOnNodes: load
        """
    def getTransientThermalLoadForces(self, time_curr: typing.SupportsFloat | typing.SupportsIndex, temp_prev: ... = None, assembly: bool = True) -> ... | ...:
        """
                    Compute Transient Thermal Load given by EVOL_CHAR.
                    Option CHAR_THER.
        
                    Arguments:
                          time_curr (float): Current time
                          temp_prev (FieldOnNodesReal): solution field at previous time
                          assembly (bool) : if True return assembled vector (default: True)
        
                    Returns:
                          FieldOnNodes: load
        """
class EquationNumbering(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def getComponents(self) -> list[str]:
        """
                    Get list of components
        
                    Returns:
                        list[str]: list of components
        """
    def getComponentsIdToName(self) -> dict[int, str]:
        """
                    Get map between id and name of components
        
                    Returns:
                        dict[int]: map between id and name
        """
    def getComponentsNameToId(self) -> dict[str, int]:
        """
                    Get map between id and name of components
        
                    Returns:
                        dict[int]: map between id and name
        """
    def getDOFFromNodeAndComponent(self, local: bool = True) -> dict[tuple[int, str], int]:
        """
                   Return the dict of dofs with the pair (node id, component's name) as keys
        
                    Arguments:
                        local (bool) = True: if True use local dof index else use global index in HPC
        
                    Returns:
                        dict[int, str] : dofs id for each node id and component's name
        """
    def getDOFFromNodeAndComponentId(self, local: bool = True) -> dict[tuple[int, int], int]:
        """
                    Return the dict of dofs with the pair (node id, name id) as keys
        
                    Arguments:
                        local (bool) = True: if True use local DOF index else use global index in HPC
        
                    Returns:
                        dict[int, str] : dofs id for each node id and component id
        """
    def getDOFs(self, sameRank: bool = False, list_cmp: collections.abc.Sequence[str] = [], list_grpno: collections.abc.Sequence[str] = []) -> list[int]:
        """
                    Return list of DOFs
        
                    Arguments:
                        sameRank = False: Use only owned nodes / False: Use all nodes
                        list_cmp = []: Use all cmp / keep only cmp given
                        list_grpno = []: Use all nodes / keep only nodes given
        
                    Returns:
                        list[int]: list of dofs.
        """
    @typing.overload
    def getDOFsWithDescription(self, cmps: collections.abc.Sequence[str] = [], groupNames: collections.abc.Sequence[str] = [], local: bool = True, same_rank: typing.SupportsInt | typing.SupportsIndex = ...) -> tuple[tuple[list[int], list[str]], list[int]]:
        """
                    Get the dofs associated to the given component restricted to the given group.
        
                    Arguments:
                        cmps (list[str]): components to extract.
                        groupNames (list[str]): group names to filter.
                        local (bool): if True use local dof index else use global index in HPC.
        
                    Returns:
                        pair[list[int], list[str]]: list of nodes and list of components.
                        list[int]: list of dofs.
        """
    @typing.overload
    def getDOFsWithDescription(self, cmps: collections.abc.Sequence[str] = [], nodes: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex] = [], local: bool = True, same_rank: typing.SupportsInt | typing.SupportsIndex = ...) -> tuple[tuple[list[int], list[str]], list[int]]:
        """
                    Get the dofs associated to the given component restricted to the given nodes.
        
                    Arguments:
                        cmps (list[str]): components to extract.
                        nodes (list[int]): list of nodes to filter.
                        local (bool): if True use local dof index else use global index in HPC.
        
                    Returns:
                        pair[list[int], list[str]]: list of nodes and list of components.
                        list[int]: list of dofs.
        """
    def getMesh(self) -> BaseMesh:
        ...
    def getModel(self) -> Model:
        ...
    def getNoGhostDOFs(self, local: bool = False) -> list[int]:
        """
        Returns the indexes of the DOFs owned locally (aka not ghost).
        
        Returns:
        int: indexes of the DOFs owned locally.
        """
    @typing.overload
    def getNodeAndComponentFromDOF(self, local: bool = True) -> list[tuple[int, str]]:
        """
                    Return the list of node id and name of component for each dofs
        
                    Arguments:
                        local (bool) = True: if True use local node index else use global index in HPC
        
                    Returns:
                        list[tuple[int, str]] : node id and name of component for each dofs
        """
    @typing.overload
    def getNodeAndComponentFromDOF(self, dof: typing.SupportsInt | typing.SupportsIndex, local: bool = True) -> tuple[int, str]:
        """
                    Return the node id and name of component for given DOF
        
                    Arguments:
                        dof (int): DOF index
                        local (bool) = True: if True use local node index else use global index in HPC
        
                    Returns:
                        tuple[int, str] : node id and name of component
        """
    @typing.overload
    def getNodeAndComponentIdFromDOF(self, local: bool = True) -> list[tuple[int, int]]:
        """
                    Return the list of node id and component id for each dofs
        
                    Arguments:
                        local (bool) = True: if True use local node index else use global index in HPC
        
                    Returns:
                        list[tuple[int, int]] : node id and component if for each dofs
        """
    @typing.overload
    def getNodeAndComponentIdFromDOF(self, dof: typing.SupportsInt | typing.SupportsIndex, local: bool = True) -> tuple[int, int]:
        """
                    Return the node id and component id for given DOF
        
                    Arguments:
                        dof (int): DOF index
                        local (bool) = True: if True use local node index else use global index in HPC
        
                    Returns:
                        tuple[int, int] : node id and component if for each dofs
        """
    def getNumberOfDOFs(self, local: bool = False) -> int:
        """
        Returns the number of DOFs.
        
        Arguments:
            local (bool): not used.
        
        Returns:
            int: number of DOFs.
        """
    def getPhysicalQuantity(self) -> str:
        """
        Returns the name of the physical quantity that is numbered.
        
        Returns:
            str: physical quantity name.
        """
    def isParallel(self) -> bool:
        """
        The numbering is distributed across MPI processes for High Performance Computing.
        
        Returns:
            bool: *True* if used, *False* otherwise.
        """
    def setMesh(self, arg0: BaseMesh) -> None:
        ...
    def setModel(self, arg0: Model) -> None:
        ...
    def useLagrangeDOF(self) -> bool:
        """
        Lagrange multipliers are used for BC or MPC.
        
        Returns:
            bool: *True* if used, *False* otherwise.
        """
    def useSingleLagrangeDOF(self) -> bool:
        """
        Single Lagrange multipliers are used for BC or MPC.
        
        Returns:
            bool: *True* if used, *False* otherwise.
        """
class MatrixStorage(DataStructure):
    def __init__(self, arg0: str) -> None:
        ...
class MorseStorage(MatrixStorage):
    def getDiagonalPositions(self) -> JeveuxVector:
        ...
    def getRows(self) -> JeveuxVector:
        ...
class BaseDOFNumbering(DataStructure):
    @typing.overload
    def computeNumbering(self, model: Model, listOfLoads: ListOfLoads, verbose: bool = True) -> bool:
        ...
    @typing.overload
    def computeNumbering(self, matrix: collections.abc.Sequence[ElementaryMatrix<double, ... | ..., ... | ElementaryMatrix<double, ... | ..., ...], verbose: bool = True) -> bool:
        ...
    def computeRenumbering(self, model: Model, listOfLoads: ListOfLoads, defiCont: FiniteElementDescriptor, vContElem: FiniteElementDescriptor, verbose: bool = True) -> bool:
        ...
    def getEquationNumbering(self) -> EquationNumbering:
        """
        Returns the global equation numbering object
        
        Returns:
            EquationNumbering: global equation numbering.
        """
    def getFiniteElementDescriptors(self) -> list[FiniteElementDescriptor]:
        """
        Returns the objects defining the finite elements.
        
        Returns:
            list[FiniteElementDescriptor]: List of finite elements descriptions.
        """
    def getMesh(self) -> BaseMesh:
        """
        Return the mesh
        
        Returns:
            MeshPtr: a pointer to the mesh
        """
    def getModel(self) -> Model:
        ...
    def getMorseStorage(self) -> MorseStorage:
        ...
    def getPhysicalQuantity(self) -> str:
        """
        Returns the name of the physical quantity that is numbered.
        
        Returns:
            str: physical quantity name.
        """
    def isParallel(self) -> bool:
        """
        The numbering is distributed across MPI processes for High Performance Computing.
        
        Returns:
            bool: *True* if used, *False* otherwise.
        """
    def setFiniteElementDescriptors(self, descr: collections.abc.Sequence[FiniteElementDescriptor]) -> None:
        """
        Returns the object defining the finite elements.
        
        Arguments:
            descr (list[FiniteElementDescriptor]): List of finite elements descriptions.
        """
    def setModel(self, arg0: Model) -> None:
        ...
class DOFNumbering(BaseDOFNumbering):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: EquationNumbering, arg2: Model) -> None:
        ...
    def getComponentFromDOF(self, dof: typing.SupportsInt | typing.SupportsIndex, local: bool = False) -> str:
        """
        Returns the component name associated to a dof index.
        
        - If the dof is associated to a physical DOF, the name of the component is returned.
        
        - If the dof is associated to a Lagrange multiplier DOF for a Dirichlet boundary
          condition, the name of the component which is constrained by the multiplier is
          returned, precedeed by 'LAGR:', e.g. 'LAGR:DX'.
        
        - If the dof is associated to a Lagrange multiplier DOF for a multipoint-constraint
          (MPC) implying several DOF, 'LAGR:MPC' is returned (since no component can be
          identified).
        
        Arguments:
            dof (int): Index of the dof.
            local (bool, optional): not used (default: false).
        
        Returns:
            str: component name.
        """
    def getComponentFromNode(self, node: typing.SupportsInt | typing.SupportsIndex, local: bool = False) -> list[str]:
        """
        Returns the components name associated to a node index.
        
        Arguments:
            node (int): Index of the node.
            local (bool, optional): not used (default: false).
        
        Returns:
            str: component names.
        """
    def getComponents(self) -> list[str]:
        """
        Returns all the component names assigned in the numbering.
        
        Returns:
            str: component names.
        """
    def getDOFFromNodeAndComponent(self, node: typing.SupportsInt | typing.SupportsIndex, cmp: str, local: bool = False) -> int:
        """
        Returns the DOF index associated to a node and component.
        
        Arguments:
            node (int): Index of the node.
            cmp (str): name of the component
            local (bool, optional): not used (default: false).
        
        Returns:
            int: index of the dof.
        """
    def getDictOfLagrangeDOFs(self, local: bool = False) -> dict[int, list[int]]:
        """
        Returns the Rows Associated to the first and second Lagrange Multipliers Dof
        
        Arguments:
            local (bool, optional): not used (default: false).
        
        Returns:
            [dict]: {1 : indexes of the first Lagrange multipliers dof,
                     2 : indexes of the second Lagrange multipliers dof }
        """
    def getLagrangeDOFs(self, local: bool = False) -> list[int]:
        """
        Returns the indexes of the Lagrange multipliers dof.
        
        Arguments:
            local (bool, optional): not used (default: false).
        
        Returns:
            [int]: indexes of the Lagrange multipliers dof.
        """
    def getNoGhostDOFs(self, local: bool = False) -> list[int]:
        """
        Returns the indexes of the DOFs owned locally (aka not ghost).
        
        Returns:
          int: indexes of the DOFs owned locally.
        """
    @typing.overload
    def getNodeAndComponentFromDOF(self, local: bool = False) -> list[tuple[int, str]]:
        """
        Return the list of node id and name of component for each dofs
        
        Arguments:
            local (bool, optional): not used (default: false).
        Returns:
            list[tuple[int, str]] : node id and name of component for each dofs
        """
    @typing.overload
    def getNodeAndComponentFromDOF(self, dof: typing.SupportsInt | typing.SupportsIndex, local: bool = False) -> tuple[int, str]:
        """
        Return the node id and name of component for given DOF
        
        Arguments:
            dof (int): DOF index
            local (bool, optional): not used (default: false).
        Returns:
            tuple[int, str] : node id and name of component
        """
    def getNodeFromDOF(self, dof: typing.SupportsInt | typing.SupportsIndex, local: bool = False) -> int:
        """
        Returns the node index associated to a dof index.
        
        Arguments:
            dof (int): Index of the dof.
            local (bool, optional): not used (default: false).
        
        Returns:
            int: index of the node.
        """
    def getNumberOfDOFs(self, local: bool = False) -> int:
        """
        Returns the number of DOFs.
        
        Arguments:
            local (bool, optional): not used (default: false).
        
        Returns:
            int: number of DOFs.
        """
    def getPhysicalDOFs(self, local: bool = False) -> list[int]:
        """
        Returns the indexes of the physical dof.
        
        Arguments:
            local (bool, optional): not used (default: false).
        
        Returns:
            [int]: indexes of the physical dof.
        """
    def isPhysicalDOF(self, dof: typing.SupportsInt | typing.SupportsIndex, local: bool = False) -> bool:
        """
        If the dof is associated to a physical DOF, return True
        
        If the dof is associated to a Lagrange multiplier DOF for a Dirichlet boundary
          condition, return False
        
        Arguments:
            dof (int): Index of the dof.
            local (bool, optional): not used (default: false).
        
        Returns:
            bool: True if the DOF is a physical DOF else False.
        """
    def useLagrangeDOF(self) -> bool:
        """
        Lagrange multipliers are used for BC or MPC.
        
        Returns:
            bool: *True* if used, *False* otherwise.
        """
    def useSingleLagrangeDOF(self) -> bool:
        """
        Single Lagrange multipliers are used for BC or MPC.
        
        Returns:
            bool: *True* if used, *False* otherwise.
        """
class ElementaryCharacteristics(DataStructure):
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def containsFieldOnCells(self) -> bool:
        """
        Return True if ElementaryCharacteristics contains FieldOnCells
        """
    def getMesh(self) -> BaseMesh:
        ...
    def getModel(self) -> Model:
        ...
class FiniteElementDescriptor(DataStructure):
    @typing.overload
    def __init__(self, arg0: BaseMesh) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: BaseMesh) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: FiniteElementDescriptor, arg1: collections.abc.Sequence[str]) -> None:
        ...
    @typing.overload
    def __init__(self, model: Model, groupOfCells: collections.abc.Sequence[str]) -> None:
        ...
    def getListOfGroupsOfElements(self) -> JeveuxContiguousCollection:
        ...
    def getMesh(self) -> BaseMesh:
        ...
    def getNumberOfCells(self) -> int:
        ...
    def getPhysics(self) -> int:
        ...
    def getVirtualCellsDescriptor(self) -> JeveuxContiguousCollection:
        ...
    @typing.overload
    def restrict(self, arg0: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> FiniteElementDescriptor:
        ...
    @typing.overload
    def restrict(self, arg0: collections.abc.Sequence[str]) -> FiniteElementDescriptor:
        ...
    def transferDofDescriptorFrom(self, arg0: FiniteElementDescriptor) -> None:
        ...
class FiberGeometry(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class DataField(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: str) -> None:
        ...
    def getFieldType(self) -> str:
        """
                    Get field type between "ELEM", "ELGA", "ELNO", "NOEU", "CART".
        
                    Returns:
                        str: field type
        """
class FieldOnCellsReal(DataField):
    def __add__(self, arg0: FieldOnCellsReal) -> FieldOnCellsReal:
        ...
    def __getitem__(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> float:
        ...
    def __getstate__(self) -> tuple:
        ...
    def __iadd__(self, arg0: FieldOnCellsReal) -> FieldOnCellsReal:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model, arg1: str, arg2: str) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: FiniteElementDescriptor, arg1: str, arg2: str) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: FieldOnCellsReal) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    @typing.overload
    def __init__(self, model: Model, loc: str, quantity: str, behaviour: BehaviourProperty, elem_char: ElementaryCharacteristics) -> None:
        ...
    @typing.overload
    def __init__(self, model: Model, loc: str, quantity: str, behaviour: BehaviourProperty) -> None:
        ...
    @typing.overload
    def __init__(self, model: Model, loc: str, quantity: str, elem_char: ElementaryCharacteristics) -> None:
        ...
    def __isub__(self, arg0: FieldOnCellsReal) -> FieldOnCellsReal:
        ...
    def __len__(self) -> int:
        ...
    def __mul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> FieldOnCellsReal:
        ...
    def __neg__(self) -> FieldOnCellsReal:
        ...
    def __rmul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> FieldOnCellsReal:
        ...
    def __setitem__(self, arg0: typing.SupportsInt | typing.SupportsIndex, arg1: typing.SupportsFloat | typing.SupportsIndex) -> float:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def __sub__(self, arg0: FieldOnCellsReal) -> FieldOnCellsReal:
        ...
    def asLocalization(self, loc: str) -> FieldOnCellsReal:
        """
                    Return a new field interpolated at the given localozation.
        
                    Arguments:
                        loc [str]: name of localization (ELEM, ELNO or ELGA)
        
                    Returns:
                        FieldOnCellsReal: new field with new localization.
        """
    def build(self, feds: collections.abc.Sequence[FiniteElementDescriptor] = []) -> bool:
        ...
    def checkInternalStateVariables(self, prevBehaviour: ..., currBehaviour: ..., newFEDesc: FiniteElementDescriptor) -> None:
        """
                    Check consistency of internal states variables with behaviour.
                    If you give previous behaviour, check is more precise (name of beahviour for instance)
        
                    Arguments:
                        prevBehaviour (ConstantFieldOnCellsChar16): previous behaviour
                        currBehaviour (ConstantFieldOnCellsChar16): current behaviour
                        newFEDesc (FiniteElementDescriptorPtr): new finite element descriptor
        """
    def compareShape(self, fieldModel: FieldOnCellsReal, projectOnLigrel: bool, paraName: str) -> int:
        """
                    Compare structure of field with another one and project on new model if require
        
                    Arguments:
                        fieldModel (FieldOnCellsRealPtr): field as model
                        projectOnLigrel (bool) : project field on new model (from model field)
                        paraName (string) : name of parameter to complete the new values in field
        
                    Returns:
                        iret (integer) : error code
        """
    def copy(self) -> FieldOnCellsReal:
        """
                    Return a duplicated FieldOnCellsReal as a copy
        
                    Returns:
                        FieldOnCellsReal
        """
    def dot(self, other: FieldOnCellsReal) -> float:
        """
                    Return the dot product of two fields
        
                    Arguments:
                        field (FieldOnCells): other field
        
                    Returns:
                        float: dot product
        """
    def exists(self) -> bool:
        """
                    The field exists or not ?
        
                    Returns:
                        Bool
        """
    def getComponents(self) -> list[str]:
        """
                    Get list of components
        
                    Returns:
                        list[str]: list of components
        """
    @typing.overload
    def getDescription(self) -> FiniteElementDescriptor:
        """
                    Return the descriptor associated with the FieldOnCellsReal object
        
                    Returns:
                        FiniteElementDescriptor: FiniteElementDescriptor Object
        """
    @typing.overload
    def getDescription(self) -> FiniteElementDescriptor:
        ...
    def getLocalization(self) -> str:
        """
                    Get localization between ELEM, ELNO and ELGA
        
                    Returns:
                        str: localization
        """
    def getMesh(self) -> BaseMesh:
        """
                    Return the Mesh associated with the FieldOnCellsReal object
        
                    Returns:
                        BaseMesh: Mesh object
        """
    def getNumberOfComponents(self) -> int:
        """
                    Get number of components
        
                    Returns:
                        int: number of components
        """
    def getPhysicalQuantity(self) -> str:
        """
                    Get physical quantity
        
                    Returns:
                        str: physical quantity
        """
    @typing.overload
    def getValues(self) -> JeveuxVector:
        """
                    Return a list of values as (x1, y1, z1, x2, y2, z2...)
        
                    Returns:
                        list[float]: List of values.
        """
    @typing.overload
    def getValues(self, dofs: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex] = []) -> list[float]:
        """
                    Return a list of values as (x1, y1, z1, x2, y2, z2...) corresponding to list of dofs
        
                    Arguments:
                        dofs: dofs to extract
        
                    Returns:
                        list[float]: List of values.
        """
    def norm(self, arg0: str) -> float:
        """
                    Return the euclidean norm of the field
        
                    Arguments:
                        normType (str): "NORM_1", "NORM_2", "NORM_INFINITY"
        
                    Returns:
                        float: euclidean norm
        """
    def printMedFile(self, filename: os.PathLike | str | bytes, local: bool = True, version: str = '') -> bool:
        """
                    Print the field in MED format.
        
                    Arguments:
                        filename (Path|str): Path to the file to be printed.
                        local (bool): Print local values only (relevant for ParallelMesh only,
                            default: *True*)
                        version (str): Version of MED file.
        
                    Returns:
                        bool: *True* if succeeds, *False* otherwise.
        """
    def setDescription(self, arg0: FiniteElementDescriptor) -> None:
        ...
    @typing.overload
    def setValues(self, value: typing.SupportsFloat | typing.SupportsIndex) -> None:
        """
                    Set values of the field
        
                    Arguments:
                        value (float): value to set
        """
    @typing.overload
    def setValues(self, values: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        """
                    Set values of the field
        
                    Arguments:
                        values (list[float]): list of values to set
        """
    def size(self) -> int:
        """
                    Return the size of the field
        
                    Returns:
                        int: number of element in the field
        """
    def toFieldOnNodes(self) -> ...:
        """
        Convert to FieldOnNodes
        
        Returns:
            FieldOnNodesReal: field converted
        """
    def toSimpleFieldOnCells(self) -> ...:
        """
        Convert to SimpleFieldOnNodes
        
        Returns:
            SimpleFieldOnNodesReal: field converted
        """
    def toSimpleFieldOnNodes(self) -> ...:
        """
        Convert to SimpleFieldOnNodes
        
        Returns:
            SimpleFieldOnNodesReal: field converted
        """
    def transform(self, func: typing.Any) -> FieldOnCellsReal:
        """
                    Apply a function to each value of the object.
        
                    Arguments:
                        func (*callable*): Callable Python object
        
                    Returns:
                        FieldOnCellsReal: New FieldOnCells object with the transformed values
        """
class FieldOnCellsComplex(DataField):
    def __add__(self, arg0: FieldOnCellsComplex) -> FieldOnCellsComplex:
        ...
    def __getitem__(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> complex:
        ...
    def __getstate__(self) -> tuple:
        ...
    def __iadd__(self, arg0: FieldOnCellsComplex) -> FieldOnCellsComplex:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: FiniteElementDescriptor, arg1: str, arg2: str) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: FieldOnCellsComplex) -> None:
        ...
    def __isub__(self, arg0: FieldOnCellsComplex) -> FieldOnCellsComplex:
        ...
    def __len__(self) -> int:
        ...
    def __mul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> FieldOnCellsComplex:
        ...
    def __rmul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> FieldOnCellsComplex:
        ...
    def __setitem__(self, arg0: typing.SupportsInt | typing.SupportsIndex, arg1: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex) -> complex:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def __sub__(self, arg0: FieldOnCellsComplex) -> FieldOnCellsComplex:
        ...
    def build(self, feds: collections.abc.Sequence[FiniteElementDescriptor] = []) -> bool:
        ...
    def copy(self) -> FieldOnCellsComplex:
        ...
    def getDescription(self) -> FiniteElementDescriptor:
        ...
    def getLocalization(self) -> str:
        """
                    Get localization between ELEM, ELNO and ELGA
        
                    Returns:
                        str: localization
        """
    def getMesh(self) -> BaseMesh:
        """
                    Return the Mesh associated with the FieldOnCellsReal object
        
                    Returns:
                        BaseMesh: Mesh object
        """
    def getPhysicalQuantity(self) -> str:
        """
                    Get physical quantity
        
                    Returns:
                        str: physical quantity
        """
    @typing.overload
    def getValues(self) -> JeveuxVector:
        """
                    Return a list of values as (x1, y1, z1, x2, y2, z2...)
        
                    Returns:
                        list[complex]: List of values.
        """
    @typing.overload
    def getValues(self, dofs: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex] = []) -> list[complex]:
        """
                    Return a list of values as (x1, y1, z1, x2, y2, z2...) corresponding to list of dofs
        
                    Arguments:
                        dofs: dofs to extract
        
                    Returns:
                        list[complex]: List of values.
        """
    def printMedFile(self, filename: os.PathLike | str | bytes, local: bool = True, version: str = '') -> bool:
        """
                    Print the field in MED format.
        
                    Arguments:
                        filename (Path|str): Path to the file to be printed.
                        local (bool): Print local values only (relevant for ParallelMesh only,
                            default: *True*)
                        version (str): Version of MED file.
        
                    Returns:
                        bool: *True* if succeeds, *False* otherwise.
        """
    def setDescription(self, arg0: FiniteElementDescriptor) -> None:
        ...
    @typing.overload
    def setValues(self, value: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex) -> None:
        """
                    Set values of the field
        
                    Arguments:
                        value (complex): value to set
        """
    @typing.overload
    def setValues(self, values: collections.abc.Sequence[complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex]) -> None:
        """
                    Set values of the field
        
                    Arguments:
                        values (list[complex]): list of values to set
        """
    def size(self) -> int:
        """
                    Return the size of the field
        
                    Returns:
                        int: number of element in the field
        """
    def toFieldOnNodes(self) -> ...:
        """
        Convert to FieldOnNodes
        
        Returns:
            FieldOnCellsComplex: field converted
        """
    def toSimpleFieldOnCells(self) -> ...:
        """
        Convert to SimpleFieldOnCells
        
        Returns:
            SimpleFieldOnCellsComplex: field converted
        """
    def transform(self, func: typing.Any) -> FieldOnCellsComplex:
        """
                    Apply a function to each value of the object.
        
                    Arguments:
                        func (*callable*): Callable Python object
        
                    Returns:
                        FieldOnCellsComplex: New FieldOnCells object with the transformed values
        """
class FieldOnCellsLong(DataField):
    def __add__(self, arg0: FieldOnCellsLong) -> FieldOnCellsLong:
        ...
    def __getitem__(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> int:
        ...
    def __getstate__(self) -> tuple:
        ...
    def __iadd__(self, arg0: FieldOnCellsLong) -> FieldOnCellsLong:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: FieldOnCellsLong) -> None:
        ...
    def __isub__(self, arg0: FieldOnCellsLong) -> FieldOnCellsLong:
        ...
    def __len__(self) -> int:
        ...
    def __mul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> FieldOnCellsLong:
        ...
    def __rmul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> FieldOnCellsLong:
        ...
    def __setitem__(self, arg0: typing.SupportsInt | typing.SupportsIndex, arg1: typing.SupportsInt | typing.SupportsIndex) -> int:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def __sub__(self, arg0: FieldOnCellsLong) -> FieldOnCellsLong:
        ...
    def build(self, feds: collections.abc.Sequence[FiniteElementDescriptor] = []) -> bool:
        ...
    def copy(self) -> FieldOnCellsLong:
        ...
    def getDescription(self) -> FiniteElementDescriptor:
        ...
    def getMesh(self) -> BaseMesh:
        """
                    Return the Mesh associated with the FieldOnCellsReal object
        
                    Returns:
                        BaseMesh: Mesh object
        """
    @typing.overload
    def getValues(self) -> JeveuxVector:
        """
                    Return a list of values as (x1, y1, z1, x2, y2, z2...)
        
                    Returns:
                        list[int]: List of values.
        """
    @typing.overload
    def getValues(self, dofs: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex] = []) -> list[int]:
        """
                    Return a list of values as (x1, y1, z1, x2, y2, z2...) corresponding to list of dofs
        
                    Arguments:
                        dofs: dofs to extract
        
                    Returns:
                        list[int]: List of values.
        """
    def printMedFile(self, filename: os.PathLike | str | bytes, local: bool = True, version: str = '') -> bool:
        """
                    Print the field in MED format.
        
                    Arguments:
                        filename (Path|str): Path to the file to be printed.
                        local (bool): Print local values only (relevant for ParallelMesh only,
                            default: *True*)
                        version (str): Version of MED file.
        
                    Returns:
                        bool: *True* if succeeds, *False* otherwise.
        """
    def setDescription(self, arg0: FiniteElementDescriptor) -> None:
        ...
    @typing.overload
    def setValues(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
                    Set values of the field
        
                    Arguments:
                        value (complex): value to set
        """
    @typing.overload
    def setValues(self, values: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> None:
        """
                    Set values of the field
        
                    Arguments:
                        values (list[complex]): list of values to set
        """
    def size(self) -> int:
        """
                    Return the size of the field
        
                    Returns:
                        int: number of element in the field
        """
class FieldOnCellsChar8(DataField):
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: FieldOnCellsChar8) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def build(self, feds: collections.abc.Sequence[FiniteElementDescriptor] = []) -> bool:
        ...
    def getDescription(self) -> FiniteElementDescriptor:
        """
                    Return the description associated with the FieldOnCellsChar8 object
        
                    Returns:
                        FiniteElementDescriptor: FiniteElementDescriptor Object
        """
    def getMesh(self) -> BaseMesh:
        """
                    Return the Mesh associated with the FieldOnCellsChar8 object
        
                    Returns:
                        BaseMesh: Mesh object
        """
    def setDescription(self, arg0: FiniteElementDescriptor) -> None:
        ...
class FieldOnNodesReal(DataField):
    def __add__(self, arg0: FieldOnNodesReal) -> FieldOnNodesReal:
        ...
    def __getitem__(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> float:
        ...
    def __getstate__(self) -> tuple:
        ...
    def __iadd__(self, arg0: FieldOnNodesReal) -> FieldOnNodesReal:
        ...
    def __imul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> FieldOnNodesReal:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: FieldOnNodesReal) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: BaseDOFNumbering) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: EquationNumbering) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    @typing.overload
    def __init__(self, mesh: BaseMesh, quantity: str, cmps: collections.abc.Sequence[str]) -> None:
        ...
    @typing.overload
    def __init__(self, mesh: BaseMesh, quantity: str, values: collections.abc.Mapping[str, typing.SupportsFloat | typing.SupportsIndex], groupsOfNodes: collections.abc.Sequence[str] = [], groupsOfCells: collections.abc.Sequence[str] = []) -> None:
        ...
    def __isub__(self, arg0: FieldOnNodesReal) -> FieldOnNodesReal:
        ...
    @typing.overload
    def __itruediv__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> FieldOnNodesReal:
        ...
    @typing.overload
    def __itruediv__(self, arg0: FieldOnNodesReal) -> FieldOnNodesReal:
        ...
    def __mul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> FieldOnNodesReal:
        ...
    def __neg__(self) -> FieldOnNodesReal:
        ...
    def __rmul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> FieldOnNodesReal:
        ...
    def __setitem__(self, arg0: typing.SupportsInt | typing.SupportsIndex, arg1: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def __sub__(self, arg0: FieldOnNodesReal) -> FieldOnNodesReal:
        ...
    def __truediv__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> FieldOnNodesReal:
        ...
    def _restrict(self, cmps: collections.abc.Sequence[str] = [], groupsOfNodes: collections.abc.Sequence[str] = [], same_rank: typing.SupportsInt | typing.SupportsIndex = ...) -> FieldOnNodesReal:
        """
                    Return a new field restricted to the list of components and groups of nodes given
        
                    Arguments:
                        cmps[list[str]]: filter on list of components
                        If empty, all components are used
                        groupsOfNodes[list[str]]: filter on list of groups of nodes (default=" ").
                        If empty, the full mesh is used
                        same_rank : - None: keep all nodes (default: None)
                                    - True: keep the nodes which are owned by the current MPI-rank
                                    - False: keep the nodes which are not owned by the current MPI-rank
        
                    Returns:
                        FieldOnNodesReal: field restricted.
        """
    def applyLagrangeScaling(self, scaling: typing.SupportsFloat | typing.SupportsIndex) -> None:
        """
                    Multiply in-place the Lagrange multipliers DOFs by the scaling value
        
                    Arguments:
                        scaling (float): scaling velue
        """
    def asPhysicalQuantity(self, physQuantity: str, map_cmps: collections.abc.Mapping[str, str]) -> FieldOnNodesReal:
        """
                    Return a new field with a new physical quantity and renamed components.
        
                    Arguments:
                        physQuantity [str]: name of the new physical quantity
                        map_cmps[dict[str, str]]: dict to rename components
                        (only renamed component will be keeped)
        
                    Returns:
                        FieldOnNodesReal: field with name physical quantity.
        """
    def build(self, mesh: BaseMesh = None) -> bool:
        ...
    def copy(self) -> FieldOnNodesReal:
        ...
    def copyUsingDescription(self, desc: EquationNumbering, warn: bool = True) -> FieldOnNodesReal:
        """
                    Return a new field using the description.
                    Be careful, Lagrange DOFs are set to zero. Moreover, components that are
                    not present in the field are also set to zero in the output field.
        
                    Arguments:
                        desc [EquationNumbering]: description of equations
                        warn [bool]: If set to true, raises a warning if values are set to zero
        
                    Returns:
                        FieldOnNodesReal: field using new description.
        """
    def dot(self, other: FieldOnNodesReal) -> float:
        """
                    Return the dot product of two fields
        
                    Arguments:
                        other (FieldOnNodes): other field
        
                    Returns:
                        float: dot product
        """
    def fromPetsc(self, vec: vec, scaling: typing.SupportsFloat | typing.SupportsIndex = 1.0, local: bool = False) -> FieldOnNodesReal:
        """
                    Import a PETSc vector into the field.
        
                    Arguments:
                        vec (Vec): The PETSc vector
                        scaling (float) : The scaling of the Lagrange DOFs
                        local (bool) : Only import the dof that are local to the subdomain
        """
    def getComponents(self) -> list[str]:
        """
                    Get list of components
        
                    Returns:
                        list[str]: list of components
        """
    def getDescription(self) -> EquationNumbering:
        ...
    def getImaginaryPart(self) -> FieldOnNodesReal:
        """
        Extract the imaginary part of the real field (a 0-filled field is produced)
        
        Returns:
            FieldOnNodesReal: imaginary part
        """
    def getLocalization(self) -> str:
        """
                    Get localization = NOEU
        
                    Returns:
                        str: "NOEU"
        """
    @typing.overload
    def getMesh(self) -> BaseMesh:
        ...
    @typing.overload
    def getMesh(self) -> BaseMesh:
        ...
    def getNumberOfComponents(self) -> int:
        """
                    Get number of components
        
                    Returns:
                        int: number of components
        """
    def getPhysicalQuantity(self) -> str:
        ...
    def getRealPart(self) -> FieldOnNodesReal:
        """
        Extract the real part of the real field (the field is duplicated)
        
        Returns:
            FieldOnNodesReal: real part
        """
    @typing.overload
    def getValues(self) -> JeveuxVector:
        """
                    Return a list of values as (x1, y1, z1, x2, y2, z2...)
        
                    Returns:
                        list[float]: List of values.
        """
    @typing.overload
    def getValues(self, cmps: collections.abc.Sequence[str] = [], groupsOfNodes: collections.abc.Sequence[str] = []) -> list[float]:
        """
                    Return a list of values as (x1, y1, z1, x2, y2, z2...)
        
                    Arguments:
                        cmps[list[str]]: filter on list of components
                        groupsOfNodes[list[str]]: filter on list of groups of nodes (default=" ").
                        If empty, the full mesh is used
        
                    Returns:
                        list[double]: List of values.
        """
    @typing.overload
    def getValues(self, dofs: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex] = []) -> list[float]:
        """
                    Return a list of values as (x1, y1, z1, x2, y2, z2...) corresponding to list of dofs
        
                    Arguments:
                        dofs: dofs to extract
        
                    Returns:
                        list[double]: List of values.
        """
    def norm(self, normType: str = 'NORM_INFINITY', list_cmp: collections.abc.Sequence[str] = []) -> float:
        """
                    Return the euclidean norm of the field
        
                    Arguments:
                        normType (str): "NORM_1", "NORM_2", "NORM_INFINITY" (default: "NORM_INFINITY")
                        list_cmp (list[str]) : list of components used to compute norm (default: all)
        
                    Returns:
                        float: euclidean norm
        """
    def printMedFile(self, fileName: os.PathLike | str | bytes, local: bool = True, version: str = '') -> bool:
        ...
    def scale(self, vect: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> FieldOnNodesReal:
        """
                    Scale in-place the field by a diagonal matrix stored as an array
        
                    Arguments:
                        vect (float): diagonal matrix stored as an array
        """
    def setDescription(self, arg0: EquationNumbering) -> None:
        ...
    def setMesh(self, arg0: BaseMesh) -> None:
        ...
    @typing.overload
    def setValues(self, value: typing.SupportsFloat | typing.SupportsIndex) -> None:
        """
                    Set values of the field
        
                    Arguments:
                        value (float): value to set
        """
    @typing.overload
    def setValues(self, values: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        """
                    Set values of the field
        
                    Arguments:
                        values (list[float]): list of values to set
        """
    @typing.overload
    def setValues(self, value: collections.abc.Mapping[str, typing.SupportsFloat | typing.SupportsIndex], groupsOfNodes: collections.abc.Sequence[str] = []) -> None:
        """
                    Set values of the field where components and values are given as a dict.
                    If the component is not present in the field then it is discarded
                    Example: { "X1" : 0.0, "X3" : 0.0 }
        
                    Arguments:
                        value (dict[str, float]): dict of values to set (key: str, value: float)
                        groupsOfNodes (list[str]): list of groups. If empty, the full mesh is considered
        """
    def size(self) -> int:
        """
                    Return the size of the field
        
                    Returns:
                        int: number of element in the field
        """
    def toFieldOnCells(self, fed: FiniteElementDescriptor, loc: str) -> FieldOnCellsReal:
        """
                    Converts to FieldOnCells
        
                    Arguments:
                        fed [FiniteElementDescriptor]: finite element descriptor
                        loc [str] : name of localization like 'ELGA'.
        
                    Returns:
                        FieldOnCellsReal: field converted.
        """
    def toSimpleFieldOnNodes(self) -> ...:
        """
        Convert to SimpleFieldOnNodes
        
        Returns:
            SimpleFieldOnNodesReal: field converted
        """
    def transferFromConnectionToParallelMesh(self, arg0: BaseMesh) -> FieldOnNodesReal:
        """
                    Transfer FieldOnNodes from a ConnectionMesh to a ParallelMesh
        
                    Arguments:
                        mesh [Mesh]: the target mesh
        
                    Returns:
                        FieldOnNodesReal: transfered field
        """
    def transfertToConnectionMesh(self, arg0: ConnectionMesh) -> FieldOnNodesReal:
        """
        Transfer SimpleFieldOnNodes to a ConnectionMesh
        
        Returns:
            FieldOnNodesReal: transfered field
        """
    def transform(self, func: typing.Any) -> FieldOnNodesReal:
        """
                    Apply a function to each value of the object.
        
                    Arguments:
                        func (*callable*): Callable Python object
        
                    Returns:
                        FieldOnNodesReal: New FieldOnNodes object with the transformed values
        """
    def updateGhostValues(self) -> FieldOnNodesReal:
        """
                    Communicates the values of the ghost DOFs on a FieldOnNodes.
        """
    def updateValuePointers(self) -> None:
        ...
class FieldOnNodesComplex(DataField):
    def __getitem__(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> complex:
        ...
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: FieldOnNodesComplex) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: BaseDOFNumbering) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: EquationNumbering) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    def __setitem__(self, arg0: typing.SupportsInt | typing.SupportsIndex, arg1: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def _restrict(self, cmps: collections.abc.Sequence[str] = [], groupsOfNodes: collections.abc.Sequence[str] = [], same_rank: typing.SupportsInt | typing.SupportsIndex = ...) -> FieldOnNodesComplex:
        """
                    Return a new field restricted to the list of components and groups of nodes given
        
                    Arguments:
                        cmps[list[str]]: filter on list of components
                        If empty, all components are used
                        groupsOfNodes[list[str]]: filter on list of groups of nodes (default=" ").
                        If empty, the full mesh is used
                        same_rank : - None: keep all nodes (default: None)
                                    - True: keep the nodes which are owned by the current MPI-rank
                                    - False: keep the nodes which are not owned by the current MPI-rank
        
                    Returns:
                        FieldOnNodesComplex: field restricted.
        """
    def build(self, mesh: BaseMesh = None) -> bool:
        ...
    def dot(self, other: FieldOnNodesComplex) -> complex:
        """
                    Return the dot product of two complex fields
        
                    Arguments:
                        other (FieldOnNodes): other field
        
                    Returns:
                        complex: dot product
        """
    def getComponents(self) -> list[str]:
        """
                    Get list of components
        
                    Returns:
                        list[str]: list of components
        """
    def getDescription(self) -> EquationNumbering:
        ...
    def getImaginaryPart(self) -> FieldOnNodesReal:
        """
        Extract the imaginary part of the complex field
        
        Returns:
            FieldOnNodesReal: imaginary part
        """
    def getLocalization(self) -> str:
        """
                    Get localization = NOEU
        
                    Returns:
                        str: "NOEU"
        """
    @typing.overload
    def getMesh(self) -> BaseMesh:
        ...
    @typing.overload
    def getMesh(self) -> BaseMesh:
        ...
    def getNumberOfComponents(self) -> int:
        """
                    Get number of components
        
                    Returns:
                        int: number of components
        """
    def getPhysicalQuantity(self) -> str:
        ...
    def getRealPart(self) -> FieldOnNodesReal:
        """
        Extract the real part of the complex field
        
        Returns:
            FieldOnNodesReal: real part
        """
    @typing.overload
    def getValues(self) -> JeveuxVector:
        """
                    Return a list of values as (x1, y1, z1, x2, y2, z2...)
        
                    Returns:
                        list[complex]: List of values.
        """
    @typing.overload
    def getValues(self, cmps: collections.abc.Sequence[str] = [], groupsOfNodes: collections.abc.Sequence[str] = []) -> list[complex]:
        """
                    Return a list of values as (x1, y1, z1, x2, y2, z2...)
        
                    Arguments:
                        cmps[list[str]]: filter on list of components
                        groupsOfNodes[list[str]]: filter on list of groups of nodes (default=" ").
                        If empty, the full mesh is used
        
                    Returns:
                        list[complex]: List of values.
        """
    @typing.overload
    def getValues(self, dofs: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex] = []) -> list[complex]:
        """
                    Return a list of values as (x1, y1, z1, x2, y2, z2...) corresponding to list of dofs
        
                    Arguments:
                        dofs: dofs to extract
        
                    Returns:
                        list[complex]: List of values.
        """
    def norm(self, normType: str = 'NORM_INFINITY', list_cmp: collections.abc.Sequence[str] = []) -> float:
        """
                    Return the euclidean norm of the field
        
                    Arguments:
                        normType (str): "NORM_1", "NORM_2", "NORM_INFINITY" (default: "NORM_INFINITY")
                        list_cmp (list[str]) : list of components used to compute norm (default: all)
        
                    Returns:
                        float: euclidean norm
        """
    def printMedFile(self, fileName: os.PathLike | str | bytes, local: bool = True, version: str = '') -> bool:
        ...
    def scale(self, vect: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> FieldOnNodesComplex:
        """
                    Scale in-place the field by a diagonal matrix stored as an array
        
                    Arguments:
                        vect (float): diagonal matrix stored as an array
        """
    def setDescription(self, arg0: EquationNumbering) -> None:
        ...
    def setMesh(self, arg0: BaseMesh) -> None:
        ...
    @typing.overload
    def setValues(self, value: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex) -> None:
        """
                    Set values of the field
        
                    Arguments:
                        value (complex): value to set
        """
    @typing.overload
    def setValues(self, values: collections.abc.Sequence[complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex]) -> None:
        """
                    Set values of the field
        
                    Arguments:
                        values (list[complex]): list of values to set
        """
    def toSimpleFieldOnNodes(self) -> ...:
        """
        Convert to SimpleFieldOnNodes
        
        Returns:
            SimpleFieldOnNodesComplex: field converted
        """
    def transform(self, func: typing.Any) -> FieldOnNodesComplex:
        """
                    Apply a function to each value of the object.
        
                    Arguments:
                        func (*callable*): Callable Python object
        
                    Returns:
                        FieldOnNodesComplex: New FieldOnNodes object with the transformed values
        """
    def updateValuePointers(self) -> None:
        ...
class FieldOnNodesLong(DataField):
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: FieldOnNodesLong) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: BaseDOFNumbering) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def build(self, mesh: BaseMesh = None) -> bool:
        ...
    def getDescription(self) -> EquationNumbering:
        ...
    def getMesh(self) -> BaseMesh:
        ...
    def setDescription(self, arg0: EquationNumbering) -> None:
        ...
    def setMesh(self, arg0: BaseMesh) -> None:
        ...
class FieldOnNodesChar8(DataField):
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: FieldOnNodesChar8) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: BaseDOFNumbering) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def build(self, mesh: BaseMesh = None) -> bool:
        ...
    def getDescription(self) -> EquationNumbering:
        ...
    def getMesh(self) -> BaseMesh:
        ...
    def setDescription(self, arg0: EquationNumbering) -> None:
        ...
    def setMesh(self, arg0: BaseMesh) -> None:
        ...
class ConstantFieldValuesReal:
    def getValues(self) -> list[float]:
        """
                    Return the field values
        
                    Returns:
                        list[float]: List of values
        """
class ConstantFieldOnCellsReal(DataField):
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self, arg0: BaseMesh) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def getMesh(self) -> BaseMesh:
        ...
    def getValues(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> ConstantFieldValuesReal:
        """
                    Return the field values
        
                    Returns:
                        list[float]: List of values
        """
    def setValueOnCells(self, arg0: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], arg1: collections.abc.Sequence[str], arg2: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> bool:
        ...
    def size(self) -> int:
        """
                    Return the size of field
        
                    Returns:
                        int: size of field
        """
    @typing.overload
    def toSimpleFieldOnCells(self, arg0: ...) -> ...:
        """
        Convert to SimpleFieldOnCells
        
        Returns:
            SimpleFieldOnCellsReal: field converted
        """
    @typing.overload
    def toSimpleFieldOnCells(self) -> ...:
        """
        Convert to a SimpleFieldOnCells on cells (ELEM)
        
        Returns:
            SimpleFieldOnCellsReal: field converted
        """
class ConstantFieldOnCellsChar16(DataField):
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self, arg0: BaseMesh) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def getMesh(self) -> BaseMesh:
        ...
class ConstantFieldOnCellsLong(DataField):
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self, arg0: BaseMesh) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def getMesh(self) -> BaseMesh:
        ...
class SimpleFieldOnCellsReal(DataField):
    def __getitem__(self, arg0: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> float:
        ...
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self, mesh: BaseMesh) -> None:
        ...
    @typing.overload
    def __init__(self, mesh: BaseMesh, loc: str, quantity: str, cmps: collections.abc.Sequence[str]) -> None:
        ...
    @typing.overload
    def __init__(self, mesh: BaseMesh, loc: str, quantity: str, cmps: collections.abc.Sequence[str], prol_zero: bool) -> None:
        ...
    @typing.overload
    def __init__(self, mesh: BaseMesh, loc: str, quantity: str, cmps: collections.abc.Sequence[str], nbPoints: typing.SupportsInt | typing.SupportsIndex, nbSubPoints: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    @typing.overload
    def __init__(self, mesh: BaseMesh, loc: str, quantity: str, cmps: collections.abc.Sequence[str], nbPoints: typing.SupportsInt | typing.SupportsIndex, nbSubPoints: typing.SupportsInt | typing.SupportsIndex, prol_zero: bool) -> None:
        ...
    @typing.overload
    def __init__(self, mesh: BaseMesh, loc: str, quantity: str, cmps: collections.abc.Sequence[str], nbPoints: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], nbSubPoints: typing.SupportsInt | typing.SupportsIndex, prol_zero: bool) -> None:
        ...
    @typing.overload
    def __init__(self, mesh: BaseMesh, loc: str, quantity: str, cmps: collections.abc.Sequence[str], nbPoints: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], nbSubPoints: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], prol_zero: bool) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    def __setitem__(self, arg0: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], arg1: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def allocate(self, loc: str, quantity: str, cmps: collections.abc.Sequence[str], nbPG: typing.SupportsInt | typing.SupportsIndex, nbSP: typing.SupportsInt | typing.SupportsIndex = 1, zero: bool = False) -> None:
        """
                    Allocate the field.
        
                    Arguments:
                        loc [str]: localization like 'ELEM'
                        quantity [str]: physical quantity like 'DEPL_R'
                        cmps [list[str]]: list of components.
                        nbPG [int]: number of Gauss Point by cell
                        nbSP [int]: number of sub-point by point.
        """
    def asPhysicalQuantity(self, physQuantity: str, map_cmps: collections.abc.Mapping[str, str]) -> SimpleFieldOnCellsReal:
        """
                    Return a new field with a new physical quantity and renamed components.
        
                    Arguments:
                        physQuantity [str]: name of the new physical quantity
                        map_cmps [dict[str, str]]: dict to rename components
                        (only renamed component will be keeped)
        
                    Returns:
                        SimpleFieldOnCellsReal: field with name physical quantity.
        """
    def getCellsWithValues(self) -> list[int]:
        """
        Returns the list of cells where the field is defined.
        
        Returns:
            tuple (int): Indexes of cells where the field is defined.
        """
    def getComponent(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> str:
        ...
    def getComponents(self) -> list[str]:
        ...
    def getComponentsName2Index(self) -> dict[str, int]:
        ...
    def getLocalization(self) -> str:
        ...
    def getMaxNumberOfPoints(self) -> int:
        ...
    def getMaxNumberOfSubPoints(self) -> int:
        ...
    def getMesh(self) -> BaseMesh:
        """
        Returns base mesh
        """
    def getNumberOfCells(self) -> int:
        ...
    def getNumberOfComponents(self) -> int:
        ...
    def getNumberOfComponentsForSubpointsOfCell(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> int:
        ...
    def getNumberOfPointsOfCell(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> int:
        ...
    def getNumberOfSubPointsOfCell(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> int:
        ...
    def getOption(self) -> str:
        """
        Return the option that built the field on cells this field comes from.
        
        Returns:
            str: Name of the option, empty if unknown (field created directly).
        """
    def getParameter(self) -> str:
        """
        Return the parameter of the option that built the field on cells this field comes from.
        
        Returns:
            str: Name of the parameter, empty if unknown.
        """
    def getPhysicalQuantity(self) -> str:
        ...
    def getValue(self, ima: typing.SupportsInt | typing.SupportsIndex, icmp: typing.SupportsInt | typing.SupportsIndex, ipt: typing.SupportsInt | typing.SupportsIndex, ispt: typing.SupportsInt | typing.SupportsIndex = 0) -> float:
        """
        Returns the value of the `icmp` component of the field on the `ima` cell,
        at the `ipt` point, at the `ispt` sub-point.
        
        Args:
            ima  (int): Index of cells.
            icmp (int): Index of component.
            ipt  (int): Index of point.
            ispt (int): Index of sub-point (default = 0).
        
        Returns:
            float: Value of field at *ima*, of *icmp*, at *ipt*, at *ispt*;
                     NaN if the position is not allocated.
        """
    @typing.overload
    def getValuesWithDescription(self, cmps: collections.abc.Sequence[str], cells: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> tuple[list[float], tuple[list[int], list[str], list[int], list[int]]]:
        """
        Returns values and description corresponding to given cmp and given cells
        
        Arguments:
            cmps (list[str]): components to extract.
            cells (list[int]): list of cells.
        
        Returns:
            values[list[double],
            tuple[cells[list[int]], cmps[list[int]]  points[list[int]], subpoints[list[int]]]
        """
    @typing.overload
    def getValuesWithDescription(self, cmps: collections.abc.Sequence[str] = [], cells: collections.abc.Sequence[str] = []) -> tuple[list[float], tuple[list[int], list[str], list[int], list[int]]]:
        """
        Returns values and description corresponding to given cmp and given cells
        
        Arguments:
            cmps (list[str]): components to extract.
            groupsOfCells (list[str]): list of groups of cells to use.
        
        Returns:
            values[list[double],
            tuple[cells[list[int]], cmps[list[int]]  points[list[int]], subpoints[list[int]]]
        """
    @typing.overload
    def hasValue(self, ima: typing.SupportsInt | typing.SupportsIndex, icmp: typing.SupportsInt | typing.SupportsIndex, ipt: typing.SupportsInt | typing.SupportsIndex, ispt: typing.SupportsInt | typing.SupportsIndex = 0) -> bool:
        """
        Returns True  if the value of the `icmp` component of the field on the `ima` cell,
        at the `ipt` point, at the `ispt` sub-point is affected.
        
        Args:
            ima  (int): Index of cells.
            icmp (int): Index of component.
            ipt  (int): Index of point.
            ispt (int): Index of sub-point (default = 0).
        
        Returns:
            bool: True  if the value is affected
        """
    @typing.overload
    def hasValue(self, ima: typing.SupportsInt | typing.SupportsIndex, cmp: str, ipt: typing.SupportsInt | typing.SupportsIndex, ispt: typing.SupportsInt | typing.SupportsIndex = 0) -> bool:
        """
        Returns True  if the value of the `icmp` component of the field on the `ima` cell,
        at the `ipt` point, at the `ispt` sub-point is affected.
        
        Args:
            ima  (int): Index of cells.
            cmp (str): name of component.
            ipt  (int): Index of point.
            ispt (int): Index of sub-point (default = 0).
        
        Returns:
            bool: True  if the value is affected
        """
    def norm(self, arg0: str) -> float:
        """
                    Return the norm of the field
        
                    Arguments:
                        normType (str): "NORM_1", "NORM_2", "NORM_INFINITY"
        
                    Returns:
                        float: norm
        """
    def restrict(self, cmps: collections.abc.Sequence[str] = [], groupsOfCells: collections.abc.Sequence[str] = []) -> SimpleFieldOnCellsReal:
        """
                    Return a new field restricted to the list of components and groups of cells given
        
                    Arguments:
                        cmps[list[str]]: filter on list of components
                        If empty, all components are used
                        groupsOfCells[list[str]]: filter on list of groups of cells (default=" ").
                        If empty, the full mesh is used
        
                    Returns:
                        SimpleFieldOnCellsReal: field restricted.
        """
    @typing.overload
    def setValue(self, ima: typing.SupportsInt | typing.SupportsIndex, icmp: typing.SupportsInt | typing.SupportsIndex, ipt: typing.SupportsInt | typing.SupportsIndex, ispt: typing.SupportsInt | typing.SupportsIndex, val: typing.SupportsFloat | typing.SupportsIndex) -> None:
        """
        Set the value of the `icmp` component of the field on the `ima` cell,
        at the `ipt` point, at the `ispt` sub-point.
        
        Args:
            ima  (int): Index of cells.
            icmp (int): Index of component.
            ipt  (int): Index of point.
            ispt (int): Index of sub-point.
            val (float) : value to set
        """
    @typing.overload
    def setValue(self, ima: typing.SupportsInt | typing.SupportsIndex, icmp: typing.SupportsInt | typing.SupportsIndex, ipt: typing.SupportsInt | typing.SupportsIndex, val: typing.SupportsFloat | typing.SupportsIndex) -> None:
        """
        Set the value of the `icmp` component of the field on the `ima` cell,
        at the `ipt` point, at the `ispt=0` sub-point.
        
        Args:
            ima  (int): Index of cells.
            icmp (int): Index of component.
            ipt  (int): Index of point.
            val (float) : value to set
        """
    @typing.overload
    def setValues(self, cells: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], cmps: collections.abc.Sequence[str], npg: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], spt: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], values: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        """
                    Set values for a given list of tuple (cell, cmp, ipg, isp, value).
                    Each value of the tuple is given as a separated list.
        
                    Arguments:
                        cells (list[int]): list of cells.
                        cmps (list[str)]: list of components
                        npg (list[int]): list of point
                        spt (list[int]): list of sub-point
                        values (list[float]): list of values to set.
        """
    @typing.overload
    def setValues(self, values: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        """
                     Set values for each cells and components as (cell_0_val_0, cell_0_val_1, ...)
        
                    Arguments:
                        values (list[float]): list of values to set.
        """
    def toConstantFieldOnCells(self) -> ConstantFieldOnCellsReal:
        """
                    Converts a field on cells (ELEM) to a constant field on cells (CARTE)
        
                    Returns:
                        ConstantFieldOnCellsReal: field converted.
        """
    def toFieldOnCells(self, fed: FiniteElementDescriptor, option: str = '', nompar: str = '', zeroExtension: bool = True) -> FieldOnCellsReal:
        """
                    Converts to FieldOnCells
        
                    Arguments:
                        fed [FiniteElementDescriptor]: finite element descriptor
                        option [str]: name of option like TOU_INI_ELGA (default: the option that
                            built the field on cells this field comes from if known, see getOption,
                            otherwise TOU_INI_ELGA/ELNO/ELEM)
                        nompar [str]: name of parameter like PDEPL_R (default: the parameter of this
                            option, see getParameter)
                        zeroExtension [bool]: true if field could be extended to zero (default: True)
        
                    Returns:
                        FieldOnCellsReal: field converted.
        """
    def toFieldOnNodes(self) -> FieldOnNodesReal:
        """
        Convert to FieldOnNodes
        
        Returns:
            FieldOnNodesReal: field converted
        """
    def toSimpleFieldOnNodes(self) -> ...:
        """
        Convert to SimpleFieldOnNodes
        
        Returns:
            SimpleFieldOnNodesReal: field converted
        """
    def updateValuePointers(self) -> None:
        ...
class SimpleFieldOnCellsComplex(DataField):
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self, mesh: BaseMesh) -> None:
        ...
    @typing.overload
    def __init__(self, mesh: BaseMesh, loc: str, quantity: str, cmps: collections.abc.Sequence[str], nbPoints: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], nbSubPoints: typing.SupportsInt | typing.SupportsIndex, prol_zero: bool) -> None:
        ...
    @typing.overload
    def __init__(self, mesh: BaseMesh, loc: str, quantity: str, cmps: collections.abc.Sequence[str], nbPoints: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], nbSubPoints: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], prol_zero: bool) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def getComponents(self) -> list[str]:
        ...
    def getLocalization(self) -> str:
        ...
    def getMaxNumberOfPoints(self) -> int:
        ...
    def getMaxNumberOfSubPoints(self) -> int:
        ...
    def getMesh(self) -> BaseMesh:
        ...
    def getNumberOfComponents(self) -> int:
        ...
    def getOption(self) -> str:
        """
        Return the option that built the field on cells this field comes from.
        
        Returns:
            str: Name of the option, empty if unknown (field created directly).
        """
    def getParameter(self) -> str:
        """
        Return the parameter of the option that built the field on cells this field comes from.
        
        Returns:
            str: Name of the parameter, empty if unknown.
        """
    def getPhysicalQuantity(self) -> str:
        ...
    def toFieldOnCells(self, fed: FiniteElementDescriptor, option: str = '', nompar: str = '', zeroExtension: bool = True) -> FieldOnCellsComplex:
        """
                    Converts to FieldOnCells
        
                    Arguments:
                        fed [FiniteElementDescriptor]: finite element descriptor
                        option [str]: name of option like TOU_INI_ELGA (default: the option that
                            built the field on cells this field comes from if known, see getOption,
                            otherwise TOU_INI_ELGA/ELNO/ELEM)
                        nompar [str]: name of parameter like PDEPL_R (default: the parameter of this
                            option, see getParameter)
                        zeroExtension [bool]: true if field could be extended to zero (default: True)
        
                    Returns:
                        FieldOnCellsComplex: field converted.
        """
    def updateValuePointers(self) -> None:
        ...
class SimpleFieldOnNodesReal(DataField):
    @typing.overload
    def __getitem__(self, arg0: tuple[typing.SupportsInt | typing.SupportsIndex, typing.SupportsInt | typing.SupportsIndex]) -> float:
        ...
    @typing.overload
    def __getitem__(self, arg0: tuple[typing.SupportsInt | typing.SupportsIndex, str]) -> float:
        ...
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self, mesh: BaseMesh) -> None:
        ...
    @typing.overload
    def __init__(self, mesh: BaseMesh, quantity: str, cmps: collections.abc.Sequence[str]) -> None:
        ...
    @typing.overload
    def __init__(self, mesh: BaseMesh, quantity: str, cmps: collections.abc.Sequence[str], prol_zero: bool) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    @typing.overload
    def __setitem__(self, arg0: tuple[typing.SupportsInt | typing.SupportsIndex, typing.SupportsInt | typing.SupportsIndex], arg1: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    @typing.overload
    def __setitem__(self, arg0: tuple[typing.SupportsInt | typing.SupportsIndex, str], arg1: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def _restrict(self, cmps: collections.abc.Sequence[str] = [], groupsOfNodes: collections.abc.Sequence[str] = [], same_rank: typing.SupportsInt | typing.SupportsIndex = ...) -> SimpleFieldOnNodesReal:
        """
                    Return a new field restricted to the list of components and groups of nodes given
        
                    Arguments:
                        cmps[list[str]]: filter on list of components
                        If empty, all components are used
                        groupsOfNodes[list[str]]: filter on list of groups of nodes (default=" ").
                        If empty, the full mesh is used
                        same_rank : - None: keep all nodes (default: None)
                                    - True: keep the nodes which are owned by the current MPI-rank
                                    - False: keep the nodes which are not owned by the current MPI-rank
        
                    Returns:
                        SimpleFieldOnNodesReal: field restricted.
        """
    def allocate(self, quantity: str, cmps: collections.abc.Sequence[str], zero: bool = False) -> None:
        """
                    Allocate the field.
        
                    Arguments:
                        quantity [str]: physical quantity like 'DEPL_R'
                        cmps [list[str]]: list of components.
        """
    def asPhysicalQuantity(self, physQuantity: str, map_cmps: collections.abc.Mapping[str, str]) -> SimpleFieldOnNodesReal:
        """
                    Return a new field with a new physical quantity and renamed components.
        
                    Arguments:
                        physQuantity [str]: name of the new physical quantity
                        map_cmps [dict[str, str]]: dict to rename components
                        (only renamed component will be keeped)
        
                    Returns:
                        SimpleFieldOnNodesReal: field with name physical quantity.
        """
    def getComponent(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> str:
        ...
    def getComponents(self) -> list[str]:
        ...
    def getLocalization(self) -> str:
        ...
    def getMesh(self) -> BaseMesh:
        """
        Returns base mesh
        """
    def getNumberOfComponents(self) -> int:
        ...
    def getNumberOfNodes(self) -> int:
        ...
    def getPhysicalQuantity(self) -> str:
        ...
    @typing.overload
    def getValuesWithDescription(self, cmps: collections.abc.Sequence[str] = [], groupsOfNodes: collections.abc.Sequence[str] = []) -> tuple[list[float], tuple[list[int], list[str]]]:
        """
                    Return the values of components of the field.
        
                    Arguments:
                       cmps (list[str]) : Extracted components or all components if it is empty.
                       groups (list[str]): The extraction is limited to the given groups of nodes.
        
                    Returns:
                       tuple( values, description ): List of values and description.
                        The description provides a tuple with( nodes ids, components ).
        """
    @typing.overload
    def getValuesWithDescription(self, cmps: collections.abc.Sequence[str], nodes: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> tuple[list[float], tuple[list[int], list[str]]]:
        """
                    Return the values of components of the field.
        
                    Arguments:
                       cmps (list[str]) : Extracted components or all components if it is empty.
                       nodes (list[int]): The extraction is limited to the given nodes.
        
                    Returns:
                       tuple( values, description ): List of values and description.
                        The description provides a tuple with( nodes ids, components ).
        """
    def hasComponent(self, arg0: str) -> bool:
        ...
    def norm(self, arg0: str) -> float:
        """
                    Return the norm of the field
        
                    Arguments:
                        normType (str): "NORM_1", "NORM_2", "NORM_INFINITY"
        
                    Returns:
                        float: norm
        """
    @typing.overload
    def setValues(self, nodes: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], cmps: collections.abc.Sequence[str], values: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        """
                    Set values for a given list of triplet (node, cmp, value).
                    Each value of the triplet is given as a separated list.
        
                    Arguments:
                        nodes (list[int]): list of nodes.
                        cmps (list[str]): list of comp components
                        values (list[float]): list of values to set.
        """
    @typing.overload
    def setValues(self, values: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        """
                     Set values for each nodes and components as (node_0_val_0, node_0_val_1, ...)
        
                    Arguments:
                        values (list[float]): list of values to set.
        """
    @typing.overload
    def setValues(self, values: collections.abc.Sequence[collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]]) -> None:
        """
                    Set values for each nodes and components.
        
                    Arguments:
                        values (list[list[float]]): list of values to set.
                        For each node, give the values for all component is a list.
        """
    @typing.overload
    def setValues(self, value: collections.abc.Mapping[str, typing.SupportsFloat | typing.SupportsIndex], nodes: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> None:
        """
                    Set values of the field where components and values are given as a dict.
                    If the component is not present in the field then it is discarded
                    Example: { "X1" : 0.0, "X3" : 0.0 }
        
                    Arguments:
                        value (dict[str, float]): dict of values to set (key: str, value: float)
                        nodes (list[int]): list of nodes.
        """
    @typing.overload
    def setValues(self, value: collections.abc.Mapping[str, typing.SupportsFloat | typing.SupportsIndex], groupsOfNodes: collections.abc.Sequence[str] = []) -> None:
        """
                    Set values of the field where components and values are given as a dict.
                    If the component is not present in the field then it is discarded
                    Example: { "X1" : 0.0, "X3" : 0.0 }
        
                    Arguments:
                        value (dict[str, float]): dict of values to set (key: str, value: float)
                        groupsOfNodes (list[str]): list of groups. If empty, the full mesh is considered
        """
    @typing.overload
    def setValues(self, value: typing.SupportsFloat | typing.SupportsIndex) -> None:
        """
                    Set the value everywhere.
        
                    Arguments:
                        value [float]: value to set everywhere.
        """
    @typing.overload
    def toFieldOnNodes(self) -> FieldOnNodesReal:
        """
        Convert to FieldOnNodes
        
        Returns:
            FieldOnNodesReal: field converted
        """
    @typing.overload
    def toFieldOnNodes(self, dofNum: BaseDOFNumbering, zeroExtension: bool = False) -> FieldOnNodesReal:
        """
        Convert to FieldOnNodes
        
        Arguments:
            dofNum (BaseDOFNumbering): DOF numbering used to build FieldOnNodes
            zeroExtension (bool): true if field can be extended to zero (when missing values)
        
        Returns:
            FieldOnNodesReal: field converted
        """
    def updateValuePointers(self) -> None:
        ...
class SimpleFieldOnNodesComplex(DataField):
    def __getitem__(self, arg0: tuple[typing.SupportsInt | typing.SupportsIndex, typing.SupportsInt | typing.SupportsIndex]) -> complex:
        ...
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self, arg0: BaseMesh, arg1: str, arg2: collections.abc.Sequence[str], arg3: bool) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    def __setitem__(self, arg0: tuple[typing.SupportsInt | typing.SupportsIndex, typing.SupportsInt | typing.SupportsIndex], arg1: complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def getComponent(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> str:
        ...
    def getComponents(self) -> list[str]:
        ...
    def getLocalization(self) -> str:
        ...
    def getMesh(self) -> BaseMesh:
        """
        Returns base mesh
        """
    def getNumberOfComponents(self) -> int:
        ...
    def getNumberOfNodes(self) -> int:
        ...
    def getPhysicalQuantity(self) -> str:
        ...
    def hasComponent(self, arg0: str) -> bool:
        ...
    def toFieldOnNodes(self, dofNum: BaseDOFNumbering = None, zeroExtension: bool = False) -> FieldOnNodesComplex:
        """
        Convert to FieldOnNodes
        
        Arguments:
            dofNum (BaseDOFNumbering): DOF numbering used to build FieldOnNodes (default: None)
            zeroExtension (bool): true if field can be extended to zero (when missing values)
        
        Returns:
            FieldOnNodesComplex: field converted
        """
    def updateValuePointers(self) -> None:
        ...
class Table(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def getColumnType(self, param: str) -> str:
        """
        Return the type of values in a column.
        
        Arguments:
            param (str): Parameter name.
        
        Returns:
            str: "I" for integers, "R" for reals, "C" for complex, "Knn" for strings.
        """
    def getNumberOfLines(self) -> int:
        """
        Returns the number of lines of the table.
        
        Returns:
            int: Number of lines.
        """
    def getParameters(self) -> list[str]:
        """
        Return the parameters names.
        
        Returns:
            list[str]: Names of the parameters.
        """
    def getValues(self, arg0: str) -> tuple[list[int], list[int], list[float], list[complex], list[str]]:
        """
        For internal use only. See *get_column()*.
        """
class TableOfFunctions(Table):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def addFunction(self, arg0: GenericFunction) -> None:
        """
        Add a function into the table.
        """
    def getFunction(self, pos: typing.SupportsInt | typing.SupportsIndex) -> GenericFunction:
        """
        Returns the function stored at a given position.
        
        Arguments:
            pos [int]: Index of the function to return (0-based).
        
        Returns:
            *Function*: Function stored.
        """
    def getNumberOfFunctions(self) -> int:
        """
        Returns the number of functions stored in the table.
        
        Returns:
            int: Number of functions.
        """
class TableContainer(Table):
    @staticmethod
    @typing.overload
    def addObject(*args, **kwargs) -> None:
        ...
    @staticmethod
    @typing.overload
    def addObject(*args, **kwargs) -> None:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def addObject(self, arg0: str, arg1: FieldOnCellsReal) -> None:
        ...
    @typing.overload
    def addObject(self, arg0: str, arg1: FieldOnNodesReal) -> None:
        ...
    @typing.overload
    def addObject(self, arg0: str, arg1: FunctionComplex) -> None:
        ...
    @typing.overload
    def addObject(self, arg0: str, arg1: ...) -> None:
        ...
    @typing.overload
    def addObject(self, arg0: str, arg1: DataField) -> None:
        ...
    @typing.overload
    def addObject(self, arg0: str, arg1: ModeResult) -> None:
        ...
    @typing.overload
    def addObject(self, arg0: str, arg1: ConstantFieldOnCellsReal) -> None:
        ...
    @typing.overload
    def addObject(self, arg0: str, arg1: Function2D) -> None:
        ...
    @typing.overload
    def addObject(self, arg0: str, arg1: Table) -> None:
        ...
    @typing.overload
    def addObject(self, name: str, object: Function) -> None:
        """
                    Store a *DataStructure* in the table.
        
                    Arguments:
                        name (str): String to identify the object in the table.
                        object (misc): Object to be inserted, can be a Function, Mesh, Fields...
        """
    def getConstantFieldOnCellsReal(self, arg0: str) -> ConstantFieldOnCellsReal:
        ...
    def getDataField(self, arg0: str) -> DataField:
        ...
    def getElementaryMatrixDisplacementReal(self, arg0: str) -> ...:
        ...
    def getElementaryVectorDisplacementReal(self, arg0: str) -> ...:
        ...
    def getFieldOnCellsReal(self, arg0: str) -> FieldOnCellsReal:
        ...
    def getFieldOnNodesReal(self, arg0: str) -> FieldOnNodesReal:
        ...
    def getFunction(self, arg0: str) -> Function:
        ...
    def getFunction2D(self, arg0: str) -> Function2D:
        ...
    def getFunctionComplex(self, arg0: str) -> FunctionComplex:
        ...
    def getGeneralizedAssemblyMatrix(self, arg0: str) -> ...:
        ...
    def getModeResult(self, arg0: str) -> ModeResult:
        ...
    def getTable(self, arg0: str) -> Table:
        ...
class TimesList(DataStructure):
    stepper: typing.Any
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def _setValues(self, values: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> bool:
        """
                    Set values of the times list
        
                    Args:
                        values (list[float]): new values to be assigned
        """
    def getValues(self) -> list[float]:
        """
                    Return the current times values.
        
                    Returns:
                        list[float]: Current values.
        """
class GeneralizedDOFNumbering(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def getGeneralizedModel(self) -> GeneralizedModel:
        ...
    def getModalBasis(self) -> ModeResult | GeneralizedModeResult:
        ...
    def getMorseStorage(self) -> MorseStorage:
        ...
    def setGeneralizedModel(self, arg0: GeneralizedModel) -> bool:
        ...
    @typing.overload
    def setModalBasis(self, arg0: ModeResult) -> bool:
        ...
    @typing.overload
    def setModalBasis(self, arg0: GeneralizedModeResult) -> bool:
        ...
class FluidStructureInteraction(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class TurbulentSpectrum(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class GenericFunction(DataStructure):
    def getProperties(self) -> list[str]:
        """
        Returns the properties of the function.
        
        Returns:
            tuple[str]: Tuple containing: type of the function (same as `getType()`),
            type of interpolation, parameter name, result name,
            type of extrapolation, object name (same as `getName()`).
        """
    def setExtrapolation(self, type: str) -> None:
        """
        Define the type of extrapolation.
        
        Supported extrapolation types are: "L" for linear, "C" for constant and
        "E" for no extrapolation allowed.
        
        Arguments:
            type (str): Type of extrapolation on left and on right. Examples: "CC",
                "LE"...
        """
class ListOfLoads(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    @typing.overload
    def addDirichletBC(self, arg0: DirichletBC) -> None:
        ...
    @typing.overload
    def addDirichletBC(self, arg0: DirichletBC, arg1: Function, arg2: str) -> None:
        ...
    @typing.overload
    def addDirichletBC(self, arg0: DirichletBC, arg1: Formula, arg2: str) -> None:
        ...
    @typing.overload
    def addDirichletBC(self, arg0: DirichletBC, arg1: Function2D, arg2: str) -> None:
        ...
    @typing.overload
    def addDirichletBC(self, arg0: DirichletBC, arg1: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ...) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ...) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Formula, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function2D, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Formula, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function2D, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ...) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Formula) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function2D) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ...) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Formula) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function2D) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ...) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Formula) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function2D) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ...) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Formula) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function2D) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ...) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Formula, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function2D, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Formula, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function2D, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ...) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Formula) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function2D) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ...) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Formula) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function2D) -> None:
        ...
    def getDirichletBCs(self) -> list[DirichletBC]:
        """
        Return list of DirichletBCs
        
        Returns:
            ListDiriBC: a list of DirichletBC
        """
    def getLoadNames(self) -> JeveuxVector:
        """
        Returns list of load's names.
        
        Returns:
            list[str]: list of load's names.
        """
    def getMechanicalLoadsFunction(self) -> list[...]:
        """
        Return list of Function mechanical loads
        
        Returns:
            ListMecaLoadFunction: a list of Function mechanical loads
        """
    def getMechanicalLoadsReal(self) -> list[...]:
        """
        Return list of real mechanical loads
        
        Returns:
            ListMecaLoadReal: a list of real mechanical loads
        """
    def getModel(self) -> Model:
        """
        Return the model used
        
        Returns:
            Model: model used
        """
    def getParallelMechanicalLoadsFunction(self) -> list[...]:
        """
        Return list of function parallel mechanical loads
        
        Returns:
            ListParaMecaLoadFunction: a list of function parallel mechanical loads
        """
    def getParallelMechanicalLoadsReal(self) -> list[...]:
        """
        Return list of real parallel mechanical loads
        
        Returns:
            ListParaMecaLoadReal: a list of real parallel mechanical loads
        """
    def hasDifferential(self) -> bool:
        """
        Return True if there are DIDI loads or DIDI Dirichlet BCs
        """
    def hasDirichletBC(self) -> bool:
        """
                    Dirichlet BCs have been added or not ?
        
                    Returns:
                        bool: True if Dirichlet BCs have been added
        """
    def hasExternalLoad(self) -> bool:
        """
                    External load (= not Dirichlet BCs) have been added or not ?
        
                    Returns:
                        bool: True if External load have been added
        """
    def isBuilt(self) -> bool:
        """
                    The list of loads has been built or not.
        
                    Returns:
                        bool: True if has been built already.
        """
    def setDifferentialDisplacement(self, arg0: FieldOnNodesReal) -> None:
        """
        Set differential displacement field for DIDI loads
        """
class BaseFunction(GenericFunction):
    def getValues(self) -> JeveuxVector:
        """
        Return a list of the values of the function as (x1, x2, ..., y1, y2, ...)
        
        Returns:
            list[float]: List of values (size = 2 * *size()*).
        """
    def setAsConstant(self) -> None:
        """
        To be called for a constant function.
        """
    def setInterpolation(self, type: str) -> None:
        """
        Define the type of interpolation.
        
        Supported interpolation types are: "LIN" for linear, "LOG" for logarithmic and
        "NON" for no interpolation allowed.
        
        Arguments:
            type (str): Type of interpolation for abscissa and ordinates. Examples: "LIN LIN",
                "LIN LOG"...
        """
    def setParameterName(self, name: str) -> None:
        """
        Define the name of the abscissa.
        
        Arguments:
            name (str): Name of the abscissa.
        """
    def setResultName(self, name: str) -> None:
        """
        Define the name of the ordinates.
        
        Arguments:
            name (str): Name of the ordinates.
        """
    def setValues(self, absc: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], ordo: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        """
        Set the values of abscissa and ordinates.
        
        If the function already exists, its size can not be changed.
        
        Arguments:
            absc (list): List of abscissa.
            ordo (list): List of ordinates.
        """
    def size(self) -> int:
        """
        Return the number of points of the function.
        
        Returns:
            int: Number of points.
        """
class Function(BaseFunction):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class FunctionComplex(BaseFunction):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def setValues(self, arg0: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], arg1: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        ...
    @typing.overload
    def setValues(self, arg0: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], arg1: collections.abc.Sequence[complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex]) -> None:
        ...
class Formula(GenericFunction):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def evaluate(self, *val: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> list[float]:
        """
        Evaluate the formula with the given variables values.
        
        Arguments:
            val (list[float]): List of the values of the variables.
        
        Returns:
            float/complex: Value of the formula for these values.
        """
    def getContext(self) -> typing.Any:
        """
        Return the context used to evaluate the formula.
        
        Returns:
            dict: Context used for evaluation.
        """
    def getExpression(self) -> str:
        """
        Return expression of the formula.
        
        Returns:
            str: Expression of the formula.
        """
    def getProperties(self) -> list[str]:
        """
        Return the properties of the formula (for compatibility with function objects).
        
        Returns:
            list[str]: List of 6 strings as function objects contain.
        """
    def getVariables(self) -> list[str]:
        """
        Return the variables names.
        
        Returns:
            list[str]: List of the names of the variables.
        """
    def setComplex(self) -> None:
        """
        Set the type of the formula as complex.
        """
    def setContext(self, context: typing.Any) -> None:
        """
        Define the context holding objects required to evaluate the expression.
        
        Arguments:
            context (dict): Context for the evaluation.
        """
    def setExpression(self, expression: str) -> None:
        """
        Define the expression of the formula.
        
        If the expression uses non builtin objects, the evaluation context must be
        defined using `:func:setContext`.
        
        Arguments:
            expression (str): Expression of the formula.
        """
    def setVariables(self, varnames: collections.abc.Sequence[str]) -> None:
        """
        Define the variables names.
        
        Arguments:
            varnames (list[str]): List of variables names.
        """
class Function2D(GenericFunction):
    _t_nappe: typing.Any
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def getParameters(self) -> JeveuxVector:
        """
        Return a list of the values of the parameter as (x1, x2, ...)
        
        Returns:
            list[float]: List of values (size = number of functions).
        """
    def getProperties(self) -> list[str]:
        """
        Returns the properties of the function.
        
        Returns:
            tuple[str]: Tuple containing: type of the function (same as `getType()`),
            type of interpolation, parameter name, result name,
            type of extrapolation, object name (same as `getName()`),
            parameter name of functions + a list of dict for each functions that contain
            the type of interpolation and extrapolation.
        """
    def getValues(self) -> JeveuxCollection:
        """
        Return a list of the values of the functions as [F1, F2, ...]
        where Fi is (x1, x2, ..., y1, y2, ...).
        
        Returns:
            list[list [float]]: List of values (size = number of functions).
        """
class Contact(DataStructure):
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    def getFiniteElementDescriptor(self) -> FiniteElementDescriptor:
        ...
    def getModel(self) -> Model:
        ...
class ContactAlgo:
    """
    Enumeration for contact algorithm.
        
    """
    Lagrangian: typing.ClassVar[ContactAlgo]
    Nitsche: typing.ClassVar[ContactAlgo]
    Penalization: typing.ClassVar[ContactAlgo]
    __members__: typing.ClassVar[dict[str, ContactAlgo]]
    @typing.overload
    def __eq__(self, other: ContactAlgo) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: ContactAlgo) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class ContactVariant:
    """
    Enumeration for contact variant.
        
    """
    Classic: typing.ClassVar[ContactVariant]
    Empty: typing.ClassVar[ContactVariant]
    Fast: typing.ClassVar[ContactVariant]
    Robust: typing.ClassVar[ContactVariant]
    Symetric: typing.ClassVar[ContactVariant]
    __members__: typing.ClassVar[dict[str, ContactVariant]]
    @typing.overload
    def __eq__(self, other: ContactVariant) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: ContactVariant) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class ContactType:
    """
    Enumeration for contact type.
        
    """
    Bilateral: typing.ClassVar[ContactType]
    Unilateral: typing.ClassVar[ContactType]
    __members__: typing.ClassVar[dict[str, ContactType]]
    @typing.overload
    def __eq__(self, other: ContactType) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: ContactType) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class FrictionAlgo:
    """
    Enumeration for friction algorithm.
        
    """
    Lagrangian: typing.ClassVar[FrictionAlgo]
    Nitsche: typing.ClassVar[FrictionAlgo]
    Penalization: typing.ClassVar[FrictionAlgo]
    __members__: typing.ClassVar[dict[str, FrictionAlgo]]
    @typing.overload
    def __eq__(self, other: FrictionAlgo) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: FrictionAlgo) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class FrictionType:
    """
    Enumeration for friction type.
        
    """
    Coulomb: typing.ClassVar[FrictionType]
    Stick: typing.ClassVar[FrictionType]
    Tresca: typing.ClassVar[FrictionType]
    Without: typing.ClassVar[FrictionType]
    __members__: typing.ClassVar[dict[str, FrictionType]]
    @typing.overload
    def __eq__(self, other: FrictionType) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: FrictionType) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class PairingAlgo:
    """
    Enumeration for pairing algorithm.
        
    """
    Mortar: typing.ClassVar[PairingAlgo]
    __members__: typing.ClassVar[dict[str, PairingAlgo]]
    @typing.overload
    def __eq__(self, other: PairingAlgo) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: PairingAlgo) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class InitialState:
    """
    Enumeration for initial state.
        
    """
    Interpenetrated: typing.ClassVar[InitialState]
    No: typing.ClassVar[InitialState]
    Yes: typing.ClassVar[InitialState]
    __members__: typing.ClassVar[dict[str, InitialState]]
    @typing.overload
    def __eq__(self, other: InitialState) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: InitialState) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class JacobianType:
    """
    Enumeration for jacobian type.
        
    """
    Analytical: typing.ClassVar[JacobianType]
    Perturbation: typing.ClassVar[JacobianType]
    __members__: typing.ClassVar[dict[str, JacobianType]]
    @typing.overload
    def __eq__(self, other: JacobianType) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: JacobianType) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class IntegrationType:
    """
    Enumeration for integration type.
        
    """
    Elembased: typing.ClassVar[IntegrationType]
    Segbased: typing.ClassVar[IntegrationType]
    __members__: typing.ClassVar[dict[str, IntegrationType]]
    @typing.overload
    def __eq__(self, other: IntegrationType) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: IntegrationType) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class ContactParameter:
    def __getstate__(self) -> tuple:
        ...
    def __init__(self) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def getAlgorithm(self) -> ContactAlgo:
        """
        Return the contact algorithm used. It is a value of an enum
        
        Returns:
            ContactAlgo: contact algorithm.
        """
    def getCoefficient(self) -> float:
        """
        Return the contact coefficient used. It is a value of a float
        
        Returns:
            float: contact coefficient.
        """
    def getIntegrationType(self) -> IntegrationType:
        """
        Return how the integration is made. It is a value of an enum
        
        Returns:
            IntegrationType: Integration type.
        """
    def getJacobianType(self) -> JacobianType:
        """
        Return how the Jacobian is computed. It is a value of an enum
        
        Returns:
            JacobianType: Jacobian type.
        """
    def getType(self) -> ContactType:
        """
        Return the contact type used. It is a value of an enum
        
        Returns:
            ContactType: contact type.
        """
    def getVariant(self) -> ContactVariant:
        """
        Return the contact variant used. It is a value of an enum
        
        Returns:
            ContactVariant: contact variant.
        """
    def setAlgorithm(self, algo: ContactAlgo) -> None:
        """
        Set the contact algorithm used. It is a value of an enum
        
        Arguments:
            ContactAlgo: contact algorithm.
        """
    def setCoefficient(self, coeff: typing.SupportsFloat | typing.SupportsIndex) -> None:
        """
        Set the contact coefficient used. It is a value of a float
        
        Arguments:
            float: contact coefficient.
        """
    def setIntegrationType(self, type: IntegrationType) -> None:
        """
        Set how the integration is made. It is a value of an enum
        
        Arguments:
            IntegrationType: Integration type.
        """
    def setJacobianType(self, type: JacobianType) -> None:
        """
        Set how the Jacobian is computed. It is a value of an enum
        
        Arguments:
            JacobianType: Jacobian type.
        """
    def setType(self, type: ContactType) -> None:
        """
        Set the contact type used. It is a value of an enum
        
        Arguments:
            ContactType: contact type.
        """
    def setVariant(self, variant: ContactVariant) -> None:
        """
        Set the contact variant used. It is a value of an enum
        
        Arguments:
            ContactVariant: contact variant.
        """
class FrictionParameter:
    def __getstate__(self) -> tuple:
        ...
    def __init__(self) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def getAlgorithm(self) -> FrictionAlgo:
        """
        Return the Friction algorithm used. It is a value of an enum
        
        Returns:
            FrictionAlgo: Friction algorithm.
        """
    def getCoefficient(self) -> float:
        """
        Return the Friction coefficient used. It is a value of a float
        
        Returns:
            float: Friction coefficient.
        """
    def getCoulomb(self) -> float:
        """
        Return the Coulomb coefficient used. It is a value of a float
        
        Returns:
            float: Coulomb coefficient.
        """
    def getTresca(self) -> float:
        """
        Return the Tresca coefficient used. It is a value of a float
        
        Returns:
            float: Tresca coefficient.
        """
    def getType(self) -> FrictionType:
        """
        Return the Friction type used. It is a value of an enum
        
        Returns:
            FrictionType: Friction type.
        """
    def setAlgorithm(self, algo: FrictionAlgo) -> None:
        """
        Set the Friction algorithm used. It is a value of an enum
        
        Arguments:
            FrictionAlgo: Friction algorithm.
        """
    def setCoefficient(self, coeff: typing.SupportsFloat | typing.SupportsIndex) -> None:
        """
        Set the Friction coefficient used. It is a value of a float
        
        Arguments:
            float: Friction coefficient.
        """
    def setCoulomb(self, coulomb: typing.SupportsFloat | typing.SupportsIndex) -> None:
        """
        Set the Coulomb coefficient used. It is a value of a float
        
        Arguments:
            float: Coulomb coefficient.
        """
    def setTresca(self, tresca: typing.SupportsFloat | typing.SupportsIndex) -> None:
        """
        Set the Tresca coefficient used. It is a value of a float
        
        Arguments:
            float: Tresca coefficient.
        """
    def setType(self, type: FrictionType) -> None:
        """
        Set the Friction type used. It is a value of an enum
        
        Arguments:
            FrictionType: Friction type.
        """
    @property
    def hasFriction(self) -> bool:
        """
        bool: enable or disable the use of friction.
        """
    @hasFriction.setter
    def hasFriction(self, arg1: bool) -> None:
        ...
class PairingParameter:
    def __getstate__(self) -> tuple:
        ...
    def __init__(self) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def getAlgorithm(self) -> PairingAlgo:
        """
        Return the Pairing algorithm used. It is a value of an enum
        
        Returns:
            PairingAlgo: Pairing algorithm.
        """
    def getAreaIntersectionTolerance(self) -> float:
        """
        Return the tolerance used for the intersection area criterium. It is a value of a float
        
        Returns:
            float: area intersection tolerance.
        """
    def getDistanceFunction(self) -> GenericFunction:
        """
        Return the fictive distance function. It is a value of a pointer
        
        Returns:
            GenericFunction: FunctionPtr/ FormulaPtr/ Function2DPtr.
        """
    def getDistanceRatio(self) -> float:
        """
        Return the pairing distance ratio used. It is a value of a float
        
        Returns:
            float: pairing distance.
        """
    def getElementaryCharacteristics(self) -> ElementaryCharacteristics:
        """
        Return the elementary characteristics. It is a value of a pointer
        
        Returns:
            ElementaryCharacteristicsPtr: cara_elel pointer.
        """
    def getInitialState(self) -> InitialState:
        """
        Return the initial contact state. It is a value of an enum
        
        Returns:
            InitialState: Initial contact state.
        """
    def getPairingMethod(self) -> PairingMethod:
        """
        Return the pairing method used. It is a value of an enum
        
        Returns:
            PairingMethod: pairing method.
        """
    def getPairingTolerance(self) -> float:
        """
        Return the pairing tolerance used. It is a value of a float
        
        Returns:
            float: pairing tolerance.
        """
    def setAlgorithm(self, algo: PairingAlgo) -> None:
        """
        Set the Pairing algorithm used. It is a value of an enum
        
        Arguments:
            PairingAlgo: Pairing algorithm.
        """
    def setAreaIntersectionTolerance(self, area_tole: typing.SupportsFloat | typing.SupportsIndex) -> None:
        """
        Return the tolerance used for the intersection area criterium. It is a value of a float
        
        Arguments:
            float: area intersection tolerance.
        """
    def setDistanceFunction(self, dist_supp: GenericFunction) -> None:
        """
        Set the fictive distance function. It is a value of a pointer
        
        Arguments:
            GenericFunction: FunctionPtr/ FormulaPtr/ Function2DPtr.
        """
    def setDistanceRatio(self, dist_ratio: typing.SupportsFloat | typing.SupportsIndex) -> None:
        """
        Set the pairing distance ratio used. It is a value of a float
        
        Arguments:
            float: pairing distance ratio.
        """
    def setElementaryCharacteristics(self, cara: ElementaryCharacteristics) -> None:
        """
        Set the elementary characteristics. It is a value of a pointer
        
        Arguments:
            ElementaryCharacteristicsPtr: cara_elel pointer.
        """
    def setInitialState(self, cont_init: InitialState) -> None:
        """
        Set the initial contact state. It is a value of an enum
        
        Arguments:
            InitialState: Initial contact state.
        """
    def setPairingMethod(self, pair_method: PairingMethod) -> None:
        """
        Set the cpairing method used. It is a value of an enum
        
        Arguments:
            PairingMethod: pairing method.
        """
    def setPairingTolerance(self, pair_tole: typing.SupportsFloat | typing.SupportsIndex) -> None:
        """
        Set the pairing tolerance used. It is a value of a float
        
        Arguments:
            float: pairing tolerance.
        """
    @property
    def hasBeamDistance(self) -> bool:
        """
        bool: enable or disable the use of a fictive distance for beam.
        """
    @hasBeamDistance.setter
    def hasBeamDistance(self, arg1: bool) -> None:
        ...
    @property
    def hasShellDistance(self) -> bool:
        """
        bool: enable or disable the use of a fictive distance for shell.
        """
    @hasShellDistance.setter
    def hasShellDistance(self, arg1: bool) -> None:
        ...
class ContactNew(DataStructure):
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def appendContactZone(self, zone: ContactZone) -> None:
        """
        Append a new contact zone to the contact definition
        
        Arguments:
            zone (ContactZone): contact zone to append
        """
    def build(self) -> bool:
        """
        Build and check internal objects
        """
    def getContactZone(self, zone_id: typing.SupportsInt | typing.SupportsIndex) -> ContactZone:
        """
        Return the specified contact zone
        
        Arguments:
            zone_id (int): index of the contact zone (0-based)
        
        Returns:
            ContactZone: contact zone.
        """
    def getContactZones(self) -> list[ContactZone]:
        """
        Return the list of contact zones
        
        Returns:
            List[ContactZone]: List of contact zones.
        """
    def getFiniteElementDescriptor(self) -> FiniteElementDescriptor:
        """
        Return the finite element descriptor to define virtual cells for Lagrange multipliers
        
        Returns:
            FiniteElementDescriptor: fed.
        """
    def getMesh(self) -> BaseMesh:
        """
        Return the mesh used in the contact definition
        
        Returns:
            Mesh: mesh.
        """
    def getModel(self) -> Model:
        """
        Return the model used in the contact definition
        
        Returns:
            Model: model.
        """
    def getNumberOfContactZones(self) -> int:
        """
        Return the number of contact zones used
        
        Returns:
            inter: number of contact zones.
        """
    def getVerbosity(self) -> int:
        """
        Get level of verbosity:*
              0- without
              1- normal
              2- detailled
        
        Returns:
            integer: level of verbosity
        """
    def isParallel(self) -> bool:
        """
        bool: true if parallel contact.
        """
    def setVerbosity(self, level: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Set level of verbosity:
              0- without
              1- normal (default)
              2- detailled
        
        Arguments:
            level (int): level of verbosity
        """
    @property
    def hasFriction(self) -> bool:
        """
        bool: enable or disable the use of friction.
        """
    @hasFriction.setter
    def hasFriction(self, arg1: bool) -> None:
        ...
    @property
    def hasSmoothing(self) -> bool:
        """
        bool: enable or disable  the use of smoothing.
        """
    @hasSmoothing.setter
    def hasSmoothing(self, arg1: bool) -> None:
        ...
class FrictionNew(ContactNew):
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
class ContactZone(DataStructure):
    """
    Object to define a zone of contact.
    """
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def build(self, arg0: Model) -> bool:
        """
        Build and check internal objects
        
        Returns:
            bool: success or failure
        """
    def getContactParameter(self) -> ContactParameter:
        """
        Get contact parameters defining method, coefficient...
        
        Returns:
            ContactParameter: contact parameters
        """
    def getFrictionParameter(self) -> FrictionParameter:
        """
        Get friction parameters defining method, coefficient...
        
        Returns:
            FrictionParameter: friction parameters
        """
    def getMesh(self) -> BaseMesh:
        """
        Return the mesh used in the contact zone definition
        
        Returns:
            BaseMesh: mesh
        """
    def getMeshPairing(self) -> MeshPairing:
        """
        Get pairing of surface meshes
        
        Returns:
            MeshPairing: mesh pairing
        """
    def getModel(self) -> Model:
        """
        Return the model used in the contact zone definition
        
        Returns:
            Model: model
        """
    def getPairingParameter(self) -> PairingParameter:
        """
        Get pairing parameters defining algorithm, distance...
        
        Returns:
            PairingParameter: pairing parameters
        """
    def getSlaveCells(self) -> list[int]:
        """
        Get slave's cells index
        
        Returns:
            list[int]: slave's cells index
        """
    def getSlaveNodes(self) -> list[int]:
        """
        Get slave's nodes index
        
        Returns:
            list[int]: slave's nodes index
        """
    def getVerbosity(self) -> int:
        """
        Get level of verbosity
        0- without
        1- normal
        2- detailled
        
        Returns:
            int: level of verbosity
        """
    def setContactParameter(self, contParam: ContactParameter) -> None:
        """
        Set contact parameters defining method, coefficient...
        
        Arguments:
            contParam (ContactParameter) : contact parameters
        """
    def setExcludedSlaveGroupOfCells(self, cellGroupsName: collections.abc.Sequence[str]) -> None:
        """
        Set excluded groups of cells on slave side
        
        Arguments:
            cellGroupsName (str) : excluded groups' names
        """
    def setExcludedSlaveGroupOfNodes(self, nodeGroupsName: collections.abc.Sequence[str]) -> None:
        """
        Set excluded groups of nodes on slave side
        
        Arguments:
            nodeGroupsName (str) : excluded groups' names
        """
    def setFrictionParameter(self, fricParam: FrictionParameter) -> None:
        """
        Set friction parameters defining method, coefficient...
        
        Arguments:
            fricParam (FrictionParameter) : friction parameters
        """
    def setMasterGroupOfCells(self, master_name: str) -> None:
        """
        Set master's name of group of cells
        
        Arguments:
            master_name (str) : name of group for master cells
        """
    def setPairingParameter(self, pairParam: PairingParameter) -> None:
        """
        Set pairing parameters defining algorithm, distance...
        
        Arguments:
            pairParam (PairingParameter) : pairing parameters
        """
    def setSlaveGroupOfCells(self, slave_name: str) -> None:
        """
        Set slave's name of group of cells
        
        Arguments:
            slave_name (str) : name of group for slave cells
        """
    def setVerbosity(self, level: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Set level of verbosity
        0- without
        1- normal (default)
        2- detailled
        
        Arguments:
            level (int) : level of verbosity
        """
    @property
    def checkNormals(self) -> bool:
        """
        bool: attribute that holds the checking of outwards normals.
        """
    @checkNormals.setter
    def checkNormals(self, arg1: bool) -> None:
        ...
    @property
    def hasFriction(self) -> bool:
        """
        Get status of friction
        
        Returns:
            bool: friction or not
        """
    @hasFriction.setter
    def hasFriction(self, arg1: bool) -> None:
        ...
    @property
    def hasSmoothing(self) -> bool:
        """
        Smoothing of normals
        
        Returns:
            bool: smoothing or not
        """
    @hasSmoothing.setter
    def hasSmoothing(self, arg1: bool) -> None:
        ...
class MeshPairing(DataStructure):
    """
    Object to create a pairing operator between two meshed surfaces.
    """
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def checkNormals(self, model: Model) -> None:
        """
        Check orientation of normals
        
        Arguments:
            ModelPtr: a pointer to the model
        
        Returns:
            nothing
        """
    def compute(self, dist_pairing: typing.SupportsFloat | typing.SupportsIndex = -1.0, pair_tole: typing.SupportsFloat | typing.SupportsIndex = 1e-08, area_tole: typing.SupportsFloat | typing.SupportsIndex = 1e-08) -> bool:
        """
        Compute pairing
        
        Arguments:
            dist_pairing (real): tolerance from DIST_RATIO (projection outside cell)
            pair_tole (real): tolerance for pairing
            area_tole (real): tolerance for removing intersection cells
        """
    @typing.overload
    def getIntersectionArea(self, indexPair: typing.SupportsInt | typing.SupportsIndex) -> float:
        """
        Compute intersection of area
        
        Arguments:
            indexPair (integer): index of pair
        
        Returns:
            double: area of intersection
        """
    @typing.overload
    def getIntersectionArea(self, indexPair: typing.SupportsInt | typing.SupportsIndex) -> float:
        """
        Get area of intersection for a given pair
        
        Arguments:
            indexPair (integer): index of pair
        
        Returns:
            real: area of intersection
        """
    def getIntersectionPoints(self, indexPair: typing.SupportsInt | typing.SupportsIndex, CoordinatesSpace: CoordinatesSpace = ...) -> list[list[float]]:
        """
        Get coordinates of intersection points for a given pair
        
        Arguments:
            indexPair (integer): index of pair
            CoordinatesSpace (CoordinatesSpace): space to describe coordinates
        
        Returns:
            list[list]: coordinates in given space
        """
    def getListOfPairs(self) -> list[tuple[int, int]]:
        """
        Get pairs
        
        Returns:
            list: pairs (slave-master)
        """
    def getMasterCellNeighbors(self, cell_number: typing.SupportsInt | typing.SupportsIndex) -> list[int]:
        """
        Get the master cells in the neighbor of a given master cell number
        
        Arguments:
            int: master cell number
        
        Returns:
            list: master neighbors cells
        """
    def getMasterCellsFromNode(self, node_number: typing.SupportsInt | typing.SupportsIndex) -> list[int]:
        """
        Get the master cells associated with a node number
        
        Arguments:
            int: node number
        
        Returns:
            list: master cells associated
        """
    def getMesh(self) -> BaseMesh:
        """
        Return the mesh
        
        Returns:
            Mesh: mesh.
        """
    @typing.overload
    def getNumberOfIntersectionPoints(self, indexPair: typing.SupportsInt | typing.SupportsIndex) -> int:
        """
        Get number of intersection points
        
        Arguments:
            indexPair (integer): index of pair
        
        Returns:
            integer: number of intersection points
        """
    @typing.overload
    def getNumberOfIntersectionPoints(self) -> list[int]:
        """
                Get number of intersection points of all pairs
        
                Returns:
                    list: number of intersection points
        """
    def getNumberOfPairs(self) -> int:
        """
        Get number of pairs
        
        Returns:
            integer: number of pairs
        """
    def getQuadraturePoints(self, indexPair: typing.SupportsInt | typing.SupportsIndex) -> list[list[float]]:
        """
        Get coordinates of quadrature points for a given pair in global space
        
        Arguments:
            indexPair (integer): index of pair
        
        Returns:
            list: quadrature points
        """
    def getSlaveCellNeighbors(self, cell_number: typing.SupportsInt | typing.SupportsIndex) -> list[int]:
        """
        Get the slave cells in the neighbor of a given slave cell number
        
        Arguments:
            int: slave cell number
        
        Returns:
            list: slave neighbors cells
        """
    def getSlaveCellsFromNode(self, node_number: typing.SupportsInt | typing.SupportsIndex) -> list[int]:
        """
        Get the slave cells associated with a node number
        
        Arguments:
            int: node number
        
        Returns:
            list: slave cells associated
        """
    def getVerbosity(self) -> int:
        """
        Get level of verbosity
        
        Returns:
            integer: level of verbosity
        """
    def setExcludedSlaveGroupOfCells(self, groups: collections.abc.Sequence[str]) -> None:
        """
        Set excluded groups of cells on slave side
        
        Arguments:
            str: excluded groups' names
        """
    def setExcludedSlaveGroupOfNodes(self, groups: collections.abc.Sequence[str]) -> None:
        """
        Set excluded groups of nodes on slave side
        
        Arguments:
            str: excluded groups' names
        """
    def setMesh(self, mesh: BaseMesh) -> None:
        """
                Set Mesh
        
                Arguments:
                    mesh (BaseMesh): support mesh
        """
    def setMethod(self, method: PairingMethod) -> None:
        """
        Set method of pairing
        
        Arguments:
            method (PairingMethod): method ("OLD", "Fast", "Robust)
        """
    def setPair(self, groupNameSlav: str, groupNameMast: str) -> None:
        """
                Set pair of meshed surfaces
        
                Arguments:
                    groupNameSlav (str): slave's name
                    groupNameMast (str): master's name
        """
    def setVerbosity(self, level: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Set level of verbosity
              0 - without
              1 - normal (default)
              2 - detailled (text)
        
        Arguments:
            level (integer): level of verbosity
        """
class CoordinatesSpace:
    """
    Type of coordinates: Slave or Global.
    """
    Global: typing.ClassVar[CoordinatesSpace]
    Slave: typing.ClassVar[CoordinatesSpace]
    __members__: typing.ClassVar[dict[str, CoordinatesSpace]]
    @typing.overload
    def __eq__(self, other: CoordinatesSpace) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: CoordinatesSpace) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class PairingMethod:
    """
    Type of pairing: Fast, BrutForce and Legacy.
    """
    BrutForce: typing.ClassVar[PairingMethod]
    Fast: typing.ClassVar[PairingMethod]
    Legacy: typing.ClassVar[PairingMethod]
    __members__: typing.ClassVar[dict[str, PairingMethod]]
    @typing.overload
    def __eq__(self, other: PairingMethod) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: PairingMethod) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class ContactPairing(DataStructure):
    """
    Object to create contact pairing.
    """
    @typing.overload
    def __init__(self, arg0: str, arg1: ContactNew) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: ContactNew) -> None:
        ...
    @typing.overload
    def clearPairing(self) -> None:
        """
        Clean pairing for all zones
        
        Returns:
            bool: true if the pairing quantities are cleared
        """
    @typing.overload
    def clearPairing(self, zone_index: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Clean pairing for a zone
        
        Arguments:
            zone_index(int) : index of zone
        
        Returns:
            bool: true if the pairing quantities are cleared
        """
    @typing.overload
    def compute(self) -> bool:
        """
        Compute the pairing quantities on all zones
        
        Returns:
            bool: True if the pairing quantities are updated appropriately
        """
    @typing.overload
    def compute(self, zone_index: typing.SupportsInt | typing.SupportsIndex) -> bool:
        """
        Compute the pairing quantities on a zone
        
        Arguments:
            zone_index(int)
        
        Returns:
            bool: True if the pairing quantities are updated appropriately
        """
    def getCoordinates(self) -> MeshCoordinatesField:
        """
        Coordinates of nodes used for pairing (almost always different from the intial mesh).
        
        Returns:
            MeshCoordinatesField: the coordinates field
        """
    def getFiniteElementDescriptor(self) -> FiniteElementDescriptor:
        """
        Return Finite Element Descriptor for virtual cells from pairing.
        
        Returns:
            FiniteElementDescriptor: finite element for virtual cells
        """
    def getIntersectionPoints(self, zone_index: typing.SupportsInt | typing.SupportsIndex, CoordinatesSpace: CoordinatesSpace = ...) -> list[list[float]]:
        """
        Get the intersection points between master and slave cells
        
        Arguments:
            zone_index(int) : index of zone
            CoordinatesSpace (CoordinatesSpace): space to describe coordinates
        
        Returns:
            list[pair]: list of pair of coordinates of intersection points
        """
    @typing.overload
    def getListOfPairs(self, zone_index: typing.SupportsInt | typing.SupportsIndex) -> list[tuple[int, int]]:
        """
        Get list of contact pairs for a contact zone
        
        Arguments:
            zone_index(int)
        
        Returns:
            list[tuple[int, int]]: list of contact pairs
        """
    @typing.overload
    def getListOfPairs(self) -> list[tuple[int, int]]:
        """
        Get list of contact pairs on all zones
        
        Returns:
            list[tuple[int, int]]: list of contact pairs
        """
    def getMesh(self) -> BaseMesh:
        """
        Mesh
        
        Returns:
            BaseMesh: the mesh
        """
    def getNumberOfIntersectionPoints(self, zone_index: typing.SupportsInt | typing.SupportsIndex) -> list[int]:
        """
        Get list of the number of intersection points beetween a master and slave cells.
        
        Arguments:
            zone_index(int) : index of zone
        
        Returns:
            list: list of number of intersection points
        """
    @typing.overload
    def getNumberOfPairs(self) -> int:
        """
        Return number of pairs on all zones
        
        Returns:
            int: number of pairs
        """
    @typing.overload
    def getNumberOfPairs(self, zone_index: typing.SupportsInt | typing.SupportsIndex) -> int:
        """
        Return the number of pairs on a zone
        
        Arguments:
            zone_index(int)
        Returns:
            int: number of pairs
        """
    def getNumberOfZones(self) -> int:
        """
        Return the number of zones
        
        Returns:
            int: number of zones
        """
    def getVerbosity(self) -> int:
        """
        Get level of verbosity
        
        Returns:
            integer: level of verbosity
        """
    def setCoordinates(self, coordinates: MeshCoordinatesField) -> None:
        """
        Set the mesh coordinates field
        
        Arguments:
            coordinates (MeshCoordinatesField) : coordinates to use for pairing
        """
    def setVerbosity(self, verbosity: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Set level of verbosity
              0 - without
              1 - normal (default)
              2 - detailled (text)
        
        Arguments:
            level (integer): level of verbosity
        """
    def updateCoordinates(self, disp: FieldOnNodesReal) -> None:
        """
        Update the mesh coordinates given a displacement field
        
        Arguments:
            disp (FieldOnNodes) : field for displacement
        """
class ContactComputation:
    def __getstate__(self) -> tuple:
        ...
    def __init__(self, arg0: ContactNew) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def contactCoefficient(self) -> tuple[FieldOnNodesReal, FieldOnNodesReal]:
        """
        Compute contact coefficients at the nodes of the slave surface based on values of COEF_CONT
        and COEF_FROT
        
        Returns:
            list[FieldOnNodesReal]: coefficients (COEF_CONT and COEF_FROT)
        """
    def contactData(self, pairing: ContactPairing, material: MaterialField, initial_contact: bool) -> FieldOnCellsReal:
        """
        Compute contact data as input to compute contact forces and matrices.
        
        Arguments:
            pairing (ContactPairing): pairing object
            material (MaterialField): material field
            initial_contact (bool): True to use value in contact definition (CONTACT_INIT).
        
        Returns:
            FieldOnCellsReal: contact data
        """
    def getVerbosity(self) -> int:
        """
        Get level of verbosity
        0- without
        1- normal
        2- detailled
        
        Returns:
            int: level of verbosity
        """
    def hasVirtualCells(self, pairing: ContactPairing) -> bool:
        """
        Detect if virtual cells has been created
        
        Arguments:
            pairing (ContactPairing): pairing object
        
        Returns:
            bool: surfaces have been paired
        """
    def setVerbosity(self, level: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Set level of verbosity
        0- without
        1- normal (default)
        2- detailled
        
        Arguments:
            level (int) : level of verbosity
        """
class CouplingMethod:
    """
    Enumeration for coupling method.
        
    """
    Lagrangian: typing.ClassVar[CouplingMethod]
    Nitsche: typing.ClassVar[CouplingMethod]
    Penalization: typing.ClassVar[CouplingMethod]
    Undefined: typing.ClassVar[CouplingMethod]
    __members__: typing.ClassVar[dict[str, CouplingMethod]]
    @typing.overload
    def __eq__(self, other: CouplingMethod) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: CouplingMethod) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class CouplingZonePairing(DataStructure):
    """
    Object to create contact pairing.
    """
    @typing.overload
    def __init__(self, arg0: BaseMesh, arg1: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: BaseMesh) -> None:
        ...
    def check(self, model: Model) -> None:
        """
        Check common nodes and normals.
        
        Arguments:
            model [Model]: model.
        """
    def setCoefficient(self, coef_pena: typing.SupportsFloat | typing.SupportsIndex) -> None:
        """
        Set penalization's coefficient.
        
        Arguments:
            coef_pena [float]: penalization's coefficient.
        """
    def setMasterGroupsOfCells(self, groups_name: collections.abc.Sequence[str]) -> None:
        """
        Set master's side.
        
        Arguments:
            groups_name [list[str]]: list of groups.
        """
    def setMethod(self, method: CouplingMethod) -> None:
        """
        Set method.
        
        Returns:
            method [CouplingMethod]: method.
        """
    def setPairingParameters(self, parameters: PairingParameter) -> None:
        """
        Set pairing parameters.
        
        Arguments:
            parameters [PairingParameter]: PairingParameterPtr.
        """
    def setSlaveGroupsOfCells(self, groups_name: collections.abc.Sequence[str]) -> None:
        """
        Set slave's side.
        
        Arguments:
            groups_name [list[str]]: list of groups.
        """
    def setVerbosity(self, verbosity: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Set verbosity.
        
        Arguments:
            verbosity [float]: verbosity level.
        """
class CouplingPairingData(DataStructure):
    """
    Object to store coupling pairing.
    """
    def __init__(self, arg0: FieldOnCellsReal, arg1: FieldOnCellsReal) -> None:
        ...
    def getFiniteElementDescriptor(self) -> FiniteElementDescriptor:
        """
        Return Finite Element Descriptor for virtual cells from pairing.
        
        Returns:
            FiniteElementDescriptor: finite element for virtual cells
        """
    def getHHOProjector(self) -> FieldOnCellsReal:
        """
        Get HHO L2-projector
        
        Argument:
            pairing [FieldOnCellsReal]: pairing.
        
        Returns:
            FieldOnCellsRealPtr: L2-projector.
        """
    def getPairingField(self) -> FieldOnCellsReal:
        """
        Get intersection points
        
        Returns:
            FieldOnCellsReal: intersection points.
        """
class CouplingPairing(DataStructure):
    """
    Object to create coupling pairing.
    """
    def __init__(self, arg0: Model, arg1: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def addZone(self, zone: CouplingZonePairing) -> None:
        """
        Add a new zone of coupling;
        
        Argument:
            zone [CouplingZonePairing]: zone.
        """
    def compute(self) -> bool:
        """
        Compute the pairing quantitie
        
        Returns:
            bool: True if the pairing quantities are updated appropriately
        """
    def getData(self) -> CouplingPairingData:
        """
        Get data from pairing - pairing info and HHO projector.
        
        Returns:
        CouplingPairingData: Object containing the pairing field and the HHO
        projector field. The HHO projector field is None when no HHO
        elements are present.
        """
    def getFiniteElementDescriptor(self) -> FiniteElementDescriptor:
        """
        Return Finite Element Descriptor for virtual cells from pairing.
        
        Returns:
            FiniteElementDescriptor: finite element for virtual cells
        """
    def getMesh(self) -> BaseMesh:
        """
        Mesh
        
        Returns:
            BaseMesh: the mesh
        """
    def getNumberOfPairs(self) -> int:
        """
        Return number of pairs
        
        Returns:
            int: number of pairs
        """
class BaseAssemblyMatrix(DataStructure):
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: str) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: PhysicalProblem, arg1: str) -> None:
        ...
    def getCalculOption(self) -> str:
        """
                    Return the option of CALCUL.
        
                    Returns:
                        str: Name of the option.
        """
    def getDOFNumbering(self) -> BaseDOFNumbering:
        ...
    def getDirichletBCDOFs(self) -> list[int]:
        """
        Return a vector with DOFs eliminated by Dirichlet boundaries conditions (if it exists)
        
        Returns:
            tuple(int): a vector with DOFs eliminated by Dirichlet boundaries conditions of
                size = neq + 1,
                tuple(ieq = 0, neq - 1) = 1 then DOF eliminated else 0,
                tuple(neq) = number of DOFs eliminated.
        """
    def getLagrangeScaling(self) -> float:
        """
        Return the scaling used for Lagrange multipliers. It returns 1 if no Lagrange.
        
        Returns:
            float: scaling used for Lagrange multipliers. It returns 1 if no Lagrange
            are present.
        """
    def getMesh(self) -> BaseMesh:
        """
        Return the mesh.
        
        Returns:
            Mesh: a pointer to the mesh
        """
    def hasDirichletEliminationDOFs(self) -> bool:
        """
        Tell if matrix has some DOFs eliminated by Dirichlet boundaries conditions.
        
        Returns:
            bool: *True* if matrix has some DOFs eliminated by Dirichlet boundaries conditions else *False*
        """
    def isBuilt(self) -> bool:
        """
        Tell if the matrix has already been built.
        
        Returns:
            bool: *True* if the matrix has been built.
        """
    def isFactorized(self) -> bool:
        """
        Tell if the matrix is factorized.
        
        Returns:
            bool: *True* if the matrix is factorized, *False* otherwise.
        """
    def isSymmetric(self) -> bool:
        """
                    Return True if matrix is symmetric
        """
    def print(self, format: str = 'ASTER', unit: typing.SupportsInt | typing.SupportsIndex = 6) -> None:
        """
                    Print the matrix in code_aster or matlab format (with information on the DOF).
        
                    Arguments:
                        format (str): 'ASTER' (default) or 'MATLAB'
        """
    def setDOFNumbering(self, arg0: BaseDOFNumbering) -> None:
        ...
    def setSolverName(self, arg0: str) -> None:
        ...
    def symmetrize(self) -> None:
        """
                    Make the assembly matrix symmetric in place
        """
    def transpose(self) -> None:
        """
                    Return the transpose of the matrix in place.
        """
    def updateDOFNumbering(self) -> None:
        ...
    def zeroDirichletBCDOFs(self, arg0: FieldOnNodesReal) -> None:
        """
        Zero the Dirichlet BC DOFs in the given field
        
        Arguments:
            field (FieldOnNodesReal): the field to modify
        """
class AssemblyMatrixDisplacementReal(BaseAssemblyMatrix):
    @staticmethod
    @typing.overload
    def assemble(*args, **kwargs) -> None:
        """
                        Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (ElementaryMatrixReal) : elementary matrix to assemble.
                            listOfLoads (ListOfLoads) : list of loads to assemble
        """
    @staticmethod
    @typing.overload
    def assemble(*args, **kwargs) -> None:
        """
                        Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (ElementaryMatrixReal) : elementary matrix to assemble.
                            dirichlet (DirichletBC) : dirichlet BC to impose.
        """
    def __add__(self, arg0: AssemblyMatrixDisplacementReal) -> AssemblyMatrixDisplacementReal:
        ...
    def __getitem__(self, indices: tuple[typing.SupportsInt | typing.SupportsIndex, typing.SupportsInt | typing.SupportsIndex]) -> float:
        """
        Return one matrix coefficient.
        
        Only supports Morse storage. A coefficient absent from the profile is zero.
        UpdateValuePointers() has to be called first.
        
        Arguments:
            indices (int, int): Local row and column DOF indices (i_row, j_col), both zero-based.
        
        Returns:
            float: value of the matritx at (i_row, j_col)
        """
    def __iadd__(self, arg0: AssemblyMatrixDisplacementReal) -> AssemblyMatrixDisplacementReal:
        ...
    def __imul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> AssemblyMatrixDisplacementReal:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: PhysicalProblem) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: AssemblyMatrixDisplacementReal) -> None:
        ...
    def __isub__(self, arg0: AssemblyMatrixDisplacementReal) -> AssemblyMatrixDisplacementReal:
        ...
    def __mul__(self, arg0: FieldOnNodesReal) -> FieldOnNodesReal:
        ...
    def __neg__(self) -> AssemblyMatrixDisplacementReal:
        ...
    def __rmul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> AssemblyMatrixDisplacementReal:
        ...
    def __sub__(self, arg0: AssemblyMatrixDisplacementReal) -> AssemblyMatrixDisplacementReal:
        ...
    def applyDirichletBC(self, arg0: FieldOnNodesReal, arg1: FieldOnNodesReal) -> None:
        """
        Apply the DirichletBC into the Rhs (aka kinematic aka no Lagrange multipliers).
        
        Arguments:
            DirichletBC [FieldOnNodes] the values on the DirichletBC.
            Rhs [FieldOnNodes] The residual to be modified.
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[ElementaryMatrix<double, ...], listOfLoads: ListOfLoads = None) -> None:
        """
                        Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (list[ElementaryMatrixReal]) : list elementary matrix to assemble.
                            listOfLoads (ListOfLoads) : list of loads to assemble
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[tuple[ElementaryMatrix<double, ..., typing.SupportsFloat | typing.SupportsIndex]], listOfLoads: ListOfLoads = None) -> None:
        """
                        Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (list[ElementaryMatrixReal, float]) : list of pair composed of an
                            elementary matrix and the multiplicatif coefficent to assemble.
                            listOfLoads (ListOfLoads) : list of loads to assemble
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[ElementaryMatrix<double, ...], dirichlet: DirichletBC) -> None:
        """
                        Arguments:
                            elemMatrix (list[ElementaryMatrixReal]) : list elementary matrix to assemble.
                            dirichlet (DirichletBC) : dirichlet BC to impose.
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[ElementaryMatrix<double, ...], dirichlet: collections.abc.Sequence[DirichletBC]) -> None:
        """
                        Arguments:
                            elemMatrix (list[ElementaryMatrixReal]) : list elementary matrix to assemble.
                            dirichlet (list[DirichletBC]) : dirichlet BC to impose.
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[tuple[ElementaryMatrix<double, ..., typing.SupportsFloat | typing.SupportsIndex]], dirichlet: DirichletBC) -> None:
        """
                        Arguments:
                            elemMatrix (list[ElementaryMatrixReal, float]) : list of pair composed of an
                            elementary matrix and the multiplicatif coefficent to assemble.
                            dirichlet (DirichletBC) : dirichlet BC to impose.
        """
    def copy(self) -> AssemblyMatrixDisplacementReal:
        ...
    def defineSolver(self) -> None:
        ...
    def extractSubMatrix(self, fed: FiniteElementDescriptor, option: str, parameter: str) -> ...:
        """
        Extract a sub-matrix.
        
        Arguments:
            fed [FiniteElementDescriptor] extract sub-matrix for element of fed.
            option [str] Option to known which dofs to extract.
            parameter [str] parameter of the option to known which dofs to extract.
        
        Returns:
            [ElementaryMatrixReal]: elementary matrix extracted.
        """
    def getLowerValues(self) -> list[float]:
        ...
    def getUpperValues(self) -> list[float]:
        ...
    def scale(self, arg0: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], arg1: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        """
        Scale the matrix in place using right and left multiplication by diagonal matrices stored as vectors
        
        Arguments:
            lvect (list[float]): List of the values.
            rvect (list[float]): List of the values.
        """
    def setValues(self, arg0: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], arg1: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], arg2: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        """
        Erase the assembly matrix and set new values in it.
        
        The new values are in coordinate format (i, j, aij). The matrix  must be stored in CSR format.
        There is no rule for the indices - they can be in arbitrary order and can be repeated. Repeated
        indices are sumed according to an assembly process.
        
        Arguments:
            idx (list[int]): List of the row indices.
            jdx (list[int]): List of the column indices.
            values (list[float]): List of the values.
        """
    def size(self, local: bool = True) -> list[int]:
        """
        Get the size of the matrix
        
        Arguments:
            local (bool) local or global size
        """
    def updateValuePointers(self) -> None:
        """
        Update pointers.
        """
class AssemblyMatrixEliminatedReal(AssemblyMatrixDisplacementReal):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class AssemblyMatrixDisplacementComplex(BaseAssemblyMatrix):
    @staticmethod
    @typing.overload
    def assemble(*args, **kwargs) -> None:
        """
                        Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (ElementaryMatrixReal) : elementary matrix to assemble.
                            listOfLoads (ListOfLoads) : list of loads to assemble
        """
    @staticmethod
    @typing.overload
    def assemble(*args, **kwargs) -> None:
        """
                        Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (ElementaryMatrixReal) : elementary matrix to assemble.
                            dirichlet (DirichletBC) : dirichlet BC to impose.
        """
    def __getitem__(self, indices: tuple[typing.SupportsInt | typing.SupportsIndex, typing.SupportsInt | typing.SupportsIndex]) -> complex:
        """
        Return one matrix coefficient.
        
        Only supports Morse storage. A coefficient absent from the profile is zero.
        UpdateValuePointers() has to be called first.
        
        Arguments:
            indices ([int, int]): Local row and column DOF indices (i_row, j_col), both zero-based.
        
        Returns:
            cmplx: value of the matritx at (i_row, j_col)
        """
    def __imul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> AssemblyMatrixDisplacementComplex:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def __mul__(self, arg0: FieldOnNodesComplex) -> FieldOnNodesComplex:
        ...
    def __neg__(self) -> AssemblyMatrixDisplacementComplex:
        ...
    def __rmul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> AssemblyMatrixDisplacementComplex:
        ...
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[..., ...], listOfLoads: ListOfLoads = None) -> None:
        """
                        Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (list[ElementaryMatrixReal]) : list elementary matrix to assemble.
                            listOfLoads (ListOfLoads) : list of loads to assemble
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[tuple[..., ..., typing.SupportsFloat | typing.SupportsIndex]], listOfLoads: ListOfLoads = None) -> None:
        """
                        Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (list[ElementaryMatrixReal, float]) : list of pair composed of an
                            elementary matrix and the multiplicatif coefficent to assemble.
                            listOfLoads (ListOfLoads) : list of loads to assemble
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[..., ...], dirichlet: DirichletBC) -> None:
        """
                        Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (list[ElementaryMatrixReal]) : list elementary matrix to assemble.
                            dirichlet (DirichletBC) : dirichlet BC to impose.
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[..., ...], dirichlet: collections.abc.Sequence[DirichletBC]) -> None:
        """
                        Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (list[ElementaryMatrixReal]) : list elementary matrix to assemble.
                            dirichlet (list[DirichletBC]) : dirichlet BC to impose.
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[tuple[..., ..., typing.SupportsFloat | typing.SupportsIndex]], dirichlet: DirichletBC) -> None:
        """
                        Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (list[ElementaryMatrixReal, float]) : list of pair composed of an
                            elementary matrix and the multiplicatif coefficent to assemble.
                            dirichlet (DirichletBC) : dirichlet BC to impose.
        """
    def copy(self) -> AssemblyMatrixDisplacementComplex:
        ...
    def defineSolver(self) -> None:
        ...
    def extractSubMatrix(self, fed: FiniteElementDescriptor, option: str, parameter: str) -> ...:
        """
        Extract a sub-matrix.
        
        Arguments:
            fed [FiniteElementDescriptor] extract sub-matrix for element of fed.
            option [str] Option to known which dofs to extract.
            parameter [str] parameter of the option to known which dofs to extract.
        
        Returns:
            [ElementaryMatrixComplex]: elementary matrix extracted.
        """
    def getLowerValues(self) -> list[complex]:
        ...
    def getUpperValues(self) -> list[complex]:
        ...
    def setValues(self, arg0: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], arg1: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], arg2: collections.abc.Sequence[complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex]) -> None:
        """
        Erase the assembly matrix and set new values in it.
        
        The new values are in coordinate format (i, j, aij). The matrix  must be stored in CSR format.
        There is no rule for the indices - they can be in arbitrary order and can be repeated. Repeated
        indices are sumed according to an assembly process.
        
        Arguments:
            idx (list[int]): List of the row indices.
            jdx (list[int]): List of the column indices.
            values (list[float]): List of the values.
        """
    def transposeConjugate(self) -> None:
        ...
    def updateValuePointers(self) -> None:
        """
        Update pointers.
        """
class AssemblyMatrixTemperatureReal(BaseAssemblyMatrix):
    @staticmethod
    @typing.overload
    def assemble(*args, **kwargs) -> None:
        """
                        Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (ElementaryMatrixReal) : elementary matrix to assemble.
                            listOfLoads (ListOfLoads) : list of loads to assemble
        """
    @staticmethod
    @typing.overload
    def assemble(*args, **kwargs) -> None:
        """
                       Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (ElementaryMatrixReal) : elementary matrix to assemble.
                            dirichlet (DirichletBC) : dirichlet BC to impose.
        """
    def __add__(self, arg0: AssemblyMatrixTemperatureReal) -> AssemblyMatrixTemperatureReal:
        ...
    def __getitem__(self, indices: tuple[typing.SupportsInt | typing.SupportsIndex, typing.SupportsInt | typing.SupportsIndex]) -> float:
        """
        Return one matrix coefficient.
        
        Only supports Morse storage. A coefficient absent from the profile is zero.
        UpdateValuePointers() has to be called first.
        
        Arguments:
            indices (int, int): Local row and column DOF indices (i_row, j_col), both zero-based.
        
        Returns:
            float: value of the matritx at (i_row, j_col)
        """
    def __iadd__(self, arg0: AssemblyMatrixTemperatureReal) -> AssemblyMatrixTemperatureReal:
        ...
    def __imul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> AssemblyMatrixTemperatureReal:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: PhysicalProblem) -> None:
        ...
    def __isub__(self, arg0: AssemblyMatrixTemperatureReal) -> AssemblyMatrixTemperatureReal:
        ...
    def __mul__(self, arg0: FieldOnNodesReal) -> FieldOnNodesReal:
        ...
    def __neg__(self) -> AssemblyMatrixTemperatureReal:
        ...
    def __rmul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> AssemblyMatrixTemperatureReal:
        ...
    def __sub__(self, arg0: AssemblyMatrixTemperatureReal) -> AssemblyMatrixTemperatureReal:
        ...
    def applyDirichletBC(self, arg0: FieldOnNodesReal, arg1: FieldOnNodesReal) -> None:
        """
        Apply the DirichletBC into the Rhs (aka kinematic aka no Lagrange multipliers).
        
        Arguments:
            DirichletBC [FieldOnNodes] the values on the DirichletBC.
            Rhs [FieldOnNodes] The residual to be modified.
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[ElementaryMatrix<double, ...], listOfLoads: ListOfLoads = None) -> None:
        """
                        Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (list[ElementaryMatrixReal]) : list elementary matrix to assemble.
                            listOfLoads (ListOfLoads) : list of loads to assemble
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[tuple[ElementaryMatrix<double, ..., typing.SupportsFloat | typing.SupportsIndex]], listOfLoads: ListOfLoads = None) -> None:
        """
                        Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (list[ElementaryMatrixReal, float]) : list of pair composed of an
                            elementary matrix and the multiplicatif coefficent to assemble.
                            listOfLoads (ListOfLoads) : list of loads to assemble
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[ElementaryMatrix<double, ...], dirichlet: DirichletBC) -> None:
        """
                         Arguments:
                            elemMatrix (list[ElementaryMatrixReal]) : list elementary matrix to assemble.
                            dirichlet (DirichletBC) : dirichlet BC to impose.
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[ElementaryMatrix<double, ...], dirichlet: collections.abc.Sequence[DirichletBC]) -> None:
        """
                        Arguments:
                            elemMatrix (list[ElementaryMatrixReal]) : list elementary matrix to assemble.
                            dirichlet (list[DirichletBC]) : dirichlet BC to impose.
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[tuple[ElementaryMatrix<double, ..., typing.SupportsFloat | typing.SupportsIndex]], dirichlet: DirichletBC) -> None:
        """
                        Arguments:
                            elemMatrix (list[ElementaryMatrixReal, float]) : list of pair composed of an
                            elementary matrix and the multiplicatif coefficent to assemble.
                            dirichlet (DirichletBC) : dirichlet BC to impose.
        """
    def copy(self) -> AssemblyMatrixTemperatureReal:
        ...
    def defineSolver(self) -> None:
        ...
    def extractSubMatrix(self, fed: FiniteElementDescriptor, option: str, parameter: str) -> ...:
        """
        Extract a sub-matrix.
        
        Arguments:
            fed [FiniteElementDescriptor] extract sub-matrix for element of fed.
            option [str] Option to known which dofs to extract.
            parameter [str] parameter of the option to known which dofs to extract.
        
        Returns:
            [ElementaryMatrixReal]: elementary matrix extracted.
        """
    def getLowerValues(self) -> list[float]:
        ...
    def getUpperValues(self) -> list[float]:
        ...
    def scale(self, arg0: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], arg1: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        """
        Scale the matrix in place using right and left multiplication by diagonal matrices stored as vectors
        
        Arguments:
            lvect (list[float]): List of the values.
            rvect (list[float]): List of the values.
        """
    def setValues(self, arg0: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], arg1: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], arg2: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        """
        Erase the assembly matrix and set new values in it.
        
        The new values are in coordinate format (i, j, aij). The matrix  must be stored in CSR format.
        There is no rule for the indices - they can be in arbitrary order and can be repeated. Repeated
        indices are sumed according to an assembly process.
        
        Arguments:
            idx (list[int]): List of the row indices.
            jdx (list[int]): List of the column indices.
            values (list[float]): List of the values.
        """
    def size(self, local: bool = True) -> list[int]:
        """
        Get the size of the matrix
        
        Arguments:
            local (bool) local or global size
        """
    def updateValuePointers(self) -> None:
        """
        Update pointers.
        """
class AssemblyMatrixTemperatureComplex(BaseAssemblyMatrix):
    @staticmethod
    @typing.overload
    def assemble(*args, **kwargs) -> None:
        """
                        Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (ElementaryMatrixReal) : elementary matrix to assemble.
                            listOfLoads (ListOfLoads) : list of loads to assemble
        """
    @staticmethod
    @typing.overload
    def assemble(*args, **kwargs) -> None:
        """
                       Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (ElementaryMatrixReal) : elementary matrix to assemble.
                            dirichlet (DirichletBC) : dirichlet BC to impose.
        """
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[..., ...], listOfLoads: ListOfLoads = None) -> None:
        """
                        Assembly matrix from elementar matrices added.
        
                        Arguments:
                            clean (bool) : Clean elementary matrices after building (default = true)
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[tuple[..., ..., typing.SupportsFloat | typing.SupportsIndex]], listOfLoads: ListOfLoads = None) -> None:
        """
                        Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (list[ElementaryMatrixReal, float]) : list of pair composed of an
                            elementary matrix and the multiplicatif coefficent to assemble.
                            listOfLoads (ListOfLoads) : list of loads to assemble
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[..., ...], dirichlet: DirichletBC) -> None:
        """
                         Arguments:
                            elemMatrix (list[ElementaryMatrixReal]) : list elementary matrix to assemble.
                            dirichlet (DirichletBC) : dirichlet BC to impose.
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[tuple[..., ..., typing.SupportsFloat | typing.SupportsIndex]], dirichlet: DirichletBC) -> None:
        """
                        Arguments:
                            elemMatrix (list[ElementaryMatrixReal, float]) : list of pair composed of an
                            elementary matrix and the multiplicatif coefficent to assemble.
                            dirichlet (DirichletBC) : dirichlet BC to impose.
        """
    def transposeConjugate(self) -> None:
        ...
class AssemblyMatrixPressureReal(BaseAssemblyMatrix):
    @staticmethod
    @typing.overload
    def assemble(*args, **kwargs) -> None:
        """
                        Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (ElementaryMatrixReal) : elementary matrix to assemble.
                            listOfLoads (ListOfLoads) : list of loads to assemble
        """
    @staticmethod
    @typing.overload
    def assemble(*args, **kwargs) -> None:
        """
                       Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (ElementaryMatrixReal) : elementary matrix to assemble.
                            dirichlet (DirichletBC) : dirichlet BC to impose.
        """
    def __add__(self, arg0: AssemblyMatrixPressureReal) -> AssemblyMatrixPressureReal:
        ...
    def __iadd__(self, arg0: AssemblyMatrixPressureReal) -> AssemblyMatrixPressureReal:
        ...
    def __imul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> AssemblyMatrixPressureReal:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def __isub__(self, arg0: AssemblyMatrixPressureReal) -> AssemblyMatrixPressureReal:
        ...
    def __mul__(self, arg0: FieldOnNodesReal) -> FieldOnNodesReal:
        ...
    def __neg__(self) -> AssemblyMatrixPressureReal:
        ...
    def __rmul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> AssemblyMatrixPressureReal:
        ...
    def __sub__(self, arg0: AssemblyMatrixPressureReal) -> AssemblyMatrixPressureReal:
        ...
    def applyDirichletBC(self, arg0: FieldOnNodesReal, arg1: FieldOnNodesReal) -> None:
        """
        Apply the DirichletBC into the Rhs (aka kinematic aka no Lagrange multipliers).
        
        Arguments:
            DirichletBC [FieldOnNodes] the values on the DirichletBC.
            Rhs [FieldOnNodes] The residual to be modified.
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[ElementaryMatrix<double, ...], listOfLoads: ListOfLoads = None) -> None:
        """
                        Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (list[ElementaryMatrixReal]) : list elementary matrix to assemble.
                            listOfLoads (ListOfLoads) : list of loads to assemble
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[tuple[ElementaryMatrix<double, ..., typing.SupportsFloat | typing.SupportsIndex]], listOfLoads: ListOfLoads = None) -> None:
        """
                        Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (list[ElementaryMatrixReal, float]) : list of pair composed of an
                            elementary matrix and the multiplicatif coefficent to assemble.
                            listOfLoads (ListOfLoads) : list of loads to assemble
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[ElementaryMatrix<double, ...], dirichlet: DirichletBC) -> None:
        """
                         Arguments:
                            elemMatrix (list[ElementaryMatrixReal]) : list elementary matrix to assemble.
                            dirichlet (DirichletBC) : dirichlet BC to impose.
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[tuple[ElementaryMatrix<double, ..., typing.SupportsFloat | typing.SupportsIndex]], dirichlet: DirichletBC) -> None:
        """
                        Arguments:
                            elemMatrix (list[ElementaryMatrixReal, float]) : list of pair composed of an
                            elementary matrix and the multiplicatif coefficent to assemble.
                            dirichlet (DirichletBC) : dirichlet BC to impose.
        """
    def copy(self) -> AssemblyMatrixPressureReal:
        ...
    def setValues(self, arg0: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], arg1: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], arg2: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        """
        Erase the assembly matrix and set new values in it.
        
        The new values are in coordinate format (i, j, aij). The matrix  must be stored in CSR format.
        There is no rule for the indices - they can be in arbitrary order and can be repeated. Repeated
        indices are sumed according to an assembly process.
        
        Arguments:
            idx (list[int]): List of the row indices.
            jdx (list[int]): List of the column indices.
            values (list[float]): List of the values.
        """
class AssemblyMatrixPressureComplex(BaseAssemblyMatrix):
    @staticmethod
    @typing.overload
    def assemble(*args, **kwargs) -> None:
        """
                        Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (ElementaryMatrixReal) : elementary matrix to assemble.
                            listOfLoads (ListOfLoads) : list of loads to assemble
        """
    @staticmethod
    @typing.overload
    def assemble(*args, **kwargs) -> None:
        """
                       Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (ElementaryMatrixReal) : elementary matrix to assemble.
                            dirichlet (DirichletBC) : dirichlet BC to impose.
        """
    def __add__(self, arg0: AssemblyMatrixPressureComplex) -> AssemblyMatrixPressureComplex:
        ...
    def __iadd__(self, arg0: AssemblyMatrixPressureComplex) -> AssemblyMatrixPressureComplex:
        ...
    def __imul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> AssemblyMatrixPressureComplex:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def __isub__(self, arg0: AssemblyMatrixPressureComplex) -> AssemblyMatrixPressureComplex:
        ...
    def __mul__(self, arg0: FieldOnNodesComplex) -> FieldOnNodesComplex:
        ...
    def __neg__(self) -> AssemblyMatrixPressureComplex:
        ...
    def __rmul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> AssemblyMatrixPressureComplex:
        ...
    def __sub__(self, arg0: AssemblyMatrixPressureComplex) -> AssemblyMatrixPressureComplex:
        ...
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[..., ...], listOfLoads: ListOfLoads = None) -> None:
        """
                        Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (list[ElementaryMatrixReal]) : list elementary matrix to assemble.
                            listOfLoads (ListOfLoads) : list of loads to assemble
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[tuple[..., ..., typing.SupportsFloat | typing.SupportsIndex]], listOfLoads: ListOfLoads = None) -> None:
        """
                        Assembly matrix from elementar matrices and list of loads.
        
                        Arguments:
                            elemMatrix (list[ElementaryMatrixReal, float]) : list of pair composed of an
                            elementary matrix and the multiplicatif coefficent to assemble.
                            listOfLoads (ListOfLoads) : list of loads to assemble
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[..., ...], dirichlet: DirichletBC) -> None:
        """
                         Arguments:
                            elemMatrix (list[ElementaryMatrixReal]) : list elementary matrix to assemble.
                            dirichlet (DirichletBC) : dirichlet BC to impose.
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[tuple[..., ..., typing.SupportsFloat | typing.SupportsIndex]], dirichlet: DirichletBC) -> None:
        """
                        Arguments:
                            elemMatrix (list[ElementaryMatrixReal, float]) : list of pair composed of an
                            elementary matrix and the multiplicatif coefficent to assemble.
                            dirichlet (DirichletBC) : dirichlet BC to impose.
        """
    @typing.overload
    def assemble(self, elemMatrix: collections.abc.Sequence[..., ...], dirichlet: collections.abc.Sequence[DirichletBC]) -> None:
        """
                        Arguments:
                            elemMatrix (list[ElementaryMatrixReal]) : list elementary matrix to assemble.
                            dirichlet (list[DirichletBC]) : dirichlet BC to impose.
        """
    def copy(self) -> AssemblyMatrixPressureComplex:
        ...
    def defineSolver(self) -> None:
        ...
    def getLowerValues(self) -> list[complex]:
        ...
    def getUpperValues(self) -> list[complex]:
        ...
    def transposeConjugate(self) -> None:
        ...
class ElementaryTermReal(DataField):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def exists(self) -> bool:
        """
                    Return True if it exists
        
                    Returns:
                        bool: True if exist
        """
    def getFiniteElementDescriptor(self) -> FiniteElementDescriptor:
        """
                    Return the finite element descriptor
        
                    Returns:
                        FiniteElementDescriptor: finite element descriptor
        """
    def getLocatedComponent(self) -> str:
        """
                    Return the local mode.
        
                    Returns:
                        str: the local mode
        """
    def getMesh(self) -> BaseMesh:
        """
                    Return the mesh
        
                    Returns:
                        BaseMesh: a pointer to the mesh
        """
    def getOption(self) -> str:
        """
                    Return the optior used to compute it
        
                    Returns:
                        str: name of the option
        """
    def getPhysicalQuantity(self) -> str:
        """
                    Return the physical quantity
        
                    Returns:
                        str: name of the physical quantity
        """
    def getValues(self) -> JeveuxCollection:
        """
                    Return the values of the field.
        
                    Returns:
                        list[list[float]]: values
        """
class ElementaryTermComplex(DataField):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def exists(self) -> bool:
        """
                    Return True if it exists
        
                    Returns:
                        bool: True if exist
        """
    def getFiniteElementDescriptor(self) -> FiniteElementDescriptor:
        """
                    Return the finite element descriptor
        
                    Returns:
                        FiniteElementDescriptor: finite element descriptor
        """
    def getLocatedComponent(self) -> str:
        """
                    Return the local mode.
        
                    Returns:
                        str: the local mode
        """
    def getMesh(self) -> BaseMesh:
        """
                    Return the mesh
        
                    Returns:
                        BaseMesh: a pointer to the mesh
        """
    def getOption(self) -> str:
        """
                    Return the optior used to compute it
        
                    Returns:
                        str: name of the option
        """
    def getPhysicalQuantity(self) -> str:
        """
                    Return the physical quantity
        
                    Returns:
                        str: name of the physical quantity
        """
class BaseElementaryMatrix(DataStructure):
    def getModel(self) -> Model:
        ...
    def setModel(self, arg0: Model) -> None:
        ...
class ElementaryMatrixDisplacementReal(BaseElementaryMatrix):
    def __imul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> ElementaryMatrixDisplacementReal:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model, arg1: str) -> None:
        ...
    @typing.overload
    def addElementaryTerm(self, arg0: ElementaryTermReal) -> None:
        ...
    @typing.overload
    def addElementaryTerm(self, arg0: collections.abc.Sequence[ElementaryTermReal]) -> None:
        ...
    def build(self) -> bool:
        ...
    def getElementaryTerms(self) -> list[ElementaryTermReal]:
        ...
    def getFiniteElementDescriptors(self) -> list[FiniteElementDescriptor]:
        ...
    def getMesh(self) -> BaseMesh:
        ...
    def getNumberOfElementaryTerms(self) -> int:
        ...
    def hasElementaryTerms(self) -> bool:
        ...
class ElementaryMatrixDisplacementComplex(BaseElementaryMatrix):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model, arg1: str) -> None:
        ...
    @typing.overload
    def addElementaryTerm(self, arg0: ElementaryTermComplex) -> None:
        ...
    @typing.overload
    def addElementaryTerm(self, arg0: collections.abc.Sequence[ElementaryTermComplex]) -> None:
        ...
    def build(self) -> bool:
        ...
    def getElementaryTerms(self) -> list[ElementaryTermComplex]:
        ...
    def getFiniteElementDescriptors(self) -> list[FiniteElementDescriptor]:
        ...
    def getMesh(self) -> BaseMesh:
        ...
    def getNumberOfElementaryTerms(self) -> int:
        ...
    def hasElementaryTerms(self) -> bool:
        ...
class ElementaryMatrixTemperatureReal(BaseElementaryMatrix):
    def __imul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> ElementaryMatrixTemperatureReal:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model, arg1: str) -> None:
        ...
    @typing.overload
    def addElementaryTerm(self, arg0: ElementaryTermReal) -> None:
        ...
    @typing.overload
    def addElementaryTerm(self, arg0: collections.abc.Sequence[ElementaryTermReal]) -> None:
        ...
    def build(self) -> bool:
        ...
    def getElementaryTerms(self) -> list[ElementaryTermReal]:
        ...
    def getFiniteElementDescriptors(self) -> list[FiniteElementDescriptor]:
        ...
    def getMesh(self) -> BaseMesh:
        ...
    def getNumberOfElementaryTerms(self) -> int:
        ...
    def hasElementaryTerms(self) -> bool:
        ...
class ElementaryMatrixPressureComplex(BaseElementaryMatrix):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model, arg1: str) -> None:
        ...
    @typing.overload
    def addElementaryTerm(self, arg0: ElementaryTermComplex) -> None:
        ...
    @typing.overload
    def addElementaryTerm(self, arg0: collections.abc.Sequence[ElementaryTermComplex]) -> None:
        ...
    def build(self) -> bool:
        ...
    def getElementaryTerms(self) -> list[ElementaryTermComplex]:
        ...
    def getFiniteElementDescriptors(self) -> list[FiniteElementDescriptor]:
        ...
    def getMesh(self) -> BaseMesh:
        ...
    def getNumberOfElementaryTerms(self) -> int:
        ...
    def hasElementaryTerms(self) -> bool:
        ...
class BaseElementaryVector(DataStructure):
    @typing.overload
    def __init__(self, arg0: str, arg1: str, arg2: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    def addSubstructuring(self, arg0: collections.abc.Mapping[str, collections.abc.Sequence[str]]) -> None:
        ...
    def assembleWithLoadFunctions(self, dofNume: BaseDOFNumbering, loads: ListOfLoads, time: typing.SupportsFloat | typing.SupportsIndex = 0.0) -> FieldOnNodesReal:
        ...
    def assembleWithMask(self, arg0: BaseDOFNumbering, arg1: FieldOnCellsLong, arg2: typing.SupportsInt | typing.SupportsIndex) -> FieldOnNodesReal:
        ...
    def build(self, FED: collections.abc.Sequence[FiniteElementDescriptor] = []) -> bool:
        ...
class ElementaryVectorReal(BaseElementaryVector):
    @typing.overload
    def __init__(self, arg0: str, arg1: str, arg2: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def addElementaryTerm(self, term: ElementaryTermReal) -> None:
        """
                    Add elementary term
        
                    Arguments:
                        term (ElementaryTermReal): elementary term
        """
    @typing.overload
    def addElementaryTerm(self, terms: collections.abc.Sequence[ElementaryTermReal]) -> None:
        """
                    Add vector of elementary term
        
                    Arguments:
                        terms (list[ElementaryTermReal]): vector of elementary term
        """
    def assemble(self, dofNume: BaseDOFNumbering, minimum: bool = False) -> FieldOnNodesReal:
        ...
    def getElementaryTerms(self) -> list[ElementaryTermReal]:
        ...
    def getFiniteElementDescriptor(self) -> list[FiniteElementDescriptor]:
        ...
    def getNumberOfElementaryTerms(self) -> int:
        ...
    def getVeass(self) -> FieldOnNodesReal:
        ...
    def setVeass(self, arg0: FieldOnNodesReal, arg1: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
class ElementaryVectorComplex(BaseElementaryVector):
    @typing.overload
    def __init__(self, arg0: str, arg1: str, arg2: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def addElementaryTerm(self, term: ElementaryTermComplex) -> None:
        """
                    Add elementary term
        
                    Arguments:
                        term (ElementaryTermComplex): elementary term
        """
    @typing.overload
    def addElementaryTerm(self, terms: collections.abc.Sequence[ElementaryTermComplex]) -> None:
        """
                    Add vector of elementary term
        
                    Arguments:
                        terms (list[ElementaryTermComplex]): vector of elementary term
        """
    def assemble(self, dofNume: BaseDOFNumbering, minimum: bool = False) -> FieldOnNodesComplex:
        ...
    def getElementaryTerms(self) -> list[ElementaryTermComplex]:
        ...
    def getNumberOfElementaryTerms(self) -> int:
        ...
    def getVeass(self) -> FieldOnNodesComplex:
        ...
    def setVeass(self, arg0: FieldOnNodesComplex, arg1: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
class ElementaryVectorDisplacementReal(ElementaryVectorReal):
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
class ElementaryVectorTemperatureReal(ElementaryVectorReal):
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
class ElementaryVectorPressureComplex(ElementaryVectorComplex):
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
class GeneralizedAssemblyMatrix(DataStructure):
    def exists(self) -> bool:
        """
        Return True if the matrix exists
        
        Returns:
            bool: True if the matrix exists else False.
        """
    def getGeneralizedDOFNumbering(self) -> GeneralizedDOFNumbering:
        ...
    def getModalBasis(self) -> ModeResult | GeneralizedModeResult:
        ...
    def isDense(self) -> bool:
        """
        Return True if the matrix is dense
        
        Returns:
            bool: True if the matrix is dense else False.
        """
    def isDiagonal(self) -> bool:
        """
        Return True if the matrix is diagonal
        
        Returns:
            bool: True if the matrix is diagonal else False.
        """
    def setGeneralizedDOFNumbering(self, arg0: GeneralizedDOFNumbering) -> bool:
        ...
    @typing.overload
    def setModalBasis(self, arg0: GeneralizedModeResult) -> bool:
        ...
    @typing.overload
    def setModalBasis(self, arg0: ModeResult) -> bool:
        ...
    def size(self) -> int:
        """
        Return the size of the matrix
        
        Returns:
            int: size of the matrix.
        """
class GeneralizedAssemblyMatrixReal(GeneralizedAssemblyMatrix):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def allocate(self, isSymmetric: bool = True) -> None:
        """
        Allocate the matrix
        """
    def getLowerValues(self) -> list[float]:
        """
        Return the lower part of the matrix.
        
        Returns:
            list[float]: lower part of the matrix.
        """
    def getUpperValues(self) -> list[float]:
        """
        Return the upper part of the matrix.
        
        Returns:
            list[float]: upper part of the matrix.
        """
    def isSymmetric(self) -> bool:
        """
        Return True if the matrix is symmetric
        
        Returns:
            bool: True if the matrix is symmetric else False.
        """
    def setLowerValues(self, values: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        """
        Set the lower part of the matrix.
        
        Arguments:
            values [list[float]]: set lower part of the matrix.
        """
    def setUpperValues(self, values: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        """
        Set the upper part of the matrix.
        
        Arguments:
            values [list[float]]: set upper part of the matrix.
        """
class GeneralizedAssemblyMatrixComplex(GeneralizedAssemblyMatrix):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def getLowerValues(self) -> list[complex]:
        """
        Return the lower part of the matrix.
        
        Returns:
            list[complex]: lower part of the matrix.
        """
    def getUpperValues(self) -> list[complex]:
        """
        Return the upper part of the matrix.
        
        Returns:
            list[complex]: upper part of the matrix.
        """
    def isSymmetric(self) -> bool:
        """
        Return True if the matrix is symmetric
        
        Returns:
            bool: True if the matrix is symmetric else False.
        """
    def setLowerValues(self, values: collections.abc.Sequence[complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex]) -> None:
        """
        Set the lower part of the matrix.
        
        Arguments:
            values [list[complex]]: set lower part of the matrix.
        """
    def setUpperValues(self, values: collections.abc.Sequence[complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex]) -> None:
        """
        Set the upper part of the matrix.
        
        Arguments:
            values [list[complex]]: set upper part of the matrix.
        """
class GeneralizedAssemblyVector(DataStructure):
    pass
class GeneralizedAssemblyVectorReal(GeneralizedAssemblyVector):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def getValues(self) -> JeveuxVector:
        """
                    Return a list of values as (x1, y1, z1, x2, y2, z2...)
        
                    Returns:
                        list[float]: List of values.
        """
    def setValues(self, arg0: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        """
                    Set values of vector.
                
                    Arguments:
                        values (list[float]): set vector.
        """
class GeneralizedAssemblyVectorComplex(GeneralizedAssemblyVector):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def getValues(self) -> JeveuxVector:
        """
                    Return a list of values as (x1, y1, z1, x2, y2, z2...)
        
                    Returns:
                        list[complex]: List of values.
        """
    def setValues(self, arg0: collections.abc.Sequence[complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex]) -> None:
        """
                    Set values of vector.
                
                    Arguments:
                        values (list[complex]): set vector.
        """
class GeneralizedLoad(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def getAssemblyVector(self) -> GeneralizedAssemblyVectorReal:
        ...
    def getDOFNumbering(self) -> GeneralizedDOFNumbering:
        ...
    def getMPCs(self) -> list[tuple[list[int], list[float], float]]:
        ...
    def setDOFNumbering(self, arg0: GeneralizedDOFNumbering) -> None:
        ...
    def setMPCs(self, arg0: collections.abc.Sequence[tuple[collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], typing.SupportsFloat | typing.SupportsIndex]]) -> None:
        ...
class InterspectralMatrix(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def getColumnComponents(self) -> list[str]:
        ...
    def getColumnIndexes(self) -> list[int]:
        ...
    def getColumnNodes(self) -> list[str]:
        ...
    def getLineComponents(self) -> list[str]:
        ...
    def getLineIndexes(self) -> list[int]:
        ...
    def getLineNodes(self) -> list[str]:
        ...
    def getNumberOfFrequencies(self) -> list[float]:
        ...
class LinearSolver(DataStructure):
    def build(self) -> bool:
        """
        build internal objects of the solver
        
        Returns:
             bool: True if the building is a success, else False
        """
    def deleteFactorizedMatrix(self) -> bool:
        """
        delete the factorized matrix and its preconditionner if created.
        This is the case for Mumps and Petsc.
        
        Returns:
             bool: True if success, else False
        """
    def enableXfem(self) -> None:
        """
        Enable preconditionning for XFEM modeling.
        """
    def factorize(self, matrix: BaseAssemblyMatrix, raiseException: bool = False) -> bool:
        """
        Factorize the matrix.
        
        Arguments:
            matrix (BaseAssemblyMatrix) : matrix to factorize
            raiseException (bool): if *True* an exception is raised in case of error,
            otherwise it stops with an error (default: *False*).
        
        Returns:
            bool: *True* if factorization is a success, else *False*
        """
    def getMatrix(self) -> BaseAssemblyMatrix:
        """
        return the factorized matrix
        
        Returns:
            BaseAssemblyMatrix: factorized matrix
        """
    def getPrecondMatrix(self) -> BaseAssemblyMatrix:
        """
        return the preconditionning matrix
        
        Returns:
            BaseAssemblyMatrix: preconditionning matrix
        """
    def getSolverName(self) -> str:
        """
        Get the name of the solver used between 'MUMPS', 'PETSC', 'MULT_FRONT' and 'PETSC'
        
        Returns:
             str: name of the solver used
        """
    def setCataPath(self, path: str) -> None:
        """
        Set the path of the catalog that defines the solver keywords.
        It can be command name or a path as *code_aster.Cata.Commons.xxxx*.
        
        Arguments:
             path (str): command name or path of the catalog.
        """
    def setKeywords(self, arg0: typing.Any) -> None:
        ...
    @typing.overload
    def solve(self, rhs: FieldOnNodesReal, dirichletBC: FieldOnNodesReal = None) -> FieldOnNodesReal:
        ...
    @typing.overload
    def solve(self, rhs: FieldOnNodesComplex, dirichletBC: FieldOnNodesComplex = None) -> FieldOnNodesComplex:
        ...
    def supportParallelMesh(self) -> bool:
        """
        tell if the solver is enable in HPC
        
        Returns:
             bool: True if the solver support ParallelMesh, else False
        """
class MultFrontSolver(LinearSolver):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class LdltSolver(LinearSolver):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class MumpsSolver(LinearSolver):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class PetscSolver(LinearSolver):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def getPetscOptions(self) -> str:
        """
        return the petsc solver options
        
        Returns:
            string: the petsc solver options
        """
class GcpcSolver(LinearSolver):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class GenericModalBasis(DataStructure):
    pass
class StandardModalBasis(GenericModalBasis):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class RitzBasis(GenericModalBasis):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class InterfaceType:
    """
    Enumeration of interface type.
        
    """
    CraigBampton: typing.ClassVar[InterfaceType]
    HarmonicCraigBampton: typing.ClassVar[InterfaceType]
    MacNeal: typing.ClassVar[InterfaceType]
    Unset: typing.ClassVar[InterfaceType]
    __members__: typing.ClassVar[dict[str, InterfaceType]]
    @typing.overload
    def __eq__(self, other: InterfaceType) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.SupportsInt | typing.SupportsIndex) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: InterfaceType) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.SupportsInt | typing.SupportsIndex) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class StructureInterface(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: DOFNumbering) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: DOFNumbering) -> None:
        ...
class AcousticLoadComplex(DataStructure):
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def getFiniteElementDescriptor(self) -> FiniteElementDescriptor:
        ...
    def getMesh(self) -> BaseMesh:
        ...
    def getModel(self) -> Model:
        ...
class DirichletBC(DataStructure):
    def build(self) -> bool:
        ...
    def getModel(self) -> Model:
        """
        Return the model
        
        Returns:
            ModelPtr: a pointer to the model
        """
    def getPhysics(self) -> int:
        """
        To know the physics supported by the model
        
        Returns:
            str: Mechanics or Thermal or Acoustic
        """
    def setSyntax(self, syntax: SyntaxSaver) -> None:
        """
        Function to set the syntax used to build object
        
        Arguments:
            syntax: the syntax
        """
class MechanicalDirichletBC(DirichletBC):
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    @typing.overload
    def addBCOnCells(self, arg0: PhysicalQuantityComponent, arg1: typing.SupportsFloat | typing.SupportsIndex, arg2: str) -> bool:
        ...
    @typing.overload
    def addBCOnCells(self, arg0: PhysicalQuantityComponent, arg1: typing.SupportsFloat | typing.SupportsIndex, arg2: collections.abc.Sequence[str]) -> bool:
        ...
    @typing.overload
    def addBCOnNodes(self, arg0: PhysicalQuantityComponent, arg1: typing.SupportsFloat | typing.SupportsIndex, arg2: str) -> bool:
        ...
    @typing.overload
    def addBCOnNodes(self, arg0: PhysicalQuantityComponent, arg1: typing.SupportsFloat | typing.SupportsIndex, arg2: collections.abc.Sequence[str]) -> bool:
        ...
class ThermalDirichletBC(DirichletBC):
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    @typing.overload
    def addBCOnCells(self, arg0: PhysicalQuantityComponent, arg1: typing.SupportsFloat | typing.SupportsIndex, arg2: str) -> bool:
        ...
    @typing.overload
    def addBCOnCells(self, arg0: PhysicalQuantityComponent, arg1: typing.SupportsFloat | typing.SupportsIndex, arg2: collections.abc.Sequence[str]) -> bool:
        ...
    @typing.overload
    def addBCOnNodes(self, arg0: PhysicalQuantityComponent, arg1: typing.SupportsFloat | typing.SupportsIndex, arg2: str) -> bool:
        ...
    @typing.overload
    def addBCOnNodes(self, arg0: PhysicalQuantityComponent, arg1: typing.SupportsFloat | typing.SupportsIndex, arg2: collections.abc.Sequence[str]) -> bool:
        ...
    @typing.overload
    def addBCOnNodes(self, arg0: PhysicalQuantityComponent, arg1: Function, arg2: collections.abc.Sequence[str]) -> bool:
        ...
class AcousticDirichletBC(DirichletBC):
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
class MechanicalLoadReal(DataStructure):
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def getFiniteElementDescriptor(self) -> FiniteElementDescriptor:
        ...
    def getMechanicalLoadDescription(self) -> ...:
        ...
    def getMesh(self) -> BaseMesh:
        ...
    def getModel(self) -> Model:
        ...
    def getPairingField(self) -> FieldOnCellsReal:
        """
        Return pairing intersection.
        
        Returns:
            FieldOnCellsReal: pairing intersection.
        """
    def getTable(self, identifier: str) -> Table:
        """
        Extract a Table from the datastructure.
        
        Arguments:
            identifier (str): Table identifier.
        
        Returns:
            Table: Table stored with the given identifier.
        """
    def hasLoadField(self, arg0: str) -> bool:
        ...
    def setPairingData(self, data: CouplingPairingData) -> None:
        """
        Set pairing data.
        
        Arguments:
            data (CouplingPairingData): pairing data.
        """
    def updateValuePointers(self) -> None:
        ...
class MechanicalLoadFunction(DataStructure):
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def getFiniteElementDescriptor(self) -> FiniteElementDescriptor:
        ...
    def getMesh(self) -> BaseMesh:
        ...
    def getModel(self) -> Model:
        ...
    def getTable(self, identifier: str) -> Table:
        """
        Extract a Table from the datastructure.
        
        Arguments:
            identifier (str): Table identifier.
        
        Returns:
            Table: Table stored with the given identifier.
        """
    def hasLoadField(self, arg0: str) -> bool:
        ...
    def updateValuePointers(self) -> None:
        ...
class MechanicalLoadComplex(DataStructure):
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def getFiniteElementDescriptor(self) -> FiniteElementDescriptor:
        ...
    def getMesh(self) -> BaseMesh:
        ...
    def getModel(self) -> Model:
        ...
    def getTable(self, identifier: str) -> Table:
        """
        Extract a Table from the datastructure.
        
        Arguments:
            identifier (str): Table identifier.
        
        Returns:
            Table: Table stored with the given identifier.
        """
    def hasLoadField(self, arg0: str) -> bool:
        ...
    def updateValuePointers(self) -> None:
        ...
class MechanicalLoadDescriptionReal(DataStructure):
    def getConstantLoadField(self, arg0: str) -> ConstantFieldOnCellsReal:
        ...
class Loads:
    """
    Enumeration for type of load.
        
    """
    DistributedPressure: typing.ClassVar[Loads]
    ForceOnBeam: typing.ClassVar[Loads]
    ForceOnEdge: typing.ClassVar[Loads]
    ForceOnFace: typing.ClassVar[Loads]
    ForceOnShell: typing.ClassVar[Loads]
    ImposedDoF: typing.ClassVar[Loads]
    InternalForce: typing.ClassVar[Loads]
    LineicForce: typing.ClassVar[Loads]
    NodalForce: typing.ClassVar[Loads]
    NormalSpeedOnFace: typing.ClassVar[Loads]
    PressureOnPipe: typing.ClassVar[Loads]
    THMFlux: typing.ClassVar[Loads]
    WavePressureOnFace: typing.ClassVar[Loads]
    __members__: typing.ClassVar[dict[str, Loads]]
    @typing.overload
    def __eq__(self, other: Loads) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.SupportsInt | typing.SupportsIndex) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: Loads) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.SupportsInt | typing.SupportsIndex) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class NodalForceReal(MechanicalLoadReal):
    @staticmethod
    def setValue(*args, **kwargs) -> bool:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def build(self) -> bool:
        ...
class NodalStructuralForceReal(MechanicalLoadReal):
    @staticmethod
    def setValue(*args, **kwargs) -> bool:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def build(self) -> bool:
        ...
class ForceOnFaceReal(MechanicalLoadReal):
    @staticmethod
    def setValue(*args, **kwargs) -> bool:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def build(self) -> bool:
        ...
class ForceOnEdgeReal(MechanicalLoadReal):
    @staticmethod
    def setValue(*args, **kwargs) -> bool:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def build(self) -> bool:
        ...
class StructuralForceOnEdgeReal(MechanicalLoadReal):
    @staticmethod
    def setValue(*args, **kwargs) -> bool:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def build(self) -> bool:
        ...
class LineicForceReal(MechanicalLoadReal):
    @staticmethod
    def setValue(*args, **kwargs) -> bool:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def build(self) -> bool:
        ...
class InternalForceReal(MechanicalLoadReal):
    @staticmethod
    def setValue(*args, **kwargs) -> bool:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def build(self) -> bool:
        ...
class StructuralForceOnBeamReal(MechanicalLoadReal):
    @staticmethod
    def setValue(*args, **kwargs) -> bool:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def build(self) -> bool:
        ...
class LocalForceOnBeamReal(MechanicalLoadReal):
    @staticmethod
    def setValue(*args, **kwargs) -> bool:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def build(self) -> bool:
        ...
class StructuralForceOnShellReal(MechanicalLoadReal):
    @staticmethod
    def setValue(*args, **kwargs) -> bool:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def build(self) -> bool:
        ...
class LocalForceOnShellReal(MechanicalLoadReal):
    @staticmethod
    def setValue(*args, **kwargs) -> bool:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def build(self) -> bool:
        ...
class PressureOnShellReal(MechanicalLoadReal):
    @staticmethod
    def setValue(*args, **kwargs) -> bool:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def build(self) -> bool:
        ...
class PressureOnPipeReal(MechanicalLoadReal):
    @staticmethod
    def setValue(*args, **kwargs) -> bool:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def build(self) -> bool:
        ...
class ImposedDisplacementReal(MechanicalLoadReal):
    @staticmethod
    def setValue(*args, **kwargs) -> bool:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def build(self) -> bool:
        ...
class ImposedPressureReal(MechanicalLoadReal):
    @staticmethod
    def setValue(*args, **kwargs) -> bool:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def build(self) -> bool:
        ...
class DistributedPressureReal(MechanicalLoadReal):
    @staticmethod
    def setValue(*args, **kwargs) -> bool:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def build(self) -> bool:
        ...
class NormalSpeedOnFaceReal(MechanicalLoadReal):
    @staticmethod
    def setValue(*args, **kwargs) -> bool:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def build(self) -> bool:
        ...
class WavePressureOnFaceReal(MechanicalLoadReal):
    @staticmethod
    def setValue(*args, **kwargs) -> bool:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def build(self) -> bool:
        ...
class DistributedHeatFluxReal(MechanicalLoadReal):
    @staticmethod
    def setValue(*args, **kwargs) -> bool:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def build(self) -> bool:
        ...
class DistributedHydraulicFluxReal(MechanicalLoadReal):
    @staticmethod
    def setValue(*args, **kwargs) -> bool:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def build(self) -> bool:
        ...
class PhysicalQuantityComponent:
    """
    Enumeration for physical component.
        
    """
    Drx: typing.ClassVar[PhysicalQuantityComponent]
    Dry: typing.ClassVar[PhysicalQuantityComponent]
    Drz: typing.ClassVar[PhysicalQuantityComponent]
    Dx: typing.ClassVar[PhysicalQuantityComponent]
    Dy: typing.ClassVar[PhysicalQuantityComponent]
    Dz: typing.ClassVar[PhysicalQuantityComponent]
    F1: typing.ClassVar[PhysicalQuantityComponent]
    F2: typing.ClassVar[PhysicalQuantityComponent]
    F3: typing.ClassVar[PhysicalQuantityComponent]
    Flun: typing.ClassVar[PhysicalQuantityComponent]
    FlunHydr1: typing.ClassVar[PhysicalQuantityComponent]
    FlunHydr2: typing.ClassVar[PhysicalQuantityComponent]
    Fx: typing.ClassVar[PhysicalQuantityComponent]
    Fy: typing.ClassVar[PhysicalQuantityComponent]
    Fz: typing.ClassVar[PhysicalQuantityComponent]
    Impe: typing.ClassVar[PhysicalQuantityComponent]
    Mf1: typing.ClassVar[PhysicalQuantityComponent]
    Mf2: typing.ClassVar[PhysicalQuantityComponent]
    Mfy: typing.ClassVar[PhysicalQuantityComponent]
    Mfz: typing.ClassVar[PhysicalQuantityComponent]
    MiddleTemp: typing.ClassVar[PhysicalQuantityComponent]
    Mt: typing.ClassVar[PhysicalQuantityComponent]
    Mx: typing.ClassVar[PhysicalQuantityComponent]
    My: typing.ClassVar[PhysicalQuantityComponent]
    Mz: typing.ClassVar[PhysicalQuantityComponent]
    N: typing.ClassVar[PhysicalQuantityComponent]
    Pres: typing.ClassVar[PhysicalQuantityComponent]
    Temp: typing.ClassVar[PhysicalQuantityComponent]
    Vnor: typing.ClassVar[PhysicalQuantityComponent]
    Vy: typing.ClassVar[PhysicalQuantityComponent]
    Vz: typing.ClassVar[PhysicalQuantityComponent]
    __members__: typing.ClassVar[dict[str, PhysicalQuantityComponent]]
    @typing.overload
    def __eq__(self, other: PhysicalQuantityComponent) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.SupportsInt | typing.SupportsIndex) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: PhysicalQuantityComponent) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.SupportsInt | typing.SupportsIndex) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class ForceReal:
    def __getstate__(self) -> tuple:
        ...
    def __init__(self) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def debugPrint(self) -> None:
        ...
    def setValue(self, arg0: PhysicalQuantityComponent, arg1: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
class StructuralForceReal:
    def __getstate__(self) -> tuple:
        ...
    def __init__(self) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def debugPrint(self) -> None:
        ...
    def setValue(self, arg0: PhysicalQuantityComponent, arg1: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
class LocalBeamForceReal:
    def __getstate__(self) -> tuple:
        ...
    def __init__(self) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def debugPrint(self) -> None:
        ...
    def setValue(self, arg0: PhysicalQuantityComponent, arg1: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
class LocalShellForceReal:
    def __getstate__(self) -> tuple:
        ...
    def __init__(self) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def debugPrint(self) -> None:
        ...
    def setValue(self, arg0: PhysicalQuantityComponent, arg1: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
class DisplacementReal:
    def __getstate__(self) -> tuple:
        ...
    def __init__(self) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def debugPrint(self) -> None:
        ...
    def setValue(self, arg0: PhysicalQuantityComponent, arg1: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
class PressureReal:
    def __getstate__(self) -> tuple:
        ...
    def __init__(self) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def debugPrint(self) -> None:
        ...
    def setValue(self, arg0: PhysicalQuantityComponent, arg1: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
class ImpedanceReal:
    def __getstate__(self) -> tuple:
        ...
    def __init__(self) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def debugPrint(self) -> None:
        ...
    def setValue(self, arg0: PhysicalQuantityComponent, arg1: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
class NormalSpeedReal:
    def __getstate__(self) -> tuple:
        ...
    def __init__(self) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def debugPrint(self) -> None:
        ...
    def setValue(self, arg0: PhysicalQuantityComponent, arg1: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
class HeatFluxReal:
    def __getstate__(self) -> tuple:
        ...
    def __init__(self) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def debugPrint(self) -> None:
        ...
    def setValue(self, arg0: PhysicalQuantityComponent, arg1: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
class HydraulicFluxReal:
    def __getstate__(self) -> tuple:
        ...
    def __init__(self) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def debugPrint(self) -> None:
        ...
    def setValue(self, arg0: PhysicalQuantityComponent, arg1: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
class ThermalLoadReal(DataStructure):
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def getFiniteElementDescriptor(self) -> FiniteElementDescriptor:
        ...
    def getMesh(self) -> BaseMesh:
        ...
    def getModel(self) -> Model:
        ...
    def getPairingField(self) -> FieldOnCellsReal:
        """
        Return pairing intersection.
        
        Returns:
            FieldOnCellsReal: pairing intersection.
        """
    def getThermalLoadDescription(self) -> ...:
        ...
    def hasLoadField(self, arg0: str) -> bool:
        """
                    Return true if the wanted field exists
        
                    Arguments:
                        str: name of the load field
        
                    Returns:
                        bool: field exists
        """
    def hasLoadResult(self) -> bool:
        """
                    Return true if the LoadResult structure exists
        
                    Returns:
                        bool: field exists
        """
    def setPairingData(self, data: CouplingPairingData) -> None:
        """
        Set pairing data.
        
        Arguments:
            data (CouplingPairingData): pairing data.
        """
class ThermalLoadFunction(DataStructure):
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def getFiniteElementDescriptor(self) -> FiniteElementDescriptor:
        ...
    def getMesh(self) -> BaseMesh:
        ...
    def getModel(self) -> Model:
        ...
    def hasLoadField(self, arg0: str) -> bool:
        """
                    Return true if the wanted field exists
        
                    Arguments:
                        str: name of the load field
        
                    Returns:
                        bool: field exists
        """
    def hasLoadResult(self) -> bool:
        """
                    Return true if the LoadResult structure exists
        
                    Returns:
                        bool: field exists
        """
class ThermalLoadDescriptionReal(DataStructure):
    def __init__(self, arg0: str, arg1: Model) -> None:
        ...
    def getConstantLoadField(self, arg0: str) -> ConstantFieldOnCellsReal:
        ...
class BehaviourDefinition(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class Material(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Material) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Material, arg1: collections.abc.Sequence[str]) -> None:
        ...
    def _addProperties(self, arg0: str, arg1: typing.SupportsInt | typing.SupportsIndex, arg2: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], arg3: collections.abc.Sequence[complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex], arg4: collections.abc.Sequence[str], arg5: collections.abc.Sequence[str], arg6: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> None:
        ...
    def _setTractionFunction(self, arg0: str, arg1: str, arg2: GenericFunction) -> None:
        ...
    def _storeListFunc(self, arg0: collections.abc.Sequence[str]) -> str:
        ...
    def _storeListReal(self, arg0: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> str:
        ...
    def getFunction(self, materialName: str, propertyName: str) -> GenericFunction:
        """
        Return the value of a property stored as a function.
        
        Raise an exception if the property does not exist.
        
        Arguments:
            materialName (str): Material name (without "_FO").
            propertyName (str): Property name.
        
        Returns:
            *Function*: Function object, *None* if the property does not exist or is not a function.
        """
    def getMaterialNames(self) -> list[str]:
        """
        Return the list of the material names.
        
        Returns:
            list[str]: List of material names (without "_FO")
        """
    def getValueComplex(self, materialName: str, propertyName: str) -> complex:
        """
        Return the value of a property stored as a complex.
        
        Raise an exception if the property does not exist.
        
        Arguments:
            materialName (str): Material name (without "_FO").
            propertyName (str): Property name.
        
        Returns:
            complex: Property value.
        """
    def getValueReal(self, materialName: str, propertyName: str) -> float:
        """
        Return the value of a property stored as a real.
        
        Raise an exception if the property does not exist.
        
        Arguments:
            materialName (str): Material name (without "_FO").
            propertyName (str): Property name.
        
        Returns:
            float: Property value.
        """
    def size(self) -> int:
        """
        Return the number of material names.
        
        Returns:
            int: Number of material names.
        """
class PartOfMaterialField:
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: collections.abc.Sequence[Material], arg1: MeshEntity) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def getMeshEntity(self) -> MeshEntity:
        ...
    def getVectorOfMaterial(self) -> list[Material]:
        ...
class MaterialField(DataStructure):
    @typing.overload
    def __init__(self, arg0: BaseMesh) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: BaseMesh) -> None:
        ...
    def addBehaviourOnGroupOfCells(self, behaviour: BehaviourDefinition, nameOfGroups: collections.abc.Sequence[str]) -> None:
        """
                    Add behaviour (from DEFI_COMPOR) on group of cells
        
                    Arguments:
                        behaviour (BehaviourDefinition): Behaviour (from DEFI_COMPOR)
                        nameOfGroups (list(str)) : list of names of groups of cells
        """
    def addBehaviourOnMesh(self, behaviour: BehaviourDefinition) -> None:
        """
                    Add behaviour (from DEFI_COMPOR) on mesh
        
                    Arguments:
                        behaviour (BehaviourDefinition): Behaviour (from DEFI_COMPOR)
        """
    def addExternalStateVariable(self, exteVari: ExternalStateVariable) -> None:
        """
                    Add external state variable in material field
        
                    Arguments:
                        exteVari (ExternalStateVariablePtr): external state variable
        """
    def addMaterialOnGroupOfCells(self, material: Material, nameOfGroups: collections.abc.Sequence[str]) -> None:
        """
                    Add a material properties on list of groups of cells
        
                    Arguments:
                        material (Material): material properties
                        nameOfGroups (list(str)) : list of names of groups of cells
        """
    def addMaterialOnMesh(self, material: Material) -> None:
        """
                    Add material properties on mesh
        
                    Arguments:
                        material (Material): material properties
        """
    def addMultipleMaterialOnGroupOfCells(self, material: collections.abc.Sequence[Material], nameOfGroups: collections.abc.Sequence[str]) -> None:
        """
                    Add a vector of multiple material properties on group of cells
        
                    Arguments:
                        material (list(Material)): list of material properties
                        nameOfGroups (list(str)) : list of names of groups of cells
        """
    def addMultipleMaterialOnMesh(self, material: collections.abc.Sequence[Material]) -> None:
        """
                    Add a vector of multiple material properties on mesh
        
                    Arguments:
                        material (list(Material)): list of material properties
        """
    def build(self) -> bool:
        """
                    Build material field
        """
    def getExtStateVariablesOnMeshEntities(self) -> list[tuple[ExternalStateVariable, MeshEntity]]:
        ...
    def getMaterialOnCell(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> Material:
        """
                    Get the material properties on a giver cell on the material field
        
                    Returns:
                        Material: material properties
        """
    def getMaterialsOnMeshEntities(self) -> list[tuple[list[Material], MeshEntity]]:
        ...
    def getMesh(self) -> BaseMesh:
        """
                    Get mesh of material field
        
                    Returns:
                        BaseMesh: mesh
        """
    def getVectorOfMaterial(self) -> list[Material]:
        """
                    Get vector of all the material properties on the material field
        
                    Returns:
                        list(Material): vector of material properties
        """
    def getVectorOfPartOfMaterialField(self) -> list[PartOfMaterialField]:
        """
                    Get vector of all the material properties with mesh entities on the material field
        
                    Returns:
                        list(PartOfMaterial): vector of material properties with mesh entities
        """
    @typing.overload
    def hasExternalStateVariable(self, exteVariIden: externVarEnumInt) -> bool:
        """
                    Detects the presence of an external state variable
        
                    Arguments:
                        exteVariIden (externVarEnumInt or str): identifier for external state variable
        
                    Returns:
                        bool: True if has external state variables
        """
    @typing.overload
    def hasExternalStateVariable(self, exteVariIden: str) -> bool:
        """
                    Detects the presence of an external state variable
        
                    Returns:
                        bool: True if has external state variables
        """
    @typing.overload
    def hasExternalStateVariable(self) -> bool:
        """
                    Detects the presence of any external state variable
        
                    Returns:
                        bool: True if has external state variables
        """
    def hasExternalStateVariableForLoad(self) -> bool:
        """
                    Detects the presence of an external state variable for loads
        
                    Returns:
                        bool: True if has external state variables for loads
        """
    def hasExternalStateVariableWithReference(self) -> bool:
        """
                    Detects the presence of an external state variable with reference value
        
                    Returns:
                        bool: True if has external state variables with reference value
        """
    def setModel(self, model: Model) -> None:
        """
                    Set model of the material field
        
                    Arguments:
                        model (Model): model
        """
    def setOrientationField(self, chamorie: FieldOnCellsReal) -> None:
        """
                    Set orientation field
        
                    Arguments:
                        chamorie (cham_elem): orientation field
        """
    def updateInternalState(self) -> bool:
        """
        Update the internal state of the datastructure.
        
        Returns:
            bool: *True* in case of success, *False* otherwise.
        """
class Grid(Mesh):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class MeshesMapping(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def getCoefficients(self) -> JeveuxVector:
        """
                    Return the coefficients of the interpolation of the slave nodes on the master cells
        
                    Returns:
                        list[real] : interpolation coefficients for each slave node
        """
    def getFirstMesh(self) -> BaseMesh:
        ...
    def getNodesIds(self) -> JeveuxVector:
        """
                    Return the ids of the master nodes for the interpolation of the slave nodes
        
                    Returns:
                        list[int] : master nodes ids for each slave node
        """
    def getNumberOfMasterNodes(self) -> JeveuxVector:
        """
                    Return the number of master nodes implied in the interpolation of the slave nodes
        
                    Returns:
                        list[int] : number of master nodes for each slave node
        """
    def getSecondMesh(self) -> BaseMesh:
        ...
    def setFirstMesh(self, arg0: BaseMesh) -> bool:
        ...
    def setSecondMesh(self, arg0: BaseMesh) -> bool:
        ...
class Skeleton(BaseMesh):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class DynamicMacroElement(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def getDOFNumbering(self) -> DOFNumbering:
        ...
    def getDampingMatrix(self) -> AssemblyMatrixDisplacementReal:
        ...
    def getGeneralizedDampingMatrix(self) -> JeveuxCollection:
        ...
    def getGeneralizedMassMatrix(self) -> JeveuxCollection:
        ...
    def getGeneralizedStiffnessMatrix(self) -> JeveuxCollection:
        ...
    def getImpedanceDampingMatrix(self) -> GeneralizedAssemblyMatrixComplex:
        ...
    def getImpedanceMassMatrix(self) -> GeneralizedAssemblyMatrixComplex:
        ...
    def getImpedanceMatrix(self) -> GeneralizedAssemblyMatrixComplex:
        ...
    def getImpedanceStiffnessMatrix(self) -> GeneralizedAssemblyMatrixComplex:
        ...
    def getMassMatrix(self) -> AssemblyMatrixDisplacementReal:
        ...
    def getMechanicalMode(self) -> ModeResult:
        ...
    def getNumberOfNodes(self) -> int:
        ...
    def getStiffnessMatrixComplex(self) -> AssemblyMatrixDisplacementComplex:
        ...
    def getStiffnessMatrixReal(self) -> AssemblyMatrixDisplacementReal:
        ...
    def setDampingMatrix(self, arg0: AssemblyMatrixDisplacementReal) -> bool:
        ...
    def setImpedanceDampingMatrix(self, arg0: GeneralizedAssemblyMatrixComplex) -> bool:
        ...
    def setImpedanceMassMatrix(self, arg0: GeneralizedAssemblyMatrixComplex) -> bool:
        ...
    def setImpedanceMatrix(self, arg0: GeneralizedAssemblyMatrixComplex) -> bool:
        ...
    def setImpedanceStiffnessMatrix(self, arg0: GeneralizedAssemblyMatrixComplex) -> bool:
        ...
    def setMassMatrix(self, arg0: AssemblyMatrixDisplacementReal) -> bool:
        ...
    def setMechanicalMode(self, arg0: ModeResult) -> bool:
        ...
    @typing.overload
    def setStiffnessMatrix(self, arg0: AssemblyMatrixDisplacementComplex) -> bool:
        ...
    @typing.overload
    def setStiffnessMatrix(self, arg0: AssemblyMatrixDisplacementReal) -> bool:
        ...
class StaticMacroElement(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class SuperMesh(Mesh):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def addDynamicMacroElement(self, arg0: DynamicMacroElement) -> bool:
        """
        Add a dynamic macro element.
        """
    def addStaticMacroElement(self, arg0: StaticMacroElement) -> bool:
        """
        Add a static macro element.
        """
    def build(self) -> bool:
        """
        Returns:
            bool: true if building is ok
        """
    def getDynamicMacroElements(self) -> list[DynamicMacroElement]:
        """
        Return all dynamic macro elements.
        """
    def getNodeLabels(self) -> list[str]:
        """
        Get node labels.
        """
    def getStaticMacroElements(self) -> list[StaticMacroElement]:
        """
        Return all static macro elements.
        """
class CrackShape:
    def __getstate__(self) -> tuple:
        ...
    def __init__(self) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def getCenter(self) -> list[float]:
        ...
    def getCrackSide(self) -> str:
        ...
    def getEndPoint(self) -> list[float]:
        ...
    def getFilletRadius(self) -> float:
        ...
    def getHalfLength(self) -> float:
        ...
    def getNormal(self) -> list[float]:
        ...
    def getSemiMajorAxis(self) -> float:
        ...
    def getSemiMinorAxis(self) -> float:
        ...
    def getShape(self) -> Shape:
        ...
    def getShapeName(self) -> str:
        ...
    def getStartingPoint(self) -> list[float]:
        ...
    def getTangent(self) -> list[float]:
        ...
    def getVectX(self) -> list[float]:
        ...
    def getVectY(self) -> list[float]:
        ...
    def setCylinderCrackShape(self, arg0: typing.SupportsFloat | typing.SupportsIndex, arg1: typing.SupportsFloat | typing.SupportsIndex, arg2: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], arg3: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], arg4: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        ...
    def setEllipseCrackShape(self, arg0: typing.SupportsFloat | typing.SupportsIndex, arg1: typing.SupportsFloat | typing.SupportsIndex, arg2: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], arg3: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], arg4: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], arg5: str) -> None:
        ...
    def setHalfLineCrackShape(self, arg0: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], arg1: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        ...
    def setHalfPlaneCrackShape(self, arg0: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], arg1: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], arg2: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        ...
    def setLineCrackShape(self, arg0: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], arg1: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        ...
    def setNotchCrackShape(self, arg0: typing.SupportsFloat | typing.SupportsIndex, arg1: typing.SupportsFloat | typing.SupportsIndex, arg2: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], arg3: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], arg4: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        ...
    def setSegmentCrackShape(self, arg0: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], arg1: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        ...
    def setSquareCrackShape(self, arg0: typing.SupportsFloat | typing.SupportsIndex, arg1: typing.SupportsFloat | typing.SupportsIndex, arg2: typing.SupportsFloat | typing.SupportsIndex, arg3: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], arg4: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], arg5: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], arg6: str) -> None:
        ...
class Crack(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def getConfigInit(self) -> str:
        """
                    Return the crack initial configuration
        """
    def getCrackFrontAbsCurv(self) -> JeveuxVector:
        """
                    Return the crack front absc curv
        
                    Returns:
                        list[float]: the crack front absc curv
        """
    def getCrackFrontBasis(self) -> JeveuxVector:
        """
                    Return the crack front basis
        
                    Returns:
                        list[float]: the crack front basis
        """
    def getCrackFrontNodeBasis(self) -> FieldOnNodesReal:
        """
                    Return the basis at each crack front node
        
                    Returns:
                        FieldOnNodesReal: field of the crack front basis
        """
    def getCrackFrontNodes(self) -> list[str]:
        """
                    Return the crack front nodes
        
                    Returns:
                        list[str]: the crack nodes
        """
    def getCrackFrontPosition(self) -> JeveuxVector:
        """
                    Return the crack front Position
        
                    Returns:
                        list[float]: the crack front Position
        """
    def getCrackFrontRadius(self) -> JeveuxVector:
        """
                    Return the crack front Radius
        
                    Returns:
                        float: the crack front Radius
        """
    def getCrackTipCellsType(self) -> str:
        """
                    Return the crack front cell type
        
                    Returns:
                        str: the crack front cell type
        """
    def getLowerLipGroupName(self) -> str:
        """
                    Return the group name used to define lower side of cracklip
        
                    Returns:
                        str: group name
        """
    def getLowerNormNodes(self) -> list[str]:
        """
                    Return the names for nodes on the lower side of cracklip
        
                    Returns:
                        list[str]: node names
        """
    def getLowerNormNodes2(self) -> list[str]:
        """
                    Return the names for nodes on the lower side of cracklip (for POST_JMOD)
        
                    Returns:
                        list[str]: node names
        """
    def getNormal(self) -> JeveuxVector:
        """
                    Return vector normal of the crack surface
        
                    Returns:
                        list[float]: normal to the crack surface
        """
    def getUpperLipGroupName(self) -> str:
        """
                    Return the group name used to define upper side of cracklip
        
                    Returns:
                        str: group name
        """
    def getUpperNormNodes(self) -> list[str]:
        """
                    Return the names for nodes on the upper side of cracklip
        
                    Returns:
                        list[str]: node names
        """
    def getUpperNormNodes2(self) -> list[str]:
        """
                    Return the names for nodes on the upper side of cracklip (for POST_JMOD)
        
                    Returns:
                        list[str]: node names
        """
    def isSymmetric(self) -> bool:
        """
                    Return true if crack is symeric
        """
class GeneralizedModel(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def addDynamicMacroElement(self, arg0: str, arg1: DynamicMacroElement) -> bool:
        ...
    def getDynamicMacroElementFromName(self, arg0: str) -> DynamicMacroElement:
        ...
    def getDynamicMacroElementNames(self) -> list[str]:
        ...
    def getDynamicStructureLinks(self) -> list[str]:
        ...
class Physics:
    """
    Enumeration physics.
        
    """
    Acoustic: typing.ClassVar[Physics]
    Mechanics: typing.ClassVar[Physics]
    Thermal: typing.ClassVar[Physics]
    __members__: typing.ClassVar[dict[str, Physics]]
    @typing.overload
    def __eq__(self, other: Physics) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.SupportsInt | typing.SupportsIndex) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: Physics) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.SupportsInt | typing.SupportsIndex) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class Modelings:
    """
    Enumeration of modelings.
        
    """
    AXIS_FLUIDE: typing.ClassVar[Modelings]
    AXIS_FLUI_ABSO: typing.ClassVar[Modelings]
    AXIS_FLUI_STRU: typing.ClassVar[Modelings]
    AXIS_FOURIER: typing.ClassVar[Modelings]
    AXIS_GRAD_INCO: typing.ClassVar[Modelings]
    AXIS_GRAD_VARI: typing.ClassVar[Modelings]
    AXIS_HH2D: typing.ClassVar[Modelings]
    AXIS_HH2MD: typing.ClassVar[Modelings]
    AXIS_HH2MS: typing.ClassVar[Modelings]
    AXIS_HH2S: typing.ClassVar[Modelings]
    AXIS_HHD: typing.ClassVar[Modelings]
    AXIS_HHM: typing.ClassVar[Modelings]
    AXIS_HHMD: typing.ClassVar[Modelings]
    AXIS_HHMS: typing.ClassVar[Modelings]
    AXIS_HHS: typing.ClassVar[Modelings]
    AXIS_HM: typing.ClassVar[Modelings]
    AXIS_HMD: typing.ClassVar[Modelings]
    AXIS_HMS: typing.ClassVar[Modelings]
    AXIS_INCO_UP: typing.ClassVar[Modelings]
    AXIS_INCO_UPG: typing.ClassVar[Modelings]
    AXIS_INCO_UPO: typing.ClassVar[Modelings]
    AXIS_INTERFACE: typing.ClassVar[Modelings]
    AXIS_INTERFACE_S: typing.ClassVar[Modelings]
    AXIS_JHMS: typing.ClassVar[Modelings]
    AXIS_JOINT: typing.ClassVar[Modelings]
    AXIS_SECH: typing.ClassVar[Modelings]
    AXIS_SECH_DIAG: typing.ClassVar[Modelings]
    AXIS_SI: typing.ClassVar[Modelings]
    AXIS_THH2D: typing.ClassVar[Modelings]
    AXIS_THH2MD: typing.ClassVar[Modelings]
    AXIS_THH2MS: typing.ClassVar[Modelings]
    AXIS_THH2S: typing.ClassVar[Modelings]
    AXIS_THHD: typing.ClassVar[Modelings]
    AXIS_THHMD: typing.ClassVar[Modelings]
    AXIS_THHMS: typing.ClassVar[Modelings]
    AXIS_THHS: typing.ClassVar[Modelings]
    AXIS_THM: typing.ClassVar[Modelings]
    AXIS_THMD: typing.ClassVar[Modelings]
    AXIS_THMS: typing.ClassVar[Modelings]
    AXIS_THVD: typing.ClassVar[Modelings]
    AXIS_THVS: typing.ClassVar[Modelings]
    Axisymmetrical: typing.ClassVar[Modelings]
    BARRE: typing.ClassVar[Modelings]
    BARRE_2D_NL: typing.ClassVar[Modelings]
    BARRE_3D_NL: typing.ClassVar[Modelings]
    CABLE: typing.ClassVar[Modelings]
    CABLE_GAINE: typing.ClassVar[Modelings]
    CABLE_POULIE: typing.ClassVar[Modelings]
    COQUE_3D: typing.ClassVar[Modelings]
    COQUE_AXIS: typing.ClassVar[Modelings]
    COQUE_SOLIDE: typing.ClassVar[Modelings]
    C_PLAN_SI: typing.ClassVar[Modelings]
    DIL_3D: typing.ClassVar[Modelings]
    DIS_T: typing.ClassVar[Modelings]
    DIS_TR: typing.ClassVar[Modelings]
    DIS_TR_2D: typing.ClassVar[Modelings]
    DIS_T_2D: typing.ClassVar[Modelings]
    DKT: typing.ClassVar[Modelings]
    DKTG: typing.ClassVar[Modelings]
    DST: typing.ClassVar[Modelings]
    D_PLAN_2DG: typing.ClassVar[Modelings]
    D_PLAN_ABSO: typing.ClassVar[Modelings]
    D_PLAN_ABSO_HM: typing.ClassVar[Modelings]
    D_PLAN_DIL: typing.ClassVar[Modelings]
    D_PLAN_GRAD_HHO: typing.ClassVar[Modelings]
    D_PLAN_GRAD_INCO: typing.ClassVar[Modelings]
    D_PLAN_GRAD_SIGM: typing.ClassVar[Modelings]
    D_PLAN_GRAD_VARI: typing.ClassVar[Modelings]
    D_PLAN_HH2D: typing.ClassVar[Modelings]
    D_PLAN_HH2MD: typing.ClassVar[Modelings]
    D_PLAN_HH2MS: typing.ClassVar[Modelings]
    D_PLAN_HH2MS_DIL: typing.ClassVar[Modelings]
    D_PLAN_HH2M_SI: typing.ClassVar[Modelings]
    D_PLAN_HH2S: typing.ClassVar[Modelings]
    D_PLAN_HH2SUDA: typing.ClassVar[Modelings]
    D_PLAN_HHD: typing.ClassVar[Modelings]
    D_PLAN_HHM: typing.ClassVar[Modelings]
    D_PLAN_HHMD: typing.ClassVar[Modelings]
    D_PLAN_HHMS: typing.ClassVar[Modelings]
    D_PLAN_HHO: typing.ClassVar[Modelings]
    D_PLAN_HHS: typing.ClassVar[Modelings]
    D_PLAN_HM: typing.ClassVar[Modelings]
    D_PLAN_HMD: typing.ClassVar[Modelings]
    D_PLAN_HMS: typing.ClassVar[Modelings]
    D_PLAN_HMS_DIL: typing.ClassVar[Modelings]
    D_PLAN_HM_SI: typing.ClassVar[Modelings]
    D_PLAN_HM_SI_DIL: typing.ClassVar[Modelings]
    D_PLAN_HS: typing.ClassVar[Modelings]
    D_PLAN_INCO_UP: typing.ClassVar[Modelings]
    D_PLAN_INCO_UPG: typing.ClassVar[Modelings]
    D_PLAN_INCO_UPO: typing.ClassVar[Modelings]
    D_PLAN_MIX_STA: typing.ClassVar[Modelings]
    D_PLAN_SI: typing.ClassVar[Modelings]
    D_PLAN_THH2D: typing.ClassVar[Modelings]
    D_PLAN_THH2MD: typing.ClassVar[Modelings]
    D_PLAN_THH2MS: typing.ClassVar[Modelings]
    D_PLAN_THH2S: typing.ClassVar[Modelings]
    D_PLAN_THHD: typing.ClassVar[Modelings]
    D_PLAN_THHMD: typing.ClassVar[Modelings]
    D_PLAN_THHMS: typing.ClassVar[Modelings]
    D_PLAN_THHS: typing.ClassVar[Modelings]
    D_PLAN_THM: typing.ClassVar[Modelings]
    D_PLAN_THMD: typing.ClassVar[Modelings]
    D_PLAN_THMS: typing.ClassVar[Modelings]
    D_PLAN_THMS_DIL: typing.ClassVar[Modelings]
    D_PLAN_THVD: typing.ClassVar[Modelings]
    D_PLAN_THVS: typing.ClassVar[Modelings]
    FAISCEAU_3D: typing.ClassVar[Modelings]
    FLUIDE_2D: typing.ClassVar[Modelings]
    FLUIDE_3D: typing.ClassVar[Modelings]
    FLUI_ABSO_2D: typing.ClassVar[Modelings]
    FLUI_ABSO_3D: typing.ClassVar[Modelings]
    FLUI_PESA_2D: typing.ClassVar[Modelings]
    FLUI_STRU: typing.ClassVar[Modelings]
    FLUI_STRU_2D: typing.ClassVar[Modelings]
    GRAD_HHO_3D: typing.ClassVar[Modelings]
    GRAD_INCO_3D: typing.ClassVar[Modelings]
    GRAD_VARI_3D: typing.ClassVar[Modelings]
    GRILLE_EXCENTRE: typing.ClassVar[Modelings]
    GRILLE_MEMBRANE: typing.ClassVar[Modelings]
    HH2D_3D: typing.ClassVar[Modelings]
    HH2MD_3D: typing.ClassVar[Modelings]
    HH2MS_3D: typing.ClassVar[Modelings]
    HH2MS_DIL_3D: typing.ClassVar[Modelings]
    HH2M_SI_3D: typing.ClassVar[Modelings]
    HH2SUDA_3D: typing.ClassVar[Modelings]
    HH2S_3D: typing.ClassVar[Modelings]
    HHD_3D: typing.ClassVar[Modelings]
    HHMD_3D: typing.ClassVar[Modelings]
    HHMS_3D: typing.ClassVar[Modelings]
    HHM_3D: typing.ClassVar[Modelings]
    HHO_3D: typing.ClassVar[Modelings]
    HHS_3D: typing.ClassVar[Modelings]
    HMD_3D: typing.ClassVar[Modelings]
    HMS_3D: typing.ClassVar[Modelings]
    HMS_DIL_3D: typing.ClassVar[Modelings]
    HM_3D: typing.ClassVar[Modelings]
    HM_SI_3D: typing.ClassVar[Modelings]
    HM_SI_DIL_3D: typing.ClassVar[Modelings]
    HS_3D: typing.ClassVar[Modelings]
    INCO_UPG_3D: typing.ClassVar[Modelings]
    INCO_UPO_3D: typing.ClassVar[Modelings]
    INCO_UP_3D: typing.ClassVar[Modelings]
    INTERFACE_3D: typing.ClassVar[Modelings]
    INTERFACE_S_3D: typing.ClassVar[Modelings]
    JOINT_3D: typing.ClassVar[Modelings]
    JOINT_HYME_3D: typing.ClassVar[Modelings]
    MEMBRANE: typing.ClassVar[Modelings]
    MIX_STA_3D: typing.ClassVar[Modelings]
    PLAN_INTERFACE: typing.ClassVar[Modelings]
    PLAN_INTERFACE_S: typing.ClassVar[Modelings]
    PLAN_JHMS: typing.ClassVar[Modelings]
    PLAN_JOINT: typing.ClassVar[Modelings]
    PLAN_JOINT_HYME: typing.ClassVar[Modelings]
    PLAQ_MITC: typing.ClassVar[Modelings]
    POU_D_E: typing.ClassVar[Modelings]
    POU_D_EM: typing.ClassVar[Modelings]
    POU_D_SQUE: typing.ClassVar[Modelings]
    POU_D_T: typing.ClassVar[Modelings]
    POU_D_TG: typing.ClassVar[Modelings]
    POU_D_TGM: typing.ClassVar[Modelings]
    POU_D_T_GD: typing.ClassVar[Modelings]
    POU_FLUI_STRU: typing.ClassVar[Modelings]
    Planar: typing.ClassVar[Modelings]
    PlanarBar: typing.ClassVar[Modelings]
    PlaneStrain: typing.ClassVar[Modelings]
    PlaneStress: typing.ClassVar[Modelings]
    Q4G: typing.ClassVar[Modelings]
    Q4GG: typing.ClassVar[Modelings]
    SECH_3D: typing.ClassVar[Modelings]
    SECH_3D_DIAG: typing.ClassVar[Modelings]
    SI_3D: typing.ClassVar[Modelings]
    THH2D_3D: typing.ClassVar[Modelings]
    THH2MD_3D: typing.ClassVar[Modelings]
    THH2MS_3D: typing.ClassVar[Modelings]
    THH2S_3D: typing.ClassVar[Modelings]
    THHD_3D: typing.ClassVar[Modelings]
    THHMD_3D: typing.ClassVar[Modelings]
    THHMS_3D: typing.ClassVar[Modelings]
    THHM_3D: typing.ClassVar[Modelings]
    THHS_3D: typing.ClassVar[Modelings]
    THMD_3D: typing.ClassVar[Modelings]
    THMS_3D: typing.ClassVar[Modelings]
    THMS_DIL_3D: typing.ClassVar[Modelings]
    THM_3D: typing.ClassVar[Modelings]
    THVD_3D: typing.ClassVar[Modelings]
    THVS_3D: typing.ClassVar[Modelings]
    TUYAU_3M: typing.ClassVar[Modelings]
    TUYAU_6M: typing.ClassVar[Modelings]
    Tridimensional: typing.ClassVar[Modelings]
    TridimensionalAbsorbingBoundary: typing.ClassVar[Modelings]
    __members__: typing.ClassVar[dict[str, Modelings]]
    @typing.overload
    def __eq__(self, other: Modelings) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.SupportsInt | typing.SupportsIndex) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: Modelings) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.SupportsInt | typing.SupportsIndex) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class Formulation:
    """
    Enumeration of formulation.
        
    """
    Dil: typing.ClassVar[Formulation]
    DilInco: typing.ClassVar[Formulation]
    Linear: typing.ClassVar[Formulation]
    NoFormulation: typing.ClassVar[Formulation]
    Quadratic: typing.ClassVar[Formulation]
    Sta: typing.ClassVar[Formulation]
    StaInco: typing.ClassVar[Formulation]
    UP: typing.ClassVar[Formulation]
    UPPhi: typing.ClassVar[Formulation]
    UPsi: typing.ClassVar[Formulation]
    __members__: typing.ClassVar[dict[str, Formulation]]
    @typing.overload
    def __eq__(self, other: Formulation) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.SupportsInt | typing.SupportsIndex) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: Formulation) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.SupportsInt | typing.SupportsIndex) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class ModelSplitingMethod:
    """
    Enumeration for model split method .
        
    """
    Centralized: typing.ClassVar[ModelSplitingMethod]
    GroupOfCells: typing.ClassVar[ModelSplitingMethod]
    SubDomain: typing.ClassVar[ModelSplitingMethod]
    __members__: typing.ClassVar[dict[str, ModelSplitingMethod]]
    @typing.overload
    def __eq__(self, other: ModelSplitingMethod) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.SupportsInt | typing.SupportsIndex) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: ModelSplitingMethod) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.SupportsInt | typing.SupportsIndex) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class GraphPartitioner:
    """
    Enumeration for graph partitionner.
        
    """
    Metis: typing.ClassVar[GraphPartitioner]
    Scotch: typing.ClassVar[GraphPartitioner]
    __members__: typing.ClassVar[dict[str, GraphPartitioner]]
    @typing.overload
    def __eq__(self, other: GraphPartitioner) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.SupportsInt | typing.SupportsIndex) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: GraphPartitioner) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.SupportsInt | typing.SupportsIndex) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class Model(DataStructure):
    @typing.overload
    def __init__(self, arg0: ConnectionMesh) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: ConnectionMesh) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: BaseMesh) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: BaseMesh, arg1: bool) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: FiniteElementDescriptor) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: FiniteElementDescriptor, arg2: bool) -> None:
        ...
    def addModelingOnGroupOfCells(self, physics: Physics, modeling: Modelings, grpma: str, formulation: Formulation = ...) -> None:
        """
        Add modeling on all mesh
        
        Arguments:
            physics (Physics): Physics
            modeling (Modelings): Modeling
            grpma (str): Name of element group
            formulation (Formulation): Formulation (optional)
        """
    def addModelingOnMesh(self, physics: Physics, modeling: Modelings, formulation: Formulation = ...) -> None:
        """
        Add modeling on all mesh
        
        Arguments:
            physics (Physics): Physics
            modeling (Modelings): Modeling
            formulation (Formulation): Formulation (optional)
        """
    def banBalancing(self) -> None:
        """
                    Prohibit model balancing
        """
    def build(self) -> bool:
        ...
    def existsHHO(self) -> bool:
        ...
    def existsMultiFiberBeam(self) -> bool:
        ...
    def existsPartition(self) -> bool:
        ...
    def existsRdM(self) -> bool:
        """
                    To know if the model has RdM elements
        
                    Returns:
                        bool: *True* if the model contains beam, shell or discret elements, else *False*
        """
    def existsThm(self) -> bool:
        ...
    def getConnectionMesh(self) -> ConnectionMesh:
        """
                    Return the ConnectionMesh
        
                    Returns:
                        ConnectionMesh: a pointer to the ConnectionMesh
        """
    def getFiniteElementDescriptor(self) -> FiniteElementDescriptor:
        ...
    def getGeometricDimension(self) -> int:
        """
                    To know the geometric dimension supported by the model
        
                    Returns:
                        int: geometric dimension
        """
    def getGraphPartitioner(self) -> GraphPartitioner:
        ...
    def getMesh(self) -> BaseMesh:
        """
                    Return the mesh
        
                    Returns:
                        Mesh: a pointer to the mesh
        """
    def getModelisationName(self) -> str:
        """
                    Get modelisation name used in model
        
                    Returns:
                        str: modelisation name if single modelisation, else '#PLUSIEURS'
        """
    def getPartitionMethod(self) -> str:
        """
                    Get partition method
        
                    Returns:
                        str: partition method
        """
    def getPhysics(self) -> int:
        """
                    To know the physics supported by the model
        
                    Returns:
                        str: Mechanics or Thermal or Acoustic
        """
    def getSaneModel(self) -> Model:
        ...
    def getSplittingMethod(self) -> ModelSplitingMethod:
        ...
    def getTable(self, identifier: str) -> Table:
        """
                    Extract a Table from the datastructure.
        
                    Arguments:
                        identifier (str): Table identifier.
        
                    Returns:
                        Table: Table stored with the given identifier.
        """
    def getXfemContact(self) -> int:
        ...
    def isAcoustic(self) -> bool:
        """
                    To know if the model is acoustic or not
        
                    Returns:
                        bool: True - if the model is acoustic
        """
    def isAxis(self) -> bool:
        """
                    To know if the model is Axisymmetric
        
                    Returns:
                        bool: *True* if the model is axisymmetric, else *False*
        """
    def isMechanical(self) -> bool:
        """
                    To know if the model is mechanical or not
        
                    Returns:
                        bool: True - if the model is mechanical
        """
    def isThermal(self) -> bool:
        """
                    To know if the model is thermal or not
        
                    Returns:
                        bool: True - if the model is thermal
        """
    def isXfem(self) -> bool:
        ...
    def setFrom(self, model: Model) -> bool:
        """
                    Set a model defined on a ConnectionMesh from an other model
        
                    Arguments:
                        model (Model): Table identifier.
        """
    def setSaneModel(self, arg0: Model) -> None:
        ...
    @typing.overload
    def setSplittingMethod(self, arg0: ModelSplitingMethod, arg1: GraphPartitioner) -> None:
        ...
    @typing.overload
    def setSplittingMethod(self, arg0: ModelSplitingMethod) -> None:
        ...
    def xfemPreconditioningEnable(self) -> bool:
        ...
class PrestressingCable(DataStructure):
    @typing.overload
    def __init__(self, arg0: Model, arg1: MaterialField, arg2: ElementaryCharacteristics) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model, arg2: MaterialField, arg3: ElementaryCharacteristics) -> None:
        ...
    def getElementaryCharacteristics(self) -> ElementaryCharacteristics:
        ...
    def getMaterialField(self) -> MaterialField:
        ...
    def getModel(self) -> Model:
        """
        Return the Model.
        
        Returns:
            *Model*: Model object.
        """
class XfemCrack(DataStructure):
    @typing.overload
    def __init__(self, arg0: Mesh) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Mesh) -> None:
        ...
    def build(self) -> bool:
        ...
    def enrichModelWithXfem(self, arg0: Model) -> Model:
        ...
    def getAuxiliaryGrid(self) -> Mesh:
        ...
    def getCohesiveCrackTipForPropagation(self) -> list[str]:
        ...
    def getCrackFrontRadius(self) -> JeveuxVector:
        ...
    def getCrackLipsEntity(self) -> list[str]:
        ...
    def getCrackShape(self) -> CrackShape:
        ...
    def getCrackTipBasis(self) -> JeveuxVector:
        ...
    def getCrackTipCoords(self) -> JeveuxVector:
        ...
    def getCrackTipEntity(self) -> list[str]:
        ...
    def getCrackTipMultiplicity(self) -> JeveuxVector:
        ...
    def getCrackTipNodeFacesField(self) -> JeveuxVector:
        ...
    def getDiscontinuityType(self) -> str:
        ...
    def getDiscontinuousField(self) -> str:
        ...
    def getEnrichedCells(self) -> list[str]:
        ...
    def getEnrichedLayersNumber(self) -> int:
        ...
    def getEnrichmentRadiusZone(self) -> float:
        ...
    def getEnrichmentType(self) -> str:
        ...
    def getExistingCrackWithGrid(self) -> XfemCrack:
        ...
    def getJunctingCracks(self) -> list[XfemCrack]:
        ...
    def getMesh(self) -> Mesh:
        ...
    def getNormalLevelSetField(self) -> FieldOnNodesReal:
        ...
    def getNormalLevelSetFunction(self) -> Function:
        ...
    def getTable(self, identifier: str) -> Table:
        """
        Extract a Table from the datastructure.
        
        Arguments:
            identifier (str): Table identifier.
        
        Returns:
            Table: Table stored with the given identifier.
        """
    def getTangentialLevelSetField(self) -> FieldOnNodesReal:
        ...
    def getTangentialLevelSetFunction(self) -> Function:
        ...
    def getTipType(self) -> str:
        ...
    def insertJunctingCracks(self, arg0: XfemCrack) -> None:
        ...
    def setAuxiliaryGrid(self, arg0: Mesh) -> None:
        ...
    def setCohesiveCrackTipForPropagation(self, arg0: collections.abc.Sequence[str]) -> None:
        ...
    def setCrackLipsEntity(self, arg0: collections.abc.Sequence[str]) -> None:
        ...
    def setCrackShape(self, arg0: CrackShape) -> None:
        ...
    def setCrackTipEntity(self, arg0: collections.abc.Sequence[str]) -> None:
        ...
    def setDiscontinuityType(self, arg0: str) -> None:
        ...
    def setDiscontinuousField(self, arg0: str) -> None:
        ...
    def setEnrichedCells(self, arg0: collections.abc.Sequence[str]) -> None:
        ...
    def setEnrichedLayersNumber(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def setEnrichmentRadiusZone(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> None:
        ...
    def setEnrichmentType(self, arg0: str) -> None:
        ...
    def setExistingCrackWithGrid(self, arg0: XfemCrack) -> None:
        ...
    def setMesh(self, arg0: Mesh) -> None:
        ...
    def setNormalLevelSetField(self, arg0: FieldOnNodesReal) -> None:
        ...
    def setNormalLevelSetFunction(self, arg0: Function) -> None:
        ...
    def setPointForJunction(self, arg0: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        ...
    def setTangentialLevelSetField(self, arg0: FieldOnNodesReal) -> None:
        ...
    def setTangentialLevelSetFunction(self, arg0: Function) -> None:
        ...
    def updateInternalState(self) -> bool:
        ...
class Result(DataStructure):
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: str) -> None:
        ...
    def _build(self, feds: collections.abc.Sequence[FiniteElementDescriptor] = [], fnds: collections.abc.Sequence[EquationNumbering] = []) -> bool:
        """
        Build the result from the name of the result. It stores fields which are setted in c++ or
        created in fortran
        
        Arguments:
            feds (list[FiniteElementDescriptor]) : list of additional finite element descriptor used to
                build FieldOnCells
            fnds (list[EquationNumbering]) : list of additional field description used to
                build FieldOnNodes
        
        Returns:
            bool: *True* if ok.
        """
    def _getConstantFieldOnCellsChar16(self, name: str, index: typing.SupportsInt | typing.SupportsIndex, updatePtr: bool = True) -> ConstantFieldOnCellsChar16:
        """
        Get a ConstantFieldOnCellsChar16 from result.
        * For internal use only - prefer to use getField() *
        
        Arguments:
            name (str): symbolic name of the field in the result (ex: 'COMPORTEMENT', ...)
            index (int): index to set the field
            updatePtr (bool, optional): update pointer on values (default: True)
        
        Returns:
            ConstantFieldOnCellsChar16: field to get
        """
    def _getConstantFieldOnCellsReal(self, name: str, index: typing.SupportsInt | typing.SupportsIndex, updatePtr: bool = True) -> ConstantFieldOnCellsReal:
        """
        Get a ConstantFieldOnCellsReal from result.
        * For internal use only - prefer to use getField() *
        
        Arguments:
            name (str): symbolic name of the field in the result (ex: 'DEPL', 'VITE'...)
            index (int): index to set the field
            updatePtr (bool, optional): update pointer on values (default: True)
        
        Returns:
            ConstantFieldOnCellsReal: field to get
        """
    def _getFieldOnCellsComplex(self, name: str, index: typing.SupportsInt | typing.SupportsIndex, updatePtr: bool = True) -> FieldOnCellsComplex:
        """
        Get a FieldOnCellsComplex from result.
        * For internal use only - prefer to use getField() *
        
        Arguments:
            name (str): symbolic name of the field in the result (ex: 'DEPL', 'VITE'...)
            index (int): index to set the field
            updatePtr (bool, optional): update pointer on values (default: True)
        
        Returns:
            FieldOnCellsComplex: field to get
        """
    def _getFieldOnCellsLong(self, name: str, index: typing.SupportsInt | typing.SupportsIndex, updatePtr: bool = True) -> FieldOnCellsLong:
        """
        Get a FieldOnCellsLong from result.
        * For internal use only - prefer to use getField() *
        
        Arguments:
            name (str): symbolic name of the field in the result (ex: 'DEPL', 'VITE'...)
            index (int): index to set the field
            updatePtr (bool, optional): update pointer on values (default: True)
        
        Returns:
            FieldOnCellsLong: field to get
        """
    def _getFieldOnCellsReal(self, name: str, index: typing.SupportsInt | typing.SupportsIndex, updatePtr: bool = True) -> FieldOnCellsReal:
        """
        Get a FieldOnCellsReal from result.
        * For internal use only - prefer to use getField() *
        
        Arguments:
            name (str): symbolic name of the field in the result (ex: 'DEPL', 'VITE'...)
            index (int): index to set the field
            updatePtr (bool, optional): update pointer on values (default: True)
        
        Returns:
            FieldOnCellsReal: field to get
        """
    def _getFieldOnNodesComplex(self, name: str, index: typing.SupportsInt | typing.SupportsIndex, updatePtr: bool = True) -> FieldOnNodesComplex:
        """
        Get a FieldOnNodesComplex from result.
        * For internal use only - prefer to use getField() *
        
        Arguments:
            name (str): symbolic name of the field in the result (ex: 'DEPL', 'VITE'...)
            index (int): index to set the field
            updatePtr (bool, optional): update pointer on values (default: True)
        
        Returns:
            FieldOnNodesComplex: field to get
        """
    def _getFieldOnNodesReal(self, name: str, index: typing.SupportsInt | typing.SupportsIndex, updatePtr: bool = True) -> FieldOnNodesReal:
        """
        Get a FieldOnNodesReal from result.
        * For internal use only - prefer to use getField() *
        
        Arguments:
            name (str): symbolic name of the field in the result (ex: 'DEPL', 'VITE'...)
            index (int): index to set the field
            updatePtr (bool, optional): update pointer on values (default: True)
        
        Returns:
            FieldOnNodesReal: field to get
        """
    def _interpolateFieldOnCellsReal(self, name: str, value: typing.SupportsFloat | typing.SupportsIndex, para: str = 'INST', left: str = 'EXCLU', right: str = 'EXCLU', crit: str = 'RELATIF', prec: typing.SupportsFloat | typing.SupportsIndex = 1e-06, updatePtr: bool = True) -> FieldOnCellsReal:
        """
        Interpolate a FieldOnCellsReal from result.
        
        * For internal use only - prefer to use interpolateField() *
        
        Arguments:
            name (str): symbolic name of the field in the result (ex: 'DEPL', 'VITE'...)
            value (float) : acces variable value
            para (str, optional) : acces variable name (ex : 'INST'), (default : 'INST')
            left (str, optional) : extrapolation ('EXCLU', 'CONSTANT', 'LINEAIRE'), (default : 'EXCLU')
            right (str, optional) : extrapolation ('EXCLU', 'CONSTANT', 'LINEAIRE'), (default : 'EXCLU')
            crit (str, optional) : search precision criterion ('RELATIF', 'ABSOLU'), (default : 'RELATIF')
            prec (float, optional) : search precision value, (default : 1.e-6)
            updatePtr (bool, optional): update pointer on values (default: True)
        
        Returns:
            FieldOnCellsReal: interpolated field
        """
    def _interpolateFieldOnNodesReal(self, name: str, value: typing.SupportsFloat | typing.SupportsIndex, para: str = 'INST', left: str = 'EXCLU', right: str = 'EXCLU', crit: str = 'RELATIF', prec: typing.SupportsFloat | typing.SupportsIndex = 1e-06, updatePtr: bool = True) -> FieldOnNodesReal:
        """
        Interpolate a FieldOnNodesReal from result.
        
        * For internal use only - prefer to use interpolateField() *
        
        Arguments:
            name (str): symbolic name of the field in the result (ex: 'DEPL', 'VITE'...)
            value (float) : acces variable value
            para (str, optional) : acces variable name (ex : 'INST'), (default : 'INST')
            left (str, optional) : extrapolation ('EXCLU', 'CONSTANT', 'LINEAIRE'), (default : 'EXCLU')
            right (str, optional) : extrapolation ('EXCLU', 'CONSTANT', 'LINEAIRE'), (default : 'EXCLU')
            crit (str, optional) : search precision criterion ('RELATIF', 'ABSOLU'), (default : 'RELATIF')
            prec (float, optional) : search precision value, (default : 1.e-6)
            updatePtr (bool, optional): update pointer on values (default: True)
        
        Returns:
            FieldOnNodesReal: interpolated field
        """
    @typing.overload
    def _setField(self, field: FieldOnNodesReal, name: str, index: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Set a real FieldOnNodes to result.
        
        Arguments:
            field (FieldOnNodesReal): field to set
            name (str): symbolic name of the field in the result (ex: 'DEPL', 'VITE'...)
            index (int): index to set the field
        """
    @typing.overload
    def _setField(self, field: FieldOnNodesComplex, name: str, index: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Set a complex FieldOnNodes to result.
        
        Arguments:
            field (FieldOnNodesComplex): field to set
            name (str): symbolic name of the field in the result (ex: 'DEPL', 'VITE'...)
            index (int): index to set the field
        """
    @typing.overload
    def _setField(self, field: FieldOnCellsReal, name: str, index: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Set a real FieldOnCells to result
        
        Arguments:
            field (FieldOnCellsReal): field to set
            name (str): symbolic name of the field in the result (ex: 'VARI_ELGA', 'SIEF_ELGA'...)
            index (int): index to set the field
        """
    @typing.overload
    def _setField(self, field: FieldOnCellsComplex, name: str, index: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Set a complex FieldOnCells to result
        
        Arguments:
            field (FieldOnCellsComplex): field to set
            name (str): symbolic name of the field in the result (ex: 'VARI_ELGA', 'SIEF_ELGA'...)
            index (int): index to set the field
        """
    @typing.overload
    def _setField(self, field: FieldOnCellsLong, name: str, index: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Set a long FieldOnCells to result
        
        Arguments:
            field (FieldOnCellsLong): field to set
            name (str): symbolic name of the field in the result (ex: 'VARI_ELGA', 'SIEF_ELGA'...)
            index (int): index to set the field
        """
    @typing.overload
    def _setField(self, field: ConstantFieldOnCellsChar16, name: str, index: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Set a ConstantFieldOnCellsChar16 to result
        
        Arguments:
            field (ConstantFieldOnCellsChar16): field to set
            name (str): symbolic name of the field in the result (ex: 'COMPOR', ...)
            index (int): index to set the field
        """
    @typing.overload
    def _setField(self, field: ConstantFieldOnCellsReal, name: str, index: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Set a ConstantFieldOnCellsReal to result
        
        Arguments:
            field (ConstantFieldOnCellsReal): field to set
            name (str): symbolic name of the field in the result (ex: 'COMPOR', ...)
            index (int): index to set the field
        """
    def addEquationNumbering(self, arg0: EquationNumbering) -> None:
        ...
    def addFiniteElementDescriptor(self, arg0: FiniteElementDescriptor) -> bool:
        ...
    def allocate(self, nb_index: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Allocate result
        
        Arguments:
            nb_index (int):  number of index to allocate
        """
    @typing.overload
    def clear(self) -> None:
        """
        Clear fields, models, parameters, ... in result
        """
    @typing.overload
    def clear(self, index: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Clear fields, models, parameters, ... in result from the given index
        
        Arguments:
            index (int): index from begin cleaning
        """
    def createIndexFromParameter(self, para_name: str, para_value: str) -> int:
        """
        Create an index in the result
        
        Arguments:
            para_name (str): parameter name to store
            para_value (str): parameter value to store
        """
    def exists(self) -> bool:
        """
        The result exists or nor
        
        Returns:
            bool: True if the result exists else False
        """
    def getAccessParameters(self, only_access: bool = True) -> dict:
        """
        Return the access parameters of the result as Python dict.
        
        Returns:
            dict{str : list[int,float,str]}: Dict of values for each access variable.
        """
    def getAllElementaryCharacteristics(self) -> list[ElementaryCharacteristics]:
        """
        Return the list of all elementary characteristics used in the result
        
        Returns:
            list[ElementaryCharacteristics]: list of ElementaryCharacteristics.
        """
    def getConstantFieldsOnCellsChar16Names(self) -> list[str]:
        """
        Return the names of the contant char16 fields on cells as Python list.
        
        Returns:
            list(str): List of names of the contant fields on cells.
        """
    def getConstantFieldsOnCellsRealNames(self) -> list[str]:
        """
        Return the names of the contant real fields on cells as Python list.
        
        Returns:
            list(str): List of names of the contant fields on cells.
        """
    @typing.overload
    def getElementaryCharacteristics(self, index: typing.SupportsInt | typing.SupportsIndex) -> ElementaryCharacteristics:
        """
        Get elementary characterictics at the specfied index
        
        Arguments:
            index (int): index
        
        Returns:
            ElementaryCharacteristics: a pointer to elementary characterictics.
        """
    @typing.overload
    def getElementaryCharacteristics(self) -> ElementaryCharacteristics:
        ...
    def getEquationNumberings(self) -> list[EquationNumbering]:
        """
        Get list of field's description to build internal FieldOnNodes
        
        Returns:
            list[EquationNumbering]: list of field's description
        """
    @typing.overload
    def getFieldsNames(self) -> list[str]:
        """
        Return the list of names of stored fields
        
        Returns:
            list[str]: List of names of stored fields.
        """
    @typing.overload
    def getFieldsNames(self) -> list[str]:
        """
        Return the list of names of stored fields
        
        Returns:
            list[str]: List of names of stored fields.
        """
    def getFieldsOnCellsComplexNames(self) -> list[str]:
        """
        Return the names of the complex fields on cells as Python list.
        
        Returns:
            list(str): List of names of the complex fields on cells.
        """
    def getFieldsOnCellsLongNames(self) -> list[str]:
        """
        Return the names of the integer fields on cells as Python list.
        
        Returns:
            list(str): List of names of the integer fields on cells.
        """
    def getFieldsOnCellsRealNames(self) -> list[str]:
        """
        Return the names of the real fields on cells as Python list.
        
        Returns:
            list(str): List of names of the real fields on cells.
        """
    def getFieldsOnNodesComplexNames(self) -> list[str]:
        """
        Return the names of the complex fields on nodes as Python list.
        
        Returns:
            list(str): List of names of the complex fields on nodes.
        """
    def getFieldsOnNodesRealNames(self) -> list[str]:
        """
        Return the names of the real fields on nodes as Python list.
        
        Returns:
            list(str): List of names of the real fields on nodes.
        """
    def getFiniteElementDescriptors(self) -> list[FiniteElementDescriptor]:
        """
        Get list of finite element descriptor to build internal FieldOnCells
        
        Returns:
            list[FiniteElementDescriptor]: list of finite element descriptor
        """
    def getFirstIndex(self) -> int:
        """
        Get the first index stored in the result
        
        Returns:
            int: first index stored.
        """
    def getGeneralizedVectorComplexNames(self) -> list[str]:
        """
        Return the names of the complex generalized vectors as Python list.
        
        Returns:
            list(str): List of names of the complex generalized vectors.
        """
    def getGeneralizedVectorRealNames(self) -> list[str]:
        """
        Return the names of the real generalized vectors as Python list.
        
        Returns:
            list(str): List of names of the real generalized vectors.
        """
    def getIndexes(self) -> list[int]:
        """
        Return the list of indexes used to store fields
        
        Returns:
            list[int]: List of indexs used to store fields.
        """
    def getIndexesForFieldName(self, arg0: str) -> list[int]:
        """
                    Returns the list of indexes used to store a specific field,
                     indicated by its name.
        
                    Returns:
                        list[int]: List of indexs used to store fields.
        """
    def getLastIndex(self) -> int:
        """
        Get the last index stored in the result
        
        Returns:
            int: last index stored.
        """
    def getLastTime(self) -> float:
        """
        Get the last time value stored in the result
        
        Returns:
            float: last time value.
        """
    def getListOfLoads(self, index: typing.SupportsInt | typing.SupportsIndex) -> ListOfLoads:
        """
        Get list of loads on the specified index
        
        Arguments:
            index (int): index to get
        
        Returns:
            ListOfLoads: a pointer to list of loads.
        """
    @typing.overload
    def getMaterialField(self, index: typing.SupportsInt | typing.SupportsIndex) -> MaterialField:
        """
        Return the material field for the given index.
        
        Arguments:
            index (int): index
        
        Returns:
            MaterialField: Material field.
        """
    @typing.overload
    def getMaterialField(self) -> MaterialField:
        ...
    def getMaterialFields(self) -> list[MaterialField]:
        """
        Return the list of all material fields used in the result
        
        Returns:
            list[MaterialField]: list of material field.
        """
    def getMesh(self) -> BaseMesh:
        """
        Return a pointer to mesh
        
        Returns:
            mesh (Mesh): a pointer to the mesh.
        """
    @typing.overload
    def getModel(self, index: typing.SupportsInt | typing.SupportsIndex) -> Model:
        """
        Return the model for the given index.
        
        Arguments:
            index (int): index
        
        Returns:
            Model: Model object.
        """
    @typing.overload
    def getModel(self) -> Model:
        ...
    def getModels(self) -> list[Model]:
        """
        Return the list of all models used in the result
        
        Returns:
            list[Model]: list of models.
        """
    def getNumberOfIndexes(self) -> int:
        """
        Get the number of index stored in the result
        
        Returns:
            int: number of index stored.
        """
    def getParameters(self, only_access: bool = False) -> dict:
        """
        Return the parameters of the result as Python dict.
        
        Returns:
            dict{str : list[int,float,str]}: Dict of values for each parameter variable.
        """
    def getTable(self, identifier: str) -> Table:
        """
        Extract a Table from the datastructure.
        
        Arguments:
            identifier (str): Table identifier.
        
        Returns:
            Table: Table stored with the given identifier.
        """
    def getTime(self, index: typing.SupportsInt | typing.SupportsIndex) -> float:
        """
        Get time at the specified index
        
        Arguments:
            index (int):  index where to save time value
        
        Returns
            float: time value
        """
    @typing.overload
    def hasElementaryCharacteristics(self, index: typing.SupportsInt | typing.SupportsIndex) -> bool:
        """
        Test if a elementary characterictics is used at the specfied index
        
        Arguments:
            index (int): index
        
        Returns:
            bool: *True* if at least one elementary characterictics used else *False*.
        """
    @typing.overload
    def hasElementaryCharacteristics(self) -> bool:
        ...
    @typing.overload
    def hasListOfLoads(self, index: typing.SupportsInt | typing.SupportsIndex) -> bool:
        """
        Test if a list of loads is used at the specfied index
        
        Arguments:
            index (int): index
        
        Returns:
            bool: *True* if at least one list of loads is used else *False*.
        """
    @typing.overload
    def hasListOfLoads(self) -> bool:
        ...
    def hasMaterialField(self, index: typing.SupportsInt | typing.SupportsIndex) -> bool:
        """
        Test if a material field is used at the specfied index
        
        Arguments:
            index (int): index
        
        Returns:
            bool: *True* if at a material field used else *False*.
        """
    def hasModel(self, index: typing.SupportsInt | typing.SupportsIndex) -> bool:
        """
        Test if a model is used at the specfied index
        
        Arguments:
            index (int): index
        
        Returns:
            bool: *True* if at a model used else *False*.
        """
    def printInfo(self) -> None:
        ...
    def printListOfFields(self) -> None:
        """
        Print the names of all fields (real, complex, ...) stored in the result.
        """
    def printMedFile(self, filename: os.PathLike | str | bytes, medname: str = '', local: bool = True, internalVar: bool = True, fields: collections.abc.Sequence[str] = [], version: str = '') -> None:
        """
        Print the result in a MED file.
        
        Args:
            filename (Path|str): Path to the output file.
            medname (str): Name of the result in the MED file. (default: "")
            local (bool): Print only the local domain if *True*. (default: True)
            fields (list[str]): Name of fields to save. (default: all)
            version (str): Version of MED file.
        """
    def resize(self, nbIndexes: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Resize the object.
        
        Arguments:
            nbIndexes (int): new expected size. Should be greater than the current size,
                otherwise the size is unchanged.
        """
    @typing.overload
    def setElementaryCharacteristics(self, cara_elem: ElementaryCharacteristics, exists_ok: bool = False) -> None:
        """
        Set elementary characterictics on all indexs
        
        Arguments:
            cara_elem (ElementaryCharacteristics): elementary characterictics to set.
            exists_ok (bool): If *True*, pass silently if a Model is already defined. *False* by default.
        """
    @typing.overload
    def setElementaryCharacteristics(self, cara_elem: ElementaryCharacteristics, index: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Set elementary characterictics on the specified index
        
        Arguments:
            cara_elem (ElementaryCharacteristics): elementary characterictics to set.
            index (int): index to set
        """
    def setListOfLoads(self, load: ListOfLoads, index: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Set list of loads on the specified index
        
        Arguments:
            load (ListOfLoads): list of loads to set.
            index (int): index to set
        """
    @typing.overload
    def setMaterialField(self, mater: MaterialField, exists_ok: bool = False) -> None:
        """
        Set material field on all indexs
        
        Arguments:
            mater (MaterialField): material field to set.
            exists_ok (bool): If *True*, pass silently if a Model is already defined. *False* by default.
        """
    @typing.overload
    def setMaterialField(self, mater: MaterialField, index: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Set material field on the specified index
        
        Arguments:
            mater (MaterialField): material field to set.
            index (int): index to set
        """
    def setMatrices(self, stiffness: BaseAssemblyMatrix, mass: BaseAssemblyMatrix) -> None:
        """
        Set the stiffness and mass matrices of the result (object .REFD), as LIRE_RESU does.
        
        Arguments:
            stiffness (BaseAssemblyMatrix): Stiffness matrix, or None.
            mass (BaseAssemblyMatrix): Mass matrix, or None.
        """
    def setMesh(self, mesh: BaseMesh) -> None:
        """
        Set the mesh used by the result.
        
        Arguments:
            mesh (BaseMesh): mesh to set
        """
    @typing.overload
    def setModel(self, model: Model, exists_ok: bool = False) -> None:
        """
        Set model on all indexs
        
        Arguments:
            model (Model): Model to be assigned.
            exists_ok (bool): If *True*, pass silently if a Model is already defined. *False* by default.
        """
    @typing.overload
    def setModel(self, model: Model, index: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Set model on the specified index
        
        Arguments:
            model (Model): model to set
            index (int): index to set
        """
    @typing.overload
    def setParameterValue(self, para_name: str, para_value: typing.SupportsFloat | typing.SupportsIndex, index: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Add parameter at the specified index
        
        Arguments:
            para_name (float): parameter name to store
            para_value (float): parameter value to store
            index (int):  index where to save value of parameter
        """
    @typing.overload
    def setParameterValue(self, para_name: str, para_value: str, index: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Add parameter at the specified index
        
        Arguments:
            para_name (float): parameter name to store
            para_value (str): parameter value to store
            index (int):  index where to save value of parameter
        """
    def setTable(self, identifier: str, table: Table) -> None:
        """
        Set a Table to the datastructure.
        
        Arguments:
            identifier (str): Table identifier.
            Table: Table to be stored with the given identifier.
        """
    def setTime(self, time: typing.SupportsFloat | typing.SupportsIndex, index: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Add time at the specified index
        
        Arguments:
            time (float): time value to save
            index (int):  index where to save time value
        """
class TransientResult(Result):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: str) -> None:
        ...
class LoadResult(TransientResult):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class ThermalResult(TransientResult):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class DryingResult(TransientResult):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class CombinedFourierResult(Result):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class ElasticFourierResult(Result):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class ThermalFourierResult(Result):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class MultipleElasticResult(Result):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class NonLinearResult(TransientResult):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def getTangentMatrix(self: str) -> list[float]:
        ...
    def printMedFile(self, filename: os.PathLike | str | bytes, medname: str = '', local: bool = False, internalVar: bool = True, fields: collections.abc.Sequence[str] = [], version: str = '') -> None:
        """
        Print the result in a MED file.
        
        Args:
            filename (Path|str): Path to the output file.
            medname (str): Name of the result in the MED file. (default: "")
            local (bool): Print only the local domain if *True*. (default: True)
            internalVarl (bool); Save VARI_ELGA_NOMME or not. (default: True)
            fields (list[str]): Name of fields to save. (default: all)
            version (str): Version of MED file.
        """
    @typing.overload
    def setContact(self, arg0: Contact) -> None:
        ...
    @typing.overload
    def setContact(self, arg0: Contact, arg1: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
class PhysicalProblem:
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self, arg0: BaseDOFNumbering) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model, arg1: MaterialField) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model, arg1: MaterialField, arg2: ElementaryCharacteristics) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    @typing.overload
    def addDirichletBC(self, arg0: DirichletBC) -> None:
        ...
    @typing.overload
    def addDirichletBC(self, arg0: DirichletBC, arg1: Function, arg2: str) -> None:
        ...
    @typing.overload
    def addDirichletBC(self, arg0: DirichletBC, arg1: Formula, arg2: str) -> None:
        ...
    @typing.overload
    def addDirichletBC(self, arg0: DirichletBC, arg1: Function2D, arg2: str) -> None:
        ...
    @typing.overload
    def addDirichletBC(self, arg0: DirichletBC, arg1: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: MechanicalLoadReal) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: MechanicalLoadFunction) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: MechanicalLoadReal, arg1: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: MechanicalLoadReal, arg1: Function, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: MechanicalLoadReal, arg1: Formula, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: MechanicalLoadReal, arg1: Function2D, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: MechanicalLoadFunction, arg1: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: MechanicalLoadFunction, arg1: Function, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: MechanicalLoadFunction, arg1: Formula, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: MechanicalLoadFunction, arg1: Function2D, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: MechanicalLoadComplex) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: MechanicalLoadComplex, arg1: Function) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: MechanicalLoadComplex, arg1: Formula) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: MechanicalLoadComplex, arg1: Function2D) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ...) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Formula, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function2D, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Formula, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function2D, arg2: str) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ...) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Formula) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function2D) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ...) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Formula) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ..., arg1: Function2D) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ThermalLoadReal) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ThermalLoadReal, arg1: Function) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ThermalLoadReal, arg1: Formula) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ThermalLoadReal, arg1: Function2D) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ThermalLoadFunction) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ThermalLoadFunction, arg1: Function) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ThermalLoadFunction, arg1: Formula) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: ThermalLoadFunction, arg1: Function2D) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: AcousticLoadComplex) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: AcousticLoadComplex, arg1: Function) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: AcousticLoadComplex, arg1: Formula) -> None:
        ...
    @typing.overload
    def addLoad(self, arg0: AcousticLoadComplex, arg1: Function2D) -> None:
        ...
    def computeBehaviourProperty(self, COMPORTEMENT: typing.Any, SIGM_INIT: str = 'NON', INFO: typing.SupportsInt | typing.SupportsIndex = 1) -> None:
        """
            Create constant fields on cells for behaviour (COMPOR, CARCRI and MULCOM)
        
            Arguments:
                COMPORTEMENT (list[dict]): keywords as provided to STAT_NON_LINE/COMPORTEMENT
                SIGM_INIT (str): "OUI" if there is an initial stress field
                INFO (int): level of verbosity, 1 to have description of behaviour or 0 to be quiet
        """
    def computeDOFNumbering(self) -> bool:
        """
        Build DOF numbering from the model and loads
        
        Returns:
            Bool: True if success
        """
    def computeListOfLoads(self, command_name: str = '') -> bool:
        """
        Build the list of loads from the added loads
        
        Arguments:
            command_name (str): It is possible to add a command name to add more checking (default: "")
        
        Returns:
            Bool: True if success
        """
    def computeReferenceExternalStateVariables(self) -> None:
        """
            Compute field for external state variables reference value
        
            Returns:
                FieldOnCells: field for external state variables reference values
        """
    def getBehaviourProperty(self) -> BehaviourProperty:
        """
        Return the behaviour properties
        
        Returns:
            BehaviourProperty: a pointer to the behaviour properties
        """
    def getCodedMaterial(self) -> CodedMaterial:
        """
        Return the coded material
        
        Returns:
            CodedMaterial: a pointer to the coded material
        """
    def getDOFNumbering(self) -> BaseDOFNumbering:
        """
        Return the DOF numbering
        
        Returns:
            BaseDOFNumbering: a pointer to the DOF numbering
        """
    def getDirichletBCDOFs(self) -> list[int]:
        """
            Return a vector with DOFs eliminated by Dirichlet boundaries conditions (if it exists)
        
            Returns:
                tuple(int): a vector with DOFs eliminated by Dirichlet boundaries conditions of
                    size = neq + 1,
                    tuple(ieq = 0, neq - 1) = 1 then DOF eliminated else 0,
                    tuple(neq) = number of DOFs eliminated.
        """
    def getElementaryCharacteristics(self) -> ElementaryCharacteristics:
        """
        Return the elementary charateristics
        
        Returns:
            ElementaryCharacteristics: a pointer to the elementary charateristics
        """
    def getExternalStateVariables(self, time: typing.SupportsFloat | typing.SupportsIndex) -> FieldOnCellsReal:
        """
            Get the field for external state variables
        
            Arguments:
                time [float] : time value to evaluate values
        
            Returns:
                FieldOnCellsReal : external values
        """
    def getListOfLoads(self) -> ListOfLoads:
        """
        Return list of loads.
        
        Returns:
            ListOfLoads: a pointer to list of loads
        """
    def getMaterialField(self) -> MaterialField:
        """
        Return the material field
        
        Returns:
            MaterialField: a pointer to the material field
        """
    def getMesh(self) -> BaseMesh:
        """
        Return the mesh
        
        Returns:
            Mesh: a pointer to the mesh
        """
    def getModel(self) -> Model:
        """
        Return the model
        
        Returns:
            Model: a pointer to the model
        """
    def getReferenceExternalStateVariables(self) -> FieldOnCellsReal:
        """
            Get the field of reference values for external state variables
        
            Returns:
                FieldOnCellsReal : field of reference values
        """
    def isAcoustic(self) -> bool:
        """
                    To know if the probleme is acoustic or not
        
                    Returns:
                        bool: True - if the model is acoustic
        """
    def isMechanical(self) -> bool:
        """
                    To know if the problem is mechanical or not
        
                    Returns:
                        bool: True - if the model is mechanical
        """
    def isThermal(self) -> bool:
        """
                    To know if the problem is thermal or not
        
                    Returns:
                        bool: True - if the model is thermal
        """
    def setContactFED(self, virtualCell: FiniteElementDescriptor) -> None:
        """
                Set virtual cells from contact pairing
        
                Arguments:
                    virtualCell (FiniteElementDescriptor)): a pointer to the FED
        """
    def setContactSlaveFED(self, contact: FiniteElementDescriptor) -> None:
        """
                Set virtual cells from contact definition
        
                Arguments:
                    virtualCell (FiniteElementDescriptor)): a pointer to the FED
        """
    def setDOFNumbering(self, dofNum: BaseDOFNumbering) -> None:
        """
        Set the DOF numbering
        
        Arguments:
            dofNum (BaseDOFNumbering): a pointer to the DOF numbering
        """
    def setListOfLoads(self, loads: ListOfLoads) -> None:
        """
        Set list of loads
        
        Arguments:
            loads (ListOfLoads): a pointer to the list of loads
        """
    def zeroDirichletBCDOFs(self, arg0: FieldOnNodesReal) -> None:
        """
            Set in-place to zero the DOFs with DirichletBC (aka not assigned by Lagrange multipliers)
        
            Returns:
                field(FieldOnNodes): the modified field
        """
class Glossary:
    def getComponent(self, arg0: str) -> PhysicalQuantityComponent:
        ...
    def getModeling(self, arg0: str) -> Modelings:
        ...
    def getPhysics(self, arg0: str) -> Physics:
        ...
class CyclicSymmetryMode(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class FullResult(Result):
    @typing.overload
    def __init__(self, arg0: str, arg1: str) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def getDOFNumbering(self) -> BaseDOFNumbering:
        ...
    def setDOFNumbering(self, arg0: BaseDOFNumbering) -> None:
        ...
class ModeResult(FullResult):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def getDOFNumbering(self) -> BaseDOFNumbering:
        ...
    def getMassMatrix(self) -> AssemblyMatrixDisplacementReal | AssemblyMatrixDisplacementComplex | AssemblyMatrixTemperatureReal | AssemblyMatrixPressureReal:
        ...
    def getNumberOfDynamicModes(self) -> int:
        ...
    def getNumberOfStaticModes(self) -> int:
        ...
    def getStiffnessMatrix(self) -> AssemblyMatrixDisplacementReal | AssemblyMatrixDisplacementComplex | AssemblyMatrixTemperatureReal | AssemblyMatrixPressureReal:
        ...
    @typing.overload
    def setMassMatrix(self, arg0: AssemblyMatrixDisplacementReal) -> None:
        ...
    @typing.overload
    def setMassMatrix(self, arg0: AssemblyMatrixTemperatureReal) -> None:
        ...
    @typing.overload
    def setMassMatrix(self, arg0: AssemblyMatrixDisplacementComplex) -> None:
        ...
    @typing.overload
    def setMassMatrix(self, arg0: GeneralizedAssemblyMatrixComplex) -> None:
        ...
    @typing.overload
    def setStiffnessMatrix(self, arg0: AssemblyMatrixDisplacementReal) -> None:
        ...
    @typing.overload
    def setStiffnessMatrix(self, arg0: AssemblyMatrixTemperatureReal) -> None:
        ...
    @typing.overload
    def setStiffnessMatrix(self, arg0: AssemblyMatrixDisplacementComplex) -> None:
        ...
    @typing.overload
    def setStiffnessMatrix(self, arg0: AssemblyMatrixPressureReal) -> None:
        ...
    @typing.overload
    def setStiffnessMatrix(self, arg0: AssemblyMatrixPressureReal) -> None:
        ...
    @typing.overload
    def setStiffnessMatrix(self, arg0: GeneralizedAssemblyMatrixReal) -> None:
        ...
    def setStructureInterface(self, arg0: StructureInterface) -> None:
        ...
class ModeResultComplex(ModeResult):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def setDampingMatrix(self, arg0: AssemblyMatrixDisplacementReal) -> bool:
        ...
    @typing.overload
    def setStiffnessMatrix(self, arg0: AssemblyMatrixDisplacementReal) -> bool:
        ...
    @typing.overload
    def setStiffnessMatrix(self, arg0: AssemblyMatrixDisplacementComplex) -> bool:
        ...
    @typing.overload
    def setStiffnessMatrix(self, arg0: AssemblyMatrixTemperatureReal) -> bool:
        ...
    @typing.overload
    def setStiffnessMatrix(self, arg0: AssemblyMatrixPressureReal) -> bool:
        ...
    @typing.overload
    def setStiffnessMatrix(self, arg0: GeneralizedAssemblyMatrixReal) -> bool:
        ...
    @typing.overload
    def setStiffnessMatrix(self, arg0: GeneralizedAssemblyMatrixComplex) -> bool:
        ...
    def setStructureInterface(self, arg0: StructureInterface) -> bool:
        ...
class AcousticModeResult(FullResult):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def setStiffnessMatrix(self, arg0: AssemblyMatrixPressureReal) -> bool:
        ...
class BucklingModeResult(FullResult):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def getStiffnessMatrix(self) -> AssemblyMatrixDisplacementReal | AssemblyMatrixDisplacementComplex | AssemblyMatrixTemperatureReal | AssemblyMatrixPressureReal:
        ...
    @typing.overload
    def setStiffnessMatrix(self, arg0: AssemblyMatrixDisplacementReal) -> bool:
        ...
    @typing.overload
    def setStiffnessMatrix(self, arg0: AssemblyMatrixDisplacementComplex) -> bool:
        ...
    @typing.overload
    def setStiffnessMatrix(self, arg0: AssemblyMatrixTemperatureReal) -> bool:
        ...
    @typing.overload
    def setStiffnessMatrix(self, arg0: AssemblyMatrixPressureReal) -> bool:
        ...
    @typing.overload
    def setStiffnessMatrix(self, arg0: GeneralizedAssemblyMatrixReal) -> bool:
        ...
    @typing.overload
    def setStiffnessMatrix(self, arg0: GeneralizedAssemblyMatrixComplex) -> bool:
        ...
class GeneralizedResultReal(DataStructure):
    pass
class GeneralizedResultComplex(DataStructure):
    pass
class TransientGeneralizedResult(GeneralizedResultReal):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def build(self) -> bool:
        """
        Builds C++ arguments associated to attributes stored by blocks of time indices
        """
    @typing.overload
    def getAccelerationValues(self) -> list[float]:
        """
        Return generalized accelerations values for all time indices.
        
        Returns:
            list[double]: generalized accelerations values.
        """
    @typing.overload
    def getAccelerationValues(self, idx: typing.SupportsInt | typing.SupportsIndex) -> list[float]:
        """
        Return generalized accelerations values at a given time index.
        
        Arguments:
            idx (int): time index
        
        Returns:
            list[double]: generalized accelerations values.
        """
    def getDOFNumbering(self) -> DOFNumbering:
        """
        Get DOF numbering
        
        Returns:
            DOFNumbering: DOF numbering
        """
    @typing.overload
    def getDisplacementValues(self) -> list[float]:
        """
        Return generalized displacements values for all time indices.
        
        Returns:
            list[double]: generalized displacements values.
        """
    @typing.overload
    def getDisplacementValues(self, idx: typing.SupportsInt | typing.SupportsIndex) -> list[float]:
        """
        Return generalized displacements values at a given time index.
        
        Arguments:
            idx (int): time index
        
        Returns:
            list[double]: generalized displacements values.
        """
    def getGeneralizedDOFNumbering(self) -> GeneralizedDOFNumbering:
        """
        Get generalized DOF numbering
        
        Returns:
            GeneralizedDOFNumbering: generalized DOF numbering
        """
    def getIndexes(self) -> list[int]:
        """
        Returns time indices of the transient calculation
        
        Returns:
            list[int]: time indices
        """
    def getNumberOfModes(self) -> int:
        """
        Returns the number of vectors in the generalized basis
        
        Returns:
            int: number of vectors in the generalized basis
        """
    def getTimes(self) -> list[float]:
        """
        Returns values of instants of the transient calculation
        
        Returns:
            list[float]: instants values
        """
    @typing.overload
    def getVelocityValues(self) -> list[float]:
        """
        Return generalized velocities values for all time indices.
        
        Returns:
            list[double]: generalized velocities values.
        """
    @typing.overload
    def getVelocityValues(self, idx: typing.SupportsInt | typing.SupportsIndex) -> list[float]:
        """
        Return generalized velocities values at a given time index.
        
        Arguments:
            idx (int): time index
        
        Returns:
            list[double]: generalized velocities values.
        """
    def setAccelerationValues(self, idx: typing.SupportsInt | typing.SupportsIndex, val: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> bool:
        """
        Set generalized acceleration values at a given time index.
        
        Arguments:
            idx (int): time index
        
            val (list[double]): generalized acceleration values.
        """
    def setDOFNumbering(self, dofn: DOFNumbering) -> bool:
        """
        Set DOF numbering
        
        Arguments:
            dofn (DOFNumbering): DOF numbering
        """
    def setDisplacementValues(self, idx: typing.SupportsInt | typing.SupportsIndex, val: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> bool:
        """
        Set generalized displacement values at a given time index.
        
        Arguments:
            idx (int): time index
        
            val (list[double]): generalized displacement values.
        """
    def setGeneralizedDOFNumbering(self, dofg: GeneralizedDOFNumbering) -> bool:
        """
        Set generalized DOF numbering
        
        Arguments:
            dofg (GeneralizedDOFNumbering): generalized DOF numbering
        """
    def setVelocityValues(self, idx: typing.SupportsInt | typing.SupportsIndex, val: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> bool:
        """
        Set generalized velocity values at a given time index.
        
        Arguments:
            idx (int): time index
        
            val (list[double]): generalized velocity values.
        """
class HarmoGeneralizedResult(GeneralizedResultComplex):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def getDOFNumbering(self) -> DOFNumbering:
        ...
    def getDisplacement(self) -> list[complex]:
        ...
    def getGeneralizedDOFNumbering(self) -> GeneralizedDOFNumbering:
        ...
    def setAcceleration(self, arg0: collections.abc.Sequence[complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex]) -> bool:
        ...
    def setDOFNumbering(self, arg0: DOFNumbering) -> bool:
        ...
    def setDisplacement(self, arg0: collections.abc.Sequence[complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex]) -> bool:
        ...
    def setGeneralizedDOFNumbering(self, arg0: GeneralizedDOFNumbering) -> bool:
        ...
    def setVelocity(self, arg0: collections.abc.Sequence[complex | typing.SupportsComplex | typing.SupportsFloat | typing.SupportsIndex]) -> bool:
        ...
class ElasticResult(Result):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class MeshCoordinatesField(DataStructure):
    @typing.overload
    def __add__(self, arg0: MeshCoordinatesField) -> MeshCoordinatesField:
        ...
    @typing.overload
    def __add__(self, arg0: FieldOnNodesReal) -> MeshCoordinatesField:
        ...
    @typing.overload
    def __add__(self: FieldOnNodesReal, arg0: MeshCoordinatesField) -> MeshCoordinatesField:
        ...
    def __getitem__(self, node_id: typing.SupportsInt | typing.SupportsIndex) -> typing.Annotated[list[float], "FixedSize(3)"]:
        """
        Return the coordinates (x,y,z) at of Node node_id in the vector.
        
        The value is the same as *getValues()[3*node_id:3*node_id+2]* without creating the entire vector.
        
        Returns:
            tuple[float]: coordinates (x,y,z).
        """
    def __iadd__(self, arg0: MeshCoordinatesField) -> MeshCoordinatesField:
        ...
    def __imul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> MeshCoordinatesField:
        ...
    def __init__(self, arg0: str) -> None:
        ...
    def __isub__(self, arg0: MeshCoordinatesField) -> MeshCoordinatesField:
        ...
    def __mul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> MeshCoordinatesField:
        ...
    def __neg__(self) -> MeshCoordinatesField:
        ...
    def __rmul__(self, arg0: typing.SupportsFloat | typing.SupportsIndex) -> MeshCoordinatesField:
        ...
    def __sub__(self, arg0: MeshCoordinatesField) -> MeshCoordinatesField:
        ...
    def copy(self) -> MeshCoordinatesField:
        """
        Return a copy of MeshCoordinatesField object
        
        Returns:
            MeshCoordinatesField : MeshCoordinatesField object
        """
    def getNode(self, node_id: typing.SupportsInt | typing.SupportsIndex) -> Node:
        """
        Return a node
        
        Arguments:
            node_id [int] : node id
        
        Returns:
            Node: Node object.
        """
    def getValues(self) -> JeveuxVector:
        """
        Return a list of values of the coordinates as (x1, y1, z1, x2, y2, z2...)
        
        Returns:
            list[float]: List of coordinates (size = 3 * number of nodes).
        """
    def setNode(self, node: Node) -> None:
        """
        Set a node
        
        Arguments:
            node [Node] : node to set.
        """
    def size(self) -> int:
        """
        Return the size of the field
        
        Returns:
            int : number of values of MeshCoordinatesField object
        """
    def toFieldOnNodes(self, mesh: BaseMesh) -> FieldOnNodesReal:
        """
        Convert to FieldOnNodes
        
        Arguments:
            mesh[Mesh]: the mesh where the coordinates come from
        
        Returns:
            FieldOnNodesReal: the corresponding field
        """
    def updateValuePointers(self) -> None:
        """
        Update values of internal pointer.
        """
class FullTransientResult(FullResult):
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
class FullHarmonicResult(FullResult):
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
class FullHarmonicAcousticResult(FullResult):
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
class FluidStructureModalBasis(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def getTable(self, identifier: str) -> Table:
        """
        Extract a Table from the datastructure.
        
        Arguments:
            identifier (str): Table identifier.
        
        Returns:
            Table: Table stored with the given identifier.
        """
class GeneralizedModeResult(FullResult):
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    def getDampingMatrix(self) -> GeneralizedAssemblyMatrixReal:
        ...
    def getGeneralizedDOFNumbering(self) -> GeneralizedDOFNumbering:
        ...
    def getGeneralizedVectorComplex(self, arg0: str, arg1: typing.SupportsInt | typing.SupportsIndex) -> GeneralizedAssemblyVectorComplex:
        ...
    def getGeneralizedVectorReal(self, arg0: str, arg1: typing.SupportsInt | typing.SupportsIndex) -> GeneralizedAssemblyVectorReal:
        ...
    def getStiffnessMatrix(self) -> GeneralizedAssemblyMatrixReal | GeneralizedAssemblyMatrixComplex:
        ...
    def setDampingMatrix(self, arg0: GeneralizedAssemblyMatrixReal) -> bool:
        ...
    def setGeneralizedDOFNumbering(self, arg0: GeneralizedDOFNumbering) -> bool:
        ...
    @typing.overload
    def setStiffnessMatrix(self, arg0: GeneralizedAssemblyMatrixReal) -> bool:
        ...
    @typing.overload
    def setStiffnessMatrix(self, arg0: GeneralizedAssemblyMatrixComplex) -> bool:
        ...
class MGISBehaviour(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def _internal_state(self) -> list[str]:
        """
        Returns internal state.
        
        Returns:
            list[str]: internal state.
        """
    def setBehaviourName(self, name: str) -> None:
        """
        Define the name of the behaviour to be used from the MFront library.
        
        Arguments:
            name: Name of the behaviour.
        """
    def setLibPath(self, path: str) -> None:
        """
        Set the path to the MFront library.
        
        Arguments:
            path: Library path.
        """
class ParallelMesh(BaseMesh):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def _create_joints(self, domains: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], globalNodeIds: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], nodesOwner: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], globalCellIds: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], joints: collections.abc.Sequence[collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]], nbLayer: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Create the joints between domains (*for internal use*).
        
        Arguments:
            domains (list[int]): Names of the remote domains.
            globalNodeIds (list[int]): Global IDs of each node.
            nodesOwner (list[int]): Owner of each node.
            globalCellIds (list[int]): Global IDs of each cell.
            joints (list[list[int]]): Definition of *E* mission and *R* eception joints.
            nbLayer (int]): Number of ghost layers.
        """
    def _endDefinition(self) -> None:
        """
        Terminate the mesh creation (*for internal use*).
        """
    def _getNodes(self, group_name: collections.abc.Sequence[str] = [], localNumbering: bool = False, same_rank: typing.SupportsInt | typing.SupportsIndex = ...) -> list[int]:
        """
        Return the list of the indexes of the nodes that belong to a group of nodes
        with (local or global) indexing and a restriction to MPI-rank.
        * For internal use only *
        
        Arguments:
            group_name (str): Name of the group (default: "" = all nodes).
            localNumbering (bool) : use local or global numbering (default: True)
            same_rank : - None: keep all nodes (default: None)
                        - True: keep the nodes which are owned by the current MPI-rank
                        - False: keep the nodes which are not owned by the current MPI-rank
        
        Returns:
            list[int]: Indexes of the nodes of the group.
        """
    def _getNodesFromCells(self, group_name: collections.abc.Sequence[str], localNumbering: bool = False, same_rank: typing.SupportsInt | typing.SupportsIndex = ...) -> list[int]:
        """
        Returns the nodes indexes of a group of cells.
        For developers only.
        
        Arguments:
            group_name (str): Name of the group.
            localNumbering (bool) : use local or global numbering (default: True)
            same_rank : - None: keep all nodes (default: None)
                        - True keep the nodes which are owned by the current MPI-rank
                        - False: keep the nodes which are not owned by the current MPI-rank
        
        Returns:
            list[int]: Indexes of the nodes of the group.
        """
    def _updateGlobalGroupOfCells(self) -> bool:
        """
        Share and update global groups of cells between MPI process.
        
        This function has to be used by developer only and not user
        
        Returns:
            bool: *True* if succeeds, *False* otherwise.
        """
    def _updateGlobalGroupOfNodes(self) -> bool:
        """
        Share and update global groups of nodes between MPI process.
        
        This function has to be used by developer only and not user
        
        Returns:
            bool: *True* if succeeds, *False* otherwise.
        """
    def convertToBiQuadratic(self, info: typing.SupportsInt | typing.SupportsIndex = 1) -> ParallelMesh:
        """
        Convert the mesh to a bi-quadratic one.
        For cells that have no bi-quadratic version, the quadratic version is used.
        
        Arguments:
            info (int) : verbosity mode (1 or 2). Default 1.
        
        Returns:
            ParallelMesh: the bi-quadratic mesh.
        """
    def convertToCubic(self, info: typing.SupportsInt | typing.SupportsIndex = 1) -> ParallelMesh:
        """
        Convert the mesh to a cubic one.
        
        Arguments:
            info (int) : verbosity mode (1 or 2). Default 1.
        
        Returns:
            Mesh: the cubic mesh.
        """
    def convertToLinear(self, info: typing.SupportsInt | typing.SupportsIndex = 1) -> ParallelMesh:
        """
        Convert the mesh to a linear one.
        
        Arguments:
            info (int) : verbosity mode (1 or 2). Default 1.
        
        Returns:
            ParallelMesh: the linearized mesh.
        """
    def convertToQuadratic(self, info: typing.SupportsInt | typing.SupportsIndex = 1) -> ParallelMesh:
        """
        Convert the mesh to a quadratic one.
        
        Arguments:
            info (int) : verbosity mode (1 or 2). Default 1.
        
        Returns:
            ParallelMesh: the quadratic mesh.
        """
    def fix(self, remove_orphan: bool = True, positive_measure: bool = True, outward_normal: bool = True, double_nodes: bool = True, double_cells: bool = True, tole: typing.SupportsFloat | typing.SupportsIndex = 1e-07, info: typing.SupportsInt | typing.SupportsIndex = 1) -> ParallelMesh:
        """
        Fix potential problems.
        
        Arguments:
            remove_orphan (bool) : remove orphelan nodes.
            positive_measure (bool) : reorder nodes to have a positive measure of cells.
            outward_normal (bool) : reorder nodes to have an outward normal for boundary faces.
            double_nodes (bool) : merge double nodes with almost same coordinates.
            double_cells (bool) : merge double cells with same nodes.
            tole (float) : tolerance for double nodes
            info (int) : verbosity mode (0 or 1 or 2).
        
        Returns:
            Mesh: fixed mesh
        """
    def getAllMedCellsTypes(self) -> list[int]:
        """
        Return all Med types available in mesh (for all processors).
        
        Returns:
            list[int]: List of Med types.
        """
    @typing.overload
    def getCells(self, group_name: str) -> list[int]:
        """
        Return the list of the indexes of the cells that belong to a group of cells.
        
        Arguments:
            group_name (str): Name of the local group.
        
        Returns:
            list[int]: Indexes of the cells of the local group.
        """
    @typing.overload
    def getCells(self, groups_name: collections.abc.Sequence[str] = []) -> list[int]:
        """
        Return the list of the indexes of the cells that belong to the groups of cells.
        
        Arguments:
            groups_name (str): Name of the local groups.
        
        Returns:
            list[int]: Indexes of the cells of the local groups.
        """
    def getCellsOwner(self) -> JeveuxVector:
        """
        Return the rank of the processor which owns the cells
        
        Returns:
            list[int]: MPI-Rank of the owners of the cells
        """
    def getCellsRanks(self) -> list[list[int]]:
        """
        Return the rank of the sub-domains which have the cells.
        The first subdomain given for a cell is its owner.
        
        Returns:
            list[list[int]]: MPI-Rank of of the subdomains
        """
    def getGlobalToLocalNodeIds(self) -> dict[int, int]:
        """
                Returns global to local IDs mapping for nodes
        
                Returns:
                    dict[int]: global to local IDs mapping.
        """
    def getGroupsOfCells(self, local: bool = False) -> list[str]:
        """
        Return the list of the existing (local or global) groups of cells.
        
        Arguments:
            local (bool): search in local or global groups
        
        Returns:
            list[str]: List of (local or global) groups names (stripped).
        """
    def getGroupsOfNodes(self, local: bool = False) -> list[str]:
        """
        Return the list of the existing (local or global) groups of nodes.
        
        Arguments:
            local (bool): search in local or global groups
        
        Returns:
            list[str]: List of (local or global) groups names (stripped).
        """
    def getInnerCells(self) -> list[int]:
        """
        Return the list of the indexes of the inner cells in the mesh
        
        Returns:
            list[int]: Indexes of the cells.
        """
    def getInnerNodes(self) -> list[int]:
        """
        Return the list of the indexes of the inner nodes in the mesh
        
        Returns:
            list[int]: Indexes of the nodes.
        """
    def getLastGhostsLayer(self) -> JeveuxVector:
        """
        Return ids in local numbering of ghost nodes on the last layer
        
        Returns:
            list[int]: List of Nodes ids.
        """
    def getNodesOwner(self) -> JeveuxVector:
        """
        Return the rank of the processor which owns the nodes
        
        Returns:
            list[int]: MPI-Rank of the owner of the nodes
        """
    def getNodesRanks(self) -> list[list[int]]:
        """
        Return the rank of the sub-domains which have the nodes.
        The first subdomain given for a node is its owner.
        
        Returns:
            list[list[int]]: MPI-Rank of of the subdomains
        """
    def getOppositeDomains(self) -> JeveuxVector:
        """
        Returns the list of opposite domains of local process
        """
    def getOuterCells(self) -> list[int]:
        """
        Return the list of the indexes of the outer cells in the mesh
        
        Returns:
            list[int]: Indexes of the cells.
        """
    def getOuterNodes(self) -> list[int]:
        """
        Return the list of the indexes of the outer nodes in the mesh
        
        Returns:
            list[int]: Indexes of the nodes.
        """
    def getReceiveJoint(self, rank: typing.SupportsInt | typing.SupportsIndex) -> list[int]:
        """
        Returns ids of nodes in joint (inner nodes) for an opposite process
        
        Arguments:
            rank: Rank of opposite domain
        """
    def getSendJoint(self, rank: typing.SupportsInt | typing.SupportsIndex) -> list[int]:
        """
        Returns ids of nodes in joint (inner nodes) for an opposite process
        
        Arguments:
            rank: Rank of opposite domain
        """
    def hasGroupOfCells(self, group_name: str, local: bool = False) -> bool:
        """
        The global group exists in the mesh
        
        Arguments:
            group_name (str): Name of the global group.
            local (bool): search in local or global groups
        
        Returns:
            bool: *True* if exists, *False* otherwise.
        """
    def hasGroupOfNodes(self, group_name: str, local: bool = False) -> bool:
        """
        The (local or global) group exists in the mesh
        
        Arguments:
            group_name (str): Name of the (local or global) group.
            local (bool): search local or global groups
        
        Returns:
            bool: *True* if exists, *False* otherwise.
        """
    def isQuadratic(self, local: bool = False) -> bool:
        """
        Tells if the mesh contains quadratic cells.
        
        Arguments:
            local (bool): if *True* only local cells are checked.
        
        Returns:
            bool: *True* if the mesh contains quadratic cells, *False* otherwise.
        """
    def printMedFile(self, fileName: os.PathLike | str | bytes, local: bool = True, version: typing.Annotated[collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], "FixedSize(3)"] = [0, 0, 0], mode: str = 'a') -> bool:
        """
        Print the mesh in the MED format
        
        Arguments:
            filename (Path|str): Name of the file
            local (bool=True) : print local values only (relevant for a ParallelMesh only)
            version (list): list of size 3 ([major, minor, release])
            mode (str): 'a' or 'w' ('w' to overwrite file)
        
        Returns:
            Bool: True if of
        """
    def setGroupOfCells(self, group_name: str, cell_ids: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> None:
        """
        Set new group of cells in the mesh
        
        Arguments:
            group_name (str): Name of the new group.
            cell_ids (list[int]) : cell ids which are in the group
        """
    def setGroupOfNodes(self, group_name: str, node_ids: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], localNumbering: bool = False) -> None:
        """
        Set new group of nodes in the mesh
        
        Arguments:
            group_name (str): Name of the new group.
            node_ids (list[int]) : node ids which are in the group
            localNumbering=false (bool): ids are given in the local numbering ?
        """
    def setLastGhostsLayer(self, node_ids: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> None:
        """
        Set ids in local numbering of ghost nodes on the last layer
        
        Arguments:
            list[int]: List of ghost nodes ids.
        """
class ParallelEquationNumbering(EquationNumbering):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def getDOFsWithDescription(self, cmps: collections.abc.Sequence[str] = [], groupNames: collections.abc.Sequence[str] = [], local: bool = True, same_rank: typing.SupportsInt | typing.SupportsIndex = ...) -> tuple[tuple[list[int], list[str]], list[int]]:
        """
        Get the dofs associated to the given component restricted to the given group.
        
        Arguments:
            cmps (list[str]): components to extract.
            groupNames (list[str]): group names to filter.
            local (bool): if True use local dof index else use global index in HPC
            same_rank : - None: keep all nodes (default: None)
                        - True: keep the nodes which are owned by the current MPI-rank
                        - False: keep the nodes which are not owned by the current MPI-rank
        
        Returns:
            pair[list[int], list[str]]: list of nodes and list of components
            list[int]: list of dofs
        """
    @typing.overload
    def getDOFsWithDescription(self, cmps: collections.abc.Sequence[str] = [], nodes: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex] = [], local: bool = True, same_rank: typing.SupportsInt | typing.SupportsIndex = ...) -> tuple[tuple[list[int], list[str]], list[int]]:
        """
        Get the dofs associated to the given component restricted to the given nodes.
        
        Arguments:
            cmps (list[str]): components to extract.
            nodes (list[int]): list of nodes to filter.
            local (bool): if True use local dof index else use global index in HPC
            same_rank : - None: keep all nodes (default: None)
                        - True: keep the nodes which are owned by the current MPI-rank
                        - False: keep the nodes which are not owned by the current MPI-rank
        
        Returns:
            pair[list[int], list[str]]: list of nodes and list of components.
            list[int]: list of dofs.
        """
    def getGhostDOFs(self, local: bool = True, lastLayerOnly: bool = False) -> list[int]:
        """
        Returns the indexes of the ghost DOFs.
        
        Arguments:
            local (bool): local or global numbering
            lastLayerOnly (bool): last ghosts layer or all
        
        Returns:
            int: indexes of the ghost DOFs.
        """
    def getLocalToGlobalMapping(self) -> JeveuxVector:
        """
        Returns the mapping from the local to the global number of the DOFs.
        
        Returns:
            int: global number of the DOF.
        """
    def getNoGhostDOFs(self, local: bool = True) -> list[int]:
        """
        Returns the indexes of the DOFs owned locally (aka not ghost).
        
        Returns:
            int: indexes of the DOFs owned locally.
        """
    @typing.overload
    def getNodeAndComponentFromDOF(self, local: bool = True) -> list[tuple[int, str]]:
        """
        Return the list of node id and name of component for each dofs
        
        Arguments:
          local (bool) = True: if True use local node index else use global index in HPC
        Returns:
          list[tuple[int, str]] : node id and name of component for each dofs
        """
    @typing.overload
    def getNodeAndComponentFromDOF(self, dof: typing.SupportsInt | typing.SupportsIndex, local: bool = True) -> tuple[int, str]:
        """
        Return the node id and name of component for given DOF
        
        Arguments:
          dof (int): DOF index
          local (bool) = True: if True use local node index else use global index in HPC
        Returns:
          tuple[int, str] : node id and name of component
        """
    def getNumberOfDOFs(self, local: bool = False) -> int:
        """
        Returns the number of DOFs.
        
        Arguments:
            local (bool): local or parallel request
        
        Returns:
            int: number of DOFs.
        """
    def globalToLocalDOF(self, glob: typing.SupportsInt | typing.SupportsIndex) -> int:
        """
        Returns the local number of a global DOF.
        
        Arguments:
            glob (int): global DOF number
        
        Returns:
            int: local number of the DOF.
        """
class ParallelDOFNumbering(BaseDOFNumbering):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: ParallelEquationNumbering, arg2: Model) -> None:
        ...
    def getComponentFromDOF(self, dof: typing.SupportsInt | typing.SupportsIndex, local: bool = False) -> str:
        """
        Returns the component name associated to a dof index.
        
        - If the dof is associated to a physical DOF, the name of the component is returned.
        
        - If the dof is associated to a Lagrange multiplier DOF for a Dirichlet boundary
          condition, the name of the component which is constrained by the multiplier is
          returned, precedeed by 'LAGR:', e.g. 'LAGR:DX'.
        
        - If the dof is associated to a Lagrange multiplier DOF for a multipoint-constraint
          (MPC) implying several DOF, 'LAGR:MPC' is returned (since no component can be
          identified).
        
        Arguments:
            node (int): Index of the node.
            local (bool): dof in local or global numbering
        
        Returns:
            str: component names.
        """
    def getComponentFromNode(self, node: typing.SupportsInt | typing.SupportsIndex, local: bool = False) -> list[str]:
        """
        Returns the components name associated to a node index.
        
        Arguments:
            node (int): Index of the node.
            local (bool, optional): local or global numbering of nodes (default: false).
        
        Returns:
            str: component names.
        """
    def getComponents(self) -> list[str]:
        """
        Returns all the component names assigned in the numbering.
        
        Returns:
            str: component names.
        """
    def getDictOfLagrangeDOFs(self, local: bool = False) -> dict[int, list[int]]:
        """
        Returns the Rows Associated to the first and second Lagrange Multipliers Dof
        
        Arguments:
            local (bool, optional): local or global numbering of DOFs (default: false).
        
        Returns:
            [dict]: {1 : indexes of the first Lagrange multipliers dof,
                     2 : indexes of the second Lagrange multipliers dof }
        """
    def getGhostDOFs(self, local: bool = True) -> list[int]:
        """
        Returns the indexes of the ghost DOFs.
        
        Arguments:
            local (bool): local or global numbering
        
        Returns:
            int: indexes of the ghost DOFs.
        """
    def getLagrangeDOFs(self, local: bool = False) -> list[int]:
        """
        Returns the indexes of the Lagrange multipliers dof.
        
        Arguments:
            local (bool, optional): local or global numbering of DOFs (default: false).
        
        Returns:
            int: indexes of the Lagrange multipliers dof.
        """
    def getLocalToGlobalMapping(self) -> JeveuxVector:
        """
        Returns the mapping from the local to the global number of the DOFs.
        
        Returns:
            int: global number of the DOF.
        """
    def getNoGhostDOFs(self, local: bool = True) -> list[int]:
        """
        Returns the indexes of the DOFs owned locally (aka not ghost).
        
        Arguments:
            local (bool): local or global numbering
        
        Returns:
            int: indexes of the DOFs owned locally.
        """
    @typing.overload
    def getNodeAndComponentFromDOF(self, local: bool = True) -> list[tuple[int, str]]:
        """
        Return the list of node id and name of component for each dofs
        
        Arguments:
            local (bool) = True: if True use local node index else use global index in HPC
        Returns:
            list[tuple[int, str]] : node id and name of component for each dofs
        """
    @typing.overload
    def getNodeAndComponentFromDOF(self, dof: typing.SupportsInt | typing.SupportsIndex, local: bool = True) -> tuple[int, str]:
        """
        Return the node id and name of component for given DOF
        
        Arguments:
            dof (int): DOF index
            local (bool) = True: if True use local node index else use global index in HPC
        Returns:
            tuple[int, str] : node id and name of component
        """
    def getNodeFromDOF(self, dof: typing.SupportsInt | typing.SupportsIndex, local: bool = False) -> int:
        """
        Returns the node index associated to a dof index.
        
        Arguments:
            dof (int): Index of the dof.
            local (bool, optional): local or global numbering of DOFs (default: false).
        
        Returns:
            int: index of the dof.
        """
    def getNumberOfDOFs(self, local: bool = False) -> int:
        """
        Returns the number of DOFs.
        
        Arguments:
            local (bool): local or parallel request
        
        Returns:
            int: number of DOFs.
        """
    def getPhysicalDOFs(self, local: bool = False) -> list[int]:
        """
        Returns the indexes of the physical dof.
        
        Arguments:
            local (bool, optional): local or global numbering of DOFs (default: false).
        
        Returns:
            int: indexes of the physical dof.
        """
    def globalToLocalDOF(self, glob: typing.SupportsInt | typing.SupportsIndex) -> int:
        """
        Returns the local number of a global DOF.
        
        Arguments:
            glob (int): global DOF number
        
        Returns:
            int: local number of the DOF.
        """
    def isPhysicalDOF(self, dof: typing.SupportsInt | typing.SupportsIndex, local: bool = False) -> bool:
        """
        If the dof is associated to a physical DOF, return True
        
        If the dof is associated to a Lagrange multiplier DOF for a Dirichlet boundary
          condition, return False
        
        Arguments:
            dof (int): Index of the dof.
            local (bool, optional): local or global numbering of DOFs (default: false).
        
        Returns:
            int: index of the dof.
        """
    def localToGlobalDOF(self, loc: typing.SupportsInt | typing.SupportsIndex) -> int:
        """
        Returns the global number of a local DOF.
        
        Arguments:
            loc (int): local DOF number
        
        Returns:
            int: global number of the DOF.
        """
    def useLagrangeDOF(self) -> bool:
        """
        Lagrange multipliers are used for BC or MPC.
        
        Returns:
            bool: *True* if used, *False* otherwise.
        """
    def useSingleLagrangeDOF(self) -> bool:
        """
        Single Lagrange multipliers are used for BC or MPC.
        
        Returns:
            bool: *True* if used, *False* otherwise.
        """
class ParallelMechanicalLoadReal(DataStructure):
    @typing.overload
    def __init__(self, arg0: MechanicalLoadReal, arg1: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: MechanicalLoadReal, arg2: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: ParallelFiniteElementDescriptor, arg2: Model) -> None:
        ...
    def getFiniteElementDescriptor(self) -> FiniteElementDescriptor:
        ...
    def getModel(self) -> Model:
        ...
    def setRebuildParameters(self, syntax: SyntaxSaver, grpNo: collections.abc.Sequence[str], grpMa: collections.abc.Sequence[str]) -> None:
        """
        Set parameters to be able to rebuild object in case of balancing
        
        Arguments:
            syntax (SyntaxSaver): syntax used to build object
            grpNo (list of strings): list of node groups
            grpMa (list of strings): list of cell groups
        """
class ParallelMechanicalLoadFunction(DataStructure):
    @typing.overload
    def __init__(self, arg0: MechanicalLoadFunction, arg1: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: MechanicalLoadFunction, arg2: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: ParallelFiniteElementDescriptor, arg2: Model) -> None:
        ...
    def getFiniteElementDescriptor(self) -> FiniteElementDescriptor:
        ...
    def getModel(self) -> Model:
        ...
class ParallelThermalLoadReal(DataStructure):
    @typing.overload
    def __init__(self, arg0: ThermalLoadReal, arg1: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: ThermalLoadReal, arg2: Model) -> None:
        ...
    def getFiniteElementDescriptor(self) -> FiniteElementDescriptor:
        ...
    def getModel(self) -> Model:
        ...
    def setRebuildParameters(self, syntax: SyntaxSaver, grpNo: collections.abc.Sequence[str], grpMa: collections.abc.Sequence[str]) -> None:
        """
        Set parameters to be able to rebuild object in case of balancing
        
        Arguments:
            syntax (SyntaxSaver): syntax used to build object
            grpNo (list of strings): list of node groups
            grpMa (list of strings): list of cell groups
        """
class ParallelThermalLoadFunction(DataStructure):
    @typing.overload
    def __init__(self, arg0: ThermalLoadFunction, arg1: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: ThermalLoadFunction, arg2: Model) -> None:
        ...
    def getFiniteElementDescriptor(self) -> FiniteElementDescriptor:
        ...
    def getModel(self) -> Model:
        ...
class ParallelFiniteElementDescriptor(FiniteElementDescriptor):
    def __init__(self, arg0: str, arg1: str, arg2: BaseMesh) -> None:
        ...
    def getJointObjectName(self) -> str:
        ...
    def getJoints(self) -> JeveuxVector:
        """
        Return the vector of joints between the curent domain and the others subdomains.
        
        Returns:
            list: joints between subdomains.
        """
class ParallelContactFEDescriptor(FiniteElementDescriptor):
    def __init__(self, arg0: FiniteElementDescriptor, arg1: ConnectionMesh, arg2: Model, arg3: Model, arg4: collections.abc.Sequence[str], arg5: collections.abc.Sequence[str]) -> None:
        ...
    def getJointObjectName(self) -> str:
        ...
    def getJoints(self) -> JeveuxVector:
        """
        Return the vector of joints between the curent domain and the others subdomains.
        
        Returns:
            list: joints between subdomains.
        """
class ParallelContactNew(ContactNew):
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model, arg2: ParallelMesh) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model, arg1: ParallelMesh) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def build(self) -> bool:
        ...
    def getConnectionModel(self) -> Model:
        ...
    def getParallelFiniteElementDescriptor(self) -> ParallelContactFEDescriptor:
        """
        Return ParallelFiniteElementDescriptor
        """
    def isParallel(self) -> bool:
        """
        bool: true if parallel contact.
        """
class ParallelFrictionNew(ParallelContactNew):
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model, arg2: ParallelMesh) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model, arg1: ParallelMesh) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
class ParallelContactPairing(ContactPairing):
    @typing.overload
    def __init__(self, arg0: str, arg1: ParallelContactNew) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: ParallelContactNew) -> None:
        ...
    def buildFiniteElementDescriptor(self) -> None:
        ...
    def getParallelFiniteElementDescriptor(self) -> ParallelContactFEDescriptor:
        """
        Return ParallelFiniteElementDescriptor
        """
class ConnectionMesh(BaseMesh):
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self, arg0: ParallelMesh, arg1: collections.abc.Sequence[str], arg2: collections.abc.Sequence[str]) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: ParallelMesh, arg2: collections.abc.Sequence[str], arg3: collections.abc.Sequence[str]) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: tuple) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def getCells(self, group_name: str = '') -> list[int]:
        """
        Return the list of the indexes of the cells that belong to a group of cells.
        
        Arguments:
            group_name (str): Name of the local group.
        
        Returns:
            list[int]: Indexes of the cells of the local group.
        """
    def getCellsLocalNumbering(self) -> JeveuxVector:
        """
        Return a list ConnectionMesh nodes local numbering in ParallelMesh
        
        Returns:
            list[int]: node local numbering list
        """
    def getCellsOwner(self) -> JeveuxVector:
        """
        Return a list with owner processor number for each cells
        
        Returns:
            list[int]: list with owner processor number for each cells
        """
    def getGroupsOfCells(self, local: bool = False) -> list[str]:
        """
        Return the list of the existing groups of cells.
        
        Returns:
            list[str]: List of groups names (stripped).
        """
    def getGroupsOfNodes(self, local: bool = False) -> list[str]:
        """
        Return the list of the existing groups of nodes.
        
        Returns:
            list[str]: List of groups names (stripped).
        """
    def getNodes(self, group_name: collections.abc.Sequence[str] = [], localNumbering: bool = False, same_rank: typing.SupportsInt | typing.SupportsIndex = ...) -> list[int]:
        """
        Return the list of the indexes of the nodes that belong to groups of nodes.
        * For internal use only *
        
        Arguments:
            group_name (list[str]): Name of groups (default: "").
            localNumbering (bool): not used (for compatibilty with ParallelMesh)
            same_rank (bool): not used (for compatibilty with ParallelMesh)
        
        Returns:
            list[int]: Indexes of the nodes of groups.
        """
    def getNodesGlobalNumbering(self) -> JeveuxVector:
        """
        Return a tuple of the nodes of the mesh with a global numbering
        
        Returns:
            tuple[int]: list of nodes with global numbering
        """
    def getNodesLocalNumbering(self) -> JeveuxVector:
        """
        Return a tuple of the nodes of the mesh with a local numbering.
        The local numbering is the one coming from the owner of the node,
        hence some nodes can have the same local numbering
        
        Returns:
            tuple[int]: list of nodes with local numbering
        """
    def getNodesOwner(self) -> JeveuxVector:
        """
        Return a list with owner processor number for each nodes
        
        Returns:
            list[int]: list with owner processor number for each nodes
        """
    def getParallelMesh(self) -> ParallelMesh:
        """
        Return a pointer to the ParallelMesh used to built it.
        
        Returns:
            ParallelMeshPtr: pointer to the ParallelMesh
        """
    def hasGroupOfCells(self, name: str, local: bool = False) -> bool:
        """
        Allows to know if the given group of cells is present in the mesh
        
        Arguments:
            name (str): name of the group of cell
        
        Returns:
            bool: True if the group is present
        """
    def hasGroupOfNodes(self, name: str, local: bool = False) -> bool:
        """
        Allows to know if the given group of nodes is present in the mesh
        
        Arguments:
            name (str): name of the group of nodes
        
        Returns:
            bool: True if the group is present
        """
    def isConnection(self) -> bool:
        """
        Function to know if a mesh is a ConnectionMesh
        """
class ResultNaming:
    @staticmethod
    def getCurrentName() -> str:
        """
        Returns the current object name (i.e. last created).
        
        Returns:
            str: Last object name used.
        """
    @staticmethod
    def initCounter(initValue: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Initialize automatic objects naming (*internally used for pickling*).
        """
    @staticmethod
    def syncCounter() -> None:
        """
        Synchronize automatic objects naming between MPI processes (*use with care*).
        """
class ListOfFloats(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def getValues(self) -> list[float]:
        ...
    def setVectorValues(self, arg0: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        ...
    @property
    def size(self) -> int:
        ...
class ListOfIntegers(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def getValues(self) -> list[int]:
        ...
    def setVectorValues(self, arg0: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> None:
        ...
    @property
    def size(self) -> int:
        ...
class EmpiricalModeResult(Result):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class EvolutionParameter:
    def __getstate__(self) -> tuple[TransientResult, str, str, str, Function, Formula]:
        ...
    def __init__(self, result: TransientResult, fieldName: str) -> None:
        """
                    Constructor of object
        
                    Arguments:
                        result (TransientResult): transient result to define external state variable
                        fieldName (str): field in transient result to define external state variable
        """
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def getFieldName(self) -> str:
        ...
    def getLeftExtension(self) -> str:
        ...
    def getRightExtension(self) -> str:
        ...
    def getTimeFormula(self) -> Formula:
        ...
    def getTimeFunction(self) -> Function:
        ...
    def getTransientResult(self) -> TransientResult:
        ...
    def setLeftExtension(self, typeExtension: str) -> None:
        """
                    Set type of the extension to the left of the function to shift the results
        
                    Arguments:
                        typeExtension (str): type of extension ('CONSTANT', 'EXCLU', 'LINEAIRE')
        """
    def setRightExtension(self, typeExtension: str) -> None:
        """
                    Set type of the extension to the right of the function to shift the results
        
                    Arguments:
                        typeExtension (str): type of extension ('CONSTANT', 'EXCLU', 'LINEAIRE')
        """
    @typing.overload
    def setTimeFunction(self, formula: Formula) -> None:
        """
                    Set function to shift results
        
                    Arguments:
                        formula (Formula): formula
        """
    @typing.overload
    def setTimeFunction(self, function: Function) -> None:
        """
                    Set function to shift results
        
                    Arguments:
                        function (Function): function
        """
class ExternalStateVariable:
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: BaseMesh) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: BaseMesh, arg2: str) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: externVarEnumInt, arg1: BaseMesh) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: externVarEnumInt, arg1: BaseMesh, arg2: str) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def getEvolutionParameter(self) -> EvolutionParameter:
        ...
    def getField(self) -> DataField:
        """
                    Get the field of values
        """
    def getReferenceValue(self) -> float:
        ...
    def getTransientResult(self) -> TransientResult:
        """
                    Get the transient result
        """
    def getType(self) -> externVarEnumInt:
        ...
    def isSetRefe(self) -> bool:
        ...
    def setEvolutionParameter(self, evolutionParameter: EvolutionParameter) -> None:
        """
                    Define evolution parameters for values of external state variable
        
                    Arguments:
                        evolutionParameter (EvolutionParameter): object EvolutionParameter to define
        """
    def setField(self, field: DataField) -> None:
        """
                    Define constant value in time for external state variable
        
                    Arguments:
                        field (field): field to define value
        """
    def setReferenceValue(self, value: typing.SupportsFloat | typing.SupportsIndex) -> None:
        """
                    Set reference value for external state variable
        
                    Arguments:
                        value (float): reference value
        """
class ExternalVariableTraits:
    def getExternVarTypeStr(self: externVarEnumInt) -> str:
        ...
class externVarEnumInt:
    """
    Enumeration for external variable.
        
    """
    ConcreteDrying: typing.ClassVar[externVarEnumInt]
    ConcreteHydration: typing.ClassVar[externVarEnumInt]
    Corrosion: typing.ClassVar[externVarEnumInt]
    Geometry: typing.ClassVar[externVarEnumInt]
    Irradiation: typing.ClassVar[externVarEnumInt]
    IrreversibleStrain: typing.ClassVar[externVarEnumInt]
    Neutral1: typing.ClassVar[externVarEnumInt]
    Neutral2: typing.ClassVar[externVarEnumInt]
    Neutral3: typing.ClassVar[externVarEnumInt]
    NumberOfExternVarTypes: typing.ClassVar[externVarEnumInt]
    SteelPhases: typing.ClassVar[externVarEnumInt]
    SteelTemperPhases: typing.ClassVar[externVarEnumInt]
    Temperature: typing.ClassVar[externVarEnumInt]
    TotalFluidPressure: typing.ClassVar[externVarEnumInt]
    Unknown: typing.ClassVar[externVarEnumInt]
    VolumetricStrain: typing.ClassVar[externVarEnumInt]
    ZircaloyPhases: typing.ClassVar[externVarEnumInt]
    __members__: typing.ClassVar[dict[str, externVarEnumInt]]
    @typing.overload
    def __eq__(self, other: externVarEnumInt) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: externVarEnumInt) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class ExternalStateVariablesResult(TransientResult):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
class BehaviourProperty(DataStructure):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model, arg1: MaterialField) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: Model, arg2: MaterialField) -> None:
        ...
    def getBehaviourField(self) -> ConstantFieldOnCellsChar16:
        """
        Return a pointer to the field for behaviour.
        
        Returns:
            ConstantFieldOnCellsChar16Ptr: behaviour.
        """
    def getConvergenceCriteria(self) -> ConstantFieldOnCellsReal:
        """
        Return a pointer to the field for convergence criteria.
        
        Returns:
            ConstantFieldOnCellsRealPtr: convergence criteria.
        """
    def getMaterialField(self) -> MaterialField:
        """
        Return a pointer to the material field.
        
        Returns:
            MaterialFieldPtr: material field setted.
        """
    def getModel(self) -> Model:
        """
        Return a pointer to the model.
        
        Returns:
            ModelPtr: model setted.
        """
    def getMultipleBehaviourField(self) -> ConstantFieldOnCellsChar16:
        """
        Return a pointer to the field for multiple behaviour like cristals.
        
        Returns:
            ConstantFieldOnCellsChar16Ptr: multiple behaviour.
        """
    def hasAnnealing(self) -> bool:
        """
        Returns a flag if annealing post-processing is enabled
        
        Returns:
            bool: *True* if annealing is enabled, *False* otherwise.
        """
    def hasBehaviour(self, behaviour: str) -> bool:
        """
        Return True if the given behaviour name is present.
        
        Arguments:
            behaviour (str): behaviour name
        
        Returns:
            bool: *True* if present, *False* otherwise.
        """
    def variNameToCmp(self, cells: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], variNames: collections.abc.Sequence[str]) -> list[str]:
        """
        Return the components ("V1", "V1", "V3", etc.) corresponding to variNames for a given set of cells
        
        Arguments:
            cells (list[int]): the cells
            variNames (list[string]): the variNames
        
        Returns:
            list[string]: return the components
        """
class CodedMaterial:
    @typing.overload
    def __init__(self, arg0: MaterialField, arg1: Model) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str, arg1: MaterialField, arg2: Model) -> None:
        ...
    def allocate(self, force: bool = False) -> bool:
        ...
    def constant(self) -> bool:
        ...
    def getCodedMaterialField(self) -> ConstantFieldOnCellsLong:
        ...
class PhysicalSolutionRestitutor:
    @typing.overload
    def __init__(self, resgen: TransientGeneralizedResult) -> None:
        """
        PhysicalSolutionRestitutor(resgen)
        
        Create a PhysicalSolutionRestitutor associated with a transient generalized result.
        
        Arguments:
            resgen (TransientGeneralizedResult):
                Pointer to the transient generalized result from which physical fields
                will be reconstructed.
        
        Returns:
            PhysicalSolutionRestitutor:
                A restitution object initialized with the given transient result.
        """
    @typing.overload
    def __init__(self, resgen: TransientGeneralizedResult, nbatch: typing.SupportsInt | typing.SupportsIndex, ar: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        PhysicalSolutionRestitutor(resgen, nbatch, ar)
        
        Create a PhysicalSolutionRestitutor with control over batching and activation parameters.
        
        Arguments:
            resgen (TransientGeneralizedResult):
                Transient generalized result object containing modal information.
            nbatch (int):
                Number of batches used during restitution computations.
            ar (int):
                Additional parameter for enveloppe computations.
        
        Returns:
            PhysicalSolutionRestitutor:
                Configured restitution object for field reconstruction.
        """
    def computeMaxForFieldsOnCells(self) -> dict[str, FieldOnCellsReal]:
        """
        computeMaxForFieldsOnCells() -> dict[str, FieldOnCellsReal]
        
        Compute the time-maximum of all modal fields defined on cells.
        
        Similar to `computeMaxForFieldsOnNodes`, but applied to cell-based fields.
        Each entry in the returned dictionary corresponds to a field name and its
        cell field containing maximum values over the transient duration.
        
        Returns:
            dict[str, FieldOnCellsReal]:
                Mapping between field names and their corresponding 
                cell fields containing the maximum values over time.
        """
    def computeMaxForFieldsOnNodes(self) -> dict[str, FieldOnNodesReal]:
        """
        computeMaxForFieldsOnNodes() -> dict[str, FieldOnNodesReal]
        
        Compute the time-maximum of all modal fields defined on nodes.
        
        This function processes all nodal fields associated with the transient result
        and returns the maximum (component-wise or field-wise) observed over time
        for each field.
        
        Returns:
            dict[str, FieldOnNodesReal]:
                Mapping between field names and their corresponding 
                nodal fields containing the maximum values over time.
        """
    def get_acceleration_coeffs(self) -> list[float]:
        """
        get_acceleration_coeffs() -> list[float]
        
        Return the generalized acceleration coefficients.
        
        These coefficients represent the modal acceleration amplitudes
        used to reconstruct physical acceleration fields.
        
        Returns:
            list[float]:
                Reference to the vector of acceleration coefficients (no copy).
        """
    def get_displacement_coeffs(self) -> list[float]:
        """
        get_displacement_coeffs() -> list[float]
        
        Return the generalized displacement coefficients.
        
        These coefficients represent the modal displacement amplitudes
        used during physical restitution.
        
        Returns:
            list[float]:
                Reference to the vector of displacement coefficients (no copy).
        """
    def get_velocity_coeffs(self) -> list[float]:
        """
        get_velocity_coeffs() -> list[float]
        
        Return the generalized velocity coefficients.
        
        These coefficients represent the modal velocity amplitudes
        used to reconstruct physical velocity fields.
        
        Returns:
            list[float]:
                Reference to the vector of velocity coefficients (no copy).
        """
class PostProcessing:
    def __init__(self, arg0: PhysicalProblem) -> None:
        ...
    def computeAnnealing(self, internVar: FieldOnCellsReal, time_prev: typing.SupportsFloat | typing.SupportsIndex, time_curr: typing.SupportsFloat | typing.SupportsIndex, externVarPrev: FieldOnCellsReal, externVarCurr: FieldOnCellsReal) -> FieldOnCellsReal:
        """
                    Modification of internal state variables for annealing
        
                    Arguments:
                        internVar (FieldOnNodesReal): internal state variables before annealing
                        time_prev (float): time at begin of the step
                        time_curr (float): time at end of the step
                        externVarPrev (FieldOnCellsReal): external state variables at previous time
                        externVarCurr (FieldOnCellsReal): external state variables at current time
        
                    Returns:
                        FieldOnCellReals: internal state variables after annealing
        """
    def computeHydration(self, temp_prev: FieldOnNodesReal, temp_curr: FieldOnNodesReal, time_prev: typing.SupportsFloat | typing.SupportsIndex, time_curr: typing.SupportsFloat | typing.SupportsIndex, hydr_prev: FieldOnCellsReal) -> FieldOnCellsReal:
        """
                    Compute hydration at quadrature points (HYDR_ELGA)
        
                    Arguments:
                        temp_prev (FieldOnNodesReal): temperature field at begin of current time step
                        temp_curr (FieldOnNodesReal): temperature field at end of current time step
                        time_prev (float): time at begin of the step
                        time_curr (float): time at end of the step
                        hydr_prev (FieldOnCellReals): hydration field at begin of current time step
        
                    Returns:
                        FieldOnCellReals: hydration field at end of current time step
        """
    def computeMaxResultantForPipe(self, result: Result, field_name: str) -> FieldOnCellsReal:
        """
                    Computes the maximum of the EFGE_ELNO or EGRU_ELNO field in absolute value,
                    based on the maximal values of the equivalent moment at each element.
        
                    Arguments:
                     result (Result) : ResultPtr
                        The result object containing the fields
                     field_name (str) : It should be 'EFGE_ELNO' or 'EGRU_ELNO'
        
                    Returns:
                     FieldOnCellReals: The maximal value of the field 
        """
    def computeStress(self, displ: FieldOnNodesReal, time: typing.SupportsFloat | typing.SupportsIndex = 0.0, externVar: FieldOnCellsReal = None, strx_elga: FieldOnCellsReal = None) -> FieldOnCellsReal:
        """
                    Compute stress SIEF_ELGA
        
                    Arguments:
                        displ (FieldOnNodesReal): displacement
                        time (float): time
                        externVar (FieldOnCellsReal): external state variables
                        strx_elga (FieldOnCellsReal): STRX_ELGA field
        
                    Returns:
                        FieldOnCellReals: stress SIEF_ELGA field
        """
    def computeStructuralStress(self, displ: FieldOnNodesReal, time: typing.SupportsFloat | typing.SupportsIndex = 0.0, externVar: FieldOnCellsReal = None) -> FieldOnCellsReal:
        """
                    Compute stress STRX_ELGA
        
                    Arguments:
                        displ (FieldOnNodesReal): displacement
                        time (float): time
                        externVar (FieldOnCellsReal): external state variables
        
                    Returns:
                        FieldOnCellReals: stress STRX_ELGA field
        """
class HHO:
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self, arg0: PhysicalProblem) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: Model) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def evaluateAtQuadraturePoints(self, hho_field: FieldOnNodesReal) -> FieldOnCellsReal:
        """
              Evaluate HHO-field at quadrature points
        
              Arguments:
                    hho_field (FieldOnNodesReal): hho field like displacement or thermic
        
              Returns:
                    FieldOnCellsReal: HHO field evaluated at quadrature points (ELGA)
        """
    def getModel(self) -> Model:
        """
              Get Model.
        
              Returns:
                    Model: model used for HHO.
        """
    @typing.overload
    def projectOnHHOCellSpace(self, field_elga: FieldOnCellsReal) -> FieldOnNodesReal:
        """
              Project field defined at the quadrature poitns to HHO-cell_space
              Cell space is the restriction of HHO-space to cells only
              Face values are setted to zero
        
              Arguments:
                    field_elga (FieldOnNodesReal): values of the field at the quadrature poitns
        
              Returns:
                    FieldOnNodesReal: HHO field
        """
    @typing.overload
    def projectOnHHOCellSpace(self, func: GenericFunction, time: typing.SupportsFloat | typing.SupportsIndex = 0.0) -> FieldOnNodesReal:
        """
              Project real function to HHO Cell-space
              Cell space is the restriction of HHO-space to cells only
              Face values are setted to zero
        
              Arguments:
                    func (Function): real function to project
                    time (float): time value to evaluate function (default=0.0)
        
              Returns:
                    FieldOnNodesReal: HHO field
        """
    @typing.overload
    def projectOnHHOCellSpace(self, func: collections.abc.Sequence[GenericFunction], time: typing.SupportsFloat | typing.SupportsIndex = 0.0) -> FieldOnNodesReal:
        """
              Project real function to HHO Cell-space
              Cell space is the restriction of HHO-space to cells only
              Face values are setted to zero
        
              Arguments:
                    func (Function): real function to project
                    time (float): time value to evaluate function (default=0.0)
        
              Returns:
                    FieldOnNodesReal: HHO field
        """
    @typing.overload
    def projectOnHHOCellSpace(self, value: typing.SupportsFloat | typing.SupportsIndex) -> FieldOnNodesReal:
        """
              Project real value to HHO Cell-space
              Cell space is the restriction of HHO-space to cells only
              Face values are setted to zero
        
              Arguments:
                    value (float): value to project
        
              Returns:
                    FieldOnNodesReal: HHO field
        """
    @typing.overload
    def projectOnHHOCellSpace(self, value: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> FieldOnNodesReal:
        """
              Project real value to HHO Cell-space
              Cell space is the restriction of HHO-space to cells only
              Face values are setted to zero
        
              Arguments:
                    value (float): value to project
        
              Returns:
                    FieldOnNodesReal: HHO field
        """
    @typing.overload
    def projectOnHHOSpace(self, H1_field: FieldOnNodesReal) -> FieldOnNodesReal:
        """
              Project field from Lagrange-space to HHO-space
        
              Arguments:
                    H1_field (FieldOnNodesReal): Lagrange field
        
              Returns:
                    FieldOnNodesReal: HHO field
        """
    @typing.overload
    def projectOnHHOSpace(self, func: GenericFunction, time: typing.SupportsFloat | typing.SupportsIndex = 0.0) -> FieldOnNodesReal:
        """
              Project real function to HHO-space
        
              Arguments:
                    func (Function): real function to project
                    time (float): time value to evaluate function (default=0.0)
        
              Returns:
                    FieldOnNodesReal: HHO field
        """
    @typing.overload
    def projectOnHHOSpace(self, func: collections.abc.Sequence[GenericFunction], time: typing.SupportsFloat | typing.SupportsIndex = 0.0) -> FieldOnNodesReal:
        """
              Project real function to HHO-space
        
              Arguments:
                    func (Function): real function to project
                    time (float): time value to evaluate function (default=0.0)
        
              Returns:
                    FieldOnNodesReal: HHO field
        """
    @typing.overload
    def projectOnHHOSpace(self, value: typing.SupportsFloat | typing.SupportsIndex) -> FieldOnNodesReal:
        """
              Project real value to HHO-space
        
              Arguments:
                    value (float): value to project
        
              Returns:
                    FieldOnNodesReal: HHO field
        """
    @typing.overload
    def projectOnHHOSpace(self, value: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> FieldOnNodesReal:
        """
              Project real value to HHO-space
        
              Arguments:
                    value (float): value to project
        
              Returns:
                    FieldOnNodesReal: HHO field
        """
    def projectOnLagrangeSpace(self, hho_field: FieldOnNodesReal, groupOfCells: collections.abc.Sequence[str] = [], average: bool = True) -> FieldOnNodesReal | FieldOnCellsReal:
        """
              Project field from HHO-space to Lagrange-space
        
              Arguments:
                    hho_field (FieldOnNodesReal): hho field like displacement or thermic
                    groupOfCells (list[str]): groups where to compute
                    average (bool): average or not the field at nodes.
        
              Returns:
                    FieldOnNodesReal: HHO field project on Lagrange space
        """
    def static_condensation(self, matr_elem: ElementaryMatrixDisplacementReal, vect_elem: ElementaryVectorDisplacementReal) -> tuple[tuple[AssemblyMatrixDisplacementReal, FieldOnNodesReal], tuple[AssemblyMatrixDisplacementReal, FieldOnNodesReal]]:
        """
              Performs static condensation.
        
              Arguments:
                    matr_elem (ElementaryMatrixDisplacementReal): elementary (symetric) matrix.
                    vect_elem (ElementaryVectorDisplacementReal): elementary vector.
        
              Returns:
                    [
                    [AssemblyMatrixDisplacementReal, FieldOnNodesReal],
                    [AssemblyMatrixDisplacementReal, FieldOnNodesReal]
                    ]: return two pairs of a matrix and a rhs. First pair is the condensated system
                    to solve. Second pair is used for static decondensation.
        """
    def static_decondensation(self, mD: AssemblyMatrixDisplacementReal, lD: FieldOnNodesReal, uF: FieldOnNodesReal) -> FieldOnNodesReal:
        """
              Performs static decondensation. Update cell DoFs.
        
              Arguments:
                    mD (AssemblyMatrixDisplacementReal): matrix of decondensation.
                    lD (FieldOnNodesReal): rhs of decondensation.
                    uF (FieldOnNodesReal): solution computed after condensation.
        
              Returns:
                    FieldOnNodesReal: solution after decondensation.
        """
class CommGraph:
    def __init__(self) -> None:
        ...
    def __pickling_disabled__(self) -> int:
        ...
    def addCommunication(self, rank: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Add a communication with a process
        
        Arguments:
            rank: rank of opposite process
        """
    def getMatchings(self) -> list[tuple[int, int]]:
        """
        Get matchings of communication graph
        
        Returns:
            list[int]: list of process to communicate with
        """
    def synchronizeOverProcesses(self) -> None:
        """
        Synchronise graph over processes
        """
class ObjectBalancer:
    def __init__(self) -> None:
        ...
    def __pickling_disabled__(self) -> int:
        ...
    def addElementarySend(self, rank: typing.SupportsInt | typing.SupportsIndex, elemList: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> None:
        """
        Add an elementary send (part of a vector to send to given process)
        
        Arguments:
            rank: rank of process
            elemList: list of elements to send to the process
        """
    def balanceMedVectorOverProcessesWithRenumbering(self, vector: ...) -> ...:
        """
        Balance a med vector of reals over processes
        
        Arguments:
            vector: list of reals to balance
        
        Returns:
            MedVector[real]: balanced med vector
        """
    @typing.overload
    def balanceVectorOverProcesses(self, vector: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> list[float]:
        """
        Balance a vector of reals over processes
        
        Arguments:
            vector: list of reals to balance
        
        Returns:
            list[real]: balanced vector
        """
    @typing.overload
    def balanceVectorOverProcesses(self, vector: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> list[int]:
        """
        Balance a vector of integers over processes
        
        Arguments:
            vector: list of integers to balance
        
        Returns:
            list[int]: balanced vector
        """
    def endElementarySendDefinition(self) -> None:
        """
        End the definition of sends
        """
    def getRenumbering(self) -> list[int]:
        """
        Get element renumbering (if necessary)
        """
    def prepareCommunications(self) -> None:
        """
        Prepare the communications between processes
        """
    def setElementsToKeep(self, elemList: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> None:
        """
        Add a list of elements to keep on local process
        
        Arguments:
            elemList: list of elements to keep
        """
class MeshBalancer:
    def __init__(self) -> None:
        ...
    def __pickling_disabled__(self) -> int:
        ...
    def applyBalancingStrategy(self, vector: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], out_mesh: ParallelMesh = None, ghost_layer: typing.SupportsInt | typing.SupportsIndex = 1) -> ParallelMesh:
        """
        Apply balancing strategy to given mesh. User must give nodes that local process
        will own (without ghost nodes).
        This function returns a ParallelMesh with joints, ghosts and so on.
        
        Arguments:
            vector: list of nodes to get on local process
            outMesh: out mesh (optional)
            ghost_layer: ghost layer size (optional)
        
        Returns:
            mesh: ParallelMesh
        """
    def buildFromBaseMesh(self, mesh: BaseMesh) -> None:
        """
        Build balancer on an IncompleteMesh or a Mesh
        
        Arguments:
            mesh: mesh to balance
        """
    def getCellObjectBalancer(self) -> ObjectBalancer:
        """
        Get on cells object balancer
        
        Returns:
            balancer: object balancer
        """
    def getNodeObjectBalancer(self) -> ObjectBalancer:
        """
        Get on nodes object balancer
        
        Returns:
            balancer: object balancer
        """
class IncompleteMesh(Mesh):
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    def _addFamily(self, arg0: typing.SupportsInt | typing.SupportsIndex, arg1: collections.abc.Sequence[str]) -> None:
        ...
    def _setCellFamily(self, arg0: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> None:
        ...
    def _setCellRange(self, arg0: collections.abc.Sequence[collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]]) -> None:
        ...
    def _setLocalToGlobalNodeIds(self, arg0: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> None:
        ...
    def _setNodeFamily(self, arg0: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> None:
        ...
    def _setNodeRange(self, arg0: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> None:
        ...
    def debugCheckFromBaseMesh(self, arg0: BaseMesh) -> bool:
        ...
    def getNodesFromGroup(self, grpName: str) -> list[int]:
        """
        Get node ids (local numbering) of nodes in a group
        
        Arguments:
            grpName (str) : node group name
        
        Returns:
             list: list of ids in local numbering
        """
class PtScotchPartitioner:
    def __init__(self) -> None:
        ...
    def __pickling_disabled__(self) -> int:
        ...
    @typing.overload
    def buildGraph(self, vertices: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], edges: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], weights: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex] = []) -> int:
        """
          Build the PtScotch graph from 2 integer vectors (PtScotch format)
        
          Arguments:
              vertices (list[int]): Gives the position of starts of each vertex connections in edgeloctab
              edges (list[int]): Describes vertex connections (at which vertices each vertex is connected)
              weights (list[int], optional): Vertex weights
        """
    @typing.overload
    def buildGraph(self, meshConnectionGraph: MeshConnectionGraph, nodesToGather: collections.abc.Sequence[collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]] = []) -> int:
        """
        Build the PtScotch graph from a MeshConnectionGraph
        
        Arguments:
            meshConnectionGraph: MeshConnectionGraph
            nodesToGather: list of list of nodes to be gather on same MPI processor
        """
    def checkGraph(self) -> int:
        """
        Ask PtScotch to check the graph
        """
    def partitionGraph(self, deterministic: bool = False) -> list[int]:
        """
        Call PtScotch partitioning
        
        Arguments:
            deterministic (bool=false) : argument to force PtScotch to have a deterministic behaviour
        
        Returns:
            list[int]: Owner for each nodes
        """
    def writeGraph(self, path: str) -> None:
        """
        Ask PtScotch to write the graph
        
        Arguments:
            path: path to output file
        """
class ParMetisPartitioner:
    def __init__(self) -> None:
        ...
    def __pickling_disabled__(self) -> int:
        ...
    def buildGraph(self, meshConnectionGraph: MeshConnectionGraph) -> int:
        """
        Build the ParMetis graph from a MeshConnectionGraph
        
        Arguments:
            meshConnectionGraph: MeshConnectionGraph
        """
    def partitionGraph(self) -> list[int]:
        """
        Call ParMetis partitioning
        
        Returns:
            list[int]: Owner for each nodes
        """
class MeshConnectionGraph:
    def __init__(self) -> None:
        ...
    def __pickling_disabled__(self) -> int:
        ...
    def buildFromIncompleteMesh(self, mesh: IncompleteMesh) -> None:
        """
        Create the graph corresponding to given IncompleteMesh to be used by PtScotchPartitioner
        
        Arguments:
            mesh: IncompleteMesh.
        """
    def buildFromIncompleteMeshWithVertexWeights(self, mesh: IncompleteMesh, weights: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> None:
        """
        Create the graph corresponding to given IncompleteMesh to be used by PtScotchPartitioner
        
        Arguments:
            mesh: IncompleteMesh.
            weights: vertex weights.
        """
    def debugCheck(self) -> bool:
        """
        Check graph
        """
class MedFileAccessType:
    """
    Enumeration med access type.
        
    """
    MedCreate: typing.ClassVar[MedFileAccessType]
    MedReadOnly: typing.ClassVar[MedFileAccessType]
    MedReadWrite: typing.ClassVar[MedFileAccessType]
    __members__: typing.ClassVar[dict[str, MedFileAccessType]]
    @typing.overload
    def __eq__(self, other: MedFileAccessType) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.SupportsInt | typing.SupportsIndex) -> bool:
        ...
    @typing.overload
    def __eq__(self, other: typing.Any) -> bool:
        ...
    def __getstate__(self) -> int:
        ...
    def __hash__(self) -> int:
        ...
    def __index__(self) -> int:
        ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __int__(self) -> int:
        ...
    @typing.overload
    def __ne__(self, other: MedFileAccessType) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.SupportsInt | typing.SupportsIndex) -> bool:
        ...
    @typing.overload
    def __ne__(self, other: typing.Any) -> bool:
        ...
    def __repr__(self) -> str:
        ...
    def __setstate__(self, state: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __str__(self) -> str:
        ...
    @property
    def name(self) -> str:
        ...
    @property
    def value(self) -> int:
        ...
class MedFileReader:
    def __init__(self) -> None:
        ...
    def __pickling_disabled__(self) -> int:
        ...
    def close(self) -> int:
        """
        Close med file
        """
    def createMesh(self, name: str, dim: typing.SupportsInt | typing.SupportsIndex, desc: str) -> MedMesh:
        """
        Create new mesh in file
        
        Arguments:
            name (str): mesh name (length: 64)
            dim (int): mesh dimension
            desc (str): mesh description (length: 200)
        
        Returns:
            MedMesh: return new med mesh object
        """
    @typing.overload
    def getField(self, name: str) -> MedField:
        """
        Get field from name
        
        Arguments:
            name (str): field name
        
        Returns:
            MedField: med field of name name
        """
    @typing.overload
    def getField(self, iterator: typing.SupportsInt | typing.SupportsIndex) -> MedField:
        """
        Get field from iterator
        
        Arguments:
            iterator (int): field iterator
        
        Returns:
            MedField: med field
        """
    def getFieldNames(self) -> list[str]:
        """
        Get all field names
        
        Returns:
            list: list of field names
        """
    def getFieldNumber(self) -> int:
        """
        Get field number in field
        
        Returns:
            int: field number
        """
    def getMesh(self, iterator: typing.SupportsInt | typing.SupportsIndex) -> MedMesh:
        """
        Get mesh from iterator
        
        Arguments:
            iterator (int): iterator on mesh
        
        Returns:
            MedMesh: med mesh
        """
    def getMeshNumber(self) -> int:
        """
        Get mesh number
        
        Returns:
            int: mesh number
        """
    def getProfileNumber(self) -> int:
        """
        Get profile number
        
        Returns:
            int: profile number
        """
    def open(self, path: os.PathLike | str | bytes, accessType: MedFileAccessType, version: typing.Annotated[collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], "FixedSize(3)"] = [0, 0, 0]) -> int:
        """
        Open med file
        
        Arguments:
            path (Path|str): path to med file
            accessType (MedFileAccessType): med access type
            version (list): list of size 3 ([major, minor, release])
        
        Returns:
            int: return code (0 if open is ok)
        """
    def openParallel(self, path: os.PathLike | str | bytes, accessType: MedFileAccessType) -> int:
        """
        Open med file in parallel
        
        Arguments:
            path (Path|str): path to med file
            accessType (MedFileAccessType): med access type
        
        Returns:
            int: return code (0 if open is ok)
        """
class MedField:
    def __pickling_disabled__(self) -> int:
        ...
    def getAllSupportEntitiesAtSequence(self, numdt: typing.SupportsInt | typing.SupportsIndex, numit: typing.SupportsInt | typing.SupportsIndex) -> list[int]:
        """
        Get list of all entity type and geometric type in calculation sequence
        
        Arguments:
            numdt (int): time step id
            numit (int): iteration id
        
        Returns:
            list: list of pair of entity type and geometry type
        """
    def getComponentName(self) -> list[str]:
        """
        Get field component name 
        """
    def getComponentNumber(self) -> int:
        """
        Get field component number 
        """
    def getName(self) -> str:
        """
        Get field name 
        """
    def getProfileNumberAtSequenceOnEntity(self, arg0: typing.SupportsInt | typing.SupportsIndex, arg1: typing.SupportsInt | typing.SupportsIndex, arg2: typing.SupportsInt | typing.SupportsIndex, arg3: typing.SupportsInt | typing.SupportsIndex) -> int:
        """
        Get profile number in calculation sequence for a given entity and geometric type 
        """
    def getSequence(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> list[int]:
        """
        Get time step id and iteration id for a given sequence id
        
        Returns:
            list: time step id and iteration id
        """
    def getSequenceNumber(self) -> int:
        """
        Get calculation sequence number 
        """
    def getTime(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> float:
        """
        Get time for a given sequence id
        
        Returns:
            float: time 
        """
    def getValuesAtSequenceOnCellTypesList(self, numdt: typing.SupportsInt | typing.SupportsIndex, numit: typing.SupportsInt | typing.SupportsIndex, geomtyp: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> ...:
        """
        Get cell field values at calculation sequence from geometric type list
        
        Arguments:
            numdt (int): time step id
            numit (int): iteration id
            geomtyp (list): list of geomtric types
        
        Returns:
            list: values on cells (same sort as list of geomtric types)
        """
    def getValuesAtSequenceOnEntityAndProfile(self, numdt: typing.SupportsInt | typing.SupportsIndex, numit: typing.SupportsInt | typing.SupportsIndex, entity: typing.SupportsInt | typing.SupportsIndex, geometry: typing.SupportsInt | typing.SupportsIndex, iterator: typing.SupportsInt | typing.SupportsIndex) -> list[float]:
        """
        Get field values
        
        Arguments:
            numdt (int): time step id
            numit (int): iteration id
            entity (int): entity type
            geometry (int): geometric type
            iterator (int): iterator on profile
        
        Returns:
            list: values
        """
    def getValuesAtSequenceOnNodes(self, numdt: typing.SupportsInt | typing.SupportsIndex, numit: typing.SupportsInt | typing.SupportsIndex) -> ...:
        """
        Get node field values at calculation sequence
        
        Arguments:
            numdt (int): time step id
            numit (int): iteration id
        
        Returns:
            list: values on nodes
        """
class MedMesh:
    def __pickling_disabled__(self) -> int:
        ...
    def addFamily(self, name: str, num: typing.SupportsInt | typing.SupportsIndex, grps: collections.abc.Sequence[str]) -> None:
        """
        Add family to mesh
        
        Arguments:
            name (str): family name
            num (int): family id
            grps (list): group list
        """
    def getCellFamilyAtSequence(self, numdt: typing.SupportsInt | typing.SupportsIndex, numit: typing.SupportsInt | typing.SupportsIndex, type_iterator: typing.SupportsInt | typing.SupportsIndex) -> list[int]:
        """
        Get cell family in calculation sequence for given profile
        
        Arguments:
            numdt (int): time step id
            numit (int): iteration id
            profile_iterator (int): iterator on profile
        
        Returns:
            list: family id for cells
        """
    def getCellFamilyForGeometricTypeAtSequence(self, numdt: typing.SupportsInt | typing.SupportsIndex, numit: typing.SupportsInt | typing.SupportsIndex, geom_type: typing.SupportsInt | typing.SupportsIndex) -> list[int]:
        """
        Get cell family for calculation sequence and geometric type
        
        Arguments:
            numdt (int): time step id
            numit (int): iteration id
            geom_type (int): geomtric type
        
        Returns:
            list: family id for cells
        """
    def getCellNumberAtSequence(self, numdt: typing.SupportsInt | typing.SupportsIndex, numit: typing.SupportsInt | typing.SupportsIndex, geomtype_iterator: typing.SupportsInt | typing.SupportsIndex) -> int:
        """
        Get cell number for calculation sequence and geometric type iterator
        
        Arguments:
            numdt (int): time step id
            numit (int): iteration id
            geomtype_iterator (int): iterator on geometric type
        
        Returns:
            int: cell number
        """
    def getCellNumberForGeometricTypeAtSequence(self, numdt: typing.SupportsInt | typing.SupportsIndex, numit: typing.SupportsInt | typing.SupportsIndex, geomtype: typing.SupportsInt | typing.SupportsIndex) -> int:
        """
        Get cell number for calculation sequence and geometric type
        
        Arguments:
            numdt (int): time step id
            numit (int): iteration id
            geomtype (int): geometric type
        
        Returns:
            int: cell number
        """
    def getCellTypeAtSequence(self, numdt: typing.SupportsInt | typing.SupportsIndex, numit: typing.SupportsInt | typing.SupportsIndex, geomtype_iterator: typing.SupportsInt | typing.SupportsIndex) -> int:
        """
        Get cell geometric type for calculation sequence and geomtype_iterator
        
        Arguments:
            numdt (int): time step id
            numit (int): iteration id
            geomtype_iterator (int): iterator on geometric type
        
        Returns:
            int: geometric type
        """
    def getCellTypeNumberAtSequence(self, numdt: typing.SupportsInt | typing.SupportsIndex, numit: typing.SupportsInt | typing.SupportsIndex) -> int:
        """
        Get cell type number for calculation sequence
        
        Arguments:
            numdt (int): time step id
            numit (int): iteration id
        
        Returns:
            int: cell type number
        """
    def getConnectivityAtSequence(self, numdt: typing.SupportsInt | typing.SupportsIndex, numit: typing.SupportsInt | typing.SupportsIndex, geomtype_iterator: typing.SupportsInt | typing.SupportsIndex) -> list[int]:
        """
        Get cell connectivity for calculation sequence and geometric type iterator
        
        Arguments:
            numdt (int): time step id
            numit (int): iteration id
            geomtype_iterator (int): iterator on geometric type
        
        Returns:
            list: cell connectivity
        """
    def getConnectivityForGeometricTypeAtSequence(self, numdt: typing.SupportsInt | typing.SupportsIndex, numit: typing.SupportsInt | typing.SupportsIndex, geomtype: typing.SupportsInt | typing.SupportsIndex) -> list[int]:
        """
        Get cell connectivity for calculation sequence and geometric type
        
        Arguments:
            numdt (int): time step id
            numit (int): iteration id
            geomtype (int): geometric type
        
        Returns:
            list: cell connectivity
        """
    def getDimension(self) -> int:
        """
        Get mesh dimension 
        """
    def getFamilies(self) -> list[MedFamily]:
        """
        Get family list
        
        Returns:
            list: MedFamily list
        """
    def getGeometricTypesAtSequence(self, numdt: typing.SupportsInt | typing.SupportsIndex, numit: typing.SupportsInt | typing.SupportsIndex) -> list[int]:
        """
        Get all cell geometric types
        
        Arguments:
            numdt (int): time step id
            numit (int): iteration id
        
        Returns:
            list: cell geometric type list
        """
    def getName(self) -> str:
        """
        Get mesh name 
        """
    def getNodeFamilyAtSequence(self, numdt: typing.SupportsInt | typing.SupportsIndex, numit: typing.SupportsInt | typing.SupportsIndex) -> list[int]:
        """
        Get node families for calculation sequence
        
        Arguments:
            numdt (int): time step id
            numit (int): iteration id
        
        Returns:
            list: node families
        """
    def getNodeNumberAtSequence(self, numdt: typing.SupportsInt | typing.SupportsIndex, numit: typing.SupportsInt | typing.SupportsIndex) -> int:
        """
        Get node number for calculation sequence
        
        Arguments:
            numdt (int): time step id
            numit (int): iteration id
        
        Returns:
            int: node number
        """
    def getNodeNumberForGeometricType(self, geotype: typing.SupportsInt | typing.SupportsIndex) -> int:
        """
        Get node number from a geometric type
        
        Arguments:
            geotype (int): geometric type
        
        Returns:
            int: node number
        """
    def getSequence(self, seq_iterator: typing.SupportsInt | typing.SupportsIndex) -> list[int]:
        """
        Get calculation sequence
        
        Arguments:
            seq_iterator (int): iterator on sequence
        
        Returns:
            list: pair time step id/iterator id
        """
    def getSequenceNumber(self) -> int:
        """
        Get calculation sequence number 
        """
    def readCoordinates(self, numdt: typing.SupportsInt | typing.SupportsIndex, numit: typing.SupportsInt | typing.SupportsIndex) -> list[float]:
        """
        Get coordinates for calculation sequence
        
        Arguments:
            numdt (int): time step id
            numit (int): iteration id
        
        Returns:
            list: coordinates list
        """
class MedFamily:
    def __pickling_disabled__(self) -> int:
        ...
    def getGroups(self) -> list[str]:
        """
        Get list of groups in family 
        """
    def getId(self) -> int:
        """
        Get family med id 
        """
    def getName(self) -> str:
        """
        Get family name 
        """
class MedVector:
    def __getstate__(self) -> tuple:
        ...
    @typing.overload
    def __init__(self) -> None:
        ...
    @typing.overload
    def __init__(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> None:
        ...
    def __setstate__(self, arg0: tuple) -> None:
        ...
    def getComponentName(self) -> list[str]:
        """
        Get component name
        """
    def getComponentNumber(self) -> int:
        """
        Get component name
        """
    def getComponentVector(self) -> list[int]:
        """
        Get component on element vector
        """
    def getCumulatedSizesVector(self) -> list[int]:
        """
        Get cumulated sizes vector
        
        Returns:
            list: Cumulated sizes for each element
        """
    def setComponentName(self, arg0: collections.abc.Sequence[str]) -> None:
        """
        Set component name
        """
    def setComponentNumber(self, arg0: typing.SupportsInt | typing.SupportsIndex) -> None:
        """
        Set component number
        """
    def setComponentVector(self, arg0: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> None:
        """
        Set component on element vector
        """
    def setCumulatedSizesVector(self, arg0: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> None:
        """
        Set cumulated sizes vector
        """
    def setValues(self, arg0: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> None:
        """
        Set vector values (WARNING values are owned by MedVector: no copy)
        """
    def size(self) -> int:
        """
        Get vector size, ie: number of elements (cells or nodes)
        """
class MedToAsterReader:
    def __init__(self) -> None:
        ...
    def __pickling_disabled__(self) -> int:
        ...
    def readIncompleteMeshFromMedFile(self, mesh: IncompleteMesh, path: os.PathLike | str | bytes, mesh_name: str = '', verbosity: typing.SupportsInt | typing.SupportsIndex = 0) -> None:
        """
              Open med file
        
              Arguments:
                  IncompleteMesh: return mesh to fill
                  path (Path|str): path to med file
                  mesh_name (str): mesh name (optional)
                  verbosity (int): verbosity (optional)
        """
    def readMeshFromMedFile(self, mesh: Mesh, path: os.PathLike | str | bytes, mesh_name: str = '', verbosity: typing.SupportsInt | typing.SupportsIndex = 0) -> None:
        """
        Open med file
        
        Arguments:
            Mesh: return mesh to fill
            path (Path|str): path to med file
            mesh_name (str): mesh name (optional)
            verbosity (int): verbosity (optional)
        """
    def readParallelMeshFromMedFile(self, mesh: ParallelMesh, path: os.PathLike | str | bytes, mesh_name: str = '', verbosity: typing.SupportsInt | typing.SupportsIndex = 0) -> None:
        """
              Open med file
        
              Arguments:
                  ParallelMesh: return mesh to fill
                  path (Path|str): path to med file
                  mesh_name (str): mesh name (optional)
                  verbosity (int): verbosity (optional)
        """
class AsterToMedWriter:
    def __init__(self) -> None:
        ...
    def __pickling_disabled__(self) -> int:
        ...
    @typing.overload
    def printMesh(self, mesh: Mesh, path: os.PathLike | str | bytes, parallelPrint: bool = False, mesh_name: str = '', mode: str = 'a') -> bool:
        """
        Print mesh to med file
        
        Arguments:
            Mesh: mesh to print
            path (Path|str): path to med file
            parallelPrint (bool): false by default. If true print in one parallel file (optional)
            mesh_name (str): mesh name (optional)
            mode (str): 'a' or 'w' ('w' to overwrite file) (optional)
        """
    @typing.overload
    def printMesh(self, mesh: ParallelMesh, path: os.PathLike | str | bytes, parallelPrint: bool = False, mesh_name: str = '', mode: str = 'a') -> bool:
        """
        Print mesh to med file
        
        Arguments:
            Mesh: mesh to print
            path (Path|str): path to med file
            parallelPrint (bool): false by default. If true print in one parallel file (optional)
            mesh_name (str): mesh name (optional)
            mode (str): 'a' or 'w' ('w' to overwrite file) (optional)
        """
    @typing.overload
    def printMesh(self, mesh: ConnectionMesh, path: os.PathLike | str | bytes, parallelPrint: bool = False, mesh_name: str = '', mode: str = 'a') -> bool:
        """
        Print mesh to med file
        
        Arguments:
            Mesh: mesh to print
            path (Path|str): path to med file
            parallelPrint (bool): false by default. If true print in one parallel file (optional)
            mesh_name (str): mesh name (optional)
            mode (str): 'a' or 'w' ('w' to overwrite file) (optional)
        """
    def printResult(self, result: Result, path: os.PathLike | str | bytes, parallelPrint: bool = False, mode: str = 'a') -> bool:
        """
        Print result to med file
        
        Arguments:
            result: result to print
            path (Path|str): path to med file
            parallelPrint (bool): false by default. If true print in one parallel file (optional)
            mode (str): 'a' or 'w' ('w' to overwrite file) (optional)
        """
class FieldCharacteristics:
    @typing.overload
    def __init__(self, arg0: str) -> None:
        ...
    @typing.overload
    def __init__(self, fieldName: str, resultType: str) -> None:
        """
        Create the characteristics of a field of a result.
        
        Arguments:
            fieldName (str): Symbolic name of the field.
            resultType (str): Type of the result (EVOL_CHAR, ACOU_HARMO...): the same name may
                have different meanings (PRES is a load in EVOL_CHAR, of any localization, and the
                unknown on nodes of acoustics).
        """
    def __pickling_disabled__(self) -> int:
        ...
    def getLocalization(self) -> str:
        ...
    def getName(self) -> str:
        ...
    def getOption(self) -> str:
        ...
    def getParameter(self) -> str:
        ...
    def getQuantity(self) -> str:
        ...
class SyntaxSaver:
    def __init__(self, arg0: str, arg1: typing.SupportsInt | typing.SupportsIndex, arg2: dict) -> None:
        ...
class ResultManager:
    @staticmethod
    def getInstance() -> ResultManager:
        """
        Get singleton instance of ResultManager class
        """
    def releaseCurrentResult(self) -> None:
        """
        Release result 
        """
    def setCurrentResult(self, result: Result) -> None:
        """
        Set result which will be enrich during calculation
        
        Argument:
            result (Result): result to enrich
        """
def _allocateDefinition(mesh: BaseMesh, dimension: typing.SupportsInt | typing.SupportsIndex, nbNodes: typing.SupportsInt | typing.SupportsIndex, nbnodes: typing.Annotated[numpy.typing.ArrayLike, numpy.int64], types: typing.Annotated[numpy.typing.ArrayLike, numpy.int64]) -> tuple:
    """
    Allocate the mesh definition and return writable views to fill it (*for internal use only*).
    
    The arrays share the memory of the mesh objects: they must be filled before any other
    operation on the mesh.
    
    Arguments:
        mesh (BaseMesh): Mesh.
        dimension (int): Dimension of the mesh.
        nbNodes (int): Number of nodes.
        nbnodes (array[int]): Number of nodes of each cell (size: number of cells).
        types (array[int]): Types of each cell (size: number of cells).
    
    Returns:
        tuple: Coordinates (shape: number of nodes x 3), flat connectivity of all cells.
    """
def _connectivityToNumpy(arg0: BaseMesh) -> numpy.typing.NDArray[numpy.int64]:
    ...
def _coordinatesToNumpy(arg0: MeshCoordinatesField) -> numpy.typing.NDArray[numpy.float64]:
    ...
def _groupOfCellsToNumpy(arg0: BaseMesh, arg1: str) -> numpy.typing.NDArray[numpy.int64]:
    ...
def _groupOfNodesToNumpy(arg0: BaseMesh, arg1: str) -> numpy.typing.NDArray[numpy.int64]:
    ...
def _groupsOfCellsToNumpy(mesh: BaseMesh) -> dict:
    """
    Return a copy of all the groups of cells (*for internal use only*).
    
    Arguments:
        mesh (BaseMesh): Mesh.
    
    Returns:
        dict: 1-based ids of the cells of each group.
    """
def _groupsOfNodesToNumpy(mesh: BaseMesh) -> dict:
    """
    Return a copy of all the groups of nodes (*for internal use only*).
    
    Arguments:
        mesh (BaseMesh): Mesh.
    
    Returns:
        dict: 1-based ids of the nodes of each group.
    """
def _medVectorToNumpy(arg0: ...) -> numpy.typing.NDArray[numpy.float64]:
    ...
def _setGroupsOfCells(mesh: BaseMesh, groups: dict) -> None:
    """
    Set groups of cells (*for internal use only*).
    
    Arguments:
        mesh (BaseMesh): Mesh.
        groups (dict): Dict of groups as NumPy arrays.
    """
def _setGroupsOfNodes(mesh: BaseMesh, groups: dict) -> None:
    """
    Set groups of nodes (*for internal use only*).
    
    Arguments:
        mesh (BaseMesh): Mesh.
        groups (dict): Dict of groups as NumPy arrays.
    """
def _simpleFieldOnCellsToNumpyComplex(arg0: ...) -> tuple:
    ...
def _simpleFieldOnCellsToNumpyReal(arg0: ...) -> tuple:
    ...
def _simpleFieldOnNodesToNumpyComplex(arg0: ...) -> tuple:
    ...
def _simpleFieldOnNodesToNumpyReal(arg0: ...) -> tuple:
    ...
def _typesToNumpy(arg0: BaseMesh) -> numpy.typing.NDArray[numpy.int64]:
    ...
def affich(code: str, text: str) -> None:
    """
    Print a string using the fortran subroutine on an internal file.
    
    Arguments:
        code (str): Code name of the internal file : 'MESSAGE' or 'CODE'.
        text (str): Text to be printed.
    """
@typing.overload
def applyBalancingStrategy(result: ElasticResult, vector: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> ElasticResult:
    """
    Apply balancing strategy to given result. User must give nodes that local process
    will own (without ghost nodes).
    This function returns a PhysicalProblem with joints, ghosts and so on.
    
    Arguments:
        result: result to balance
        vector: list of nodes to get on local process
    
    Returns:
        mesh: PhysicalProblem
    """
@typing.overload
def applyBalancingStrategy(result: NonLinearResult, vector: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> NonLinearResult:
    """
    Apply balancing strategy to given result. User must give nodes that local process
    will own (without ghost nodes).
    This function returns a PhysicalProblem with joints, ghosts and so on.
    
    Arguments:
        result: result to balance
        vector: list of nodes to get on local process
    
    Returns:
        mesh: PhysicalProblem
    """
@typing.overload
def applyBalancingStrategy(result: ThermalResult, vector: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> ThermalResult:
    """
    Apply balancing strategy to given result. User must give nodes that local process
    will own (without ghost nodes).
    This function returns a PhysicalProblem with joints, ghosts and so on.
    
    Arguments:
        result: result to balance
        vector: list of nodes to get on local process
    
    Returns:
        mesh: PhysicalProblem
    """
def applyFactorOnSubBlocks(pyFctMat: typing.Any, pyRHS: typing.Any, pyISet: typing.Any, pyJSet: typing.Any = None) -> typing.Any:
    """
        Given a MUMPS factor matrix and a sparse PETSc Mat as the right-hand side,
        this routine solves for all columns. If an index set I is provided, it first
        determines the set J of row indices where the RHS has nonzero entries, and
        returns a sparse MATAIJ solution containing only the IxJ block. Supplying I
        can speed up the solve, but is most effective when the RHS column count is
        comparable to or larger than ``|J|``.
    
        Arguments:
            pyFctMat (PETSc.Mat): the MUMPS factor matrix.
            pyRHS (PETSc.Mat): the sparse MATSEQAIJ holding the multiple right hand sides
            pyISet (PETSc.IS): the index set for entries to compute
            pyJSet (PETSc.IS): optional off diagonal layout index set
    
        Outputs:
            outMat: the petsc4py aij matrix matrix holding the solutions
    """
def asmpi_free(arg0: typing.SupportsInt | typing.SupportsIndex) -> None:
    """
    Free the MPI communicator in argument.
    
    Arguments:
        comm (int): id of the communicator.
    """
def asmpi_get() -> int:
    """
    Get the current MPI communicator.
    
    Returns:
        comm (int): id of the communicator.
    """
def asmpi_info(arg0: typing.SupportsInt | typing.SupportsIndex) -> list[int]:
    """
    Return the rank and size of the MPI communicator.
    
    Arguments:
        comm (int): id of the communicator.
    
    Returns:
        rank (int) : rank of the communicator.
        size (int) : size of the communicator.
    """
def asmpi_set(arg0: typing.SupportsInt | typing.SupportsIndex) -> None:
    """
    Set the current MPI communicator.
    
    Arguments:
        comm (int): id of the communicator.
    """
def asmpi_split(arg0: typing.SupportsInt | typing.SupportsIndex, arg1: typing.SupportsInt | typing.SupportsIndex, arg2: str) -> int:
    """
    Split the MPI communicator in argument.
    
    Arguments:
        comm (int): id of the parent communicator to split.
        color (int): color to which the calling process will belong.
        name (str): name of the new communicator.
    
    Returns:
        comm (int) : id of the communicator.
    """
@typing.overload
def assemblyMatrixToPetsc(matr: AssemblyMatrixDisplacementReal, local: bool) -> typing.Any:
    """
    Convert a *AssemblyMatrix* object to a PETSc *Mat* object.
    
    Arguments:
        matr (*AssemblyMatrix*): code_aster matrix.
        local (*bool*): extract only the sequential matrix of the subdomain or the global parallel
                        matrix
    
    Returns:
        *Mat*: PETSc matrix.
    """
@typing.overload
def assemblyMatrixToPetsc(matr: AssemblyMatrixTemperatureReal, local: bool) -> typing.Any:
    """
    Convert a *AssemblyMatrix* object to a PETSc *Mat* object.
    
    Arguments:
        matr (*AssemblyMatrix*): code_aster matrix.
        local (*bool*): extract only the sequential matrix of the subdomain or the global parallel
                        matrix
    
    Returns:
        *Mat*: PETSc matrix.
    """
def call_oper(syntax: typing.Any, jxveri: typing.SupportsInt | typing.SupportsIndex) -> None:
    """
    Call a Fortran operator ('op' subroutine).
    
    Arguments:
        syntax (CommandSyntax): Object containing the user syntax.
        jxveri (int): If non null `JXVERI` is called after calling the operator.
    """
def call_oper_init() -> None:
    """
    Execute initializations before and after operator but without executing any
    operator.
    """
def cmd_ctxt_enter() -> None:
    """
    Call Fortran 'cmd_ctxt_enter' subroutine.
    """
def cmd_ctxt_exit() -> None:
    """
    Call Fortran 'cmd_ctxt_exit' subroutine.
    """
def createEnthalpy(rho_cp_func: Function, beta_func: Function) -> bool:
    """
    Integrate the rho_cp function by adding a point at T=0 K to be sure \\\\
    to always manipulate a positive enthalpy.
    
    Arguments:
        rhoc_cp_func[Function]: Function of RHO_CP
        beta_func[Function]: Function of BETA to modify (add value at T=0K)
    """
def debugJeveuxContent(arg0: str) -> None:
    ...
def debugJeveuxExists(arg0: str) -> bool:
    ...
def deleteCachedObjects() -> bool:
    """
    Delete temporary and cached Jeveux objects (temporary, matrix, base, ...)
    """
def deleteTemporaryObjects() -> bool:
    """
    Delete temporary Jeveux objects
    """
def fe_invalid(value: typing.SupportsInt | typing.SupportsIndex) -> None:
    """
    Enable or disable FE_INVALID exception.
    
    Arguments:
        value (int): -1 to disable the interception, 1 to enable detection.
    """
def getAsterToMedConnectivity() -> dict[int, list[int]]:
    """
    Retrieves the node renumbering map from MED to Code_Aster.
    
    Returns:
        dict[int, list[int]]: TypeMED -> [nodes].
    """
def getAsterToMedTypes() -> dict[int, int]:
    """
    Retrieves the mapping between Code_Aster and MED element types.
    
    Returns:
        dict[int, int]: TypeA -> TypeB.
    """
def getCellTypeName(arg0: typing.SupportsInt | typing.SupportsIndex) -> str:
    """
    Retrieves the name of a Code_Aster element type.
    
    Arguments:
        itype (int): Cell type ID.
    
    Returns:
        str: Cell type name.
    """
def getGlossary() -> Glossary:
    ...
def getMedToAsterConnectivity() -> dict[int, list[int]]:
    """
    Retrieves the node renumbering map from MED to Code_Aster.
    
    Returns:
        dict[int, list[int]]: TypeMED -> [nodes].
    """
def getMedToAsterTypes() -> dict[int, int]:
    """
    Retrieves the mapping between MED and Code_Aster element types.
    
    Returns:
        dict[int, int]: TypeA -> TypeB.
    """
def getModelings() -> dict:
    ...
def getNamedVariablesField(result: Result, field_type: str, index: typing.SupportsInt | typing.SupportsIndex) -> tuple[FieldOnCellsReal, dict[str, str] | None]:
    """
    Return the field of internal variables (VARI_ELGA) or of metallurgical variables
    (META_ELNO) with the components regrouped by name, as IMPR_RESU with IMPR_NOM_VARI='OUI'.
    
    Arguments:
        result (Result): Result containing the field and the behaviour.
        field_type (str): "VARI_ELGA" or "META_ELNO".
        index (int): Storage index.
    
    Returns:
        tuple: The field (FieldOnCellsReal, components V1, V2...) and the name of the variable
        of each component (dict). The field is *None* if there is no variable to name: the
        names are then an empty dict if the behaviour has no variable, *None* if its
        variables have no name.
    """
@typing.overload
def getQuadratureDict(field: ...) -> dict:
    ...
@typing.overload
def getQuadratureDict(field: ...) -> dict:
    """
    Extracts quadrature integration data from a field.
    
    Iterates through cells to retrieve detailed information about their
    integration rules, including element type, node counts, Gauss point
    coordinates, and weights.
    
    Arguments:
        aster_field (SimpleFieldOnCellsRealPtr): field object containing cell information.
    
     Returns:
        dict[dict]: A dictionary where each key is a finite element type ID and maps to
        its quadrature data (local mode given by the option of the field). Each quadrature
        data dictionary includes:
        - 'QUADRATURE_FAMILY' (str): Integration family (e.g., 'FPG27').
        - 'REF_ELEMENT' (str): Reference element identifier.
        - 'REF_DIM' (int): Reference element dimension.
        - 'CELL' (str): Cell identifier.
        - 'NB_CORNER_NODES' (int): Number of corner nodes.
        - 'NB_TOTAL_NODES' (int): Total number of nodes.
        - 'NB_GAUSS_POINTS' (int): Number of Gauss integration points.
        - 'DIM' (int): Element dimension.
        - 'REF_COOR' (list of float): Gauss point coordinates in reference space.
        - 'GAUSS_COOR' (list of float): Gauss point coordinates in global space.
        - 'GAUSS_WEIGHTS' (list of float): Gauss point weights.
    """
def getSubPointsCoordinates(model: Model, fed: FiniteElementDescriptor, cara_elem: ElementaryCharacteristics, localization: str) -> ...:
    """
    Positions of the points and of the sub-points (components X, Y, Z and W), with the sub-points
    given by the elementary characteristics (thickness, offset and orientation of shells, fibers,
    layers and sectors).
    
    For "ELGA", the positions of the Gauss points and sub-points (option COOR_ELGA). For "ELNO",
    the positions of the sub-points at the nodes, extrapolated from the Gauss points sub-point by
    sub-point as the ELNO fields (W is meaningless).
    
    Arguments:
        model (Model): The model.
        fed (FiniteElementDescriptor): Finite elements of the model (all of them must compute
            COOR_ELGA, see `FiniteElementDescriptor.restrict()`).
        cara_elem (ElementaryCharacteristics): The elementary characteristics.
        localization (str): "ELGA" or "ELNO".
    
    Returns:
        SimpleFieldOnCellsReal: The positions.
    """
def jeveux_delete(prefix: str) -> None:
    """
    Force manual deletion of Jeveux objects.
    
    Warning: Use only for debugging usages, it is dangerous for objects integrity
    and cpu consuming.
    
    Arguments:
        prefix (str): Root name of the Jeveux datastructure.
    """
def jeveux_finalize(arg0: typing.SupportsInt | typing.SupportsIndex) -> None:
    """
    Finalize the memory manager (Jeveux).
    """
def jeveux_init(mpi_comm: typing.SupportsInt | typing.SupportsIndex) -> None:
    """
    Initialize the memory manager (Jeveux).
    
    Arguments:
        mpi_comm (int): Identifier of MPI communicator (from ``py2f()``).
    """
def jeveux_status() -> int:
    """
    Return the status of the Jeveux memory manager.
    
    Returns:
        int: 0 after initialization and after shutdown, 1 during the execution.
    """
def matfpe(value: typing.SupportsInt | typing.SupportsIndex) -> None:
    """
    Enable or disable floating point exceptions.
    
    Arguments:
        value (int): -1 to disable the FPE interception, 1 to enable FPE detection.
    """
def onFatalError(value: str = '') -> str:
    """
    Get/set the behavior in case of error.
    
    Arguments:
        value (str, optional): Set the new behavior in case of error (one of "ABORT",
            "EXCEPTION", "EXCEPTION+VALID" or "INIT"). If `value` is not provided,
            the current behavior is returned.
    
    Returns:
        str: Current value
    """
def petscFinalize() -> None:
    """
    Stops the PETSc interface.
    """
def petscInitialize(options: str = '') -> None:
    """
    Starts the PETSc interface with options.
    
    Arguments:
        options[str]: PETSc options
    """
def projectionAlongDirection(type_elem: str, nb_node: typing.SupportsInt | typing.SupportsIndex, nb_dim: typing.SupportsInt | typing.SupportsIndex, elem_coor: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], pt_coor: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], iter_maxi: typing.SupportsInt | typing.SupportsIndex, tole_maxi: typing.SupportsFloat | typing.SupportsIndex, proj_dire: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex]) -> tuple[int, float, float, float]:
    """
    Do the intersection of a node  with a given element along a given direction
    
    Arguments:
        type_elem (str)         : type of the element
        nb_node (int)           : number of nodes on element
        nb_dim (int)            : dimension of the problem(2 or 3)
        elem_coor (list[float]) : coordinates of nodes of element
        pt_coor (list[flot])    : coordinates of point to project
        iter_maxi (int)         : maximum number of ierations of the Newton algorithm
        tole_maxi (float)       : tolerance of newton algorithm
        proj_dire (list[float]) : direction of projection    
        tang_1 (list[float])    : first tangent of local basis for the projection of point on element
        tang_2  (list[float])   : second tangent of local basis for the projection of point on element
    Returns:
        int : 1 if error detected
        float : scalar value that multiply proj_dire to obtain the projected position
        float : first parametric coordinate of projection of point on element
        float : second parametric coordinate of projection of point on element
    """
def raiseAsterError(idmess: str = 'VIDE_1', valk: collections.abc.Sequence[str] = [], vali: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex] = [], valr: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex] = []) -> None:
    ...
def redistributePetscMat(pMat: typing.Any, subCommSize: typing.SupportsInt | typing.SupportsIndex) -> typing.Any:
    """
    Given a distributed matrix on an MPI communicator,
         this function returns a redistributed matrix on a subcommunicator.
    
         Arguments:
            pMat: the petsc4py matrix to redistribute.
            subCommSize: the size of the subcommunicator
         Outputs:
            outMat: the redistributed petsc4py matrix on a subcommunicator of size
                     subCommSize.
    """
def resetFortranLoggingLevel() -> None:
    """
    Reset level of logging for fortran code (level = 0).
    """
def reset_tpmax() -> None:
    """
    Reset the cache value of tpmax (for internal use only).
    """
def setFortranLoggingLevel(level: typing.SupportsInt | typing.SupportsIndex) -> None:
    """
    Set level of logging for fortran code.
    
    Arguments:
        level[int]: Level of logging
    """
@typing.overload
def use_count(arg0: Mesh) -> int:
    ...
@typing.overload
def use_count(arg0: Model) -> int:
    ...
@typing.overload
def use_count(arg0: DOFNumbering) -> int:
    ...
@typing.overload
def use_count(*args, **kwargs) -> int:
    ...
@typing.overload
def use_count(*args, **kwargs) -> int:
    ...
@typing.overload
def use_count(*args, **kwargs) -> int:
    ...
@typing.overload
def use_count(*args, **kwargs) -> int:
    ...
@typing.overload
def use_count(*args, **kwargs) -> int:
    ...
@typing.overload
def use_count(*args, **kwargs) -> int:
    ...
@typing.overload
def use_count(*args, **kwargs) -> int:
    ...
@typing.overload
def use_count(*args, **kwargs) -> int:
    ...
@typing.overload
def use_count(*args, **kwargs) -> int:
    ...
@typing.overload
def use_count(*args, **kwargs) -> int:
    ...
def write(text: str) -> None:
    """
    Print a string using the fortran subroutine.
    
    Arguments:
        text (str): Text to be printed.
    """
AXIS_FLUIDE: Modelings
AXIS_FLUI_ABSO: Modelings
AXIS_FLUI_STRU: Modelings
AXIS_FOURIER: Modelings
AXIS_GRAD_INCO: Modelings
AXIS_GRAD_VARI: Modelings
AXIS_HH2D: Modelings
AXIS_HH2MD: Modelings
AXIS_HH2MS: Modelings
AXIS_HH2S: Modelings
AXIS_HHD: Modelings
AXIS_HHM: Modelings
AXIS_HHMD: Modelings
AXIS_HHMS: Modelings
AXIS_HHS: Modelings
AXIS_HM: Modelings
AXIS_HMD: Modelings
AXIS_HMS: Modelings
AXIS_INCO_UP: Modelings
AXIS_INCO_UPG: Modelings
AXIS_INCO_UPO: Modelings
AXIS_INTERFACE: Modelings
AXIS_INTERFACE_S: Modelings
AXIS_JHMS: Modelings
AXIS_JOINT: Modelings
AXIS_SECH: Modelings
AXIS_SECH_DIAG: Modelings
AXIS_SI: Modelings
AXIS_THH2D: Modelings
AXIS_THH2MD: Modelings
AXIS_THH2MS: Modelings
AXIS_THH2S: Modelings
AXIS_THHD: Modelings
AXIS_THHMD: Modelings
AXIS_THHMS: Modelings
AXIS_THHS: Modelings
AXIS_THM: Modelings
AXIS_THMD: Modelings
AXIS_THMS: Modelings
AXIS_THVD: Modelings
AXIS_THVS: Modelings
Acoustic: Physics
AllMeshEntitiesType: EntityType
Analytical: JacobianType
Axisymmetrical: Modelings
BARRE: Modelings
BARRE_2D_NL: Modelings
BARRE_3D_NL: Modelings
Bilateral: ContactType
BrutForce: PairingMethod
CABLE: Modelings
CABLE_GAINE: Modelings
CABLE_POULIE: Modelings
COQUE_3D: Modelings
COQUE_AXIS: Modelings
COQUE_SOLIDE: Modelings
C_PLAN_SI: Modelings
CellType: EntityType
Centralized: ModelSplitingMethod
Classic: ContactVariant
ConcreteDrying: externVarEnumInt
ConcreteHydration: externVarEnumInt
Corrosion: externVarEnumInt
Coulomb: FrictionType
CraigBampton: InterfaceType
DIL_3D: Modelings
DIS_T: Modelings
DIS_TR: Modelings
DIS_TR_2D: Modelings
DIS_T_2D: Modelings
DKT: Modelings
DKTG: Modelings
DST: Modelings
D_PLAN_2DG: Modelings
D_PLAN_ABSO: Modelings
D_PLAN_ABSO_HM: Modelings
D_PLAN_DIL: Modelings
D_PLAN_GRAD_HHO: Modelings
D_PLAN_GRAD_INCO: Modelings
D_PLAN_GRAD_SIGM: Modelings
D_PLAN_GRAD_VARI: Modelings
D_PLAN_HH2D: Modelings
D_PLAN_HH2MD: Modelings
D_PLAN_HH2MS: Modelings
D_PLAN_HH2MS_DIL: Modelings
D_PLAN_HH2M_SI: Modelings
D_PLAN_HH2S: Modelings
D_PLAN_HH2SUDA: Modelings
D_PLAN_HHD: Modelings
D_PLAN_HHM: Modelings
D_PLAN_HHMD: Modelings
D_PLAN_HHMS: Modelings
D_PLAN_HHO: Modelings
D_PLAN_HHS: Modelings
D_PLAN_HM: Modelings
D_PLAN_HMD: Modelings
D_PLAN_HMS: Modelings
D_PLAN_HMS_DIL: Modelings
D_PLAN_HM_SI: Modelings
D_PLAN_HM_SI_DIL: Modelings
D_PLAN_HS: Modelings
D_PLAN_INCO_UP: Modelings
D_PLAN_INCO_UPG: Modelings
D_PLAN_INCO_UPO: Modelings
D_PLAN_MIX_STA: Modelings
D_PLAN_SI: Modelings
D_PLAN_THH2D: Modelings
D_PLAN_THH2MD: Modelings
D_PLAN_THH2MS: Modelings
D_PLAN_THH2S: Modelings
D_PLAN_THHD: Modelings
D_PLAN_THHMD: Modelings
D_PLAN_THHMS: Modelings
D_PLAN_THHS: Modelings
D_PLAN_THM: Modelings
D_PLAN_THMD: Modelings
D_PLAN_THMS: Modelings
D_PLAN_THMS_DIL: Modelings
D_PLAN_THVD: Modelings
D_PLAN_THVS: Modelings
Dil: Formulation
DilInco: Formulation
DistributedPressure: Loads
Drx: PhysicalQuantityComponent
Dry: PhysicalQuantityComponent
Drz: PhysicalQuantityComponent
Dx: PhysicalQuantityComponent
Dy: PhysicalQuantityComponent
Dz: PhysicalQuantityComponent
Elembased: IntegrationType
Empty: ContactVariant
F1: PhysicalQuantityComponent
F2: PhysicalQuantityComponent
F3: PhysicalQuantityComponent
FAISCEAU_3D: Modelings
FALSE: PythonBool
FLUIDE_2D: Modelings
FLUIDE_3D: Modelings
FLUI_ABSO_2D: Modelings
FLUI_ABSO_3D: Modelings
FLUI_PESA_2D: Modelings
FLUI_STRU: Modelings
FLUI_STRU_2D: Modelings
Fast: PairingMethod
Flun: PhysicalQuantityComponent
FlunHydr1: PhysicalQuantityComponent
FlunHydr2: PhysicalQuantityComponent
ForceOnBeam: Loads
ForceOnEdge: Loads
ForceOnFace: Loads
ForceOnShell: Loads
Fx: PhysicalQuantityComponent
Fy: PhysicalQuantityComponent
Fz: PhysicalQuantityComponent
GRAD_HHO_3D: Modelings
GRAD_INCO_3D: Modelings
GRAD_VARI_3D: Modelings
GRILLE_EXCENTRE: Modelings
GRILLE_MEMBRANE: Modelings
Geometry: externVarEnumInt
Global: CoordinatesSpace
GroupOfCells: ModelSplitingMethod
GroupOfCellsType: EntityType
GroupOfNodesType: EntityType
HH2D_3D: Modelings
HH2MD_3D: Modelings
HH2MS_3D: Modelings
HH2MS_DIL_3D: Modelings
HH2M_SI_3D: Modelings
HH2SUDA_3D: Modelings
HH2S_3D: Modelings
HHD_3D: Modelings
HHMD_3D: Modelings
HHMS_3D: Modelings
HHM_3D: Modelings
HHO_3D: Modelings
HHS_3D: Modelings
HMD_3D: Modelings
HMS_3D: Modelings
HMS_DIL_3D: Modelings
HM_3D: Modelings
HM_SI_3D: Modelings
HM_SI_DIL_3D: Modelings
HS_3D: Modelings
HarmonicCraigBampton: InterfaceType
INCO_UPG_3D: Modelings
INCO_UPO_3D: Modelings
INCO_UP_3D: Modelings
INTERFACE_3D: Modelings
INTERFACE_S_3D: Modelings
Impe: PhysicalQuantityComponent
ImposedDoF: Loads
InternalForce: Loads
Interpenetrated: InitialState
Irradiation: externVarEnumInt
IrreversibleStrain: externVarEnumInt
JOINT_3D: Modelings
JOINT_HYME_3D: Modelings
Lagrangian: CouplingMethod
Legacy: PairingMethod
Linear: Formulation
LineicForce: Loads
MEMBRANE: Modelings
MIX_STA_3D: Modelings
MacNeal: InterfaceType
Mechanics: Physics
MedCreate: MedFileAccessType
MedReadOnly: MedFileAccessType
MedReadWrite: MedFileAccessType
Metis: GraphPartitioner
Mf1: PhysicalQuantityComponent
Mf2: PhysicalQuantityComponent
Mfy: PhysicalQuantityComponent
Mfz: PhysicalQuantityComponent
MiddleTemp: PhysicalQuantityComponent
Mortar: PairingAlgo
Mt: PhysicalQuantityComponent
Mx: PhysicalQuantityComponent
My: PhysicalQuantityComponent
Mz: PhysicalQuantityComponent
N: PhysicalQuantityComponent
NONE: PythonBool
Neutral1: externVarEnumInt
Neutral2: externVarEnumInt
Neutral3: externVarEnumInt
Nitsche: CouplingMethod
No: InitialState
NoFormulation: Formulation
NoType: EntityType
NodalForce: Loads
NodeType: EntityType
NormalSpeedOnFace: Loads
NumberOfExternVarTypes: externVarEnumInt
PLAN_INTERFACE: Modelings
PLAN_INTERFACE_S: Modelings
PLAN_JHMS: Modelings
PLAN_JOINT: Modelings
PLAN_JOINT_HYME: Modelings
PLAQ_MITC: Modelings
POU_D_E: Modelings
POU_D_EM: Modelings
POU_D_SQUE: Modelings
POU_D_T: Modelings
POU_D_TG: Modelings
POU_D_TGM: Modelings
POU_D_T_GD: Modelings
POU_FLUI_STRU: Modelings
Penalization: CouplingMethod
Perturbation: JacobianType
Planar: Modelings
PlanarBar: Modelings
PlaneStrain: Modelings
PlaneStress: Modelings
Pres: PhysicalQuantityComponent
PressureOnPipe: Loads
Q4G: Modelings
Q4GG: Modelings
Quadratic: Formulation
Robust: ContactVariant
SECH_3D: Modelings
SECH_3D_DIAG: Modelings
SI_3D: Modelings
Scotch: GraphPartitioner
Segbased: IntegrationType
Slave: CoordinatesSpace
Sta: Formulation
StaInco: Formulation
SteelPhases: externVarEnumInt
SteelTemperPhases: externVarEnumInt
Stick: FrictionType
SubDomain: ModelSplitingMethod
Symetric: ContactVariant
THH2D_3D: Modelings
THH2MD_3D: Modelings
THH2MS_3D: Modelings
THH2S_3D: Modelings
THHD_3D: Modelings
THHMD_3D: Modelings
THHMS_3D: Modelings
THHM_3D: Modelings
THHS_3D: Modelings
THMD_3D: Modelings
THMFlux: Loads
THMS_3D: Modelings
THMS_DIL_3D: Modelings
THM_3D: Modelings
THVD_3D: Modelings
THVS_3D: Modelings
TRUE: PythonBool
TUYAU_3M: Modelings
TUYAU_6M: Modelings
Temp: PhysicalQuantityComponent
Temperature: externVarEnumInt
Thermal: Physics
TotalFluidPressure: externVarEnumInt
Tresca: FrictionType
Tridimensional: Modelings
TridimensionalAbsorbingBoundary: Modelings
UP: Formulation
UPPhi: Formulation
UPsi: Formulation
Undefined: CouplingMethod
Unilateral: ContactType
Unknown: externVarEnumInt
Unset: InterfaceType
Vnor: PhysicalQuantityComponent
VolumetricStrain: externVarEnumInt
Vy: PhysicalQuantityComponent
Vz: PhysicalQuantityComponent
WavePressureOnFace: Loads
Without: FrictionType
Yes: InitialState
ZircaloyPhases: externVarEnumInt
_cleanup: typing.Any

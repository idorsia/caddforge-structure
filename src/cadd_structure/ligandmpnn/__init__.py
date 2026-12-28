"""LigandMPNN Workbench and pipeline entry point."""

from caddforge.core import ArtifactKind as Kind
from caddforge.core import ToolPlugin

from ..preparation.tools import _input, _output
from .config import LigandMPNNConfig
from .workflow import LigandMPNNWorkflow


class LigandMPNNTool(ToolPlugin):
    """Design or score protein sequences in a structural context."""

    section = "structure"
    name = "ligandmpnn"
    config_cls = LigandMPNNConfig
    workflow_cls = LigandMPNNWorkflow
    input_ports = (
        _input("bundle", name="prepared_package", required=False),
        _input("input_path", name="structure", required=False),
        _input("variants", required=False),
    )
    output_ports = (
        _output("sequences"),
        _output("scores", Kind.TABULAR_SCORES),
        _output("residue_scores", Kind.TABULAR_SCORES),
        _output("packed_structures", Kind.DIRECTORY, required=False),
        _output("manifest"),
        _output("validation"),
    )

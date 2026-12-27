"""Test-only Core plugin. Simulate a failed network copy in the detached child."""

import os
from pathlib import Path
from unittest.mock import patch

from cadd_structure.preparation import runtime
from cadd_structure.preparation.operations import DeriveWorkflow
from cadd_structure.preparation.tools import DeriveTool


class UnreliableStorage(DeriveWorkflow):
    tool_name = "test-derive"

    def run(self, job, context=None):
        outage = Path(os.environ["CADD_STRUCTURE_TEST_OUTAGE"])
        original = runtime.copy_verified

        def transfer(source, destination):
            original(source, destination)
            if outage.is_file() and destination.name == "prepared.zip":
                raise OSError("Test derivative copy interrupted")

        with patch.object(runtime, "copy_verified", transfer):
            return super().run(job, context)


class FaultInjectionTool(DeriveTool):
    name = "test-derive"
    workflow_cls = UnreliableStorage

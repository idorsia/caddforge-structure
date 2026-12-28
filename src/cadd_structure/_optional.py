"""Check cofolding availability without importing the scientific stack."""

from importlib.util import find_spec

from caddforge.config import BaseConfig
from pydantic import model_validator

PREDICTION_AVAILABLE = all(find_spec(module) for module in ("numpy", "rdkit", "posebusters"))
CAMPAIGN_AVAILABLE = PREDICTION_AVAILABLE and all(
    find_spec(module) for module in ("cadd_docking", "cadd_md")
)

INSTALL = 'python -m pip install "caddforge-structure[cofoldia]"'
MESSAGE = f"Cofolding dependencies are missing. Run {INSTALL} and restart CADDForge."


class NeedsCofoldia(BaseConfig):
    """Reject a submission before a registry entry or a worker can be created."""

    @classmethod
    def example_dict(cls):
        return {"installation_required": INSTALL}

    @model_validator(mode="before")
    @classmethod
    def require_extra(cls, values):
        raise ValueError(MESSAGE)


class UnavailableWorkflow:
    """Also guard direct workflow construction by Python clients."""

    def __init__(self, *args, **kwargs):
        raise RuntimeError(MESSAGE)

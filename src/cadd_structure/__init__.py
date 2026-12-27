"""Structure preparation and optional protein-ligand cofolding for CADDForge."""

__all__ = ["PredictTool"]


def __getattr__(name: str):
    """Keep the original public import without loading engines during preparation."""
    if name == "PredictTool":
        from .tool import PredictTool

        return PredictTool
    raise AttributeError(name)

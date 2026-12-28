from pathlib import Path
from typing import Literal

from pydantic import Field, field_validator, model_validator

from ..preparation.config import SHA256, Config


class LigandMPNNConfig(Config):
    input_fields = ("input_path", "bundle", "variants")
    input_path: Path | None = None
    bundle: Path | None = None
    expected_sha256: SHA256 | None = None
    variants: Path | None = Field(
        None, description="FASTA variants for scoring. Separate chains with / in preview order."
    )
    operation: Literal["design", "score"] = "design"
    residues: list[str] = Field(
        default_factory=list,
        description="Selected residue IDs. An empty list includes all protein residues.",
    )
    designs: int = Field(1, ge=1, le=1000)
    seed: int = Field(1, ge=1, le=2147483647)
    pack_side_chains: bool = False

    @field_validator("variants")
    @classmethod
    def check_variants(cls, path):
        return cls.existing_file(path)

    @model_validator(mode="after")
    def validate_choices(self):
        if (self.input_path is None) == (self.bundle is None):
            raise ValueError("Supply exactly one coordinate file or prepared package")
        if self.operation == "design" and self.variants:
            raise ValueError("Choose score to assess a FASTA file")
        if self.operation == "score" and self.pack_side_chains:
            raise ValueError("Side-chain packing requires design")
        if len(set(self.residues)) != len(self.residues):
            raise ValueError("Duplicate residue selection")
        return self

    @classmethod
    def example_dict(cls):
        return {**super().example_dict(), "input_path": "complex.cif"}

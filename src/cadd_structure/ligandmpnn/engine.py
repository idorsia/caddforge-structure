"""The executable pack is operator-configured, never supplied by a browser."""

import os
from pathlib import Path

from caddforge.core.filesystem import file_sha256
from caddforge.core.processes import run_streaming

REVISION = "26ec57ac976ade5379920dbd43c7f97a91cf82de"
MODEL = "ligandmpnn_v_32_010_25.pt"
PACKER = "ligandmpnn_sc_v_32_002_16.pt"
WEIGHTS = {
    MODEL: "161cd264061fda9680cbb940255522ae42f2966c552d045d87913d9452a80970",
    PACKER: "799a9de6c1c72bb0c7ceb37998391a6fd0e3e21cb42928ee31a28313a3b1b46a",
}


def resources():
    from caddforge.core.env_cache import pack_digest

    location = os.environ.get("CADDFORGE_LIGANDMPNN_PACK")
    if not location:
        raise ValueError("Configure CADDFORGE_LIGANDMPNN_PACK on the submission host and workers")
    path = Path(location).expanduser().resolve()
    return path, pack_digest(path)


def run(work, sha, threads):
    from caddforge.core.env_cache import default_environment_cache_root, packed_environment

    from ..runtime import pack_environment

    path, current = resources()
    if current != sha:
        raise ValueError("LigandMPNN pack changed after submission")
    with packed_environment(path, default_environment_cache_root(work), expected_sha256=sha) as env:
        source = env.root / "share" / "ligandmpnn"
        if (source / "REVISION").read_text().strip() != REVISION:
            raise ValueError("Unexpected LigandMPNN source revision")
        for name, digest in WEIGHTS.items():
            if file_sha256(source / "model_params" / name) != digest:
                raise ValueError(f"Invalid model checksum for {name}")
        command = [env.python, "-I", Path(__file__).with_name("driver.py"), source, "request.json"]
        completed = run_streaming(
            [str(arg) for arg in command],
            cwd=work,
            stdout_path=work / "engine.stdout",
            stderr_path=work / "engine.stderr",
            env=pack_environment(env, threads=threads, extra={"HOME": str(work)}),
        )
        if completed.returncode:
            raise RuntimeError(
                f"LigandMPNN failed ({completed.returncode}): {completed.stderr[-1200:]}"
            )

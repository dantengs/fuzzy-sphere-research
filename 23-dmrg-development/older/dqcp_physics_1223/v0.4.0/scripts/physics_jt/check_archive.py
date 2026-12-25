"""Read-only check of result receipts and the matching Git versions of all inputs."""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import re
import subprocess
import tarfile


def hashes(path):
    result = {}
    for line in path.read_text().splitlines():
        digest, name = line.split("  ", 1)
        name = name.removeprefix("./")
        if (not re.fullmatch(r"[a-f0-9]{64}", digest) or name in result
                or not re.fullmatch(r"[a-zA-Z0-9_.-]+(?:/[a-zA-Z0-9_.-]+)*", name)
                or ".." in name.split("/")):
            raise ValueError(f"invalid manifest in {path}")
        result[name] = digest
    return result


def check(folder, root):
    expected = hashes(folder/"receipts.sha256")
    actual = {file.relative_to(folder).as_posix():sha256(file.read_bytes()).hexdigest()
              for file in folder.rglob("*") if file.is_file() and file.name != "receipts.sha256"}
    if expected != actual:
        raise ValueError(f"result mismatch {folder.name}")
    revision = (folder/"revision.txt").read_text().strip()
    if not re.fullmatch(r"[0-9a-f]{40}", revision):
        raise ValueError("invalid revision")
    sources = hashes(folder/"inputs.sha256")
    # The first submission failed at sbatch because that archive used CRLF.
    crlf = "true" if folder.name == "floor01" else "false"
    package = subprocess.check_output(["git", "-c", "core.autocrlf="+crlf, "archive",
                                       "--format=tar", revision, "--", *sources], cwd=root)
    with tarfile.open(fileobj=BytesIO(package), mode="r:") as archive:
        restored = {f.name:sha256(archive.extractfile(f).read()).hexdigest()
                    for f in archive if f.isfile()}
    if sources != restored:
        raise ValueError(f"source mismatch {folder.name} {revision}")
    print(folder.name, revision[:7], len(restored), len(actual))
    return len(actual)


if __name__ == "__main__":
    version = Path(__file__).resolve().parents[2]
    batches = sorted(path for path in (version/"results_cluster"/"physics_jt").iterdir()
                     if path.is_dir())
    print("batch revision inputs outputs")
    print("verified", sum(check(batch, version.parent) for batch in batches),
          "outputs across", len(batches), "batches")

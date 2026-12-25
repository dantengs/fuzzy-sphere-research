"""Private, no-draw tests of the standalone pilot parser and path guards."""
import hashlib
import json
import os
import subprocess
from pathlib import Path


def require(ok):
    if not ok:
        raise ValueError("standalone parser precheck failed")


def write(path, data):
    with path.open("xb") as out:
        out.write(data)


def pack_bytes(lines):
    body = ("\n".join(lines) + "\n").encode("ascii")
    checksum = hashlib.sha256(body).hexdigest().encode("ascii")
    return body + b"sha256 " + checksum + b"\n"


def check(binary, sector, pack, scratch):
    """Run the checker only. Preserve each private fixture and subprocess record."""
    binary, pack, scratch = map(Path, (binary, pack, scratch))
    checker = binary.with_name("check-pack")
    require(sector in ("boundary", "vector"))
    require(all(p.is_absolute() and p.resolve(strict=True) == p
                for p in (binary, checker, pack, scratch)))
    require(scratch.is_dir() and not any(scratch.iterdir()))
    require(checker.is_file() and binary.is_file() and pack.is_file())
    require(not checker.samefile(binary) and checker.read_bytes() != binary.read_bytes())
    raw = pack.read_bytes()
    lines = raw.decode("ascii").splitlines()[:-1]
    trials = [6, 13] if sector == "boundary" else [6]
    require(len(lines) == trials[-1] + 7 and pack_bytes(lines) == raw)
    require(lines[0] == "ISING-MC-STANDALONE-1" and lines[1] == sector + " pilot")

    def run(name, expected, *args):
        case = scratch / name
        case.mkdir(mode=0o700)
        argv = [str(checker), *map(str, args)]
        write(case / "command.json", (json.dumps(argv) + "\n").encode())
        with (case / "stdout").open("xb") as out, (case / "stderr").open("xb") as err:
            result = subprocess.run(argv, cwd=scratch, env=dict(os.environ, PWD=str(scratch)),
                                    stdin=subprocess.DEVNULL, stdout=out, stderr=err)
        write(case / "exit.json", (json.dumps({"code": result.returncode,
                                               "expected": expected}) + "\n").encode())
        require(result.returncode == expected)
        require(not (case / "stdout").read_bytes() and not (case / "stderr").read_bytes())

    # All of these invocations end before output creation, even the valid one.
    destination = scratch / "unused"
    valid = scratch / "local.pack"
    write(valid, raw)
    run("valid", 0, sector, "pilot", valid, destination)
    require(not destination.exists())
    run("missing-arg", 2, sector, "pilot", valid)
    run("bad-sector", 2, "unknown", "pilot", valid, destination)
    run("bad-stage", 2, sector, "warm", valid, destination)
    other = "vector" if sector == "boundary" else "boundary"
    run("other-sector", 3, other, "pilot", valid, destination)
    run("relative-pack", 3, sector, "pilot", valid.name, destination)
    run("missing-pack", 3, sector, "pilot", scratch / "absent", destination)
    run("directory-pack", 3, sector, "pilot", scratch, destination)
    run("relative-output", 4, sector, "pilot", valid, destination.name)
    run("existing-file", 4, sector, "pilot", valid, valid)
    run("existing-dir", 4, sector, "pilot", valid, scratch)
    run("missing-parent", 4, sector, "pilot", valid, scratch / "absent" / "out")
    run("parent-file", 4, sector, "pilot", valid, valid / "out")
    require(not (scratch / "absent").exists() and valid.read_bytes() == raw)

    def reject(name, data):
        value = scratch / (name + ".pack")
        write(value, data)
        run(name, 3, sector, "pilot", value, destination)

    # Distinguish integrity checks from semantic validation by regenerating
    # the checksum for every deliberately malformed payload below.
    reject("damaged-digest", raw[:-2] + (b"1" if raw[-2:-1] == b"0" else b"0") + b"\n")
    reject("truncated", raw[:-12])
    reject("trailing", raw + b"extra\n")
    reject("extra-record", pack_bytes(lines + [lines[-1]]))
    reject("missing-record", pack_bytes(lines[:-1]))
    reject("double-space", pack_bytes([lines[0], sector + "  pilot", *lines[2:]]))

    def replace(name, row, column, value):
        changed = lines.copy()
        fields = changed[row].split(" ")
        require(fields[column] != value)
        fields[column] = value
        changed[row] = " ".join(fields)
        reject(name, pack_bytes(changed))

    zero = "0000000000000000"
    one = "3ff0000000000000"
    replace("version", 0, 0, "ISING-MC-STANDALONE-2")
    replace("numpy", 2, 1, "2.0.1")
    replace("source-text", 3, 0, "nothex")
    replace("stream", 4, 0, "999")
    replace("discard", 4, 1, "0")
    replace("keep", 4, 2, "511")
    replace("layers", 4, 3, "21")
    replace("beta", 5, 0, one)
    replace("field", 5, 2, zero)
    for i, first in enumerate(trials):
        key = "trial" + str(i) + "-"
        replace(key + "seed", first, 0, "0")
        replace(key + "slot", first, 2, "99")
        replace(key + "power", first, 3, "3")
        replace(key + "state-width", first + 1, 0, "01")
        replace(key + "increment", first + 1, 3, zero)
        replace(key + "cache-flag", first + 1, 4, "1")
        replace(key + "cache-value", first + 1, 5, "1")
        replace(key + "rate", first + 2, 0, zero)
        replace(key + "shift", first + 2, 1, "7ff8000000000000")
        replace(key + "factor", first + 2, 2, zero)
        replace(key + "hamiltonian", first + 3, 1, zero)
        replace(key + "support", first + 4, -1, one)
        replace(key + "transfer", first + 5, 1, zero)
        replace(key + "insertion", first + 6, -1, zero)
    require(not destination.exists() and valid.read_bytes() == raw and pack.read_bytes() == raw)

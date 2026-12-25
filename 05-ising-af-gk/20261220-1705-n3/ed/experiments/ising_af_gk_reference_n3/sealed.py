"""Linux ED worker. Only sanitized records reach the supervisor."""
import json
import os
import stat
import sys
from pathlib import Path


SECTIONS = ("spectra", "unsplit", "H0", "projected",
            "finite_0_matrices", "finite_0", "finite_1_matrices", "finite_1",
            "diagnostics")
OUTPUTS = ("spectra", "matrices", "diagnostics")
STAGES = ("key_read", "crypto_import", "key_init", "destination",
          "reference_import") + SECTIONS + ("assemble",) + tuple(
              "seal_" + name for name in OUTPUTS)


def _encode(obj):
    return json.dumps(obj, allow_nan=False, separators=(",", ":")).encode("utf-8")


def _diagnose(fd, stage, exc):
    # Never render exception messages, arguments, locals, paths or source.
    chain, seen = [], set()
    while exc is not None and id(exc) not in seen:
        seen.add(id(exc))
        kind = next(t.__name__ for t in type(exc).__mro__
                    if t.__module__ == "builtins" and issubclass(t, BaseException))
        tb = exc.__traceback__
        lines = []
        while tb:
            lines.append(tb.tb_lineno)
            tb = tb.tb_next
        chain.append(dict(kind=kind, lines=lines))
        exc = exc.__cause__ if exc.__cause__ is not None else exc.__context__
    record = dict(stage=stage, chain=chain)
    try:
        os.write(fd, _encode(record) + b"\n")
    except OSError:
        pass  # Still attempt encrypted preservation if the reader disappeared.
    return record


def _read_key():
    with os.fdopen(3, "rb") as stream:
        key = stream.read(45)
    if len(key) != 44:
        raise ValueError("key length")
    return key


def _destination():
    if len(sys.argv) != 3 or sys.argv[1] != "authorized-ed":
        raise ValueError("invocation")
    directory = Path(sys.argv[2])
    if not directory.is_absolute():
        raise ValueError("attempt path")
    os.umask(0o077)
    directory.mkdir(mode=0o700, exist_ok=False)
    return directory


def _sync_directory(path):
    """Require Linux directory fsync support on the selected filesystem."""
    fd = os.open(path, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def _seal(directory, cipher, name, obj):
    token = cipher.encrypt(_encode(obj))
    with (directory / (name + ".box")).open("xb") as out:
        if out.write(token) != len(token):
            raise OSError("short write")
        out.flush()
        os.fsync(out.fileno())
    _sync_directory(directory)


def _worker(private):
    pending = list(STAGES)
    completed = {}
    directory = None

    progress = {}
    unfinished = {}

    def done(stage, section=None, checks=None, partial=False):
        if not pending or stage != pending[0]:
            raise RuntimeError("stage order")
        if section is not None:
            # Snapshot before advancing. Later mutations or nonfinite data
            # cannot invalidate the previously completed sections.
            snapshot = json.loads(_encode(section))
            if checks is not None:
                progress.update(json.loads(_encode(dict(
                    residuals=checks.maxima, failures=checks.failures))))
            if partial:
                unfinished[stage] = snapshot
                return
            unfinished.pop(stage, None)
            completed[stage] = snapshot
        pending.pop(0)

    try:
        key = _read_key()
        done("key_read")
        from cryptography.fernet import Fernet
        done("crypto_import")
        cipher = Fernet(key)
        del key
        done("key_init")
        directory = _destination()
        # Keep the fresh path available for failure.box if parent sync fails.
        _sync_directory(directory.parent)
        done("destination")
        import reference
        done("reference_import")
        with reference.np.errstate(all="raise"):
            payloads = reference._calculate(done)
        done("assemble")
        for name in OUTPUTS:
            _seal(directory, cipher, name, payloads[name])
            done("seal_" + name)
        return 0
    except BaseException as original:
        stage = pending[0] if pending else "finalize"
        record = _diagnose(private, stage, original)
        if directory is not None:
            try:
                _seal(directory, cipher, "failure", dict(
                    eligible=False, failed=stage, unattempted=pending[1:],
                    completed=completed, partial=unfinished, checks=progress, exception=record,
                    sealed=[n for n in OUTPUTS if "seal_" + n not in pending]))
            except BaseException as secondary:
                _diagnose(private, "seal_failure", secondary)
        return 1


def _check_pipe():
    out, err = os.fstat(1), os.fstat(2)
    if not stat.S_ISFIFO(err.st_mode) or os.path.samestat(out, err):
        raise RuntimeError("distinct supervisor pipe required")


def _main():
    public = 1
    private = None
    code = 1
    try:
        _check_pipe()
        private = 2
        # Check before dup so a missing fd 3 cannot alias the public stream.
        os.fstat(3)
        public = os.dup(1)
        private = os.dup(2)
        with open(os.devnull, "wb") as sink:
            os.dup2(sink.fileno(), 1)
            os.dup2(sink.fileno(), 2)
        code = _worker(private)
    except BaseException as exc:
        if private is not None:
            _diagnose(private, "key_fd" if private == 2 else "worker_setup", exc)
    try:
        os.write(public, b'{"process":"failed"}\n' if code else
                 b'{"process":"sealed"}\n')
    except BaseException as exc:
        if private is not None:
            _diagnose(private, "public_write", exc)
        code = 1
    os._exit(code)


if __name__ == "__main__":
    _main()

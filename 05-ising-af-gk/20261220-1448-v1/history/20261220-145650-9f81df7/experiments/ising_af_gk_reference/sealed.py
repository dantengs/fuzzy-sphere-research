"""Linux ED worker. No computational imports until streams are private."""
import os
import sys


def _worker():
    import json
    import traceback
    from pathlib import Path

    with os.fdopen(3, "rb") as stream:
        key = stream.read(45)
    if len(key) != 44:
        raise ValueError("key length")
    from cryptography.fernet import Fernet
    cipher = Fernet(key)
    del key
    if len(sys.argv) != 3 or sys.argv[1] != "authorized-ed":
        raise ValueError("invocation")
    directory = Path(sys.argv[2])
    if not directory.is_absolute():
        raise ValueError("attempt path")
    os.umask(0o077)
    directory.mkdir(mode=0o700, exist_ok=False)

    def seal(name, obj):
        raw = json.dumps(obj, allow_nan=False, separators=(",", ":")).encode("utf-8")
        token = cipher.encrypt(raw)
        with (directory / (name + ".box")).open("xb") as out:
            out.write(token)
            out.flush()
            os.fsync(out.fileno())

    try:
        import reference
        with reference.np.errstate(all="raise"):
            payloads = reference._calculate()
        for name in ("spectra", "matrices", "diagnostics"):
            seal(name, payloads[name])
    except BaseException:
        seal("failure", {"exception": traceback.format_exc()})
        raise


def _main():
    public = 1
    code = 1
    try:
        os.fstat(3)
        public = os.dup(1)
        with open(os.devnull, "wb") as sink:
            os.dup2(sink.fileno(), 1)
            os.dup2(sink.fileno(), 2)
        _worker()
        code = 0
    except BaseException:
        pass
    try:
        os.write(public, b'{"process":"failed"}\n' if code else
                 b'{"process":"sealed"}\n')
    except BaseException:
        code = 1
    os._exit(code)


if __name__ == "__main__":
    _main()

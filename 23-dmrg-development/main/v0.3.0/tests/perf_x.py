"""Private Tasked scheduling experiment on released block2 0.5.4 pair runs."""
import ctypes as ct
from importlib.util import find_spec
from pathlib import Path
import sys

import numpy as np


class Scheduler:
    fields = ("calls pairs swaps before after runs_before runs_after plan_bytes "
              "old_work new_work max_before max_after setup_ns").split()

    def __init__(self, mode):
        if "block2" in sys.modules:
            raise RuntimeError("load the private test extension before block2")
        self.mode = {"scanx": 1, "scanorder": 2, "scanboth": 3}[mode]
        libs = Path(find_spec("block2").origin).parent/"block2.libs"
        gomp, = libs.glob("libgomp-*.so*")
        self.runtime = ct.CDLL(str(gomp))
        b = self.lib = ct.CDLL(str(Path("x.so").resolve()), mode=ct.RTLD_GLOBAL)
        for name, args, result in (
                ("queue_type", [], ct.c_void_p), ("queue_name", [], ct.c_char_p),
                ("info_name", [], ct.c_char_p), ("set_launch", [ct.c_void_p], None),
                ("arm", [ct.c_void_p, ct.c_int], None), ("finish", [ct.c_void_p], None)):
            fn = getattr(b, name)
            fn.argtypes, fn.restype = args, result
        b.set_launch(self.runtime.GOMP_parallel)
        self.ready = False
        self.queue = None

    def begin(self, h, mode):
        # Use the pybind11 conduit with the wheel's C++ ABI. Retain the owner
        # until finish(), including the entire native Davidson solve.
        if self.queue is not None:
            raise ValueError("overlapping bindings")
        self.queue = h.tf.opf.seq
        new, get = ct.pythonapi.PyCapsule_New, ct.pythonapi.PyCapsule_GetPointer
        new.argtypes, new.restype = (ct.c_void_p, ct.c_char_p, ct.c_void_p), ct.py_object
        get.argtypes, get.restype = (ct.py_object, ct.c_char_p), ct.c_void_p
        info_name = self.lib.info_name()
        typeinfo = new(self.lib.queue_type(), info_name, None)
        result = self.queue._pybind11_conduit_v1_(
            b"system_libstdcpp_gxx_abi_1xxx_use_cxx11_abi_0", typeinfo, b"raw_pointer_ephemeral")
        if result is None:
            raise TypeError("incompatible block2 ABI")
        self.lib.arm(get(result, self.lib.queue_name()), mode)

    def end(self):
        data = (ct.c_uint64*len(self.fields))()
        self.lib.finish(ct.byref(data))
        self.queue = None
        return dict(zip(self.fields, data))

    def prepare(self, h, *, solved=False):
        """Identify the OpenMP region by an isolated original action, never by address offsets."""
        from local_eigs import action, validate
        x, y = [np.array(w.data, copy=True) for w in h.ket]
        with action(h) as mv:
            self.begin(h, 0)
            try:
                ref = [mv(x), mv(y)]
            finally:
                if self.end()["calls"] != 2:
                    raise RuntimeError("missing Tasked region")
            self.begin(h, self.mode)
            try:
                actual = [mv(x), mv(y)]
                quality = validate(mv, np.column_stack([x,y])) if solved else {}
            finally:
                plan = self.end()
        err = [float(np.linalg.norm(a-r)/max(1., np.linalg.norm(r))) for a,r in zip(actual,ref)]
        if plan["calls"] != (4 if solved else 2) or not all(e <= 1e-10 for e in err):
            raise ValueError((err,plan))
        self.ready = True
        return dict(relative=err, plan=plan, **quality)

    def check_solved(self, h):
        """Match each candidate to its own original queue on both solved roots."""
        out = []
        for flag in (1, 2, 3):
            self.mode = flag
            sample = self.prepare(h, solved=True)
            sample["flag"] = flag
            out.append(sample)
        return out

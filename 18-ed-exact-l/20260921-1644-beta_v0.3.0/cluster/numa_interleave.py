#!/usr/bin/env python3
"""Run one command with new pages interleaved over its allowed NUMA nodes.

Uses the installed libnuma; no privileged or machine-wide setting changes.
Kernel API: https://www.kernel.org/doc/html/latest/admin-guide/mm/numa_memory_policy.html
"""
import ctypes
import os
import sys
from pathlib import Path


def interleave():
    line = next(s for s in Path('/proc/self/status').read_text().splitlines()
                if s.startswith('Mems_allowed_list:'))
    nodes = []
    for part in line.split(':', 1)[1].strip().split(','):
        bounds = [int(x) for x in part.split('-')]
        nodes.extend(range(bounds[0], bounds[-1] + 1))
    bits = ctypes.sizeof(ctypes.c_ulong) * 8
    count = max(nodes) + 1
    mask = (ctypes.c_ulong * ((count + bits - 1) // bits))()
    for node in nodes:
        mask[node // bits] |= 1 << (node % bits)
    lib = ctypes.CDLL('libnuma.so.1', use_errno=True)
    lib.set_mempolicy.argtypes = (ctypes.c_int, ctypes.POINTER(ctypes.c_ulong), ctypes.c_ulong)
    lib.set_mempolicy.restype = ctypes.c_int
    if lib.set_mempolicy(3, mask, len(mask) * bits) != 0:  # MPOL_INTERLEAVE
        err = ctypes.get_errno()
        raise OSError(err, os.strerror(err))
    print('NUMA interleave nodes:', nodes, flush=True)


if __name__ == '__main__':
    command = sys.argv[1:]
    if command and command[0] == '--':
        command = command[1:]
    if not command:
        raise SystemExit('usage: numa_interleave.py -- COMMAND [ARGS...]')
    interleave()
    os.execvp(command[0], command)

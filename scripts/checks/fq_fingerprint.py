#!/usr/bin/env python3
"""Huella de un FASTQ independiente del orden: lee stdin, por registro hashea nombre(hasta el espacio, sin /1 /2)+secuencia+calidad.
Imprime: n_registros  suma_mod_2^64  xor  (dos archivos con igual conjunto de registros dan la misma huella)."""
import sys, hashlib
M = (1 << 64) - 1
n = s = x = 0
f = sys.stdin.buffer
while True:
    h = f.readline()
    if not h: break
    q_seq = f.readline().rstrip(b"\n"); f.readline(); q = f.readline().rstrip(b"\n")
    name = h[1:].split(None, 1)[0]
    if name[-2:] in (b"/1", b"/2"): name = name[:-2]
    v = int.from_bytes(hashlib.blake2b(name + b"\t" + q_seq + b"\t" + q, digest_size=8).digest(), "little")
    n += 1; s = (s + v) & M; x ^= v
print(n, s, x)

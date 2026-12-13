import os
from _functools import reduce
from _operator import or_

FWDT = [tuple(range(i)) for i in range(33)]


def solve_graph(n, adj):
  rem = sum({a: 1 << i for i, a in enumerate(adj)}.values()) if len(set(adj)) < n else (1 << n) - 1
  comps = []
  while rem:
    s = rem & -rem; c0 = c = f = s; c1 = bip = 0; rem ^= s
    while f and (rem or not bip):
      nxt = 0
      while f: b = f & -f; f ^= b; nxt |= adj[b.bit_length() - 1]
      bip |= nxt & c0; f = nxt & rem; rem ^= f; c |= f; c0, c1 = c1 | f, c0
    if bip: comps.append(c)
  if not comps: return 2
  if len(comps) > 1: comps.sort(key=int.bit_count, reverse=True)

  glb = 3
  for comp in comps:
    cnt = comp.bit_count()
    if cnt <= glb: continue
    bw = bc = 0; t = comp; r = cnt
    while r > bw:
      b = t & -t; t ^= b; r -= 1; cand = adj[b.bit_length() - 1] & t; cc = cand.bit_count()
      if cc < bw: continue
      c = cand; clq = b; sz = 1
      while c and sz + c.bit_count() > bw:
        cb = c & -c; clq |= cb; sz += 1; c &= adj[cb.bit_length() - 1]
      if sz > bw: bw, bc = sz, clq
      if cc > bw:
        c = cand; clq = b; sz = 1
        while c and sz + c.bit_count() > bw:
          i = c.bit_length() - 1; clq |= 1 << i; sz += 1; c &= adj[i]
        if sz > bw: bw, bc = sz, clq

    lb = glb if glb > bw else bw
    if cnt <= lb: glb = lb; continue
    allow = [0] * cnt

    def dfs(u, used, b0, b1, b2, b3, b4, adj=adj, allow=allow, FWDT=FWDT):
      while True:
        mm = u; ms = 0
        if b4 and (t := mm & b4): mm = t; ms = 16
        if b3 and (t := mm & b3): mm = t; ms |= 8
        if b2 and (t := mm & b2): mm = t; ms |= 4
        if (t := mm & b1): mm = t; ms |= 2
        if (t := mm & b0): mm = t; ms |= 1
        vb = mm & -mm; u ^= vb
        if not u: return ms < k
        inc = adj[vb.bit_length() - 1] & u
        if not inc:
          if ms >= k: return 0
          if ms == used: allow[used] = u; used += 1
          continue
        if used < k:
          if not (ms == k1 and (inc & mm)):
            c1 = b0 & inc; c2 = b1 & c1; c3 = b2 & c2
            allow[used] = u ^ inc
            if dfs(u, used + 1, b0 ^ inc, b1 ^ c1, b2 ^ c2, b3 ^ c3, b4 ^ (b3 & c3)): return 1
        if (rem := used - ms):
          for ci in FWDT[used]:
            if not ((ac := allow[ci]) & vb): continue
            rem -= 1; ic = inc & ac
            if not ic: break
            if ms == k1 and (ic & mm): return 0
            c1 = b0 & ic; c2 = b1 & c1; c3 = b2 & c2
            allow[ci] = ac ^ ic
            if dfs(u, used, b0 ^ ic, b1 ^ c1, b2 ^ c2, b3 ^ c3, b4 ^ (b3 & c3)): return 1
            allow[ci] = ac
            if not rem: return 0
          else: return 0
          continue
        return 0

    k = lb; kc = comp; min_d = -1; need = True
    while k < cnt:
      if cnt >= 16 and k >= 4:
        if min_d < 0: min_d = min(map(int.bit_count, adj)) if cnt == n else 0
        if min_d < k:
          while True:
            drop = 0; t = kc; md = 32
            while t:
              b = t & -t; t ^= b; dg = (adj[b.bit_length() - 1] & kc).bit_count()
              if dg < k: drop |= b
              elif dg < md: md = dg
            if not drop: min_d = md; break
            kc ^= drop; need = True
          if kc.bit_count() <= k: break
      if need:
        kbc = (bc & kc) or (kc & -kc); uncol = kc ^ kbc
        b0 = b1 = b2 = b3 = b4 = w = 0; clq = kbc
        while clq:
          vb = clq & -clq; clq ^= vb; inc = adj[vb.bit_length() - 1] & uncol
          allow[w] = uncol ^ inc; w += 1
          c1 = b0 & inc; c2 = b1 & c1; c3 = b2 & c2
          b4 ^= b3 & c3; b3 ^= c3; b2 ^= c2; b1 ^= c1; b0 ^= inc
        need = False
      k1 = k - 1
      if dfs(uncol, w, b0, b1, b2, b3, b4): break
      k += 1
    if k > glb: glb = k
  return glb


def main():
  env = os.environ.get
  d = env("MAKEFUN_INPUT_DIR", "/input")
  fn = next(f for f in os.listdir(d) if f.endswith(".in"))
  ls = open(d + "/" + fn, "rb").read().splitlines()
  bs = b"0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31".split()
  em = {}; built = 0; p = 1; out = []; eg = em.__getitem__
  for _ in range(int(ls[0])):
    n, m = map(int, ls[p].split()); p += 1
    if m:
      while built < n:
        bn = bs[built]; bu = bn + b" "; ub = b" " + bn; b1 = 1 << (built << 5); r = 1 << built
        for v in range(built):
          bv = bs[v]; em[bu + bv] = em[bv + ub] = (b1 << v) | (r << (v << 5))
        built += 1
      s = ls[p:p + m]; p += m
      mv = reduce(or_, map(eg, set(s) if m > n * n >> 1 else s))
      out.append(str(solve_graph(n, memoryview(mv.to_bytes(n << 2, "little")).cast("I").tolist())))
    else: out.append("1")
  f = open(env("MAKEFUN_OUTPUT_DIR", "/output") + "/" + fn[:-3] + ".out", "wb")
  f.write(("\n".join(out) + "\n").encode()); f.close(); os._exit(0)


main()

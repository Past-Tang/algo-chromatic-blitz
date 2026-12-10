import os


def can_color_k(adj, uncol, w, k, forb, b0, b1, b2, b3, b4):
  k1 = k - 1
  rk = range(k)

  def dfs(u, used, b0, b1, b2, b3, b4):
    mm = u; ms = 0
    if b4 and (t := mm & b4): mm = t; ms = 16
    if b3 and (t := mm & b3): mm = t; ms |= 8
    if (t := mm & b2): mm = t; ms |= 4
    if (t := mm & b1): mm = t; ms |= 2
    if (t := mm & b0): mm = t; ms |= 1
    vb = mm & -mm; nu = u ^ vb
    if not nu: return 1
    av = adj[vb.bit_length() - 1]
    if ms == k1:
      if used == k1:
        ci = k1; fc = 0
      else:
        for ci in rk:
          if not (forb[ci] & vb):
            fc = forb[ci]; break
        else: return 0
      inc = av & nu & ~fc
      if inc & mm: return 0
      c1 = b0 & inc; c2 = b1 & c1; c3 = b2 & c2
      forb[ci] = fc | av
      res = dfs(nu, k, b0 ^ inc, b1 ^ c1, b2 ^ c2, b3 ^ c3, b4 ^ (b3 & c3))
      forb[ci] = fc
      return res
    rem = used - ms
    if rem:
      for ci in range(used):
        fc = forb[ci]
        if fc & vb: continue
        rem -= 1
        inc = av & nu & ~fc
        c1 = b0 & inc; c2 = b1 & c1; c3 = b2 & c2
        forb[ci] = fc | av
        if dfs(nu, used, b0 ^ inc, b1 ^ c1, b2 ^ c2, b3 ^ c3, b4 ^ (b3 & c3)):
          forb[ci] = fc; return 1
        forb[ci] = fc
        if not rem: break
    if used < k:
      inc = av & nu; c1 = b0 & inc; c2 = b1 & c1; c3 = b2 & c2
      forb[used] = av
      res = dfs(nu, used + 1, b0 ^ inc, b1 ^ c1, b2 ^ c2, b3 ^ c3, b4 ^ (b3 & c3))
      forb[used] = 0
      return res
    return 0

  return dfs(uncol, w, b0, b1, b2, b3, b4)


def greedy_clique(adj, active, degs):
  bw = bc = 0; t = active
  while t and t.bit_count() > bw:
    b = t & -t; t ^= b; u = b.bit_length() - 1
    if degs[u] < bw: continue
    cand = adj[u] & t; cc = cand.bit_count()
    if cc < bw: continue
    c2 = cand; clq = b; sz = 1
    while cand and sz + cand.bit_count() > bw:
      cb = cand & -cand; clq |= cb; sz += 1; cand &= adj[cb.bit_length() - 1]
    if sz > bw: bw, bc = sz, clq
    if cc >= bw:
      clq = b; sz = 1; cand = c2
      while cand and sz + cand.bit_count() > bw:
        i = cand.bit_length() - 1; clq |= 1 << i; sz += 1; cand &= adj[i]
      if sz > bw: bw, bc = sz, clq
  ext = active ^ bc; clq = bc
  while clq and ext:
    vb = clq & -clq; clq ^= vb; ext &= adj[vb.bit_length() - 1]
  while ext:
    vb = ext & -ext; bc |= vb; bw += 1; ext &= adj[vb.bit_length() - 1]
  return bw, bc


def peel(adj, active, cnt, uni, lb, clq, dedup):
  ok = changed = True
  while changed and cnt > lb:
    changed = False; seen = set() if dedup else None; dedup = False; t = active
    while t and cnt > lb:
      b = t & -t; t ^= b
      if not (active & b): continue
      au = adj[b.bit_length() - 1] & active; d = au.bit_count()
      if d == cnt - 1:
        active ^= b; uni += 1; cnt -= 1; clq &= ~b; changed = True
        if lb: lb -= 1
      elif d < lb or (seen is not None and au in seen):
        active ^= b; cnt -= 1; changed = True
        if clq & b: ok = False
      elif seen is not None: seen.add(au)
  return (active, cnt, uni, lb, clq, ok) if cnt > lb else (0, 0, uni, lb, clq, ok)


def solve_graph(n, adj):
  degs = [a.bit_count() for a in adj]
  mx = max(degs)
  if mx <= 1: return mx + 1
  mn = min(degs)
  if mn == n - 1: return n

  full = (1 << n) - 1
  if mn > (n >> 1):
    comps = [full]; single = True
  else:
    rem = full; comps = []
    while rem:
      s = rem & -rem; rem ^= s
      if not adj[s.bit_length() - 1]: continue
      c0 = s; c1 = 0; f = s; bip = True; comp = s
      while f:
        nxt = 0
        while f:
          b = f & -f; f ^= b; nxt |= adj[b.bit_length() - 1]
        if nxt & c0: bip = False
        unv = nxt & rem; rem ^= unv; comp |= unv
        c1 |= nxt & ~c0; c0, c1 = c1, c0; f = unv
      if not bip: comps.append(comp)
    if not comps: return 2
    single = len(comps) == 1 and comps[0] == full
    if len(comps) > 1: comps.sort(key=int.bit_count, reverse=True)

  glb = 3
  for comp in comps:
    cnt = comp.bit_count()
    if cnt <= glb: continue
    active = comp; uni = 0
    clean = single and mx < n - 1 and mn >= 3 and len(set(adj)) == n
    if not clean:
      active, cnt, uni, _, _, _ = peel(adj, active, cnt, 0, glb, 0, True)
      if not active:
        if uni > glb: glb = uni
        continue

    bw, bc = greedy_clique(adj, active, degs)
    lb = glb - uni if glb - uni > bw else bw
    if cnt > lb and not (clean and mn >= lb):
      active, cnt, uni, lb, bc, ok = peel(adj, active, cnt, uni, lb, bc, False)
      if active and not ok:
        bw, bc = greedy_clique(adj, active, degs)
        if bw > lb: lb = bw
    if not active or cnt <= lb:
      if lb + uni > glb: glb = lb + uni
      continue

    uncol = active ^ bc; forb = [0] * (cnt + 1)
    b0 = b1 = b2 = b3 = b4 = w = 0; clq = bc
    while clq:
      vb = clq & -clq; clq ^= vb; av = adj[vb.bit_length() - 1]
      forb[w] = av; w += 1; inc = av & uncol
      c1 = b0 & inc; c2 = b1 & c1; c3 = b2 & c2; c4 = b3 & c3
      b0 ^= inc; b1 ^= c1; b2 ^= c2; b3 ^= c3; b4 ^= c4

    k = lb if lb > 1 else 1
    while k < cnt and not can_color_k(adj, uncol, w, k, forb, b0, b1, b2, b3, b4):
      k += 1
    if k + uni > glb: glb = k + uni
  return glb


def main():
  in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
  out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
  fname = next(f for f in os.listdir(in_dir) if f.endswith(".in"))
  with open(in_dir + "/" + fname, "rb") as f:
    raw = f.read()

  out = []
  if len(raw) <= 2000:
    it = map(int, raw.split())
    for _ in range(next(it)):
      n = next(it); adj = [0] * n
      for _ in range(next(it)):
        u = next(it); v = next(it); adj[u] |= 1 << v; adj[v] |= 1 << u
      out.append(str(solve_graph(n, adj)))
  else:
    import _functools, _operator
    em = {
      b"%d %d" % (u, v): (1 << ((u << 5) + v)) | (1 << ((v << 5) + u))
      for u in range(32) for v in range(32) if u != v
    }
    red, oor, eg = _functools.reduce, _operator.or_, em.__getitem__
    lines = raw.splitlines(); p = 1
    for _ in range(int(lines[0])):
      a, b = lines[p].split(); n = int(a); m = int(b); p += 1
      if m:
        src = lines[p:p + m]
        mat = red(oor, map(eg, set(src) if m > (n * (n - 1) >> 1) else src), 0)
        adj = list(memoryview(mat.to_bytes(n << 2, "little")).cast("I"))
        p += m
      else:
        adj = [0] * n
      out.append(str(solve_graph(n, adj)))

  f = open(out_dir + "/" + fname[:-3] + ".out", "wb")
  f.write(("\n".join(out) + "\n").encode())
  f.close()
  os._exit(0)


main()

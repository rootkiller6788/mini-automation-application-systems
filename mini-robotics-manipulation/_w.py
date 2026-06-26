import os
def w(p,c):
  os.makedirs(os.path.dirname(p),exist_ok=True)
  open(p,"w").write(c)
  return len(c.splitlines())


import json, sys
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

raw = Path(sys.argv[1]).read_bytes()
j = json.loads(raw)
a = j["heights_int"]
n, D = j["n"], j["D"]
assert len(a) == n and all(type(x) is int and 0 <= x <= D for x in a)
assert 2*sum(a) == n*D
bits = (n*D*D).bit_length()
width = (bits+7)//8
A = int.from_bytes(b"".join(x.to_bytes(width,"little") for x in reversed(a)), "little")
B = int.from_bytes(b"".join((D-x).to_bytes(width,"little") for x in a), "little")
rawc = (A*B).to_bytes(width*(2*n-1),"little")
c = [int.from_bytes(rawc[i:i+width],"little") for i in range(0,len(rawc),width)]
M = max(c)
assert sum(c) == sum(a)*(n*D-sum(a))
assert M == 4331689795130742237130373872
q = Fraction(2*M,n*D*D)
assert q == Fraction(270730612195671389820648367,710848381933401954727231488)
print("PASS baseline", "n", n, "M", M, "Q", q, "sha256", sha256(raw).hexdigest())

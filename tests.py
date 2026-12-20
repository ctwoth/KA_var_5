from LFSR import *
from LCG import *

lfsr = LFSR([1,0,0,0,1], [1,0,0,0,1])
lcg = LCG(1, 1, 10, 45)

for i in range(10):
    print(lfsr.next(), end=' ')

print()
for i in range(10):
    print(lcg.rand(), end=' ')


#моя задача из контрольной
lfsr = LFSR([1, 1, 1, 1, 0], [1, 1, 0, 1, 1])
out = [lfsr.next() for _ in range(14)]
print(out)
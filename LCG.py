'''
1. Линейный конгруэнтный генератор (ЛКГ): генерация, вычисление периода и длины пред
периода, проверка условий полного периода по заданной факторизации модуля.

2. Восстановление следующего состояния при известных параметрах и восстановление параметров ЛКГ
 по последовательным полным выходам на однозначно определённых примерах
'''
from math import isqrt


def gcd(a, b):
    a, b = abs(a), abs(b)

    if a < b: return gcd(b, a)
    while b:
        a, b = b, a % b
    return a

def gcd_list(args: list[int]):
    nod = 0
    for arg in args:
        nod = gcd(arg, nod)

    return nod

class LCG:
    def __init__(self, a: int, c: int, mod: int, factorization: list[int], seed: int = 0):
        if mod <= 0: raise ValueError("Module can't be negative or zero")
        self._a = a
        self._c = c
        self._mod = mod
        self._factor = factorization
        self._x = seed % mod

    def rand(self) -> int:
        self._x = (self._x * self._a + self._c) % self._mod
        return self._x

    def seed(self, seed: int) -> None: self._x = seed % self._mod

    def state(self) -> int: return self._x


def is_full_period(a: int, c: int, m: int, factor: set[int]) -> bool:
    if gcd(c, m) != 1: return False

    for p in factor:
        if (a-1)%p != 0: return False

    if m%4 == 0 and (a-1)%4 != 0: return False

    return True


def lcg_period(gen: LCG, seed: int) -> tuple[int, int]:
    gen.seed(seed)
    seen = {seed % gen._mod: 0}
    i = 1

    x = gen.rand()
    while x not in seen:
        seen[x] = i
        x = gen.rand()
        i += 1

    return i - seen[x], seen[x]


def lcg_next(a: int, c: int, m: int, x: int) -> int: return  (x*a + c) % m


def mod_revers(num: int, mod: int) -> int:
    if mod == 1: return 0
    num %= mod

    t = [0, 1]
    w = [mod, num]
    while w[-1] != 1:
        if w[-1] == 0: raise ArithmeticError("No reverse for this number")
        q = w[-2] // w[-1]
        w.append(w[-2] % w[-1])
        t.append(t[-2] - q * t[-1])

    return t[-1] % mod


def divisors(num: int, min_divisor: int) -> set[int]:
    num = abs(num)
    divs = set()
    for i in range(1, isqrt(num) + 1):
        if num % i == 0:
            if i >= min_divisor: divs.add(i)
            j = num // i
            if j < min_divisor: break
            divs.add(j)
    return divs


def try_m(values, t, m, lcg) -> None:
    a_cnt = gcd(t[0], m)
    if t[1] % a_cnt != 0: return

    m0 = m // a_cnt
    prime_a = (t[1] // a_cnt * mod_revers(t[0] // a_cnt, m0)) % m0
    a_list = [prime_a + x * m0 for x in range(a_cnt)]

    for a in a_list:
        flag = False
        c = (values[1] - values[0] * a) % m

        for i in range(1, len(values)):
            if values[i] != (a * values[i - 1] + c) % m:
                flag = True
                break

        if flag: continue
        lcg.append((a, c, m))


def find_lcg(values: list[int]) -> tuple[int, int, int]:
    if len(values) < 4: raise ValueError("Not enough data to restore LCG")

    lcg = []
    t = [values[x + 1] - values[x] for x in range(len(values) - 1)]
    u = [t[x]*t[x+2] - t[x+ 1]**2 for x in range(len(t) - 2)]

    m_divisible = gcd_list(u)
    if m_divisible == 0:
        raise ValueError("Cannot determine modulus: all u_i are zero")

    m_min = max(values) + 1

    candidates = divisors(m_divisible, m_min)

    for m in candidates:
        try_m(values, t, m, lcg)
        if len(lcg) > 1: raise ValueError("Generator ambiguity")

    if len(lcg) == 0: raise ValueError("Invalid sequence")
    return lcg[0]


def lcg_keystream(a: int, c: int, m: int, seed: int, n: int) -> list[int]:
    gen = LCG(a, c, m, [], seed)
    return [gen.rand() for _ in range(n)]


def xor_blocks(x: list[int], y: list[int]) -> list[int]:
    if len(x) != len(y):
        raise ValueError("Length mismatch")
    return [a ^ b for a, b in zip(x, y)]


def kpa_lcg(cipher: list[int], known_plain: list[int]) -> tuple[list[int], dict]:
    known_len = len(known_plain)
    if known_len == 0:
        raise ValueError("Known plaintext is empty")
    if known_len > len(cipher):
        raise ValueError("Known plaintext longer than ciphertext")
    if known_len < 4:
        raise ValueError("Need at least 4 known blocks for LCG recovery")

    known_states = [cipher[i] ^ known_plain[i] for i in range(known_len)]
    a, c, m = find_lcg(known_states)

    check = LCG(a, c, m, [], seed=known_states[0])
    reproduced = [check.rand() for _ in range(known_len - 1)]
    if reproduced != known_states[1:]:
        raise ValueError("Recovered LCG does not reproduce known keystream")

    remaining = len(cipher) - known_len
    gen = LCG(a, c, m, [], seed=known_states[-1])
    tail_states = [gen.rand() for _ in range(remaining)]
    tail_plain = [cipher[known_len + i] ^ tail_states[i] for i in range(remaining)]

    params = {"a": a, "c": c, "m": m, "seed": known_states[0]}
    return list(known_plain) + tail_plain, params
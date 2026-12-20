'''
1. Линейный конгруэнтный генератор (ЛКГ): генерация, вычисление периода и длины пред
периода, проверка условий полного периода по заданной факторизации модуля.

2. Восстановление следующего состояния при известных параметрах и восстановление параметров ЛКГ
 по последовательным полным выходам на однозначно определённых примерах
'''

def gcd(a, b):
    if a < b: return gcd(b, a)
    if b == 0: return a
    return gcd(b, a%b)

def gcd_list(args: list[int]):
    nod = 0
    for arg in args:
        nod = gcd(arg, nod)

    return nod


class LCG:
    def __init__(self, a: int, c: int, mod: int, factorization: list[int], seed: int = 0):
        if mod < 0: raise ValueError("Module can't be negative")
        self._a = a
        self._c = c
        self._mod = mod
        self._factor = factorization
        self._x = seed

    def rand(self) -> int:
        self._x = (self._x * self._a + self._c) % self._mod
        return self._x

    def seed(self, seed: int) -> None: self._x = seed


def is_full_period(a: int, c: int, m: int, factor: set[int]) -> bool:
    if gcd(c, m) != 1: return False

    for p in factor:
        if (a-1)%p != 0: return False

    if m%4 == 0 and (a-1)%4 != 0: return False

    return True

def find_period(gen: LCG, seed: int) -> tuple[list[int], int]:
    period = [seed]
    gen.seed(seed)

    x = gen.rand()
    while x != period[0]:
        if x == period[-1]: raise ArithmeticError("Stationary point")

        period.append(x)
        x = gen.rand()

    return period, len(period)


def next_rand(a: int, c: int, m: int, x: int) -> int: return  (x*a + c) % m


def try_m(values, m):
    pass


def find_lcg(values: list[int]) -> list[tuple[int, int, int]]:
    t = [values[x + 1] - values[x] for x in range(1, len(values))]
    u = [t[x]*t[x+2] - t[x+ 1]**2 for x in range(len(t) - 2)]

    m_divisible = gcd_list(u)
    m_min = min(values) + 1

    for i in range(3, int(m_divisible**0.5), 2):
        if m_divisible % i == 0:
            try_m(m_divisible//i)
            if i > m_min: try_m(i)

    return [(1,2,3)]
from LFSR import *
from LCG import *
from oracle import *


def expect_raises(exc_type, fn, *args, **kwargs):
    try:
        fn(*args, **kwargs)
    except exc_type:
        return True
    except Exception as e:
        raise AssertionError(f"Ожидалось {exc_type.__name__}, получено {type(e).__name__}: {e}")
    raise AssertionError(f"Ожидалось исключение {exc_type.__name__}, но его не было")


def lfsr_reproduces(start_bits, polynom, bits):
    """Простая проверка: рекуррентность воспроизводит bits."""
    L = len(polynom)
    seq = list(start_bits)
    while len(seq) < len(bits):
        val = 0
        for i, c in enumerate(polynom, start=1):
            val ^= (int(c) & 1) & seq[-i]
        seq.append(val)
    return seq[:len(bits)] == [int(b) & 1 for b in bits]


def lcg_reproduces(a, c, m, values):
    """Простая проверка: формула воспроизводит values[1:] из values[0]."""
    x = values[0] % m
    for v in values[1:]:
        x = (a * x + c) % m
        if x != v % m:
            return False
    return True


def test_basic_outputs():
    print("Базовые выводы")
    lfsr = LFSR([1, 0, 0, 0, 1], [1, 0, 0, 0, 1])
    out = [lfsr.next() for _ in range(10)]
    print("LFSR 10 bits:", out)

    lcg = LCG(1, 1, 10, [], seed=0)
    out = [lcg.rand() for _ in range(10)]
    print("LCG 10 values:", out)


def test_control_lfsr():
    print("РСЛОС из контрольной")
    bits = [1, 1, 1, 1, 0, 1, 1, 0, 0, 1]
    C, L, _ = berlekamp_massey(bits)
    print("BM ours:", C, "L =", L)
    assert C == [1, 1, 1, 0, 1, 1] and L == 5

    C_or, L_or = oracle_berlekamp_massey(bits)
    print("BM oracle:", C_or, "L =", L_or)
    assert C == C_or and L == L_or

    # независимая проверка рекуррентности
    assert lfsr_reproduces(bits[:5], C[1:], bits)

    lfsr = LFSR(bits[:5], C[1:])
    out = [lfsr.next() for _ in range(14)]
    print("14 bits:", out)
    assert out[:10] == bits
    assert out[10:] == [1, 1, 0, 0]

    # период
    per, pre = lfsr_period(LFSR(bits[:5], C[1:]))
    print("period/preperiod:", per, pre)
    assert (per, pre) == (31, 0)

    # оракул по характеристическому многочлену
    info = oracle_poly_info(C[1:])
    print("poly info:", info)
    assert info["irreducible"] and info["primitive"]


def test_lfsr_degenerate():
    print("РСЛОС: вырожденные")

    # нулевое состояние
    g = LFSR([0, 0, 0, 0, 0], [1, 1, 0, 1, 1])
    per, pre = lfsr_period(g)
    print("zero state period/preperiod:", per, pre)
    assert (per, pre) == (1, 0)
    assert all(g.next() == 0 for _ in range(5))

    # c_L = 0: состояние уходит в ноль
    g = LFSR([1, 0, 0], [1, 0, 0])
    per, pre = lfsr_period(g)
    print("c_L=0 period/preperiod:", per, pre)
    assert (per, pre) == (1, 1)

    # BM на нулевой последовательности
    C, L, _ = berlekamp_massey([0] * 10)
    print("BM zeros:", C, L)
    assert C == [1] and L == 0
    C_or, L_or = oracle_berlekamp_massey([0] * 10)
    assert (C, L) == (C_or, L_or)

    seq = [1, 0, 0, 0, 0, 0]
    C, L, _ = berlekamp_massey(seq)
    print("BM 1,0,0,...:", C, L)
    assert lfsr_reproduces(seq[:L], C[1:], seq) if L > 0 else True


def test_lcg_basic_and_degenerate():
    print("ЛКГ: базовые и вырожденные")

    # полный период
    gen = LCG(5, 3, 8, [], seed=0)
    per, pre = lcg_period(gen, 0)
    print("LCG (5,3,8) period/preperiod:", per, pre)
    assert (per, pre) == (8, 0)
    assert is_full_period(5, 3, 8, {2}) is True

    # предпериод
    gen = LCG(2, 0, 8, [], seed=1)
    per, pre = lcg_period(gen, 1)
    print("LCG (2,0,8,1) period/preperiod:", per, pre)
    assert (per, pre) == (1, 3)

    # стационарная точка
    gen = LCG(1, 0, 16, [], seed=5)
    per, pre = lcg_period(gen, 5)
    print("LCG stationary period/preperiod:", per, pre)
    assert (per, pre) == (1, 0)

    # неполный период без предпериода
    gen = LCG(3, 1, 8, [], seed=0)
    per, pre = lcg_period(gen, 0)
    print("LCG (3,1,8) period/preperiod:", per, pre)
    assert per < 8

    # необратимый t0: mod_revers должен бросать исключение
    expect_raises(ArithmeticError, mod_revers, 12, 15)
    # а встроенный оракул согласен, что обратного нет
    assert oracle_mod_inverse(12, 15) is None


def test_lcg_recovery():
    print("=== ЛКГ: восстановление ===")

    # однозначный пример
    a, c, m = 5, 3, 8
    values = [3, 2, 5, 4, 7, 6, 1, 0, 3, 2]
    res = find_lcg(values)
    print("Recovered unique:", res)
    assert res == (a, c, m)
    assert lcg_reproduces(a, c, m, values)

    # три тройки -> неоднозначность
    vals = [2, 14, 11, 8, 5, 2]
    expect_raises(ValueError, find_lcg, vals)

    # слишком мало данных
    expect_raises(ValueError, find_lcg, [1, 2, 3])


def test_kpa():
    print("KPA-атаки")

    start = [1, 1, 1, 1, 0]
    poly = [1, 1, 0, 1, 1]
    gen = LFSR(start, poly)
    n = 40
    stream = [gen.next() for _ in range(n)]
    plain = [i % 2 for i in range(n)]
    cipher = [stream[i] ^ plain[i] for i in range(n)]

    known_len = 10
    recovered, params = kpa_lfsr(cipher, plain[:known_len])
    print("KPA LFSR plaintext ok:", recovered == plain)
    print("KPA LFSR params:", params)

    assert recovered == plain
    assert params["L"] == 5
    assert params["polynom"] == poly
    assert params["C"] == [1] + poly
    assert params["start_bits"] == start

    a, c, m = 5, 3, 8
    gen = LCG(a, c, m, [], seed=0)
    states = [gen.rand() for _ in range(30)]
    plain_blocks = [i % m for i in range(30)]
    cipher_blocks = [states[i] ^ plain_blocks[i] for i in range(30)]

    known_len = 5
    recovered, params = kpa_lcg(cipher_blocks, plain_blocks[:known_len])
    print("KPA LCG plaintext ok:", recovered == plain_blocks)
    print("KPA LCG params:", params)

    assert recovered == plain_blocks
    assert (params["a"], params["c"], params["m"]) == (a, c, m)
    assert params["seed"] == states[0]

def run_all():
    test_basic_outputs()
    test_control_lfsr()
    test_lfsr_degenerate()
    test_lcg_basic_and_degenerate()
    test_lcg_recovery()
    test_kpa()
    print("\nВсе тесты пройдены.")


if __name__ == "__main__":
    run_all()
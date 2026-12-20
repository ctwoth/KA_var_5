import galois

GF2 = galois.GF(2)


def _characteristic_poly(polynom: list[int]) -> galois.Poly:
    """
    polynom = [c1, ..., cL] из рекуррентности
        s_{n+L} = c1 s_{n+L-1} + ... + cL s_n
    Характеристический многочлен:
        f(x) = x^L + c1 x^{L-1} + ... + cL
    galois.Poly ждёт коэффициенты по убыванию степеней.
    """
    coeffs = [1] + [int(c) & 1 for c in polynom]
    return galois.Poly(coeffs, field=GF2)


def oracle_berlekamp_massey(bits: list[int]) -> tuple[list[int], int]:
    """
    Библиотечный BM из galois.
    Возвращает (C_asc, L), где C_asc = [1, c1, ..., cL] по возрастанию степеней.
    """
    seq = GF2([int(b) & 1 for b in bits])
    poly = galois.berlekamp_massey(seq)

    # galois.Poly хранит коэффициенты по убыванию степеней
    # многочлен связей имеет свободный член 1, поэтому разворачиваем
    C = [int(c) for c in poly.coeffs]
    L = len(C) - 1
    return C, L


def oracle_poly_info(polynom: list[int]) -> dict:
    """
    Информация о характеристическом многочлене через galois:
    степень, неприводимость, примитивность.
    """
    poly = _characteristic_poly(polynom)
    degree = poly.degree
    irreducible = bool(poly.is_irreducible())
    primitive = bool(poly.is_primitive()) if irreducible else False
    return {
        "degree": degree,
        "irreducible": irreducible,
        "primitive": primitive,
    }


def oracle_mod_inverse(num: int, mod: int) -> int | None:
    """
    Обратный элемент через встроенный pow(a, -1, mod).
    Возвращает None, если необратим.
    """
    if mod == 1:
        return 0
    num %= mod
    if num == 0:
        return None
    try:
        return pow(num, -1, mod)
    except ValueError:
        return None
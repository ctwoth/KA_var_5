'''
3. РСЛОС над F2: генерация, вычисление периода и длины предпериода, переход между ре
куррентным уравнением, многочленом связей и характеристическим многочленом.

4. Алгоритм Берлекэмпа-Месси и восстановление РСЛОС по не менее чем 2L битам выхода.

5. Реализация KPA-атаки на поточный алгоритм шифрования на основе XOR и каждого из
генераторов
'''
import numpy as np

class LFSR:
    def __init__(self, start_bits: list[int], polynom: list[int]):
        self._size = len(polynom)
        if len(start_bits) != self._size: raise ValueError("incorrect shape")

        self._bits = np.array([start_bits], dtype=np.int8).transpose() & 1
        self._matrix = np.zeros((self._size, self._size), dtype=np.int8)

        for i in range(self._size - 1):
            self._matrix[i][i + 1] = 1
        self._matrix[-1] = np.array(polynom[::-1], dtype=np.int8) & 1

    def next(self) -> int:
        bit = self._bits[0,0].item()
        self._bits = self._matrix @ self._bits
        self._bits[-1, 0] &= 1

        return bit

def lcg_period(gen: LFSR) -> tuple[int, int]:
    size = gen._size
    seen_states = {}
    i = 0
    state = [gen.next() for _ in range(size)]

    while state not in seen_states:
        seen_states[state] = i
        state = [gen.next() for _ in range(size)]
        i += 1

    return i - seen_states[state], seen_states[state]

def berlekamp_massey(bits: list[int]):
    N = len(bits)
    C = [1]
    B = [1]
    L = 0
    m = 1
    history = []

    for n in range(N):
        d = bits[n] & 1
        for i in range(1, L + 1):
            if i < len(C) and n - i >= 0:
                d ^= C[i] & bits[n - i]

        history.append({
            "n": n,
            "d": d,
            "C_before": C.copy(),
            "B_before": B.copy(),
            "L_before": L,
            "m_before": m,
        })

        if d == 0:
            m += 1
        elif 2 * L <= n:
            T = C.copy()

            need = len(B) + m
            if len(C) < need:
                C += [0] * (need - len(C))
            for i, bi in enumerate(B):
                C[i + m] ^= bi

            L = n + 1 - L
            B = T
            m = 1
        else:
            need = len(B) + m
            if len(C) < need:
                C += [0] * (need - len(C))
            for i, bi in enumerate(B):
                C[i + m] ^= bi

            m += 1

        history[-1].update({
            "C_after": C.copy(),
            "B_after": B.copy(),
            "L_after": L,
            "m_after": m,
        })

    if len(C) < L + 1:
        C += [0] * (L + 1 - len(C))
    C = C[:L + 1]

    return C, L, history
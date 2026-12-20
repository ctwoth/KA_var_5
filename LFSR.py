'''
3. РСЛОС над F2: генерация, вычисление периода и длины предпериода, переход между ре
куррентным уравнением, многочленом связей и характеристическим многочленом.

4. Алгоритм Берлекэмпа-Месси и восстановление РСЛОС по не менее чем 2L битам выхода.

5. Реализация KPA-атаки на поточный алгоритм шифрования на основе XOR и каждого из
генераторов
'''
from typing import Sequence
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

    def state(self) -> tuple[int, ...]:
        return tuple(int(v) for v in self._bits[:, 0])

    def set_state(self, bits: Sequence[int]) -> None:
        if len(bits) != self._size:
            raise ValueError("incorrect shape")
        self._bits = np.array(list(bits), dtype=np.int8).reshape(-1, 1) & 1



def lfsr_period(gen: LFSR) -> tuple[int, int]:
    start = gen.state()

    seen: dict[tuple[int, ...], int] = {}
    state = gen.state()
    i = 0

    while state not in seen:
        seen[state] = i
        gen.next()
        state = gen.state()
        i += 1

    return i - seen[state], seen[state]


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



def restore_lfsr(bits: list[int]) -> tuple[LFSR, list[int], int]:
    C, L, _ = berlekamp_massey(bits)

    if L == 0: raise ValueError("Zero linear complexity: cannot construct LFSR")

    gen = LFSR(bits[:L], C[1:L + 1])

    check = LFSR(bits[:L], C[1:L + 1])
    reproduced = [check.next() for _ in range(len(bits))]
    if reproduced != [b & 1 for b in bits]:
        raise ValueError("BM result does not reproduce sequence")

    return gen, C, L


def kpa_lfsr(cipher: list[int], known_plain: list[int]) -> tuple[list[int], dict]:
    known_len = len(known_plain)
    if known_len == 0:
        raise ValueError("Known plaintext is empty")
    if known_len > len(cipher):
        raise ValueError("Known plaintext longer than ciphertext")

    known_stream = [cipher[i] ^ known_plain[i] for i in range(known_len)]
    C, L, _ = berlekamp_massey(known_stream)

    if L == 0:
        tail_plain = cipher[known_len:]
        params = {"C": [1], "L": 0, "polynom": [], "start_bits": []}
        return list(known_plain) + tail_plain, params

    if known_len < 2 * L:
        raise ValueError("Need at least 2L known keystream bits")

    start_bits = known_stream[:L]
    polynom = C[1:L + 1]

    check_gen = LFSR(start_bits, polynom)
    reproduced = [check_gen.next() for _ in range(known_len)]
    if reproduced != known_stream:
        raise ValueError("Recovered LFSR does not reproduce known keystream")

    gen = LFSR(start_bits, polynom)
    for _ in range(known_len):
        gen.next()

    remaining = len(cipher) - known_len
    tail_stream = [gen.next() for _ in range(remaining)]
    tail_plain = [cipher[known_len + i] ^ tail_stream[i] for i in range(remaining)]

    params = {
        "C": C,
        "L": L,
        "polynom": polynom,
        "start_bits": start_bits,
    }
    return list(known_plain) + tail_plain, params
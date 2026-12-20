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
        self.size = len(polynom)
        if len(start_bits) != self.size: raise ValueError("incorrect shape")

        self.bits = np.array([start_bits], dtype=np.int8).transpose() & 1
        self.matrix = np.zeros((self.size, self.size), dtype=np.int8)

        for i in range(self.size - 1):
            self.matrix[i][i + 1] = 1
        self.matrix[-1] = np.array(polynom[::-1], dtype=np.int8) & 1

    def next(self) -> int:
        bit = self.bits[0,0].item()
        self.bits = self.matrix @ self.bits
        self.bits[-1, 0] &= 1

        return bit

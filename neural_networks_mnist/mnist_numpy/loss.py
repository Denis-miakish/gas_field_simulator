"""Этап 3. Кросс-энтропия для многоклассовой классификации."""

import numpy as np


def softmax_cross_entropy(logits, labels):
    """Принимает логиты (B, C) и целые метки (B,) в диапазоне [0, C).

    Возвращает (loss, d_logits). loss — среднее по батчу, d_logits —
    градиент этого среднего по каждому элементу logits, форма (B, C).
    Вычисления должны оставаться устойчивыми для больших логитов.
    """
    # После сдвига экспоненты не превышают единицы.
    shifted = logits - np.max(logits, axis=1, keepdims=True)
    exp_logits = np.exp(shifted)
    sums = np.sum(exp_logits, axis=1, keepdims=True)
    probabilities = exp_logits / sums
    rows = np.arange(len(labels))
    loss = np.mean(np.log(sums[:, 0]) - shifted[rows, labels])
    d_logits = probabilities.copy()
    d_logits[rows, labels] -= 1
    d_logits /= len(labels)
    return loss, d_logits
